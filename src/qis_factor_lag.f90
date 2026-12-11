! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/unsmoothing/factor_lag.py: factor-lag (Dimson 1979) unsmoothing, which
! moves the lagged response of an illiquid return to a liquid factor to contemporaneous,
!    r_corrected_t = r_obs_t + sum_{l=1..p} b_{l,t-1} (F_t - F_{t-l}),
! with rolling EWMA betas fitted jointly on [F_t, F_{t-1}, ..., F_{t-p}].
!
! Conventions: returns(t, n) and factor_returns(t) are on the same rows (the pandas reindex
! of the factor to the returns index is the caller's job); Python None for warmup_period is an
! absent or negative value, None for a real bound an absent or nan value; return_diagnostics
! corresponds to passing the optional beta_d / r2 outputs.
module qis_factor_lag
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_np_ops, only: shift
use qis_ewm, only: compute_ewm, compute_ewm_xy_beta_tensor, compute_rolling_mean_adj, &
   set_warmup_nans, MEAN_ADJ_NONE, MEAN_ADJ_EWMA, INIT_X0, NAN_FFILL
use qis_ar_lag, only: clip_nan, ewma_r2
implicit none
private
public :: adjust_returns_with_factor_lag

contains

subroutine adjust_returns_with_factor_lag(returns, factor_returns, corrected, factor_lag_order, &
   span, mean_adj_type, warmup_period, max_value_for_beta, min_value_for_beta, &
   sign_tie_to_contemporaneous, sign_tie_tol, apply_ewma_mean_smoother, beta_d, r2)
! adjust_returns_with_factor_lag: unsmooth returns(t, n) by shifting the lagged-factor response
! to contemporaneous. Defaults: factor_lag_order 1, span 40, MEAN_ADJ_EWMA, warmup 16, no bounds
! on the lagged-beta sum, sign tie on with tolerance 0.10, beta smoother on. beta_d returns the
! summed loading b_0 + sum_l b_l and r2 the EWMA R^2 of the factor fit.
real(dp), intent(in) :: returns(:, :), factor_returns(:)
real(dp), intent(out) :: corrected(:, :)
integer, intent(in), optional :: factor_lag_order, span, mean_adj_type, warmup_period
real(dp), intent(in), optional :: max_value_for_beta, min_value_for_beta, sign_tie_tol
logical, intent(in), optional :: sign_tie_to_contemporaneous, apply_ewma_mean_smoother
real(dp), intent(out), optional :: beta_d(:, :), r2(:, :)
integer :: p, mat, wp, nt, n, l, j
real(dp) :: sp, hi, lo, stol
logical :: has_wp, tie, smoother
real(dp), allocatable :: f_raw(:, :), f_adj(:, :), y_adj(:, :), b(:, :, :), bt(:, :, :), &
   s0(:, :), lag_sum(:, :), scale(:, :), correction(:, :), cl(:, :), fitted(:, :)

p = 1; if (present(factor_lag_order)) p = factor_lag_order
sp = 40.0_dp; if (present(span)) sp = real(span, dp)
mat = MEAN_ADJ_EWMA; if (present(mean_adj_type)) mat = mean_adj_type
has_wp = .true.; wp = 16
if (present(warmup_period)) then
   has_wp = warmup_period >= 0
   wp = warmup_period
end if
hi = nan(); if (present(max_value_for_beta)) hi = max_value_for_beta
lo = nan(); if (present(min_value_for_beta)) lo = min_value_for_beta
tie = .true.; if (present(sign_tie_to_contemporaneous)) tie = sign_tie_to_contemporaneous
stol = 0.10_dp; if (present(sign_tie_tol)) stol = sign_tie_tol
smoother = .true.; if (present(apply_ewma_mean_smoother)) smoother = apply_ewma_mean_smoother
if (p < 1) call qis_error('factor_lag_order must be >= 1, got '//str(p))
nt = size(returns, 1); n = size(returns, 2)
if (size(factor_returns) /= nt) call qis_error('factor_returns must be aligned to returns')

! raw factor lags l = 0..p (column l + 1), used by the mean-preserving shift
allocate (f_raw(nt, p + 1), f_adj(nt, p + 1))
do l = 0, p
   f_raw(:, l + 1) = shift_1(factor_returns, l)
end do
if (mat /= MEAN_ADJ_NONE) then
   do l = 1, p + 1
      f_adj(:, l) = compute_rolling_mean_adj(f_raw(:, l), mean_adj_type=mat, span=sp, &
         init_type=INIT_X0)
   end do
   y_adj = compute_rolling_mean_adj(returns, mean_adj_type=mat, span=sp, init_type=INIT_X0)
else
   f_adj = f_raw
   y_adj = returns
end if

! joint (p+1) x (p+1) rolling regression on the shared design
allocate (b(nt, n, p + 1))
do j = 1, n
   bt = compute_ewm_xy_beta_tensor(f_adj, y_adj(:, j:j), span=sp, &
      warmup_period=merge(wp, -1, has_wp), is_x_correlated=.true., nan_backfill=NAN_FFILL)
   do l = 1, p + 1
      where (is_nan(returns(:, j)))
         b(:, j, l) = nan()
      elsewhere
         b(:, j, l) = bt(:, l, 1)
      end where
   end do
end do

! sign-tie the lagged betas to the contemporaneous loading (deadzone); a nan comparison fails
! the keep test, so a missing beta becomes zero as in pandas where(keep, other=0.0)
if (tie) then
   s0 = sign_nan(b(:, :, 1))
   do l = 2, p + 1
      where (.not. (s0*b(:, :, l) > -stol)) b(:, :, l) = 0.0_dp
   end do
end if

! cap the lagged-beta sum, rescaling the lagged betas to preserve direction
if (.not. is_nan(hi) .or. .not. is_nan(lo)) then
   lag_sum = b(:, :, 2)
   do l = 3, p + 1
      lag_sum = lag_sum + b(:, :, l)
   end do
   allocate (scale(nt, n))
   where (abs(lag_sum) > 1.0e-12_dp)
      scale = clip_nan(lag_sum, lo, hi)/lag_sum
   elsewhere
      scale = 1.0_dp
   end where
   do l = 2, p + 1
      b(:, :, l) = b(:, :, l)*scale
   end do
end if

if (smoother) then
   do l = 1, p + 1
      b(:, :, l) = compute_ewm(b(:, :, l), span=sp)
   end do
end if

if (has_wp) then
   do l = 1, p + 1
      b(:, :, l) = set_warmup_nans(b(:, :, l), wp)
   end do
end if

! shift: lagged betas times the raw factor differences
allocate (correction(nt, n))
correction = 0.0_dp
do l = 2, p + 1
   cl = shift(b(:, :, l), 1)*spread(f_raw(:, 1) - f_raw(:, l), 2, n)
   where (is_nan(cl)) cl = 0.0_dp
   correction = correction + cl
end do
where (is_nan(returns))
   corrected = nan()
elsewhere
   corrected = returns + correction
end where

if (present(beta_d)) then
   lag_sum = b(:, :, 2)
   do l = 3, p + 1
      lag_sum = lag_sum + b(:, :, l)
   end do
   beta_d = b(:, :, 1) + lag_sum
end if
if (present(r2)) then
   fitted = b(:, :, 1)*spread(f_adj(:, 1), 2, n)
   do l = 2, p + 1
      fitted = fitted + b(:, :, l)*spread(f_adj(:, l), 2, n)
   end do
   r2 = ewma_r2(y_adj, fitted, sp)
end if

contains

function shift_1(x, k) result(y)
real(dp), intent(in) :: x(:)
integer, intent(in) :: k
real(dp) :: y(size(x))
real(dp) :: z(size(x), 1)
z = shift(reshape(x, [size(x), 1]), k)
y = z(:, 1)
end function shift_1

elemental real(dp) function sign_nan(x)
! numpy sign: -1, 0, 1, nan for nan
real(dp), intent(in) :: x
if (is_nan(x)) then
   sign_nan = x
else if (x > 0.0_dp) then
   sign_nan = 1.0_dp
else if (x < 0.0_dp) then
   sign_nan = -1.0_dp
else
   sign_nan = 0.0_dp
end if
end function sign_nan

end subroutine adjust_returns_with_factor_lag

end module qis_factor_lag
