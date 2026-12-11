! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/unsmoothing/joint_lag.py: joint own-lag + factor-lag unsmoothing,
! r_t = phi_1 r_{t-1} + beta_1 F_{t-1} + e_t fitted as one bounded rolling EWMA regression and
! inverted as r_u_t = (r_t - phi_1 r_{t-1} + beta_1 (F_t - F_{t-1})) / (1 - phi_1).
!
! Conventions: returns(t, n) and factor_returns(t) are on the same rows; Python None for
! warmup_period is an absent or negative value, None for an optional real bound an absent or
! nan value; return_diagnostics corresponds to passing the optional phi1 / beta1 outputs.
module qis_joint_lag
use qis_kinds, only: dp, nan, is_nan, is_finite, pos_inf, neg_inf, qis_error
use qis_np_ops, only: shift
use qis_ewm, only: compute_ewm, compute_ewm_xy_beta_tensor, compute_rolling_mean_adj, &
   MEAN_ADJ_NONE, INIT_ZERO, NAN_DEFLATED_FFILL
use qis_ar_lag, only: clip_nan
implicit none
private
public :: fit_bounded_joint_betas, adjust_returns_with_joint_unsmoothing

contains

function fit_bounded_joint_betas(x, y, span, lower, upper) result(bounded)
! _fit_bounded_joint_betas: per row, minimise the two-variable EWMA least-squares objective over
! the box [lower, upper] (bounds may be +/-inf). The unconstrained joint tensor fit is kept where
! it lies inside the box; otherwise the boundary optima (with conditional clipping of the free
! coefficient) are enumerated on the unit-diagonal scaled objective. x(t, 2), y(t) -> (t, 2)
real(dp), intent(in) :: x(:, :), y(:), span, lower(2), upper(2)
real(dp) :: bounded(size(x, 1), 2)
real(dp), allocatable :: bt(:, :, :), products(:, :), moments(:, :)
real(dp) :: betas(size(x, 1), 2), scale(2), hess(2, 2), cross(2), lo(2), hi(2), &
   cand(2), best(2), boundary, loss, best_loss, v(2)
integer :: t, fixed, free, k
logical :: active(size(x, 1)), have
bt = compute_ewm_xy_beta_tensor(x, reshape(y, [size(y), 1]), span=span, warmup_period=-1, &
   is_x_correlated=.true., nan_backfill=NAN_DEFLATED_FFILL)
betas = bt(:, :, 1)
do k = 1, 2
   bounded(:, k) = clip_nan(betas(:, k), lower(k), upper(k))
end do
do t = 1, size(x, 1)
   active(t) = all(is_finite(betas(t, :))) .and. &
      any(betas(t, :) < lower .or. betas(t, :) > upper)
end do
if (.not. any(active)) return
allocate (products(size(x, 1), 5))
products(:, 1) = x(:, 1)**2
products(:, 2) = x(:, 1)*x(:, 2)
products(:, 3) = x(:, 2)**2
products(:, 4) = x(:, 1)*y
products(:, 5) = x(:, 2)*y
moments = compute_ewm(products, span=span, init_type=INIT_ZERO, nan_backfill=NAN_DEFLATED_FFILL)
do t = 1, size(x, 1)
   if (.not. active(t)) cycle
   scale = sqrt([moments(t, 1), moments(t, 3)])
   hess(1, 1) = 1.0_dp
   hess(2, 2) = 1.0_dp
   hess(1, 2) = moments(t, 2)/(scale(1)*scale(2))
   hess(2, 1) = hess(1, 2)
   cross = [moments(t, 4), moments(t, 5)]/scale
   lo = lower*scale
   hi = upper*scale
   have = .false.
   best_loss = 0.0_dp
   best = 0.0_dp
   do fixed = 1, 2
      free = 3 - fixed
      do k = 1, 2
         if (k == 1) then
            boundary = lo(fixed)
         else
            boundary = hi(fixed)
         end if
         if (.not. is_finite(boundary)) cycle
         cand(fixed) = boundary
         cand(free) = clip_nan(cross(free) - hess(free, fixed)*boundary, lo(free), hi(free))
         ! z @ hessian @ z - 2 cross @ z, first minimum wins (np.argmin)
         v = [cand(1)*hess(1, 1) + cand(2)*hess(2, 1), cand(1)*hess(1, 2) + cand(2)*hess(2, 2)]
         loss = (v(1)*cand(1) + v(2)*cand(2)) - 2.0_dp*(cross(1)*cand(1) + cross(2)*cand(2))
         if (.not. have .or. loss < best_loss) then
            have = .true.
            best_loss = loss
            best = cand
         end if
      end do
   end do
   do k = 1, 2
      bounded(t, k) = clip_nan(best(k)/scale(k), lower(k), upper(k))
   end do
end do
end function fit_bounded_joint_betas

subroutine adjust_returns_with_joint_unsmoothing(returns, factor_returns, corrected, span, &
   mean_adj_type, warmup_period, max_ar_coeff, min_ar_coeff, max_factor_beta, &
   min_factor_beta, apply_ewma_mean_smoother, phi1, beta1)
! adjust_returns_with_joint_unsmoothing: jointly EWMA-fit phi_1 (own lag) and beta_1 (lagged
! factor) under box bounds and unsmooth. Defaults: span 40, MEAN_ADJ_NONE, warmup 4,
! max_ar_coeff 0.75, min_ar_coeff 0.0, max_factor_beta 1.0, min_factor_beta 0.0, no smoother.
! phi1 / beta1 return the rolling coefficient panels (return_diagnostics).
real(dp), intent(in) :: returns(:, :), factor_returns(:)
real(dp), intent(out) :: corrected(:, :)
integer, intent(in), optional :: span, mean_adj_type, warmup_period
real(dp), intent(in), optional :: max_ar_coeff, min_ar_coeff, max_factor_beta, min_factor_beta
logical, intent(in), optional :: apply_ewma_mean_smoother
real(dp), intent(out), optional :: phi1(:, :), beta1(:, :)
integer :: mat, wp, nt, n, j, t, cnt
real(dp) :: sp, max_ar, lo_phi, lo_beta, hi_beta, lower(2), upper(2)
logical :: has_wp, smoother, seen
real(dp), allocatable :: r_lag_raw(:, :), f_lag_raw(:), y_adj(:, :), r_lag_adj(:, :), &
   f_lag_adj(:), x(:, :), yv(:), bt(:, :), ph(:, :), be(:, :), phl(:, :), bel(:, :), &
   one_minus(:, :), f_diff(:), num(:, :)
logical, allocatable :: joint_valid(:)

sp = 40.0_dp; if (present(span)) sp = real(span, dp)
mat = MEAN_ADJ_NONE; if (present(mean_adj_type)) mat = mean_adj_type
has_wp = .true.; wp = 4
if (present(warmup_period)) then
   has_wp = warmup_period >= 0
   wp = warmup_period
end if
max_ar = 0.75_dp; if (present(max_ar_coeff)) max_ar = max_ar_coeff
lo_phi = 0.0_dp; if (present(min_ar_coeff)) lo_phi = min_ar_coeff
hi_beta = 1.0_dp; if (present(max_factor_beta)) hi_beta = max_factor_beta
lo_beta = 0.0_dp; if (present(min_factor_beta)) lo_beta = min_factor_beta
smoother = .false.; if (present(apply_ewma_mean_smoother)) smoother = apply_ewma_mean_smoother
if (is_nan(lo_phi)) lo_phi = neg_inf()
if (is_nan(lo_beta)) lo_beta = neg_inf()
if (is_nan(hi_beta)) hi_beta = pos_inf()
if (sp <= 0.0_dp) call qis_error('span must be positive')
if (.not. (max_ar < 1.0_dp)) call qis_error('max_ar_coeff must be < 1 to keep 1 - phi_1 > 0')
lower = [lo_phi, lo_beta]
upper = [max_ar, hi_beta]
if (lower(1) == pos_inf() .or. lower(2) == pos_inf() .or. upper(2) == neg_inf() .or. &
   any(lower > upper)) call qis_error('coefficient bounds must be ordered and cannot contain NaN')

nt = size(returns, 1); n = size(returns, 2)
if (size(factor_returns) /= nt) call qis_error('factor_returns must be aligned to returns')
r_lag_raw = shift(returns, 1)
f_lag_raw = shift_1(factor_returns, 1)
if (mat /= MEAN_ADJ_NONE) then
   y_adj = compute_rolling_mean_adj(returns, mean_adj_type=mat, span=sp, init_type=INIT_ZERO)
   r_lag_adj = compute_rolling_mean_adj(r_lag_raw, mean_adj_type=mat, span=sp, &
      init_type=INIT_ZERO)
   f_lag_adj = compute_rolling_mean_adj(f_lag_raw, mean_adj_type=mat, span=sp, &
      init_type=INIT_ZERO)
else
   y_adj = returns
   r_lag_adj = r_lag_raw
   f_lag_adj = f_lag_raw
end if

allocate (ph(nt, n), be(nt, n), x(nt, 2), yv(nt), joint_valid(nt))
do j = 1, n
   x(:, 1) = r_lag_adj(:, j)
   x(:, 2) = f_lag_adj
   yv = y_adj(:, j)
   joint_valid = is_finite(yv) .and. is_finite(x(:, 1)) .and. is_finite(x(:, 2))
   ! every regression moment is updated from the same jointly observed rows
   where (.not. joint_valid)
      x(:, 1) = nan()
      x(:, 2) = nan()
      yv = nan()
   end where
   bt = fit_bounded_joint_betas(x, yv, sp, lower, upper)
   seen = .false.
   cnt = 0
   do t = 1, nt
      if (joint_valid(t)) then
         seen = .true.
         cnt = cnt + 1
      end if
      if (.not. is_nan(returns(t, j)) .and. seen) then
         ph(t, j) = bt(t, 1)
         be(t, j) = bt(t, 2)
      else
         ph(t, j) = nan()
         be(t, j) = nan()
      end if
      ! mask exactly warmup_period jointly observable coefficient dates
      if (has_wp .and. .not. (cnt > wp)) then
         ph(t, j) = nan()
         be(t, j) = nan()
      end if
   end do
end do

if (smoother) then
   ph = clip_nan(compute_ewm(ph, span=sp, init_type=INIT_ZERO), lo_phi, max_ar)
   be = clip_nan(compute_ewm(be, span=sp, init_type=INIT_ZERO), lo_beta, hi_beta)
end if

! lag the coefficients one period and invert with the raw levels
phl = shift(ph, 1)
bel = shift(be, 1)
one_minus = clip_nan(1.0_dp - phl, 1.0_dp - max_ar, pos_inf())
f_diff = factor_returns - f_lag_raw
num = (returns - phl*r_lag_raw) + bel*spread(f_diff, 2, n)
where (is_nan(returns))
   corrected = nan()
elsewhere
   corrected = num/one_minus
end where
if (present(phi1)) phi1 = ph
if (present(beta1)) beta1 = be

contains

function shift_1(v, k) result(w)
real(dp), intent(in) :: v(:)
integer, intent(in) :: k
real(dp) :: w(size(v))
real(dp) :: z(size(v), 1)
z = shift(reshape(v, [size(v), 1]), k)
w = z(:, 1)
end function shift_1

end subroutine adjust_returns_with_joint_unsmoothing

end module qis_joint_lag
