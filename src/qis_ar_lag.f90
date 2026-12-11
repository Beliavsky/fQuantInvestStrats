! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/unsmoothing/ar_lag.py: return unsmoothing of illiquid / appraisal-based
! NAV series with the rolling EWMA AR(q) engine (adjust_returns_with_ar and its shims) and the
! static Getmansky-Lo-Makarov (2004) AR(q) inversion (unsmooth_returns_glm).
!
! Conventions of this translation:
! - panels are x(t, n): rows = dates, columns = assets, NaN = missing.
! - Python None for warmup_period is an absent argument or a negative value; None for a real
!   bound (max_value_for_beta, min_value_for_beta) is an absent argument or NaN. This lets the
!   callers in qis_price_panel forward "None" as a value.
! - return_diagnostics=True corresponds to passing the optional betas / r2 outputs.
! - ValueError becomes qis_error (the pandas type / index checks of _validate_ar_inputs have
!   no equivalent and are skipped).
! - The static GLM fit (statsmodels AutoReg with a constant) is the OLS of r_t on
!   [1, r_{t-1}, ..., r_{t-q}] over the NaN-dropped series, solved by the pinv OLS of
!   qis_regression.
module qis_ar_lag
use qis_kinds, only: dp, nan, is_nan, is_finite, pos_inf, qis_error, str
use qis_np_ops, only: shift
use qis_ewm, only: compute_ewm, compute_ewm_xy_beta_tensor, compute_rolling_mean_adj, &
   set_warmup_nans, MEAN_ADJ_NONE, INIT_ZERO, NAN_FFILL
use qis_linalg, only: solve
use qis_regression, only: ols, ols_result, pinv
use qis_timeseries, only: tseries
use qis_returns, only: to_returns, returns_to_nav
implicit none
private
public :: INSUFFICIENT_DATA_NAN, INSUFFICIENT_DATA_RAISE, INSUFFICIENT_DATA_PASSTHROUGH, &
   TENSOR_DEFAULT_WARMUP, WARMUP_NONE_MIN_OBS_OFFSET, DENOM_FLOOR, &
   min_obs_for_ar_unsmoothing, active_set_nonneg, rolling_nonneg_betas, &
   adjust_returns_with_ar, unsmooth_returns_ar1_ewma, compute_ar_unsmoothed_prices, &
   compute_ar1_unsmoothed_prices, glm_unsmoothing_diagnostics, unsmooth_returns_glm, &
   clip_nan, ewma_r2, sorted_unique_index

! InsufficientData
integer, parameter :: INSUFFICIENT_DATA_NAN = 1          ! 'nan'
integer, parameter :: INSUFFICIENT_DATA_RAISE = 2        ! 'raise'
integer, parameter :: INSUFFICIENT_DATA_PASSTHROUGH = 3  ! 'passthrough'
! compute_ewm_xy_beta_tensor's own default when warmup_period is None
integer, parameter :: TENSOR_DEFAULT_WARMUP = 20
integer, parameter :: WARMUP_NONE_MIN_OBS_OFFSET = 3
! the inversion denominator 1 - theta_sum must stay above this floor
real(dp), parameter :: DENOM_FLOOR = 1.0e-8_dp

! GLMUnsmoothingDiagnostics
type :: glm_unsmoothing_diagnostics
   real(dp), allocatable :: theta(:)
   real(dp) :: theta_sum = 0.0_dp, vol_inflation_factor = 0.0_dp
   integer :: ar_order = 0
   logical :: is_severe = .false.
end type glm_unsmoothing_diagnostics

contains

! ============================================================ helpers

elemental real(dp) function clip_nan(x, lo, hi) result(y)
! pandas clip(lower=lo, upper=hi) with nan bounds meaning no bound; nan values stay nan
real(dp), intent(in) :: x, lo, hi
logical :: below, above
below = x < lo
above = x > hi
if (below) then
   y = lo
else if (above) then
   y = hi
else
   y = x
end if
end function clip_nan

function ewma_r2(y_adj, fitted, span) result(r2)
! the EWMA R^2 of the diagnostics: 1 - ewm(resid^2) / ewm(y^2) where ewm(y^2) > 0, clipped
! to [0, 1] (compute_ewm with its default X0 seed)
real(dp), intent(in) :: y_adj(:, :), fitted(:, :), span
real(dp) :: r2(size(y_adj, 1), size(y_adj, 2))
real(dp) :: rv(size(y_adj, 1), size(y_adj, 2)), yv(size(y_adj, 1), size(y_adj, 2))
rv = compute_ewm((y_adj - fitted)**2, span=span)
yv = compute_ewm(y_adj**2, span=span)
where (yv > 0.0_dp)
   r2 = clip_nan(1.0_dp - rv/yv, 0.0_dp, 1.0_dp)
elsewhere
   r2 = nan()
end where
end function ewma_r2

logical function has_value(x)
! optional real bound given and not nan (Python value not None)
real(dp), intent(in), optional :: x
has_value = .false.
if (present(x)) has_value = .not. is_nan(x)
end function has_value

logical function has_warmup(w)
! optional warmup given and non-negative (Python value not None)
integer, intent(in), optional :: w
has_warmup = .false.
if (present(w)) has_warmup = w >= 0
end function has_warmup

function sorted_unique_index(s) result(u)
! positions of the sorted unique values of a string array (pandas groupby key order)
character(len=*), intent(in) :: s(:)
integer, allocatable :: u(:)
integer :: idx(size(s)), i, k, m, tmp
m = 0
do i = 1, size(s)
   if (any(s(1:i - 1) == s(i))) cycle
   m = m + 1
   idx(m) = i
end do
do i = 2, m
   k = i
   do while (k > 1)
      if (.not. (s(idx(k)) < s(idx(k - 1)))) exit
      tmp = idx(k); idx(k) = idx(k - 1); idx(k - 1) = tmp
      k = k - 1
   end do
end do
u = idx(1:m)
end function sorted_unique_index

function sorted_unique_ints(s) result(u)
! sorted unique values of an integer array
integer, intent(in) :: s(:)
integer, allocatable :: u(:)
integer :: i, k
allocate (u(0))
do i = 1, size(s)
   if (any(u == s(i))) cycle
   k = count(u < s(i))
   u = [u(1:k), s(i), u(k + 1:)]
end do
end function sorted_unique_ints

! ============================================================ AR(q) engine

integer function min_obs_for_ar_unsmoothing(ar_order, warmup_period, non_negative) result(m)
! min_obs_for_ar_unsmoothing: minimum number of rows for which AR(q) unsmoothing yields output;
! warmup_period absent or negative = None
integer, intent(in) :: ar_order
integer, intent(in), optional :: warmup_period
logical, intent(in), optional :: non_negative
logical :: nn
nn = .false.
if (present(non_negative)) nn = non_negative
if (ar_order < 1) call qis_error('ar_order must be >= 1, got '//str(ar_order))
if (ar_order == 1) then
   m = 3
   if (has_warmup(warmup_period)) m = 3 + warmup_period
   return
end if
if (.not. has_warmup(warmup_period)) then
   if (nn) then
      m = ar_order + 2
   else
      m = max(TENSOR_DEFAULT_WARMUP + WARMUP_NONE_MIN_OBS_OFFSET, ar_order + 2)
   end if
   return
end if
m = max(ar_order, warmup_period + 1) + warmup_period + 2
end function min_obs_for_ar_unsmoothing

function active_set_nonneg(sxx, sxy, tol, ridge) result(cand)
! _active_set_nonneg: deadzone non-negative solve of min 0.5 b'Sxx b - Sxy'b; a lag is dropped
! (forced to zero) only while its coefficient is below -tol, most negative first
real(dp), intent(in) :: sxx(:, :), sxy(:)
real(dp), intent(in), optional :: tol, ridge
real(dp) :: cand(size(sxy))
real(dp) :: a(size(sxy), size(sxy)), t, rg, tr, worst
real(dp), allocatable :: bf(:, :), sub(:, :)
logical :: free(size(sxy)), ok
integer, allocatable :: idx(:)
integer :: q, i, it, iworst
t = 0.0_dp
if (present(tol)) t = tol
rg = 1.0e-10_dp
if (present(ridge)) rg = ridge
q = size(sxy)
tr = 0.0_dp
do i = 1, q
   tr = tr + sxx(i, i)
end do
a = sxx
do i = 1, q
   a(i, i) = a(i, i) + rg*(tr/q + rg)
end do
free = .true.
do it = 1, q + 1
   cand = 0.0_dp
   if (.not. any(free)) return
   idx = pack([(i, i=1, q)], free)
   sub = a(idx, idx)
   bf = solve(sub, reshape(sxy(idx), [size(idx), 1]), ok)
   if (.not. ok) bf = matmul(pinv(sub), reshape(sxy(idx), [size(idx), 1]))
   cand(idx) = bf(:, 1)
   iworst = 0
   worst = 0.0_dp
   do i = 1, q
      if (.not. free(i)) cycle
      if (cand(i) < -t) then
         if (iworst == 0 .or. cand(i) < worst) then
            iworst = i
            worst = cand(i)
         end if
      end if
   end do
   if (iworst == 0) return
   free(iworst) = .false.
end do
cand = 0.0_dp
end function active_set_nonneg

subroutine rolling_nonneg_betas(x_lags, y_adj, span, warmup_period, betas, tol)
! _rolling_nonneg_betas: per-period deadzone non-negative AR(q) betas from the EWMA moments
! ewm(x_i x_j) and ewm(x_i y) (compute_ewm, default X0 seed) of one asset;
! x_lags(t, q), y_adj(t), betas(t, q); warmup_period absent or negative = None
real(dp), intent(in) :: x_lags(:, :), y_adj(:), span
integer, intent(in), optional :: warmup_period
real(dp), intent(out) :: betas(:, :)
real(dp), intent(in), optional :: tol
real(dp), allocatable :: sxx(:, :, :), sxy(:, :), am(:, :), bv(:)
integer :: q, nt, i, j, t, wp
logical :: ok
real(dp) :: tl
tl = 0.0_dp
if (present(tol)) tl = tol
q = size(x_lags, 2)
nt = size(x_lags, 1)
wp = -1
if (has_warmup(warmup_period)) wp = warmup_period
allocate (sxx(nt, q, q), sxy(nt, q), am(q, q), bv(q))
do i = 1, q
   do j = 1, q
      sxx(:, i, j) = compute_ewm(x_lags(:, i)*x_lags(:, j), span=span)
   end do
   sxy(:, i) = compute_ewm(x_lags(:, i)*y_adj, span=span)
end do
betas = nan()
do t = 1, nt
   if (t - 1 <= wp) cycle
   am = sxx(t, :, :)
   if (.not. all(is_finite(am))) cycle
   bv = sxy(t, :)
   ok = all(is_finite(bv))
   if (ok) ok = minval([(am(i, i), i=1, q)]) > 1.0e-12_dp
   if (.not. ok) cycle
   betas(t, :) = active_set_nonneg(am, bv, tl)
end do
end subroutine rolling_nonneg_betas

subroutine adjust_returns_with_ar(returns, unsmoothed, ar_order, span, mean_adj_type, &
   warmup_period, max_value_for_beta, min_value_for_beta, apply_ewma_mean_smoother, &
   non_negative, non_negative_tol, insufficient_data, check_denominator, validate_inputs, &
   betas, r2)
! adjust_returns_with_ar: unsmooth returns(t, n) with a rolling EWMA AR(q) beta vector,
! r_true_t = (r_t - sum_i b_{i,t-1} r_{t-i}) / (1 - sum_i b_{i,t-1}), the beta vector rescaled
! so that its sum stays in [min_value_for_beta, max_value_for_beta]. Passing betas / r2
! (return_diagnostics) returns the applied theta_sum and the EWMA R^2 of the fit.
! Defaults: ar_order 1, span 40, MEAN_ADJ_NONE, warmup 4, max 0.75, min 0.0.
real(dp), intent(in) :: returns(:, :)
real(dp), intent(out) :: unsmoothed(:, :)
integer, intent(in), optional :: ar_order, span, mean_adj_type, warmup_period, &
   insufficient_data
real(dp), intent(in), optional :: max_value_for_beta, min_value_for_beta, non_negative_tol
logical, intent(in), optional :: apply_ewma_mean_smoother, non_negative, check_denominator, &
   validate_inputs
real(dp), intent(out), optional :: betas(:, :), r2(:, :)
integer :: q, mat, wp, ins, nt, n, i, j, t, min_obs, tensor_wp
real(dp) :: sp, hi, lo, nn_tol
logical :: smoother, nn, chk, val, has_wp, any_clip
real(dp), allocatable :: lags_raw(:, :, :), x_lags(:, :, :), y_adj(:, :), b(:, :, :), &
   bt(:, :, :), ts(:, :), scale(:, :), num(:, :), den(:, :), bl(:, :, :), fitted(:, :), &
   xcol(:, :), bcol(:, :)
logical, allocatable :: skipped(:)

q = 1; if (present(ar_order)) q = ar_order
sp = 40.0_dp; if (present(span)) sp = real(span, dp)
mat = MEAN_ADJ_NONE; if (present(mean_adj_type)) mat = mean_adj_type
has_wp = .true.; wp = 4
if (present(warmup_period)) then
   has_wp = warmup_period >= 0
   wp = warmup_period
end if
hi = 0.75_dp; if (present(max_value_for_beta)) hi = max_value_for_beta
lo = 0.0_dp; if (present(min_value_for_beta)) lo = min_value_for_beta
smoother = .false.; if (present(apply_ewma_mean_smoother)) smoother = apply_ewma_mean_smoother
nn = .false.; if (present(non_negative)) nn = non_negative
nn_tol = 0.0_dp; if (present(non_negative_tol)) nn_tol = non_negative_tol
ins = INSUFFICIENT_DATA_NAN; if (present(insufficient_data)) ins = insufficient_data
chk = .true.; if (present(check_denominator)) chk = check_denominator
val = .true.; if (present(validate_inputs)) val = validate_inputs
nt = size(returns, 1); n = size(returns, 2)

if (val) then
   if (nt == 0 .or. n == 0) call qis_error('returns is empty')
   if (q < 1) call qis_error('ar_order must be >= 1, got '//str(q))
   if (sp < 1.0_dp) call qis_error('span must be >= 1')
   if (.not. is_nan(lo) .and. .not. is_nan(hi) .and. lo > hi) &
      call qis_error('min_value_for_beta exceeds max_value_for_beta')
   if (nn_tol < 0.0_dp) call qis_error('non_negative_tol must be >= 0')
else if (q < 1) then
   call qis_error('ar_order must be >= 1, got '//str(q))
end if

if (has_wp) then
   min_obs = min_obs_for_ar_unsmoothing(q, wp, nn)
else
   min_obs = min_obs_for_ar_unsmoothing(q, non_negative=nn)
end if
if (ins == INSUFFICIENT_DATA_RAISE .and. nt < min_obs) call qis_error('AR('//str(q)// &
   ') unsmoothing needs '//str(min_obs)//' rows, got '//str(nt)// &
   '. every column would come out all-NaN')

allocate (lags_raw(nt, n, q), x_lags(nt, n, q), b(nt, n, q))
do i = 1, q
   lags_raw(:, :, i) = shift(returns, i)
end do
if (mat /= MEAN_ADJ_NONE) then
   y_adj = compute_rolling_mean_adj(returns, mean_adj_type=mat, span=sp, init_type=INIT_ZERO)
   do i = 1, q
      x_lags(:, :, i) = compute_rolling_mean_adj(lags_raw(:, :, i), mean_adj_type=mat, &
         span=sp, init_type=INIT_ZERO)
   end do
else
   y_adj = returns
   x_lags = lags_raw
end if

! per-asset rolling q x q EWMA regression of r_t on [r_{t-1}, ..., r_{t-q}]
allocate (xcol(nt, q), bcol(nt, q))
do j = 1, n
   xcol = x_lags(:, j, :)
   if (nn) then
      if (q == 1) then
         call rolling_nonneg_betas(xcol, y_adj(:, j), sp, betas=bcol, tol=nn_tol)
      else if (has_wp) then
         call rolling_nonneg_betas(xcol, y_adj(:, j), sp, wp, bcol, nn_tol)
      else
         call rolling_nonneg_betas(xcol, y_adj(:, j), sp, betas=bcol, tol=nn_tol)
      end if
      b(:, j, :) = bcol
   else
      if (q == 1) then
         tensor_wp = -1
      else if (has_wp) then
         tensor_wp = wp
      else
         tensor_wp = TENSOR_DEFAULT_WARMUP
      end if
      bt = compute_ewm_xy_beta_tensor(xcol, y_adj(:, j:j), span=sp, warmup_period=tensor_wp, &
         is_x_correlated=(q > 1), nan_backfill=NAN_FFILL)
      b(:, j, :) = bt(:, :, 1)
   end if
end do

! clip on the sum, rescaling the vector to preserve its direction
any_clip = .not. is_nan(hi) .or. .not. is_nan(lo)
if (any_clip) then
   ts = sum_lags(b)
   allocate (scale(nt, n))
   where (abs(ts) > 1.0e-12_dp)
      scale = clip_nan(ts, lo, hi)/ts
   elsewhere
      scale = 1.0_dp
   end where
   do i = 1, q
      b(:, :, i) = b(:, :, i)*scale
   end do
end if

if (has_wp) then
   do i = 1, q
      b(:, :, i) = set_warmup_nans(b(:, :, i), wp)
   end do
end if

if (smoother) then
   do i = 1, q
      b(:, :, i) = compute_ewm(b(:, :, i), span=sp, init_type=INIT_ZERO)
   end do
end if

! invert the AR(q) smoothing with the lagged betas
allocate (bl(nt, n, q))
do i = 1, q
   bl(:, :, i) = shift(b(:, :, i), 1)
end do
num = returns
do i = 1, q
   num = num - lags_raw(:, :, i)*bl(:, :, i)
end do
den = 1.0_dp - sum_lags(bl)
if (chk) then
   do j = 1, n
      do t = 1, nt
         if (den(t, j) <= DENOM_FLOOR) call qis_error('inversion denominator 1 - theta_sum <= '// &
            '1e-8 for column '//str(j)//' at row '//str(t)//'. the unsmoothed series would '// &
            'flip sign. set max_value_for_beta below 1.0 or pass check_denominator=.false.')
      end do
   end do
end if
unsmoothed = num/den

allocate (skipped(n))
skipped = .false.
if (ins /= INSUFFICIENT_DATA_NAN) then
   do j = 1, n
      skipped(j) = .not. any(.not. is_nan(unsmoothed(:, j)))
   end do
   if (any(skipped) .and. ins == INSUFFICIENT_DATA_RAISE) call qis_error('AR('//str(q)// &
      ') unsmoothing produced no finite observation for '//str(count(skipped))//' columns')
   do j = 1, n
      if (skipped(j)) unsmoothed(:, j) = returns(:, j)
   end do
end if

if (present(betas) .or. present(r2)) then
   if (present(betas)) then
      betas = sum_lags(b)
      do j = 1, n
         if (skipped(j)) betas(:, j) = 0.0_dp
      end do
   end if
   if (present(r2)) then
      fitted = b(:, :, 1)*x_lags(:, :, 1)
      do i = 2, q
         fitted = fitted + b(:, :, i)*x_lags(:, :, i)
      end do
      r2 = ewma_r2(y_adj, fitted, sp)
      do j = 1, n
         if (skipped(j)) r2(:, j) = nan()
      end do
   end if
end if

contains

function sum_lags(a) result(s)
! python sum() over the lag list: ((0 + a_1) + a_2) + ...
real(dp), intent(in) :: a(:, :, :)
real(dp) :: s(size(a, 1), size(a, 2))
integer :: k
s = a(:, :, 1)
do k = 2, size(a, 3)
   s = s + a(:, :, k)
end do
end function sum_lags

end subroutine adjust_returns_with_ar

subroutine unsmooth_returns_ar1_ewma(returns, unsmoothed, betas, r2, span, mean_adj_type, &
   warmup_period, max_value_for_beta, min_value_for_beta, apply_ewma_mean_smoother, &
   non_negative, non_negative_tol, insufficient_data)
! unsmooth_returns_ar1_ewma: adjust_returns_with_ar with ar_order=1 and diagnostics
real(dp), intent(in) :: returns(:, :)
real(dp), intent(out) :: unsmoothed(:, :), betas(:, :), r2(:, :)
integer, intent(in), optional :: span, mean_adj_type, warmup_period, insufficient_data
real(dp), intent(in), optional :: max_value_for_beta, min_value_for_beta, non_negative_tol
logical, intent(in), optional :: apply_ewma_mean_smoother, non_negative
call adjust_returns_with_ar(returns, unsmoothed, 1, span, mean_adj_type, warmup_period, &
   max_value_for_beta, min_value_for_beta, apply_ewma_mean_smoother, non_negative, &
   non_negative_tol, insufficient_data, betas=betas, r2=r2)
end subroutine unsmooth_returns_ar1_ewma

subroutine compute_ar_unsmoothed_prices(prices, freq, navs, unsmoothed, betas, r2, ar_order, &
   span, mean_adj_type, warmup_period, max_value_for_beta, min_value_for_beta, &
   apply_ewma_mean_smoother, non_negative, non_negative_tol, is_log_returns, insufficient_data)
! compute_ar_unsmoothed_prices: prices -> returns at freq -> adjust_returns_with_ar -> navs.
! freq(:) holds one pandas frequency for all assets (size 1) or one per asset (the
! mixed-frequency Series): assets are grouped by frequency (sorted) and the results joined on
! the sorted union of the sampled dates. Outputs are tseries on the sampled dates.
! Defaults: ar_order 1, span 40, warmup 4, max 0.75, min 0.0, is_log_returns .true.
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: freq(:)
type(tseries), intent(out) :: navs, unsmoothed, betas, r2
integer, intent(in), optional :: ar_order, span, mean_adj_type, warmup_period, &
   insufficient_data
real(dp), intent(in), optional :: max_value_for_beta, min_value_for_beta, non_negative_tol
logical, intent(in), optional :: apply_ewma_mean_smoother, non_negative, is_log_returns
logical :: is_log
type(tseries) :: sub, y
type(tseries), allocatable :: gu(:), gb(:), gr(:)
integer, allocatable :: groups(:)
integer, allocatable :: cols(:), dates(:)
integer :: g, i, k, n, ng
is_log = .true.; if (present(is_log_returns)) is_log = is_log_returns
n = size(prices%x, 2)
if (size(freq) /= 1 .and. size(freq) /= n) &
   call qis_error('freq must hold one frequency or one per asset')
if (size(freq) == 1) then
   y = to_returns(prices, freq=trim(freq(1)), drop_first=.false., is_log_returns=is_log)
   call run_group(y, unsmoothed, betas, r2)
else
   ! assets grouped by frequency in sorted order (Series.groupby), joined with
   ! pd.concat(axis=1, sort=True) on the sorted union of the dates, columns in prices order
   groups = sorted_unique_index(freq)
   ng = size(groups)
   allocate (gu(ng), gb(ng), gr(ng))
   dates = [integer ::]
   do g = 1, ng
      cols = pack([(i, i=1, n)], freq == freq(groups(g)))
      sub%dates = prices%dates; sub%x = prices%x(:, cols); sub%names = prices%names(cols)
      y = to_returns(sub, freq=trim(freq(groups(g))), drop_first=.false., is_log_returns=is_log)
      call run_group(y, gu(g), gb(g), gr(g))
      dates = [dates, y%dates]
   end do
   dates = sorted_unique_ints(dates)
   unsmoothed%dates = dates; unsmoothed%names = prices%names
   allocate (unsmoothed%x(size(dates), n))
   unsmoothed%x = nan()
   betas = unsmoothed; r2 = unsmoothed
   do g = 1, ng
      cols = pack([(i, i=1, n)], freq == freq(groups(g)))
      do i = 1, size(gu(g)%dates)
         k = findloc(dates, gu(g)%dates(i), dim=1)
         unsmoothed%x(k, cols) = gu(g)%x(i, :)
         betas%x(k, cols) = gb(g)%x(i, :)
         r2%x(k, cols) = gr(g)%x(i, :)
      end do
   end do
end if
if (is_log) unsmoothed%x = expm1_nan(unsmoothed%x)
navs = unsmoothed
navs%x = returns_to_nav(unsmoothed%x)

contains

subroutine run_group(yr, u, b, r)
type(tseries), intent(in) :: yr
type(tseries), intent(out) :: u, b, r
u = yr; b = yr; r = yr
call adjust_returns_with_ar(yr%x, u%x, ar_order, span, mean_adj_type, warmup_period, &
   max_value_for_beta, min_value_for_beta, apply_ewma_mean_smoother, non_negative, &
   non_negative_tol, insufficient_data, betas=b%x, r2=r%x)
end subroutine run_group

elemental real(dp) function expm1_nan(v)
! numpy expm1 with an accurate small-argument branch
real(dp), intent(in) :: v
if (is_nan(v)) then
   expm1_nan = v
else if (abs(v) < 1.0e-5_dp) then
   expm1_nan = v + 0.5_dp*v*v + v*v*v/6.0_dp
else
   expm1_nan = exp(v) - 1.0_dp
end if
end function expm1_nan

end subroutine compute_ar_unsmoothed_prices

subroutine compute_ar1_unsmoothed_prices(prices, freq, navs, unsmoothed, betas, r2, span, &
   mean_adj_type, warmup_period, max_value_for_beta, min_value_for_beta, non_negative, &
   non_negative_tol, is_log_returns, insufficient_data)
! compute_ar1_unsmoothed_prices: compute_ar_unsmoothed_prices with ar_order=1
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: freq(:)
type(tseries), intent(out) :: navs, unsmoothed, betas, r2
integer, intent(in), optional :: span, mean_adj_type, warmup_period, insufficient_data
real(dp), intent(in), optional :: max_value_for_beta, min_value_for_beta, non_negative_tol
logical, intent(in), optional :: non_negative, is_log_returns
call compute_ar_unsmoothed_prices(prices, freq, navs, unsmoothed, betas, r2, 1, span, &
   mean_adj_type, warmup_period, max_value_for_beta, min_value_for_beta, &
   non_negative=non_negative, non_negative_tol=non_negative_tol, &
   is_log_returns=is_log_returns, insufficient_data=insufficient_data)
end subroutine compute_ar1_unsmoothed_prices

! ============================================================ static GLM

subroutine unsmooth_returns_glm(returns, unsmoothed, ar_order, theta, diagnostics)
! unsmooth_returns_glm: static Getmansky-Lo-Makarov AR(q) unsmoothing of each column,
! r*_t = (r_t - sum_i theta_i r_{t-i}) / (1 - sum_i theta_i). theta (fixed weights, the same
! for every column) replaces the per-column AR(q) fit; the first q rows stay raw and a row with
! a missing lag is nan. diagnostics(n) are the per-column GLMUnsmoothingDiagnostics.
real(dp), intent(in) :: returns(:, :)
real(dp), intent(out) :: unsmoothed(:, :)
integer, intent(in), optional :: ar_order
real(dp), intent(in), optional :: theta(:)
type(glm_unsmoothing_diagnostics), intent(out), optional :: diagnostics(:)
real(dp), allocatable :: th(:), clean(:), exog(:, :)
type(ols_result) :: fit
real(dp) :: ts, denom, corr
integer :: q, j, t, i, nc
logical :: bad
q = 3; if (present(ar_order)) q = ar_order
if (present(theta)) then
   if (size(theta) == 0) call qis_error('theta must be a scalar or a 1-d array of weights')
   if (.not. all(is_finite(theta))) call qis_error('theta must be finite')
   if (abs(1.0_dp - sum(theta)) < 1.0e-10_dp) &
      call qis_error('theta sums to 1, the inversion is singular')
   q = size(theta)
end if
unsmoothed = returns
do j = 1, size(returns, 2)
   if (present(theta)) then
      th = theta
   else
      clean = pack(returns(:, j), .not. is_nan(returns(:, j)))
      nc = size(clean)
      if (nc < 4*q) call qis_error('insufficient observations: '//str(nc)//' returns for AR('// &
         str(q)//') (need at least '//str(4*q)//')')
      allocate (exog(nc - q, q + 1))
      exog(:, 1) = 1.0_dp
      do i = 1, q
         exog(:, i + 1) = clean(q + 1 - i:nc - i)
      end do
      fit = ols(clean(q + 1:nc), exog)
      th = fit%params(2:)
      deallocate (exog)
   end if
   ts = 0.0_dp
   do i = 1, q
      ts = ts + th(i)
   end do
   denom = 1.0_dp - ts
   if (present(diagnostics)) then
      diagnostics(j)%theta = th
      diagnostics(j)%theta_sum = ts
      diagnostics(j)%ar_order = q
      diagnostics(j)%is_severe = abs(ts) > 0.95_dp
      if (ts < 1.0_dp) then
         diagnostics(j)%vol_inflation_factor = 1.0_dp/(1.0_dp - ts)
      else
         diagnostics(j)%vol_inflation_factor = pos_inf()
      end if
   end if
   if (abs(denom) < 1.0e-10_dp) then
      if (present(diagnostics)) then
         diagnostics(j)%vol_inflation_factor = pos_inf()
         diagnostics(j)%is_severe = .true.
      end if
      cycle
   end if
   do t = q + 1, size(returns, 1)
      if (is_nan(returns(t, j))) cycle
      corr = 0.0_dp
      bad = .false.
      do i = 1, q
         if (is_nan(returns(t - i, j))) then
            bad = .true.
            exit
         end if
         corr = corr + th(i)*returns(t - i, j)
      end do
      if (bad) then
         unsmoothed(t, j) = nan()
      else
         unsmoothed(t, j) = (returns(t, j) - corr)/denom
      end if
   end do
end do
end subroutine unsmooth_returns_glm

end module qis_ar_lag
