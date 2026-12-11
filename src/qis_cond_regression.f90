! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the numeric fits of qis/plots/derived/regime_scatter.py (estimate_cond_regression:
! regime-conditional betas by one OLS of each asset on the regime-split benchmark returns) and
! of qis/plots/scatter.py (estimate_classification_scatter: per-bucket OLS predictions over a
! grid). Plotting, colours, the printed summaries and regmodel_out_dict are not translated.
!
! Regime classification as in qis_regime_classifier: 0-based codes, -1 unclassified; the
! classifier is the selector regime_classifier (RC_RETURNS_QUANTILES default,
! RC_POSITIVE_NEGATIVE, RC_VOLS_QUANTILES) with its constructor arguments freq, return_type,
! q / q_int.
module qis_cond_regression
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_np_ops, only: argsort
use qis_timeseries, only: tseries
use qis_regression, only: ols_result, ols, get_ols_x
use qis_regime_classifier, only: RC_RETURNS_QUANTILES, RC_POSITIVE_NEGATIVE, &
   RC_VOLS_QUANTILES, returns_quantiles_sampled_returns_with_regime_id, &
   positive_negative_sampled_returns_with_regime_id, vols_quantiles_sampled_returns_with_regime_id
use qis_df_cut, only: add_quantile_classification
implicit none
private
public :: cond_regression_t, estimate_cond_regression, estimate_cond_regression_sampled, &
   estimate_classification_scatter

! estimate_cond_regression output: one row per regressed asset
type :: cond_regression_t
   integer, allocatable :: asset_index(:)   ! column of each row in the sampled returns
   integer :: num_regimes = 0
   logical :: is_add_alpha = .false.
   ! params(n_assets, k): the regime betas in regime order, then (is_add_alpha) the regime
   ! alphas 'Alpha_<id>'
   real(dp), allocatable :: params(:, :)
   real(dp), allocatable :: resid_var(:)    ! 'An var resid' = mse_resid (not annualised)
   real(dp), allocatable :: r2(:)           ! 'R2' = rsquared_adj
end type cond_regression_t

contains

function estimate_cond_regression_sampled(x, regime_id, num_regimes, benchmark, drop_benchmark, &
   min_period, is_add_alpha) result(r)
! numeric core of estimate_cond_regression on sampled returns x(t, n) with regime codes:
! rows with all returns missing and no regime are dropped; the regressors are the benchmark
! return in its regime column and 0 elsewhere (plus regime dummies with is_add_alpha); each
! asset (all columns, without the benchmark if drop_benchmark, default .true.) is fitted by OLS
! on its non-missing classified rows. An all-NaN asset or fewer than min_period (default 0)
! valid returns gives NaN (an all-NaN first asset is an error, as in Python).
! Python raises a KeyError for a valid asset return in an unclassified period; here such
! periods are left out of the fit
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: regime_id(:), num_regimes, benchmark
logical, intent(in), optional :: drop_benchmark, is_add_alpha
integer, intent(in), optional :: min_period
type(cond_regression_t) :: r
logical :: db, aa, keep(size(x, 1)), valid(size(x, 1))
integer :: mp, k, j, i, s, nk, nv, na
real(dp), allocatable :: xm(:, :)
type(ols_result) :: res
db = .true.; aa = .false.; mp = 0
if (present(drop_benchmark)) db = drop_benchmark
if (present(is_add_alpha)) aa = is_add_alpha
if (present(min_period)) mp = min_period
r%num_regimes = num_regimes
r%is_add_alpha = aa
nk = num_regimes
if (aa) nk = 2*num_regimes
do i = 1, size(x, 1)
   keep(i) = regime_id(i) >= 0 .or. any(.not. is_nan(x(i, :)))
end do
allocate (xm(size(x, 1), nk))
xm = 0.0_dp
do i = 1, size(x, 1)
   s = regime_id(i)
   if (s < 0) cycle
   if (.not. is_nan(x(i, benchmark))) xm(i, s + 1) = x(i, benchmark)
   if (aa) xm(i, num_regimes + s + 1) = 1.0_dp
end do
if (db) then
   r%asset_index = pack([(j, j=1, size(x, 2))], [(j /= benchmark, j=1, size(x, 2))])
else
   r%asset_index = [(j, j=1, size(x, 2))]
end if
na = size(r%asset_index)
allocate (r%params(na, nk), r%resid_var(na), r%r2(na))
do k = 1, na
   j = r%asset_index(k)
   valid = keep .and. .not. is_nan(x(:, j))
   nv = count(valid)
   if (nv == 0) then
      if (k == 1) call qis_error('Benchmark has all NaN returns - invalid specification')
      r%params(k, :) = nan(); r%resid_var(k) = nan(); r%r2(k) = nan()
   else if (nv < mp) then
      r%params(k, :) = nan(); r%resid_var(k) = nan(); r%r2(k) = nan()
   else
      valid = valid .and. regime_id >= 0
      res = ols(pack(x(:, j), valid), xm(pack([(i, i=1, size(x, 1))], valid), :))
      r%params(k, :) = res%params
      r%resid_var(k) = res%scale
      r%r2(k) = res%rsquared_adj
   end if
end do
end function estimate_cond_regression_sampled

function estimate_cond_regression(prices, benchmark, regime_classifier, freq, return_type, q, &
   q_int, drop_benchmark, min_period, is_add_alpha, num_regimes) result(r)
! estimate_cond_regression: regime classifier on prices (default BenchmarkReturnsQuantilesRegime
! with freq 'QE' and the one-sigma q), then estimate_cond_regression_sampled. num_regimes
! returns the number of regimes of the classifier
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark
integer, intent(in), optional :: regime_classifier, return_type, q_int, min_period
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: q(:)
logical, intent(in), optional :: drop_benchmark, is_add_alpha
integer, intent(out), optional :: num_regimes
type(cond_regression_t) :: r
type(tseries) :: sr
integer, allocatable :: rid(:)
integer :: rc, nr, jb, j
rc = RC_RETURNS_QUANTILES
if (present(regime_classifier)) rc = regime_classifier
select case (rc)
case (RC_RETURNS_QUANTILES)
   call returns_quantiles_sampled_returns_with_regime_id(prices, benchmark, sr, rid, freq=freq, &
      return_type=return_type, q=q, q_int=q_int)
   if (present(q_int)) then
      nr = q_int
   else if (present(q)) then
      nr = size(q) - 1
   else
      nr = 3
   end if
case (RC_POSITIVE_NEGATIVE)
   call positive_negative_sampled_returns_with_regime_id(prices, benchmark, sr, rid, freq=freq, &
      return_type=return_type)
   nr = 2
case (RC_VOLS_QUANTILES)
   call vols_quantiles_sampled_returns_with_regime_id(prices, benchmark, sr, rid, freq=freq, &
      return_type=return_type, q=q_int)
   nr = 4
   if (present(q_int)) nr = q_int
case default
   call qis_error('estimate_cond_regression: unknown regime_classifier '//str(rc))
end select
jb = 0
do j = 1, size(sr%names)
   if (trim(sr%names(j)) == trim(benchmark)) jb = j
end do
if (present(num_regimes)) num_regimes = nr
r = estimate_cond_regression_sampled(sr%x, rid, nr, jb, drop_benchmark, min_period, &
   is_add_alpha)
end function estimate_cond_regression

subroutine estimate_classification_scatter(x, y, x_pred, y_pred, num_buckets, bins, order, &
   fit_intercept)
! estimate_classification_scatter: buckets of x by add_quantile_classification (num_buckets
! quantile buckets, else the bins with infinite outer bins), an OLS of y on
! get_ols_x(x, order, fit_intercept) per bucket (order default 1, fit_intercept default
! .false.), predicted on the points of np.linspace(min x, max x, 200) in [min, max) of the
! bucket; the predictions of all buckets sorted by x. Python's statsmodels predict on the raw
! grid only works for a one-column design (the defaults); here the grid is expanded by
! get_ols_x, which is identical in that case. Unclassified (NaN) x are left out
real(dp), intent(in) :: x(:), y(:)
real(dp), allocatable, intent(out) :: x_pred(:), y_pred(:)
integer, intent(in), optional :: num_buckets, order
real(dp), intent(in), optional :: bins(:)
logical, intent(in), optional :: fit_intercept
integer, allocatable :: codes(:), perm(:)
real(dp) :: x_range(200), step, lo, hi, xmin, xmax
real(dp), allocatable :: xs(:), ys(:), xh(:), yh(:), xp(:), yp(:)
logical :: fi, m(size(x))
integer :: o, b, i
type(ols_result) :: res
o = 1
if (present(order)) o = order
fi = .false.
if (present(fit_intercept)) fi = fit_intercept
call add_quantile_classification(x, codes, num_buckets=num_buckets, bins=bins)
xmin = minval(x, mask=.not. is_nan(x))
xmax = maxval(x, mask=.not. is_nan(x))
step = (xmax - xmin)/199.0_dp
do i = 1, 200
   x_range(i) = real(i - 1, dp)*step + xmin
end do
x_range(200) = xmax
allocate (xp(0), yp(0))
do b = 0, maxval(codes)
   m = codes == b
   if (.not. any(m)) cycle
   xs = pack(x, m)
   ys = pack(y, m)
   perm = argsort(xs)
   xs = xs(perm)
   ys = ys(perm)
   res = ols(ys, get_ols_x(xs, o, fi))
   lo = xs(1)
   hi = xs(size(xs))
   xh = pack(x_range, x_range >= lo .and. x_range < hi)
   if (size(xh) == 0) cycle
   yh = matmul(get_ols_x(xh, o, fi), res%params)
   xp = [xp, xh]
   yp = [yp, yh]
end do
perm = argsort(xp)
x_pred = xp(perm)
y_pred = yp(perm)
end subroutine estimate_classification_scatter

end module qis_cond_regression
