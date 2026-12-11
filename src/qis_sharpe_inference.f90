! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/sharpe_inference.py: single arithmetic Sharpe-ratio inference
! (IID-normal or unprewhitened Bartlett HAC) and the Ledoit-Wolf (2008) delta-method paired
! Sharpe difference test with Bartlett HAC. Returns are periodic observations without
! calendar index; for the paired test both arrays must be on the same (sorted) dates.
module qis_sharpe_inference
use qis_kinds, only: dp, is_finite, is_nan, qis_error
use qis_stats, only: norm_sf, norm_ppf
use qis_regression, only: estimate_hac_mean, hac_mean_result, newey_west_lag_rule
implicit none
private
public :: sharpe_inference_iid_normal, sharpe_inference_hac, sharpe_ratio_test_result, &
   sharpe_ratio_test, sharpe_diff_test_result, sharpe_difference_test

! SharpeInference
integer, parameter :: sharpe_inference_iid_normal = 1   ! 'iid_normal'
integer, parameter :: sharpe_inference_hac = 2          ! 'hac'

! SharpeRatioTest
type :: sharpe_ratio_test_result
   real(dp) :: sr_an, se_an, ci_lower, ci_upper, t_stat, p_value
   integer :: n_obs, n_lags, method
   real(dp) :: confidence_level, af, null_sharpe
end type sharpe_ratio_test_result

! SharpeDiffTest
type :: sharpe_diff_test_result
   real(dp) :: sr1_an, sr2_an, diff_an, se_an, t_stat, p_value
   integer :: n_obs, n_lags
end type sharpe_diff_test_result

contains

function sharpe_ratio_test(returns, method, af, n_lags, confidence_level, null_sharpe) result(r)
! sharpe_ratio_test: scaled periodic arithmetic Sharpe (population moments) with IID-normal
! (Lo) or Bartlett-HAC delta-method standard error, normal interval and two-sided test;
! n_lags absent (or negative) selects the Newey-West rule for HAC (Python None)
real(dp), intent(in) :: returns(:)
integer, intent(in) :: method
real(dp), intent(in) :: af
integer, intent(in), optional :: n_lags
real(dp), intent(in), optional :: confidence_level, null_sharpe
type(sharpe_ratio_test_result) :: r
type(hac_mean_result) :: hac
real(dp), allocatable :: values(:), centered(:), z(:), influence(:)
real(dp) :: cl, ns, scale, sigma, theta, se, crit
integer :: n, lags
logical :: lags_given
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
ns = 0.0_dp
if (present(null_sharpe)) ns = null_sharpe
if (method /= sharpe_inference_iid_normal .and. method /= sharpe_inference_hac) &
   call qis_error('method must be a SharpeInference member')
if (.not. (is_finite(af) .and. is_finite(cl) .and. is_finite(ns))) &
   call qis_error('af, confidence_level and null_sharpe must be finite real numbers')
if (af <= 0.0_dp) call qis_error('af must be positive')
if (.not. (cl > 0.0_dp .and. cl < 1.0_dp)) call qis_error('confidence_level must be between zero and one')
if (.not. all(is_finite(returns))) &
   call qis_error('returns must be finite; missing observations cannot be dropped')
n = size(returns)
if (n < 24) call qis_error('require at least 24 observations')
lags_given = .false.
if (present(n_lags)) lags_given = n_lags >= 0
if (lags_given) then
   if (n_lags >= n) call qis_error('n_lags must be an integer between zero and T-1')
end if
if (method == sharpe_inference_iid_normal) then
   if (lags_given) then
      if (n_lags /= 0) call qis_error('IID_NORMAL permits only n_lags=None or zero')
   end if
   lags = 0
else if (lags_given) then
   lags = n_lags
else
   lags = newey_west_lag_rule(n)
end if
scale = maxval(abs(returns))
if (scale == 0.0_dp) call qis_error('degenerate return variance')
values = returns/scale
centered = values - sum(values)/n
sigma = sqrt(sum(centered**2)/n)
if (sigma <= 10.0_dp*epsilon(1.0_dp)) call qis_error('degenerate return variance relative to scale')
theta = (sum(values)/n)/sigma
if (method == sharpe_inference_iid_normal) then
   se = sqrt((1.0_dp + 0.5_dp*theta**2)/n)
else
   z = centered/sigma
   influence = z - 0.5_dp*theta*(z**2 - 1.0_dp)
   influence = influence - sum(influence)/n
   hac = estimate_hac_mean(influence, hac_lags=lags)
   se = hac%hac_se*sqrt(real(n - 1, dp)/n)
end if
if (.not. is_finite(se) .or. se <= 0.0_dp) call qis_error('Sharpe has no positive finite standard error')
r%sr_an = sqrt(af)*theta
r%se_an = sqrt(af)*se
r%t_stat = (r%sr_an - ns)/r%se_an
crit = norm_ppf(1.0_dp - 0.5_dp*(1.0_dp - cl))
r%ci_lower = r%sr_an - crit*r%se_an
r%ci_upper = r%sr_an + crit*r%se_an
r%p_value = 2.0_dp*norm_sf(abs(r%t_stat))
if (.not. (is_finite(r%sr_an) .and. is_finite(r%se_an) .and. is_finite(r%t_stat) .and. &
   is_finite(r%ci_lower) .and. is_finite(r%ci_upper) .and. is_finite(r%p_value))) &
   call qis_error('Sharpe display or inference is not finite')
r%n_obs = n
r%n_lags = lags
r%method = method
r%confidence_level = cl
r%af = af
r%null_sharpe = ns
end function sharpe_ratio_test

function sharpe_difference_test(returns1, returns2, n_lags, af) result(r)
! sharpe_difference_test: paired equal-Sharpe test on rows where both returns are present;
! n_lags absent = 3 (Python default), negative = None (Newey-West rule)
real(dp), intent(in) :: returns1(:), returns2(:)
integer, intent(in), optional :: n_lags
real(dp), intent(in), optional :: af
type(sharpe_diff_test_result) :: r
type(hac_mean_result) :: hac
real(dp), allocatable :: v(:, :), centered(:, :), z(:, :), influence(:, :), paired(:)
real(dp) :: a, scale(2), mu(2), sigma(2), sr(2), diff, tol, se, stat, pv
integer :: n, lags, j
logical, allocatable :: joint(:)
a = 12.0_dp
if (present(af)) a = af
if (size(returns1) /= size(returns2)) call qis_error('returns must be aligned on the same dates')
if (any(.not. is_finite(returns1) .and. .not. is_nan(returns1)) .or. &
   any(.not. is_finite(returns2) .and. .not. is_nan(returns2))) &
   call qis_error('returns must not contain infinity')
if (.not. is_finite(a) .or. a <= 0.0_dp) call qis_error('af must be positive and finite')
joint = is_finite(returns1) .and. is_finite(returns2)
n = count(joint)
if (n < 24) call qis_error('joint sample must have at least 24 observations')
lags = 3
if (present(n_lags)) lags = n_lags
if (lags < 0) lags = newey_west_lag_rule(n)
if (lags >= n) call qis_error('n_lags must be an integer between zero and T-1')
allocate (v(n, 2))
v(:, 1) = pack(returns1, joint)
v(:, 2) = pack(returns2, joint)
do j = 1, 2
   scale(j) = maxval(abs(v(:, j)))
end do
if (any(scale == 0.0_dp)) call qis_error('degenerate return variance')
allocate (centered(n, 2), z(n, 2), influence(n, 2))
do j = 1, 2
   v(:, j) = v(:, j)/scale(j)
   mu(j) = sum(v(:, j))/n
   centered(:, j) = v(:, j) - mu(j)
   sigma(j) = sqrt(sum(centered(:, j)**2)/n)
end do
if (any(sigma <= 10.0_dp*epsilon(1.0_dp))) call qis_error('degenerate return variance relative to scale')
sr = mu/sigma
do j = 1, 2
   z(:, j) = centered(:, j)/sigma(j)
   influence(:, j) = z(:, j) - 0.5_dp*sr(j)*(z(:, j)**2 - 1.0_dp)
end do
paired = influence(:, 1) - influence(:, 2)
paired = paired - sum(paired)/n
diff = sr(1) - sr(2)
tol = 64.0_dp*epsilon(1.0_dp)
if (maxval(abs(paired)) <= tol*max(1.0_dp, maxval(abs(influence))) .and. &
   abs(diff) <= tol*max(1.0_dp, maxval(abs(sr)))) then
   diff = 0.0_dp; se = 0.0_dp; stat = 0.0_dp; pv = 1.0_dp
else
   hac = estimate_hac_mean(paired, hac_lags=lags)
   se = hac%hac_se*sqrt(real(n - 1, dp)/n)
   if (.not. is_finite(se) .or. se <= 0.0_dp) &
      call qis_error('Sharpe difference has no positive finite HAC variance')
   stat = diff/se
   pv = 2.0_dp*norm_sf(abs(stat))
end if
r%sr1_an = sqrt(a)*sr(1)
r%sr2_an = sqrt(a)*sr(2)
r%diff_an = sqrt(a)*diff
r%se_an = sqrt(a)*se
r%t_stat = stat
r%p_value = pv
r%n_obs = n
r%n_lags = lags
end function sharpe_difference_test

end module qis_sharpe_inference
