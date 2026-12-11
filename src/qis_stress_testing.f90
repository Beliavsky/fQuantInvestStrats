! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/stress_testing.py: factor stress valuation of log-factor
! scenarios and analytical conditional prediction bands.
!
! Labels are dropped: covariance(k, k) and betas(n, k) (assets x factors) share the factor order,
! amounts / weights / residual variances are aligned to the assets, anchors are factor indices.
module qis_stress_testing
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_stats, only: norm_ppf
use qis_linalg, only: sym_eig, solve
use qis_risk_model, only: risk_model_t, risk_model_new, compute_tre_decomposition_at_date
implicit none
private
public :: price_target_log_shock, return_log_shock, duration_log_shock, &
   conditional_factor_shock, conditional_factor_covariance, factor_scenario_projection_t, &
   project_factor_scenarios, conditional_scenario_band_t, compute_conditional_scenario_band, &
   factor_sensitivity_result_t, compute_factor_sensitivity, expm1, log1p

type :: factor_scenario_projection_t
   ! FactorScenarioProjection
   real(dp), allocatable :: asset_pnl(:, :)           ! scenarios x assets
   real(dp), allocatable :: factor_attribution(:, :)  ! scenarios x (factors + adjustment)
   real(dp), allocatable :: asset_log_returns(:, :)   ! scenarios x assets
end type factor_scenario_projection_t

type :: conditional_scenario_band_t
   ! ConditionalScenarioBand; summary columns: portfolio_return, lower_bound, upper_bound,
   ! residual_vol_horizon, band_half_width, conditional_vol_horizon, conditional_factor_vol_horizon
   real(dp), allocatable :: summary(:, :)
   real(dp), allocatable :: conditional_factor_covariance(:, :)
   real(dp) :: annual_idio_vol, annual_factor_vol, annual_total_vol, horizon_years, confidence
end type conditional_scenario_band_t

type :: factor_sensitivity_result_t
   ! FactorSensitivityResult
   integer, allocatable :: anchors(:)
   real(dp), allocatable :: factor_log_shocks(:, :)   ! grid x factors
   type(factor_scenario_projection_t) :: projection
   type(conditional_scenario_band_t) :: band
end type factor_sensitivity_result_t

contains

elemental real(dp) function expm1(x)
! numpy.expm1
real(dp), intent(in) :: x
expm1 = 2.0_dp*sinh(0.5_dp*x)*exp(0.5_dp*x)
end function expm1

elemental real(dp) function log1p(x)
! numpy.log1p
real(dp), intent(in) :: x
real(dp) :: u
u = 1.0_dp + x
if (u == 1.0_dp) then
   log1p = x
else
   log1p = log(u)*x/(u - 1.0_dp)
end if
end function log1p

subroutine check_finite(values, role)
real(dp), intent(in) :: values(:)
character(len=*), intent(in) :: role
if (.not. all(is_finite(values))) call qis_error(role//' must be finite')
end subroutine check_finite

subroutine validate_covariance(covariance)
! _covariance: finite, symmetric and positive semidefinite
real(dp), intent(in) :: covariance(:, :)
real(dp) :: w(size(covariance, 1)), v(size(covariance, 1), size(covariance, 1))
if (size(covariance) == 0 .or. size(covariance, 1) /= size(covariance, 2)) &
   call qis_error('Covariance requires identical unique row/column factor labels')
call check_finite(reshape(covariance, [size(covariance)]), 'Covariance')
if (any(abs(covariance - transpose(covariance)) > 1.0e-12_dp)) &
   call qis_error('Covariance must be symmetric positive semidefinite')
call sym_eig(covariance, w, v, ascending=.true.)
if (w(1) < -1.0e-10_dp) call qis_error('Covariance must be symmetric positive semidefinite')
end subroutine validate_covariance

subroutine validate_anchors(covariance, anchors)
! _anchors: unique known anchors and a well-conditioned anchor block (cond <= 1e8)
real(dp), intent(in) :: covariance(:, :)
integer, intent(in) :: anchors(:)
real(dp) :: w(size(anchors)), v(size(anchors), size(anchors))
integer :: i
if (size(anchors) == 0) call qis_error('Conditional covariance requires unique known anchors')
do i = 1, size(anchors)
   if (anchors(i) < 1 .or. anchors(i) > size(covariance, 1) .or. count(anchors == anchors(i)) > 1) &
      call qis_error('Conditional covariance requires unique known anchors')
end do
call sym_eig(covariance(anchors, anchors), w, v)
if (.not. (maxval(abs(w)) <= 1.0e8_dp*minval(abs(w)))) call qis_error('Unstable anchor solve')
end subroutine validate_anchors

real(dp) function price_target_log_shock(current, target) result(r)
! price_target_log_shock: log(target / current) for positive prices
real(dp), intent(in) :: current, target
call check_finite([current, target], 'Price anchors')
if (current <= 0.0_dp .or. target <= 0.0_dp) call qis_error('Price anchors must be positive')
r = log(target/current)
end function price_target_log_shock

real(dp) function return_log_shock(market_return, effective_weight) result(r)
! return_log_shock: log1p(effective_weight * market_return)
real(dp), intent(in) :: market_return
real(dp), intent(in), optional :: effective_weight
real(dp) :: ew, value
ew = 1.0_dp
if (present(effective_weight)) ew = effective_weight
call check_finite([market_return, ew], 'Return anchor')
value = ew*market_return
if (market_return <= -1.0_dp .or. value <= -1.0_dp) call qis_error('Nonpositive underlying or factor endpoint')
r = log1p(value)
end function return_log_shock

real(dp) function duration_log_shock(delta_y, duration) result(r)
! duration_log_shock: log1p(-duration * delta_y)
real(dp), intent(in) :: delta_y, duration
real(dp) :: value
call check_finite([delta_y, duration], 'Duration anchor')
if (duration < 0.0_dp) call qis_error('Duration must be nonnegative')
value = -duration*delta_y
if (value <= -1.0_dp) call qis_error('Duration approximation implies nonpositive factor value')
r = log1p(value)
end function duration_log_shock

function conditional_factor_shock(covariance, anchors, anchor_values) result(res)
! conditional_factor_shock: E[x | x_A = a] = Sigma_.A Sigma_AA^-1 a under a zero-mean model
real(dp), intent(in) :: covariance(:, :), anchor_values(:)
integer, intent(in) :: anchors(:)
real(dp) :: res(size(covariance, 1))
real(dp) :: solved(size(anchors), 1)
integer :: i
call validate_covariance(covariance)
call validate_anchors(covariance, anchors)
call check_finite(anchor_values, 'Anchors')
solved = solve(covariance(anchors, anchors), reshape(anchor_values, [size(anchors), 1]))
res = matmul(covariance(:, anchors), solved(:, 1))
do i = 1, size(anchors)
   if (abs(res(anchors(i)) - anchor_values(i)) > 1.0e-12_dp + 1.0e-10_dp*abs(anchor_values(i))) &
      call qis_error('Conditional solve failed to preserve anchors')
end do
end function conditional_factor_shock

function conditional_factor_covariance(covariance, anchors) result(res)
! conditional_factor_covariance: Schur complement on the free factors, zero anchor rows/columns
real(dp), intent(in) :: covariance(:, :)
integer, intent(in) :: anchors(:)
real(dp) :: res(size(covariance, 1), size(covariance, 1))
integer, allocatable :: free(:)
real(dp), allocatable :: v(:, :), w(:), ev(:, :)
integer :: i
call validate_covariance(covariance)
call validate_anchors(covariance, anchors)
free = pack([(i, i=1, size(covariance, 1))], [(.not. any(anchors == i), i=1, size(covariance, 1))])
res = 0.0_dp
if (size(free) > 0) then
   v = covariance(free, free) - matmul(covariance(free, anchors), &
      solve(covariance(anchors, anchors), covariance(anchors, free)))
   v = 0.5_dp*(v + transpose(v))
   allocate (w(size(free)), ev(size(free), size(free)))
   call sym_eig(v, w, ev, ascending=.true.)
   if (w(1) < -1.0e-10_dp) call qis_error('Conditional covariance is not positive semidefinite')
   res(free, free) = v
end if
end function conditional_factor_covariance

function project_factor_scenarios(betas, amounts, factor_log_shocks, adjustments) result(proj)
! project_factor_scenarios: asset pnl amounts * expm1(B shock + adjustment) with the pnl
! attributed to factors proportionally to the additive log components
real(dp), intent(in) :: betas(:, :), amounts(:), factor_log_shocks(:, :)
real(dp), intent(in), optional :: adjustments(:, :)
type(factor_scenario_projection_t) :: proj
real(dp), allocatable :: extra(:, :), logs(:, :), simple(:, :), scale(:, :)
real(dp) :: comp
integer :: s, i, k, ns, n, nk
n = size(betas, 1); nk = size(betas, 2); ns = size(factor_log_shocks, 1)
if (size(amounts) /= n) call qis_error('Amount labels/order differ')
if (size(factor_log_shocks, 2) /= nk) call qis_error('Factor labels/order differ')
if (ns == 0) call qis_error('Scenarios require unique nonempty labels')
call check_finite(reshape(betas, [size(betas)]), 'Factor loadings')
call check_finite(amounts, 'Amounts')
call check_finite(reshape(factor_log_shocks, [size(factor_log_shocks)]), 'Log shocks')
allocate (extra(ns, n))
extra = 0.0_dp
if (present(adjustments)) then
   if (size(adjustments, 1) /= ns .or. size(adjustments, 2) /= n) call qis_error('Adjustment labels/order differ')
   call check_finite(reshape(adjustments, [size(adjustments)]), 'Adjustments')
   extra = adjustments
end if
allocate (logs(ns, n))
do s = 1, ns
   do i = 1, n
      logs(s, i) = sum(factor_log_shocks(s, :)*betas(i, :)) + extra(s, i)
   end do
end do
call check_finite(reshape(logs, [size(logs)]), 'Log shock')
simple = expm1(logs)
call check_finite(reshape(simple, [size(simple)]), 'Projected return')
allocate (proj%asset_pnl(ns, n), scale(ns, n), proj%factor_attribution(ns, nk + 1))
do i = 1, n
   proj%asset_pnl(:, i) = simple(:, i)*amounts(i)
end do
scale = 1.0_dp
where (abs(logs) > 1.0e-14_dp) scale = simple/logs
proj%factor_attribution = 0.0_dp
do s = 1, ns
   do k = 1, nk
      do i = 1, n
         comp = factor_log_shocks(s, k)*betas(i, k)
         proj%factor_attribution(s, k) = proj%factor_attribution(s, k) + comp*scale(s, i)*amounts(i)
      end do
   end do
   proj%factor_attribution(s, nk + 1) = sum(extra(s, :)*scale(s, :)*amounts)
   if (abs(sum(proj%factor_attribution(s, :)) - sum(proj%asset_pnl(s, :))) > &
       1.0e-7_dp + 1.0e-12_dp*abs(sum(proj%asset_pnl(s, :)))) &
      call qis_error('Scenario attribution does not reconcile')
end do
proj%asset_log_returns = logs
end function project_factor_scenarios

function compute_conditional_scenario_band(covariance, betas, residual_variances, weights, &
   anchors, centres, horizon_years, confidence) result(band)
! compute_conditional_scenario_band: centres +/- z * conditional (factor + residual) vol over the
! horizon, with fixed baseline exposures
real(dp), intent(in) :: covariance(:, :), betas(:, :), residual_variances(:), weights(:), centres(:)
integer, intent(in) :: anchors(:)
real(dp), intent(in) :: horizon_years
real(dp), intent(in), optional :: confidence
type(conditional_scenario_band_t) :: band
type(risk_model_t) :: rm
real(dp), allocatable :: asset_cov(:, :, :), cond(:, :), load(:, :, :), fcov(:, :, :), rv(:, :)
real(dp) :: conf, risk(3), residual_vol, conditional_vol, half_width
integer :: i, n
conf = 0.95_dp
if (present(confidence)) conf = confidence
n = size(betas, 1)
if (size(weights) /= n) call qis_error('Amount labels/order differ')
call check_finite(reshape(betas, [size(betas)]), 'Factor loadings')
call check_finite(weights, 'Amounts')
if (size(betas, 2) /= size(covariance, 1)) call qis_error('Factor labels/order differ')
if (size(residual_variances) /= n) call qis_error('Residual variance labels/order differ')
call check_finite(residual_variances, 'Residual variances')
if (any(residual_variances < 0.0_dp)) call qis_error('Residual variances must be nonnegative')
if (.not. is_finite(horizon_years) .or. horizon_years <= 0.0_dp .or. .not. is_finite(conf) .or. &
    .not. (conf > 0.0_dp .and. conf < 1.0_dp)) &
   call qis_error('Band requires a positive horizon and confidence between zero and one')
if (size(centres) == 0) call qis_error('Scenario centres require unique nonempty labels')
call check_finite(centres, 'Scenario centres')
! _conditional_risk_model
cond = conditional_factor_covariance(covariance, anchors)
allocate (asset_cov(n, n, 1), load(n, size(betas, 2), 1), fcov(size(cond, 1), size(cond, 1), 1), rv(n, 1))
asset_cov(:, :, 1) = matmul(betas, matmul(cond, transpose(betas)))
do i = 1, n
   asset_cov(i, i, 1) = asset_cov(i, i, 1) + residual_variances(i)
end do
load(:, :, 1) = betas
fcov(:, :, 1) = cond
rv(:, 1) = residual_variances
rm = risk_model_new([0], asset_cov, load, fcov, rv)
risk = compute_tre_decomposition_at_date(rm, 0.0_dp*weights, weights, 0)
residual_vol = risk(3)*sqrt(horizon_years)
conditional_vol = risk(1)*sqrt(horizon_years)
half_width = norm_ppf((1.0_dp + conf)/2.0_dp)*conditional_vol
allocate (band%summary(size(centres), 7))
band%summary(:, 1) = centres
band%summary(:, 2) = centres - half_width
band%summary(:, 3) = centres + half_width
band%summary(:, 4) = residual_vol
band%summary(:, 5) = half_width
band%summary(:, 6) = conditional_vol
band%summary(:, 7) = risk(2)*sqrt(horizon_years)
band%conditional_factor_covariance = cond
band%annual_idio_vol = risk(3)
band%annual_factor_vol = risk(2)
band%annual_total_vol = risk(1)
band%horizon_years = horizon_years
band%confidence = conf
end function compute_conditional_scenario_band

function compute_factor_sensitivity(covariance, betas, residual_variances, amounts, nav, anchors, &
   grid, horizon_years, confidence) result(res)
! compute_factor_sensitivity: every anchor set to log1p(x) for each grid return x, conditional
! shocks, exact valuation and the analytical band on the nav returns
real(dp), intent(in) :: covariance(:, :), betas(:, :), residual_variances(:), amounts(:), nav, &
   grid(:), horizon_years
integer, intent(in) :: anchors(:)
real(dp), intent(in), optional :: confidence
type(factor_sensitivity_result_t) :: res
real(dp), allocatable :: centres(:)
integer :: g, i
if (.not. is_finite(nav) .or. nav <= 0.0_dp) call qis_error('NAV must be positive and finite')
if (size(grid) == 0) call qis_error('Grid must be a nonempty unique pandas Index')
do i = 1, size(grid)
   if (count(grid == grid(i)) > 1) call qis_error('Grid must be a nonempty unique pandas Index')
end do
call check_finite(grid, 'Grid')
if (any(grid <= -1.0_dp)) call qis_error('Grid returns must be greater than -1')
call validate_covariance(covariance)
call validate_anchors(covariance, anchors)
allocate (res%factor_log_shocks(size(grid), size(covariance, 1)))
do g = 1, size(grid)
   res%factor_log_shocks(g, :) = conditional_factor_shock(covariance, anchors, &
      [(log1p(grid(g)), i=1, size(anchors))])
end do
res%anchors = anchors
res%projection = project_factor_scenarios(betas, amounts, res%factor_log_shocks)
allocate (centres(size(grid)))
do g = 1, size(grid)
   centres(g) = sum(res%projection%asset_pnl(g, :))/nav
end do
res%band = compute_conditional_scenario_band(covariance, betas, residual_variances, amounts/nav, &
   anchors, centres, horizon_years, confidence)
end function compute_factor_sensitivity

end module qis_stress_testing
