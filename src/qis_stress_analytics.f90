! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the numerics of the instrument-aware stress orchestration:
!   qis/portfolio/stress/analytics.py   (StressTestConfig, PortfolioStressResult, _summary,
!                                        _attribution, _history, run_portfolio_stress_test)
!   qis/portfolio/stress/_bands.py      (conditional_grid_bands)
!   qis/portfolio/stress/_diagnostics.py (report_diagnostics, _conditional_shock_tables,
!                                        _grid_regressions, _family_euler)
!   qis/portfolio/stress/_clusters.py   (compute_cluster_contributions)
!   qis/portfolio/stress/_inference.py  (validate_beta_intervals, validate_production_estimates,
!                                        portfolio_beta_interval_table)
!
! Labels are indices (see qis_stress_instruments / qis_stress_scenarios): holdings in portfolio
! order, responses = rows of the loadings, factors = loading columns, factor families = the
! FactorGroupSpec list of the RiskModel. Tables are plain arrays whose columns are documented
! at each component. Skipped: plotting / report pages, string metadata (descriptions, captions,
! labels, provenance), display_cluster_table / cluster_top_contributors (presentation) and the
! pandas MultiIndex plumbing of the grid diagnostics (kept per grid instead).
module qis_stress_analytics
use qis_kinds, only: dp, nan, is_nan, is_finite, pos_inf, qis_error
use qis_stats, only: norm_ppf, t_ppf
use qis_np_ops, only: argsort
use qis_dates, only: date_to_ymd
use qis_regression, only: ols_result, fit_ols, matrix_rank
use qis_risk_model, only: risk_model_t, risk_model_new, factor_group_spec_t, compute_tre_at_date, &
   compute_tre_decomposition_at_date, compute_exposures_at_date, compute_marginal_tre_at_date, &
   compute_factor_group_exposures_at_date
use qis_risk_contributions, only: compute_portfolio_risk_contributions
use qis_stress_testing, only: project_factor_scenarios, factor_scenario_projection_t, &
   conditional_factor_covariance, conditional_factor_shock, expm1, log1p
use qis_stress_instruments, only: INSTRUMENT_CALL, INSTRUMENT_PUT
use qis_stress_accounting, only: accounting_summary
use qis_stress_portfolio, only: instrument_portfolio_t, portfolio_valuation_result_t, &
   portfolio_evaluate, portfolio_response_jacobian, portfolio_betas, holding_is_delta_one, &
   valuation_portfolio_mtm, valuation_portfolio_pnl
use qis_stress_scenarios, only: MODE_INDEPENDENT, MODE_CONDITIONAL, FACTOR_RETURN_LOG, &
   stress_scenarios_t, scenario_row_mode, expanded_anchors, resolve_scenarios, &
   historical_selection_t, historical_window, historical_select
implicit none
private
public :: stress_test_config_t, stress_test_config_new, family_partition_t, family_partition, &
   stress_batch_t, stress_grid_t, leg_terms_t, stress_diagnostics_t, portfolio_stress_result_t, &
   stress_summary, stress_attribution, conditional_grid_bands, grid_regression, &
   report_diagnostics, conditional_shock_tables, run_portfolio_stress_test, &
   BAND_DISABLED, BAND_COMPUTED, BAND_UNAVAILABLE, HIST_ELIGIBLE, HIST_INCOMPLETE, &
   HIST_AFTER_VALUATION, CLUSTER_UNASSIGNED, CLUSTER_MULTIPLE, CLUSTER_OTHER, &
   cluster_contributions_t, compute_cluster_contributions, INTERVAL_PRODUCTION, &
   INTERVAL_BENCHMARK, STATUS_APPROXIMATE, STATUS_NOT_SUPPLIED, STATUS_UNBOUNDED, &
   UNIT_LOG_CHANGE, UNIT_INDEX_POINT, beta_interval_table_t, validate_beta_intervals, &
   validate_production_estimates, portfolio_beta_interval_table

! grid band status
integer, parameter :: BAND_DISABLED = 0, BAND_COMPUTED = 1, BAND_UNAVAILABLE = 2
! historical coverage status
integer, parameter :: HIST_ELIGIBLE = 1, HIST_INCOMPLETE = 2, HIST_AFTER_VALUATION = 3
! special cluster buckets (UNASSIGNED, MULTIPLE, OTHER); fitted clusters are positive codes
integer, parameter :: CLUSTER_UNASSIGNED = -1, CLUSTER_MULTIPLE = -2, CLUSTER_OTHER = -3
! beta interval target, status and unit
integer, parameter :: INTERVAL_PRODUCTION = 1, INTERVAL_BENCHMARK = 2
integer, parameter :: STATUS_APPROXIMATE = 1, STATUS_NOT_SUPPLIED = 2, STATUS_UNBOUNDED = 3
integer, parameter :: UNIT_LOG_CHANGE = 1, UNIT_INDEX_POINT = 2

type :: stress_test_config_t
   ! StressTestConfig
   integer :: historical_count = 10
   real(dp) :: horizon_years = 1.0_dp/12.0_dp
   real(dp) :: confidence = 0.95_dp
   logical :: include_conditional_comparison = .true.
   logical :: ordinary_asset_bands = .true.
   logical :: has_selection = .false.
   type(historical_selection_t) :: historical_selection
end type stress_test_config_t

type :: family_partition_t
   ! _family_euler rows: factor families (nonoverlapping groups) then unassigned factors
   integer :: n = 0
   integer, allocatable :: group(:)        ! factor-group index, 0 for an atomic factor
   integer, allocatable :: factor(:)       ! atomic factor index, 0 for a group
   logical, allocatable :: member(:, :)    ! factors x families
end type family_partition_t

type :: stress_batch_t
   ! one valuation batch with its _summary and _attribution tables
   type(portfolio_valuation_result_t) :: valuation
   real(dp), allocatable :: summary(:, :)      ! scenarios x [portfolio_mtm, portfolio_pnl, portfolio_return]
   real(dp), allocatable :: attribution(:, :)  ! scenarios x [factors, Nonlinear payoff adjustment]
end type stress_batch_t

type :: stress_grid_t
   ! a named factor grid: valuation, summary, conditional bands, Euler audits and regression
   type(portfolio_valuation_result_t) :: valuation
   real(dp), allocatable :: axis(:)
   real(dp), allocatable :: summary(:, :)      ! scenarios x [portfolio_mtm, portfolio_pnl, portfolio_return]
   logical, allocatable :: expanded_factors(:) ! factors anchored in any row
   integer :: band_status = BAND_DISABLED
   ! bands columns: portfolio_return, conditional_vol_horizon, conditional_factor_vol_horizon,
   ! residual_vol_horizon, lower_1sigma, upper_1sigma, lower_2sigma, upper_2sigma, lower_bound,
   ! upper_bound, band_half_width
   real(dp), allocatable :: bands(:, :)
   real(dp), allocatable :: factor_euler(:, :) ! scenarios x [factors, Residual, Total]
   real(dp), allocatable :: family_euler(:, :) ! scenarios x [families, Residual, Total]
   real(dp), allocatable :: exposures(:, :)    ! scenarios x responses (dollar sensitivities)
   logical :: has_regression = .false.
   real(dp) :: regression(5) = 0.0_dp          ! linear, quadratic, cubic, order, r_squared
   ! regression bands: mean, mean_se, mean_ci_lower, mean_ci_upper, confidence, df_resid
   real(dp), allocatable :: regression_bands(:, :)
end type stress_grid_t

type :: leg_terms_t
   ! leg_terms: auditable vanilla decomposition (one entry per leg)
   integer, allocatable :: holding(:), leg(:), instrument_type(:), underlying_id(:), &
      response_id(:), response_basis(:), currency(:)
   real(dp), allocatable :: spot0(:), quantity(:), multiplier(:), strike(:)
end type leg_terms_t

type :: stress_diagnostics_t
   ! report_diagnostics
   real(dp) :: risk_table(3, 4) = 0.0_dp  ! [Total, Systematic, Idiosyncratic] x
                                           ! [annual_vol, dollar_vol, variance_share, euler_vol]
   real(dp), allocatable :: factor_euler(:)               ! factors
   type(family_partition_t) :: families
   real(dp), allocatable :: family_euler(:)               ! families
   real(dp), allocatable :: reported_factor_beta(:)       ! families
   integer, allocatable :: reported_member_count(:)       ! families
   real(dp), allocatable :: holding_reported_euler(:, :)  ! holdings x families
   real(dp), allocatable :: holding_factor_euler(:, :)    ! holdings x factors
   real(dp), allocatable :: unit_response_risk(:, :)      ! responses x [total, systematic, idio]
   ! loading aggregates rows ([Rest of assets,] Portfolio) x [factor exposures, Model total vol,
   ! Systematic vol, Idio vol, response_exposure]
   logical :: has_rest_aggregate = .false.
   real(dp), allocatable :: loading_aggregates(:, :)
   ! conditional shock tables: affected x anchored x table; tables -10%, +10%, -1sigma, +1sigma
   ! (all-LOG factors) or -1sigma, +1sigma model shocks (native_shock_tables); NaN = unavailable
   logical :: native_shock_tables = .false.
   real(dp), allocatable :: conditional_shocks(:, :, :)
end type stress_diagnostics_t

type :: portfolio_stress_result_t
   ! PortfolioStressResult (numeric content)
   type(stress_batch_t) :: requested, independent, conditional
   logical :: has_conditional = .false.
   type(stress_grid_t), allocatable :: grids(:)
   logical :: has_historical = .false.
   type(portfolio_valuation_result_t) :: historical
   integer, allocatable :: historical_dates(:)        ! eligible (valued) months
   integer, allocatable :: coverage_dates(:), coverage_status(:)
   integer, allocatable :: ranking_rows(:)            ! rows of the historical valuation
   ! ranking columns: portfolio_mtm, portfolio_pnl, portfolio_return, selection_factor_change,
   ! selection_factor_log_return, selection_factor_simple_return (NaN when not applicable)
   real(dp), allocatable :: ranking(:, :)
   real(dp), allocatable :: response_jacobian(:, :)   ! holdings x responses
   real(dp), allocatable :: response_exposures(:), factor_exposures(:), factor_betas(:)
   real(dp), allocatable :: holding_factor_exposures(:, :)
   real(dp), allocatable :: factor_group_exposures(:, :)  ! groups x [exposure_sum, split_bump]
   ! risk: annual_total_vol, annual_systematic_vol, annual_residual_vol,
   ! annual_factor_model_vol, local_vol_horizon
   real(dp) :: risk(5) = 0.0_dp
   real(dp), allocatable :: response_risk_contributions(:, :)  ! responses x [mcte, sys, resid]
   real(dp), allocatable :: holding_risk(:, :)        ! holdings x [total, systematic, residual]
   real(dp), allocatable :: factor_loadings(:, :), factor_covariance(:, :), residual_variances(:)
   real(dp), allocatable :: positions(:, :)           ! holdings x [observed, baseline, offset]
   type(leg_terms_t) :: leg_terms
   type(stress_diagnostics_t) :: diagnostics
   ! metadata
   logical :: all_funded = .false.
   integer :: historical_count = 0
   real(dp) :: reporting_denominator = 0.0_dp, horizon_years = 0.0_dp, confidence = 0.0_dp
   logical :: has_accounting = .false.
   real(dp) :: accounting_summary(7) = 0.0_dp
   logical, allocatable :: valuation_covered(:)       ! ledger rows valued by a holding
end type portfolio_stress_result_t

type :: cluster_contributions_t
   ! ClusterContributions (cluster codes: positive fitted clusters or the special buckets)
   integer, allocatable :: holding_cluster(:)       ! holdings
   integer, allocatable :: order(:)                 ! clusters by descending gross mark
   real(dp), allocatable :: summary(:, :)           ! [net_mtm, gross_mtm, holding_count, nav_weight]
   real(dp), allocatable :: factor_exposures(:, :)  ! clusters x factors (denominator units)
   real(dp), allocatable :: factor_dollars(:, :)
   real(dp), allocatable :: risk(:, :)              ! [Systematic, Idiosyncratic, Total, variance_share]
   real(dp), allocatable :: scenario_pnl(:, :, :)   ! clusters x scenarios x batch (padded NaN)
   real(dp), allocatable :: scenario_nav(:, :, :)
   integer, allocatable :: batch_scenarios(:)       ! scenarios per batch
   integer, allocatable :: display_groups(:)
   real(dp), allocatable :: factor_risk(:, :)       ! clusters x factors
end type cluster_contributions_t

type :: beta_interval_table_t
   ! portfolio_beta_interval_table numeric columns (one row per factor)
   real(dp), allocatable :: production_beta(:), estimate(:), lower(:), upper(:)
   real(dp), allocatable :: dollar(:, :)  ! [production_beta, estimate, lower, upper] x denominator
   integer, allocatable :: status(:), unit(:)
   real(dp) :: confidence = 0.0_dp
end type beta_interval_table_t

contains

! ---------------------------------------------------------------- configuration

function stress_test_config_new(historical_count, horizon_years, confidence, &
   include_conditional_comparison, ordinary_asset_bands, historical_selection) result(c)
! StressTestConfig.__post_init__: positive count and horizon, confidence in (0, 1)
integer, intent(in), optional :: historical_count
real(dp), intent(in), optional :: horizon_years, confidence
logical, intent(in), optional :: include_conditional_comparison, ordinary_asset_bands
type(historical_selection_t), intent(in), optional :: historical_selection
type(stress_test_config_t) :: c
if (present(historical_count)) c%historical_count = historical_count
if (present(horizon_years)) c%horizon_years = horizon_years
if (present(confidence)) c%confidence = confidence
if (present(include_conditional_comparison)) c%include_conditional_comparison = include_conditional_comparison
if (present(ordinary_asset_bands)) c%ordinary_asset_bands = ordinary_asset_bands
if (present(historical_selection)) then
   c%historical_selection = historical_selection
   c%has_selection = .true.
end if
if (c%historical_count < 1) call qis_error('historical_count must be a positive integer')
if (.not. is_finite(c%horizon_years) .or. c%horizon_years <= 0.0_dp .or. &
    .not. is_finite(c%confidence) .or. .not. (c%confidence > 0.0_dp .and. c%confidence < 1.0_dp)) &
   call qis_error('positive horizon_years and confidence in (0, 1) required')
end function stress_test_config_new

! ---------------------------------------------------------------- families

function family_partition(groups, n_factors) result(part)
! _family_euler partition: nonoverlapping groups in order, then unassigned factors; overlapping
! groups are replaced by atomic factors
type(factor_group_spec_t), intent(in), optional :: groups(:)
integer, intent(in) :: n_factors
type(family_partition_t) :: part
logical :: assigned(n_factors), use_groups
integer :: g, ng, f, n, total
use_groups = .false.
ng = 0
if (present(groups)) then
   ng = size(groups)
   use_groups = ng > 0
   if (use_groups) then
      assigned = .false.
      total = 0
      do g = 1, ng
         total = total + size(groups(g)%members)
         assigned(groups(g)%members) = .true.
      end do
      if (count(assigned) /= total) use_groups = .false.
   end if
end if
if (.not. use_groups) ng = 0
assigned = .false.
do g = 1, ng
   assigned(groups(g)%members) = .true.
end do
part%n = ng + count(.not. assigned)
allocate (part%group(part%n), part%factor(part%n), part%member(n_factors, part%n))
part%group = 0; part%factor = 0; part%member = .false.
do g = 1, ng
   part%group(g) = g
   part%member(groups(g)%members, g) = .true.
end do
n = ng
do f = 1, n_factors
   if (assigned(f)) cycle
   n = n + 1
   part%factor(n) = f
   part%member(f, n) = .true.
end do
end function family_partition

function family_sum(values, part) result(s)
! signed sums of factor values over each family
real(dp), intent(in) :: values(:)
type(family_partition_t), intent(in) :: part
real(dp) :: s(part%n)
integer :: j
do j = 1, part%n
   s(j) = sum(values, mask=part%member(:, j))
end do
end function family_sum

function model_groups_partition(rm, n_factors) result(part)
type(risk_model_t), intent(in) :: rm
integer, intent(in) :: n_factors
type(family_partition_t) :: part
if (allocated(rm%factor_groups)) then
   part = family_partition(rm%factor_groups, n_factors)
else
   part = family_partition(n_factors=n_factors)
end if
end function model_groups_partition

! ---------------------------------------------------------------- summaries and attribution

function stress_summary(v, denominator) result(t)
! _summary: scenarios x [portfolio_mtm, portfolio_pnl, portfolio_return]
type(portfolio_valuation_result_t), intent(in) :: v
real(dp), intent(in) :: denominator
real(dp), allocatable :: t(:, :)
allocate (t(size(v%pnl, 1), 3))
t(:, 1) = valuation_portfolio_mtm(v)
t(:, 2) = valuation_portfolio_pnl(v)
t(:, 3) = t(:, 2)/denominator
end function stress_summary

function stress_attribution(p, v, jacobian) result(contribution)
! _attribution: exact funded attribution (project_factor_scenarios) or local factor dollars
! times shocks, plus the nonlinear payoff adjustment column
type(instrument_portfolio_t), intent(in) :: p
type(portfolio_valuation_result_t), intent(in) :: v
real(dp), intent(in) :: jacobian(:, :)
real(dp), allocatable :: contribution(:, :)
type(factor_scenario_projection_t) :: proj
real(dp), allocatable :: hb(:), fd(:)
integer :: h, nk, ns, f
nk = size(v%factor_log_shocks, 2); ns = size(v%factor_log_shocks, 1)
allocate (contribution(ns, nk + 1))
contribution = 0.0_dp
do h = 1, size(p%holdings)
   if (holding_is_delta_one(p%holdings(h)) .and. p%holdings(h)%observed_mtm /= 0.0_dp) then
      hb = compute_exposures_at_date(p%risk_model, jacobian(h, :)/p%holdings(h)%observed_mtm, p%risk_date)
      proj = project_factor_scenarios(reshape(hb, [1, nk]), [p%holdings(h)%observed_mtm], &
         v%factor_log_shocks)
      contribution(:, 1:nk) = contribution(:, 1:nk) + proj%factor_attribution(:, 1:nk)
   else
      fd = compute_exposures_at_date(p%risk_model, jacobian(h, :), p%risk_date)
      do f = 1, nk
         contribution(:, f) = contribution(:, f) + v%factor_log_shocks(:, f)*fd(f)
      end do
   end if
end do
contribution(:, nk + 1) = valuation_portfolio_pnl(v) - sum(contribution(:, 1:nk), dim=2)
end function stress_attribution

! ---------------------------------------------------------------- conditional grid bands

subroutine conditional_grid_bands(p, shocks, expanded, centres, horizon, confidence, grid)
! conditional_grid_bands: condition the factor covariance on each row's anchors and update the
! local sensitivities at every grid point; fills bands, Euler audits and exposures of grid
type(instrument_portfolio_t), intent(in) :: p
real(dp), intent(in) :: shocks(:, :), expanded(:, :), centres(:), horizon, confidence
type(stress_grid_t), intent(inout) :: grid
type(risk_model_t) :: cm
type(family_partition_t) :: part
real(dp), allocatable :: betas(:, :), fcov(:, :), resid(:), cond(:, :), acov(:, :, :), jac(:, :), &
   dollars(:), w(:), beta(:), factor(:), load(:, :, :), fc(:, :, :), rv(:, :)
integer, allocatable :: anchors(:)
real(dp) :: scale, parts(3), total, systematic, residual, sigma, centre, width, idio
integer :: s, ns, nk, nr, i, f
betas = portfolio_betas(p)
fcov = p%risk_model%factor_covar(:, :, p%date_index)
resid = p%risk_model%residual_vars(:, p%date_index)
nr = size(betas, 1); nk = size(betas, 2); ns = size(shocks, 1)
part = model_groups_partition(p%risk_model, nk)
scale = sqrt(horizon)
allocate (grid%bands(ns, 11), grid%factor_euler(ns, nk + 2), grid%family_euler(ns, part%n + 2), &
   grid%exposures(ns, nr))
allocate (acov(nr, nr, 1), load(nr, nk, 1), fc(nk, nk, 1), rv(nr, 1))
do s = 1, ns
   ! _conditional_risk_model (stress_testing)
   anchors = pack([(f, f=1, nk)], .not. is_nan(expanded(s, :)))
   cond = conditional_factor_covariance(fcov, anchors)
   acov(:, :, 1) = matmul(betas, matmul(cond, transpose(betas)))
   do i = 1, nr
      acov(i, i, 1) = acov(i, i, 1) + resid(i)
   end do
   load(:, :, 1) = betas
   fc(:, :, 1) = cond
   rv(:, 1) = resid
   cm = risk_model_new([0], acov, load, fc, rv)
   jac = portfolio_response_jacobian(p, shocks(s, :))
   dollars = sum(jac, dim=1)
   w = dollars/p%reporting_denominator
   parts = compute_tre_decomposition_at_date(cm, 0.0_dp*w, w, 0)
   total = parts(1); systematic = parts(2); residual = parts(3)
   sigma = total*scale
   centre = centres(s)
   width = norm_ppf((1.0_dp + confidence)/2.0_dp)*sigma
   grid%bands(s, :) = [centre, sigma, systematic*scale, residual*scale, centre - sigma, &
      centre + sigma, centre - 2.0_dp*sigma, centre + 2.0_dp*sigma, centre - width, &
      centre + width, width]
   beta = compute_exposures_at_date(cm, w, 0)
   factor = compute_portfolio_risk_contributions(beta, cond)
   if (total /= 0.0_dp) then
      factor = factor*(systematic/total*scale)
      idio = residual**2/total*scale
   else
      factor = factor*0.0_dp
      idio = 0.0_dp
   end if
   grid%factor_euler(s, :) = [factor, idio, sigma]
   grid%family_euler(s, :) = [family_sum(factor, part), idio, sigma]
   grid%exposures(s, :) = dollars
end do
end subroutine conditional_grid_bands

! ---------------------------------------------------------------- diagnostics

subroutine grid_regression(x, y, confidence, has, coefficients, bands)
! _grid_regressions (one grid): through-zero quadratic OLS of the grid returns on the axis and
! pointwise Student-t intervals of the fitted mean
real(dp), intent(in) :: x(:), y(:), confidence
logical, intent(out) :: has
real(dp), intent(out) :: coefficients(5)
real(dp), allocatable, intent(out) :: bands(:, :)
type(ols_result) :: model
real(dp), allocatable :: design(:, :), prediction(:), cov(:, :)
real(dp) :: q, r2
integer :: i, n
has = .false.
coefficients = nan()
n = size(x)
if (n < 2) return
if (.not. all(is_finite(x)) .or. .not. all(is_finite(y))) return
allocate (design(n, 2))
design(:, 1) = x
design(:, 2) = x*x
if (matrix_rank(design) < 2) return
has = .true.
model = fit_ols(x, y, order=2, fit_intercept=.false.)
prediction = matmul(design, model%params)
if (any(y /= 0.0_dp)) then
   r2 = 1.0_dp - sum((y - prediction)**2)/sum(y**2)
else
   r2 = nan()
end if
coefficients = [model%params(1), model%params(2), 0.0_dp, 2.0_dp, r2]
allocate (bands(n, 6))
bands = nan()
bands(:, 1) = prediction
if (model%df_resid > 0.0_dp) then
   cov = model%cov_params
   q = t_ppf(1.0_dp - 0.5_dp*(1.0_dp - confidence), model%df_resid)
   do i = 1, n
      bands(i, 2) = sqrt(dot_product(design(i, :), matmul(cov, design(i, :))))
   end do
   bands(:, 3) = prediction - q*bands(:, 2)
   bands(:, 4) = prediction + q*bands(:, 2)
end if
bands(:, 5) = confidence
bands(:, 6) = model%df_resid
end subroutine grid_regression

subroutine conditional_shock_tables(covariance, tables, native, return_types)
! _conditional_shock_tables: conditional completions of single-factor anchors. All-LOG factors:
! simple-return tables for anchors -10%, +10%, -1sigma, +1sigma (log1p before, expm1 after the
! solve); otherwise model-coordinate tables for -1sigma, +1sigma. tables(affected, anchored, t)
real(dp), intent(in) :: covariance(:, :)
real(dp), allocatable, intent(out) :: tables(:, :, :)
logical, intent(out) :: native
integer, intent(in), optional :: return_types(:)
real(dp) :: vol(size(covariance, 1)), bump
integer :: nk, f, t, sgn
nk = size(covariance, 1)
native = .false.
if (present(return_types)) native = any(return_types /= FACTOR_RETURN_LOG)
do f = 1, nk
   vol(f) = sqrt(covariance(f, f))
end do
if (native) then
   allocate (tables(nk, nk, 2))
   tables = nan()
   do t = 1, 2
      sgn = 2*t - 3
      do f = 1, nk
         if (covariance(f, f) > 0.0_dp) tables(:, f, t) = &
            conditional_factor_shock(covariance, [f], [sgn*vol(f)])
      end do
   end do
   return
end if
allocate (tables(nk, nk, 4))
tables = nan()
do t = 1, 4
   do f = 1, nk
      select case (t)
      case (1)
         bump = -0.10_dp
      case (2)
         bump = 0.10_dp
      case (3)
         bump = -vol(f)
      case default
         bump = vol(f)
      end select
      if (covariance(f, f) > 0.0_dp .and. bump > -1.0_dp) tables(:, f, t) = &
         expm1(conditional_factor_shock(covariance, [f], [log1p(bump)]))
   end do
end do
end subroutine conditional_shock_tables

function report_diagnostics(rm, date, jacobian, denominator, risk, return_types) result(d)
! report_diagnostics: Euler exhibits, unit-response risk, loading aggregates and conditional
! shock tables (the grid regressions are kept on each stress_grid_t)
type(risk_model_t), intent(in) :: rm
integer, intent(in) :: date
real(dp), intent(in) :: jacobian(:, :), denominator, risk(5)
integer, intent(in), optional :: return_types(:)
type(stress_diagnostics_t) :: d
real(dp), allocatable :: dollars(:), weights(:), beta(:), betas(:, :), fcov(:, :), unit(:), &
   sleeve(:), fb(:), hl(:, :)
integer, allocatable :: order(:), ids(:)
real(dp) :: total, systematic, residual, vols(3), parts(3)
integer :: r, nr, nk, nh, j, kd, row
kd = findloc(rm%dates, date, dim=1)
betas = rm%factor_loadings(:, :, kd)
fcov = rm%factor_covar(:, :, kd)
nr = size(betas, 1); nk = size(betas, 2); nh = size(jacobian, 1)
dollars = sum(jacobian, dim=1)
weights = dollars/denominator
beta = compute_exposures_at_date(rm, weights, date)
total = risk(4); systematic = risk(2); residual = risk(3)
vols = [total, systematic, residual]
d%risk_table(:, 1) = vols
d%risk_table(:, 2) = vols*denominator
if (total /= 0.0_dp) then
   d%risk_table(:, 3) = vols**2/total**2
   d%risk_table(:, 4) = vols**2/total
else
   d%risk_table(:, 3) = vols*0.0_dp
   d%risk_table(:, 4) = vols*0.0_dp
end if
d%factor_euler = compute_portfolio_risk_contributions(beta, fcov)
if (total /= 0.0_dp) then
   d%factor_euler = d%factor_euler*(systematic/total)
else
   d%factor_euler = d%factor_euler*0.0_dp
end if
d%families = model_groups_partition(rm, nk)
d%family_euler = family_sum(d%factor_euler, d%families)
allocate (d%holding_factor_euler(nh, nk))
if (total /= 0.0_dp) then
   hl = matmul(jacobian, betas)/denominator
   fb = matmul(fcov, beta)
   do j = 1, nk
      d%holding_factor_euler(:, j) = hl(:, j)*fb(j)/total
   end do
else
   d%holding_factor_euler = matmul(jacobian, betas*0.0_dp)
end if
allocate (d%unit_response_risk(nr, 3))
do r = 1, nr
   unit = weights*0.0_dp
   unit(r) = 1.0_dp
   d%unit_response_risk(r, :) = compute_tre_decomposition_at_date(rm, unit*0.0_dp, unit, date)
end do
order = argsort(-abs(dollars))
d%has_rest_aggregate = nr > 20
allocate (d%loading_aggregates(merge(2, 1, d%has_rest_aggregate), nk + 4))
row = 0
do j = 1, 2
   if (j == 1) then
      if (.not. d%has_rest_aggregate) cycle
      ids = order(21:)
   else
      ids = order
   end if
   row = row + 1
   sleeve = weights*0.0_dp
   sleeve(ids) = weights(ids)
   parts = compute_tre_decomposition_at_date(rm, sleeve*0.0_dp, sleeve, date)
   d%loading_aggregates(row, 1:nk) = compute_exposures_at_date(rm, sleeve, date)
   d%loading_aggregates(row, nk + 1:nk + 3) = parts
   d%loading_aggregates(row, nk + 4) = sum(dollars(ids))
end do
allocate (d%reported_factor_beta(d%families%n), d%reported_member_count(d%families%n), &
   d%holding_reported_euler(nh, d%families%n))
do j = 1, d%families%n
   d%reported_factor_beta(j) = sum(beta, mask=d%families%member(:, j))
   d%reported_member_count(j) = count(d%families%member(:, j))
   do r = 1, nh
      d%holding_reported_euler(r, j) = sum(d%holding_factor_euler(r, :), mask=d%families%member(:, j))
   end do
end do
call conditional_shock_tables(fcov, d%conditional_shocks, d%native_shock_tables, return_types)
end function report_diagnostics

! ---------------------------------------------------------------- historical replay

subroutine stress_history(p, dates, history, count, config, res)
! _history: validate monthly vectors, record omissions, revalue eligible months and rank them
type(instrument_portfolio_t), intent(in) :: p
integer, intent(in) :: dates(:), count
real(dp), intent(in) :: history(:, :)
type(stress_test_config_t), intent(in) :: config
type(portfolio_stress_result_t), intent(inout) :: res
integer, allocatable :: order(:), cdates(:), selected(:), elig(:), months(:), ym(:)
real(dp), allocatable :: h(:, :), summary(:, :), window(:, :)
integer :: i, n, y, m, dd, j, f
type(historical_selection_t) :: sel
n = size(dates)
if (size(history, 1) /= n .or. size(history, 2) /= size(p%risk_model%factor_loadings, 2)) &
   call qis_error('history needs unique monthly dates and exactly the fitted factors')
allocate (ym(n))
do i = 1, n
   if (count_eq(dates, dates(i)) > 1) call qis_error('history needs unique monthly dates and exactly the fitted factors')
   call date_to_ymd(dates(i), y, m, dd)
   ym(i) = 12*y + m
end do
do i = 1, n
   if (count_eq(ym, ym(i)) > 1) call qis_error('historical input must contain at most one realization per month')
end do
order = argsort(real(dates, dp))
cdates = dates(order)
h = history(order, :)
if (config%has_selection) then
   sel = config%historical_selection
   selected = historical_select(sel, cdates, h, p%risk_date)
   call historical_window(sel, cdates, h, p%risk_date, months, window)
   cdates = months
   h = window
end if
if (any(.not. is_finite(h) .and. .not. is_nan(h))) call qis_error('historical returns must not contain infinite values')
allocate (res%coverage_status(size(cdates)))
res%coverage_dates = cdates
res%coverage_status = HIST_ELIGIBLE
do i = 1, size(cdates)
   if (any(is_nan(h(i, :)))) res%coverage_status(i) = HIST_INCOMPLETE
   if (cdates(i) > p%valuation_date) res%coverage_status(i) = HIST_AFTER_VALUATION
end do
elig = pack([(i, i=1, size(cdates))], res%coverage_status == HIST_ELIGIBLE)
res%has_historical = size(elig) > 0
if (.not. res%has_historical) then
   allocate (res%ranking_rows(0), res%ranking(0, 6), res%historical_dates(0))
   return
end if
res%historical = portfolio_evaluate(p, h(elig, :))
res%historical_dates = cdates(elig)
summary = stress_summary(res%historical, p%reporting_denominator)
if (.not. config%has_selection) then
   order = argsort(summary(:, 2))
   res%ranking_rows = order(1:min(count, size(order)))
else
   allocate (res%ranking_rows(size(selected)))
   do i = 1, size(selected)
      res%ranking_rows(i) = findloc(elig, selected(i), dim=1)
   end do
end if
allocate (res%ranking(size(res%ranking_rows), 6))
res%ranking = nan()
res%ranking(:, 1:3) = summary(res%ranking_rows, :)
if (config%has_selection) then
   f = sel%factor
   do i = 1, size(res%ranking_rows)
      j = res%ranking_rows(i)
      res%ranking(i, 4) = res%historical%factor_log_shocks(j, f)
      if (sel%return_type == FACTOR_RETURN_LOG) then
         res%ranking(i, 5) = res%historical%factor_log_shocks(j, f)
         res%ranking(i, 6) = expm1(res%historical%factor_log_shocks(j, f))
      end if
   end do
end if
end subroutine stress_history

pure integer function count_eq(a, x)
integer, intent(in) :: a(:), x
count_eq = count(a == x)
end function count_eq

! ---------------------------------------------------------------- orchestration

function run_portfolio_stress_test(p, scenarios, history_dates, history, factor_grids, config, &
   return_types) result(res)
! run_portfolio_stress_test: revalue requested, independent / conditional, historical and grid
! shocks through one portfolio; current local risk, Euler diagnostics and accounting exhibits
type(instrument_portfolio_t), intent(in) :: p
type(stress_scenarios_t), intent(in) :: scenarios
integer, intent(in), optional :: history_dates(:)
real(dp), intent(in), optional :: history(:, :)
type(stress_scenarios_t), intent(in), optional :: factor_grids(:)
type(stress_test_config_t), intent(in), optional :: config
integer, intent(in), optional :: return_types(:)
type(portfolio_stress_result_t) :: res
type(stress_test_config_t) :: cfg
real(dp), allocatable :: weights(:), zero(:), w(:), expanded(:, :), shocks(:, :)
real(dp) :: denominator, decomp(3), tre
integer :: h, nh, ng, g, i, nl, l, date
logical :: all_conditional
if (present(config)) cfg = config
date = p%risk_date
denominator = p%reporting_denominator
nh = size(p%holdings)
res%response_jacobian = portfolio_response_jacobian(p)
res%response_exposures = sum(res%response_jacobian, dim=1)
weights = res%response_exposures/denominator
zero = weights*0.0_dp
res%factor_exposures = compute_exposures_at_date(p%risk_model, res%response_exposures, date)
decomp = compute_tre_decomposition_at_date(p%risk_model, zero, weights, date)
tre = compute_tre_at_date(p%risk_model, zero, weights, date)
res%risk = [tre, decomp(2), decomp(3), decomp(1), tre*sqrt(cfg%horizon_years)]
allocate (res%holding_risk(nh, 3))
do h = 1, nh
   w = res%response_jacobian(h, :)/denominator
   decomp = compute_tre_decomposition_at_date(p%risk_model, zero, w, date)
   res%holding_risk(h, :) = [compute_tre_at_date(p%risk_model, zero, w, date), decomp(2), decomp(3)]
end do
res%requested%valuation = portfolio_evaluate(p, resolve_scenarios(scenarios, p%risk_model, date, &
   return_types=return_types))
res%independent%valuation = portfolio_evaluate(p, resolve_scenarios(scenarios, p%risk_model, date, &
   MODE_INDEPENDENT, return_types))
res%has_conditional = cfg%include_conditional_comparison
if (res%has_conditional) res%conditional%valuation = portfolio_evaluate(p, &
   resolve_scenarios(scenarios, p%risk_model, date, MODE_CONDITIONAL, return_types))
call fill_batch(res%requested)
call fill_batch(res%independent)
if (res%has_conditional) call fill_batch(res%conditional)
res%all_funded = .true.
do h = 1, nh
   if (.not. holding_is_delta_one(p%holdings(h))) res%all_funded = .false.
end do
ng = 0
if (present(factor_grids)) ng = size(factor_grids)
allocate (res%grids(ng))
do g = 1, ng
   expanded = expanded_anchors(factor_grids(g), p%risk_model, date, return_types)
   shocks = resolve_scenarios(factor_grids(g), p%risk_model, date, return_types=return_types)
   res%grids(g)%valuation = portfolio_evaluate(p, shocks)
   res%grids(g)%summary = stress_summary(res%grids(g)%valuation, denominator)
   res%grids(g)%expanded_factors = [(any(.not. is_nan(expanded(:, i))), i=1, size(expanded, 2))]
   if (factor_grids(g)%has_axis) res%grids(g)%axis = factor_grids(g)%axis
   all_conditional = .true.
   do i = 1, size(expanded, 1)
      if (scenario_row_mode(factor_grids(g), i) /= MODE_CONDITIONAL) all_conditional = .false.
   end do
   res%grids(g)%band_status = BAND_DISABLED
   if (cfg%ordinary_asset_bands .and. all_conditional) then
      call conditional_grid_bands(p, res%grids(g)%valuation%factor_log_shocks, expanded, &
         res%grids(g)%summary(:, 3), cfg%horizon_years, cfg%confidence, res%grids(g))
      res%grids(g)%band_status = BAND_COMPUTED
   else if (cfg%ordinary_asset_bands) then
      res%grids(g)%band_status = BAND_UNAVAILABLE
   end if
   if (factor_grids(g)%has_axis) call grid_regression(factor_grids(g)%axis, &
      res%grids(g)%summary(:, 3), cfg%confidence, res%grids(g)%has_regression, &
      res%grids(g)%regression, res%grids(g)%regression_bands)
end do
if (present(history_dates) .and. present(history)) then
   call stress_history(p, history_dates, history, cfg%historical_count, cfg, res)
else
   if (cfg%has_selection) call qis_error('factor-based historical selection requires a scenario history')
   allocate (res%coverage_dates(0), res%coverage_status(0), res%ranking_rows(0), res%ranking(0, 6), &
      res%historical_dates(0))
end if
nl = 0
do h = 1, nh
   nl = nl + size(p%holdings(h)%legs)
end do
associate (t => res%leg_terms)
   allocate (t%holding(nl), t%leg(nl), t%instrument_type(nl), t%underlying_id(nl), &
      t%response_id(nl), t%response_basis(nl), t%currency(nl), t%spot0(nl), t%quantity(nl), &
      t%multiplier(nl), t%strike(nl))
   i = 0
   do h = 1, nh
      do l = 1, size(p%holdings(h)%legs)
         i = i + 1
         associate (leg => p%holdings(h)%legs(l), q => p%underlyings(p%holdings(h)%legs(l)%underlying_id))
            t%holding(i) = h; t%leg(i) = l
            t%instrument_type(i) = leg%instrument_type
            t%underlying_id(i) = leg%underlying_id
            t%response_id(i) = q%response_id
            t%response_basis(i) = q%response_basis
            t%spot0(i) = q%spot0
            t%currency(i) = q%currency
            t%quantity(i) = leg%quantity
            t%multiplier(i) = leg%multiplier
            t%strike(i) = merge(leg%strike, nan(), leg%instrument_type == INSTRUMENT_CALL .or. &
               leg%instrument_type == INSTRUMENT_PUT)
         end associate
      end do
   end do
end associate
res%reporting_denominator = denominator
res%horizon_years = cfg%horizon_years
res%confidence = cfg%confidence
res%historical_count = cfg%historical_count
if (cfg%has_selection) res%historical_count = cfg%historical_selection%count
res%diagnostics = report_diagnostics(p%risk_model, date, res%response_jacobian, denominator, &
   res%risk, return_types)
res%has_accounting = p%has_accounting
if (p%has_accounting) then
   res%accounting_summary = accounting_summary(p%accounting)
   allocate (res%valuation_covered(size(p%accounting%mtm)))
   res%valuation_covered = .false.
   do h = 1, nh
      if (p%holdings(h)%position > 0) res%valuation_covered(p%holdings(h)%position) = .true.
   end do
end if
res%factor_betas = res%factor_exposures/denominator
res%holding_factor_exposures = matmul(res%response_jacobian, portfolio_betas(p))
res%factor_group_exposures = compute_factor_group_exposures_at_date(p%risk_model, res%response_exposures, date)
res%response_risk_contributions = compute_marginal_tre_at_date(p%risk_model, zero, weights, date)
res%factor_loadings = portfolio_betas(p)
res%factor_covariance = p%risk_model%factor_covar(:, :, p%date_index)
res%residual_variances = p%risk_model%residual_vars(:, p%date_index)
allocate (res%positions(nh, 3))
res%positions(:, 1) = res%requested%valuation%observed_mtm
res%positions(:, 2) = res%requested%valuation%model_baseline
res%positions(:, 3) = res%requested%valuation%basis_offset
contains
subroutine fill_batch(b)
   type(stress_batch_t), intent(inout) :: b
   b%summary = stress_summary(b%valuation, denominator)
   b%attribution = stress_attribution(p, b%valuation, res%response_jacobian)
end subroutine fill_batch
end function run_portfolio_stress_test

! ---------------------------------------------------------------- clusters

function compute_cluster_contributions(res, response_cluster, max_groups) result(cc)
! compute_cluster_contributions: response_cluster(r) is the fitted cluster code (> 0) of each
! response, 0 for a missing / NaN membership. Sums exact holding P&L, factor exposures and
! canonical Euler allocations by cluster (UNASSIGNED / MULTIPLE buckets for incomplete or
! multi-cluster holdings) and collapses the presentation remainder into OTHER
type(portfolio_stress_result_t), intent(in) :: res
integer, intent(in) :: response_cluster(:)
integer, intent(in), optional :: max_groups
type(cluster_contributions_t) :: cc
integer, allocatable :: first(:), order(:), special(:), regular(:), gidx(:)
logical, allocatable :: declared(:)
real(dp), allocatable :: residual(:), shares(:, :), holding_residual(:), systematic(:), &
   gross(:), pnl(:, :)
real(dp) :: denominator, total_vol, target, source_total
integer :: h, nh, nr, nk, r, c, ng, mg, i, b, nb, ns, nkeep, code
logical :: unassigned
mg = 8
if (present(max_groups)) mg = max_groups
if (mg < 3) call qis_error('max_groups must accommodate special and remainder buckets')
nh = size(res%response_jacobian, 1); nr = size(res%response_jacobian, 2)
nk = size(res%factor_exposures)
if (size(response_cluster) /= nr) call qis_error('Cluster membership contains unknown response IDs')
allocate (cc%holding_cluster(nh), declared(nr))
do h = 1, nh
   declared = res%response_jacobian(h, :) /= 0.0_dp
   do i = 1, size(res%leg_terms%holding)
      if (res%leg_terms%holding(i) == h .and. res%leg_terms%response_id(i) > 0) &
         declared(res%leg_terms%response_id(i)) = .true.
   end do
   unassigned = .not. any(declared)
   code = 0
   do r = 1, nr
      if (.not. declared(r)) cycle
      if (response_cluster(r) <= 0) then
         unassigned = .true.
      else if (code == 0) then
         code = response_cluster(r)
      else if (code /= response_cluster(r)) then
         code = CLUSTER_MULTIPLE
      end if
   end do
   if (unassigned) then
      cc%holding_cluster(h) = CLUSTER_UNASSIGNED
   else
      cc%holding_cluster(h) = code
   end if
end do
! groupby(sort=False): first-appearance order, then descending gross mark (stable)
allocate (first(0))
do h = 1, nh
   if (.not. any(first == cc%holding_cluster(h))) first = [first, cc%holding_cluster(h)]
end do
ng = size(first)
denominator = res%reporting_denominator
allocate (gross(ng), gidx(nh))
do h = 1, nh
   gidx(h) = findloc(first, cc%holding_cluster(h), dim=1)
end do
do c = 1, ng
   gross(c) = sum(abs(res%positions(:, 1)), mask=gidx == c)
end do
order = argsort(-gross)
cc%order = first(order)
do h = 1, nh
   gidx(h) = findloc(cc%order, cc%holding_cluster(h), dim=1)
end do
allocate (cc%summary(ng, 4), cc%factor_dollars(ng, nk), cc%factor_risk(ng, nk), cc%risk(ng, 4))
cc%summary = 0.0_dp; cc%factor_dollars = 0.0_dp; cc%factor_risk = 0.0_dp; cc%risk = 0.0_dp
systematic = sum(res%diagnostics%holding_factor_euler, dim=2)
residual = res%response_risk_contributions(:, 3)
total_vol = res%risk(4)
target = 0.0_dp
if (total_vol /= 0.0_dp) target = res%risk(3)**2/total_vol
source_total = sum(residual)
if (source_total /= 0.0_dp) then
   residual = residual*(target/source_total)
else if (.not. abs(target) <= 1.0e-14_dp) then
   call qis_error('Missing canonical residual Euler contributions')
end if
allocate (shares(nh, nr))
do r = 1, nr
   if (res%response_exposures(r) /= 0.0_dp) then
      shares(:, r) = res%response_jacobian(:, r)/res%response_exposures(r)
   else
      shares(:, r) = 0.0_dp
   end if
end do
where (is_nan(shares)) shares = 0.0_dp
holding_residual = matmul(shares, residual)
do h = 1, nh
   c = gidx(h)
   cc%summary(c, 1) = cc%summary(c, 1) + res%positions(h, 1)
   cc%summary(c, 2) = cc%summary(c, 2) + abs(res%positions(h, 1))
   cc%summary(c, 3) = cc%summary(c, 3) + 1.0_dp
   cc%factor_dollars(c, :) = cc%factor_dollars(c, :) + res%holding_factor_exposures(h, :)
   cc%factor_risk(c, :) = cc%factor_risk(c, :) + res%diagnostics%holding_factor_euler(h, :)
   cc%risk(c, 1) = cc%risk(c, 1) + systematic(h)
   cc%risk(c, 2) = cc%risk(c, 2) + holding_residual(h)
end do
cc%summary(:, 4) = cc%summary(:, 1)/denominator
cc%factor_exposures = cc%factor_dollars/denominator
cc%risk(:, 3) = cc%risk(:, 1) + cc%risk(:, 2)
if (total_vol /= 0.0_dp) then
   cc%risk(:, 4) = cc%risk(:, 3)/total_vol
else
   cc%risk(:, 4) = 0.0_dp
end if
! scenario P&L by batch: requested, independent, [conditional], [historical]
nb = 2
if (res%has_conditional) nb = nb + 1
if (res%has_historical) nb = nb + 1
allocate (cc%batch_scenarios(nb))
cc%batch_scenarios(1) = size(res%requested%valuation%pnl, 1)
cc%batch_scenarios(2) = size(res%independent%valuation%pnl, 1)
b = 2
if (res%has_conditional) then
   b = b + 1; cc%batch_scenarios(b) = size(res%conditional%valuation%pnl, 1)
end if
if (res%has_historical) then
   b = b + 1; cc%batch_scenarios(b) = size(res%historical%pnl, 1)
end if
allocate (cc%scenario_pnl(ng, maxval(cc%batch_scenarios), nb))
cc%scenario_pnl = nan()
b = 0
call add_batch(res%requested%valuation)
call add_batch(res%independent%valuation)
if (res%has_conditional) call add_batch(res%conditional%valuation)
if (res%has_historical) call add_batch(res%historical)
cc%scenario_nav = cc%scenario_pnl/denominator
if (any(abs(sum(cc%factor_dollars, dim=1) - res%factor_exposures) > 1.0e-7_dp + &
    1.0e-7_dp*abs(res%factor_exposures))) call qis_error('cluster factor exposures do not reconcile')
if (abs(sum(cc%risk(:, 3)) - total_vol) > 1.0e-12_dp + 1.0e-7_dp*abs(total_vol)) &
   call qis_error('cluster risk does not reconcile')
cc%display_groups = cc%order
if (ng > mg) then
   special = pack(cc%order, cc%order == CLUSTER_UNASSIGNED .or. cc%order == CLUSTER_MULTIPLE)
   regular = pack(cc%order, .not. (cc%order == CLUSTER_UNASSIGNED .or. cc%order == CLUSTER_MULTIPLE))
   nkeep = max(0, min(size(regular), mg - size(special) - 1))
   do c = 1, ng
      if (any(special == cc%order(c))) cycle
      if (any(regular(1:nkeep) == cc%order(c))) cycle
      cc%display_groups(c) = CLUSTER_OTHER
   end do
end if
contains
subroutine add_batch(v)
   type(portfolio_valuation_result_t), intent(in) :: v
   real(dp), allocatable :: total(:)
   integer :: hh
   b = b + 1
   ns = size(v%pnl, 1)
   allocate (pnl(ng, ns))
   pnl = 0.0_dp
   do hh = 1, nh
      pnl(gidx(hh), :) = pnl(gidx(hh), :) + v%pnl(:, hh)
   end do
   total = valuation_portfolio_pnl(v)
   if (any(abs(sum(pnl, dim=1) - total) > 1.0e-7_dp + 1.0e-7_dp*abs(total))) &
      call qis_error('cluster P&L does not reconcile')
   cc%scenario_pnl(:, 1:ns, b) = pnl
   deallocate (pnl)
end subroutine add_batch
end function compute_cluster_contributions

! ---------------------------------------------------------------- beta intervals

subroutine validate_beta_intervals(estimate, lower, upper, confidence, target)
! validate_beta_intervals: each row has a finite estimate and ordered (possibly open) bounds, or
! is entirely missing; benchmark bounds must contain the estimate
real(dp), intent(in) :: estimate(:), lower(:), upper(:), confidence
integer, intent(in) :: target
logical :: valid(size(estimate))
if (.not. (confidence > 0.0_dp .and. confidence < 1.0_dp)) &
   call qis_error('beta_interval_confidence must be between zero and one')
if (target /= INTERVAL_PRODUCTION .and. target /= INTERVAL_BENCHMARK) &
   call qis_error('beta_interval_target must be production or benchmark')
if (size(estimate) == 0 .or. size(lower) /= size(estimate) .or. size(upper) /= size(estimate)) &
   call qis_error('factor_beta_intervals requires unique labels and estimate/lower/upper')
valid = is_finite(estimate) .and. .not. is_nan(lower) .and. .not. is_nan(upper) .and. &
   lower /= pos_inf() .and. upper /= -pos_inf()
if (.not. all(valid .or. (is_nan(estimate) .and. is_nan(lower) .and. is_nan(upper)))) &
   call qis_error('interval rows require a finite estimate and valid bounds, or are entirely missing')
if (any(valid .and. lower > upper)) call qis_error('interval lower bound must not exceed upper bound')
if (target == INTERVAL_BENCHMARK) then
   if (any(valid .and. (lower > estimate .or. estimate > upper))) &
      call qis_error('interval bounds must contain the benchmark estimate')
end if
end subroutine validate_beta_intervals

subroutine validate_production_estimates(factor_betas, estimate)
! validate_production_estimates: supplied production estimates match the reported betas
! (numpy.allclose, rtol = 1e-9, atol = 1e-12)
real(dp), intent(in) :: factor_betas(:), estimate(:)
if (any(.not. is_nan(estimate) .and. .not. (abs(estimate - factor_betas) <= &
    1.0e-12_dp + 1.0e-9_dp*abs(factor_betas)))) &
   call qis_error('production interval estimates must match reported production betas')
end subroutine validate_production_estimates

function portfolio_beta_interval_table(res, estimate, lower, upper, confidence, target, status, &
   return_types) result(t)
! portfolio_beta_interval_table: intervals aligned to the factors (NaN rows = not supplied),
! dollar conversion by the reporting denominator and the default interval status
type(portfolio_stress_result_t), intent(in) :: res
real(dp), intent(in) :: estimate(:), lower(:), upper(:), confidence
integer, intent(in) :: target
integer, intent(in), optional :: status(:), return_types(:)
type(beta_interval_table_t) :: t
integer :: f, nk
nk = size(res%factor_betas)
if (size(estimate) /= nk) call qis_error('intervals must be aligned to the factors')
call validate_beta_intervals(estimate, lower, upper, confidence, target)
if (target == INTERVAL_PRODUCTION) call validate_production_estimates(res%factor_betas, estimate)
t%production_beta = res%factor_betas
t%estimate = estimate
t%lower = lower
t%upper = upper
t%confidence = confidence
allocate (t%status(nk), t%unit(nk), t%dollar(nk, 4))
do f = 1, nk
   if (is_nan(estimate(f))) then
      t%status(f) = STATUS_NOT_SUPPLIED
   else if (.not. is_finite(lower(f)) .or. .not. is_finite(upper(f))) then
      t%status(f) = STATUS_UNBOUNDED
   else
      t%status(f) = STATUS_APPROXIMATE
   end if
   if (present(status)) then
      if (status(f) > 0) t%status(f) = status(f)
   end if
   t%unit(f) = UNIT_LOG_CHANGE
   if (present(return_types)) then
      if (return_types(f) /= FACTOR_RETURN_LOG) t%unit(f) = UNIT_INDEX_POINT
   end if
end do
t%dollar(:, 1) = t%production_beta*res%reporting_denominator
t%dollar(:, 2) = estimate*res%reporting_denominator
t%dollar(:, 3) = lower*res%reporting_denominator
t%dollar(:, 4) = upper*res%reporting_denominator
end function portfolio_beta_interval_table

end module qis_stress_analytics
