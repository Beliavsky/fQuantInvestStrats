! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/attribution/model_layer.py: full-sample OLS/HAC model-layer alpha/beta
! attribution, the current EWMA-WLS regression attribution with joint HAC inference, EWMA stage
! Sharpes, the expanding-prefix EWMA-WLS alpha path, full-sample and current-EWMA Sharpe
! contributions, the point-in-time lagged-EWMA-beta alpha attribution and its post-warm-up
! cumulative alpha. Also the numeric helpers of qis/plots/derived/model_layer_attribution.py
! (_compute_ewma_stage_sharpes, _compute_ewma_sharpe_contributions,
! _compute_in_sample_sharpe_contributions, _compute_rolling_ewma_regression_alpha, and the
! latest-row extraction of _current_stage_sharpes).
!
! Data mapping (pandas -> Fortran):
! - NAV series are columns on one common date grid (serial dates), NaN = missing.
! - periodic returns are (t, k) with columns Benchmark, Risk Layer, Signal Layer, Full Model
!   and optionally Full Model Net (PR_* indices); their dates are in %dates.
! - regression tables are (row, column) with rows ML_ROW_* and columns ML_COL_*.
! - component-return frames are (t, c) with the column labels in %component_names.
! - dates that pandas reports as None/NaT are NO_DATE.
module qis_model_layer
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_timeseries, only: tseries, ts_new
use qis_returns, only: to_returns
use qis_dates, only: get_annualization_factor
use qis_np_ops, only: var, std
use qis_regression, only: ols_alpha_beta_hac_result, estimate_ols_alpha_beta_hac, &
   ewma_alpha_beta_hac_result, estimate_ewma_alpha_beta_hac, matrix_rank
use qis_ewm, only: compute_ewm, compute_ewm_vol, compute_ewm_beta_alpha_forecast, &
   compute_ewm_sharpe, MEAN_ADJ_EWMA, MEAN_ADJ_INSAMPLE, INIT_X0, INIT_ZERO, NAN_ZERO_FILL
implicit none
private
public :: model_layer_alpha_beta_t, model_layer_ewma_alpha_t, model_layer_ewma_regression_t, &
   model_layer_cumulative_alpha_t, sharpe_contributions_t, &
   compute_model_layer_alpha_beta_attribution, compute_model_layer_ewma_regression_attribution, &
   compute_model_layer_ewma_stage_sharpes, compute_model_layer_rolling_ewma_regression_alpha, &
   compute_model_layer_in_sample_sharpe_contributions, &
   compute_model_layer_ewma_sharpe_contributions, compute_model_layer_ewma_alpha_attribution, &
   compute_model_layer_cumulative_alpha_after_warmup, get_cumulative_alpha, &
   ewma_annualised_components, ewma_annualised_alpha, current_stage_sharpes, &
   to_common_model_layer_returns, column_index, ewma_alpha_column_names

integer, parameter, public :: ML_NAME_LEN = 32
integer, parameter, public :: NO_DATE = -huge(1)
integer, parameter, public :: ALPHA_HAC_LAGS = 3
real(dp), parameter, public :: ALPHA_CONFIDENCE_LEVEL = 0.95_dp

! periodic-return columns
integer, parameter, public :: PR_BENCHMARK = 1, PR_RISK = 2, PR_SIGNAL = 3, PR_FULL = 4, &
   PR_FULL_NET = 5
character(len=ML_NAME_LEN), parameter, public :: PERIODIC_RETURN_NAMES(5) = [character( &
   len=ML_NAME_LEN) :: 'Benchmark', 'Risk Layer', 'Signal Layer', 'Full Model', 'Full Model Net']

! regression-table rows and columns
integer, parameter, public :: ML_ROW_BENCHMARK = 1, ML_ROW_RISK = 2, ML_ROW_SIGNAL = 3, &
   ML_ROW_INTEGRATION = 4, ML_ROW_FULL = 5, ML_ROW_FULL_NET = 6
character(len=ML_NAME_LEN), parameter, public :: ML_ROW_NAMES(6) = [character(len=ML_NAME_LEN) :: &
   'Benchmark', 'Risk Layer', 'Signal Layer', 'Integration', 'Full Model', 'Full Model Net']
integer, parameter, public :: ML_COL_ALPHA = 1, ML_COL_ALPHA_AN = 2, ML_COL_BETA = 3, &
   ML_COL_R2 = 4, ML_COL_ALPHA_PVALUE = 5, ML_COL_ALPHA_HAC_SE = 6, ML_COL_AN_CI_LOW = 7, &
   ML_COL_AN_CI_HIGH = 8
character(len=ML_NAME_LEN), parameter, public :: ML_COL_NAMES(8) = [character(len=ML_NAME_LEN) :: &
   'Alpha', 'Alpha (an)', 'Beta', 'R2', 'Alpha p-value', 'Alpha HAC SE', 'An Alpha CI Low', &
   'An Alpha CI High']

! ModelLayerAlphaBetaAttribution
type :: model_layer_alpha_beta_t
   integer, allocatable :: dates(:)
   real(dp), allocatable :: periodic_returns(:, :)       ! (t, 4|5)
   real(dp), allocatable :: regression_table(:, :)       ! (5|6, 8)
   real(dp), allocatable :: component_returns(:, :)      ! (t, 8|10)
   character(len=ML_NAME_LEN), allocatable :: component_names(:)
   real(dp), allocatable :: annualised_components(:)
   character(len=16) :: freq = 'QE'
   integer :: hac_lags = ALPHA_HAC_LAGS
   real(dp) :: confidence_level = ALPHA_CONFIDENCE_LEVEL
   logical :: has_net = .false.
end type model_layer_alpha_beta_t

! ModelLayerEwmaRegressionAttribution
type :: model_layer_ewma_regression_t
   integer, allocatable :: dates(:)
   real(dp), allocatable :: periodic_returns(:, :)
   real(dp), allocatable :: weights(:)
   real(dp), allocatable :: regression_table(:, :)
   real(dp), allocatable :: component_returns(:, :)
   character(len=ML_NAME_LEN), allocatable :: component_names(:)
   real(dp), allocatable :: annualised_components(:)
   real(dp), allocatable :: annualised_alpha_covariance(:, :)  ! risk, signal, integration
   real(dp), allocatable :: parameter_covariance(:, :)  ! direct layers x (Intercept, Beta)
   character(len=16) :: freq = 'ME'
   integer :: span = 36
   real(dp) :: ewm_lambda = 0, effective_nobs = 0, confidence_level = ALPHA_CONFIDENCE_LEVEL
   integer :: nobs = 0, hac_lags = ALPHA_HAC_LAGS
   logical :: has_net = .false.
end type model_layer_ewma_regression_t

! ModelLayerEwmaAlphaAttribution
type :: model_layer_ewma_alpha_t
   integer, allocatable :: dates(:)
   real(dp), allocatable :: periodic_returns(:, :)
   real(dp), allocatable :: estimated_betas(:, :)     ! (t, 3): Risk Layer, Signal Layer, Full Model
   real(dp), allocatable :: applied_betas(:, :)
   real(dp), allocatable :: component_returns(:, :)
   character(len=ML_NAME_LEN), allocatable :: component_names(:)
   real(dp), allocatable :: cumulative_alpha(:, :)
   real(dp), allocatable :: expanding_annualised_alpha(:, :)
   character(len=ML_NAME_LEN), allocatable :: alpha_names(:)
   character(len=16) :: freq = 'ME'
   integer :: beta_span = 36, beta_lag = 1
   real(dp) :: beta_init_value = 1.0_dp
   integer :: mean_adj_type = MEAN_ADJ_EWMA
   integer :: nav_start_date = NO_DATE
   logical :: has_net = .false.
end type model_layer_ewma_alpha_t

! ModelLayerCumulativeAlphaAttribution
type :: model_layer_cumulative_alpha_t
   integer, allocatable :: alpha_dates(:), cumulative_dates(:)
   real(dp), allocatable :: alpha_returns(:, :)
   real(dp), allocatable :: cumulative_alpha(:, :)   ! zero row at the base date first
   character(len=ML_NAME_LEN), allocatable :: alpha_names(:)
   integer :: base_date = NO_DATE, first_alpha_date = NO_DATE, warmup_periods = 12
   character(len=16) :: freq = 'ME'
   integer :: beta_span = 36, beta_lag = 1, mean_adj_type = MEAN_ADJ_EWMA
   real(dp) :: beta_init_value = 1.0_dp
end type model_layer_cumulative_alpha_t

! labelled Series of Sharpe contributions
type :: sharpe_contributions_t
   character(len=ML_NAME_LEN), allocatable :: names(:)
   real(dp), allocatable :: values(:)
end type sharpe_contributions_t

contains

! ------------------------------------------------------------ helpers

pure integer function column_index(names, name) result(k)
! position of a label in a label array, 0 when absent
character(len=*), intent(in) :: names(:), name
integer :: i
k = 0
do i = 1, size(names)
   if (trim(names(i)) == trim(name)) then
      k = i
      return
   end if
end do
end function column_index

function get_col(x, names, name) result(c)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: names(:), name
real(dp) :: c(size(x, 1))
integer :: k
k = column_index(names, name)
if (k == 0) call qis_error('missing column '//trim(name))
c = x(:, k)
end function get_col

subroutine validate_positive_integer(value, name)
! _validate_positive_integer
integer, intent(in) :: value
character(len=*), intent(in) :: name
if (value < 1) call qis_error(name//' must be a positive integer, got '//str(value))
end subroutine validate_positive_integer

function stack_navs(benchmark_nav, risk_layer_nav, signal_layer_nav, full_model_nav, &
   full_model_net_nav) result(navs)
real(dp), intent(in) :: benchmark_nav(:), risk_layer_nav(:), signal_layer_nav(:), full_model_nav(:)
real(dp), intent(in), optional :: full_model_net_nav(:)
real(dp), allocatable :: navs(:, :)
integer :: k
k = 4
if (present(full_model_net_nav)) k = 5
allocate (navs(size(benchmark_nav), k))
if (size(risk_layer_nav) /= size(benchmark_nav) .or. size(signal_layer_nav) /= size(benchmark_nav) &
   .or. size(full_model_nav) /= size(benchmark_nav)) call qis_error('NAVs must share the date grid')
navs(:, 1) = benchmark_nav
navs(:, 2) = risk_layer_nav
navs(:, 3) = signal_layer_nav
navs(:, 4) = full_model_nav
if (present(full_model_net_nav)) then
   if (size(full_model_net_nav) /= size(benchmark_nav)) call qis_error('NAVs must share the date grid')
   navs(:, 5) = full_model_net_nav
end if
end function stack_navs

subroutine to_common_model_layer_returns(dates, navs, freq, out_dates, returns, nav_start_date)
! _to_common_model_layer_returns: trim to the common valid range, convert to log returns at
! freq and drop every date with a non-finite return in any layer
integer, intent(in) :: dates(:)
real(dp), intent(in) :: navs(:, :)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: returns(:, :)
integer, intent(out), optional :: nav_start_date
type(tseries) :: ts, r
integer :: j, first_valid, last_valid, n, i, f, l
logical, allocatable :: keep(:)
if (size(dates) /= size(navs, 1)) call qis_error('dates and NAVs must have the same length')
first_valid = -huge(1); last_valid = huge(1)
do j = 1, size(navs, 2)
   f = 0; l = 0
   do i = 1, size(navs, 1)
      if (.not. is_nan(navs(i, j))) then
         if (f == 0) f = i
         l = i
      end if
   end do
   if (f == 0) call qis_error('model-layer NAV inputs contain an all-missing series')
   first_valid = max(first_valid, f)
   last_valid = min(last_valid, l)
end do
if (first_valid >= last_valid) call qis_error('model-layer NAVs have no common valid sample')
ts = ts_new(dates(first_valid:last_valid), navs(first_valid:last_valid, :))
r = to_returns(ts, is_log_returns=.true., freq=freq)
n = size(r%dates)
keep = [(all(is_finite(r%x(i, :))), i=1, n)]
out_dates = pack(r%dates, keep)
allocate (returns(count(keep), size(navs, 2)))
do j = 1, size(navs, 2)
   returns(:, j) = pack(r%x(:, j), keep)
end do
if (size(out_dates) < 3) call qis_error('model-layer attribution requires at least three common returns')
if (abs(var(returns(:, 1), 0)) <= 1.0e-8_dp) &
   call qis_error('model-layer attribution requires varying benchmark returns')
if (present(nav_start_date)) then
   nav_start_date = NO_DATE
   if (all(is_finite(navs(first_valid, :))) .and. all(navs(first_valid, :) > 0.0_dp)) &
      nav_start_date = dates(first_valid)
end if
end subroutine to_common_model_layer_returns

function benchmark_table_row() result(row)
real(dp) :: row(8)
row = [0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
end function benchmark_table_row

! ------------------------------------------------------------ full-sample attribution

function compute_model_layer_alpha_beta_attribution(dates, benchmark_nav, risk_layer_nav, &
   signal_layer_nav, full_model_nav, freq, full_model_net_nav, hac_lags, confidence_level) &
   result(res)
! compute_model_layer_alpha_beta_attribution: full-sample OLS decomposition of model-layer log
! returns with Bartlett-HAC alpha inference (freq default 'QE')
integer, intent(in) :: dates(:)
real(dp), intent(in) :: benchmark_nav(:), risk_layer_nav(:), signal_layer_nav(:), full_model_nav(:)
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: full_model_net_nav(:)
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_level
type(model_layer_alpha_beta_t) :: res
real(dp), allocatable :: navs(:, :), layer(:, :), b(:)
type(ols_alpha_beta_hac_result) :: o
real(dp) :: an
integer :: nt, il, nl, nc
res%freq = 'QE'
if (present(freq)) res%freq = freq
if (present(hac_lags)) res%hac_lags = hac_lags
if (present(confidence_level)) res%confidence_level = confidence_level
if (res%hac_lags < 0) call qis_error('hac_lags must be non-negative, got '//str(res%hac_lags))
if (.not. (res%confidence_level > 0.0_dp .and. res%confidence_level < 1.0_dp)) &
   call qis_error('confidence_level must be between zero and one')
res%has_net = present(full_model_net_nav)
navs = stack_navs(benchmark_nav, risk_layer_nav, signal_layer_nav, full_model_nav, full_model_net_nav)
call to_common_model_layer_returns(dates, navs, trim(res%freq), res%dates, res%periodic_returns)
nt = size(res%dates)
nl = merge(6, 5, res%has_net)
! layer returns in regression-row order
allocate (layer(nt, nl))
layer(:, ML_ROW_BENCHMARK) = res%periodic_returns(:, PR_BENCHMARK)
layer(:, ML_ROW_RISK) = res%periodic_returns(:, PR_RISK)
layer(:, ML_ROW_SIGNAL) = res%periodic_returns(:, PR_SIGNAL)
layer(:, ML_ROW_INTEGRATION) = res%periodic_returns(:, PR_FULL) - res%periodic_returns(:, PR_RISK) &
   - res%periodic_returns(:, PR_SIGNAL)
layer(:, ML_ROW_FULL) = res%periodic_returns(:, PR_FULL)
if (res%has_net) layer(:, ML_ROW_FULL_NET) = res%periodic_returns(:, PR_FULL_NET)
an = get_annualization_factor(trim(res%freq))
allocate (res%regression_table(nl, 8))
res%regression_table(1, :) = benchmark_table_row()
b = layer(:, ML_ROW_BENCHMARK)
do il = 2, nl
   o = estimate_ols_alpha_beta_hac(b, layer(:, il), res%hac_lags, res%confidence_level)
   res%regression_table(il, :) = [o%alpha, an*o%alpha, o%beta, o%r_squared, o%alpha_pvalue, &
      o%alpha_hac_se, an*o%alpha_confidence_interval(1), an*o%alpha_confidence_interval(2)]
end do
nc = merge(10, 8, res%has_net)
allocate (res%component_returns(nt, nc), res%component_names(nc))
res%component_names(1:8) = [character(len=ML_NAME_LEN) :: 'Benchmark Return', &
   'Risk Layer Return', 'Signal Layer Return', 'Systematic Return', 'Risk Layer Alpha', &
   'Signal Layer Alpha', 'Integration Alpha', 'Full Model Return']
associate (c => res%component_returns, beta => res%regression_table(:, ML_COL_BETA))
   c(:, 1) = b
   c(:, 2) = layer(:, ML_ROW_RISK)
   c(:, 3) = layer(:, ML_ROW_SIGNAL)
   c(:, 4) = beta(ML_ROW_FULL)*b
   c(:, 5) = layer(:, ML_ROW_RISK) - beta(ML_ROW_RISK)*b
   c(:, 6) = layer(:, ML_ROW_SIGNAL) - beta(ML_ROW_SIGNAL)*b
   c(:, 7) = layer(:, ML_ROW_FULL) - (c(:, 4) + c(:, 5) + c(:, 6))
   c(:, 8) = layer(:, ML_ROW_FULL)
   if (res%has_net) then
      res%component_names(9:10) = [character(len=ML_NAME_LEN) :: 'Trading Cost Drag', &
         'Full Model Net Return']
      c(:, 9) = layer(:, ML_ROW_FULL_NET) - layer(:, ML_ROW_FULL)
      c(:, 10) = layer(:, ML_ROW_FULL_NET)
   end if
end associate
if (.not. all(is_finite(res%component_returns))) &
   call qis_error('model-layer components contain non-finite values')
res%annualised_components = an*sum(res%component_returns, dim=1)/real(nt, dp)
end function compute_model_layer_alpha_beta_attribution

! ------------------------------------------------------------ EWMA-WLS regression attribution

function compute_model_layer_ewma_regression_attribution(dates, benchmark_nav, risk_layer_nav, &
   signal_layer_nav, full_model_nav, freq, full_model_net_nav, span, hac_lags, &
   confidence_level) result(res)
! compute_model_layer_ewma_regression_attribution: current EWMA-WLS decomposition with joint
! Bartlett-HAC inference (freq default 'ME', span default 36)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: benchmark_nav(:), risk_layer_nav(:), signal_layer_nav(:), full_model_nav(:)
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: full_model_net_nav(:)
integer, intent(in), optional :: span, hac_lags
real(dp), intent(in), optional :: confidence_level
type(model_layer_ewma_regression_t) :: res
type(ewma_alpha_beta_hac_result) :: e
real(dp), allocatable :: navs(:, :), b(:)
real(dp) :: an
integer :: nt, ne, il, nc, i, j, k, nd
integer, allocatable :: eq(:), idx(:)
res%freq = 'ME'
if (present(freq)) res%freq = freq
if (present(span)) res%span = span
if (present(hac_lags)) res%hac_lags = hac_lags
if (present(confidence_level)) res%confidence_level = confidence_level
call validate_positive_integer(res%span, 'span')
res%has_net = present(full_model_net_nav)
navs = stack_navs(benchmark_nav, risk_layer_nav, signal_layer_nav, full_model_nav, full_model_net_nav)
call to_common_model_layer_returns(dates, navs, trim(res%freq), res%dates, res%periodic_returns)
call ewma_regression_core(res%periodic_returns, res%has_net, res%span, res%hac_lags, &
   res%confidence_level, e)
nt = size(res%dates)
ne = merge(5, 4, res%has_net)
an = get_annualization_factor(trim(res%freq))
allocate (res%regression_table(ne + 1, 8))
res%regression_table(1, :) = benchmark_table_row()
do il = 1, ne
   res%regression_table(il + 1, :) = [e%alpha(il), an*e%alpha(il), e%beta(il), e%r_squared(il), &
      e%alpha_pvalue(il), e%alpha_hac_se(il), an*e%alpha_ci_lower(il), an*e%alpha_ci_upper(il)]
end do
b = res%periodic_returns(:, PR_BENCHMARK)
nc = merge(11, 9, res%has_net)
allocate (res%component_returns(nt, nc), res%component_names(nc))
res%component_names(1:9) = [character(len=ML_NAME_LEN) :: 'Benchmark Return', &
   'Risk Layer Return', 'Signal Layer Return', 'Systematic Return', 'Total Model Alpha', &
   'Risk Layer Alpha', 'Signal Layer Alpha', 'Integration Alpha', 'Full Model Return']
associate (c => res%component_returns, p => res%periodic_returns)
   c(:, 1) = b
   c(:, 2) = p(:, PR_RISK)
   c(:, 3) = p(:, PR_SIGNAL)
   c(:, 4) = e%beta(4)*b
   c(:, 5) = p(:, PR_FULL) - c(:, 4)
   c(:, 6) = p(:, PR_RISK) - e%beta(1)*b
   c(:, 7) = p(:, PR_SIGNAL) - e%beta(2)*b
   c(:, 8) = c(:, 5) - c(:, 6) - c(:, 7)
   c(:, 9) = p(:, PR_FULL)
   if (res%has_net) then
      res%component_names(10:11) = [character(len=ML_NAME_LEN) :: 'Trading Cost Drag', &
         'Full Model Net Return']
      c(:, 10) = p(:, PR_FULL_NET) - p(:, PR_FULL)
      c(:, 11) = p(:, PR_FULL_NET)
   end if
end associate
if (.not. all(is_finite(res%component_returns))) &
   call qis_error('EWMA model-layer components contain non-finite values')
res%weights = e%weights
allocate (res%annualised_components(nc))
do j = 1, nc
   res%annualised_components(j) = an*(sum(res%component_returns(:, j)*e%weights)/sum(e%weights))
end do
! joint covariance is ordered (equation, parameter): index (e-1)*2 + p
allocate (res%annualised_alpha_covariance(3, 3))
do i = 1, 3
   do j = 1, 3
      res%annualised_alpha_covariance(i, j) = an**2*e%parameter_covariance((i - 1)*2 + 1, (j - 1)*2 + 1)
   end do
end do
if (.not. all(is_finite(res%regression_table))) &
   call qis_error('EWMA model-layer inference contains non-finite values')
if (res%has_net) then
   eq = [1, 2, 4, 5]
else
   eq = [1, 2, 4]
end if
nd = 2*size(eq)
allocate (idx(nd))
do k = 1, size(eq)
   idx(2*k - 1) = (eq(k) - 1)*2 + 1
   idx(2*k) = (eq(k) - 1)*2 + 2
end do
res%parameter_covariance = e%parameter_covariance(idx, idx)
res%ewm_lambda = e%ewm_lambda
res%nobs = e%nobs
res%effective_nobs = e%effective_nobs
res%hac_lags = e%hac_lags
res%confidence_level = e%confidence_level
end function compute_model_layer_ewma_regression_attribution

function regression_layer_returns(p, has_net) result(y)
! responses Risk Layer, Signal Layer, Integration, Full Model [, Full Model Net]
real(dp), intent(in) :: p(:, :)
logical, intent(in) :: has_net
real(dp), allocatable :: y(:, :)
allocate (y(size(p, 1), merge(5, 4, has_net)))
y(:, 1) = p(:, PR_RISK)
y(:, 2) = p(:, PR_SIGNAL)
y(:, 3) = p(:, PR_FULL) - p(:, PR_RISK) - p(:, PR_SIGNAL)
y(:, 4) = p(:, PR_FULL)
if (has_net) y(:, 5) = p(:, PR_FULL_NET)
end function regression_layer_returns

subroutine ewma_regression_core(p, has_net, span, hac_lags, confidence_level, e)
real(dp), intent(in) :: p(:, :)
logical, intent(in) :: has_net
integer, intent(in) :: span, hac_lags
real(dp), intent(in) :: confidence_level
type(ewma_alpha_beta_hac_result), intent(out) :: e
e = estimate_ewma_alpha_beta_hac(p(:, PR_BENCHMARK), regression_layer_returns(p, has_net), &
   real(span, dp), hac_lags, confidence_level)
end subroutine ewma_regression_core

logical function ewma_fit_is_estimable(x, y, span) result(ok)
! the ValueError conditions of estimate_hac_regression / estimate_ewma_alpha_beta_hac for
! finite inputs: Kish effective size above two, a nonsingular weighted design and a varying
! weighted response in every equation
real(dp), intent(in) :: x(:), y(:, :)
integer, intent(in) :: span
real(dp) :: w(size(x)), wd(size(x), 2), lam, wsum, kish, wmean
integer :: n, t, j
n = size(x)
ok = .false.
if (n <= 2) return
lam = 1.0_dp - 2.0_dp/(real(span, dp) + 1.0_dp)
do t = 1, n
   w(t) = lam**real(n - t, dp)
end do
wsum = sum(w)
kish = wsum**2/sum(w**2)
if (.not. is_finite(kish) .or. kish <= 2.0_dp) return
wd(:, 1) = sqrt(w)
wd(:, 2) = sqrt(w)*x
if (matrix_rank(wd) < 2) return
do j = 1, size(y, 2)
   wmean = sum(w*y(:, j))/wsum
   if (.not. (sum(w*(y(:, j) - wmean)**2) > 0.0_dp)) return
end do
ok = .true.
end function ewma_fit_is_estimable

function compute_model_layer_ewma_stage_sharpes(attribution, span, norm_type) result(sharpes)
! compute_model_layer_ewma_stage_sharpes (and _compute_ewma_stage_sharpes): EWMA Sharpe paths
! of Benchmark, Systematic, Risk Layer, Signal Layer, Full Model Gross [, Full Model Net]
type(model_layer_ewma_regression_t), intent(in) :: attribution
integer, intent(in), optional :: span, norm_type
real(dp), allocatable :: sharpes(:, :)
real(dp), allocatable :: stage(:, :)
integer :: sp, nt
sp = attribution%span
if (present(span)) sp = span
call validate_positive_integer(sp, 'span')
nt = 2
if (present(norm_type)) nt = norm_type
if (nt /= 1 .and. nt /= 2) call qis_error('norm_type must be one or two, got '//str(nt))
associate (c => attribution%component_returns, nm => attribution%component_names)
   allocate (stage(size(c, 1), merge(6, 5, attribution%has_net)))
   stage(:, 1) = get_col(c, nm, 'Benchmark Return')
   stage(:, 2) = get_col(c, nm, 'Systematic Return')
   stage(:, 3) = get_col(c, nm, 'Systematic Return') + get_col(c, nm, 'Risk Layer Alpha')
   stage(:, 4) = get_col(c, nm, 'Systematic Return') + get_col(c, nm, 'Risk Layer Alpha') &
      + get_col(c, nm, 'Signal Layer Alpha')
   stage(:, 5) = get_col(c, nm, 'Full Model Return')
   if (attribution%has_net) stage(:, 6) = get_col(c, nm, 'Full Model Net Return')
end associate
allocate (sharpes(size(stage, 1), size(stage, 2)))
sharpes = compute_ewm_sharpe(stage, span=real(sp, dp), norm_type=nt, dates=attribution%dates)
end function compute_model_layer_ewma_stage_sharpes

function current_stage_sharpes(attribution) result(s)
! _current_stage_sharpes: latest norm_type=2 stage Sharpes, which must all be finite
type(model_layer_ewma_regression_t), intent(in) :: attribution
type(sharpe_contributions_t) :: s
real(dp), allocatable :: paths(:, :)
paths = compute_model_layer_ewma_stage_sharpes(attribution, norm_type=2)
if (size(paths, 1) == 0) call qis_error('EWMA stage Sharpe history must not be empty')
s%values = paths(size(paths, 1), :)
s%names = [character(len=ML_NAME_LEN) :: 'Benchmark', 'Systematic', 'Risk Layer', &
   'Signal Layer', 'Full Model Gross', 'Full Model Net']
s%names = s%names(1:size(s%values))
if (.not. all(is_finite(s%values))) call qis_error('EWMA stage Sharpes must all be finite')
end function current_stage_sharpes

subroutine compute_model_layer_rolling_ewma_regression_alpha(attribution, path_dates, &
   alpha_path, names)
! compute_model_layer_rolling_ewma_regression_alpha (and _compute_rolling_ewma_regression_alpha):
! expanding-prefix EWMA-WLS annualised alphas of Total Model Alpha, Risk Layer Alpha, Signal
! Layer Alpha, Integration Alpha [, Total Model Net Alpha]; inestimable leading prefixes omitted
type(model_layer_ewma_regression_t), intent(in) :: attribution
integer, allocatable, intent(out) :: path_dates(:)
real(dp), allocatable, intent(out) :: alpha_path(:, :)
character(len=ML_NAME_LEN), allocatable, intent(out), optional :: names(:)
type(ewma_alpha_beta_hac_result) :: e
real(dp), allocatable :: y(:, :), x(:), rows(:, :), expected(:)
integer, allocatable :: order(:)
logical :: first_found
integer :: nt, ne, iend, nrow
real(dp) :: an
y = regression_layer_returns(attribution%periodic_returns, attribution%has_net)
x = attribution%periodic_returns(:, PR_BENCHMARK)
nt = size(x)
ne = size(y, 2)
! source order Full Model, Risk Layer, Signal Layer, Integration [, Full Model Net]
if (attribution%has_net) then
   order = [4, 1, 2, 3, 5]
else
   order = [4, 1, 2, 3]
end if
an = get_annualization_factor(trim(attribution%freq))
allocate (rows(nt, ne), path_dates(nt))
nrow = 0
first_found = .false.
do iend = 3, nt
   if (.not. ewma_fit_is_estimable(x(1:iend), y(1:iend, :), attribution%span)) then
      if (first_found) call qis_error('EWMA-WLS rolling alpha failed at row '//str(iend))
      cycle
   end if
   first_found = .true.
   e = estimate_ewma_alpha_beta_hac(x(1:iend), y(1:iend, :), real(attribution%span, dp), &
      attribution%hac_lags, attribution%confidence_level)
   nrow = nrow + 1
   rows(nrow, :) = an*e%alpha(order)
   path_dates(nrow) = attribution%dates(iend)
end do
if (nrow == 0) call qis_error('EWMA-WLS rolling alpha has no estimable prefix')
alpha_path = rows(1:nrow, :)
path_dates = path_dates(1:nrow)
if (.not. all(is_finite(alpha_path))) call qis_error('EWMA-WLS rolling alpha contains non-finite values')
expected = attribution%regression_table(order + 1, ML_COL_ALPHA_AN)
if (any(abs(alpha_path(nrow, :) - expected) > 1.0e-12_dp)) &
   call qis_error('EWMA-WLS rolling alpha endpoint does not match current attribution')
if (present(names)) then
   names = [character(len=ML_NAME_LEN) :: 'Total Model Alpha', 'Risk Layer Alpha', &
      'Signal Layer Alpha', 'Integration Alpha', 'Total Model Net Alpha']
   names = names(1:ne)
end if
end subroutine compute_model_layer_rolling_ewma_regression_alpha

! ------------------------------------------------------------ Sharpe contributions

function model_layer_sharpe_contributions(comp_names, annualised_components, periodic_returns, &
   has_net, freq, span) result(s)
! _compute_model_layer_sharpe_contributions: additive return bridge over full-sample (span
! absent) or current EWMA volatility
character(len=*), intent(in) :: comp_names(:)
real(dp), intent(in) :: annualised_components(:), periodic_returns(:, :)
logical, intent(in) :: has_net
character(len=*), intent(in) :: freq
integer, intent(in), optional :: span
type(sharpe_contributions_t) :: s
real(dp) :: an, bvol, mvol, total
real(dp), allocatable :: r2(:, :), vol(:, :)
integer :: endpoint, n
character(len=ML_NAME_LEN) :: required(6)
integer :: i
required = [character(len=ML_NAME_LEN) :: 'Benchmark Return', 'Systematic Return', &
   'Risk Layer Alpha', 'Signal Layer Alpha', 'Integration Alpha', 'Full Model Return']
do i = 1, 6
   if (column_index(comp_names, required(i)) == 0) &
      call qis_error('annualised components are missing '//trim(required(i)))
end do
endpoint = merge(PR_FULL_NET, PR_FULL, has_net)
if (size(periodic_returns, 2) < endpoint) call qis_error('periodic returns are missing the endpoint layer')
an = get_annualization_factor(freq)
allocate (r2(size(periodic_returns, 1), 2))
r2(:, 1) = periodic_returns(:, PR_BENCHMARK)
r2(:, 2) = periodic_returns(:, endpoint)
if (.not. present(span)) then
   bvol = std(r2(:, 1), 1)*sqrt(an)
   mvol = std(r2(:, 2), 1)*sqrt(an)
else
   allocate (vol(size(r2, 1), 2))
   vol = compute_ewm_vol(r2, span=real(span, dp), mean_adj_type=MEAN_ADJ_EWMA, &
      init_type=INIT_ZERO, annualize=.true., annualization_factor=an, nan_backfill=NAN_ZERO_FILL)
   bvol = vol(size(vol, 1), 1)
   mvol = vol(size(vol, 1), 2)
end if
if (.not. (is_finite(bvol) .and. is_finite(mvol)) .or. bvol <= 0.0_dp .or. mvol <= 0.0_dp) &
   call qis_error('benchmark and endpoint-model volatilities must be finite and positive')
n = merge(7, 6, has_net)
allocate (s%names(n), s%values(n))
associate (v => annualised_components, nm => comp_names)
   s%names(1:5) = [character(len=ML_NAME_LEN) :: 'Benchmark', 'Systematic', 'Risk Layer', &
      'Signal Layer', 'Integration']
   s%values(1) = v(column_index(nm, 'Benchmark Return'))/bvol
   s%values(2) = v(column_index(nm, 'Systematic Return'))/mvol
   s%values(3) = v(column_index(nm, 'Risk Layer Alpha'))/mvol
   s%values(4) = v(column_index(nm, 'Signal Layer Alpha'))/mvol
   s%values(5) = v(column_index(nm, 'Integration Alpha'))/mvol
   if (has_net) then
      if (column_index(nm, 'Trading Cost Drag') == 0) &
         call qis_error('annualised components are missing Trading Cost Drag')
      s%names(6) = 'Trading Cost Drag'
      s%values(6) = v(column_index(nm, 'Trading Cost Drag'))/mvol
      s%names(7) = 'Full Model Net'
      s%values(7) = v(column_index(nm, 'Full Model Net Return'))/mvol
   else
      s%names(6) = 'Full Model Gross'
      s%values(6) = v(column_index(nm, 'Full Model Return'))/mvol
   end if
end associate
total = sum(s%values(2:n - 1))
if (abs(total - s%values(n)) > 1.0e-12_dp) &
   call qis_error('Sharpe contributions do not reconstruct the full model')
if (.not. all(is_finite(s%values))) call qis_error('Sharpe contributions contain non-finite values')
end function model_layer_sharpe_contributions

function compute_model_layer_in_sample_sharpe_contributions(attribution) result(s)
! compute_model_layer_in_sample_sharpe_contributions (and _compute_in_sample_sharpe_contributions)
type(model_layer_alpha_beta_t), intent(in) :: attribution
type(sharpe_contributions_t) :: s
s = model_layer_sharpe_contributions(attribution%component_names, &
   attribution%annualised_components, attribution%periodic_returns, attribution%has_net, &
   trim(attribution%freq))
end function compute_model_layer_in_sample_sharpe_contributions

function compute_model_layer_ewma_sharpe_contributions(attribution) result(s)
! compute_model_layer_ewma_sharpe_contributions (and _compute_ewma_sharpe_contributions)
type(model_layer_ewma_regression_t), intent(in) :: attribution
type(sharpe_contributions_t) :: s
s = model_layer_sharpe_contributions(attribution%component_names, &
   attribution%annualised_components, attribution%periodic_returns, attribution%has_net, &
   trim(attribution%freq), attribution%span)
end function compute_model_layer_ewma_sharpe_contributions

! ------------------------------------------------------------ lagged EWMA-beta attribution

function ewma_alpha_column_names(has_net) result(names)
! alpha columns of the point-in-time attribution
logical, intent(in) :: has_net
character(len=ML_NAME_LEN), allocatable :: names(:)
names = [character(len=ML_NAME_LEN) :: 'Total Model Alpha', 'Risk Layer Alpha', &
   'Signal Layer Alpha', 'Integration Alpha', 'Trading Cost Drag', 'Net Total Model Alpha']
if (.not. has_net) names = names(1:4)
end function ewma_alpha_column_names

function compute_model_layer_ewma_alpha_attribution(dates, benchmark_nav, risk_layer_nav, &
   signal_layer_nav, full_model_nav, freq, beta_span, beta_lag, beta_init_value, &
   mean_adj_type, full_model_net_nav) result(res)
! compute_model_layer_ewma_alpha_attribution: model-layer alpha under point-in-time EWMA betas
! applied with a lag of beta_lag periods (freq 'ME', beta_span 36, beta_lag 1,
! beta_init_value 1, mean_adj_type MEAN_ADJ_EWMA by default)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: benchmark_nav(:), risk_layer_nav(:), signal_layer_nav(:), full_model_nav(:)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: beta_span, beta_lag, mean_adj_type
real(dp), intent(in), optional :: beta_init_value
real(dp), intent(in), optional :: full_model_net_nav(:)
type(model_layer_ewma_alpha_t) :: res
real(dp), allocatable :: navs(:, :), alpha(:, :), ypred(:, :), xvar(:, :), rvar(:, :), r2(:, :), b(:)
integer :: nt, j, i, nc, na, first
integer, allocatable :: ia(:)
real(dp) :: an
res%freq = 'ME'
if (present(freq)) res%freq = freq
if (present(beta_span)) res%beta_span = beta_span
if (present(beta_lag)) res%beta_lag = beta_lag
if (present(beta_init_value)) res%beta_init_value = beta_init_value
if (present(mean_adj_type)) res%mean_adj_type = mean_adj_type
call validate_positive_integer(res%beta_span, 'beta_span')
call validate_positive_integer(res%beta_lag, 'beta_lag')
if (.not. is_finite(res%beta_init_value)) call qis_error('beta_init_value must be finite')
if (res%mean_adj_type == MEAN_ADJ_INSAMPLE) &
   call qis_error('MeanAdjType.INSAMPLE is forward-looking and not allowed here')
res%has_net = present(full_model_net_nav)
navs = stack_navs(benchmark_nav, risk_layer_nav, signal_layer_nav, full_model_nav, full_model_net_nav)
call to_common_model_layer_returns(dates, navs, trim(res%freq), res%dates, res%periodic_returns, &
   res%nav_start_date)
nt = size(res%dates)
b = res%periodic_returns(:, PR_BENCHMARK)
allocate (res%estimated_betas(nt, 3), alpha(nt, 3), ypred(nt, 3), xvar(nt, 3), rvar(nt, 3), r2(nt, 3))
call compute_ewm_beta_alpha_forecast(b, res%periodic_returns(:, [PR_RISK, PR_SIGNAL, PR_FULL]), &
   res%estimated_betas, alpha, ypred, xvar, rvar, r2, span=real(res%beta_span, dp), &
   mean_adj_type=res%mean_adj_type, init_type=INIT_X0, beta_init_value=[res%beta_init_value])
! _validate_estimated_betas: only leading NaNs
do j = 1, 3
   first = 0
   do i = 1, nt
      if (is_finite(res%estimated_betas(i, j))) then
         first = i
         exit
      end if
   end do
   if (first == 0) call qis_error('EWMA beta estimates contain no finite value')
   if (.not. all(is_nan(res%estimated_betas(1:first - 1, j))) .or. &
      .not. all(is_finite(res%estimated_betas(first:, j)))) &
      call qis_error('EWMA beta estimates contain non-leading non-finite values')
end do
allocate (res%applied_betas(nt, 3))
res%applied_betas = res%beta_init_value
do i = res%beta_lag + 1, nt
   do j = 1, 3
      if (.not. is_nan(res%estimated_betas(i - res%beta_lag, j))) &
         res%applied_betas(i, j) = res%estimated_betas(i - res%beta_lag, j)
   end do
end do
nc = merge(12, 9, res%has_net)
allocate (res%component_returns(nt, nc), res%component_names(nc))
res%component_names(1:9) = [character(len=ML_NAME_LEN) :: 'Benchmark Return', &
   'Risk Layer Return', 'Signal Layer Return', 'Systematic Return', 'Total Model Alpha', &
   'Risk Layer Alpha', 'Signal Layer Alpha', 'Integration Alpha', 'Full Model Return']
associate (c => res%component_returns, p => res%periodic_returns, ab => res%applied_betas)
   c(:, 1) = b
   c(:, 2) = p(:, PR_RISK)
   c(:, 3) = p(:, PR_SIGNAL)
   c(:, 4) = ab(:, 3)*b
   c(:, 5) = p(:, PR_FULL) - c(:, 4)
   c(:, 6) = p(:, PR_RISK) - ab(:, 1)*b
   c(:, 7) = p(:, PR_SIGNAL) - ab(:, 2)*b
   c(:, 8) = c(:, 5) - c(:, 6) - c(:, 7)
   c(:, 9) = p(:, PR_FULL)
   if (res%has_net) then
      res%component_names(10:12) = [character(len=ML_NAME_LEN) :: 'Trading Cost Drag', &
         'Net Total Model Alpha', 'Full Model Net Return']
      c(:, 10) = p(:, PR_FULL_NET) - p(:, PR_FULL)
      c(:, 11) = c(:, 5) + c(:, 10)
      c(:, 12) = p(:, PR_FULL_NET)
   end if
end associate
if (.not. all(is_finite(res%component_returns))) &
   call qis_error('rolling model-layer components contain non-finite values')
res%alpha_names = ewma_alpha_column_names(res%has_net)
na = size(res%alpha_names)
allocate (ia(na))
do j = 1, na
   ia(j) = column_index(res%component_names, res%alpha_names(j))
end do
an = get_annualization_factor(trim(res%freq))
allocate (res%cumulative_alpha(nt, na), res%expanding_annualised_alpha(nt, na))
do j = 1, na
   res%cumulative_alpha(1, j) = res%component_returns(1, ia(j))
   do i = 2, nt
      res%cumulative_alpha(i, j) = res%cumulative_alpha(i - 1, j) + res%component_returns(i, ia(j))
   end do
   do i = 1, nt
      res%expanding_annualised_alpha(i, j) = res%cumulative_alpha(i, j)/real(i, dp)*an
   end do
end do
end function compute_model_layer_ewma_alpha_attribution

function ewma_annualised_components(attribution) result(x)
! ModelLayerEwmaAlphaAttribution.ewma_annualised_components: same-span X0-seeded EWMA of every
! component, annualised
type(model_layer_ewma_alpha_t), intent(in) :: attribution
real(dp), allocatable :: x(:, :)
allocate (x(size(attribution%component_returns, 1), size(attribution%component_returns, 2)))
x = compute_ewm(attribution%component_returns, span=real(attribution%beta_span, dp), &
   init_type=INIT_X0)*get_annualization_factor(trim(attribution%freq))
end function ewma_annualised_components

function ewma_annualised_alpha(attribution) result(x)
! ModelLayerEwmaAlphaAttribution.ewma_annualised_alpha: the alpha columns (alpha_names order)
type(model_layer_ewma_alpha_t), intent(in) :: attribution
real(dp), allocatable :: x(:, :), all_c(:, :)
integer :: j
all_c = ewma_annualised_components(attribution)
allocate (x(size(all_c, 1), size(attribution%alpha_names)))
do j = 1, size(attribution%alpha_names)
   x(:, j) = all_c(:, column_index(attribution%component_names, attribution%alpha_names(j)))
end do
end function ewma_annualised_alpha

function compute_model_layer_cumulative_alpha_after_warmup(attribution, base_date, &
   warmup_periods) result(res)
! compute_model_layer_cumulative_alpha_after_warmup: cumulative lagged-beta alpha rebased to
! zero on base_date (serial date) after at least warmup_periods (default 12) returns
type(model_layer_ewma_alpha_t), intent(in) :: attribution
integer, intent(in) :: base_date
integer, intent(in), optional :: warmup_periods
type(model_layer_cumulative_alpha_t) :: res
logical :: is_initial_base
integer :: nt, bpos, i, j, na, first_pos
integer, allocatable :: ia(:)
real(dp) :: expected
res%warmup_periods = 12
if (present(warmup_periods)) res%warmup_periods = warmup_periods
if (res%warmup_periods < 0) call qis_error('warmup_periods must be a nonnegative integer')
nt = size(attribution%dates)
do i = 2, nt
   if (attribution%dates(i) <= attribution%dates(i - 1)) &
      call qis_error('rolling attribution index must be unique and monotonic increasing')
end do
is_initial_base = attribution%nav_start_date /= NO_DATE .and. base_date == attribution%nav_start_date &
   .and. base_date < attribution%dates(1)
bpos = 0
if (.not. is_initial_base) then
   do i = 1, nt
      if (attribution%dates(i) == base_date) bpos = i
   end do
   if (bpos == 0) call qis_error('cumulative alpha base date is not in the periodic return index')
end if
if (bpos < res%warmup_periods) call qis_error('cumulative alpha requires at least '// &
   str(res%warmup_periods)//' warm-up returns, found '//str(bpos))
first_pos = bpos + 1
if (first_pos > nt) call qis_error('cumulative alpha base date leaves no subsequent attribution return')
res%base_date = base_date
res%first_alpha_date = attribution%dates(first_pos)
res%alpha_names = attribution%alpha_names
na = size(res%alpha_names)
allocate (ia(na))
do j = 1, na
   ia(j) = column_index(attribution%component_names, res%alpha_names(j))
end do
res%alpha_dates = attribution%dates(first_pos:)
res%alpha_returns = attribution%component_returns(first_pos:, ia)
res%cumulative_dates = [base_date, res%alpha_dates]
allocate (res%cumulative_alpha(size(res%alpha_dates) + 1, na))
res%cumulative_alpha(1, :) = 0.0_dp
do i = 1, size(res%alpha_dates)
   if (i == 1) then
      res%cumulative_alpha(2, :) = res%alpha_returns(1, :)
   else
      res%cumulative_alpha(i + 1, :) = res%cumulative_alpha(i, :) + res%alpha_returns(i, :)
   end if
end do
if (attribution%beta_lag == 1) then
   do j = 1, 3
      if (is_initial_base) then
         expected = attribution%beta_init_value
      else
         expected = attribution%estimated_betas(bpos, j)
         if (is_nan(expected)) expected = attribution%beta_init_value
      end if
      if (abs(attribution%applied_betas(first_pos, j) - expected) > 1.0e-12_dp) &
         call qis_error('first post-warm-up return does not use the base-date beta')
   end do
end if
res%freq = attribution%freq
res%beta_span = attribution%beta_span
res%beta_lag = attribution%beta_lag
res%beta_init_value = attribution%beta_init_value
res%mean_adj_type = attribution%mean_adj_type
end function compute_model_layer_cumulative_alpha_after_warmup

subroutine get_cumulative_alpha(res, x, names, is_net)
! ModelLayerCumulativeAlphaAttribution.get_cumulative_alpha: total (net when available and
! is_net, default .true.), risk, signal, integration and a nonzero trading-cost path
type(model_layer_cumulative_alpha_t), intent(in) :: res
real(dp), allocatable, intent(out) :: x(:, :)
character(len=ML_NAME_LEN), allocatable, intent(out) :: names(:)
logical, intent(in), optional :: is_net
logical :: net
integer :: j, kc
integer, allocatable :: ia(:)
real(dp), allocatable :: costs(:)
net = .true.
if (present(is_net)) net = is_net
net = net .and. column_index(res%alpha_names, 'Net Total Model Alpha') > 0
if (net) then
   names = [character(len=ML_NAME_LEN) :: 'Net Total Model Alpha', 'Risk Layer Alpha', &
      'Signal Layer Alpha', 'Integration Alpha']
   kc = column_index(res%alpha_names, 'Trading Cost Drag')
   costs = res%alpha_returns(:, kc)
   if (.not. all(is_finite(costs))) call qis_error('trading-cost contributions must be finite')
   if (any(costs /= 0.0_dp)) names = [character(len=len(names)) :: names, res%alpha_names(kc)]
else
   names = [character(len=ML_NAME_LEN) :: 'Total Model Alpha', 'Risk Layer Alpha', &
      'Signal Layer Alpha', 'Integration Alpha']
end if
allocate (ia(size(names)))
do j = 1, size(names)
   ia(j) = column_index(res%alpha_names, names(j))
end do
x = res%cumulative_alpha(:, ia)
end subroutine get_cumulative_alpha

end module qis_model_layer
