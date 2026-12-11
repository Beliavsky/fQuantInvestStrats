! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/fx/fx_returns.py: typed FX return requests (FxAssetReturnsRequest,
! FxCurrencyReturnsRequest) and owned results (FxReturnsData) computed by compute_fx_returns:
! local and reference-currency total / excess returns with principal hedges, translated
! locally financed excess payoffs, spot and exact FX-forward payoffs, plus the optional
! synthetic index (FxIndexNormalization). Also FxRatesData.build_cross_fx_cash_nav, which
! needs compute_fx_returns.
!
! Simplifications relative to Python: local_ccys is a static per-asset currency array (dated
! currency-spell DataFrames and currency_changes='mask_boundary' are not translated), and a
! frequency per asset is given as an array of frequency strings.
module qis_fx_returns
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: date_to_ymd, month_end
use qis_np_ops, only: ffill, shift
use qis_timeseries, only: tseries, ts_new, ts_column
use qis_returns, only: to_returns, returns_to_nav
use qis_fx_rates_data, only: ccy_len, fx_rates_data_t, get_period_cash_returns, &
   get_local_to_reference_fx_rate, compute_monthly_cash_index, build_local_cash_nav, &
   fx_log1p, fx_expm1, ccy_index, union_dates, reindex_exact, reindex_asof, unique_ccys
use qis_fx_hedging, only: compute_local_and_fx_return, hedged_simple_return, &
   compute_forward_hedge_cost
implicit none
private
public :: FX_LOCAL_TOTAL, FX_LOCAL_EXCESS, FX_REFERENCE_TOTAL, FX_REFERENCE_EXCESS, FX_SPOT, &
   FX_LOCAL_EXCESS_TRANSLATED, FX_FORWARD, COORD_SIMPLE, COORD_CASH_RELATIVE_SIMPLE, &
   COORD_LOG, CASH_PERIOD_OPENING, CASH_MONTHLY_INDEX, NOTIONAL_CAPITAL_PROPORTIONAL, &
   NOTIONAL_FIXED, REINVEST_EACH_INTERVAL, REINVEST_NONE, MISSING_SKIP, MISSING_STOP, &
   fx_cash_policy_t, validate_cash_policy, fx_index_normalization_t, &
   fx_index_normalization_compounded, validate_normalization, fx_asset_returns_request_t, &
   fx_currency_returns_request_t, fx_returns_data_t, compute_fx_returns, fx_to_index, &
   fx_periods_opening, fx_index_kind, fx_payoff_basis, build_cross_fx_cash_nav, &
   excess_cash, fx_coordinate

! FxReturnType
integer, parameter :: FX_LOCAL_TOTAL = 1, FX_LOCAL_EXCESS = 2, FX_REFERENCE_TOTAL = 3, &
   FX_REFERENCE_EXCESS = 4, FX_SPOT = 5, FX_LOCAL_EXCESS_TRANSLATED = 6, FX_FORWARD = 7
! FxReturnCoordinate
integer, parameter :: COORD_SIMPLE = 1, COORD_CASH_RELATIVE_SIMPLE = 2, COORD_LOG = 3
! FxCashAccrual
integer, parameter :: CASH_PERIOD_OPENING = 1, CASH_MONTHLY_INDEX = 2
! FxIndexNormalization literals
integer, parameter :: NOTIONAL_CAPITAL_PROPORTIONAL = 1, NOTIONAL_FIXED = 2
integer, parameter :: REINVEST_EACH_INTERVAL = 1, REINVEST_NONE = 2
integer, parameter :: MISSING_SKIP = 1, MISSING_STOP = 2

type :: fx_cash_policy_t
   ! FxCashPolicy
   integer :: quote_lag = 1
   character(len=16) :: day_count = 'ACT/365F'
   character(len=96) :: rate_provenance = &
      'FxRatesData.domestic_rates; annual decimals; provider basis unchanged'
   integer :: accrual = CASH_PERIOD_OPENING
end type fx_cash_policy_t

type :: fx_index_normalization_t
   ! FxIndexNormalization
   real(dp) :: initial_value = 1.0_dp
   real(dp) :: notional_to_capital = 1.0_dp
   integer :: notional_rule = NOTIONAL_CAPITAL_PROPORTIONAL
   character(len=16) :: settlement_frequency = 'ME'
   integer :: reinvestment = REINVEST_EACH_INTERVAL
   character(len=16) :: cash_treatment = 'as_returned'
   integer :: missing_returns = MISSING_SKIP
end type fx_index_normalization_t

type :: fx_asset_returns_request_t
   ! FxAssetReturnsRequest; hedge ratios are the scalar hedge_ratio unless asset_hedge_ratios
   ! (one per asset) or a dated hedge_panel (columns named by asset) is allocated
   type(tseries) :: prices
   character(len=ccy_len), allocatable :: local_ccys(:)
   integer :: return_type = FX_LOCAL_TOTAL
   integer :: coordinate = COORD_SIMPLE
   character(len=ccy_len) :: reference_ccy = ''
   real(dp) :: hedge_ratio = 0.0_dp
   real(dp), allocatable :: asset_hedge_ratios(:)
   type(tseries) :: hedge_panel
   character(len=16) :: frequency = 'ME'
   character(len=16), allocatable :: asset_frequencies(:)
   type(fx_cash_policy_t) :: cash_policy
   logical :: zero_return_to_nan = .false.
   logical :: diagnostics = .false.
   logical :: has_normalization = .false.
   type(fx_index_normalization_t) :: normalization
end type fx_asset_returns_request_t

type :: fx_currency_returns_request_t
   ! FxCurrencyReturnsRequest
   character(len=ccy_len), allocatable :: currencies(:)
   character(len=ccy_len) :: reference_ccy = ''
   integer :: return_type = FX_SPOT
   integer :: coordinate = COORD_SIMPLE
   character(len=16) :: frequency = 'ME'
   logical :: diagnostics = .false.
   logical :: has_normalization = .false.
   type(fx_index_normalization_t) :: normalization
   type(fx_cash_policy_t) :: cash_policy
end type fx_currency_returns_request_t

type :: fx_returns_data_t
   ! FxReturnsData
   integer :: return_type = FX_LOCAL_TOTAL
   integer :: coordinate = COORD_SIMPLE
   character(len=16) :: frequency = 'ME'
   character(len=ccy_len) :: reference_ccy = ''
   type(fx_cash_policy_t) :: cash_policy
   logical :: has_normalization = .false.
   type(fx_index_normalization_t) :: normalization
   type(tseries) :: values
   character(len=ccy_len), allocatable :: local_ccys(:)
   type(tseries) :: opening_hedge_ratios
   logical :: has_diagnostics = .false.
   type(tseries) :: diag_cash, diag_spot, diag_hedge_cost, diag_forward_premium, &
      diag_forward_to_spot
   logical :: has_synthetic_index = .false.
   type(tseries) :: synthetic_index
end type fx_returns_data_t

interface compute_fx_returns
   module procedure compute_fx_returns_assets, compute_fx_returns_currencies
end interface compute_fx_returns

type :: column_t
   integer, allocatable :: dates(:)
   real(dp), allocatable :: v(:), h(:)
end type column_t

contains

! ------------------------------------------------------------ policies

subroutine validate_cash_policy(policy)
! FxCashPolicy.__post_init__
type(fx_cash_policy_t), intent(in) :: policy
if (policy%accrual /= CASH_PERIOD_OPENING .and. policy%accrual /= CASH_MONTHLY_INDEX) &
   call qis_error('accrual must be FxCashAccrual')
if (policy%accrual == CASH_MONTHLY_INDEX .and. policy%quote_lag /= 1) &
   call qis_error('MONTHLY_INDEX requires opening quotes (quote_lag=1)')
if (trim(policy%day_count) /= 'ACT/365F') call qis_error('Only ACT/365F cash is supported')
if (policy%quote_lag < 0) call qis_error('quote_lag must be a nonnegative integer')
if (len_trim(policy%rate_provenance) == 0) &
   call qis_error('rate_provenance must describe the supplied annual quotes')
end subroutine validate_cash_policy

function fx_index_normalization_compounded(settlement_frequency, initial_value, &
   missing_returns) result(norm)
! FxIndexNormalization.compounded: unit-notional index reinvested at each settlement
character(len=*), intent(in) :: settlement_frequency
real(dp), intent(in), optional :: initial_value
integer, intent(in), optional :: missing_returns
type(fx_index_normalization_t) :: norm
norm%settlement_frequency = settlement_frequency
if (present(initial_value)) norm%initial_value = initial_value
if (present(missing_returns)) norm%missing_returns = missing_returns
norm%notional_to_capital = 1.0_dp
norm%notional_rule = NOTIONAL_CAPITAL_PROPORTIONAL
norm%reinvestment = REINVEST_EACH_INTERVAL
call validate_normalization(norm)
end function fx_index_normalization_compounded

subroutine validate_normalization(norm)
! FxIndexNormalization.__post_init__
type(fx_index_normalization_t), intent(in) :: norm
if (.not. is_finite(norm%initial_value) .or. norm%initial_value <= 0.0_dp) &
   call qis_error('initial_value must be finite and positive')
if (.not. is_finite(norm%notional_to_capital) .or. norm%notional_to_capital <= 0.0_dp) &
   call qis_error('notional_to_capital must be finite and positive')
if (.not. ((norm%notional_rule == NOTIONAL_CAPITAL_PROPORTIONAL .and. &
   norm%reinvestment == REINVEST_EACH_INTERVAL) .or. (norm%notional_rule == NOTIONAL_FIXED &
   .and. norm%reinvestment == REINVEST_NONE))) &
   call qis_error('notional_rule and reinvestment are inconsistent')
if (trim(norm%cash_treatment) /= 'as_returned' .or. (norm%missing_returns /= MISSING_SKIP &
   .and. norm%missing_returns /= MISSING_STOP)) &
   call qis_error('Declare cash_treatment=as_returned and missing_returns=skip or stop')
end subroutine validate_normalization

! ------------------------------------------------------------ FxReturnsData

function fx_to_index(res, normalization) result(idx)
! FxReturnsData.to_index: compounded index or initial capital plus accumulated fixed P&L
type(fx_returns_data_t), intent(in) :: res
type(fx_index_normalization_t), intent(in) :: normalization
type(tseries) :: idx
real(dp), allocatable :: v(:, :)
integer :: i, j
logical :: fixed, started, unknown
if (trim(normalization%settlement_frequency) /= trim(res%frequency)) &
   call qis_error('settlement_frequency must equal the result frequency')
v = res%values%x
if (res%coordinate == COORD_LOG) v = fx_expm1(v)
v = v*normalization%notional_to_capital
fixed = normalization%notional_rule == NOTIONAL_FIXED
if (.not. fixed .and. any(v <= -1.0_dp)) &
   call qis_error('Compounded index requires strictly positive normalized gross increments')
idx = res%values
idx%x = returns_to_nav(v, init_period=0, constant_trade_level=fixed, &
   ffill_between_nan=normalization%missing_returns == MISSING_SKIP)
idx%x = idx%x*normalization%initial_value
if (normalization%missing_returns == MISSING_STOP) then
   do j = 1, size(v, 2)
      started = .false.; unknown = .false.
      do i = 1, size(v, 1)
         if (.not. is_nan(v(i, j))) started = .true.
         if (started .and. is_nan(v(i, j))) unknown = .true.
         if (unknown) idx%x(i, j) = nan()
      end do
   end do
end if
end function fx_to_index

function fx_periods_opening(res) result(opening)
! FxReturnsData.periods: the opening boundary of each end-labelled interval; the initial
! valuation has none (-huge)
type(fx_returns_data_t), intent(in) :: res
integer :: opening(size(res%values%dates))
integer :: n
n = size(opening)
if (n == 0) return
opening(1) = -huge(1)
if (n > 1) opening(2:n) = res%values%dates(1:n - 1)
end function fx_periods_opening

function fx_index_kind(res) result(s)
! FxReturnsData.index_kind
type(fx_returns_data_t), intent(in) :: res
character(len=:), allocatable :: s
if (.not. res%has_normalization) then
   s = ''
else if (res%normalization%notional_rule == NOTIONAL_CAPITAL_PROPORTIONAL) then
   s = 'compounded_index'
else
   s = 'accumulated_pnl_with_initial_capital'
end if
end function fx_index_kind

function fx_payoff_basis(res) result(s)
! FxReturnsData.payoff_basis: denominator and funding meaning of the values
type(fx_returns_data_t), intent(in) :: res
character(len=:), allocatable :: s, c
c = trim(res%reference_ccy)
if (len(c) == 0) c = 'each asset local currency'
select case (res%return_type)
case (FX_LOCAL_EXCESS_TRANSLATED)
   s = 'locally financed asset P&L per unit opening reference notional in '//c// &
      '; local debt repaid at settlement; no added reference funding'
case (FX_FORWARD)
   s = 'long-local forward P&L per unit opening reference value of local notional in '//c// &
      '; no initial capital, collateral or added funding implied'
case (FX_LOCAL_EXCESS, FX_REFERENCE_EXCESS)
   if (res%coordinate == COORD_SIMPLE) then
      s = 'arithmetic asset-minus-cash payoff per unit opening capital in '//c
   else
      s = 'asset wealth relative to cash growth in '//c//'; no added funding'
   end if
case (FX_SPOT)
   s = 'spot change per unit opening converted currency value in '//c//'; no carry'
case default
   s = 'funded asset total return per unit opening capital in '//c
end select
end function fx_payoff_basis

! ------------------------------------------------------------ kernels

pure logical function is_excess(kind)
integer, intent(in) :: kind
is_excess = kind == FX_LOCAL_EXCESS .or. kind == FX_REFERENCE_EXCESS
end function is_excess

pure logical function is_reference(kind)
integer, intent(in) :: kind
is_reference = kind == FX_REFERENCE_TOTAL .or. kind == FX_REFERENCE_EXCESS
end function is_reference

function excess_cash(data, dates, currency, policy) result(cash)
! _excess_cash: the cash measurement account on the result dates (PERIOD_OPENING accrual or
! the sampled MONTHLY_INDEX with direct one-month accrual); the first date earns zero
type(fx_rates_data_t), intent(in) :: data
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: currency
type(fx_cash_policy_t), intent(in) :: policy
real(dp) :: cash(size(dates))
real(dp), allocatable :: idx(:), native(:)
integer :: k, y, m, d, ny, nm
if (policy%accrual == CASH_PERIOD_OPENING) then
   cash = get_period_cash_returns(data, dates, currency, quote_lag=policy%quote_lag)
   return
end if
idx = compute_monthly_cash_index(data, currency, dates)
cash = idx/shift(idx, 1) - 1.0_dp
if (size(dates) > 1) then
   native = get_period_cash_returns(data, dates, currency, quote_lag=1)
   do k = 1, size(dates) - 1
      call date_to_ymd(dates(k), y, m, d)
      if (dates(k) /= month_end(y, m)) cycle
      nm = m + 1; ny = y
      if (nm > 12) then
         nm = 1; ny = y + 1
      end if
      if (dates(k + 1) /= month_end(ny, nm)) cycle
      if (is_nan(idx(k + 1))) then
         cash(k + 1) = nan()
      else
         cash(k + 1) = native(k + 1)
      end if
   end do
end if
if (size(cash) > 0) cash(1) = 0.0_dp
end function excess_cash

function fx_coordinate(total, cash, kind, coordinate, log_total) result(r)
! _coordinate: transform a completed total payoff into the requested coordinate
real(dp), intent(in) :: total(:), cash(:)
integer, intent(in) :: kind, coordinate
real(dp), intent(in), optional :: log_total(:)
real(dp) :: r(size(total))
real(dp) :: lt(size(total))
if (coordinate == COORD_LOG) then
   if (any(total <= -1.0_dp)) call qis_error('Log returns require strictly positive terminal wealth')
   if (present(log_total)) then
      lt = log_total
   else
      lt = fx_log1p(total)
   end if
   if (is_excess(kind)) then
      r = lt - fx_log1p(cash)
   else
      r = lt
   end if
else if (is_excess(kind)) then
   if (coordinate == COORD_SIMPLE) then
      r = total - cash
   else
      r = (1.0_dp + total)/(1.0_dp + cash) - 1.0_dp
   end if
else
   r = total
end if
end function fx_coordinate

subroutine validate_coverage(data, spot_ccys, rate_ccys)
! _validate_currency_coverage
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in) :: spot_ccys(:), rate_ccys(:)
integer :: i
do i = 1, size(spot_ccys)
   if (ccy_index(data%spot_ccys, spot_ccys(i)) == 0) &
      call qis_error('FxRatesData does not cover the requested currencies: fx_spots lacks ' &
      //trim(spot_ccys(i)))
end do
do i = 1, size(rate_ccys)
   if (ccy_index(data%rate_ccys, rate_ccys(i)) == 0) &
      call qis_error('FxRatesData does not cover the requested currencies: domestic_rates lacks ' &
      //trim(rate_ccys(i)))
end do
end subroutine validate_coverage

! ------------------------------------------------------------ asset requests

function asset_result(data, request, frequency, assets) result(res)
! _asset_result: one cadence for the listed asset columns
type(fx_rates_data_t), intent(in) :: data
type(fx_asset_returns_request_t), intent(in) :: request
character(len=*), intent(in) :: frequency
integer, intent(in) :: assets(:)
type(fx_returns_data_t) :: res
type(column_t), allocatable :: cols(:)
character(len=ccy_len) :: local, ref
character(len=ccy_len), allocatable :: ids(:), none(:)
integer, allocatable :: u(:), dates(:)
real(dp), allocatable :: total(:), spot(:), h(:), cash(:), lc(:), rc(:), premium(:), lt(:), &
   cross(:)
type(tseries) :: r
integer :: a, j, k, i, n, rt
logical :: foreign
rt = request%return_type
ref = request%reference_ccy
allocate (cols(size(assets)), none(0))
do a = 1, size(assets)
   j = assets(a)
   local = request%local_ccys(j)
   if (len_trim(local) == 0) call qis_error('local_ccys must contain nonblank currency IDs')
   foreign = (is_reference(rt) .or. rt == FX_LOCAL_EXCESS_TRANSLATED) .and. local /= ref
   if (foreign) then
      call validate_coverage(data, [local, ref], [local, ref])
   else if (rt == FX_LOCAL_EXCESS .or. rt == FX_LOCAL_EXCESS_TRANSLATED) then
      call validate_coverage(data, none, [local])
   else if (rt == FX_REFERENCE_EXCESS) then
      call validate_coverage(data, none, [ref])
   end if
   if (foreign) then
      cross = get_local_to_reference_fx_rate(data, local, ref)
      call compute_local_and_fx_return(request%prices%dates, request%prices%x(:, j), &
         data%dates, cross, dates, total, spot, frequency, .false.)
   else
      r = to_returns(ts_column(request%prices, j), freq=frequency)
      dates = r%dates
      total = r%x(:, 1)
      allocate (spot(size(dates)))
      spot = 0.0_dp
   end if
   ! hedge metadata, as of each result date, entering one interval later
   if (allocated(request%hedge_panel%dates)) then
      k = ccy_index(request%hedge_panel%names, request%prices%names(j))
      if (k == 0) call qis_error('hedge_ratios must cover every asset exactly once')
      h = reindex_asof(request%hedge_panel%dates, ffill(request%hedge_panel%x(:, k)), dates)
   else if (allocated(request%asset_hedge_ratios)) then
      allocate (h(size(dates)))
      h = request%asset_hedge_ratios(j)
   else
      allocate (h(size(dates)))
      h = request%hedge_ratio
   end if
   h = shift(h, 1)
   if (any(.not. is_nan(h) .and. .not. is_finite(h))) &
      call qis_error('hedge_ratios must be finite or missing')
   if (rt == FX_LOCAL_EXCESS_TRANSLATED) then
      cash = get_period_cash_returns(data, dates, local, quote_lag=1)
      total = (total - cash)*(1.0_dp + spot)
      h = 0.0_dp
   else
      if (foreign) then
         lc = get_period_cash_returns(data, dates, local, quote_lag=1)
         rc = get_period_cash_returns(data, dates, ref, quote_lag=1)
         premium = (1.0_dp + lc)/(1.0_dp + rc) - 1.0_dp
         if (request%coordinate == COORD_LOG) then
            total = hedged_simple_return(total, spot, h, fx_log1p(premium), is_log_premium=.true.)
         else
            total = hedged_simple_return(total, spot, h, premium, is_log_premium=.false.)
         end if
      else
         r = to_returns(ts_column(request%prices, j), is_log_returns=.true., freq=frequency)
         lt = r%x(:, 1)
         h = 0.0_dp
      end if
      if (is_excess(rt)) then
         if (is_reference(rt)) then
            cash = excess_cash(data, dates, ref, request%cash_policy)
         else
            cash = excess_cash(data, dates, local, request%cash_policy)
         end if
      else
         if (allocated(cash)) deallocate (cash)
         allocate (cash(size(dates)))
         cash = 0.0_dp
      end if
      if (foreign) then
         total = fx_coordinate(total, cash, rt, request%coordinate)
      else
         total = fx_coordinate(total, cash, rt, request%coordinate, lt)
      end if
   end if
   cols(a)%dates = dates
   cols(a)%v = total
   cols(a)%h = h
   deallocate (dates, total, spot, h)
   if (allocated(cash)) deallocate (cash)
end do
! DataFrame(outputs): union of the per-asset result dates
allocate (u(0))
do a = 1, size(assets)
   u = union_dates(u, cols(a)%dates)
end do
n = size(u)
res%return_type = rt
res%coordinate = request%coordinate
res%frequency = frequency
res%reference_ccy = ref
res%cash_policy = request%cash_policy
res%has_normalization = request%has_normalization
res%normalization = request%normalization
allocate (res%values%x(n, size(assets)), res%opening_hedge_ratios%x(n, size(assets)))
res%values%dates = u
res%values%names = request%prices%names(assets)
res%opening_hedge_ratios%dates = u
res%opening_hedge_ratios%names = request%prices%names(assets)
res%local_ccys = request%local_ccys(assets)
do a = 1, size(assets)
   res%values%x(:, a) = reindex_exact(cols(a)%dates, cols(a)%v, u)
   res%opening_hedge_ratios%x(:, a) = reindex_exact(cols(a)%dates, cols(a)%h, u)
end do
if (request%zero_return_to_nan) where (res%values%x == 0.0_dp) res%values%x = nan()
if (request%diagnostics) then
   ! currencies in row-major order of first appearance on the result grid
   allocate (ids(0))
   do i = 1, n
      do a = 1, size(assets)
         if (any(cols(a)%dates == u(i))) then
            if (ccy_index(ids, res%local_ccys(a)) == 0) ids = [character(len=len(ids)) :: ids, res%local_ccys(a)]
         end if
      end do
   end do
   if (len_trim(ref) > 0) then
      if (ccy_index(ids, ref) == 0) ids = [character(len=len(ids)) :: ids, ref]
      call validate_coverage(data, ids, ids)
   else
      call validate_coverage(data, none, ids)
   end if
   res%has_diagnostics = .true.
   res%diag_cash = panel(u, ids)
   do k = 1, size(ids)
      res%diag_cash%x(:, k) = excess_cash(data, u, ids(k), request%cash_policy)
   end do
   if (len_trim(ref) > 0) then
      res%diag_spot = panel(u, ids)
      res%diag_hedge_cost = panel(u, ids)
      rc = get_period_cash_returns(data, u, ref, quote_lag=1)
      do k = 1, size(ids)
         r = ts_new(data%dates, reshape(get_local_to_reference_fx_rate(data, ids(k), ref), &
            [size(data%dates), 1]))
         r = to_returns(r, freq=frequency)
         res%diag_spot%x(:, k) = reindex_exact(r%dates, r%x(:, 1), u)
         res%diag_hedge_cost%x(:, k) = 1.0_dp - (1.0_dp + rc)/(1.0_dp + &
            get_period_cash_returns(data, u, ids(k), quote_lag=1))
      end do
   end if
end if
if (res%has_normalization) then
   res%synthetic_index = fx_to_index(res, res%normalization)
   res%has_synthetic_index = .true.
end if
end function asset_result

function panel(dates, names) result(ts)
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: names(:)
type(tseries) :: ts
real(dp) :: x(size(dates), size(names))
x = nan()
ts = ts_new(dates, x, names)
end function panel

subroutine validate_common(return_type, coordinate, cash_policy)
! compute_fx_returns: kind / coordinate / cash-policy validation shared by both requests
integer, intent(in) :: return_type, coordinate
type(fx_cash_policy_t), intent(in) :: cash_policy
if (return_type < FX_LOCAL_TOTAL .or. return_type > FX_FORWARD .or. &
   coordinate < COORD_SIMPLE .or. coordinate > COORD_LOG) &
   call qis_error('return_type and coordinate must be FX enum members')
call validate_cash_policy(cash_policy)
if (cash_policy%accrual == CASH_MONTHLY_INDEX .and. .not. is_excess(return_type)) &
   call qis_error('MONTHLY_INDEX is only an excess-return measurement policy')
if (return_type == FX_LOCAL_EXCESS_TRANSLATED .or. return_type == FX_FORWARD) then
   if (coordinate /= COORD_SIMPLE) &
      call qis_error('Notional payoffs require SIMPLE; normalize an index before taking logs')
   if (cash_policy%quote_lag /= 1) &
      call qis_error('Financed and forward payoffs require opening cash quotes (quote_lag=1)')
end if
if (coordinate == COORD_CASH_RELATIVE_SIMPLE .and. .not. is_excess(return_type)) &
   call qis_error('CASH_RELATIVE_SIMPLE requires an excess return kind')
end subroutine validate_common

function compute_fx_returns_assets(data, request) result(results)
! compute_fx_returns for an FxAssetReturnsRequest: one FxReturnsData per cadence, cadences in
! sorted order (pandas groupby) when asset_frequencies is given
type(fx_rates_data_t), intent(in) :: data
type(fx_asset_returns_request_t), intent(in) :: request
type(fx_returns_data_t), allocatable :: results(:)
character(len=16), allocatable :: keys(:)
integer, allocatable :: members(:)
integer :: rt, nassets, i, j, k
logical :: needs_reference
character(len=16) :: tmp
rt = request%return_type
call validate_common(rt, request%coordinate, request%cash_policy)
if (rt == FX_SPOT .or. rt == FX_FORWARD) &
   call qis_error('Use a currency request for FX_SPOT or FX_FORWARD')
needs_reference = is_reference(rt) .or. rt == FX_LOCAL_EXCESS_TRANSLATED
if (needs_reference .neqv. len_trim(request%reference_ccy) > 0) &
   call qis_error('reference_ccy is required only for reference returns or translated P&L')
if (request%has_normalization) call validate_normalization(request%normalization)
nassets = size(request%prices%x, 2)
if (size(request%prices%dates) == 0 .or. nassets == 0) &
   call qis_error('prices requires nonempty unique asset columns')
do i = 2, size(request%prices%dates)
   if (request%prices%dates(i) <= request%prices%dates(i - 1)) &
      call qis_error('prices requires ordered unique nonmissing timestamps')
end do
if (.not. allocated(request%local_ccys)) call qis_error('local_ccys must cover every asset')
if (size(request%local_ccys) /= nassets) call qis_error('local_ccys must cover every asset exactly once')
if (.not. is_reference(rt)) then
   if (request%hedge_ratio /= 0.0_dp) call qis_error( &
      'Local returns and translated local excess require zero or missing hedges')
   if (allocated(request%asset_hedge_ratios)) then
      if (any(.not. is_nan(request%asset_hedge_ratios) .and. request%asset_hedge_ratios /= 0.0_dp)) &
         call qis_error('Local returns and translated local excess require zero or missing hedges')
   end if
   if (allocated(request%hedge_panel%x)) then
      if (any(.not. is_nan(request%hedge_panel%x) .and. request%hedge_panel%x /= 0.0_dp)) &
         call qis_error('Local returns and translated local excess require zero or missing hedges')
   end if
end if
if (.not. allocated(request%asset_frequencies)) then
   allocate (results(1))
   results(1) = asset_result(data, request, trim(request%frequency), [(j, j=1, nassets)])
   return
end if
if (size(request%asset_frequencies) /= nassets) &
   call qis_error('frequency must cover every asset exactly once')
allocate (keys(0))
do j = 1, nassets
   if (.not. any(keys == request%asset_frequencies(j))) keys = [character(len=len(keys)) :: keys, request%asset_frequencies(j)]
end do
do i = 2, size(keys)
   tmp = keys(i)
   k = i - 1
   do while (k >= 1)
      if (llt(keys(k), tmp) .or. keys(k) == tmp) exit
      keys(k + 1) = keys(k)
      k = k - 1
   end do
   keys(k + 1) = tmp
end do
allocate (results(size(keys)))
do i = 1, size(keys)
   members = pack([(j, j=1, nassets)], request%asset_frequencies == keys(i))
   results(i) = asset_result(data, request, trim(keys(i)), members)
end do
end function compute_fx_returns_assets

! ------------------------------------------------------------ currency requests

function compute_fx_returns_currencies(data, request) result(res)
! compute_fx_returns for an FxCurrencyReturnsRequest (_currency_result): spot returns of each
! reference-per-local cross, or exact long-local forward P&L spot + f/(1+f)
type(fx_rates_data_t), intent(in) :: data
type(fx_currency_returns_request_t), intent(in) :: request
type(fx_returns_data_t) :: res
character(len=ccy_len), allocatable :: ids(:)
character(len=ccy_len) :: ref
real(dp), allocatable :: premium(:, :), cost(:, :)
type(tseries) :: r
integer :: k, nc, kr
logical :: is_forward
call validate_common(request%return_type, request%coordinate, request%cash_policy)
if (request%return_type /= FX_SPOT .and. request%return_type /= FX_FORWARD) &
   call qis_error('Currency requests support FX_SPOT or FX_FORWARD')
if (.not. allocated(request%currencies)) call qis_error('currencies must be nonempty unique currency IDs')
nc = size(request%currencies)
if (nc == 0 .or. size(unique_ccys(request%currencies)) /= nc) &
   call qis_error('currencies must be nonempty unique currency IDs')
if (any(len_trim(request%currencies) == 0)) call qis_error('currencies must be nonempty unique currency IDs')
ref = request%reference_ccy
if (len_trim(ref) == 0) call qis_error('reference_ccy is required and must be a nonblank currency ID')
if (request%has_normalization) call validate_normalization(request%normalization)
is_forward = request%return_type == FX_FORWARD
ids = unique_ccys([request%currencies, ref])
if (is_forward) then
   call validate_coverage(data, ids, ids)
else
   call validate_coverage(data, ids, ids(1:0))
end if
res%return_type = request%return_type
res%coordinate = request%coordinate
res%frequency = request%frequency
res%reference_ccy = ref
res%cash_policy = request%cash_policy
res%has_normalization = request%has_normalization
res%normalization = request%normalization
res%local_ccys = request%currencies
do k = 1, nc
   r = ts_new(data%dates, reshape(get_local_to_reference_fx_rate(data, request%currencies(k), &
      ref), [size(data%dates), 1]))
   r = to_returns(r, is_log_returns=request%coordinate == COORD_LOG, freq=trim(request%frequency))
   if (k == 1) res%values = panel(r%dates, request%currencies)
   res%values%x(:, k) = r%x(:, 1)
end do
res%opening_hedge_ratios = res%values
res%opening_hedge_ratios%x = 0.0_dp
if (request%diagnostics) then
   res%has_diagnostics = .true.
   res%diag_spot = res%values
end if
if (is_forward) then
   res%diag_cash = panel(res%values%dates, ids)
   do k = 1, size(ids)
      res%diag_cash%x(:, k) = get_period_cash_returns(data, res%values%dates, ids(k), quote_lag=1)
   end do
   kr = ccy_index(ids, ref)
   allocate (premium(size(res%values%dates), nc), cost(size(res%values%dates), nc))
   do k = 1, nc
      premium(:, k) = (1.0_dp + res%diag_cash%x(:, ccy_index(ids, request%currencies(k)))) &
         /(1.0_dp + res%diag_cash%x(:, kr)) - 1.0_dp
      cost(:, k) = compute_forward_hedge_cost(premium(:, k))
   end do
   res%values%x = res%values%x + cost
   if (request%diagnostics) then
      res%diag_forward_premium = res%values
      res%diag_forward_premium%x = premium
      res%diag_hedge_cost = res%values
      res%diag_hedge_cost%x = cost
      res%diag_forward_to_spot = res%values
      res%diag_forward_to_spot%x = 1.0_dp/(1.0_dp + premium)
   else
      deallocate (res%diag_cash%x, res%diag_cash%dates, res%diag_cash%names)
   end if
end if
if (res%has_normalization) then
   res%synthetic_index = fx_to_index(res, res%normalization)
   res%has_synthetic_index = .true.
end if
end function compute_fx_returns_currencies

! ------------------------------------------------------------ FxRatesData.build_cross_fx_cash_nav

function build_cross_fx_cash_nav(data, local_ccy, reference_ccy, freq, output_freq) result(ts)
! FxRatesData.build_cross_fx_cash_nav: local cash NAV translated unhedged into the reference
! currency, compounded at output_freq; empty when local_ccy == reference_ccy
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in) :: local_ccy, reference_ccy
character(len=*), intent(in), optional :: freq, output_freq
type(tseries) :: ts
type(fx_asset_returns_request_t) :: req
type(fx_returns_data_t), allocatable :: res(:)
character(len=:), allocatable :: of
of = 'ME'
if (present(output_freq)) of = trim(output_freq)
if (trim(local_ccy) == trim(reference_ccy)) then
   allocate (ts%dates(0), ts%x(0, 1), ts%names(1))
   ts%names(1) = 'cash_'//trim(local_ccy)//'_in_'//trim(reference_ccy)
   return
end if
if (present(freq)) then
   req%prices = build_local_cash_nav(data, local_ccy, freq)
else
   req%prices = build_local_cash_nav(data, local_ccy, 'B')
end if
req%local_ccys = [character(len=ccy_len) :: local_ccy]
req%reference_ccy = reference_ccy
req%return_type = FX_REFERENCE_TOTAL
req%coordinate = COORD_SIMPLE
req%hedge_ratio = 0.0_dp
req%frequency = of
res = compute_fx_returns(data, req)
ts = fx_to_index(res(1), fx_index_normalization_compounded(of))
ts%names(1) = 'cash_'//trim(local_ccy)//'_in_'//trim(reference_ccy)
end function build_cross_fx_cash_nav

end module qis_fx_returns
