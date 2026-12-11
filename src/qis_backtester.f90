! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/backtester.py (backtest_model_portfolio, backtest_rebalanced_portfolio)
! and the numeric parts of qis/portfolio/portfolio_data.py that the backtest output feeds:
! the PortfolioData container (nav, units, realised weights, instrument pnl, realised costs),
! net instrument pnl, performance attribution, instrument navs, costs, turnover, grouped
! weights, cumulative attribution and realised pnl.
!
! Prices are p(t, n) on strictly increasing serial dates (rows = dates, columns = assets),
! NaN = missing quote. Grouped reports take an asset-by-group partition matrix from
! qis_group_exposures.resolve_group_partition. Time-period slicing, calendar resampling and
! plotting of the Python class are left to the caller.
module qis_backtester
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_dates, only: generate_rebalancing_indicators, set_rebalancing_on_given_index, &
   searchsorted_left, searchsorted_right
use qis_np_ops, only: ffill, shift
use qis_returns, only: multiply_df_by_dt, returns_to_nav
use qis_turnover, only: compute_turnover, TURNOVER_EXECUTED_NOTIONAL_NAV, &
   TURNOVER_TARGET_WEIGHTS, TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS
use qis_group_exposures, only: aggregate_grouped_data
implicit none
private
public :: portfolio_data_t, backtest_model_portfolio, backtest_model_portfolio_dated, &
   backtest_rebalanced_portfolio, compute_realized_pnl, rolling_sum, &
   get_instruments_pnl, get_performance_attribution, get_instruments_navs, get_costs, &
   get_turnover, get_weights, compute_cumulative_attribution, compute_portfolio_realized_pnl

integer, parameter :: name_len = 64

type :: portfolio_data_t
   ! PortfolioData produced by backtest_model_portfolio
   character(len=name_len) :: ticker = 'Portfolio'
   integer, allocatable :: dates(:)
   real(dp), allocatable :: nav(:)                 ! nav net of all costs and fees
   real(dp), allocatable :: units(:, :)            ! units held
   real(dp), allocatable :: weights(:, :)          ! realised (drifting) weights
   real(dp), allocatable :: prices(:, :)           ! raw execution prices
   real(dp), allocatable :: instrument_pnl(:, :)   ! arithmetic pnl contribution by instrument
   real(dp), allocatable :: realized_costs(:, :)   ! trading costs in currency
   logical, allocatable :: is_rebalancing(:)
   logical :: has_dated_input_weights = .false.
   integer, allocatable :: input_weight_dates(:)   ! dated input: weights index (sorted)
   real(dp), allocatable :: input_weights(:, :)    ! dated input (t_w, n) or static (1, n)
end type portfolio_data_t

contains

! ---------------------------------------------------------------- simulation kernel

subroutine backtest_rebalanced_portfolio(prices, weights, is_rebalancing, nav, units, &
   effective_weights, realized_costs, funding_rate_dt, management_fee_dt, instruments_carry_dt, &
   initial_nav, constant_trade_level, rebalancing_costs)
! backtest_rebalanced_portfolio: path-dependent recursion in nav and cash balance; units are
! held between rebalancings, missing quotes keep units and value at the last observed mark
real(dp), intent(in) :: prices(:, :), weights(:, :)
logical, intent(in) :: is_rebalancing(:)
real(dp), intent(out) :: nav(:), units(:, :), effective_weights(:, :), realized_costs(:, :)
real(dp), intent(in), optional :: funding_rate_dt(:), management_fee_dt(:), &
   instruments_carry_dt(:, :), initial_nav, constant_trade_level, rebalancing_costs(:, :)
real(dp) :: funding(size(prices, 1)), fee(size(prices, 1)), cash(size(prices, 1))
real(dp) :: valuation_prices(size(prices, 1), size(prices, 2))
real(dp) :: cur_units(size(prices, 2)), cur_prices(size(prices, 2)), marks(size(prices, 2)), &
   du(size(prices, 2)), rc(size(prices, 2))
logical :: missing(size(prices, 2))
real(dp) :: nav0, cash_t, nav_init
integer :: t, n, nt, ireb
nt = size(prices, 1)
n = size(prices, 2)
if (size(is_rebalancing) /= nt) call qis_error('prices.shape[0] != is_rebalancing.shape[0]')
if (size(weights, 2) /= n) call qis_error('weights.shape[1] != prices.shape[1]')
funding = 0.0_dp
if (present(funding_rate_dt)) funding = funding_rate_dt
fee = 0.0_dp
if (present(management_fee_dt)) fee = management_fee_dt
nav_init = 100.0_dp
if (present(initial_nav)) nav_init = initial_nav
units = 0.0_dp
realized_costs = 0.0_dp
nav = 0.0_dp
cash = 0.0_dp
valuation_prices = 0.0_dp
ireb = 1
cur_prices = prices(1, :)
valuation_prices(1, :) = merge(0.0_dp, cur_prices, is_nan(cur_prices))
if (nt == 0) return
if (is_rebalancing(1)) then
   if (present(constant_trade_level)) then
      cur_units = constant_trade_level*weights(ireb, :)/cur_prices
   else
      cur_units = nav_init*weights(ireb, :)/cur_prices
   end if
   where (is_nan(cur_units)) cur_units = 0.0_dp
   cash_t = nav_init - nansum(cur_units*cur_prices)
   if (present(rebalancing_costs)) then
      rc = rebalancing_costs(1, :)*cur_prices*abs(cur_units)
      where (is_nan(cur_prices)) rc = 0.0_dp
      realized_costs(1, :) = rc
      cash_t = cash_t - nansum(rc)
   end if
   ireb = ireb + 1
else
   cur_units = 0.0_dp
   cash_t = nav_init
end if
units(1, :) = cur_units
nav(1) = nansum(cur_units*valuation_prices(1, :)) + cash_t
cash(1) = cash_t
do t = 2, nt
   cur_units = units(t - 1, :)
   cur_prices = prices(t, :)
   missing = is_nan(cur_prices)
   valuation_prices(t, :) = merge(valuation_prices(t - 1, :), cur_prices, missing)
   marks = valuation_prices(t, :)
   cash_t = cash(t - 1)*(1.0_dp + funding(t)) - fee(t)*nav(t - 1)
   if (present(instruments_carry_dt)) cash_t = cash_t + nansum(cur_units*marks*instruments_carry_dt(t, :))
   if (is_rebalancing(t)) then
      nav0 = 0.0_dp
      if (present(constant_trade_level)) nav0 = constant_trade_level
      if (nav0 == 0.0_dp) nav0 = nansum(cur_units*marks) + cash_t
      cur_units = nav0*weights(ireb, :)/cur_prices
      where (is_nan(cur_units)) cur_units = 0.0_dp
      where (missing) cur_units = units(t - 1, :)
      du = cur_units - units(t - 1, :)
      cash_t = cash_t - nansum(du*cur_prices)
      if (present(rebalancing_costs)) then
         rc = rebalancing_costs(t, :)*cur_prices*abs(du)
         where (missing) rc = 0.0_dp
         realized_costs(t, :) = rc
         cash_t = cash_t - nansum(rc)
      end if
      ireb = ireb + 1
   end if
   units(t, :) = cur_units
   nav(t) = nansum(cur_units*marks) + cash_t
   cash(t) = cash_t
end do
do t = 1, nt
   effective_weights(t, :) = units(t, :)*valuation_prices(t, :)/nav(t)
end do
end subroutine backtest_rebalanced_portfolio

pure real(dp) function nansum(x)
real(dp), intent(in) :: x(:)
nansum = sum(x, mask=.not. is_nan(x))
end function nansum

! ---------------------------------------------------------------- model portfolio

function backtest_model_portfolio(dates, prices, weights, rebalancing_freq, initial_nav, &
   funding_rate_dates, funding_rate, management_fee, instruments_carry_dates, instruments_carry, &
   rebalancing_costs, rebalancing_costs_by_asset, rebalancing_costs_dates, rebalancing_costs_panel, &
   constant_trade_level, is_rebalanced_at_first_date, ticker) result(pd)
! backtest_model_portfolio with a fixed weight vector (positional, NaN = no position) applied
! on the calendar anchor rebalancing_freq (default 'QE')
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :), weights(:)
character(len=*), intent(in), optional :: rebalancing_freq, ticker
real(dp), intent(in), optional :: initial_nav, funding_rate(:), management_fee, &
   instruments_carry(:, :), rebalancing_costs, rebalancing_costs_by_asset(:), &
   rebalancing_costs_panel(:, :), constant_trade_level
integer, intent(in), optional :: funding_rate_dates(:), instruments_carry_dates(:), &
   rebalancing_costs_dates(:)
logical, intent(in), optional :: is_rebalanced_at_first_date
type(portfolio_data_t) :: pd
logical, allocatable :: is_reb(:)
real(dp), allocatable :: pw(:, :)
integer :: k
character(len=:), allocatable :: freq
logical :: first
if (size(weights) /= size(prices, 2)) &
   call qis_error('number of weights must be aligned with number of price columns')
call validate_dates(dates)
freq = 'QE'
if (present(rebalancing_freq)) freq = rebalancing_freq
first = .false.
if (present(is_rebalanced_at_first_date)) first = is_rebalanced_at_first_date
is_reb = generate_rebalancing_indicators(dates, freq, include_start_date=first)
allocate (pw(count(is_reb), size(weights)))
do k = 1, size(pw, 1)
   pw(k, :) = weights
end do
call run_backtest(pd, dates, prices, pw, is_reb, initial_nav, funding_rate_dates, funding_rate, &
   management_fee, instruments_carry_dates, instruments_carry, rebalancing_costs, &
   rebalancing_costs_by_asset, rebalancing_costs_dates, rebalancing_costs_panel, &
   constant_trade_level, ticker)
pd%has_dated_input_weights = .false.
allocate (pd%input_weights(1, size(weights)))
pd%input_weights(1, :) = weights
end function backtest_model_portfolio

function backtest_model_portfolio_dated(dates, prices, weight_dates, weights, initial_nav, &
   funding_rate_dates, funding_rate, management_fee, instruments_carry_dates, instruments_carry, &
   rebalancing_costs, rebalancing_costs_by_asset, rebalancing_costs_dates, rebalancing_costs_panel, &
   weight_implementation_lag, constant_trade_level, ticker) result(pd)
! backtest_model_portfolio with a weights DataFrame: each weight date is traded on the first
! price date at or after it plus weight_implementation_lag observations of the price index
integer, intent(in) :: dates(:), weight_dates(:)
real(dp), intent(in) :: prices(:, :), weights(:, :)
real(dp), intent(in), optional :: initial_nav, funding_rate(:), management_fee, &
   instruments_carry(:, :), rebalancing_costs, rebalancing_costs_by_asset(:), &
   rebalancing_costs_panel(:, :), constant_trade_level
integer, intent(in), optional :: funding_rate_dates(:), instruments_carry_dates(:), &
   rebalancing_costs_dates(:), weight_implementation_lag
character(len=*), intent(in), optional :: ticker
type(portfolio_data_t) :: pd
integer, allocatable :: order(:), wd(:), pos(:)
real(dp), allocatable :: w(:, :)
logical, allocatable :: is_traded(:), is_reb(:)
integer :: lag, i, nt
if (size(weights, 2) /= size(prices, 2)) call qis_error('weights columns must be aligned with price columns')
if (size(weight_dates) /= size(weights, 1)) call qis_error('weight_dates must index the weights rows')
call validate_dates(dates)
lag = 0
if (present(weight_implementation_lag)) lag = weight_implementation_lag
if (lag < 0) call qis_error('weight_implementation_lag must be a non-negative integer')
order = sort_index(weight_dates)
wd = weight_dates(order)
w = weights(order, :)
if (dates(1) > wd(1)) call qis_error('price dates are after weights start date')
nt = size(dates)
allocate (pos(size(wd)))
do i = 1, size(wd)
   pos(i) = searchsorted_left(dates, wd(i)) + lag
end do
is_traded = pos <= nt
if (.not. any(is_traded)) call qis_error('no weight date is traded')
if (.not. all(is_traded)) call qis_warn('weight dates trading past the end of the price history are dropped')
do i = 2, size(pos)
   if (is_traded(i) .and. pos(i) == pos(i - 1)) &
      call qis_error('weight dates resolve to the same traded date on the price index')
end do
pos = pack(pos, is_traded)
is_reb = set_rebalancing_on_given_index(dates, dates(pos))
call run_backtest(pd, dates, prices, w(pack([(i, i=1, size(wd))], is_traded), :), is_reb, &
   initial_nav, funding_rate_dates, funding_rate, management_fee, instruments_carry_dates, &
   instruments_carry, rebalancing_costs, rebalancing_costs_by_asset, rebalancing_costs_dates, &
   rebalancing_costs_panel, constant_trade_level, ticker)
pd%has_dated_input_weights = .true.
pd%input_weight_dates = wd
pd%input_weights = w
end function backtest_model_portfolio_dated

subroutine run_backtest(pd, dates, prices, pw, is_reb, initial_nav, funding_rate_dates, &
   funding_rate, management_fee, instruments_carry_dates, instruments_carry, rebalancing_costs, &
   rebalancing_costs_by_asset, rebalancing_costs_dates, rebalancing_costs_panel, &
   constant_trade_level, ticker)
! shared body of backtest_model_portfolio: schedules onto the price grid, kernel, pnl
type(portfolio_data_t), intent(out) :: pd
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :), pw(:, :)
logical, intent(in) :: is_reb(:)
real(dp), intent(in), optional :: initial_nav, funding_rate(:), management_fee, &
   instruments_carry(:, :), rebalancing_costs, rebalancing_costs_by_asset(:), &
   rebalancing_costs_panel(:, :), constant_trade_level
integer, intent(in), optional :: funding_rate_dates(:), instruments_carry_dates(:), &
   rebalancing_costs_dates(:)
character(len=*), intent(in), optional :: ticker
real(dp), allocatable :: funding_dt(:), fee_dt(:), carry_dt(:, :), costs(:, :)
real(dp), allocatable :: nav(:), units(:, :), ew(:, :), rc(:, :)
integer, allocatable :: order(:)
integer :: nt, n, j, i, k
real(dp) :: p0, p1, v
nt = size(dates)
n = size(prices, 2)
allocate (nav(nt), units(nt, n), ew(nt, n), rc(nt, n))
! funding: cash held over (t-1, t] earns the rate known at t-1
allocate (funding_dt(nt), fee_dt(nt))
funding_dt = 0.0_dp
if (present(funding_rate)) then
   if (.not. present(funding_rate_dates)) call qis_error('funding_rate_dates required')
   order = sort_index(funding_rate_dates)
   funding_dt = multiply_df_by_dt(funding_rate_dates(order), funding_rate(order), dates, lag=1)
   if (nt > 1) then
      if (any(is_nan(funding_dt(2:)))) call qis_warn('funding_rate has no quote known at the start of a period')
   end if
end if
fee_dt = 0.0_dp
if (present(management_fee)) fee_dt = multiply_df_by_dt(dates, [(management_fee, i=1, nt)], dates, lag=0)
if (present(instruments_carry)) then
   if (.not. present(instruments_carry_dates)) call qis_error('instruments_carry_dates required')
   if (size(instruments_carry, 2) /= n) call qis_error('instruments_carry must be aligned with prices')
   order = sort_index(instruments_carry_dates)
   allocate (carry_dt(nt, n))
   do j = 1, n
      carry_dt(:, j) = multiply_df_by_dt(instruments_carry_dates(order), instruments_carry(order, j), dates, lag=0)
   end do
end if
if (present(rebalancing_costs_panel)) then
   if (.not. present(rebalancing_costs_dates)) call qis_error('rebalancing_costs_dates required')
   if (size(rebalancing_costs_panel, 2) /= n) call qis_error('rebalancing_costs is missing price columns')
   order = sort_index(rebalancing_costs_dates)
   allocate (costs(nt, n))
   do i = 1, nt
      k = searchsorted_right(rebalancing_costs_dates(order), dates(i))
      if (k >= 1) then
         costs(i, :) = rebalancing_costs_panel(order(k), :)
      else
         costs(i, :) = 0.0_dp
      end if
   end do
   where (is_nan(costs)) costs = 0.0_dp
else if (present(rebalancing_costs_by_asset)) then
   allocate (costs(nt, n))
   do i = 1, nt
      costs(i, :) = rebalancing_costs_by_asset
   end do
else if (present(rebalancing_costs)) then
   allocate (costs(nt, n))
   costs = rebalancing_costs
end if
! the kernel takes optional arrays: pass only those that are set
if (allocated(carry_dt) .and. allocated(costs)) then
   call backtest_rebalanced_portfolio(prices, pw, is_reb, nav, units, ew, rc, funding_dt, fee_dt, &
      carry_dt, initial_nav=initial_nav, constant_trade_level=constant_trade_level, rebalancing_costs=costs)
else if (allocated(carry_dt)) then
   call backtest_rebalanced_portfolio(prices, pw, is_reb, nav, units, ew, rc, funding_dt, fee_dt, &
      carry_dt, initial_nav=initial_nav, constant_trade_level=constant_trade_level)
else if (allocated(costs)) then
   call backtest_rebalanced_portfolio(prices, pw, is_reb, nav, units, ew, rc, funding_dt, fee_dt, &
      initial_nav=initial_nav, constant_trade_level=constant_trade_level, rebalancing_costs=costs)
else
   call backtest_rebalanced_portfolio(prices, pw, is_reb, nav, units, ew, rc, funding_dt, fee_dt, &
      initial_nav=initial_nav, constant_trade_level=constant_trade_level)
end if
if (present(ticker)) pd%ticker = ticker
pd%dates = dates
pd%prices = prices
pd%is_rebalancing = is_reb
! instrument pnl: ffilled price change on lagged units over lagged nav, column by column with
! the forward fill done on the fly (the same values as on ffill(prices))
allocate (pd%instrument_pnl(nt, n))
do j = 1, n
   if (nt == 0) exit
   pd%instrument_pnl(1, j) = 0.0_dp
   p0 = prices(1, j)
   do i = 2, nt
      p1 = prices(i, j)
      if (p1 /= p1) p1 = p0
      v = (p1 - p0)*units(i - 1, j)/nav(i - 1)
      if (v /= v) v = 0.0_dp
      pd%instrument_pnl(i, j) = v
      p0 = p1
   end do
end do
! the kernel outputs are moved, not copied
call move_alloc(nav, pd%nav)
call move_alloc(units, pd%units)
call move_alloc(ew, pd%weights)
call move_alloc(rc, pd%realized_costs)
end subroutine run_backtest

subroutine validate_dates(dates)
integer, intent(in) :: dates(:)
integer :: i
do i = 2, size(dates)
   if (dates(i) <= dates(i - 1)) call qis_error('prices index must be unique and increasing')
end do
end subroutine validate_dates

function sort_index(d) result(idx)
! stable ascending order of dates
integer, intent(in) :: d(:)
integer, allocatable :: idx(:)
integer :: i, j, tmp
idx = [(i, i=1, size(d))]
do i = 2, size(d)
   j = i
   do while (j > 1)
      if (d(idx(j - 1)) <= d(idx(j))) exit
      tmp = idx(j); idx(j) = idx(j - 1); idx(j - 1) = tmp
      j = j - 1
   end do
end do
end function sort_index

! ---------------------------------------------------------------- PortfolioData numerics

function get_instruments_pnl(pd, add_total, is_net, is_unit_based_traded_volume, is_compounded) &
   result(pnl)
! PortfolioData.get_instruments_pnl: arithmetic pnl contributions, optionally net of realised
! costs (divided by the preceding nav), with a leading Total column and expm1 compounding
type(portfolio_data_t), intent(in) :: pd
logical, intent(in), optional :: add_total, is_net, is_unit_based_traded_volume, is_compounded
real(dp), allocatable :: pnl(:, :)
real(dp), allocatable :: p(:, :), costs(:, :), net(:, :), bw(:, :)
logical :: tot, net_, unit_based, comp
integer :: i, j, nt, n
tot = .false.; if (present(add_total)) tot = add_total
net_ = .false.; if (present(is_net)) net_ = is_net
unit_based = .true.; if (present(is_unit_based_traded_volume)) unit_based = is_unit_based_traded_volume
comp = .false.; if (present(is_compounded)) comp = is_compounded
p = pd%instrument_pnl
nt = size(p, 1); n = size(p, 2)
if (net_) then
   costs = pd%realized_costs
   if (unit_based) then
      do i = 1, nt
         if (i == 1) then
            costs(i, :) = nan()
         else
            costs(i, :) = costs(i, :)/pd%nav(i - 1)
         end if
      end do
   end if
   allocate (net(nt, n))
   do j = 1, n
      do i = 1, nt
         if (is_nan(p(i, j)) .and. is_nan(costs(i, j))) then
            net(i, j) = nan()
         else if (is_nan(costs(i, j))) then
            net(i, j) = p(i, j)
         else if (is_nan(p(i, j))) then
            net(i, j) = -costs(i, j)
         else
            net(i, j) = p(i, j) - costs(i, j)
         end if
      end do
   end do
   bw = shift(pd%weights, 1)
   where (.not. (.not. is_nan(p) .or. bw == 0.0_dp)) net = nan()
   p = net
end if
if (tot) then
   allocate (pnl(nt, n + 1))
   pnl(:, 2:) = p
   do i = 1, nt
      pnl(i, 1) = nansum(p(i, :))
   end do
else
   pnl = p
end if
if (comp) pnl = expm1(pnl)
end function get_instruments_pnl

elemental real(dp) function expm1(x)
! accurate exp(x) - 1 (numpy.expm1)
real(dp), intent(in) :: x
expm1 = 2.0_dp*sinh(0.5_dp*x)*exp(0.5_dp*x)
end function expm1

function get_performance_attribution(pd, add_total, is_compounded) result(pa)
! PortfolioData.get_performance_attribution: column sums of the instrument pnl
! (with is_compounded the last expm1-compounded value minus one, as in the Python code)
type(portfolio_data_t), intent(in) :: pd
logical, intent(in), optional :: add_total, is_compounded
real(dp), allocatable :: pa(:)
real(dp), allocatable :: pnl(:, :)
logical :: tot, comp
integer :: j
tot = .true.; if (present(add_total)) tot = add_total
comp = .false.; if (present(is_compounded)) comp = is_compounded
pnl = get_instruments_pnl(pd, add_total=tot, is_compounded=comp)
allocate (pa(size(pnl, 2)))
do j = 1, size(pnl, 2)
   if (comp) then
      pa(j) = pnl(size(pnl, 1), j) - 1.0_dp
   else
      pa(j) = nansum(pnl(:, j))
   end if
end do
end function get_performance_attribution

function get_instruments_navs(pd, constant_trade_level) result(navs)
! PortfolioData.get_instruments_navs: navs compounded from the instrument pnl
type(portfolio_data_t), intent(in) :: pd
logical, intent(in), optional :: constant_trade_level
real(dp), allocatable :: navs(:, :)
real(dp), allocatable :: pnl(:, :)
pnl = get_instruments_pnl(pd)
where (is_nan(pnl)) pnl = 0.0_dp
navs = returns_to_nav(pnl, constant_trade_level=constant_trade_level)
end function get_instruments_navs

function get_costs(pd, is_agg, add_total, is_unit_based_traded_volume, roll_period, partition) &
   result(costs)
! PortfolioData.get_costs: realised costs in currency or divided by nav; is_agg gives one
! nansum column; partition groups them (leading total when add_total); roll_period (<= 0 for
! None, default 260) applies a trailing rolling sum
type(portfolio_data_t), intent(in) :: pd
logical, intent(in), optional :: is_agg, add_total, is_unit_based_traded_volume
integer, intent(in), optional :: roll_period
real(dp), intent(in), optional :: partition(:, :)
real(dp), allocatable :: costs(:, :)
real(dp), allocatable :: c(:, :)
logical :: agg, tot, unit_based
integer :: i, roll
agg = .false.; if (present(is_agg)) agg = is_agg
tot = .true.; if (present(add_total)) tot = add_total
unit_based = .true.; if (present(is_unit_based_traded_volume)) unit_based = is_unit_based_traded_volume
roll = 260; if (present(roll_period)) roll = roll_period
c = pd%realized_costs
if (unit_based) then
   do i = 1, size(c, 1)
      c(i, :) = c(i, :)/pd%nav(i)
   end do
end if
if (agg) then
   allocate (costs(size(c, 1), 1))
   do i = 1, size(c, 1)
      costs(i, 1) = nansum(c(i, :))
   end do
else if (present(partition)) then
   costs = aggregate_grouped_data(c, partition, add_total=tot)
else if (tot) then
   allocate (costs(size(c, 1), size(c, 2) + 1))
   costs(:, 2:) = c
   do i = 1, size(c, 1)
      costs(i, 1) = nansum(c(i, :))
   end do
else
   costs = c
end if
if (roll > 0) costs = rolling_sum(costs, roll)
end function get_costs

function get_turnover(pd, is_agg, add_total, roll_period, computation_type, vols, partition) &
   result(turnover)
! PortfolioData.get_turnover: qis.compute_turnover of the portfolio (default executed notional
! over nav, unit notional = prices), totals with min_count=1, grouped by partition, optional
! trailing rolling sum (roll_period <= 0 for None, default 260)
type(portfolio_data_t), intent(in) :: pd
logical, intent(in), optional :: is_agg, add_total
integer, intent(in), optional :: roll_period, computation_type
real(dp), intent(in), optional :: vols(:, :), partition(:, :)
real(dp), allocatable :: turnover(:, :)
real(dp), allocatable :: t(:, :), iw(:, :)
logical, allocatable :: all_missing(:)
logical :: agg, tot
integer :: i, roll, ct
agg = .false.; if (present(is_agg)) agg = is_agg
tot = .true.; if (present(add_total)) tot = add_total
roll = 260; if (present(roll_period)) roll = roll_period
ct = TURNOVER_EXECUTED_NOTIONAL_NAV; if (present(computation_type)) ct = computation_type
if (ct == TURNOVER_TARGET_WEIGHTS .or. ct == TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS) then
   if (pd%has_dated_input_weights) then
      iw = pd%input_weights
   else
      iw = pd%weights
   end if
   t = compute_turnover(ct, input_weights=iw, vols=vols)
else
   t = compute_turnover(ct, units=pd%units, unit_notional=pd%prices, nav=pd%nav)
end if
allocate (all_missing(size(t, 1)))
do i = 1, size(t, 1)
   all_missing(i) = all(is_nan(t(i, :)))
end do
if (agg) then
   allocate (turnover(size(t, 1), 1))
   do i = 1, size(t, 1)
      turnover(i, 1) = sum_min_count1(t(i, :))
   end do
else if (present(partition)) then
   turnover = aggregate_grouped_data(t, partition, add_total=tot)
   do i = 1, size(t, 1)
      if (all_missing(i)) turnover(i, :) = nan()
   end do
else if (tot) then
   allocate (turnover(size(t, 1), size(t, 2) + 1))
   turnover(:, 2:) = t
   do i = 1, size(t, 1)
      turnover(i, 1) = sum_min_count1(t(i, :))
   end do
else
   turnover = t
end if
if (roll > 0) turnover = rolling_sum(turnover, roll)
end function get_turnover

pure real(dp) function sum_min_count1(x)
real(dp), intent(in) :: x(:)
if (all(is_nan(x))) then
   sum_min_count1 = nan()
else
   sum_min_count1 = sum(x, mask=.not. is_nan(x))
end if
end function sum_min_count1

function get_weights(pd, is_input_weights, partition, add_total) result(w)
! PortfolioData.get_weights (freq=None): realised weights (or the dated input weights),
! optionally aggregated by a group partition with a leading total column
type(portfolio_data_t), intent(in) :: pd
logical, intent(in), optional :: is_input_weights, add_total
real(dp), intent(in), optional :: partition(:, :)
real(dp), allocatable :: w(:, :)
logical :: inp
inp = .false.; if (present(is_input_weights)) inp = is_input_weights
if (inp .and. pd%has_dated_input_weights) then
   w = pd%input_weights
else
   w = pd%weights
end if
if (present(partition)) w = aggregate_grouped_data(w, partition, add_total=add_total)
end function get_weights

function compute_cumulative_attribution(pd) result(attr)
! PortfolioData.compute_cumulative_attribution: cumulative sum (NaN skipped) of
! price pct_change times lagged realised weights
type(portfolio_data_t), intent(in) :: pd
real(dp), allocatable :: attr(:, :)
real(dp) :: acc
integer :: i, j, nt
nt = size(pd%prices, 1)
allocate (attr(nt, size(pd%prices, 2)))
do j = 1, size(attr, 2)
   acc = 0.0_dp
   attr(1, j) = nan()
   do i = 2, nt
      attr(i, j) = (pd%prices(i, j)/pd%prices(i - 1, j) - 1.0_dp)*pd%weights(i - 1, j)
      if (.not. is_nan(attr(i, j))) then
         acc = acc + attr(i, j)
         attr(i, j) = acc
      end if
   end do
end do
end function compute_cumulative_attribution

subroutine compute_realized_pnl(prices, units, avg_costs, realized_pnl, mtm_pnl, trades)
! compute_realized_pnl (module function of portfolio_data.py): average entry price and
! realised / mark-to-market pnl by instrument for long positions
real(dp), intent(in) :: prices(:, :), units(:, :)
real(dp), intent(out) :: avg_costs(:, :), realized_pnl(:, :), mtm_pnl(:, :), trades(:, :)
real(dp) :: delta
integer :: i, j
avg_costs = 0.0_dp; realized_pnl = 0.0_dp; mtm_pnl = 0.0_dp; trades = 0.0_dp
if (size(prices, 1) == 0) return
do j = 1, size(prices, 2)
   if (units(1, j) > 1.0e-16_dp) avg_costs(1, j) = prices(1, j)
   do i = 2, size(prices, 1)
      delta = units(i, j) - units(i - 1, j)
      if (delta < -1.0e-16_dp) then
         realized_pnl(i, j) = -delta*(prices(i, j) - avg_costs(i - 1, j))
      else
         realized_pnl(i, j) = 0.0_dp
      end if
      if (delta > 1.0e-16_dp) then
         avg_costs(i, j) = (delta*prices(i, j) + units(i - 1, j)*avg_costs(i - 1, j))/units(i, j)
      else
         avg_costs(i, j) = avg_costs(i - 1, j)
      end if
      mtm_pnl(i, j) = units(i - 1, j)*(prices(i, j) - avg_costs(i - 1, j)) - realized_pnl(i, j)
      trades(i, j) = delta
   end do
end do
end subroutine compute_realized_pnl

subroutine compute_portfolio_realized_pnl(pd, avg_costs, realized_pnl, mtm_pnl, total_pnl, trades)
! PortfolioData.compute_realized_pnl: realised pnl cumulated (NaN skipped), total = realised + mtm
type(portfolio_data_t), intent(in) :: pd
real(dp), allocatable, intent(out) :: avg_costs(:, :), realized_pnl(:, :), mtm_pnl(:, :), &
   total_pnl(:, :), trades(:, :)
real(dp) :: acc
integer :: i, j
integer :: nt, n
nt = size(pd%prices, 1); n = size(pd%prices, 2)
allocate (avg_costs(nt, n), realized_pnl(nt, n), mtm_pnl(nt, n), trades(nt, n))
call compute_realized_pnl(pd%prices, pd%units, avg_costs, realized_pnl, mtm_pnl, trades)
do j = 1, size(realized_pnl, 2)
   acc = 0.0_dp
   do i = 1, size(realized_pnl, 1)
      if (.not. is_nan(realized_pnl(i, j))) then
         acc = acc + realized_pnl(i, j)
         realized_pnl(i, j) = acc
      end if
   end do
end do
total_pnl = realized_pnl + mtm_pnl
end subroutine compute_portfolio_realized_pnl

function rolling_sum(x, window) result(y)
! DataFrame.rolling(window).sum(): NaN unless all window values are observed
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: window
real(dp) :: y(size(x, 1), size(x, 2))
integer :: i, j
y = nan()
do j = 1, size(x, 2)
   do i = window, size(x, 1)
      if (any(is_nan(x(i - window + 1:i, j)))) cycle
      y(i, j) = sum(x(i - window + 1:i, j))
   end do
end do
end function rolling_sum

end module qis_backtester
