! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/discrete_portfolio/types.py, execution.py and backtester.py: the event loop of
! discrete trading with strict next-observation execution. A strategy extends the abstract
! type discrete_strategy_t (the DiscreteStrategy protocol) and an execution policy extends
! execution_model_t (the ExecutionModel protocol); full_fill_execution_t is the default.
! Tickers are identified by their column index in the price panel.
module qis_discrete_portfolio
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
implicit none
private
public :: ORDER_PENDING, ORDER_FILLED, ORDER_UNFILLED_MISSING_PRICE, ORDER_UNFILLED_END_OF_DATA, &
   order_t, trade_t, discrete_state_t, discrete_strategy_t, execution_model_t, &
   full_fill_execution_t, order_record_t, discrete_backtest_result_t, &
   replay_discrete_portfolio, new_order, NO_TIME

! OrderStatus
integer, parameter :: ORDER_PENDING = 1, ORDER_FILLED = 2, ORDER_UNFILLED_MISSING_PRICE = 3, &
   ORDER_UNFILLED_END_OF_DATA = 4
integer, parameter :: NO_TIME = -huge(1)   ! NaT

type :: order_t
   ! Order: signed instruction decided at one observation
   character(len=64) :: order_id = ''
   integer :: decision_time = 0
   integer :: ticker = 0                ! column of the price panel
   real(dp) :: quantity = 0.0_dp
   character(len=64) :: reason = ''
end type order_t

type :: trade_t
   ! Trade: a full fill produced from an order and a later observation
   character(len=64) :: order_id = ''
   integer :: decision_time = 0, fill_time = 0, ticker = 0
   real(dp) :: filled_quantity = 0.0_dp, reference_price = 0.0_dp, executed_price = 0.0_dp, &
      notional = 0.0_dp, transaction_cost = 0.0_dp, slippage = 0.0_dp
end type trade_t

type :: discrete_state_t
   ! DiscretePortfolioState: post-fill state marked at one timestamp
   integer :: timestamp = 0
   real(dp) :: cash = 0.0_dp, nav = 0.0_dp
   real(dp), allocatable :: units(:), prices(:), position_values(:), weights(:)
end type discrete_state_t

type :: order_record_t
   ! one row of the order ledger
   type(order_t) :: order
   integer :: status = ORDER_PENDING
   integer :: fill_time = NO_TIME
   character(len=64) :: status_reason = ''
end type order_record_t

type :: discrete_backtest_result_t
   ! DiscreteBacktestResult (without the reporting adapter)
   type(trade_t), allocatable :: trade_ledger(:)
   type(order_record_t), allocatable :: order_ledger(:)
   real(dp), allocatable :: cash(:)
   type(discrete_state_t), allocatable :: states(:)
end type discrete_backtest_result_t

type, abstract :: discrete_strategy_t
contains
   procedure(on_bar_iface), deferred :: on_bar
end type discrete_strategy_t

abstract interface
   subroutine on_bar_iface(self, timestamp, prices, state, orders)
      ! return zero or more orders using only the point-in-time state
      import :: discrete_strategy_t, dp, discrete_state_t, order_t
      class(discrete_strategy_t), intent(inout) :: self
      integer, intent(in) :: timestamp
      real(dp), intent(in) :: prices(:)
      type(discrete_state_t), intent(in) :: state
      type(order_t), allocatable, intent(out) :: orders(:)
   end subroutine on_bar_iface
end interface

type, abstract :: execution_model_t
contains
   procedure(execute_iface), deferred :: execute
end type execution_model_t

abstract interface
   function execute_iface(self, order, fill_time, reference_price) result(trade)
      import :: execution_model_t, order_t, trade_t, dp
      class(execution_model_t), intent(in) :: self
      type(order_t), intent(in) :: order
      integer, intent(in) :: fill_time
      real(dp), intent(in) :: reference_price
      type(trade_t) :: trade
   end function execute_iface
end interface

type, extends(execution_model_t) :: full_fill_execution_t
   ! FullFillExecution: fill at the next reference price with adverse slippage and fees
   real(dp) :: transaction_cost_rate = 0.0_dp
   real(dp) :: slippage_rate = 0.0_dp
contains
   procedure :: execute => full_fill_execute
end type full_fill_execution_t

contains

function new_order(order_id, decision_time, ticker, quantity, reason) result(o)
! Order(...) with its validation
character(len=*), intent(in) :: order_id
integer, intent(in) :: decision_time, ticker
real(dp), intent(in) :: quantity
character(len=*), intent(in), optional :: reason
type(order_t) :: o
if (len_trim(order_id) == 0) call qis_error('order_id must be a non-empty string')
if (.not. is_finite(quantity) .or. quantity == 0.0_dp) &
   call qis_error('quantity must be finite and non-zero')
o%order_id = order_id
o%decision_time = decision_time
o%ticker = ticker
o%quantity = quantity
if (present(reason)) o%reason = reason
end function new_order

function full_fill_execute(self, order, fill_time, reference_price) result(trade)
! FullFillExecution.__call__
class(full_fill_execution_t), intent(in) :: self
type(order_t), intent(in) :: order
integer, intent(in) :: fill_time
real(dp), intent(in) :: reference_price
type(trade_t) :: trade
real(dp) :: direction
if (.not. is_finite(self%transaction_cost_rate) .or. self%transaction_cost_rate < 0.0_dp) &
   call qis_error('transaction_cost_rate must be finite and non-negative')
if (.not. (self%slippage_rate >= 0.0_dp .and. self%slippage_rate < 1.0_dp)) &
   call qis_error('slippage_rate must be finite and in [0, 1)')
if (fill_time <= order%decision_time) call qis_error('fill_time must be later than order.decision_time')
if (.not. is_finite(reference_price) .or. reference_price <= 0.0_dp) &
   call qis_error('reference_price must be finite and positive')
direction = merge(1.0_dp, -1.0_dp, order%quantity > 0.0_dp)
trade%order_id = order%order_id
trade%decision_time = order%decision_time
trade%fill_time = fill_time
trade%ticker = order%ticker
trade%filled_quantity = order%quantity
trade%reference_price = reference_price
trade%executed_price = reference_price*(1.0_dp + direction*self%slippage_rate)
trade%notional = order%quantity*trade%executed_price
trade%transaction_cost = abs(trade%notional)*self%transaction_cost_rate
trade%slippage = abs(order%quantity*(trade%executed_price - reference_price))
end function full_fill_execute

function create_state(timestamp, valuation_prices, units, cash) result(state)
! _create_state: mark post-fill holdings at the latest valid prices
integer, intent(in) :: timestamp
real(dp), intent(in) :: valuation_prices(:), units(:), cash
type(discrete_state_t) :: state
integer :: i
if (any(is_nan(valuation_prices) .and. units /= 0.0_dp)) &
   call qis_error('cannot value non-zero positions without prior prices')
state%timestamp = timestamp
state%cash = cash
state%units = units
state%prices = valuation_prices
allocate (state%position_values(size(units)))
do i = 1, size(units)
   if (is_nan(valuation_prices(i)) .and. units(i) == 0.0_dp) then
      state%position_values(i) = 0.0_dp
   else
      state%position_values(i) = units(i)*valuation_prices(i)
   end if
end do
state%nav = cash + sum(state%position_values)
if (.not. is_finite(state%nav)) call qis_error('marked nav must be finite')
if (state%nav == 0.0_dp) then
   allocate (state%weights(size(units)))
   state%weights = nan()
else
   state%weights = state%position_values/state%nav
end if
end function create_state

function replay_discrete_portfolio(dates, prices, strategy, initial_cash, execution_model) &
   result(res)
! replay_discrete_portfolio: fill pending orders at the current observation, mark, then ask
! the strategy for orders that wait for the next observation
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :)
class(discrete_strategy_t), intent(inout) :: strategy
real(dp), intent(in), optional :: initial_cash
class(execution_model_t), intent(in), optional :: execution_model
type(discrete_backtest_result_t) :: res
type(full_fill_execution_t) :: default_exec
type(order_t), allocatable :: pending(:), new_orders(:)
type(trade_t), allocatable :: trades(:)
type(order_record_t), allocatable :: records(:)
type(trade_t) :: trade
real(dp) :: units(size(prices, 2)), valuation(size(prices, 2)), cash, ref
integer :: t, k, nt, nr, r, m
if (size(dates) == 0 .or. size(prices, 2) == 0) &
   call qis_error('prices must contain at least one timestamp and ticker')
if (any(dates(2:) <= dates(:size(dates) - 1))) &
   call qis_error('prices index must be sorted, increasing and unique')
cash = 1000000.0_dp
if (present(initial_cash)) cash = initial_cash
if (.not. is_finite(cash)) call qis_error('initial_cash must be finite')
units = 0.0_dp
valuation = nan()
allocate (pending(0), trades(0), records(0), res%states(size(dates)), res%cash(size(dates)))
nt = 0; nr = 0
do t = 1, size(dates)
   where (is_finite(prices(t, :)) .and. prices(t, :) > 0.0_dp) valuation = prices(t, :)
   do k = 1, size(pending)
      r = find_record(pending(k)%order_id)
      ref = prices(t, pending(k)%ticker)
      if (.not. is_finite(ref) .or. ref <= 0.0_dp) then
         records(r)%status = ORDER_UNFILLED_MISSING_PRICE
         records(r)%status_reason = 'no finite positive execution price'
         cycle
      end if
      if (present(execution_model)) then
         trade = execution_model%execute(pending(k), dates(t), ref)
      else
         trade = default_exec%execute(pending(k), dates(t), ref)
      end if
      call validate_execution(pending(k), dates(t), trade, ref)
      units(trade%ticker) = units(trade%ticker) + trade%filled_quantity
      cash = cash - (trade%notional + trade%transaction_cost)
      trades = [trades, trade]
      records(r)%status = ORDER_FILLED
      records(r)%fill_time = dates(t)
   end do
   deallocate (pending)
   allocate (pending(0))
   res%states(t) = create_state(dates(t), valuation, units, cash)
   res%cash(t) = cash
   call strategy%on_bar(dates(t), prices(t, :), res%states(t), new_orders)
   do m = 1, size(new_orders)
      if (new_orders(m)%decision_time /= dates(t)) &
         call qis_error('order decision_time must equal the current strategy timestamp')
      if (new_orders(m)%ticker < 1 .or. new_orders(m)%ticker > size(prices, 2)) &
         call qis_error('order ticker is outside the price universe')
      if (find_record(new_orders(m)%order_id) > 0) &
         call qis_error('duplicate order_id '//trim(new_orders(m)%order_id))
      records = [records, order_record_t(new_orders(m), ORDER_PENDING, NO_TIME, '')]
      pending = [pending, new_orders(m)]
   end do
end do
do k = 1, size(pending)
   r = find_record(pending(k)%order_id)
   records(r)%status = ORDER_UNFILLED_END_OF_DATA
   records(r)%status_reason = 'no later market observation'
end do
res%trade_ledger = trades
res%order_ledger = records
contains
integer function find_record(id)
   character(len=*), intent(in) :: id
   integer :: ii
   find_record = 0
   do ii = size(records), 1, -1
      if (records(ii)%order%order_id == id) then
         find_record = ii
         return
      end if
   end do
end function find_record
end function replay_discrete_portfolio

subroutine validate_execution(order, timestamp, trade, reference_price)
! _validate_execution: version-one full-fill contract
type(order_t), intent(in) :: order
integer, intent(in) :: timestamp
type(trade_t), intent(in) :: trade
real(dp), intent(in) :: reference_price
if (trade%order_id /= order%order_id .or. trade%ticker /= order%ticker) &
   call qis_error('execution response order_id and ticker must match the submitted order')
if (trade%decision_time /= order%decision_time .or. trade%fill_time /= timestamp) &
   call qis_error('execution response timestamps must match the submitted order and bar')
if (abs(trade%filled_quantity - order%quantity) > 1.0e-12_dp + 1.0e-12_dp*abs(order%quantity)) &
   call qis_error('version-one execution must fill the complete submitted quantity')
if (trade%reference_price /= reference_price) &
   call qis_error('execution response reference_price must match the observed market price')
if (trade%executed_price <= 0.0_dp .or. trade%transaction_cost < 0.0_dp .or. &
    trade%slippage < 0.0_dp) call qis_error('invalid trade prices or costs')
end subroutine validate_execution

end module qis_discrete_portfolio
