! compares qis_discrete_portfolio with qis.discrete_portfolio replay
module discrete_test_strategy
use qis_kinds, only: dp, is_finite
use qis_discrete_portfolio
implicit none
type, extends(discrete_strategy_t) :: rebalance_strategy_t
   integer :: i = 0
contains
   procedure :: on_bar => rebalance_on_bar
end type rebalance_strategy_t
real(dp), parameter :: w(5) = [0.3_dp, 0.2_dp, 0.2_dp, 0.2_dp, 0.1_dp]
contains
subroutine rebalance_on_bar(self, timestamp, prices, state, orders)
class(rebalance_strategy_t), intent(inout) :: self
integer, intent(in) :: timestamp
real(dp), intent(in) :: prices(:)
type(discrete_state_t), intent(in) :: state
type(order_t), allocatable, intent(out) :: orders(:)
integer :: j
real(dp) :: q
character(len=32) :: id
allocate (orders(0))
if (mod(self%i, 10) == 0) then
   do j = 1, size(prices)
      if (is_finite(prices(j)) .and. prices(j) > 0.0_dp) then
         q = floor(state%nav*w(j)/prices(j)) - state%units(j)
         if (q /= 0.0_dp) then
            write (id, "(i0,'-',i0)") self%i, j
            orders = [orders, new_order(trim(id), timestamp, j, q)]
         end if
      end if
   end do
end if
self%i = self%i + 1
end subroutine rebalance_on_bar
end module discrete_test_strategy

program test_discrete
use qis_kinds, only: dp
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv
use qis_discrete_portfolio
use discrete_test_strategy
use test_utils
implicit none
type(tseries) :: p
type(rebalance_strategy_t) :: strat
type(full_fill_execution_t) :: ex
type(discrete_backtest_result_t) :: res
integer :: iu, ns, ntr, nor, k, st
real(dp) :: v(7), tv(4)
character(len=32) :: id
character(len=10) :: d
p = read_csv('data/prices.csv')
ex%transaction_cost_rate = 0.001_dp
ex%slippage_rate = 0.0005_dp
res = replay_discrete_portfolio(p%dates(251:650), p%x(251:650, :), strat, 1.0e6_dp, ex)
open (newunit=iu, file='data/ref/discrete.txt', status='old')
read (iu, *) ns, ntr, nor
call check_true('counts', ns == size(res%states) .and. ntr == size(res%trade_ledger) .and. &
   nor == size(res%order_ledger))
do k = 1, ns
   read (iu, *) v
   call check_close_arr('state', [res%states(k)%cash, res%states(k)%nav, res%states(k)%units], v, 1.0e-11_dp)
end do
do k = 1, min(ntr, size(res%trade_ledger))
   read (iu, *) id, d, tv
   call check_true('trade id', trim(id) == trim(res%trade_ledger(k)%order_id))
   call check_true('fill time', parse_date(d) == res%trade_ledger(k)%fill_time)
   call check_close_arr('trade', [res%trade_ledger(k)%executed_price, res%trade_ledger(k)%notional, &
      res%trade_ledger(k)%transaction_cost, res%trade_ledger(k)%slippage], tv, 1.0e-12_dp)
end do
do k = 1, min(nor, size(res%order_ledger))
   read (iu, *) id, st
   call check_true('order '//trim(id), trim(id) == trim(res%order_ledger(k)%order%order_id) .and. &
      st == res%order_ledger(k)%status)
end do
close (iu)
call report('test_discrete')
end program test_discrete
