! compares qis_timeseries_bfill with qis.perfstats.timeseries_bfill
program test_bfill
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv
use qis_returns, only: to_returns
use qis_timeseries_bfill
use test_utils
implicit none
type(tseries) :: prices, q, pivot, newer, older, rn, ro, got
real(dp), allocatable :: diff(:), dref(:)
integer :: j, iu
prices = read_csv('data/prices.csv')
q = read_csv('data/ref/bf_quarterly_in.csv')
pivot = to_returns(prices)
got = pivot
got%x = 0
deallocate (got%x)
allocate (got%x(size(pivot%dates), 2))
got%names = q%names
do j = 1, 2
   got%x(:, j) = interpolate_infrequent_returns(q%dates, q%x(:, j), pivot%dates, pivot%x(:, 1), &
      span=8, vol_adjustment=1.2_dp)
end do
call cmp('interp', got, 'bf_interp.csv')
do j = 1, 2
   got%x(:, j) = interpolate_infrequent_returns(q%dates, q%x(:, j), pivot%dates, pivot%x(:, 1), &
      span=12, is_to_log_returns=.true.)
end do
call cmp('interp log', got, 'bf_interp_log.csv')
newer = read_csv('data/ref/bf_newer.csv')
older = read_csv('data/ref/bf_older.csv')
got%names = newer%names
call bfill_timeseries(newer%dates, newer%x, older%dates, older%x, got%dates, got%x, freq='B', &
   is_prices=.true.)
call cmp('bfill prices', got, 'bf_prices.csv')
call bfill_timeseries(newer%dates, newer%x, older%dates, older%x, got%dates, got%x, &
   freq='W-FRI', is_prices=.true., fill_method=FILL_FFILL)
call cmp('bfill prices W', got, 'bf_prices_w.csv')
rn = read_csv('data/ref/bf_rnewer.csv')
ro = read_csv('data/ref/bf_rolder.csv')
call bfill_timeseries(rn%dates, rn%x, ro%dates, ro%x, got%dates, got%x, freq='B', &
   is_prices=.false., fill_method=FILL_TO_ZERO)
call cmp('bfill returns', got, 'bf_returns.csv')
call append_time_series(newer%dates, newer%x, older%dates, older%x, got%dates, got%x, diff, [1, 3])
call cmp('append', got, 'bf_append.csv')
allocate (dref(2))
open (newunit=iu, file='data/ref/bf_append_diff.txt', status='old')
read (iu, *) dref
close (iu)
call check_close_arr('append diff', diff, dref)
call report('test_bfill')
contains
subroutine cmp(name, g, file)
character(len=*), intent(in) :: name, file
type(tseries), intent(in) :: g
type(tseries) :: e
integer :: jj
e = read_csv('data/ref/'//file)
call check_true(name//' rows', size(e%dates) == size(g%dates))
if (size(e%dates) /= size(g%dates)) then
   print *, name, size(g%dates), size(e%dates)
   return
end if
call check_true(name//' dates', all(e%dates == g%dates))
do jj = 1, size(e%x, 2)
   call check_close_arr(name//' '//trim(e%names(jj)), g%x(:, jj), e%x(:, jj), 1.0e-10_dp)
end do
end subroutine cmp
end program test_bfill
