! compares qis_turnover with qis.perfstats.turnover and qis.perfstats.drawdown_events
program test_turnover
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv
use qis_np_ops, only: ffill
use qis_turnover
use test_utils
implicit none
type(tseries) :: prices, w, vols, units, nav, allp
real(dp), allocatable :: p(:, :)
type(dd_event_t), allocatable :: ev(:)
integer :: d(1)
allp = read_csv('data/prices.csv')
prices = allp
prices%x = ffill(allp%x(1:300, 1:4))
w = read_csv('data/ref/turnover_in_w.csv')
vols = read_csv('data/ref/turnover_in_vols.csv')
units = read_csv('data/ref/turnover_in_units.csv')
nav = read_csv('data/ref/turnover_in_nav.csv')
p = prices%x
call cmp('target weights', compute_turnover(TURNOVER_TARGET_WEIGHTS, input_weights=w%x), &
   'turnover_tw.csv')
call cmp('vol normalized', compute_turnover(TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS, &
   input_weights=w%x, vols=vols%x), 'turnover_vn.csv')
call cmp('executed nav', compute_turnover(TURNOVER_EXECUTED_NOTIONAL_NAV, units=units%x, &
   unit_notional=p, nav=nav%x(:, 1)), 'turnover_nav.csv')
call cmp('executed gross', compute_turnover(TURNOVER_EXECUTED_NOTIONAL_GROSS, units=units%x, &
   unit_notional=p), 'turnover_gross.csv')
ev = compute_benchmark_drawdown_events(allp%dates, allp%x(:, 3), allp%dates, allp%x(:, 1), &
   min_depth=0.05_dp)
call cmp_events('dd events', ev, 'dd_events.txt')
call read_named_window()
call report('test_turnover')
contains
subroutine cmp(name, got, file)
character(len=*), intent(in) :: name, file
real(dp), intent(in) :: got(:, :)
type(tseries) :: e
integer :: j
e = read_csv('data/ref/'//file)
do j = 1, size(e%x, 2)
   call check_close_arr(name//' '//trim(e%names(j)), got(:, j), e%x(:, j), 1.0e-12_dp)
end do
end subroutine cmp
subroutine cmp_events(name, got, file)
character(len=*), intent(in) :: name, file
type(dd_event_t), intent(in) :: got(:)
character(len=10) :: s(4)
real(dp) :: v(4)
integer :: u, n, k
open (newunit=u, file='data/ref/'//file, status='old')
read (u, *) n
call check_true(name//' count', n == size(got))
do k = 1, min(n, size(got))
   read (u, *) s, v
   call check_true(name//' peak', got(k)%peak == parse_date(s(1)))
   call check_true(name//' trough', got(k)%trough == parse_date(s(2)))
   call check_true(name//' end', got(k)%end == parse_date(s(3)))
   if (s(4) == 'NaT') then
      call check_true(name//' recovery NaT', got(k)%recovery == -huge(1))
   else
      call check_true(name//' recovery', got(k)%recovery == parse_date(s(4)))
   end if
   call check_close_arr(name//' returns', [got(k)%benchmark_trough_return, &
      got(k)%benchmark_recovery_return, got(k)%strategy_trough_return, &
      got(k)%strategy_recovery_return], v, 1.0e-12_dp)
end do
close (u)
end subroutine cmp_events
subroutine read_named_window()
character(len=10) :: s(4)
real(dp) :: v(4)
integer :: u, n
open (newunit=u, file='data/ref/dd_events_named.txt', status='old')
read (u, *) n
read (u, *) s, v
close (u)
d(1) = parse_date(s(1))
ev = compute_benchmark_drawdown_events(allp%dates, allp%x(:, 3), allp%dates, allp%x(:, 1), &
   min_depth=0.0_dp, window_peaks=d, window_troughs=[parse_date(s(2))], window_names=['w1'])
call cmp_events('dd events named', ev, 'dd_events_named.txt')
end subroutine read_named_window
end program test_turnover
