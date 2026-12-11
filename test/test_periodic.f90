! compares qis_periodic_returns with qis.plots.derived.returns_heatmap compute functions
program test_periodic
use qis_kinds, only: dp, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv, ts_select_rows
use qis_periodic_returns
use test_utils
implicit none
type(tseries) :: prices, p
integer, allocatable :: od(:), years(:)
real(dp), allocatable :: r(:, :), total(:), table(:, :), row(:)
character(len=4) :: fq, col
integer :: iu, n, nc, k, j, yr
logical, allocatable :: ok(:)
prices = read_csv('data/prices.csv')
p = ts_select_rows(prices, prices%dates >= parse_date('2016-03-15') .and. &
   prices%dates <= parse_date('2019-08-20'))
open (newunit=iu, file='data/ref/periodic.txt', status='old')
allocate (row(5))
do k = 1, 3
   read (iu, *) fq, n
   call compute_periodic_returns(p, od, r, total, freq=trim(fq))
   call check_true('periodic rows '//fq, size(od) == n)
   do j = 1, n
      read (iu, *) row
      call check_close_arr('periodic '//fq, r(j, :), row)
   end do
   read (iu, *) row
   call check_close_arr('periodic total '//fq, total, row)
end do
deallocate (row)
do k = 1, 4
   read (iu, *) fq, col, n, nc
   j = merge(1, 5, col == 'SPY')
   ok = .not. is_nan(prices%x(:, j))
   call compute_periodic_returns_table(pack(prices%dates, ok), pack(prices%x(:, j), ok), years, &
      table, column_period=trim(fq))
   call check_true('table shape '//fq//col, size(years) == n .and. size(table, 2) == nc)
   allocate (row(nc))
   do j = 1, n
      read (iu, *) yr, row
      call check_true('table year', years(j) == yr)
      call check_close_arr('table '//fq//col, table(j, :), row)
   end do
   deallocate (row)
end do
close (iu)
call report('test_periodic')
end program test_periodic
