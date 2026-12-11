! compares qis_sharpe_difference with qis.portfolio.reports.sharpe_difference
program test_sharpe_difference
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv
use qis_sharpe_difference
use test_utils
implicit none
type(tseries) :: p
real(dp), allocatable :: table(:, :)
integer, allocatable :: rows(:)
real(dp) :: row(8)
character(len=8) :: fq
integer :: iu, base, lags, n, k, j
p = read_csv('data/prices.csv')
p%x = p%x(:, 1:4)
p%names = p%names(1:4)
open (newunit=iu, file='data/ref/sharpe_difference.txt', status='old')
do k = 1, 3
   read (iu, *) base, fq, lags, n
   call compute_sharpe_difference_table(p, table, rows, base_portfolio_id=base, freq=trim(fq), &
      n_lags=lags)
   call check_true('rows', size(rows) == n)
   do j = 1, n
      read (iu, *) row
      call check_close_arr('sharpe diff '//trim(fq), table(j, :), row, 1.0e-9_dp)
   end do
end do
close (iu)
call report('test_sharpe_difference')
end program test_sharpe_difference
