! compares qis_desc_table with qis.perfstats.desc_table
program test_desc_table
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv
use qis_returns, only: to_returns
use qis_dates, only: infer_annualisation_factor
use qis_desc_table
use test_utils
implicit none
type(tseries) :: prices, r
real(dp), allocatable :: values(:, :), row(:)
character(len=16), allocatable :: names(:)
integer :: iu, ios, t, ann, tst, k, j, c
real(dp) :: tol
character(len=8) :: lab
prices = read_csv('data/prices.csv')
r = to_returns(prices)
open (newunit=iu, file='data/ref/desc_tables.txt', status='old')
do
   read (iu, *, iostat=ios) t, ann, tst, k
   if (ios /= 0) exit
   call compute_desc_table(r%x, values, names, desc_table_type=t, annualize_vol=ann == 1, &
      an_factor=infer_annualisation_factor(r%dates), is_add_tstat=tst == 1)
   write (lab, "(i0,'/',i0,'/',i0)") t, ann, tst
   call check_true('desc cols '//lab, size(names) == k)
   allocate (row(k))
   do j = 1, 5
      read (iu, *) row
      do c = 1, min(k, size(names))
         tol = 1.0e-9_dp
         if (names(c) == 'Positive') tol = 6.0e-4_dp
         if (names(c) == 'Rank') tol = 6.0e-3_dp
         if (names(c) == 'P-val') tol = 6.0e-5_dp
         call check_close('desc '//lab//' '//trim(names(c)), values(j, c), row(c), tol)
      end do
   end do
   deallocate (row)
end do
close (iu)
call report('test_desc_table')
end program test_desc_table
