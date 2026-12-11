! compares date schedules and frequency inference with pandas / qis reference output
program test_dates
use qis_kinds, only: dp
use qis_dates
use qis_linalg, only: sym_eig, inverse, cholesky, lstsq
use test_utils
implicit none
integer :: iu, ios, n, i, inc_s, inc_e, y, m, d
character(len=100000) :: line
character(len=12) :: s, e, f
character(len=12), allocatable :: ds(:)
integer, allocatable :: sched(:)
character(len=12) :: f1, f2
real(dp) :: af, a(4, 4), w(4), v(4, 4), l(4, 4), x(6, 2), yy(6), b(2)
logical :: ok
! round trip of the civil calendar
do i = -800000, 800000, 997
   call date_to_ymd(i, y, m, d)
   call check_true('ymd roundtrip', ymd_to_date(y, m, d) == i)
end do
call check_true('epoch', ymd_to_date(1970, 1, 1) == 0)
call check_true('weekday 2024-12-31 is Tuesday', weekday(parse_date('2024-12-31')) == 1)
open (newunit=iu, file='data/ref/schedules.txt', status='old')
do
   read (iu, "(a)", iostat=ios) line
   if (ios /= 0) exit
   read (line, *) s, e, f, inc_s, inc_e, n
   allocate (ds(6 + n))
   read (line, *) ds
   sched = generate_dates_schedule(parse_date(s), parse_date(e), trim(f), inc_s == 1, inc_e == 1)
   ok = size(sched) == n
   if (ok) then
      do i = 1, n
         if (sched(i) /= parse_date(ds(6 + i))) ok = .false.
      end do
   end if
   if (.not. ok) print *, 'schedule mismatch ', trim(s), ' ', trim(e), ' ', trim(f), inc_s, inc_e, &
      size(sched), n
   call check_true('schedule '//trim(f), ok)
   deallocate (ds)
end do
close (iu)
open (newunit=iu, file='data/ref/infer_freq.txt', status='old')
do
   read (iu, *, iostat=ios) f1, f2, af
   if (ios /= 0) exit
   sched = date_range(parse_date('2015-01-01'), parse_date('2020-12-31'), trim(f1))
   call check_true('infer_freq '//trim(f1)//' -> '//infer_freq(sched), infer_freq(sched) == trim(f2))
   call check_close('annualization '//trim(f1), infer_annualisation_factor(sched), af)
end do
close (iu)
! linear algebra sanity checks
a = reshape([4.0_dp, 1.0_dp, 0.5_dp, 0.2_dp, 1.0_dp, 3.0_dp, 0.3_dp, 0.1_dp, &
             0.5_dp, 0.3_dp, 2.0_dp, 0.4_dp, 0.2_dp, 0.1_dp, 0.4_dp, 1.0_dp], [4, 4])
call sym_eig(a, w, v)
call check_close('eig residual', maxval(abs(matmul(a, v) - v*spread(w, 1, 4))), 0.0_dp, 1.0e-12_dp)
call check_close('eig orthonormal', maxval(abs(matmul(transpose(v), v) - &
   reshape([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1], [4, 4]))), 0.0_dp, 1.0e-12_dp)
call check_close('inverse', maxval(abs(matmul(a, inverse(a)) - &
   reshape([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1], [4, 4]))), 0.0_dp, 1.0e-12_dp)
call cholesky(a, l)
call check_close('cholesky', maxval(abs(matmul(l, transpose(l)) - a)), 0.0_dp, 1.0e-12_dp)
x(:, 1) = 1.0_dp
x(:, 2) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp]
yy = 2.0_dp + 0.5_dp*x(:, 2) + [0.1_dp, -0.1_dp, 0.05_dp, 0.0_dp, -0.05_dp, 0.0_dp]
b = lstsq(x, yy)
call check_close('lstsq slope', b(2), 0.5_dp - 0.025_dp + 0.0071428571428571_dp*0.0_dp, 5.0e-2_dp)
call report('test_dates')
end program test_dates
