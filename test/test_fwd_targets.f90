! compares qis_forward_return_targets with qis.perfstats.forward_return_targets
program test_fwd_targets
use qis_kinds, only: dp
use qis_dates, only: parse_date, date_range
use qis_timeseries, only: tseries, read_csv
use qis_forward_return_targets
use test_utils
implicit none
type(tseries) :: inc, fac
type(fwd_target_t), allocatable :: rows(:)
integer, allocatable :: sdates(:)
real(dp), allocatable :: loads(:, :, :)
real(dp) :: v(6), raw, res, expl
integer :: iu, ns, k, n, hz, asset, rs, st
character(len=10) :: s1, s2, s3
inc = read_csv('data/ref/fwd_inc.csv')
fac = read_csv('data/ref/fwd_fac.csv')
open (newunit=iu, file='data/ref/fwd_snaps.txt', status='old')
read (iu, *) ns
allocate (sdates(ns), loads(3, 2, ns))
do k = 1, ns
   read (iu, *) s1, v
   sdates(k) = parse_date(s1)
   loads(:, :, k) = reshape(v, [3, 2])
end do
close (iu)
rows = compute_forward_return_targets(date_range(parse_date('2016-01-31'), parse_date('2018-12-31'), &
   'ME'), 'ME', inc%dates, inc%x, horizons=[1, 3, 4], factor_dates=fac%dates, &
   factor_increments=fac%x, snapshot_dates=sdates, loadings=loads)
open (newunit=iu, file='data/ref/fwd_targets.txt', status='old')
read (iu, *) n
call check_true('row count', n == size(rows))
do k = 1, min(n, size(rows))
   read (iu, *) hz, s1, s2, asset, raw, rs, res, expl, s3, st
   call check_true('keys', rows(k)%horizon == hz .and. rows(k)%formation_date == parse_date(s1) &
      .and. rows(k)%realisation_date == parse_date(s2) .and. rows(k)%asset == asset)
   call check_close('raw', rows(k)%raw, raw)
   call check_true('raw status', rows(k)%raw_status == rs)
   call check_close('residual', rows(k)%residual, res)
   call check_close('explained', rows(k)%explained, expl)
   if (s3 == 'NaT') then
      call check_true('snapshot NaT', rows(k)%snapshot_date == NO_DATE)
   else
      call check_true('snapshot', rows(k)%snapshot_date == parse_date(s3))
   end if
   call check_true('status', rows(k)%status == st)
end do
close (iu)
call report('test_fwd_targets')
end program test_fwd_targets
