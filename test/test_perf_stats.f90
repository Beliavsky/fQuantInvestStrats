! compares qis_perf_stats with reference output of qis.perfstats.perf_stats
program test_perf_stats
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv
use qis_returns, only: RT_RELATIVE, to_returns
use qis_perf_stats
use test_utils
implicit none
type(tseries) :: prices, rates, ref, r


integer, allocatable :: od(:)
real(dp), allocatable :: dd(:), tuw(:), table(:, :), sr(:)
real(dp) :: v4(4), v5(5), x(8)
character(len=10) :: s1, s2, s3
integer :: iu, rec, j
prices = read_csv('data/prices.csv')
rates = read_csv('data/rates.csv')

call cmp_table('ra default', compute_ra_perf_table(prices), 'ra_default.csv')
call cmp_table('ra ME rates', compute_ra_perf_table(prices, perf_params(freq_vol='ME', &
   freq_drawdown='W-FRI', rate_dates=rates%dates, rates=rates%x(:, 1))), 'ra_me_rates.csv')
call cmp_table('ra W-WED relative', compute_ra_perf_table(prices, perf_params(freq='W-WED', &
   return_type=RT_RELATIVE)), 'ra_wwed_rel.csv')
call cmp_table('ra benchmark', compute_ra_perf_table_with_benchmark(prices, 'SPY', &
   perf_params(freq_reg='ME')), 'ra_bench.csv')
call cmp_table('ra benchmark W', compute_ra_perf_table_with_benchmark(prices, 'SPY', &
   perf_params(freq='W-FRI', rate_dates=rates%dates, rates=rates%x(:, 1)), &
   is_log_returns=.true.), 'ra_bench_w.csv')

call compute_rolling_drawdown_time_under_water(prices%dates, prices%x(:, 1), 'D', od, dd, tuw)
ref = read_csv('data/ref/dd_tuw.csv')
call check_true('tuw dates', size(od) == size(ref%dates))
call check_close_arr('rolling dd D', dd, ref%x(:, 1))
call check_close_arr('time under water', tuw, ref%x(:, 2))
ref = read_csv('data/ref/rolling_dd_gld.csv')
call check_close_arr('rolling dd GLD', compute_rolling_drawdowns(prices%x(:, 3)), ref%x(:, 1))

open (newunit=iu, file='data/ref/dd_scalars.txt', status='old')
read (iu, *) v4
call compute_avg_max_dd(dd, x(1), x(2), x(3), x(4), is_max=.false.)
call check_close_arr('avg_max_dd dd', x(1:4), v4)
read (iu, *) v4
call compute_avg_max_dd(tuw, x(1), x(2), x(3), x(4), is_max=.true., q=0.2_dp)
call check_close_arr('avg_max_dd tuw', x(1:4), v4)
read (iu, *) v5
r = to_returns(prices, freq='ME')
allocate (sr(5))
do j = 1, 5
   ! python drops rows with any NaN first
   sr(j) = compute_sharpe_arithmetic(pack(r%x(:, j), all(.not. is_nan(r%x), dim=2)), 12.0_dp)
end do
call check_close_arr('sharpe arithmetic', sr, v5)
close (iu)

call cmp_dd_table('dd table D', compute_drawdowns_stats_table(prices%dates, prices%x(:, 1), &
   max_num=15, freq='D'), 'dd_table_d.txt')
call cmp_dd_table('dd table none', compute_drawdowns_stats_table(prices%dates, prices%x(:, 1), &
   max_num=15, freq=''), 'dd_table_none.txt')

r = to_returns(prices)
call compute_desc_freq_table(r%dates, r%x, 'YE', table)
open (newunit=iu, file='data/ref/desc_freq.csv', status='old')
do j = 1, 5
   read (iu, *) s1, v5
   call check_close_arr('desc_freq '//trim(s1), table(j, :), v5)
end do
close (iu)
call report('test_perf_stats')

contains

subroutine cmp_table(name, got, file)
character(len=*), intent(in) :: name, file
type(perf_table_t), intent(in) :: got
character(len=64) :: asset
real(dp) :: row(N_PERF_STATS)
integer :: u, k, ios
open (newunit=u, file='data/ref/'//file, status='old')
do k = 1, size(got%assets)
   call read_row(u, asset, row, ios)
   call check_true(name//' asset', trim(asset) == trim(got%assets(k)))
   do j = 1, N_PERF_STATS
      call check_close(name//' '//trim(asset)//' '//trim(perf_stat_names(j)), got%values(k, j), &
         row(j), 1.0e-9_dp)
   end do
end do
close (u)
end subroutine cmp_table

subroutine read_row(u, asset, row, ios)
! parse "name,v1,v2,..." where empty fields are NaN
integer, intent(in) :: u
character(len=*), intent(out) :: asset
real(dp), intent(out) :: row(:)
integer, intent(out) :: ios
character(len=4000) :: line
integer :: p, q, k
read (u, "(a)", iostat=ios) line
p = index(line, ',')
asset = line(1:p - 1)
do k = 1, size(row)
   q = index(line(p + 1:), ',')
   if (q == 0) then
      q = len_trim(line) + 1
   else
      q = p + q
   end if
   if (q - 1 < p + 1) then
      row(k) = nan()
   else
      read (line(p + 1:q - 1), *) row(k)
   end if
   p = q
end do
end subroutine read_row

subroutine cmp_dd_table(name, got, file)
character(len=*), intent(in) :: name, file
type(dd_episode_t), intent(in) :: got(:)
integer :: u, k, nrow
open (newunit=u, file='data/ref/'//file, status='old')
read (u, *) nrow
call check_true(name//' rows', nrow == size(got))
do k = 1, min(nrow, size(got))
   read (u, *) s1, s2, s3, x(1:7), rec
   call check_true(name//' start', got(k)%start == parse_date(s1))
   call check_true(name//' trough', got(k)%trough == parse_date(s2))
   call check_true(name//' end', got(k)%end == parse_date(s3))
   call check_close_arr(name//' values', [got(k)%max_dd, got(k)%days_dd, got(k)%days_to_trough, &
      got(k)%days_recovery, got(k)%peak, got(k)%bottom, got(k)%recovery], x(1:7))
   call check_true(name//' recovered', got(k)%is_recovered .eqv. (rec == 1))
end do
close (u)
end subroutine cmp_dd_table

end program test_perf_stats
