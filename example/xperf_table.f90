! Example: risk-adjusted performance table, drawdown episodes and EWM volatility of a price
! panel, the Fortran counterpart of qis.compute_ra_perf_table and friends.
! Run from the project root:  build/xperf_table.exe [prices.csv]
program xperf_table
use qis_kinds, only: dp
use qis_dates, only: date_str
use qis_timeseries, only: tseries, read_csv, print_table
use qis_returns, only: to_returns
use qis_perf_stats, only: perf_table_t, compute_ra_perf_table, perf_params, perf_stat_names, &
   dd_episode_t, compute_drawdowns_stats_table, PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0, &
   PS_SHARPE_ARITH, PS_SORTINO_RATIO, PS_MAX_DD, PS_SKEWNESS, PS_KURTOSIS, PS_CALMAR_RATIO
use qis_ewm, only: compute_ewm_vol
implicit none
type(tseries) :: prices, r
type(perf_table_t) :: t
type(dd_episode_t), allocatable :: eps(:)
real(dp), allocatable :: vol(:, :)
character(len=256) :: file
integer :: k
integer, parameter :: cols(*) = [PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0, PS_SHARPE_ARITH, &
   PS_SORTINO_RATIO, PS_CALMAR_RATIO, PS_MAX_DD, PS_SKEWNESS, PS_KURTOSIS]
file = 'data/prices.csv'
if (command_argument_count() > 0) call get_command_argument(1, file)
prices = read_csv(trim(file))
print "('prices: ',i0,' dates x ',i0,' assets, ',a,' to ',a)", size(prices%dates), &
   size(prices%names), date_str(prices%dates(1)), date_str(prices%dates(size(prices%dates)))
! monthly vol / Sharpe grid, daily drawdowns, monthly skewness (qis defaults with freq_vol='ME')
t = compute_ra_perf_table(prices, perf_params(freq_vol='ME'))
print "(/,a)", 'risk-adjusted performance table (freq_vol = ME)'
call print_table(t%values(:, cols), t%assets, perf_stat_names(cols), fmt='(f14.4)')
eps = compute_drawdowns_stats_table(prices%dates, prices%x(:, 1), max_num=5)
print "(/,a,a)", '5 worst drawdowns of ', trim(prices%names(1))
print "(3a12,3a10)", 'peak', 'trough', 'end', 'max_dd', 'days', 'recov'
do k = 1, size(eps)
   print "(3a12,f10.4,f10.0,l10)", date_str(eps(k)%start), date_str(eps(k)%trough), &
      date_str(eps(k)%end), eps(k)%max_dd, eps(k)%days_dd, eps(k)%is_recovered
end do
r = to_returns(prices, is_log_returns=.true.)
vol = compute_ewm_vol(r%x, span=30.0_dp, annualization_factor=252.0_dp)
print "(/,a)", 'latest annualised EWM vol (span 30)'
call print_table(vol(size(vol, 1):size(vol, 1), :), ['ewm vol'], prices%names)
end program xperf_table
