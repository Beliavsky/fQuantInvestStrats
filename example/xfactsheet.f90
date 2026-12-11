! Example: a mini factsheet of SVG charts for data/prices.csv (navs, drawdowns, EWM vols,
! perf-table bars, monthly returns heatmap of the first asset, beta scatter, histogram).
! Run from the project root: build/xfactsheet.exe ; output in the current folder.
program xfactsheet
use qis_kinds, only: dp, is_nan
use qis_timeseries, only: tseries, read_csv
use qis_returns, only: to_returns
use qis_ewm, only: compute_ewm_vol
use qis_perf_stats, only: perf_table_t, compute_ra_perf_table, perf_params, PS_PA_RETURN, &
   PS_VOL, PS_SHARPE_RF0, PS_MAX_DD
use qis_periodic_returns, only: compute_periodic_returns_table
use qis_plots
implicit none
type(tseries) :: p, r, m
type(perf_table_t) :: t
integer, allocatable :: years(:)
real(dp), allocatable :: table(:, :)
character(len=8), allocatable :: ylab(:)
logical, allocatable :: ok(:)
integer :: k
p = read_csv('data/prices.csv')
call plot_prices('fs_navs.svg', p%dates, p%x, p%names, 'Total return NAVs', 252.0_dp)
call plot_rolling_drawdowns('fs_drawdowns.svg', p%dates, p%x, p%names)
r = to_returns(p, is_log_returns=.true.)
call plot_time_series('fs_ewm_vol.svg', r%dates, 100*compute_ewm_vol(r%x, span=60.0_dp, &
   annualization_factor=252.0_dp), p%names, 'EWM volatility (span 60), %', fmt='(f0.0)')
t = compute_ra_perf_table(p, perf_params(freq_vol='ME'))
call plot_bars('fs_perf.svg', transpose(t%values(:, [PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0, &
   PS_MAX_DD])), [character(len=12) :: 'P.a. return', 'Vol', 'Sharpe', 'Max DD'], t%assets, &
   'Risk-adjusted performance', fmt='(f0.2)')
ok = .not. is_nan(p%x(:, 1))
call compute_periodic_returns_table(pack(p%dates, ok), pack(p%x(:, 1), ok), years, table)
allocate (ylab(size(years)))
do k = 1, size(years)
   write (ylab(k), "(i4)") years(k)
end do
call plot_heatmap('fs_heatmap.svg', 100*table, ylab, [character(len=4) :: 'Jan', 'Feb', 'Mar', &
   'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec', 'YTD'], &
   trim(p%names(1))//' monthly returns, %', fmt='(f0.1)')
m = to_returns(p, freq='ME')
call plot_scatter('fs_scatter.svg', m%x(:, 1), m%x(:, 5), trim(p%names(1)), trim(p%names(5)), &
   'Monthly returns')
call plot_histogram('fs_hist.svg', r%x, p%names, title='Daily log returns')
print '(a)', 'wrote fs_navs.svg fs_drawdowns.svg fs_ewm_vol.svg fs_perf.svg fs_heatmap.svg fs_scatter.svg fs_hist.svg'
end program xfactsheet
