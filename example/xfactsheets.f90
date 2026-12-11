! Example: the qis factsheets (qis/portfolio/reports) for data/prices.csv as multi-page HTML
! (inline SVG charts, printable page by page) and direct PDF files:
!   multi-asset factsheet with SPY as benchmark, strategy factsheet of a quarterly rebalanced
!   portfolio, strategy vs benchmark-portfolio factsheet, multi-portfolio factsheet with the
!   WEEKLY / long-period FactsheetConfig preset, and the PyBloqs-style block report.
! Run from the project root: build/xfactsheets.exe ; output in the current folder.
program xfactsheets
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_backtester, only: portfolio_data_t, backtest_model_portfolio
use qis_factsheets
implicit none
type(tseries) :: prices, spy
type(portfolio_data_t) :: pa, pb, pc
prices = read_csv('data/prices.csv')
spy = ts_new(prices%dates, prices%x(:, 1:1), prices%names(1:1))
pa = backtest_model_portfolio(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], &
   rebalancing_freq='QE', ticker='Portfolio')
pb = backtest_model_portfolio(prices%dates, prices%x, [0.5_dp, 0.3_dp, 0.2_dp, 0.0_dp, 0.0_dp], &
   rebalancing_freq='ME', ticker='Benchmark60/40')
pc = backtest_model_portfolio(prices%dates, prices%x, [0.2_dp, 0.2_dp, 0.2_dp, 0.2_dp, 0.2_dp], &
   rebalancing_freq='W-FRI', ticker='EqualWeight')

call generate_multi_asset_factsheet(prices, 'multi_asset_factsheet.html', benchmark='SPY')
call generate_multi_asset_factsheet(prices, 'multi_asset_factsheet.pdf', benchmark='SPY')
call generate_strategy_factsheet(pa, spy, 'strategy_factsheet.html', instrument_names=prices%names)
call generate_strategy_factsheet(pa, spy, 'strategy_factsheet.pdf', instrument_names=prices%names)
call generate_strategy_benchmark_factsheet([pa, pb], spy, 'strategy_benchmark_factsheet.pdf', &
   backtest_name='Portfolio vs Benchmark60/40')
call generate_multi_portfolio_factsheet([pa, pb, pc], spy, 'multi_portfolio_factsheet.html', &
   backtest_name='Three portfolios', config=make_factsheet_config(RF_WEEKLY, .true.))
call generate_multi_portfolio_factsheet_pybloqs([pa, pb, pc], spy, 'multi_portfolio_pybloqs.html', &
   backtest_name='Three portfolios')
print '(a)', 'wrote multi_asset_factsheet.html/.pdf, strategy_factsheet.html/.pdf, '// &
   'strategy_benchmark_factsheet.pdf, multi_portfolio_factsheet.html, multi_portfolio_pybloqs.html'
end program xfactsheets
