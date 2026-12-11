! builds the factsheets of qis_factsheets (qis/portfolio/reports) from data/prices.csv (and
! data/rates.csv as the rates_data of PerfParams) and checks
!  1. the tables printed on the pages against the tables of the real qis factsheets
!     (python/ref_factsheets.py records every plot_df_table / plot_heatmap / Axes.table call, the
!     legends of the chart panels, the multi-strategy inference overview and the coverage-audit
!     text of the Python generators run on the same data: data/ref/factsheets_tables.txt)
!  2. that the HTML and PDF files are complete (page count, closing tags / %%EOF, the table values)
! The files are left in factsheets_out/ for inspection.
program test_factsheets
use qis_kinds, only: dp
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_backtester, only: portfolio_data_t, backtest_model_portfolio, backtest_model_portfolio_dated
use qis_df_to_weights, only: generate_static_weights_schedule
use qis_holdings_alpha, only: holdings_alpha_coverage_t, holdings_alpha_coverage_new
use qis_performance_inference, only: multi_performance_inference_t, compute_multi_performance_inference
use qis_corr_cov_matrix, only: estimate_rolling_ewma_covar
use qis_portfolio_analytics, only: mpd_compute_tracking_error_implied_by_covar
use qis_signal_data, only: strategy_signal_data_t
use qis_plots_ext, only: fmt_py
use qis_report_html
use qis_factsheets
use test_utils
implicit none
character(len=*), parameter :: ref = 'data/ref/factsheets_tables.txt', out = 'factsheets_out'
character(len=16), parameter :: GROUPS(5) = [character(len=16) :: 'Equities', 'Bonds', 'Commodities', &
   'Bonds', 'Equities']
character(len=16), parameter :: SUB_GROUPS(5) = [character(len=16) :: 'US equities', 'Treasuries', 'Gold', &
   'Credit', 'EM equities']
type(tseries) :: prices, spy, rts
type(portfolio_data_t) :: pa, pb, pc, pg
type(report_t) :: r
type(factsheet_config_t) :: cfg, cfg_rates
logical :: found
integer :: k

inquire (file=out//'/.', exist=found)
if (.not. found) call execute_command_line('mkdir '//out, wait=.true., exitstat=k)
prices = read_csv('data/prices.csv')
rts = read_csv('data/rates.csv')
spy = ts_new(prices%dates, prices%x(:, 1:1), prices%names(1:1))
cfg_rates = make_factsheet_config(RF_WEEKLY, .true., rts%dates, rts%x(:, 1))
call check_true('config with rates: PERF_COLUMNS and excess Sharpe labels', cfg_rates%add_rates_data .and. &
   size(cfg_rates%perf_columns) == 13 .and. size(cfg_rates%perf_stats_labels) == 4)

! ---- multi-asset factsheet (Python defaults, SPY benchmark)
call generate_multi_asset_factsheet(prices, benchmark='SPY', factsheet_name='Multi-asset report', report=r)
call check_true('multi-asset: one page', r%npages == 1)
call check_true('multi-asset: 16 panels', r%pages(1)%n == 16)
call compare_table(r, 'RA performance table for W-WED', 'multi_asset', 1)
call compare_table(r, 'YE Returns', 'multi_asset', 2)
call compare_table(r, 'Correlation of W-WED-freq returns: 02Jan2015', 'multi_asset', 3)
call compare_table(r, 'Correlation of W-WED-freq returns: 01Jan2024', 'multi_asset', 4)
call write_report(r, out//'/multi_asset_factsheet.html')
call write_report(r, out//'/multi_asset_factsheet.pdf')
call check_html(out//'/multi_asset_factsheet.html', r)
call check_pdf(out//'/multi_asset_factsheet.pdf', r%npages)

! ---- multi-asset factsheet with rates_data (weekly long-period preset, excess-return columns)
call generate_multi_asset_factsheet(prices, benchmark='SPY', factsheet_name='Multi-asset report', &
   config=cfg_rates, report=r)
call compare_table(r, 'RA performance table for W-WED', 'multi_asset_rates', 1)
call compare_table(r, 'YE Returns', 'multi_asset_rates', 2)
call compare_table(r, 'Correlation of W-WED-freq returns: 02Jan2015', 'multi_asset_rates', 3)
call compare_legends(r, 'multi_asset_rates')
call write_report(r, out//'/multi_asset_rates.pdf')
call check_pdf(out//'/multi_asset_rates.pdf', r%npages)

! ---- strategy factsheet: quarterly rebalanced 30/30/20/10/10 portfolio against SPY
pa = backtest_model_portfolio(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], &
   rebalancing_freq='QE', ticker='Portfolio')
call generate_strategy_factsheet(pa, spy, instrument_names=prices%names, report=r)
call check_true('strategy: three pages (summary, inference, drawdowns)', r%npages == 3)
call compare_table(r, 'RA performance table  for W-WED-freq returns with beta to SPY: 02Jan2015', 'strategy', 1)
call compare_table(r, 'RA performance table  for W-WED-freq returns with beta to SPY: 31Dec2020', 'strategy', 2)
call compare_table(r, 'YE-returns', 'strategy', 4)
call write_report(r, out//'/strategy_factsheet.html')
call write_report(r, out//'/strategy_factsheet.pdf')
call check_html(out//'/strategy_factsheet.html', r)
call check_pdf(out//'/strategy_factsheet.pdf', r%npages)

! ---- strategy factsheet with rates_data: excess Sharpe columns and labels, inference on cash rates
call generate_strategy_factsheet(pa, spy, instrument_names=prices%names, config=cfg_rates, &
   add_drawdown_analysis_sheet=.false., report=r)
call check_true('strategy rates: summary and inference pages', r%npages == 2)
call compare_table(r, 'RA performance table  for W-WED-freq returns with beta to SPY: 02Jan2015', &
   'strategy_rates', 1)
call compare_table(r, 'RA performance table  for W-WED-freq returns with beta to SPY: 31Dec2020', &
   'strategy_rates', 2)
call compare_table(r, 'YE-returns', 'strategy_rates', 4)
call compare_page_table(r, 2, 1, 'strategy_rates.mpl', 1)
call compare_page_table(r, 2, 2, 'strategy_rates.mpl', 2)
call compare_legends(r, 'strategy_rates')
call write_report(r, out//'/strategy_rates.html')
call write_report(r, out//'/strategy_rates.pdf')
call check_html(out//'/strategy_rates.html', r)
call check_pdf(out//'/strategy_rates.pdf', r%npages)

! ---- grouped strategy factsheet with every optional sheet and an EEM -> SPY coverage proxy
!      (static weights schedule: dated input weights, as the vol-adjusted turnover needs)
block
   integer, allocatable :: wd(:)
   real(dp), allocatable :: ww(:, :)
   type(holdings_alpha_coverage_t) :: cov
   call generate_static_weights_schedule(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], wd, ww, &
      rebalancing_freq='QE')
   pg = backtest_model_portfolio_dated(prices%dates, prices%x, wd, ww, ticker='Portfolio')
   cov = holdings_alpha_coverage_new(5, proxy_map=[0, 0, 0, 0, 1], proxy_prices=spy)
   call generate_strategy_factsheet(pg, spy, instrument_names=prices%names, group_data=GROUPS, is_grouped=.true., &
      add_current_position_var_risk_sheet=.true., add_grouped_weights_sheet=.true., &
      add_performance_risk_attribution_sheet=.true., add_grouped_exposures=.true., add_grouped_cum_pnl=.true., &
      add_instrument_history_report=.true., add_drawdown_analysis_sheet=.false., alpha_coverage=cov, &
      ytd_start_date=parse_date('2023-12-31'), ytd_end_date=parse_date('2024-12-31'), report=r)
   call compare_table(r, 'RA performance table with portfolio groups', 'strategy_grouped', 1)
   call compare_table(r, 'YE-returns by groups', 'strategy_grouped', 3)
   call compare_table(r, 'Risk-Adjusted Performance', 'strategy_grouped', 4)
   call compare_page_table(r, 2, 1, 'strategy_grouped.mpl', 1)
   call compare_page_table(r, 2, 2, 'strategy_grouped.mpl', 2)
   call compare_text_lines(r, 'Holdings alpha coverage audit', 'strategy_grouped.text', 1)
   call compare_legends(r, 'strategy_grouped')
   call write_report(r, out//'/strategy_grouped.html')
   call write_report(r, out//'/strategy_grouped.pdf')
   call check_html(out//'/strategy_grouped.html', r)
   call check_pdf(out//'/strategy_grouped.pdf', r%npages)
end block

! ---- strategy factsheet with a StrategySignalData (data/ref/signal_data.csv: the panels of the
!      trend / carry strategy of ref_factsheets.py, columns '<panel>:<ticker>' in the panel order
!      of the dataclass): the current-signal and weight-change sheets, then the same without
!      ra_carry with a STIR group, a weight report period, a 10-period lag and other y limits
block
   type(tseries) :: sd, sprices, sspy
   type(strategy_signal_data_t) :: ssd, ssd2
   type(portfolio_data_t) :: sp
   integer :: i0
   character(len=16), parameter :: SIG_GROUPS(5) = [character(len=16) :: 'Equities', 'Bonds', 'Commodities', &
      'Credit', 'Equities']
   character(len=16), parameter :: STIR_GROUPS(5) = [character(len=16) :: 'Equities', 'STIR', 'Commodities', &
      'STIR', 'Equities']
   sd = read_csv('data/ref/signal_data.csv')
   call check_true('signal data: 45 columns', size(sd%x, 2) == 45)
   ssd%dates = sd%dates
   ssd%log_returns = sd%x(:, 1:5)
   ssd%ra_carry = sd%x(:, 6:10)
   ssd%momentum = sd%x(:, 11:15)
   ssd%signal = sd%x(:, 16:20)
   ssd%instrument_vols = sd%x(:, 21:25)
   ssd%instrument_target_vols = sd%x(:, 26:30)
   ssd%instrument_target_signal_vol_weights = sd%x(:, 31:35)
   ssd%instrument_portfolio_leverages = sd%x(:, 36:40)
   ssd%weights = sd%x(:, 41:45)
   i0 = findloc(prices%dates, sd%dates(1), dim=1)
   sprices = ts_new(prices%dates(i0:), prices%x(i0:, :), prices%names)
   sspy = ts_new(sprices%dates, sprices%x(:, 1:1), sprices%names(1:1))
   sp = backtest_model_portfolio_dated(sprices%dates, sprices%x, ssd%dates, ssd%weights, ticker='TrendCarry')
   call generate_strategy_factsheet(sp, sspy, instrument_names=prices%names, signal_data=ssd, &
      signal_group_data=SIG_GROUPS, add_current_signal_report=.true., add_weight_change_report=.true., &
      add_performance_inference_sheet=.false., add_drawdown_analysis_sheet=.false., report=r)
   call check_true('strategy signal: summary, signal and weight change pages', r%npages == 3)
   call compare_page_table(r, 1, 1, 'strategy_signal', 1)
   call compare_page_table(r, 1, 2, 'strategy_signal', 2)
   call compare_table(r, 'YE-returns', 'strategy_signal', 4)
   call compare_signal_pages(r, 'strategy_signal')
   call compare_legends(r, 'strategy_signal')
   call write_report(r, out//'/strategy_signal.html')
   call write_report(r, out//'/strategy_signal.pdf')
   call check_html(out//'/strategy_signal.html', r)
   call check_pdf(out//'/strategy_signal.pdf', r%npages)
   ! without ra_carry
   ssd2%dates = ssd%dates
   ssd2%log_returns = ssd%log_returns
   ssd2%momentum = ssd%momentum
   ssd2%signal = ssd%signal
   ssd2%instrument_vols = ssd%instrument_vols
   ssd2%instrument_target_vols = ssd%instrument_target_vols
   ssd2%instrument_target_signal_vol_weights = ssd%instrument_target_signal_vol_weights
   ssd2%instrument_portfolio_leverages = ssd%instrument_portfolio_leverages
   ssd2%weights = ssd%weights
   sp%ticker = 'TrendNoCarry'
   call generate_strategy_factsheet(sp, sspy, instrument_names=prices%names, signal_data=ssd2, &
      signal_group_data=STIR_GROUPS, signal_group_order=[character(len=16) :: 'STIR', 'Equities', 'Commodities'], &
      add_current_signal_report=.true., add_weight_change_report=.true., &
      weight_report_start_date=parse_date('2023-06-30'), weight_report_end_date=parse_date('2024-11-29'), &
      weights_change_lag=10, y_limits_signal=[-0.5_dp, 0.75_dp], add_performance_inference_sheet=.false., &
      add_drawdown_analysis_sheet=.false., report=r)
   call compare_signal_pages(r, 'strategy_signal_stir')
   call compare_legends(r, 'strategy_signal_stir')
   call write_report(r, out//'/strategy_signal_stir.pdf')
   call check_pdf(out//'/strategy_signal_stir.pdf', r%npages)
end block

! ---- strategy vs benchmark portfolio, tracking error report, multi-portfolio factsheets
pb = backtest_model_portfolio(prices%dates, prices%x, [0.5_dp, 0.3_dp, 0.2_dp, 0.0_dp, 0.0_dp], &
   rebalancing_freq='ME', ticker='Benchmark60/40')
pc = backtest_model_portfolio(prices%dates, prices%x, [0.2_dp, 0.2_dp, 0.2_dp, 0.2_dp, 0.2_dp], &
   rebalancing_freq='W-FRI', ticker='EqualWeight')
call generate_strategy_benchmark_factsheet([pa, pb], spy, out//'/strategy_benchmark_factsheet.html', &
   backtest_name='Portfolio vs Benchmark60/40', report=r)
call check_true('strategy benchmark: summary, inference and Brinson pages', r%npages == 3)
call check_html(out//'/strategy_benchmark_factsheet.html', r)
call write_report(r, out//'/strategy_benchmark_factsheet.pdf')
call check_pdf(out//'/strategy_benchmark_factsheet.pdf', r%npages)

! strategy vs benchmark with rates, groups (group navs in the RA tables, Brinson by asset class)
! and the optional sheets, over the time period of the prices (as the Python reference call)
call generate_strategy_benchmark_factsheet([pa, pb], spy, out//'/strategy_benchmark_grouped.html', &
   backtest_name='Portfolio vs Benchmark60/40', config=cfg_rates, group_data=GROUPS, &
   brinson_group_data=GROUPS, add_tracking_error_table=.true., add_exposures_pnl_attribution=.true., &
   add_joint_instrument_history_report=.true., instrument_names=prices%names, start_date=prices%dates(1), &
   end_date=prices%dates(size(prices%dates)), report=r)
call compare_table(r, 'RA performance table for W-WED-freq returns with beta to SPY: 02Jan2015', &
   'strategy_benchmark', 1)
call compare_table(r, 'RA performance table for W-WED-freq returns with beta to SPY: 31Dec2020', &
   'strategy_benchmark', 2)
call compare_page_table(r, 1, 3, 'strategy_benchmark', 3)
call compare_page_table(r, 2, 1, 'strategy_benchmark.mpl', 1)
call compare_page_table(r, 2, 2, 'strategy_benchmark.mpl', 2)
call compare_page_table(r, 3, 1, 'strategy_benchmark.mpl', 3)
call compare_page_table(r, 4, 1, 'strategy_benchmark', 4)
call compare_table(r, 'Risk-Adjusted Performance', 'strategy_benchmark', 5)
call compare_legends(r, 'strategy_benchmark')
call check_html(out//'/strategy_benchmark_grouped.html', r)
call write_report(r, out//'/strategy_benchmark_grouped.pdf')
call check_pdf(out//'/strategy_benchmark_grouped.pdf', r%npages)

call generate_strategy_benchmark_tre_factsheet([pa, pb], spy, out//'/strategy_benchmark_tre_factsheet.html', &
   ac_partition=reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
   0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp], [5, 3]), &
   ac_names=[character(len=16) :: 'Equities', 'Bonds', 'Commodities'], report=r)
call check_true('tre report: six landscape pages', r%npages == 6 .and. r%pages(1)%w > r%pages(1)%h)
call check_html(out//'/strategy_benchmark_tre_factsheet.html', r)

! ---- tracking-error report with the 52-week EWMA covariance sampled quarterly (covar_dict)
block
   integer, allocatable :: cd(:)
   real(dp), allocatable :: cvk(:, :, :), cv(:, :, :), te(:)
   integer :: i
   call estimate_rolling_ewma_covar(prices, cd, cvk, returns_freq='W-WED', rebalancing_freq='QE', span=52.0_dp)
   allocate (cv(size(cvk, 2), size(cvk, 3), size(cd)))
   do i = 1, size(cd)
      cv(:, :, i) = cvk(i, :, :)
   end do
   call generate_strategy_benchmark_tre_factsheet([pa, pb], spy, out//'/tre_covar.html', ac_group_data=GROUPS, &
      sub_ac_group_data=SUB_GROUPS, turnover_groups=GROUPS, covar_dates=cd, covar=cv, report=r)
   call compare_table(r, 'RA performance table for W-WED', 'tre', 1)
   call compare_legends(r, 'tre')
   call compare_page_table(r, 8, 1, 'tre.mpl', 1)
   call compare_page_table(r, 12, 1, 'tre.mpl', 2)
   call check_html(out//'/tre_covar.html', r)
   call write_report(r, out//'/tre_covar.pdf')
   call check_pdf(out//'/tre_covar.pdf', r%npages)
   ! the ex-ante tracking error at the dates sampled by the reference
   te = mpd_compute_tracking_error_implied_by_covar(cd, cv, pa%dates, pa%weights, pb%dates, pb%weights)
   call compare_df_series('tre.df', 1, 'Ex-ante TRE', cd, te)
end block

cfg = make_factsheet_config(RF_DAILY, .true.)
call check_true('config daily long: 260 / 780 / QE', cfg%vol_rolling_window == 260 .and. &
   cfg%factor_beta_span == 780 .and. cfg%freq_regime == 'QE' .and. cfg%heatmap_freq == 'YE')
cfg = make_factsheet_config(RF_WEEKLY, .false.)
call check_true('config weekly short: 52 / 52 / ME', cfg%sharpe_rolling_window == 52 .and. &
   cfg%factor_beta_span == 52 .and. cfg%freq_regime == 'ME' .and. trim(cfg%freq) == 'W-WED')
cfg = make_factsheet_config(RF_MONTHLY, .true.)
call check_true('config monthly long: 36 / 36 / 12', cfg%vol_rolling_window == 36 .and. &
   cfg%factor_beta_span == 36 .and. cfg%turnover_rolling_period == 12)

! ---- multi-portfolio factsheet with rates: page one and the multi-strategy inference overview
call generate_multi_portfolio_factsheet([pa, pb, pc], spy, out//'/multi_portfolio_factsheet.html', &
   backtest_name='Three portfolios', config=cfg_rates, report=r)
call check_true('multi-portfolio: summary + inference overview', r%npages == 2)
call compare_table(r, 'RA performance table for W-WED', 'multi_portfolio', 1)
call compare_table(r, 'YE returns', 'multi_portfolio', 2)
call compare_table(r, 'Correlation of W-WED-freq returns', 'multi_portfolio', 3)
call compare_legends(r, 'multi_portfolio')
block
   type(multi_performance_inference_t) :: res
   type(table_t) :: s
   call compute_multi_performance_inference([pa, pb, pc], spy, res, freq='W-WED', rate_dates=rts%dates, &
      rates=rts%x(:, 1), freq_beta='W-WED', factor_beta_span=156, include_paths=.false.)
   s = multi_inference_summary_table(res, [character(len=64) :: pa%ticker, pb%ticker, pc%ticker])
   call compare_table_obj(s, 'multi_portfolio.summary', 1, 'multi-strategy inference overview')
end block
call check_html(out//'/multi_portfolio_factsheet.html', r)
call write_report(r, out//'/multi_portfolio_factsheet.pdf')
call check_pdf(out//'/multi_portfolio_factsheet.pdf', r%npages)

! ---- grouped multi-portfolio factsheet: group pages, pairwise inference and coverage audits
block
   type(holdings_alpha_coverage_t) :: cov
   type(multi_performance_inference_t) :: res
   type(table_t) :: s
   integer :: n
   cov = holdings_alpha_coverage_new(5, proxy_map=[0, 0, 0, 0, 1], proxy_prices=spy)
   call generate_multi_portfolio_factsheet([pa, pb, pc], spy, out//'/multi_portfolio_grouped.html', &
      backtest_name='Three portfolios', group_data=GROUPS, add_group_exposures_and_pnl=.true., &
      add_pairwise_inference_sheets=.true., alpha_coverage=cov, instrument_names=prices%names, report=r)
   call compare_legends(r, 'multi_portfolio_grouped')
   call compute_multi_performance_inference([pa, pb, pc], spy, res, freq='W-WED', freq_beta='B', &
      factor_beta_span=260, alpha_coverage=cov, include_paths=.false.)
   s = multi_inference_summary_table(res, [character(len=64) :: pa%ticker, pb%ticker, pc%ticker])
   call compare_table_obj(s, 'multi_portfolio_grouped.summary', 1, 'grouped multi-strategy inference overview')
   call compare_page_table(r, 3, 1, 'multi_portfolio_grouped.mpl', 1)
   call compare_page_table(r, 3, 2, 'multi_portfolio_grouped.mpl', 2)
   call compare_page_table(r, 4, 1, 'multi_portfolio_grouped.mpl', 3)
   call compare_page_table(r, 4, 2, 'multi_portfolio_grouped.mpl', 4)
   do n = 1, 3
      call compare_text_lines(r, 'Holdings alpha coverage audit', 'multi_portfolio_grouped.text', n, n)
   end do
   call check_html(out//'/multi_portfolio_grouped.html', r)
   call write_report(r, out//'/multi_portfolio_grouped.pdf')
   call check_pdf(out//'/multi_portfolio_grouped.pdf', r%npages)
end block

call generate_multi_portfolio_factsheet_pybloqs([pa, pb, pc], spy, out//'/multi_portfolio_pybloqs.html', &
   backtest_name='Three portfolios', report=r)
call check_true('pybloqs: at least one page', r%npages >= 1)
call check_html(out//'/multi_portfolio_pybloqs.html', r)

! ---- PyBloqs parameter-sensitivity scatter: tickers '<group> gamma=<value>'
block
   type(portfolio_data_t) :: sens(6)
   real(dp), parameter :: eq(5) = [0.6_dp, 0.2_dp, 0.1_dp, 0.1_dp, 0.0_dp], bd(5) = [0.2_dp, 0.5_dp, 0.1_dp, &
      0.2_dp, 0.0_dp], ew(5) = 0.2_dp, gam(3) = [0.25_dp, 0.5_dp, 1.0_dp]
   character(len=8), parameter :: gl(3) = ['0.25', '0.5 ', '1.0 ']
   integer :: g
   do g = 1, 3
      sens(g) = backtest_model_portfolio(prices%dates, prices%x, eq*gam(g) + (1.0_dp - gam(g))*ew, &
         rebalancing_freq='QE', ticker='Eq gamma='//trim(gl(g)))
      sens(3 + g) = backtest_model_portfolio(prices%dates, prices%x, bd*gam(g) + (1.0_dp - gam(g))*ew, &
         rebalancing_freq='QE', ticker='Bd gamma='//trim(gl(g)))
   end do
   call generate_multi_portfolio_factsheet_pybloqs(sens, spy, out//'/pybloqs_sensitivity.html', &
      backtest_name='Sensitivity', param_name='gamma', rate_dates=rts%dates, rates=rts%x(:, 1), report=r)
   call compare_legends(r, 'pybloqs')
   call check_html(out//'/pybloqs_sensitivity.html', r)
end block

k = 0
call report('test_factsheets')

contains

subroutine compare_table(r, title_prefix, name, idx)
! the table of report r whose title starts with title_prefix against record (name, idx)
type(report_t), intent(in) :: r
character(len=*), intent(in) :: title_prefix, name
integer, intent(in) :: idx
integer :: ip, kp
do ip = 1, r%npages
   do kp = 1, r%pages(ip)%n
      associate (q => r%pages(ip)%panels(kp))
         if (q%kind /= PANEL_TABLE) cycle
         if (index(q%table%title, title_prefix) /= 1) cycle
         call compare_table_obj(q%table, name, idx, name//' '//title_prefix)
         return
      end associate
   end do
end do
call check_true(name//' '//title_prefix//': table found', .false.)
end subroutine compare_table

subroutine compare_page_table(r, page, nth, name, idx)
! the nth table panel of a page against record (name, idx)
type(report_t), intent(in) :: r
integer, intent(in) :: page, nth, idx
character(len=*), intent(in) :: name
integer :: kp, m
character(len=16) :: buf
write (buf, '(i0,a,i0)') page, '/', nth
m = 0
if (page <= r%npages) then
   do kp = 1, r%pages(page)%n
      if (r%pages(page)%panels(kp)%kind /= PANEL_TABLE) cycle
      m = m + 1
      if (m == nth) then
         call compare_table_obj(r%pages(page)%panels(kp)%table, name, idx, name//' table '//trim(buf))
         return
      end if
   end do
end if
call check_true(name//' table '//trim(buf)//': found', .false.)
end subroutine compare_page_table

subroutine compare_table_obj(t, name, idx, label)
! header, shape and every cell of table t against record (name, idx)
type(table_t), intent(in) :: t
character(len=*), intent(in) :: name, label
integer, intent(in) :: idx
character(len=CELL_LEN), allocatable :: header(:), cells(:, :)
character(len=512) :: rtitle
integer :: i, j, nbad
call read_ref(name, idx, rtitle, header, cells)
if (size(header) == 0) then
   call check_true(label//': reference record found', .false.)
   return
end if
call check_true(label//': title', len_trim(rtitle) == 0 .or. trim(t%title) == trim(rtitle))
if (trim(t%title) /= trim(rtitle) .and. len_trim(rtitle) > 0) &
   print '(a)', '   fortran: '//trim(t%title)//' | python: '//trim(rtitle)
call check_true(label//': shape', size(t%cells, 1) == size(cells, 1) .and. size(t%cells, 2) == size(cells, 2))
if (size(t%cells, 1) /= size(cells, 1) .or. size(t%cells, 2) /= size(cells, 2)) then
   print '(a,4i4)', '   shape fortran / python: ', size(t%cells, 1), size(t%cells, 2), size(cells, 1), size(cells, 2)
   return
end if
nbad = 0
do j = 1, size(header)
   if (trim(adjustl(t%header(j))) /= trim(adjustl(header(j)))) then
      nbad = nbad + 1
      print '(a)', '   header '//trim(t%header(j))//' vs '//trim(header(j))
   end if
end do
do i = 1, size(cells, 1)
   do j = 1, size(cells, 2)
      if (unsigned_zero(t%cells(i, j)) /= unsigned_zero(cells(i, j))) then
         nbad = nbad + 1
         print '(a,2i3,a)', '   cell', i, j, ': '//trim(t%cells(i, j))//' vs '//trim(cells(i, j))
      end if
   end do
end do
call check_true(label//': cells equal the qis factsheet', nbad == 0)
end subroutine compare_table_obj

function unsigned_zero(c) result(t)
! a formatted zero keeps the sign of its rounding noise ('-0.0%' in Python for -1e-17): both
! signs compare equal
character(len=*), intent(in) :: c
character(len=:), allocatable :: t
t = trim(adjustl(c))
if (len(t) > 1) then
   if (t(1:1) == '-' .and. verify(t(2:), '0.%') == 0) t = t(2:)
end if
end function unsigned_zero

subroutine compare_df_series(name, idx, column, dates, x)
! the rows of record (name, idx) for column against the series x on dates (rel. 1e-8)
character(len=*), intent(in) :: name, column
integer, intent(in) :: idx, dates(:)
real(dp), intent(in) :: x(:)
character(len=CELL_LEN), allocatable :: header(:), cells(:, :)
character(len=512) :: rtitle
integer :: i, k, n, nbad
real(dp) :: v
call read_ref(name, idx, rtitle, header, cells)
n = 0
nbad = 0
do i = 1, size(cells, 1)
   if (trim(cells(i, 1)) /= column) cycle
   n = n + 1
   read (cells(i, 3), *) v
   k = findloc(dates, parse_date(trim(cells(i, 2))), dim=1)
   if (k == 0) then
      nbad = nbad + 1
      print '(a)', '   date not found: '//trim(cells(i, 2))
   else if (abs(x(k) - v) > 1.0e-8_dp*max(1.0_dp, abs(v))) then
      nbad = nbad + 1
      print '(a,2es16.8)', '   '//trim(cells(i, 2))//': ', x(k), v
   end if
end do
call check_true(name//' '//column//': values equal the qis report frame', n > 0 .and. nbad == 0)
end subroutine compare_df_series

subroutine compare_text_lines(r, page_prefix, name, idx, nth)
! the text block of the nth (default 1st) page whose title starts with page_prefix against the
! lines of record (name, idx); the first text panel with more than two lines is the audit text
type(report_t), intent(in) :: r
character(len=*), intent(in) :: page_prefix, name
integer, intent(in) :: idx
integer, intent(in), optional :: nth
integer :: m, want
character(len=CELL_LEN), allocatable :: header(:), cells(:, :)
character(len=512) :: rtitle
character(len=4096) :: txt
integer :: ip, kp, i, k, p, nbad
call read_ref(name, idx, rtitle, header, cells)
want = 1; if (present(nth)) want = nth
m = 0
do ip = 1, r%npages
   if (index(r%pages(ip)%title, page_prefix) /= 1) cycle
   m = m + 1
   if (m /= want) cycle
   do kp = 1, r%pages(ip)%n
      if (r%pages(ip)%panels(kp)%kind /= PANEL_TEXT) cycle
      txt = r%pages(ip)%panels(kp)%text
      if (count([(txt(i:i) == achar(10), i = 1, len_trim(txt))]) < 2) cycle
      nbad = 0
      p = 1
      do i = 1, size(cells, 1)
         k = index(txt(p:), achar(10))
         if (k == 0) k = len_trim(txt(p:)) + 1
         if (trim(txt(p:p + k - 2)) /= trim(cells(i, 1))) then
            nbad = nbad + 1
            print '(a)', '   line: '//trim(txt(p:p + k - 2))//' | python: '//trim(cells(i, 1))
         end if
         p = p + k
      end do
      call check_true(name//': coverage audit lines equal the qis page', nbad == 0 .and. size(cells, 1) > 0)
      return
   end do
end do
call check_true(name//': coverage audit page found', .false.)
end subroutine compare_text_lines

subroutine compare_legends(r, name)
! every legend record '<name>.legend' against the chart panel of report r with the same title
! (panels matched in page order; a record without a matching chart is reported, not failed)
type(report_t), intent(in) :: r
character(len=*), intent(in) :: name
character(len=CELL_LEN), allocatable :: header(:), cells(:, :)
character(len=512) :: rtitle
logical, allocatable :: used(:, :)
integer :: idx, ip, kp, i, nbad, nmatch, nmiss, maxp
logical :: hit
maxp = 1
do ip = 1, r%npages
   maxp = max(maxp, r%pages(ip)%n)
end do
allocate (used(r%npages, maxp))
used = .false.
nmatch = 0
nmiss = 0
idx = 0
do
   idx = idx + 1
   call read_ref(name//'.legend', idx, rtitle, header, cells)
   if (size(header) == 0) exit
   hit = .false.
   do ip = 1, r%npages
      do kp = 1, r%pages(ip)%n
         if (used(ip, kp)) cycle
         associate (q => r%pages(ip)%panels(kp))
            if (q%kind /= PANEL_CHART) cycle
            if (trim(q%canvas%title) /= trim(rtitle)) cycle
            if (.not. allocated(q%canvas%legend)) cycle
            hit = .true.
            used(ip, kp) = .true.
            nbad = 0
            if (size(q%canvas%legend) /= size(cells, 1)) then
               nbad = 1
               print '(a,2i4)', '   legend count fortran / python: ', size(q%canvas%legend), size(cells, 1)
            else
               do i = 1, size(cells, 1)
                  if (trim(q%canvas%legend(i)) /= trim(cells(i, 1))) then
                     nbad = nbad + 1
                     print '(a)', '   legend: '//trim(q%canvas%legend(i))//' vs '//trim(cells(i, 1))
                  end if
               end do
            end if
            call check_true(name//' legend '//trim(rtitle), nbad == 0)
            nmatch = nmatch + 1
         end associate
         if (hit) exit
      end do
      if (hit) exit
   end do
   if (.not. hit) then
      nmiss = nmiss + 1
      print '(a)', '   (no chart for legend: '//trim(rtitle)//')'
   end if
end do
print '(a,i0,a,i0,a)', '   '//name//': ', nmatch, ' legends compared, ', nmiss, ' without a chart'
call check_true(name//': legends compared', nmatch > 0)
end subroutine compare_legends

subroutine read_ref(name, idx, title, header, cells)
! record (name, idx) of data/ref/factsheets_tables.txt
character(len=*), intent(in) :: name
integer, intent(in) :: idx
character(len=512), intent(out) :: title
character(len=CELL_LEN), allocatable, intent(out) :: header(:), cells(:, :)
character(len=4096) :: line
character(len=64) :: tag, nm, kind
integer :: iu, ios, k, nr, nc, i
open (newunit=iu, file=ref, status='old', action='read')
do
   read (iu, '(a)', iostat=ios) line
   if (ios /= 0) exit
   if (line(1:6) /= 'TABLE ') cycle
   read (line, *) tag, nm, k, kind, nr, nc
   if (trim(nm) /= name .or. k /= idx) cycle
   read (iu, '(a)') line
   title = unescape(trim(line(7:)))
   allocate (header(nc), cells(nr, nc))
   read (iu, '(a)') line
   call split_bar(trim(line(3:)), header)
   do i = 1, nr
      read (iu, '(a)') line
      call split_bar(line(3:len_trim(line)), cells(i, :))
   end do
   close (iu)
   return
end do
close (iu)
title = ''
allocate (header(0), cells(0, 0))
end subroutine read_ref

subroutine compare_signal_pages(r, name)
! the signal pages (titles = the suptitle records 2 and 3 of name) and their bar panels in page
! order against the records '<name>.bars' (title, categories, series, values to 1e-9 relative)
! and '<name>.barsfmt' (value format and the formatted values, cell for cell)
type(report_t), intent(in) :: r
character(len=*), intent(in) :: name
character(len=CELL_LEN), allocatable :: header(:), cells(:, :), fheader(:), fcells(:, :)
character(len=512) :: rtitle, ftitle
integer :: ip, kp, idx, i, j, nbad, s, npanels
real(dp) :: v, w
logical :: found
idx = 0
npanels = 0
do s = 2, 3
   call read_ref(name//'.suptitle', s, rtitle, header, cells)
   found = .false.
   do ip = 1, r%npages
      if (trim(r%pages(ip)%title) /= trim(rtitle)) cycle
      found = .true.
      do kp = 1, r%pages(ip)%n
         associate (c => r%pages(ip)%panels(kp)%canvas)
            if (r%pages(ip)%panels(kp)%kind /= PANEL_CHART) cycle
            if (.not. allocated(c%bar_data)) cycle
            idx = idx + 1
            call read_ref(name//'.bars', idx, rtitle, header, cells)
            call read_ref(name//'.barsfmt', idx, ftitle, fheader, fcells)
            if (size(header) == 0 .or. size(fheader) == 0) then
               call check_true(name//' bars: reference record found', .false.)
               cycle
            end if
            nbad = 0
            if (trim(c%title) /= trim(rtitle)) then
               nbad = nbad + 1
               print '(a)', '   title: '//trim(c%title)//' | python: '//trim(rtitle)
            end if
            if (size(c%bar_data, 1) /= size(cells, 1) .or. size(c%bar_data, 2) /= size(cells, 2) - 1) then
               print '(a,4i4)', '   bars shape fortran / python: ', shape(c%bar_data), size(cells, 1), size(cells, 2) - 1
               call check_true(name//' bars '//trim(rtitle)//': shape', .false.)
               cycle
            end if
            if (trim(c%bar_format) /= trim(fheader(1))) then
               nbad = nbad + 1
               print '(a)', '   format: '//trim(c%bar_format)//' | python: '//trim(fheader(1))
            end if
            do j = 1, size(c%bar_series)
               if (trim(c%bar_series(j)) /= trim(header(j + 1))) then
                  nbad = nbad + 1
                  print '(a)', '   series: '//trim(c%bar_series(j))//' | python: '//trim(header(j + 1))
               end if
            end do
            do i = 1, size(cells, 1)
               if (trim(c%bar_categories(i)) /= trim(cells(i, 1))) then
                  nbad = nbad + 1
                  print '(a)', '   category: '//trim(c%bar_categories(i))//' | python: '//trim(cells(i, 1))
               end if
               do j = 1, size(c%bar_data, 2)
                  w = c%bar_data(i, j)
                  if (trim(cells(i, j + 1)) == 'nan') then
                     if (w == w) nbad = nbad + 1
                  else
                     read (cells(i, j + 1), *) v
                     if (abs(w - v) > 1.0e-9_dp*abs(v) + 1.0e-14_dp) then
                        nbad = nbad + 1
                        print '(a,2i3,2es24.15)', '   value', i, j, w, v
                     end if
                  end if
                  if (w /= w) then
                     if (len_trim(fcells(i, j + 1)) > 0) nbad = nbad + 1
                  else if (unsigned_zero(fmt_py(w, c%bar_format)) /= unsigned_zero(fcells(i, j + 1))) then
                     nbad = nbad + 1
                     print '(a)', '   formatted: '//fmt_py(w, c%bar_format)//' | python: '//trim(fcells(i, j + 1))
                  end if
               end do
            end do
            call check_true(name//' bars '//trim(rtitle)//': frame equals the qis panel', nbad == 0)
            npanels = npanels + 1
         end associate
      end do
   end do
   call check_true(name//' signal page '//trim(rtitle)//': found', found)
end do
call read_ref(name//'.bars', idx + 1, rtitle, header, cells)
call check_true(name//': every bar panel compared', size(header) == 0 .and. npanels > 0)
print '(a,i0,a)', '   '//name//': ', npanels, ' bar panels compared'
end subroutine compare_signal_pages

subroutine split_bar(s, parts)
character(len=*), intent(in) :: s
character(len=CELL_LEN), intent(out) :: parts(:)
integer :: i, k, n
parts = ''
k = 1
n = 0
do i = 1, len(s) + 1
   if (i > len(s)) then
      n = n + 1
      if (n <= size(parts)) parts(n) = unescape(s(k:))
   else if (s(i:i) == '|') then
      n = n + 1
      if (n <= size(parts)) parts(n) = unescape(s(k:i - 1))
      k = i + 1
   end if
end do
end subroutine split_bar

function unescape(s) result(t)
! '\n' -> newline
character(len=*), intent(in) :: s
character(len=:), allocatable :: t
integer :: i
t = ''
i = 1
do while (i <= len(s))
   if (i < len(s)) then
      if (s(i:i + 1) == '\n') then
         t = t//achar(10)
         i = i + 2
         cycle
      end if
   end if
   t = t//s(i:i)
   i = i + 1
end do
end function unescape

subroutine check_html(file, r)
! complete document, one page div per report page, every table cell present
character(len=*), intent(in) :: file
type(report_t), intent(in) :: r
character(len=:), allocatable :: s
integer :: npg, ip, kp, i, j, nmiss
s = slurp(file)
call check_true(file//': html closed', index(s, '</html>') > 0 .and. index(s, '<!DOCTYPE html>') == 1)
npg = count_sub(s, '<div class="page')
call check_true(file//': pages', npg == r%npages)
call check_true(file//': svg charts', count_sub(s, '<svg ') == count_sub(s, '</svg>'))
nmiss = 0
do ip = 1, r%npages
   do kp = 1, r%pages(ip)%n
      associate (q => r%pages(ip)%panels(kp))
         if (q%kind /= PANEL_TABLE) cycle
         do i = 1, size(q%table%cells, 1)
            do j = 1, size(q%table%cells, 2)
               if (len_trim(q%table%cells(i, j)) == 0 .or. index(q%table%cells(i, j), achar(10)) > 0) cycle
               if (index(q%table%cells(i, j), '&') > 0 .or. index(q%table%cells(i, j), '<') > 0) cycle
               if (index(s, '>'//trim(q%table%cells(i, j))//'</td>') == 0) nmiss = nmiss + 1
            end do
         end do
      end associate
   end do
end do
call check_true(file//': table cells in the html', nmiss == 0)
end subroutine check_html

subroutine check_pdf(file, npages)
! header, trailer, page count of the page tree
character(len=*), intent(in) :: file
integer, intent(in) :: npages
character(len=:), allocatable :: s
character(len=16) :: buf
s = slurp(file)
write (buf, '(i0)') npages
call check_true(file//': pdf header', index(s, '%PDF-1.4') == 1)
call check_true(file//': pdf eof', index(s, '%%EOF', back=.true.) > len(s) - 8)
call check_true(file//': pdf pages', index(s, '/Count '//trim(buf)//' >>') > 0 .and. &
   count_sub(s, '/Type /Page ') == npages)
end subroutine check_pdf

function slurp(file) result(s)
character(len=*), intent(in) :: file
character(len=:), allocatable :: s
integer :: iu, n
open (newunit=iu, file=file, access='stream', form='unformatted', status='old', action='read')
inquire (unit=iu, size=n)
allocate (character(len=n) :: s)
read (iu) s
close (iu)
end function slurp

integer function count_sub(s, sub) result(n)
character(len=*), intent(in) :: s, sub
integer :: k, p
n = 0
p = 1
do
   k = index(s(p:), sub)
   if (k == 0) exit
   n = n + 1
   p = p + k + len(sub) - 1
   if (p > len(s)) exit
end do
end function count_sub

end program test_factsheets
