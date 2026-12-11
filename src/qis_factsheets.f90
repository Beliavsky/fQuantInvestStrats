! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the factsheet layouts of qis/portfolio/reports and the derived plots they use:
!   reports/config.py                FactsheetConfig, make_factsheet_config, the presets
!                                    FACTSHEET_CONFIG_{DAILY,WEEKLY,MONTHLY,QUARTERLY}_DATA_{LONG,
!                                    SHORT}_PERIOD, fetch_factsheet_config_kwargs (perf params),
!                                    fetch_default_report_kwargs, PERF_COLUMNS(_RF0)
!   reports/multi_assets_factsheet.py      generate_multi_asset_factsheet (MultiAssetsReport)
!   reports/strategy_factsheet.py          generate_strategy_factsheet (page one, the
!                                    performance inference appendix of _performance_inference.py
!                                    and the drawdown analysis page of _drawdown_analysis.py)
!   reports/strategy_signal_factsheet.py   generate_current_signal_report,
!                                    generate_weight_change_report (the add_current_signal_report /
!                                    add_weight_change_report sheets, from a StrategySignalData)
!   portfolio/_asset_display.py      plot_asset_bars (bottom/top selection of the bar panels)
!   reports/strategy_benchmark_factsheet.py generate_strategy_benchmark_factsheet_plt
!   reports/strategy_benchmark_tre_factsheet.py weights_tracking_error_report_by_ac_subac
!                                    (the report path without a covariance model)
!   reports/multi_strategy_factsheet.py     generate_multi_portfolio_factsheet
!   reports/strategy_benchmark_factsheet_pybloqs.py generate_multi_portfolio_factsheet_with_pybloqs
!   plots/derived/perf_table.py      get_ra_perf_columns, get_ra_perf_benchmark_columns,
!                                    plot_ra_perf_table(_benchmark), plot_ra_perf_bars
!   plots/derived/prices.py          get_performance_labels_for_stats, plot_prices,
!                                    plot_rolling_perf_stat
!   plots/derived/drawdowns.py       plot_rolling_drawdowns, plot_rolling_time_under_water
!   plots/derived/returns_heatmap.py plot_returns_heatmap, plot_periodic_returns_table
!   plots/derived/returns_scatter.py plot_returns_scatter
!   plots/derived/regime_data.py     plot_regime_data, plot_regime_boxplot, add_bnb_regime_shadows
!   plots/derived/desc_table.py / data_timeseries.py (time series panels with legend stats)
!   models/linear/plot_correlations.py plot_returns_corr_table
! The figures are built as report_t pages (qis_report_html) and written as multi-page HTML or
! PDF by the file extension of `file`. The numbers come from the translated numerics
! (qis_perf_stats, qis_regime_classifier, qis_factor_model, qis_backtester, ...).
module qis_factsheets
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_warn
use qis_dates, only: infer_freq, get_annualization_factor, shift_date_by_years, parse_date, &
   date_to_ymd, ymd_to_date, searchsorted_right, searchsorted_left
use qis_np_ops, only: nanmean
use qis_timeseries, only: tseries, ts_new, reindex_ffill
use qis_returns, only: to_returns, RT_RELATIVE, returns_to_nav
use qis_group_exposures, only: resolve_group_partition, aggregate_grouped_data, sorted_labels, group_len
use qis_perf_stats, only: perf_params_t, perf_params, perf_table_t, compute_ra_perf_table, &
   compute_ra_perf_table_with_benchmark, compute_rolling_drawdowns, &
   compute_rolling_drawdown_time_under_water, compute_avg_max_dd, compute_max_current_drawdown, &
   dd_episode_t, compute_drawdowns_stats_table, perf_stat_names, N_PERF_STATS, &
   PS_TOTAL_RETURN, PS_PA_RETURN, PS_PA_EXCESS_RETURN, PS_AN_LOG_RETURN, &
   PS_AN_LOG_EXCESS_RETURN, PS_NAV1, PS_NUM_YEARS, PS_START_PRICE, PS_END_PRICE, &
   PS_SHARPE_RF0, PS_SHARPE_EXCESS, PS_SHARPE_LOG_AN, PS_SHARPE_LOG_EXCESS, PS_SORTINO_RATIO, &
   PS_CALMAR_RATIO, PS_VOL, PS_DOWNSIDE_VOL, PS_AVG_LOG_RETURN, PS_AVG_ARITH_RETURN, &
   PS_AN_ARITH_RETURN, PS_AVG_ARITH_EXCESS_RETURN, PS_AN_ARITH_EXCESS_RETURN, PS_SHARPE_ARITH, &
   PS_SHARPE_ARITH_EXCESS, PS_NUM_OBS, PS_MAX_DD, PS_CURRENT_DD, PS_MAX_DD_VOL, PS_WORST, &
   PS_BEST, PS_SKEWNESS, PS_KURTOSIS, PS_EX_POST_TRE, PS_ALPHA, PS_ALPHA_AN, PS_BETA, PS_R2, &
   PS_ALPHA_PVALUE
use qis_rolling_stats, only: compute_rolling_perf_stat, RPS_TOTAL_RETURNS, RPS_VOL, RPS_SHARPE
use qis_regime_classifier, only: returns_quantiles_sampled_returns_with_regime_id, &
   vols_quantiles_sampled_returns_with_regime_id, compute_bnb_regimes_pa_perf_table
use qis_periodic_returns, only: compute_periodic_returns, compute_periodic_returns_table
use qis_corr_cov_matrix, only: compute_masked_covar_corr
use qis_ewm, only: MEAN_ADJ_EWMA, INIT_X0
use qis_factor_model, only: linear_model_t, linear_model_new, ewm_linear_model_fit
use qis_backtester, only: portfolio_data_t, get_weights, get_turnover, get_costs, rolling_sum, &
   get_instruments_pnl
use qis_portfolio_analytics_ext, only: pd_get_turnover_ext, resample_sum, pd_get_weights_freq, &
   resample_last_ffill, pd_compute_ex_anti_portfolio_vol_implied_by_covar_ext, &
   pd_compute_risk_contributions_implied_by_covar_ext, mpd_compute_tracking_error_implied_by_covar_grouped, &
   mpd_compute_tracking_error_table_ext
use qis_ewm_covar_risk, only: group_name_len
use qis_risk_model, only: risk_model_t, risk_model_new, compute_tre_decomposition_history, &
   compute_exposures_history
use qis_pdf, only: text_width
use qis_brinson, only: brinson_t
use qis_portfolio_report_data, only: prd_compute_brinson_attribution, prd_brinson_totals_columns, &
   prd_name_len, prd_get_total_nav_with_group_navs, prd_get_grouped_long_short_weights, &
   prd_get_grouped_cum_pnls, prd_compact_groups, prd_compute_portfolio_vars, prd_current_var, &
   prd_var_stack, prd_best_worst_returns, prd_contributors, prd_get_performance_attribution_data, &
   prd_compute_portfolio_vol, prd_vol_regimes_data, prd_exposure_tables, prd_date_label, &
   prd_get_aligned_weights, prd_get_aligned_turnover, LS_COLUMNS, SNAPSHOT_LAST, SNAPSHOT_MAX, &
   AM_PNL, AM_PNL_RISK, AM_COSTS, AM_TURNOVER, AM_VOL_ADJUSTED_TURNOVER
use qis_turnover, only: dd_event_t, compute_benchmark_drawdown_events
use qis_portfolio_analytics, only: pd_get_instruments_performance_attribution, &
   pd_get_instruments_pnl_risk_attribution, pd_get_num_investable_instruments, &
   mpd_compute_rolling_benchmark_alpha, compute_ex_post_benchmark_series, &
   pd_compute_portfolio_benchmark_betas, mpd_compute_tracking_error_implied_by_covar, &
   pd_compute_portfolio_benchmark_attribution, tracking_error_table_t, &
   compute_ex_ante_benchmark_beta
use qis_performance_inference, only: performance_inference_t, inference_views_t, inference_path_t, &
   compute_performance_inference, compute_paired_performance_inference, NAT_DATE, WINDOW_LABELS, &
   multi_performance_inference_t, compute_multi_performance_inference
use qis_holdings_alpha, only: holdings_alpha_coverage_t, holdings_alpha_t
use qis_signal_data, only: strategy_signal_data_t, signal_change_prediction_t, current_signal_by_groups_t, &
   locate_period, estimate_signal_changes_by_groups, get_current_signal_by_groups
use qis_plots_ext
use qis_report_html
implicit none
private
public :: factsheet_config_t, make_factsheet_config, factsheet_perf_params, &
   fetch_default_report_config, RF_DAILY, RF_WEEKLY, RF_MONTHLY, RF_QUARTERLY, &
   generate_multi_asset_factsheet, generate_strategy_factsheet, &
   generate_strategy_benchmark_factsheet, generate_strategy_benchmark_tre_factsheet, &
   generate_multi_portfolio_factsheet, generate_multi_portfolio_factsheet_pybloqs, &
   ra_perf_benchmark_table, ra_perf_table, periodic_returns_table, returns_corr_table, &
   performance_labels, perf_column_name, perf_column_format, &
   COL_START_DATE, COL_END_DATE, COL_BEAR_SHARPE, COL_NORMAL_SHARPE, COL_BULL_SHARPE, &
   PERF_COLUMNS_RF0, PERF_COLUMNS, STANDARD_TABLE_COLUMNS, RA_TABLE_COLUMNS, &
   BENCHMARK_TABLE_COLUMNS, LN_BENCHMARK_TABLE_COLUMNS, COMPACT_TABLE_COLUMNS, &
   MULTI_ASSET_PERF_COLUMNS, DEFAULT_RECENT_RA_PERF_TABLE_START_DATE, multi_inference_summary_table, &
   coverage_lines_table, inference_windows_table, fmt_g

! ReportingFrequency
integer, parameter :: RF_DAILY = 1, RF_WEEKLY = 2, RF_MONTHLY = 3, RF_QUARTERLY = 4
! table columns beyond the perf_table_t statistics
integer, parameter :: COL_START_DATE = 101, COL_END_DATE = 102, COL_BEAR_SHARPE = 103, &
   COL_NORMAL_SHARPE = 104, COL_BULL_SHARPE = 105
! qis.perfstats column presets
integer, parameter :: PERF_COLUMNS_RF0(12) = [PS_TOTAL_RETURN, PS_PA_RETURN, PS_VOL, &
   PS_SHARPE_RF0, PS_MAX_DD, PS_MAX_DD_VOL, PS_SKEWNESS, PS_EX_POST_TRE, PS_ALPHA_AN, PS_BETA, &
   PS_R2, PS_ALPHA_PVALUE]
integer, parameter :: PERF_COLUMNS(13) = [PS_TOTAL_RETURN, PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0, &
   PS_SHARPE_EXCESS, PS_MAX_DD, PS_MAX_DD_VOL, PS_SKEWNESS, PS_EX_POST_TRE, PS_ALPHA_AN, PS_BETA, &
   PS_R2, PS_ALPHA_PVALUE]
integer, parameter :: STANDARD_TABLE_COLUMNS(9) = [COL_START_DATE, COL_END_DATE, PS_PA_RETURN, &
   PS_VOL, PS_SHARPE_RF0, PS_MAX_DD, PS_MAX_DD_VOL, PS_SKEWNESS, PS_KURTOSIS]
integer, parameter :: RA_TABLE_COLUMNS(12) = [COL_START_DATE, COL_END_DATE, PS_PA_RETURN, PS_VOL, &
   PS_SHARPE_RF0, PS_MAX_DD, PS_MAX_DD_VOL, PS_SKEWNESS, PS_KURTOSIS, PS_WORST, PS_BEST, &
   PS_EX_POST_TRE]
integer, parameter :: BENCHMARK_TABLE_COLUMNS(10) = [PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0, &
   PS_MAX_DD, PS_SKEWNESS, PS_EX_POST_TRE, PS_ALPHA_AN, PS_BETA, PS_R2, PS_ALPHA_PVALUE]
integer, parameter :: LN_BENCHMARK_TABLE_COLUMNS(16) = [COL_START_DATE, COL_END_DATE, &
   PS_TOTAL_RETURN, PS_PA_RETURN, PS_AN_LOG_RETURN, PS_VOL, PS_SHARPE_RF0, PS_SHARPE_LOG_AN, &
   PS_MAX_DD, PS_MAX_DD_VOL, PS_SKEWNESS, PS_KURTOSIS, PS_EX_POST_TRE, PS_ALPHA, PS_BETA, PS_R2]
integer, parameter :: COMPACT_TABLE_COLUMNS(7) = [PS_TOTAL_RETURN, PS_PA_RETURN, PS_VOL, &
   PS_SHARPE_RF0, PS_MAX_DD, PS_MAX_DD_VOL, PS_SKEWNESS]
! multi_assets_factsheet.PERF_COLUMNS (the bear/normal/bull regime table)
integer, parameter :: MULTI_ASSET_PERF_COLUMNS(13) = [PS_TOTAL_RETURN, PS_PA_RETURN, PS_VOL, &
   PS_SHARPE_RF0, COL_BEAR_SHARPE, COL_NORMAL_SHARPE, COL_BULL_SHARPE, PS_MAX_DD, PS_MAX_DD_VOL, &
   PS_WORST, PS_BEST, PS_SKEWNESS, PS_KURTOSIS]
integer, parameter :: RA_TABLE_SHORT_N_THRESHOLD = 10
integer, parameter :: MAX_GROUPS_FOR_DETAIL_PANELS = 10   ! _asset_display.MAX_GROUPS_FOR_DETAIL_PANELS
character(len=*), parameter :: DEFAULT_RECENT_RA_PERF_TABLE_START_DATE = '2020-12-31'
character(len=*), parameter :: DATE_FORMAT = '%d%b%Y', META_DATE_FORMAT = '%d%b%y'
real(dp), parameter :: FS = 5.0_dp, TABLE_FS = 5.5_dp
integer, parameter :: NL = 64

! PerfStat short_n labels (used when a table has more than 10 columns) and short labels
character(len=24), parameter :: PS_SHORT_N(N_PERF_STATS) = [character(len=24) :: &
   'Total|return', 'P.a.|return', 'P.a.|excess', 'An. log|return', 'An ex|log-return', &
   '1$ Invested', 'Num|Years', 'Start|price', 'End|price', 'Sharpe|(rf=0)', 'Excess|Sharpe', &
   'Log|Sharpe', 'Log Ex|Sharpe', 'Sortino', 'Calmar', 'An. vol', 'DownVol', 'AvgReturn', &
   'AvgArith|Return', 'An. arith|return', 'Avg Arith|Ex return', 'An. arith|excess', &
   'Sharpe|Arith', 'ExSharpe|Arith', 'Num|Obs', 'Max|DD', 'Current|DD', 'Max DD|/Vol', 'Worst', &
   'Best', 'Skew', 'Kurt', 'Ex-post|TRE', 'Alpha', 'An|Alpha', 'Beta', 'R2', 'p-Alpha']

type :: factsheet_config_t
   ! FactsheetConfig: report windows and grids for one (data frequency, reported span) pair;
   ! the defaults are the DAILY / long-period preset
   character(len=8) :: freq = 'B', vol_freq = 'B', freq_drawdown = 'B', freq_reg = 'B', &
      freq_var = 'B', freq_regime = 'QE', freq_sharpe = 'B', freq_turnover = 'B', &
      freq_cost = 'B', freq_beta = 'B', weights_freq = 'B', corr_freq = 'B', &
      heatmap_freq = 'YE', x_date_freq = 'YE'
   integer :: vol_rolling_window = 260, sharpe_rolling_window = 260, &
      turnover_rolling_period = 260, cost_rolling_period = 260, factor_beta_span = 780
   real(dp) :: var_span = 260.0_dp
   integer, allocatable :: perf_columns(:), perf_stats_labels(:)
   logical :: short = .true.
   character(len=16) :: date_format = '%b-%y'
   integer :: digits_to_show = 2, sharpe_digits = 2
   ! rates_data of fetch_factsheet_config_kwargs: a dated annual risk-free rate (decimal) that
   ! PerfParams uses for the excess-return statistics; add_rates_data selects the PERF_COLUMNS /
   ! excess-Sharpe labels instead of the rf=0 sets
   logical :: add_rates_data = .false.
   integer, allocatable :: rate_dates(:)
   real(dp), allocatable :: rates(:)
end type factsheet_config_t

type :: series_panel_t
   ! internal: dated panel with labels for chart_lines
   integer, allocatable :: dates(:)
   real(dp), allocatable :: x(:, :)
   character(len=256), allocatable :: labels(:)
end type series_panel_t

type :: strategy_sheets_t
   ! internal: the switches and windows of the optional strategy factsheet sheets
   logical :: var_risk = .false., grouped_weights = .false., attribution = .false., &
      grouped_exposures = .false., grouped_cum_pnl = .false., history = .false., one_year = .false.
   integer :: lag = 20, tail = 10, span = 52, vol_window = 13, ytd0 = 0, ytd1 = 0
   real(dp) :: var_span = 33.0_dp
   character(len=16) :: freq_var = 'B', freq_beta = 'W-WED', freq_regime = 'QE', freq_vol = 'W-WED'
end type strategy_sheets_t

type :: signal_sheets_t
   ! internal: the signal sheets of the strategy factsheet - switches, signal y limits, the
   ! weight report period (has_period) and the groups of PortfolioData.group_data as codes
   ! (codes(i) of instrument i, order = the group codes in display order, gnames(code))
   logical :: current_signal = .false., weight_change = .false., has_period = .false.
   real(dp) :: y_limits(2) = [-1.0_dp, 1.0_dp]
   integer :: p0 = 0, p1 = 0
   integer, allocatable :: codes(:), order(:)
   character(len=64), allocatable :: gnames(:)
end type signal_sheets_t

type :: shading_t
   ! internal: regime background rectangles of add_bnb_regime_shadows
   integer, allocatable :: start(:), end(:)
   character(len=7), allocatable :: color(:)
end type shading_t

contains

! ================================================================ config.py

function make_factsheet_config(reporting_frequency, is_long_period, rate_dates, rates, &
   add_rates_data) result(cfg)
! make_factsheet_config: frequency grid, risk windows (LONG: vol/var/sharpe 3y, DAILY 1y, beta
! 3y; SHORT: all 1y), annual turnover / cost windows, heatmap / x-axis / regime frequency of the
! reported span (long: 'YE' / 'QE', short: 'ME' / 'ME'); with rate_dates / rates (the
! rates_data of fetch_factsheet_config_kwargs) the perf params carry the risk-free rate and,
! unless add_rates_data = .false., the excess-return columns and labels are selected
integer, intent(in), optional :: reporting_frequency
logical, intent(in), optional :: is_long_period, add_rates_data
integer, intent(in), optional :: rate_dates(:)
real(dp), intent(in), optional :: rates(:)
type(factsheet_config_t) :: cfg
integer :: rf, n, risk_years, risk, beta
character(len=8) :: grid
logical :: long
rf = RF_DAILY; if (present(reporting_frequency)) rf = reporting_frequency
long = .true.; if (present(is_long_period)) long = is_long_period
select case (rf)
case (RF_WEEKLY); grid = 'W-WED'; n = 52; risk_years = 3
case (RF_MONTHLY); grid = 'ME'; n = 12; risk_years = 3
case (RF_QUARTERLY); grid = 'QE'; n = 4; risk_years = 3
case default; grid = 'B'; n = 260; risk_years = 1
end select
if (long) then
   risk = risk_years*n
   beta = 3*n
else
   risk = n
   beta = n
end if
cfg%freq = grid; cfg%vol_freq = grid; cfg%freq_drawdown = grid; cfg%freq_reg = grid
cfg%freq_var = grid; cfg%freq_sharpe = grid; cfg%freq_turnover = grid; cfg%freq_cost = grid
cfg%freq_beta = grid; cfg%weights_freq = grid; cfg%corr_freq = grid
cfg%vol_rolling_window = risk; cfg%sharpe_rolling_window = risk; cfg%var_span = real(risk, dp)
cfg%turnover_rolling_period = n; cfg%cost_rolling_period = n; cfg%factor_beta_span = beta
if (long) then
   cfg%heatmap_freq = 'YE'; cfg%x_date_freq = 'YE'; cfg%freq_regime = 'QE'
else
   cfg%heatmap_freq = 'ME'; cfg%x_date_freq = 'ME'; cfg%freq_regime = 'ME'
end if
if (present(rate_dates) .and. present(rates)) then
   cfg%rate_dates = rate_dates
   cfg%rates = rates
   cfg%add_rates_data = .true.
end if
if (present(add_rates_data)) cfg%add_rates_data = add_rates_data
if (cfg%add_rates_data) then
   cfg%perf_columns = PERF_COLUMNS
   cfg%perf_stats_labels = [PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0, PS_SHARPE_EXCESS]
else
   cfg%perf_columns = PERF_COLUMNS_RF0
   cfg%perf_stats_labels = [PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0]
end if
end function make_factsheet_config

function factsheet_perf_params(cfg) result(p)
! fetch_factsheet_config_kwargs: the PerfParams built from the config (freq, freq_vol,
! freq_skewness, freq_drawdown, freq_reg); rates are not downloaded (rates_data=None)
type(factsheet_config_t), intent(in) :: cfg
type(perf_params_t) :: p
p = perf_params(freq=trim(cfg%freq), freq_vol=trim(cfg%vol_freq), &
   freq_skewness=trim(cfg%vol_freq), freq_drawdown=trim(cfg%freq_drawdown), &
   freq_reg=trim(cfg%freq_reg))
p%freq_vol = cfg%vol_freq
p%freq_reg = cfg%freq_reg
if (allocated(cfg%rate_dates) .and. allocated(cfg%rates)) call set_rates(p, cfg%rate_dates, cfg%rates)
end function factsheet_perf_params

logical function cfg_short(config)
! the short=True kwarg of fetch_factsheet_config_kwargs (short column / label names)
type(factsheet_config_t), intent(in), optional :: config
cfg_short = .false.
if (present(config)) cfg_short = config%short
end function cfg_short

integer function cfg_digits(config, default)
! digits_to_show of the config kwargs (default when no config)
type(factsheet_config_t), intent(in), optional :: config
integer, intent(in) :: default
cfg_digits = default
if (present(config)) cfg_digits = config%digits_to_show
end function cfg_digits

function cfg_date_format(config, freq) result(f)
! the date_format kwarg of the config ('%b-%y') overriding the period-table default of freq
type(factsheet_config_t), intent(in), optional :: config
character(len=*), intent(in) :: freq
character(len=:), allocatable :: f
select case (freq)
case ('ME'); f = '%b'
case ('YE'); f = '%Y'
case default; f = '%d%b%Y'
end select
if (present(config)) f = trim(config%date_format)
end function cfg_date_format

subroutine set_rates(p, rate_dates, rates)
! PerfParams(rates_data=...): the annual risk-free rate (decimal) on its own dates
type(perf_params_t), intent(inout) :: p
integer, intent(in), optional :: rate_dates(:)
real(dp), intent(in), optional :: rates(:)
if (.not. (present(rate_dates) .and. present(rates))) return
p%has_rates = .true.
p%rate_dates = rate_dates
p%rates = rates
end subroutine set_rates

subroutine resolve_columns(config, perf_columns, perf_stats_labels, cols, labels, default_cols)
! the table columns / legend statistics: explicit arguments, else the config (perf_columns /
! perf_stats_labels of fetch_factsheet_config_kwargs), else the defaults of the plot methods
type(factsheet_config_t), intent(in), optional :: config
integer, intent(in), optional :: perf_columns(:), perf_stats_labels(:), default_cols(:)
integer, allocatable, intent(out) :: cols(:), labels(:)
if (present(default_cols)) then
   cols = default_cols
else
   cols = BENCHMARK_TABLE_COLUMNS
end if
labels = [PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0]
if (present(config)) then
   if (allocated(config%perf_columns)) cols = config%perf_columns
   if (allocated(config%perf_stats_labels)) labels = config%perf_stats_labels
end if
if (present(perf_columns)) cols = perf_columns
if (present(perf_stats_labels)) labels = perf_stats_labels
end subroutine resolve_columns

function fetch_default_report_config(start_date, end_date, reporting_frequency, &
   long_threshold_years) result(cfg)
! fetch_default_report_kwargs: long-period presets when the time period is absent or longer
! than long_threshold_years (default 5), short-period presets otherwise (default MONTHLY)
integer, intent(in), optional :: start_date, end_date, reporting_frequency
real(dp), intent(in), optional :: long_threshold_years
type(factsheet_config_t) :: cfg
real(dp) :: thr
logical :: long
integer :: rf
thr = 5.0_dp; if (present(long_threshold_years)) thr = long_threshold_years
rf = RF_MONTHLY; if (present(reporting_frequency)) rf = reporting_frequency
long = .true.
if (present(start_date) .and. present(end_date)) long = (end_date - start_date)/365.0_dp > thr
cfg = make_factsheet_config(rf, long)
end function fetch_default_report_config

! ================================================================ small helpers

function period_str(d0, d1) result(s)
! TimePeriod.to_str(): '%d%b%Y - %d%b%Y'
integer, intent(in) :: d0, d1
character(len=:), allocatable :: s
s = fmt_date(d0, DATE_FORMAT)//' - '//fmt_date(d1, DATE_FORMAT)
end function period_str

function ts_period_str(ts) result(s)
! qis.get_time_period(df).to_str()
type(tseries), intent(in) :: ts
character(len=:), allocatable :: s
if (size(ts%dates) == 0) then
   s = ''
else
   s = period_str(ts%dates(1), ts%dates(size(ts%dates)))
end if
end function ts_period_str

function ts_locate(ts, d0, d1) result(o)
! TimePeriod(d0, d1).locate(df): rows with d0 <= date <= d1 (NAT_DATE = open end)
type(tseries), intent(in) :: ts
integer, intent(in) :: d0, d1
type(tseries) :: o
logical, allocatable :: m(:)
integer :: j
allocate (m(size(ts%dates)))
m = .true.
if (d0 /= NAT_DATE) m = m .and. ts%dates >= d0
if (d1 /= NAT_DATE) m = m .and. ts%dates <= d1
o%dates = pack(ts%dates, m)
allocate (o%x(size(o%dates), size(ts%x, 2)))
do j = 1, size(ts%x, 2)
   o%x(:, j) = pack(ts%x(:, j), m)
end do
o%names = ts%names
end function ts_locate

integer function col_index(ts, name) result(k)
type(tseries), intent(in) :: ts
character(len=*), intent(in) :: name
integer :: j
k = 0
do j = 1, size(ts%names)
   if (trim(ts%names(j)) == trim(name)) then
      k = j
      return
   end if
end do
end function col_index

recursive function ts_hcat(a, b, b_first) result(o)
! pd.concat([a, b.reindex(a.index, method='ffill')], axis=1) dropping duplicated column names
! (keep first); b_first puts b's columns first
type(tseries), intent(in) :: a, b
logical, intent(in), optional :: b_first
type(tseries) :: o
real(dp), allocatable :: bx(:, :)
logical :: keep(size(b%names)), bf
integer :: j, nb, k
bf = .false.; if (present(b_first)) bf = b_first
bx = reindex_ffill(b%dates, b%x, a%dates)
if (bf) then
   ! duplicates are resolved in favour of b
   o = ts_new(a%dates, bx, b%names)
   o = ts_hcat(o, a)
   return
end if
do j = 1, size(b%names)
   keep(j) = col_index(a, b%names(j)) == 0
end do
nb = count(keep)
allocate (o%x(size(a%dates), size(a%x, 2) + nb), o%names(size(a%x, 2) + nb))
o%dates = a%dates
o%x(:, 1:size(a%x, 2)) = a%x
o%names(1:size(a%x, 2)) = a%names
k = size(a%x, 2)
do j = 1, size(b%names)
   if (.not. keep(j)) cycle
   k = k + 1
   o%x(:, k) = bx(:, j)
   o%names(k) = b%names(j)
end do
end function ts_hcat

function ts_drop(ts, name) result(o)
! df.drop(name, axis=1)
type(tseries), intent(in) :: ts
character(len=*), intent(in) :: name
type(tseries) :: o
integer :: j, k, n
n = size(ts%names) - merge(1, 0, col_index(ts, name) > 0)
allocate (o%x(size(ts%dates), n), o%names(n))
o%dates = ts%dates
k = 0
do j = 1, size(ts%names)
   if (trim(ts%names(j)) == trim(name)) cycle
   k = k + 1
   o%x(:, k) = ts%x(:, j)
   o%names(k) = ts%names(j)
end do
end function ts_drop

function ts_dropna_rows(ts) result(o)
! df.dropna(): rows without missing values
type(tseries), intent(in) :: ts
type(tseries) :: o
logical :: m(size(ts%dates))
integer :: i, j
do i = 1, size(ts%dates)
   m(i) = all(.not. is_nan(ts%x(i, :)))
end do
o%dates = pack(ts%dates, m)
allocate (o%x(size(o%dates), size(ts%x, 2)))
do j = 1, size(ts%x, 2)
   o%x(:, j) = pack(ts%x(:, j), m)
end do
o%names = ts%names
end function ts_dropna_rows

function nav_ts(pd) result(o)
! PortfolioData.get_portfolio_nav() as a one-column panel named by the ticker
type(portfolio_data_t), intent(in) :: pd
type(tseries) :: o
real(dp) :: x(size(pd%nav), 1)
x(:, 1) = pd%nav
o = ts_new(pd%dates, x, [pd%ticker])
end function nav_ts

function rebase(x) result(y)
! prices.divide(first non-NaN value) per column
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(x, 1), size(x, 2))
integer :: j, i
y = x
do j = 1, size(x, 2)
   do i = 1, size(x, 1)
      if (.not. is_nan(x(i, j))) then
         y(:, j) = x(:, j)/x(i, j)
         exit
      end if
   end do
end do
end function rebase

real(dp) function last_nonnan(x) result(v)
real(dp), intent(in) :: x(:)
integer :: i
v = nan()
do i = size(x), 1, -1
   if (.not. is_nan(x(i))) then
      v = x(i)
      return
   end if
end do
end function last_nonnan

real(dp) function first_nonnan(x) result(v)
real(dp), intent(in) :: x(:)
integer :: i
v = nan()
do i = 1, size(x)
   if (.not. is_nan(x(i))) then
      v = x(i)
      return
   end if
end do
end function first_nonnan

integer function first_valid_date(dates, x) result(d)
! df.first_valid_index() over all columns (NAT_DATE when none)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
integer :: i
d = NAT_DATE
do i = 1, size(dates)
   if (any(.not. is_nan(x(i, :)))) then
      d = dates(i)
      return
   end if
end do
end function first_valid_date

function legend_stats_labels(names, x, kind, vfmt) result(labels)
! qis.plots.utils.get_legend_lines: kind 'AVG_LAST' / 'AVG_NONNAN_LAST', 'FIRST_AVG_LAST',
! 'LAST_NONNAN', 'NONE'
character(len=*), intent(in) :: names(:), kind, vfmt
real(dp), intent(in) :: x(:, :)
character(len=256) :: labels(size(names))
integer :: j
real(dp) :: avg
do j = 1, size(names)
   if (any(.not. is_nan(x(:, j)))) then
      avg = sum(x(:, j), mask=.not. is_nan(x(:, j)))/count(.not. is_nan(x(:, j)))
   else
      avg = nan()
   end if
   select case (kind)
   case ('AVG_LAST')
      ! the final indexed value, NaN shown as nan
      if (size(x, 1) > 0) then
         labels(j) = trim(names(j))//': avg='//fmt_py(avg, vfmt)//', last='//fmt_py(x(size(x, 1), j), vfmt)
      else
         labels(j) = trim(names(j))//': avg='//fmt_py(avg, vfmt)//', last='//fmt_py(nan(), vfmt)
      end if
   case ('AVG_NONNAN_LAST')
      labels(j) = trim(names(j))//': avg='//fmt_py(avg, vfmt)//', last='//fmt_py(last_nonnan(x(:, j)), vfmt)
   case ('LAST')
      if (size(x, 1) > 0) then
         labels(j) = trim(names(j))//': last='//fmt_py(x(size(x, 1), j), vfmt)
      else
         labels(j) = trim(names(j))//': last='//fmt_py(nan(), vfmt)
      end if
   case ('AVG_MIN_MAX_LAST')
      if (any(.not. is_nan(x(:, j)))) then
         labels(j) = trim(names(j))//': avg='//fmt_py(avg, vfmt)//', min='// &
            fmt_py(minval(x(:, j), mask=.not. is_nan(x(:, j))), vfmt)//', max='// &
            fmt_py(maxval(x(:, j), mask=.not. is_nan(x(:, j))), vfmt)//', last='//fmt_py(last_nonnan(x(:, j)), vfmt)
      else
         labels(j) = trim(names(j))//': avg=nan, min=nan, max=nan, last=nan'
      end if
   case ('FIRST_AVG_LAST')
      labels(j) = trim(names(j))//': first='//fmt_py(first_nonnan(x(:, j)), vfmt)//', avg='// &
         fmt_py(avg, vfmt)//', last='//fmt_py(last_nonnan(x(:, j)), vfmt)
   case ('LAST_NONNAN')
      labels(j) = trim(names(j))//' = '//fmt_py(last_nonnan(x(:, j)), vfmt)
   case default
      labels(j) = names(j)
   end select
end do
end function legend_stats_labels

! ================================================================ perf table columns

function perf_column_name(col, short_n, short) result(s)
! PerfStat.to_str(short_n=..., short=...): display name (short_n: two-line label; short: the
! short name where one exists, as the short=True kwarg of the factsheet configs selects)
integer, intent(in) :: col
logical, intent(in), optional :: short_n, short
character(len=:), allocatable :: s
logical :: sn
integer :: k
sn = .false.; if (present(short_n)) sn = short_n
if (.not. sn .and. present(short)) then
   if (short) then
      select case (col)
      case (PS_PA_RETURN); s = 'P.a.'; return
      case (PS_SHARPE_RF0); s = 'Sharpe(rf=0)'; return
      case (PS_SHARPE_EXCESS); s = 'ExSharpe'; return
      case (PS_MAX_DD); s = 'MaxDD'; return
      case (PS_CURRENT_DD); s = 'CurDD'; return
      case (PS_MAX_DD_VOL); s = 'MaxDD/Vol'; return
      case (PS_SKEWNESS); s = 'Skew'; return
      end select
   end if
end if
select case (col)
case (COL_START_DATE); s = pick(sn, 'Start'//achar(10)//'date', 'Start date')
case (COL_END_DATE); s = pick(sn, 'End'//achar(10)//'date', 'End date')
case (COL_BEAR_SHARPE); s = pick(sn, 'Bear-'//achar(10)//'Sharpe', 'Bear-Sharpe')
case (COL_NORMAL_SHARPE); s = pick(sn, 'Normal-'//achar(10)//'Sharpe', 'Normal-Sharpe')
case (COL_BULL_SHARPE); s = pick(sn, 'Bull-'//achar(10)//'Sharpe', 'Bull-Sharpe')
case default
   if (sn) then
      s = trim(PS_SHORT_N(col))
      k = index(s, '|')
      if (k > 0) s = s(1:k - 1)//achar(10)//s(k + 1:)
   else
      s = trim(perf_stat_names(col))
   end if
end select
s = trim(s)
end function perf_column_name

function perf_column_format(col, digits_to_show, sharpe_digits) result(f)
! PerfStat.to_format(digits_to_show, sharpe_digits): the python format of the statistic
integer, intent(in) :: col
integer, intent(in), optional :: digits_to_show, sharpe_digits
character(len=:), allocatable :: f
integer :: d, sd
d = 2; if (present(digits_to_show)) d = digits_to_show
sd = 2; if (present(sharpe_digits)) sd = sharpe_digits
select case (col)
case (PS_TOTAL_RETURN, PS_MAX_DD, PS_CURRENT_DD, PS_R2)                       ! PERCT0
   f = '{:,.0%}'
case (PS_PA_RETURN, PS_PA_EXCESS_RETURN, PS_AN_LOG_RETURN, PS_AN_LOG_EXCESS_RETURN, &
   PS_AVG_LOG_RETURN, PS_AN_ARITH_RETURN, PS_AN_ARITH_EXCESS_RETURN, PS_AVG_ARITH_RETURN, &
   PS_AVG_ARITH_EXCESS_RETURN, PS_VOL, PS_DOWNSIDE_VOL, PS_WORST, PS_BEST, PS_EX_POST_TRE, &
   PS_ALPHA, PS_ALPHA_AN)                                                      ! PERCT
   if (d == 0) then
      f = '{:.0%}'
   else if (d == 1) then
      f = '{:.1%}'
   else
      f = '{:.2%}'
   end if
case (PS_SHARPE_RF0, PS_SHARPE_EXCESS, PS_SHARPE_LOG_AN, PS_SHARPE_LOG_EXCESS, PS_SHARPE_ARITH, &
   PS_SHARPE_ARITH_EXCESS, PS_SORTINO_RATIO, PS_CALMAR_RATIO, COL_BEAR_SHARPE, &
   COL_NORMAL_SHARPE, COL_BULL_SHARPE)                                         ! SHARPE
   f = merge('{:.2f}', '{:.1f}', sd == 2)
case (PS_SKEWNESS, PS_BETA, PS_ALPHA_PVALUE, PS_START_PRICE, PS_END_PRICE)   ! FLOAT2 / PRICE
   f = '{:.2f}'
case (PS_NUM_OBS)                                                             ! INT
   f = '{:.0f}'
case default                                                                  ! FLOAT
   if (d == 1) then
      f = '{:.1f}'
   else if (d == 4) then
      f = '{:.4f}'
   else
      f = '{:.2f}'
   end if
end select
end function perf_column_format

function fmt_cell(v, spec) result(s)
! dfs.series_to_str: NaN -> EMPTY_NUM (' ')
real(dp), intent(in) :: v
character(len=*), intent(in) :: spec
character(len=:), allocatable :: s
if (is_nan(v)) then
   s = ' '
else
   s = fmt_py(v, spec)
end if
end function fmt_cell

subroutine fill_perf_table(tbl, t, columns, row0, digits_to_show, sharpe_digits, regime_sharpe)
! formatted perf_table_t rows into table_t rows row0+1.. (index = asset names)
type(table_t), intent(inout) :: tbl
type(perf_table_t), intent(in) :: t
integer, intent(in) :: columns(:), row0
integer, intent(in), optional :: digits_to_show, sharpe_digits
real(dp), intent(in), optional :: regime_sharpe(:, :)
integer :: i, j, c
do i = 1, size(t%assets)
   tbl%cells(row0 + i, 1) = t%assets(i)
   do j = 1, size(columns)
      c = columns(j)
      select case (c)
      case (COL_START_DATE)
         tbl%cells(row0 + i, j + 1) = fmt_date(t%start_date(i), META_DATE_FORMAT)
      case (COL_END_DATE)
         tbl%cells(row0 + i, j + 1) = fmt_date(t%end_date(i), META_DATE_FORMAT)
      case (COL_BEAR_SHARPE, COL_NORMAL_SHARPE, COL_BULL_SHARPE)
         if (present(regime_sharpe)) tbl%cells(row0 + i, j + 1) = &
            fmt_cell(regime_sharpe(i, c - COL_BEAR_SHARPE + 1), perf_column_format(c, digits_to_show, sharpe_digits))
      case default
         tbl%cells(row0 + i, j + 1) = fmt_cell(t%values(i, c), perf_column_format(c, digits_to_show, sharpe_digits))
      end select
   end do
end do
end subroutine fill_perf_table

function ra_perf_benchmark_table(prices, benchmark, params, columns, column_header, title, &
   digits_to_show, sharpe_digits, drop_benchmark, short) result(tbl)
! get_ra_perf_benchmark_columns + plot_ra_perf_table_benchmark: risk-adjusted statistics with
! regressions on the benchmark column as strings (short_n headers for more than 10 columns),
! the index column in 'skyblue' and the first (benchmark) row in 'skyblue'
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark
type(perf_params_t), intent(in) :: params
integer, intent(in), optional :: columns(:)
character(len=*), intent(in), optional :: column_header, title
integer, intent(in), optional :: digits_to_show, sharpe_digits
logical, intent(in), optional :: drop_benchmark, short
type(table_t) :: tbl, full
type(perf_table_t) :: t
integer, allocatable :: cols(:)
integer :: j, i, k, nkeep
logical :: sn, drop
if (present(columns)) then
   cols = columns
else
   cols = BENCHMARK_TABLE_COLUMNS
end if
drop = .false.; if (present(drop_benchmark)) drop = drop_benchmark
t = compute_ra_perf_table_with_benchmark(prices, benchmark, params)
sn = size(cols) > RA_TABLE_SHORT_N_THRESHOLD
call table_new(full, size(t%assets), size(cols) + 1, fontsize=TABLE_FS)
if (present(title)) full%title = title
full%header(1) = 'Asset'
if (present(column_header)) full%header(1) = column_header
do j = 1, size(cols)
   full%header(j + 1) = perf_column_name(cols(j), sn, short)
end do
call fill_perf_table(full, t, cols, 0, digits_to_show, sharpe_digits)
full%col_colors(1) = '#87ceeb'
if (.not. drop) then
   tbl = full
   if (size(tbl%row_colors) >= 1) tbl%row_colors(1) = '#87ceeb'
   return
end if
nkeep = count(t%assets /= benchmark)
call table_new(tbl, nkeep, size(cols) + 1, fontsize=TABLE_FS)
tbl%title = full%title
tbl%header = full%header
tbl%col_colors = full%col_colors
k = 0
do i = 1, size(t%assets)
   if (trim(t%assets(i)) == trim(benchmark)) cycle
   k = k + 1
   tbl%cells(k, :) = full%cells(i, :)
end do
end function ra_perf_benchmark_table

function ra_perf_table(prices, params, columns, column_header, title, digits_to_show, &
   sharpe_digits, short) result(tbl)
! get_ra_perf_columns + plot_ra_perf_table: statistics without benchmark regressions (columns
! that compute_ra_perf_table does not produce are skipped), index column in blue
type(tseries), intent(in) :: prices
type(perf_params_t), intent(in) :: params
integer, intent(in), optional :: columns(:)
character(len=*), intent(in), optional :: column_header, title
integer, intent(in), optional :: digits_to_show, sharpe_digits
logical, intent(in), optional :: short
type(table_t) :: tbl
type(perf_table_t) :: t
integer, allocatable :: cols(:)
integer :: j
logical :: sn
if (present(columns)) then
   cols = pack(columns, columns /= PS_EX_POST_TRE .and. columns /= PS_ALPHA .and. &
      columns /= PS_ALPHA_AN .and. columns /= PS_BETA .and. columns /= PS_R2 .and. &
      columns /= PS_ALPHA_PVALUE .and. columns < COL_BEAR_SHARPE)
else
   cols = STANDARD_TABLE_COLUMNS
end if
t = compute_ra_perf_table(prices, params)
sn = size(cols) > RA_TABLE_SHORT_N_THRESHOLD
call table_new(tbl, size(t%assets), size(cols) + 1, fontsize=TABLE_FS)
if (present(title)) tbl%title = title
tbl%header(1) = 'Asset'
if (present(column_header)) tbl%header(1) = column_header
do j = 1, size(cols)
   tbl%header(j + 1) = perf_column_name(cols(j), sn, short)
end do
call fill_perf_table(tbl, t, cols, 0, digits_to_show, sharpe_digits)
tbl%col_colors(1) = '#4169e1'
end function ra_perf_table

function performance_labels(prices, params, stats, digits_to_show, sharpe_digits, short) result(labels)
! get_performance_labels_for_stats: 'name: P.a. return=x, Vol=y, Sharpe (rf=0)=z' (short
! names with short)
type(tseries), intent(in) :: prices
type(perf_params_t), intent(in) :: params
integer, intent(in), optional :: stats(:)
integer, intent(in), optional :: digits_to_show, sharpe_digits
logical, intent(in), optional :: short
character(len=256) :: labels(size(prices%names))
type(perf_table_t) :: t
integer, allocatable :: st(:)
integer :: i, k
character(len=:), allocatable :: s
if (present(stats)) then
   st = stats
else
   st = [PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0]
end if
t = compute_ra_perf_table(prices, params)
do i = 1, size(t%assets)
   s = trim(t%assets(i))//': '
   do k = 1, size(st)
      s = s//perf_column_name(st(k), .false., short)//'='// &
         fmt_py(t%values(i, st(k)), perf_column_format(st(k), digits_to_show, sharpe_digits))
      if (k < size(st)) s = s//', '
   end do
   labels(i) = s
end do
end function performance_labels

function periodic_returns_table(prices, freq, title, date_format, hline_rows) result(tbl)
! plot_periodic_returns_table (transpose=True): rows = assets, columns = periods plus 'Total'
! ('YTD' for 'ME'), '{:.0%}' strings with zero shown blank, RdYlGn colours on the range of the
! periods (Python excludes the total row and the last column from the colour scale)
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: freq
character(len=*), intent(in), optional :: title, date_format
integer, intent(in), optional :: hline_rows(:)
type(table_t) :: tbl
integer, allocatable :: od(:)
real(dp), allocatable :: r(:, :), tot(:)
real(dp) :: vmin, vmax, v
character(len=:), allocatable :: df, tname
integer :: i, j, np, na
logical, allocatable :: m(:, :)
call compute_periodic_returns(prices, od, r, tot, freq)
np = size(od)
na = size(prices%names)
df = '%d%b%Y'
if (freq == 'ME') df = '%b'
if (freq == 'YE') df = '%Y'
if (present(date_format)) df = date_format
tname = 'total'
if (freq == 'ME') tname = 'YTD'
if (freq == 'YE') tname = 'Total'
call table_new(tbl, na, np + 2, fontsize=TABLE_FS)
if (present(title)) tbl%title = title
tbl%header(1) = ''
do j = 1, np
   tbl%header(j + 1) = fmt_date(od(j), df)
end do
tbl%header(np + 2) = tname
allocate (m(np, na))
m = is_finite(r)
if (na > 1) m(:, na) = .false.
if (any(m)) then
   vmin = minval(r, mask=m); vmax = maxval(r, mask=m)
else
   vmin = 0.0_dp; vmax = 1.0_dp
end if
do i = 1, na
   tbl%cells(i, 1) = prices%names(i)
   do j = 1, np + 1
      if (j <= np) then
         v = r(j, i)
      else
         v = tot(i)
      end if
      if (is_nan(v) .or. v == 0.0_dp) then
         tbl%cells(i, j + 1) = ''
         tbl%cell_colors(i, j + 1) = '#ffffff'
      else
         tbl%cells(i, j + 1) = fmt_py(v, '{:.0%}')
         tbl%cell_colors(i, j + 1) = centred_heat(v, vmin, vmax)
      end if
   end do
end do
tbl%col_colors(1) = '#ffffff'
if (present(hline_rows)) then
   do i = 1, size(hline_rows)
      if (hline_rows(i) >= 1 .and. hline_rows(i) <= na) tbl%line_after(hline_rows(i)) = .true.
   end do
end if
end function periodic_returns_table

function returns_corr_table(prices, freq, title) result(tbl)
! plot_returns_corr_table: pairwise correlation of the freq-returns (relative), '{:.0%}', PiYG
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: freq, title
type(table_t) :: tbl
type(tseries) :: r
real(dp), allocatable :: c(:, :)
integer :: i, j, n
r = to_returns(prices, return_type=RT_RELATIVE, freq=freq)
c = compute_masked_covar_corr(r%x, is_covar=.false.)
n = size(prices%names)
call table_new(tbl, n, n + 1, title, TABLE_FS)
tbl%header(1) = ''
do j = 1, n
   tbl%header(j + 1) = prices%names(j)
end do
do i = 1, n
   tbl%cells(i, 1) = prices%names(i)
   do j = 1, n
      tbl%cells(i, j + 1) = fmt_cell(c(i, j), '{:.0%}')
      ! plot_heatmap(center=0) with the data range: vrange = max |correlation|
      tbl%cell_colors(i, j + 1) = piyg(c(i, j), maxval(abs(c), mask=is_finite(c)))
   end do
end do
tbl%col_colors(1) = '#ffffff'
end function returns_corr_table

function piyg(v, vrange) result(col)
! matplotlib 'PiYG' colour of v in a seaborn heatmap with center=0: the colormap position
! 0.5 + v / (2 vrange) (vrange default 1), the 256-entry lookup table interpolated linearly
! between the 11 ColorBrewer anchors
real(dp), intent(in) :: v
real(dp), intent(in), optional :: vrange
character(len=7) :: col
character(len=7), parameter :: keys(11) = ['#8e0152', '#c51b7d', '#de77ae', '#f1b6da', &
   '#fde0ef', '#f7f7f7', '#e6f5d0', '#b8e186', '#7fbc41', '#4d9221', '#276419']
real(dp) :: t, u, vr
integer :: k, r1, g1, b1, r2, g2, b2
character(len=7) :: ka, kb
if (is_nan(v)) then
   col = '#ffffff'
   return
end if
vr = 1.0_dp; if (present(vrange)) vr = max(vrange, 1.0e-12_dp)
t = max(0.0_dp, min(1.0_dp, 0.5_dp + 0.5_dp*v/vr))
k = min(255, int(t*256.0_dp))
u = 10.0_dp*k/255.0_dp
k = min(10, int(u))
u = u - k
ka = keys(k + 1); kb = keys(min(11, k + 2))
read (ka(2:3), '(z2)') r1; read (ka(4:5), '(z2)') g1; read (ka(6:7), '(z2)') b1
read (kb(2:3), '(z2)') r2; read (kb(4:5), '(z2)') g2; read (kb(6:7), '(z2)') b2
write (col, "('#',3z2.2)") nint(r1 + u*(r2 - r1)), nint(g1 + u*(g2 - g1)), nint(b1 + u*(b2 - b1))
do k = 2, 7
   if (col(k:k) >= 'A' .and. col(k:k) <= 'F') col(k:k) = achar(iachar(col(k:k)) + 32)
end do
end function piyg

function centred_heat(v, vmin, vmax) result(col)
! RdYlGn colour of v in a seaborn heatmap with center=0 and vmin / vmax: values clipped to
! [vmin, vmax] on the colormap symmetric around zero, vrange = max(vmax, -vmin)
real(dp), intent(in) :: v, vmin, vmax
character(len=7) :: col
real(dp) :: vr
if (is_nan(v)) then
   col = '#ffffff'
   return
end if
vr = max(abs(vmax), abs(vmin), 1.0e-12_dp)
col = heat_color(max(vmin, min(vmax, v)), -vr, vr)
end function centred_heat

function monthly_returns_heatmap(dates, nav, title, max_years) result(tbl)
! PortfolioData.plot_monthly_returns_heatmap / plot_returns_heatmap: years (latest first) by
! Jan..Dec plus YTD, '{:.1%}', RdYlGn colours with an independent YTD colour scale
integer, intent(in) :: dates(:)
real(dp), intent(in) :: nav(:)
character(len=*), intent(in) :: title
integer, intent(in), optional :: max_years
type(table_t) :: tbl
integer, allocatable :: years(:)
real(dp), allocatable :: table(:, :)
logical, allocatable :: ok(:)
character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', &
   'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
integer :: ny, i, j, k, nshow
real(dp) :: vmin, vmax, ymin, ymax
ok = .not. is_nan(nav)
call compute_periodic_returns_table(pack(dates, ok), pack(nav, ok), years, table)
ny = size(years)
nshow = ny
if (present(max_years)) nshow = min(ny, max_years)
call table_new(tbl, nshow, 14, title, TABLE_FS)
tbl%header(1) = ''
tbl%header(2:13) = mon
tbl%header(14) = 'YTD'
! _scale_returns_heatmap_colors on the displayed years: months and YTD on separate symmetric
! ranges (max |return| of each block), drawn with vmin = -1, vmax = 1, center = 0
associate (shown => table(ny - nshow + 1:ny, :))
   if (any(is_finite(shown(:, 1:12)))) then
      vmax = maxval(abs(shown(:, 1:12)), mask=is_finite(shown(:, 1:12)))
   else
      vmax = 1
   end if
   if (any(is_finite(shown(:, 13)))) then
      ymax = maxval(abs(shown(:, 13)), mask=is_finite(shown(:, 13)))
   else
      ymax = 1
   end if
end associate
vmin = -vmax; ymin = -ymax
do k = 1, nshow
   i = ny - k + 1                    ! is_inverse_order
   tbl%cells(k, 1) = fmt_int(years(i))
   do j = 1, 13
      tbl%cells(k, j + 1) = fmt_cell(table(i, j), '{:.1%}')
      if (j <= 12) then
         tbl%cell_colors(k, j + 1) = heat_color(table(i, j), min(vmin, -vmax), max(vmax, -vmin))
      else
         tbl%cell_colors(k, j + 1) = heat_color(table(i, j), min(ymin, -ymax), max(ymax, -ymin))
      end if
   end do
end do
tbl%col_colors(1) = '#ffffff'
end function monthly_returns_heatmap

! ================================================================ panels

subroutine regime_shading(dates, bench, freq, sh)
! add_bnb_regime_shadows: classify the benchmark's freq-returns into Bear / Normal / Bull
! (BenchmarkReturnsQuantilesRegime, q = [0, .16, .84, 1]) and shade [previous date, date] in the
! regime colour, the span before the first classified date in the first colour
integer, intent(in) :: dates(:)
real(dp), intent(in) :: bench(:)
character(len=*), intent(in) :: freq
type(shading_t), intent(out) :: sh
type(tseries) :: p, sr
integer, allocatable :: rid(:)
real(dp) :: x(size(dates), 1)
integer :: n, k, m
logical :: ok(size(dates))
ok = .not. is_nan(bench)
allocate (sh%start(0), sh%end(0), sh%color(0))
if (count(ok) < 10) return
x(:, 1) = bench
p = ts_new(pack(dates, ok), reshape(pack(x(:, 1), ok), [count(ok), 1]), ['benchmark'])
call returns_quantiles_sampled_returns_with_regime_id(p, 'benchmark', sr, rid, freq)
n = size(sr%dates)
if (n == 0) return
deallocate (sh%start, sh%end, sh%color)
allocate (sh%start(n), sh%end(n), sh%color(n))
m = 0
if (rid(1) >= 0 .and. rid(1) <= 2) then
   m = m + 1
   sh%start(m) = dates(1); sh%end(m) = sr%dates(1); sh%color(m) = REGIME_COLORS(rid(1) + 1)
end if
do k = 2, n
   if (rid(k) < 0 .or. rid(k) > 2) cycle
   m = m + 1
   sh%start(m) = sr%dates(k - 1); sh%end(m) = sr%dates(k); sh%color(m) = REGIME_COLORS(rid(k) + 1)
end do
sh%start = sh%start(1:m); sh%end = sh%end(1:m); sh%color = sh%color(1:m)
end subroutine regime_shading

subroutine draw_series(c, title, dates, x, labels, yfmt, sh, legend_loc, y_min, y_max, zero_line, &
   x_date_freq, colors)
! chart_lines with optional regime shading
type(canvas_t), intent(inout) :: c
character(len=*), intent(in) :: title, yfmt
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: labels(:)
type(shading_t), intent(in), optional :: sh
character(len=*), intent(in), optional :: legend_loc, x_date_freq
real(dp), intent(in), optional :: y_min, y_max
logical, intent(in), optional :: zero_line
character(len=*), intent(in), optional :: colors(:)
if (present(sh)) then
   call chart_lines(c, dates, x, labels, title, yfmt, FS, legend_loc, y_min, y_max, sh%start, &
      sh%end, sh%color, zero_line, colors, x_date_freq)
else
   call chart_lines(c, dates, x, labels, title, yfmt, FS, legend_loc, y_min, y_max, &
      zero_line=zero_line, colors=colors, x_date_freq=x_date_freq)
end if
end subroutine draw_series

subroutine panel_prices(r, r0, r1, c0, c1, prices, params, title, yfmt, sh, digits_to_show, &
   x_date_freq, stats, short)
! plot_prices: navs rebased to one with performance labels (P.a. return, Vol, Sharpe)
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1
type(tseries), intent(in) :: prices
type(perf_params_t), intent(in) :: params
character(len=*), intent(in) :: title, yfmt
type(shading_t), intent(in), optional :: sh
integer, intent(in), optional :: digits_to_show
character(len=*), intent(in), optional :: x_date_freq
integer, intent(in), optional :: stats(:)
logical, intent(in), optional :: short
type(canvas_t) :: c
character(len=256), allocatable :: labels(:)
integer :: d
d = 1; if (present(digits_to_show)) d = digits_to_show
labels = performance_labels(prices, params, stats, digits_to_show=d, short=short)
call report_canvas(r, r0, r1, c0, c1, c)
call draw_series(c, title, prices%dates, rebase(prices%x), labels, yfmt, sh, x_date_freq=x_date_freq)
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_prices

subroutine panel_drawdowns(r, r0, r1, c0, c1, prices, title, sh)
! plot_rolling_drawdowns (DdLegendType.SIMPLE): 'name, max dd=x, last=y', y limits (None, 0)
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: title
type(shading_t), intent(in), optional :: sh
type(canvas_t) :: c
real(dp), allocatable :: dd(:, :)
character(len=256), allocatable :: labels(:)
real(dp) :: avg, q, ext, last
integer :: j
allocate (dd(size(prices%dates), size(prices%names)), labels(size(prices%names)))
do j = 1, size(prices%names)
   dd(:, j) = compute_rolling_drawdowns(prices%x(:, j))
   call compute_avg_max_dd(dd(:, j), avg, q, ext, last, is_max=.false.)
   labels(j) = trim(prices%names(j))//', max dd='//fmt_py(ext, '{:.0%}')//', last='//fmt_py(last, '{:.0%}')
end do
call report_canvas(r, r0, r1, c0, c1, c)
call draw_series(c, title, prices%dates, dd, labels, '{:.0%}', sh, 'lower left', y_max=0.0_dp)
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_drawdowns

subroutine panel_time_under_water(r, r0, r1, c0, c1, prices, title, sh)
! plot_rolling_time_under_water (SIMPLE legend 'name, max=x, last=y'), calendar-day grid
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: title
type(shading_t), intent(in), optional :: sh
type(canvas_t) :: c
integer, allocatable :: od(:)
real(dp), allocatable :: dd(:), tuw(:), all(:, :)
character(len=256), allocatable :: labels(:)
real(dp) :: avg, q, ext, last
integer :: j
allocate (labels(size(prices%names)))
do j = 1, size(prices%names)
   call compute_rolling_drawdown_time_under_water(prices%dates, prices%x(:, j), out_dates=od, &
      drawdown=dd, time_under_water=tuw)
   if (j == 1) allocate (all(size(od), size(prices%names)))
   all(:, j) = tuw
   where (is_nan(dd)) all(:, j) = nan()
   call compute_avg_max_dd(tuw, avg, q, ext, last, is_max=.true.)
   labels(j) = trim(prices%names(j))//', max='//fmt_py(ext, '{:,.0f}')//', last='//fmt_py(last, '{:,.0f}')
end do
call report_canvas(r, r0, r1, c0, c1, c)
call draw_series(c, title, od, all, labels, '{:,.0f}', sh, 'upper left', y_min=0.0_dp)
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_time_under_water

subroutine panel_rolling_perf(r, r0, r1, c0, c1, prices, rps, roll_periods, roll_freq, &
   legend_kind, sh, d0, d1)
! plot_rolling_perf_stat: rolling Sharpe ('{:.2f}'), vol or total returns ('{:.2%}') with the
! title of compute_rolling_perf_stat; the computation uses the full history, the plot is
! restricted to [d0, d1]
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1, rps, roll_periods
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: roll_freq, legend_kind
type(shading_t), intent(in), optional :: sh
integer, intent(in), optional :: d0, d1
type(canvas_t) :: c
type(tseries) :: s
character(len=:), allocatable :: rf, title, vfmt
character(len=256), allocatable :: labels(:)
s = compute_rolling_perf_stat(prices, rps, roll_freq, roll_periods)
if (present(d0) .and. present(d1)) s = ts_locate(s, d0, d1)
rf = roll_freq
if (len_trim(rf) == 0) rf = infer_freq(prices%dates)
select case (rps)
case (RPS_SHARPE)
   title = 'Rolling Sharpe with '//trim(rf)//'-freq and roll_period='//fmt_int(roll_periods)
   vfmt = '{:.2f}'
case (RPS_VOL)
   title = 'Rolling Vol with '//trim(rf)//'-freq and roll_period='//fmt_int(roll_periods)
   vfmt = '{:.2%}'
case default
   title = 'Rolling total returns with '//trim(rf)//'-freq and roll_period='//fmt_int(roll_periods)
   vfmt = '{:.2%}'
end select
labels = legend_stats_labels(s%names, s%x, legend_kind, vfmt)
call report_canvas(r, r0, r1, c0, c1, c)
call draw_series(c, title, s%dates, s%x, labels, vfmt, sh, zero_line=(rps /= RPS_VOL))
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_rolling_perf

subroutine ewm_benchmark_betas(prices, benchmark, freq_beta, span, rets, loadings)
! MultiAssetsReport: EwmLinearModel of the freq_beta log-returns of the assets on the benchmark
! (span, is_x_correlated, EWMA mean adjustment, X0 init, warm-up = span); rets keeps the
! returns of prices (benchmark included), loadings(t, assets without benchmark)
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark, freq_beta
integer, intent(in) :: span
type(tseries), intent(out) :: rets
real(dp), allocatable, intent(out) :: loadings(:, :)
type(linear_model_t) :: m
type(tseries) :: y
integer :: jb
rets = to_returns(prices, is_log_returns=.true., freq=freq_beta)
jb = col_index(rets, benchmark)
y = ts_drop(rets, benchmark)
m = linear_model_new(rets%dates, rets%x(:, jb:jb), y%x)
call ewm_linear_model_fit(m, span=real(span, dp), is_x_correlated=.true., &
   mean_adj_type=MEAN_ADJ_EWMA, init_type=INIT_X0, warmup_period=span)
loadings = m%loadings(:, 1, :)
end subroutine ewm_benchmark_betas

subroutine panel_perf_bars(r, r0, r1, c0, c1, prices, benchmark, params, stat, title, &
   digits_to_show, sharpe_digits)
! plot_ra_perf_bars: one horizontal bar per asset of the statistic from the benchmark table,
! RdYlGn colours over the values
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1, stat
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark, title
type(perf_params_t), intent(in) :: params
integer, intent(in), optional :: digits_to_show, sharpe_digits
type(canvas_t) :: c
type(perf_table_t) :: t
character(len=7), allocatable :: cols(:)
real(dp) :: vmin, vmax
integer :: i
if (len_trim(benchmark) > 0) then
   t = compute_ra_perf_table_with_benchmark(prices, benchmark, params)
else
   t = compute_ra_perf_table(prices, params)
end if
allocate (cols(size(t%assets)))
vmin = minval(t%values(:, stat), mask=is_finite(t%values(:, stat)))
vmax = maxval(t%values(:, stat), mask=is_finite(t%values(:, stat)))
do i = 1, size(t%assets)
   cols(i) = blend(heat_color(t%values(i, stat), vmin, vmax), 0.75_dp)
end do
call report_canvas(r, r0, r1, c0, c1, c)
call chart_hbars(c, reshape(t%values(:, stat), [size(t%assets), 1]), t%assets, title, &
   perf_column_format(stat, digits_to_show, sharpe_digits), FS, colors=cols)
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_perf_bars

subroutine panel_regime_data(r, r0, r1, c0, c1, prices, benchmark, params, freq, title, legend_loc)
! plot_regime_data (REGIME_SHARPE, '{:.2f}'): stacked bars of the Bear / Normal / Bull Sharpe
! contributions per asset with their totals
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark, freq, title
type(perf_params_t), intent(in) :: params
character(len=*), intent(in), optional :: legend_loc
type(canvas_t) :: c
real(dp), allocatable :: ravg(:, :), rpa(:, :), rsh(:, :)
type(perf_table_t) :: t
character(len=24), parameter :: series(3) = [character(len=24) :: 'Bear-Sharpe', &
   'Normal-Sharpe', 'Bull-Sharpe']
call compute_bnb_regimes_pa_perf_table(prices, benchmark, ravg, rpa, rsh, t, freq=freq, &
   perf_params=params)
call report_canvas(r, r0, r1, c0, c1, c)
if (present(legend_loc)) then
   call chart_stacked_bars(c, rsh, t%assets, series, REGIME_COLORS, title, '{:.2f}', FS, &
      legend_loc=legend_loc, reverse_legend=.true.)
else
   call chart_stacked_bars(c, rsh, t%assets, series, REGIME_COLORS, title, '{:.2f}', FS, &
      legend_loc='upper center', reverse_legend=.true.)
end if
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_regime_data

subroutine panel_vol_regimes(r, r0, r1, c0, c1, prices, benchmark, freq, title)
! plot_vol_regimes / plot_regime_boxplot: boxplots of the freq-returns of each asset in the
! benchmark volatility quartile regimes (BenchmarkVolsQuantilesRegime, q = 4)
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark, freq, title
type(canvas_t) :: c
type(tseries) :: sr
integer, allocatable :: rid(:)
real(dp), allocatable :: edges(:)
character(len=48) :: groups(4)
character(len=:), allocatable :: pre
integer :: k, n
call vols_quantiles_sampled_returns_with_regime_id(prices, benchmark, sr, rid, freq, q=4, edges=edges)
pre = trim(benchmark)//' vol'
n = size(edges) + 1
do k = 1, n
   if (k == 1) then
      groups(k) = pre//'<'//fmt_py(edges(1), '{:.0%}')
   else if (k == n) then
      groups(k) = pre//'>'//fmt_py(edges(n - 1), '{:.0%}')
   else
      groups(k) = pre//'=('//fmt_py(edges(k - 1), '{:.0%}')//', '//fmt_py(edges(k), '{:.0%}')//']'
   end if
end do
call report_canvas(r, r0, r1, c0, c1, c)
! .iloc[1:]: the first (start-date) row is dropped
call chart_boxplot(c, sr%x(2:, :), rid(2:) + 1, groups(1:n), sr%names, title, '{:.0%}', FS, &
   'avg regime return')
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_vol_regimes

subroutine panel_returns_scatter(r, r0, r1, c0, c1, prices, benchmark, freq, title, ci_band)
! plot_returns_scatter (order 2): freq-returns of each asset against the benchmark with the
! quadratic fit per asset and its equation 'y=+aX²+bX+c, R²=r' in the legend; as
! melt_scatter_data_with_xvar, only the dates where every column has a return are used;
! ci_band draws the regplot 95% band (ci=95 unless the caller passes ci=None)
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark, freq, title
logical, intent(in), optional :: ci_band
type(canvas_t) :: c
type(tseries) :: rt, y
character(len=256), allocatable :: labels(:)
real(dp) :: coef(0:2)
integer :: jb, h
rt = to_returns(prices, return_type=RT_RELATIVE, freq=freq, include_start_date=.true., &
   include_end_date=.true.)
rt = ts_dropna_rows(rt)
jb = col_index(rt, benchmark)
y = ts_drop(rt, benchmark)
allocate (labels(size(y%names)))
do h = 1, size(y%names)
   call polyfit_eval(rt%x(:, jb), y%x(:, h), 2, coef)
   labels(h) = trim(y%names(h))//': y='//fmt_py(coef(2), '{0:+0.2f}')//'X'//SUP2()//fmt_py(coef(1), '{0:+0.2f}')// &
      'X'//fmt_py(coef(0), '{0:+0.2f}')//', R'//SUP2()//'='//fmt_py(poly_r2(rt%x(:, jb), y%x(:, h), coef), '{0:.0%}')
end do
call report_canvas(r, r0, r1, c0, c1, c)
call chart_scatter(c, rt%x(:, jb), y%x, y%names, title, trim(benchmark), 'returns', '{:.1%}', FS, 2, labels, &
   ci_band=ci_band)
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_returns_scatter

function pick(cond, a, b) result(s)
! cond ? a : b for strings of any lengths
logical, intent(in) :: cond
character(len=*), intent(in) :: a, b
character(len=:), allocatable :: s
if (cond) then
   s = a
else
   s = b
end if
end function pick

function SUP2() result(s)
character(len=2) :: s
s = char(194)//char(178)
end function SUP2

! ================================================================ multi-asset factsheet

subroutine generate_multi_asset_factsheet(prices, file, benchmark, benchmark_prices, &
   add_benchmarks_to_navs, params, regime_freq, heatmap_freq, start_date, end_date, &
   factsheet_name, drop_1y_ra_perf_table, min_trailing_obs, recent_ra_perf_table_start_date, &
   config, report, rate_dates, rates, perf_columns, perf_stats_labels)
! generate_multi_asset_factsheet: one A4 page (gridspec 14 x 4) - left column: cumulative
! performance with bear/normal/bull regimes, running drawdowns, time under water, rolling
! Sharpe and vol, rolling EWM beta and cumulative alpha to the benchmark; right column: Sharpe
! and max-drawdown bars, RA performance table with beta to the benchmark (and the recent-period
! table unless drop_1y_ra_perf_table), YE returns heatmap, full / trailing correlation tables,
! regime Sharpe bars, vol-regime boxplots and the returns scatter. Defaults are the Python
! defaults (PERF_PARAMS: freq 'W-WED', regimes 'QE', 3y rolling Sharpe, 12-span ME betas);
! config (fetch_factsheet_config_kwargs) overrides them.
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: file, benchmark, regime_freq, heatmap_freq, &
   factsheet_name, recent_ra_perf_table_start_date
type(tseries), intent(in), optional :: benchmark_prices
logical, intent(in), optional :: add_benchmarks_to_navs, drop_1y_ra_perf_table
type(perf_params_t), intent(in), optional :: params
integer, intent(in), optional :: start_date, end_date, min_trailing_obs
type(factsheet_config_t), intent(in), optional :: config
type(report_t), intent(out), optional :: report
integer, intent(in), optional :: rate_dates(:), perf_columns(:), perf_stats_labels(:)
real(dp), intent(in), optional :: rates(:)
type(report_t) :: r
type(perf_params_t) :: pp, pp_recent
type(tseries) :: bp, px, pxb, pall, rets, p_loc, pb_loc, rx
integer, allocatable :: cols(:), plabels(:)
type(shading_t) :: sh
type(canvas_t) :: c
type(table_t) :: tbl
character(len=:), allocatable :: bench, rfreq, hfreq, title, name, nav_freq, xf
real(dp), allocatable :: loadings(:, :), alpha(:, :), x(:, :)
character(len=256), allocatable :: labels(:)
integer :: d0, d1, d_recent, d_corr, sharpe_window, vol_window, beta_span, j, i, jb, ntr, kb
character(len=8) :: freq_beta, freq_sharpe, corr_freq
logical :: add_b, drop_1y
real(dp) :: ppy
! ---- defaults (Python signature) and config overrides
pp = perf_params(freq='W-WED')
rfreq = 'QE'; hfreq = 'YE'
sharpe_window = 3*252; vol_window = 3*252
beta_span = 12; freq_beta = 'ME'; freq_sharpe = ''
corr_freq = 'W-WED'; xf = 'YE'
if (present(config)) then
   pp = factsheet_perf_params(config)
   rfreq = trim(config%freq_regime); hfreq = trim(config%heatmap_freq)
   sharpe_window = config%sharpe_rolling_window; vol_window = config%vol_rolling_window
   beta_span = config%factor_beta_span; freq_beta = config%freq_beta
   freq_sharpe = config%freq_sharpe; corr_freq = config%corr_freq; xf = trim(config%x_date_freq)
end if
if (present(params)) pp = params
call set_rates(pp, rate_dates, rates)
call resolve_columns(config, perf_columns, perf_stats_labels, cols, plabels)
if (present(regime_freq)) rfreq = regime_freq
if (present(heatmap_freq)) hfreq = heatmap_freq
add_b = .true.; if (present(add_benchmarks_to_navs)) add_b = add_benchmarks_to_navs
drop_1y = .true.; if (present(drop_1y_ra_perf_table)) drop_1y = drop_1y_ra_perf_table
ntr = 12; if (present(min_trailing_obs)) ntr = min_trailing_obs
! ---- benchmark resolution
if (present(benchmark_prices)) then
   bp = benchmark_prices
   bench = trim(bp%names(1))
   if (present(benchmark)) bench = benchmark
else
   bench = trim(prices%names(1))
   if (present(benchmark)) bench = benchmark
   if (col_index(prices, bench) == 0) call qis_warn('benchmark must be in prices')
   bp = ts_new(prices%dates, prices%x(:, col_index(prices, bench):col_index(prices, bench)), [bench])
end if
call validate_frequency(prices%dates, pp%freq_vol)
! ---- report data: MultiAssetsReport.get_prices
px = prices
! concat([benchmark_prices, prices]) without duplicated columns
pxb = ts_hcat(ts_new(prices%dates, reindex_ffill(bp%dates, bp%x, prices%dates), bp%names), px)
if (add_b) then
   pall = pxb
else
   pall = px
end if
d0 = NAT_DATE; d1 = NAT_DATE
if (present(start_date)) d0 = start_date
if (present(end_date)) d1 = end_date
p_loc = ts_locate(pall, d0, d1)
pb_loc = ts_locate(pxb, d0, d1)
nav_freq = infer_freq(prices%dates)
ppy = get_annualization_factor(trim(pp%freq))
d_corr = shift_date_by_years(p_loc%dates(size(p_loc%dates)), -max(1, ceiling(ntr/ppy)))
if (present(recent_ra_perf_table_start_date)) then
   d_recent = parse_date(recent_ra_perf_table_start_date)
else
   d_recent = parse_date(DEFAULT_RECENT_RA_PERF_TABLE_START_DATE)
end if
if (d_recent > p_loc%dates(size(p_loc%dates))) d_recent = p_loc%dates(1)
name = 'Multi-asset report: '//ts_period_str(p_loc)
if (present(factsheet_name)) name = factsheet_name
call report_new(r, name)
call report_add_page(r, name, 14, 4)
kb = col_index(pxb, bench)
call regime_shading(pb_loc%dates, pb_loc%x(:, kb), rfreq, sh)
! ---- left column
title = 'Cumulative performance ('//trim(pp%freq)//'-freq stats) with bear/normal/bull regimes of '// &
   bench//' '//rfreq//'-returns'
call panel_prices(r, 0, 2, 0, 2, p_loc, pp, title, '{:.0%}', sh, x_date_freq=xf, stats=plabels, &
   digits_to_show=cfg_digits(config, 1), short=cfg_short(config))
call panel_drawdowns(r, 2, 4, 0, 2, ts_locate(px_or_bench(px, pxb, bench), d0, d1), &
   'Running Drawdowns ('//nav_freq//'-freq)', sh)
call panel_time_under_water(r, 4, 6, 0, 2, ts_locate(px_or_bench(px, pxb, bench), d0, d1), &
   'Rolling time under water ('//nav_freq//'-freq)', sh)
call panel_rolling_perf(r, 6, 8, 0, 2, px_or_bench(px, pxb, bench), RPS_SHARPE, sharpe_window, &
   trim(freq_sharpe), 'FIRST_AVG_LAST', sh, p_loc%dates(1), p_loc%dates(size(p_loc%dates)))
call panel_rolling_perf(r, 8, 10, 0, 2, px_or_bench(px, pxb, bench), RPS_VOL, vol_window, &
   trim(freq_sharpe), 'FIRST_AVG_LAST', sh, p_loc%dates(1), p_loc%dates(size(p_loc%dates)))
! rolling beta and cumulative alpha
call ewm_benchmark_betas(px_or_bench(px, pxb, bench), bench, trim(freq_beta), beta_span, rets, loadings)
jb = col_index(rets, bench)
allocate (alpha(size(rets%dates), size(loadings, 2)), labels(size(loadings, 2)))
rx = ts_drop(rets, bench)
x = rx%x
do j = 1, size(loadings, 2)
   alpha(1, j) = nan()
   do i = 2, size(rets%dates)
      alpha(i, j) = x(i, j) - loadings(i - 1, j)*rets%x(i, jb)
   end do
   call nancumsum(alpha(:, j))
end do
labels = legend_stats_labels(rx%names, loadings, 'AVG_LAST', '{:,.2f}')
call report_canvas(r, 10, 12, 0, 2, c)
title = fmt_int(beta_span)//'-span rolling Beta of '//trim(freq_beta)//'-freq returns to '//bench// &
   ','//achar(10)//'estimation starting from '//fmt_date(rets%dates(1), DATE_FORMAT)
call draw_series(c, title, rets%dates, loadings, labels, '{:,.2f}', sh)
call report_add_chart(r, c, 10, 12, 0, 2)
labels = legend_stats_labels(rx%names, alpha, 'LAST_NONNAN', '{:,.0%}')
call report_canvas(r, 12, 14, 0, 2, c)
title = 'Cumulative alpha using '//fmt_int(beta_span)//'-span rolling Beta of '//trim(freq_beta)// &
   '-freq returns to '//bench
call draw_series(c, title, rets%dates, alpha, labels, '{:,.0%}', sh, zero_line=.true.)
call report_add_chart(r, c, 12, 14, 0, 2)
! ---- right column
call panel_perf_bars(r, 0, 2, 2, 3, p_loc, bench, pp, PS_SHARPE_RF0, &
   trim(perf_stat_names(PS_SHARPE_RF0))//': '//ts_period_str(p_loc))
call panel_perf_bars(r, 0, 2, 3, 4, p_loc, bench, pp, PS_MAX_DD, &
   trim(perf_stat_names(PS_MAX_DD))//': '//ts_period_str(p_loc))
title = 'RA performance table for '//trim(pp%freq_vol)//'-freq returns with beta to '//bench// &
   ': '//ts_period_str(p_loc)
tbl = ra_perf_benchmark_table(p_loc, bench, pp, cols, 'Asset', title, short=cfg_short(config))
if (drop_1y .or. size(prices%names) >= 8) then
   call report_add_table(r, tbl, 2, 4, 2, 4)
else
   call report_add_table(r, tbl, 2, 3, 2, 4)
   pp_recent = pp
   if (trim(infer_freq(bp%dates)) == 'B' .or. trim(infer_freq(bp%dates)) == 'D') pp_recent%freq_reg = 'W-WED'
   block
      type(tseries) :: pr
      pr = ts_locate(pxb_or_px(px, pxb, add_b), d_recent, p_loc%dates(size(p_loc%dates)))
      title = 'RA performance table for '//trim(pp%freq_vol)//'-freq returns with beta to '//bench// &
         ': '//ts_period_str(pr)
      tbl = ra_perf_benchmark_table(pr, bench, pp_recent, cols, 'Asset', title, short=cfg_short(config))
      call report_add_table(r, tbl, 3, 4, 2, 4)
   end block
end if
tbl = periodic_returns_table(p_loc, hfreq, title=hfreq//' Returns', date_format=cfg_date_format(config, hfreq))
call report_add_table(r, tbl, 4, 6, 2, 4)
if (size(p_loc%names) > 1) then
   tbl = returns_corr_table(p_loc, trim(corr_freq), 'Correlation of '//trim(corr_freq)//'-freq returns: '// &
      ts_period_str(p_loc))
   call report_add_table(r, tbl, 6, 8, 2, 3)
   block
      type(tseries) :: pc
      pc = ts_locate(p_loc, d_corr, p_loc%dates(size(p_loc%dates)))
      tbl = returns_corr_table(pc, trim(corr_freq), 'Correlation of '//trim(corr_freq)//'-freq returns: '// &
         ts_period_str(pc))
      call report_add_table(r, tbl, 6, 8, 3, 4)
   end block
end if
call panel_regime_data(r, 8, 10, 2, 4, ts_locate(px_or_bench(px, pxb, bench), d0, d1), bench, pp, rfreq, &
   'Sharpe in '//bench//' Bear/Normal/Bull '//rfreq//'-freq regimes')
call panel_vol_regimes(r, 10, 12, 2, 4, ts_locate(px_or_bench(px, pxb, bench), d0, d1), bench, rfreq, &
   'Boxplot of average '//rfreq//'-freq return conditional on volatility regime of '//bench)
call panel_returns_scatter(r, 12, 14, 2, 4, ts_locate(px_or_bench(px, pxb, bench), d0, d1), bench, &
   trim(pp%freq_reg), 'Scatterplot of '//trim(pp%freq_reg)//'-freq returns vs '//bench)
if (present(file)) call write_report(r, file)
if (present(report)) report = r
end subroutine generate_multi_asset_factsheet

function px_or_bench(px, pxb, bench) result(o)
! MultiAssetsReport.get_prices(benchmark=...): the prices, with the benchmark prepended when
! it is not one of their columns
type(tseries), intent(in) :: px, pxb
character(len=*), intent(in) :: bench
type(tseries) :: o
if (col_index(px, bench) > 0) then
   o = px
else
   o = pxb
end if
end function px_or_bench

function pxb_or_px(px, pxb, add_b) result(o)
type(tseries), intent(in) :: px, pxb
logical, intent(in) :: add_b
type(tseries) :: o
if (add_b) then
   o = pxb
else
   o = px
end if
end function pxb_or_px

subroutine nancumsum(x)
! pandas cumsum: NaN stays NaN and is skipped in the running sum
real(dp), intent(inout) :: x(:)
real(dp) :: s
integer :: i
s = 0.0_dp
do i = 1, size(x)
   if (.not. is_nan(x(i))) then
      s = s + x(i)
      x(i) = s
   end if
end do
end subroutine nancumsum

subroutine validate_frequency(dates, freq)
! validate_reporting_frequency: warn when the reporting grid is finer than the data
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: freq
real(dp) :: span_years, ppy
if (size(dates) < 2) return
span_years = (dates(size(dates)) - dates(1))/365.25_dp
if (span_years <= 0) return
ppy = get_annualization_factor(trim(freq))
if (ppy > 1.5_dp*size(dates)/span_years) call qis_warn('reporting_frequency='//trim(freq)// &
   ' is finer than the input data sampling frequency')
end subroutine validate_frequency

! ================================================================ strategy factsheet

subroutine generate_strategy_factsheet(pd, benchmark_prices, file, params, regime_freq, &
   regime_benchmark, weights_freq, turnover_rolling_period, cost_rolling_period, &
   factor_beta_span, freq_beta, sharpe_rolling_window, freq_sharpe, start_date, end_date, &
   factsheet_name, recent_ra_perf_table_start_date, monthly_returns_heatmap_max_years, &
   add_performance_inference_sheet, add_drawdown_analysis_sheet, benchmark_drawdown_min_depth, &
   config, instrument_names, report, rate_dates, rates, perf_columns, perf_stats_labels, &
   group_data, lookthrough_matrix, lookthrough_groups, is_grouped, freq_turnover, freq_cost, &
   add_current_position_var_risk_sheet, add_grouped_weights_sheet, &
   add_performance_risk_attribution_sheet, add_grouped_exposures, add_grouped_cum_pnl, &
   add_instrument_history_report, alpha_coverage, ytd_start_date, ytd_end_date, &
   weights_change_lag, freq_var, var_span, vol_rolling_window, is_1y_exposures, asset_tail_count, &
   signal_data, add_current_signal_report, add_weight_change_report, y_limits_signal, &
   weight_report_start_date, weight_report_end_date, signal_group_data, signal_group_order)
! generate_strategy_factsheet: page one (gridspec 14 x 4) - cumulative performance of the
! strategy with regime shading, running drawdowns, time under water, rolling total returns,
! exposures (weights_freq stacked bars), rolling two-sided turnover and costs (freq_turnover /
! freq_cost grids); RA performance tables with beta to the regime benchmark (full period and
! from recent_ra_perf_table_start_date; one table with the group navs when grouped), monthly
! returns heatmap, YE returns of strategy (groups) and benchmark, Sharpe attribution to the
! benchmark regimes, P&L and P&L-risk attribution by instrument and the number of investable /
! invested instruments. is_grouped (with group_data labels per instrument or a look-through
! matrix aligned to the instruments; automatic from 10 instruments) switches the exposure,
! turnover, cost, table and regime panels to portfolio groups. Then the pages of qis: the
! full-history monthly heatmap when needed, the performance inference appendix (default on)
! with the coverage audit pages of an alpha_coverage policy, the optional add_* sheets (current
! position 99% VaR and risk profile, grouped weights, current signal and weight change with
! signal_data, P&L and risk attribution, grouped
! exposures, grouped cumulative P&L, instrument history) and the drawdown analysis page (default
! on). rate_dates / rates (or config) are the rates_data of PerfParams: excess-return statistics
! and the cash rate of the inference appendix. ytd_start_date / ytd_end_date are the
! ytd_attribution_time_period of the attribution sheet (default the year to date of end_date).
! signal_data is PortfolioData.strategy_signal_data (StrategySignalData, panels on its own dates
! with the instrument columns): with it add_current_signal_report adds the signals by group 20
! observations before and at the end (y limits y_limits_signal, default (-1, 1)) and
! add_weight_change_report the attribution of the weight changes by group over the last
! weights_change_lag periods of weight_report_start_date / weight_report_end_date (default
! start_date / end_date, else the full history); their groups are PortfolioData.group_data /
! group_order: signal_group_data (labels per instrument; default group_data, else one group per
! instrument) in signal_group_order (default the order of first appearance).
type(portfolio_data_t), intent(in) :: pd
type(tseries), intent(in) :: benchmark_prices
character(len=*), intent(in), optional :: file, regime_freq, regime_benchmark, weights_freq, &
   freq_beta, freq_sharpe, factsheet_name, recent_ra_perf_table_start_date, freq_turnover, freq_cost, &
   freq_var
type(perf_params_t), intent(in), optional :: params
integer, intent(in), optional :: turnover_rolling_period, cost_rolling_period, factor_beta_span, &
   sharpe_rolling_window, start_date, end_date, monthly_returns_heatmap_max_years, ytd_start_date, &
   ytd_end_date, weights_change_lag, vol_rolling_window, asset_tail_count
logical, intent(in), optional :: add_performance_inference_sheet, add_drawdown_analysis_sheet, &
   is_grouped, add_current_position_var_risk_sheet, add_grouped_weights_sheet, &
   add_performance_risk_attribution_sheet, add_grouped_exposures, add_grouped_cum_pnl, &
   add_instrument_history_report, is_1y_exposures
real(dp), intent(in), optional :: benchmark_drawdown_min_depth, var_span
type(factsheet_config_t), intent(in), optional :: config
character(len=*), intent(in), optional :: instrument_names(:)
type(report_t), intent(out), optional :: report
integer, intent(in), optional :: rate_dates(:), perf_columns(:), perf_stats_labels(:)
real(dp), intent(in), optional :: rates(:)
character(len=*), intent(in), optional :: group_data(:), lookthrough_groups(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
type(holdings_alpha_coverage_t), intent(in), optional :: alpha_coverage
type(strategy_signal_data_t), intent(in), optional :: signal_data
logical, intent(in), optional :: add_current_signal_report, add_weight_change_report
real(dp), intent(in), optional :: y_limits_signal(2)
integer, intent(in), optional :: weight_report_start_date, weight_report_end_date
character(len=*), intent(in), optional :: signal_group_data(:), signal_group_order(:)
type(signal_sheets_t) :: sig
type(report_t) :: r
type(perf_params_t) :: pp, pp_recent
type(tseries) :: bp, nav, joint, pvt, pr, pnb, gnav
integer, allocatable :: cols(:), plabels(:)
type(shading_t) :: sh
type(canvas_t) :: c
type(table_t) :: tbl
type(strategy_sheets_t) :: opt
character(len=:), allocatable :: rfreq, rbench, wfreq, fbeta, fsharpe, title, name, nav_freq, fturn, fcost
integer :: tw, cw, span, swin, d0, d1, d_recent, max_years, jb, i, ng
real(dp), allocatable :: w(:, :), turn(:, :), costs(:, :), counts(:, :), x(:, :), part(:, :)
integer, allocatable :: wd(:), rows(:), td(:)
character(len=256), allocatable :: labels(:)
character(len=64), allocatable :: names(:), gnames(:), snames(:)
logical :: add_inf, add_dd, grouped
! ---- defaults (Python signature) and config overrides
pp = perf_params(freq='W-WED')
rfreq = 'QE'; wfreq = 'W-WED'; fbeta = 'W-WED'; fsharpe = 'B'; fturn = 'B'; fcost = 'B'
tw = 260; cw = 260; span = 52; swin = 260
opt%freq_var = 'B'; opt%var_span = 33.0_dp; opt%vol_window = 13
if (present(config)) then
   pp = factsheet_perf_params(config)
   rfreq = trim(config%freq_regime); wfreq = trim(config%weights_freq); fbeta = trim(config%freq_beta)
   fsharpe = trim(config%freq_sharpe); tw = config%turnover_rolling_period
   cw = config%cost_rolling_period; span = config%factor_beta_span; swin = config%sharpe_rolling_window
   fturn = trim(config%freq_turnover); fcost = trim(config%freq_cost)
   opt%freq_var = config%freq_var; opt%var_span = config%var_span; opt%vol_window = config%vol_rolling_window
end if
if (present(params)) pp = params
call set_rates(pp, rate_dates, rates)
call resolve_columns(config, perf_columns, perf_stats_labels, cols, plabels)
if (present(regime_freq)) rfreq = regime_freq
if (present(weights_freq)) wfreq = weights_freq
if (present(freq_beta)) fbeta = freq_beta
if (present(freq_sharpe)) fsharpe = freq_sharpe
if (present(freq_turnover)) fturn = freq_turnover
if (present(freq_cost)) fcost = freq_cost
if (present(turnover_rolling_period)) tw = turnover_rolling_period
if (present(cost_rolling_period)) cw = cost_rolling_period
if (present(factor_beta_span)) span = factor_beta_span
if (present(sharpe_rolling_window)) swin = sharpe_rolling_window
if (present(freq_var)) opt%freq_var = freq_var
if (present(var_span)) opt%var_span = var_span
if (present(vol_rolling_window)) opt%vol_window = vol_rolling_window
max_years = 10; if (present(monthly_returns_heatmap_max_years)) max_years = monthly_returns_heatmap_max_years
add_inf = .true.; if (present(add_performance_inference_sheet)) add_inf = add_performance_inference_sheet
add_dd = .true.; if (present(add_drawdown_analysis_sheet)) add_dd = add_drawdown_analysis_sheet
rbench = trim(benchmark_prices%names(1))
if (present(regime_benchmark)) rbench = regime_benchmark
d0 = NAT_DATE; d1 = NAT_DATE
if (present(start_date)) d0 = start_date
if (present(end_date)) d1 = end_date
names = asset_names(pd)
if (present(instrument_names)) names = instrument_names
! ---- grouping: partition of the instruments (sorted labels, look-through columns first)
grouped = .false.; if (present(is_grouped)) grouped = is_grouped
ng = 0
if (present(group_data) .or. present(lookthrough_matrix)) then
   call resolve_groups(group_data, lookthrough_matrix, lookthrough_groups, part, gnames)
   ng = size(gnames)
end if
if (.not. grouped .and. size(names) >= 10) then
   call qis_warn('Using portfolio groups for a report with at least 10 assets')
   grouped = ng > 0
end if
if (grouped .and. ng == 0) then
   call qis_warn('is_grouped needs group_data or a lookthrough_matrix: ungrouped report')
   grouped = .false.
end if
! ---- data: benchmark reindexed on the nav dates, joint prices of strategy and benchmark
bp = ts_new(pd%dates, reindex_ffill(benchmark_prices%dates, benchmark_prices%x, pd%dates), &
   benchmark_prices%names)
nav = ts_locate(nav_ts(pd), d0, d1)
d0 = nav%dates(1); d1 = nav%dates(size(nav%dates))
call validate_frequency(nav%dates, pp%freq)
jb = col_index(bp, rbench)
joint = ts_dropna_rows(ts_hcat(nav, ts_new(bp%dates, bp%x(:, jb:jb), [rbench])))
pvt = ts_new(joint%dates, joint%x(:, 2:2), [rbench])
joint = ts_new(joint%dates, joint%x(:, 1:1), [pd%ticker])
nav_freq = infer_freq(joint%dates)
name = trim(pd%ticker)//' factsheet'
if (present(factsheet_name)) name = factsheet_name
call report_new(r, name)
call report_add_page(r, name, 14, 4)
call regime_shading(pvt%dates, pvt%x(:, 1), rfreq, sh)
! ---- left column
title = 'Cumulative performance ('//trim(pp%freq)//'-freq stats) with bear/normal/bull regimes of '// &
   rbench//' '//rfreq//'-returns'
call panel_prices(r, 0, 2, 0, 2, joint, pp, title, '{:,.1f}', sh, stats=plabels, short=cfg_short(config))
call panel_drawdowns(r, 2, 4, 0, 2, joint, 'Running Drawdowns ('//nav_freq//'-freq)', sh)
call panel_time_under_water(r, 4, 6, 0, 2, joint, 'Running Time under Water ('//nav_freq//'-freq)', sh)
call panel_rolling_perf(r, 6, 8, 0, 2, nav, RPS_TOTAL_RETURNS, swin, fsharpe, 'AVG_LAST', sh, d0, d1)
! exposures (instruments or groups)
rows = pack([(i, i = 1, size(pd%dates))], pd%dates >= d0 .and. pd%dates <= d1)
! get_weights(time_period=...): weekly ('W-WED' default) last values, forward filled, located
if (grouped) then
   call pd_get_weights_freq(pd, 'W-WED', td, w, partition=part, add_total=.false., start_date=d0, end_date=d1)
   snames = gnames
else
   call pd_get_weights_freq(pd, 'W-WED', td, w, start_date=d0, end_date=d1)
   snames = names
end if
if (len_trim(wfreq) > 0) then
   call resample_last_ffill(td, w, wfreq, wd, x)
else
   wd = td
   x = w
end if
labels = legend_stats_labels(snames, x, 'AVG_NONNAN_LAST', '{:.1%}')
call report_canvas(r, 8, 10, 0, 2, c)
call chart_stack_ts(c, wd, x, snames, labels, pick(len_trim(wfreq) > 0, 'Exposures ('//wfreq//'-freq)', &
   'Exposures'), '{:.1%}', FS, legend_ncols=2, legend_loc='upper center', legend_bbox=[0.5_dp, 1.05_dp])
call report_add_chart(r, c, 8, 10, 0, 2)
! turnover / costs: total first (asset_totals) then instruments or groups
if (grouped) then
   call pd_turnover_freq(pd, tw, fturn, td, turn, add_total=.true., partition=part)
else
   call pd_turnover_freq(pd, tw, fturn, td, turn, add_total=.true.)
end if
call locate_rows_inplace(td, turn, d0, d1)
labels = legend_stats_labels([character(len=64) :: pd%ticker, snames], turn, 'AVG_NONNAN_LAST', '{:,.2%}')
call report_canvas(r, 10, 12, 0, 2, c)
call draw_series(c, fmt_int(tw)//'-period rolling '//freq_label(fturn, td)//'-freq Two-sided Turnover', td, turn, &
   labels, '{:,.2%}', sh, colors=['#000000', (palette_color(i), i = 1, size(snames))])
call report_add_chart(r, c, 10, 12, 0, 2)
if (grouped) then
   call pd_costs_freq(pd, cw, fcost, td, costs, add_total=.true., partition=part)
else
   call pd_costs_freq(pd, cw, fcost, td, costs, add_total=.true.)
end if
call locate_rows_inplace(td, costs, d0, d1)
labels = legend_stats_labels([character(len=64) :: pd%ticker, snames], costs, 'AVG_NONNAN_LAST', '{:,.2%}')
call report_canvas(r, 12, 14, 0, 2, c)
call draw_series(c, fmt_int(cw)//'-period rolling '//freq_label(fcost, td)//'-freq Costs', td, costs, labels, &
   '{:,.2%}', sh, colors=['#000000', (palette_color(i), i = 1, size(snames))])
call report_add_chart(r, c, 12, 14, 0, 2)
! ---- right column: RA tables (portfolio and benchmark; with the group navs when grouped)
if (grouped) then
   gnav = total_nav_with_group_navs(pd, part, gnames, d0, d1)
   pnb = ts_hcat(gnav, ts_new(bp%dates, bp%x(:, jb:jb), [rbench]))
   tbl = strategy_ra_table(pnb, rbench, pp, 'with portfolio groups', cols, cfg_short(config))
   tbl%line_after(size(gnav%names)) = .true.
   call report_add_table(r, tbl, 0, 2, 2, 4)
else
   pnb = ts_hcat(nav, ts_new(bp%dates, bp%x(:, jb:jb), [rbench]))
   tbl = strategy_ra_table(pnb, rbench, pp, '', cols, cfg_short(config))
   call report_add_table(r, tbl, 0, 1, 2, 4)
   if (present(recent_ra_perf_table_start_date)) then
      d_recent = parse_date(recent_ra_perf_table_start_date)
   else
      d_recent = parse_date(DEFAULT_RECENT_RA_PERF_TABLE_START_DATE)
   end if
   if (d_recent > d1) d_recent = d0
   pp_recent = pp
   if (trim(infer_freq(bp%dates)) == 'B' .or. trim(infer_freq(bp%dates)) == 'D') pp_recent%freq_reg = 'W-WED'
   pr = ts_locate(pnb, d_recent, d1)
   tbl = strategy_ra_table(pr, rbench, pp_recent, '', cols, cfg_short(config))
   call report_add_table(r, tbl, 1, 2, 2, 4)
end if
! monthly returns heatmap
block
   integer :: y0, y1, mm, dd
   call date_to_ymd(d0, y0, mm, dd)
   call date_to_ymd(d1, y1, mm, dd)
   if (y1 - y0 + 1 > max_years) then
      title = 'Monthly Returns - Last '//fmt_int(max_years)//' Calendar Years'
   else
      title = 'Monthly Returns'
   end if
end block
tbl = monthly_returns_heatmap(nav%dates, nav%x(:, 1), title, max_years)
call report_add_table(r, tbl, 2, 4, 2, 4)
if (grouped) then
   tbl = periodic_returns_table(pnb, 'YE', title='YE-returns by groups', hline_rows=[1, size(gnav%names)], &
      date_format=cfg_date_format(config, 'YE'))
else
   tbl = periodic_returns_table(pnb, 'YE', title='YE-returns', hline_rows=[1], date_format=cfg_date_format(config, 'YE'))
end if
call report_add_table(r, tbl, 4, 6, 2, 4)
! regime data: benchmark first, then the portfolio (and its groups)
if (grouped) then
   call panel_regime_data(r, 6, 8, 2, 4, ts_hcat(gnav, ts_new(bp%dates, bp%x(:, jb:jb), [rbench]), b_first=.true.), &
      rbench, pp, rfreq, 'Sharpe ratio attribution by groups to '//rbench//' Bear/Normal/Bull regimes of '// &
      rfreq//' returns')
else
   call panel_regime_data(r, 6, 8, 2, 4, ts_hcat(nav, ts_new(bp%dates, bp%x(:, jb:jb), [rbench]), b_first=.true.), &
      rbench, pp, rfreq, 'Sharpe ratio attribution to '//rbench//' Bear/Normal/Bull regimes of '//rfreq//' returns')
end if
! performance attribution
call panel_attribution(r, 8, 10, 2, 4, pd, names, 1, d0, d1)
call panel_attribution(r, 10, 12, 2, 4, pd, names, 2, d0, d1)
counts = pd_get_num_investable_instruments(pd, d0, d1)
labels = legend_stats_labels([character(len=64) :: 'Investable', 'Invested'], counts, 'FIRST_AVG_LAST', '{:,.0f}')
call report_canvas(r, 12, 14, 2, 4, c)
call draw_series(c, 'Number of investable and invested instruments', pd%dates(rows), counts, labels, '{:,.0f}', sh)
call report_add_chart(r, c, 12, 14, 2, 4)
! ---- appendix pages
block
   integer :: y0, y1, mm, dd
   call date_to_ymd(d0, y0, mm, dd)
   call date_to_ymd(d1, y1, mm, dd)
   if (y1 - y0 + 1 > max_years) then
      call report_add_page(r, '', 1, 1)
      tbl = monthly_returns_heatmap(nav%dates, nav%x(:, 1), 'Monthly Returns - Full History')
      call report_add_table(r, tbl, 0, 1, 0, 1)
   end if
end block
if (add_inf) then
   block
      type(performance_inference_t) :: inf
      call compute_performance_inference(pd%dates, pd%nav, ts_new(bp%dates, bp%x(:, 1:1), bp%names(1:1)), &
         d0, d1, trim(pp%freq_vol), inf, rate_dates=pp%rate_dates, rates=pp%rates, &
         instrument_prices=ts_new(pd%dates, pd%prices), &
         weight_dates=pd%dates, weights=pd%weights, freq_beta=fbeta, factor_beta_span=span, &
         alpha_coverage=alpha_coverage)
      call inference_page(r, inf, trim(pd%ticker), trim(pp%freq_vol), fbeta, span, trim(bp%names(1)), .false., &
         present(alpha_coverage))
      if (present(alpha_coverage)) call coverage_audit_pages(r, inf, trim(pd%ticker), [character(len=64) :: pd%ticker], &
         trim(bp%names(1)), fbeta, span, alpha_coverage, instrument_names=names)
   end block
end if
! ---- optional sheets
opt%var_risk = .false.; if (present(add_current_position_var_risk_sheet)) opt%var_risk = add_current_position_var_risk_sheet
opt%grouped_weights = .false.; if (present(add_grouped_weights_sheet)) opt%grouped_weights = add_grouped_weights_sheet
opt%attribution = .false.
if (present(add_performance_risk_attribution_sheet)) opt%attribution = add_performance_risk_attribution_sheet
opt%grouped_exposures = .false.; if (present(add_grouped_exposures)) opt%grouped_exposures = add_grouped_exposures
opt%grouped_cum_pnl = .false.; if (present(add_grouped_cum_pnl)) opt%grouped_cum_pnl = add_grouped_cum_pnl
opt%history = .false.; if (present(add_instrument_history_report)) opt%history = add_instrument_history_report
opt%one_year = .false.; if (present(is_1y_exposures)) opt%one_year = is_1y_exposures
opt%lag = 20; if (present(weights_change_lag)) opt%lag = weights_change_lag
opt%tail = 10; if (present(asset_tail_count)) opt%tail = asset_tail_count
opt%freq_beta = fbeta; opt%span = span; opt%freq_regime = rfreq; opt%freq_vol = pp%freq_vol
call ytd_period(d1, opt%ytd0, opt%ytd1)
if (present(ytd_start_date)) opt%ytd0 = ytd_start_date
if (present(ytd_end_date)) opt%ytd1 = ytd_end_date
! signal sheets (with PortfolioData.strategy_signal_data)
if (present(add_current_signal_report)) sig%current_signal = add_current_signal_report
if (present(add_weight_change_report)) sig%weight_change = add_weight_change_report
if (present(y_limits_signal)) sig%y_limits = y_limits_signal
if (present(weight_report_start_date) .or. present(weight_report_end_date)) then
   sig%has_period = .true.
   sig%p0 = -huge(1); sig%p1 = huge(1)
   if (present(weight_report_start_date)) sig%p0 = weight_report_start_date
   if (present(weight_report_end_date)) sig%p1 = weight_report_end_date
else if (present(start_date) .or. present(end_date)) then
   sig%has_period = .true.
   sig%p0 = -huge(1); sig%p1 = huge(1)
   if (present(start_date)) sig%p0 = start_date
   if (present(end_date)) sig%p1 = end_date
end if
if (present(signal_data) .and. (sig%current_signal .or. sig%weight_change)) then
   if (present(signal_group_data)) then
      call signal_groups(signal_group_data, signal_group_order, sig)
   else if (present(group_data)) then
      call signal_groups(group_data, signal_group_order, sig)
   else
      call signal_groups(names, signal_group_order, sig)
   end if
end if
if (ng > 0) then
   if (present(signal_data)) then
      call strategy_optional_sheets(r, pd, names, ts_new(bp%dates, bp%x(:, jb:jb), [rbench]), pvt, d0, d1, &
         opt, part, gnames, ssd=signal_data, sig=sig)
   else
      call strategy_optional_sheets(r, pd, names, ts_new(bp%dates, bp%x(:, jb:jb), [rbench]), pvt, d0, d1, &
         opt, part, gnames)
   end if
else
   if (present(signal_data)) then
      call strategy_optional_sheets(r, pd, names, ts_new(bp%dates, bp%x(:, jb:jb), [rbench]), pvt, d0, d1, opt, &
         ssd=signal_data, sig=sig)
   else
      call strategy_optional_sheets(r, pd, names, ts_new(bp%dates, bp%x(:, jb:jb), [rbench]), pvt, d0, d1, opt)
   end if
end if
if (add_dd) then
   if (present(benchmark_drawdown_min_depth)) then
      call drawdown_analysis_page(r, nav, ts_locate(ts_new(bp%dates, bp%x(:, jb:jb), [rbench]), d0, d1), &
         benchmark_drawdown_min_depth)
   else
      call drawdown_analysis_page(r, nav, ts_locate(ts_new(bp%dates, bp%x(:, jb:jb), [rbench]), d0, d1), 0.10_dp)
   end if
end if
if (present(file)) call write_report(r, file)
if (present(report)) report = r
end subroutine generate_strategy_factsheet

subroutine panel_attribution(r, r0, r1, c0, c1, pd, names, metric, d0, d1, title_period)
! PortfolioData.plot_performance_attribution: one bar per instrument (sum shown as the total)
! for the metric 1 = PNL, 2 = PNL_RISK over [d0, d1]
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1, metric, d0, d1
type(portfolio_data_t), intent(in) :: pd
character(len=*), intent(in) :: names(:)
logical, intent(in), optional :: title_period
type(canvas_t) :: c
real(dp), allocatable :: attr(:)
character(len=:), allocatable :: title
if (metric == 1) then
   attr = pd_get_instruments_performance_attribution(pd, d0, d1)
   title = 'P&L Attribution, sum=portfolio performance, for period='//period_str(d0, d1)
else
   attr = pd_get_instruments_pnl_risk_attribution(pd, d0, d1)
   title = 'P&L Risk Attribution, sum=100%, for period='//period_str(d0, d1)
end if
call report_canvas(r, r0, r1, c0, c1, c)
call chart_stacked_bars(c, reshape(attr, [size(attr), 1]), names, [character(len=8) :: 'value'], &
   [character(len=7) :: '#1f77b4'], title, '{:,.1%}', FS, add_totals=.true., add_values=.false., legend_loc='none')
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_attribution

subroutine locate_rows_inplace(dates, x, d0, d1)
! TimePeriod(d0, d1).locate on a dated panel
integer, allocatable, intent(inout) :: dates(:)
real(dp), allocatable, intent(inout) :: x(:, :)
integer, intent(in) :: d0, d1
integer, allocatable :: rows(:)
integer :: i
rows = pack([(i, i = 1, size(dates))], dates >= d0 .and. dates <= d1)
dates = dates(rows)
x = x(rows, :)
end subroutine locate_rows_inplace

subroutine ytd_period(d1, y0, y1)
! qis.get_ytd_time_period relative to the report end: from the last day of the previous year
integer, intent(in) :: d1
integer, intent(out) :: y0, y1
integer :: y, m, d
call date_to_ymd(d1, y, m, d)
y0 = ymd_to_date(y - 1, 12, 31)
y1 = d1
end subroutine ytd_period

subroutine resolve_groups(group_data, lookthrough_matrix, lookthrough_groups, part, gnames)
! the instrument-by-group partition of the grouped reports: labels in sorted order (the
! categorical df_groups path), look-through rows (all-NaN row = no override) first
character(len=*), intent(in), optional :: group_data(:), lookthrough_groups(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
real(dp), allocatable, intent(out) :: part(:, :)
character(len=64), allocatable, intent(out) :: gnames(:)
character(len=group_len), allocatable :: g(:)
integer :: k
if (present(lookthrough_matrix)) then
   call resolve_group_partition(group_data, part, g, lookthrough_matrix, lookthrough_groups)
else
   call resolve_group_partition(group_data, part, g, group_order=sorted_labels(group_data))
end if
allocate (gnames(size(g)))
do k = 1, size(g)
   gnames(k) = g(k)
end do
end subroutine resolve_groups

function group_navs(pd, part, gnames, d0, d1) result(o)
! PortfolioData.get_group_navs: the instrument P&L located to [d0, d1], summed by group
! (fillna(0) @ partition) and compounded (returns_to_nav)
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: part(:, :)
character(len=*), intent(in) :: gnames(:)
integer, intent(in) :: d0, d1
type(tseries) :: o
real(dp), allocatable :: pnl(:, :), g(:, :)
integer, allocatable :: rows(:)
integer :: i
rows = pack([(i, i = 1, size(pd%dates))], pd%dates >= d0 .and. pd%dates <= d1)
pnl = get_instruments_pnl(pd)
g = aggregate_grouped_data(pnl(rows, :), part)
g = returns_to_nav(g)
o = ts_new(pd%dates(rows), g, gnames)
end function group_navs

function total_nav_with_group_navs(pd, part, gnames, d0, d1) result(o)
! PortfolioData.get_total_nav_with_group_navs: the portfolio nav and the group navs
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: part(:, :)
character(len=*), intent(in) :: gnames(:)
integer, intent(in) :: d0, d1
type(tseries) :: o
o = ts_hcat(ts_locate(nav_ts(pd), d0, d1), group_navs(pd, part, gnames, d0, d1))
end function total_nav_with_group_navs
subroutine strategy_optional_sheets(r, pd, names, bench, pivot, d0, d1, opt, part, gnames, ssd, sig)
! the optional add_* sheets of generate_strategy_factsheet, in the qis page order: current
! position 99% VaR and risk profile, grouped weights (past vs current date), the current signal
! and weight change reports (with the signal data ssd), P&L / risk /
! turnover / costs attribution (report period and year to date), grouped exposures, grouped
! cumulative P&L and the instrument history report; the grouped sheets need the partition
type(report_t), intent(inout) :: r
type(portfolio_data_t), intent(in) :: pd
character(len=*), intent(in) :: names(:)
type(tseries), intent(in) :: bench, pivot
integer, intent(in) :: d0, d1
type(strategy_sheets_t), intent(in) :: opt
real(dp), intent(in), optional :: part(:, :)
character(len=*), intent(in), optional :: gnames(:)
type(strategy_signal_data_t), intent(in), optional :: ssd
type(signal_sheets_t), intent(in), optional :: sig
type(shading_t) :: sh
character(len=*), parameter :: lf = achar(10)
character(len=:), allocatable :: tk
integer :: e0, e1
logical :: has_groups
tk = trim(pd%ticker)
has_groups = present(part) .and. present(gnames)
call regime_shading(pivot%dates, pivot%x(:, 1), opt%freq_regime, sh)
if (opt%var_risk .and. has_groups) call var_risk_sheet()
if (opt%grouped_weights .and. has_groups) call grouped_weights_sheet()
if (present(ssd) .and. present(sig)) then
   if (sig%current_signal) call current_signal_sheet(r, tk, names, ssd, sig, opt%tail)
   if (sig%weight_change) call weight_change_sheet(r, tk, names, ssd, sig, opt%lag, opt%tail)
end if
if (opt%attribution) call attribution_sheet()
! the exposure / P&L sheets: the trailing year with is_1y_exposures, else the report period
e0 = d0; e1 = d1
if (opt%one_year) e0 = shift_date_by_years(d1, -1)
if (opt%grouped_exposures .and. has_groups) call grouped_panels_sheet(.true.)
if (opt%grouped_cum_pnl .and. has_groups) call grouped_panels_sheet(.false.)
if (opt%history) call history_sheet()

contains

subroutine var_risk_sheet()
type(canvas_t) :: c
real(dp), allocatable :: v(:), x(:, :), shares(:, :), iv(:, :)
character(len=group_name_len), allocatable :: vn(:)
character(len=group_len) :: pn(2)
character(len=64), allocatable :: cats(:)
integer, allocatable :: vd(:), idx(:), rid(:)
integer :: period(2), k, i
real(dp) :: span
character(len=:), allocatable :: fv, sp, title
type(tseries) :: sr
fv = trim(opt%freq_var)
span = opt%var_span
sp = fmt_int(nint(span))
call report_add_page(r, tk//' 99%-Var and risk profile', 7, 4)
! current grouped VaR: last / max, independent / correlated
do k = 1, 4
   call prd_current_var(pd, part, gnames, v, vn, period, snapshot_period=merge(SNAPSHOT_LAST, SNAPSHOT_MAX, &
      mod(k, 2) == 1), is_grouped=.true., is_correlated=(k > 2), freq=fv, vol_span=span, start_date=d0, end_date=d1)
   select case (k)
   case (1); title = 'Independent '//fv//'-freq 99%-VAR with '//sp//'-span ewma vols:'//lf//fmt_date(period(2), '%d%b%Y')
   case (2); title = 'Max Independent '//fv//'-freq 99%-VAR with '//sp//'-span:'//lf// &
      fmt_date(period(1), '%d%b%Y')//'-'//fmt_date(period(2), '%d%b%Y')
   case (3); title = 'Correlated '//fv//'-freq 99%-VAR with '//sp//'-span ewma covar:'//lf//fmt_date(period(2), '%d%b%Y')
   case default; title = 'Max Correlated '//fv//'-freq 99%-VAR with '//sp//'-span:'//lf// &
      fmt_date(period(1), '%d%b%Y')//'-'//fmt_date(period(2), '%d%b%Y')
   end select
   call bar_panel(0, 1, k - 1, k, v, vn, title, '{:.2%}')
end do
! instrument VaR (independent): last / max
do k = 1, 2
   call prd_current_var(pd, part, gnames, v, vn, period, snapshot_period=merge(SNAPSHOT_LAST, SNAPSHOT_MAX, k == 1), &
      is_grouped=.false., is_correlated=.false., freq=fv, vol_span=span, start_date=d0, end_date=d1)
   if (k == 1) then
      title = 'Instrument independent '//fv//'-freq 99%-VAR with '//sp//'-span ewma vols: '//fmt_date(period(2), '%d%b%Y')
   else
      title = 'Max Independent '//fv//'-freq 99%-VAR with '//sp//'-span ewma vols: '//period_str(period(1), period(2))
   end if
   call bar_panel(1, 2, 2*(k - 1), 2*k, v, vn, title, '{:.2%}')
end do
! worst / best returns and the bottom / top contributors (report period and trailing year)
call prd_best_worst_returns(pd, opt%tail, v, vd, start_date=d0, end_date=d1)
allocate (cats(size(v)))
do i = 1, size(v)
   cats(i) = prd_date_label(vd(i))
end do
call bar_panel(2, 3, 0, 2, v, cats, 'Portfolio Worst/Best returns for '//period_str(d0, d1), '{:.2%}')
deallocate (cats)
call prd_contributors(pd, v, idx, num_assets=opt%tail, start_date=d0, end_date=d1)
allocate (cats(size(v)))
do i = 1, size(v)
   cats(i) = names(idx(i))
end do
if (size(names) > 2*opt%tail) then
   title = 'Bottom/Top-'//fmt_int(opt%tail)//' contributors'//lf//period_str(d0, d1)
else
   title = 'Bottom/Top contributors'//lf//period_str(d0, d1)
end if
call bar_panel(2, 3, 2, 3, v, cats, title, '{:.1%}')
deallocate (cats)
call prd_contributors(pd, v, idx, num_assets=opt%tail, start_date=shift_date_by_years(d1, -1), end_date=d1)
allocate (cats(size(v)))
do i = 1, size(v)
   cats(i) = names(idx(i))
end do
call bar_panel(2, 3, 3, 4, v, cats, 'Bottom/Top-'//fmt_int(opt%tail)//' contributors'//lf// &
   period_str(shift_date_by_years(d1, -1), d1), '{:.1%}')
deallocate (cats)
! risk attribution stacks (independent / correlated)
do k = 1, 2
   call prd_var_stack(pd, part, gnames, vd, shares, vn, is_grouped=.true., is_correlated=(k == 2), freq=fv, &
      vol_span=span, start_date=d0, end_date=d1)
   call report_canvas(r, 3, 4, 2*(k - 1), 2*k, c)
   call chart_stack_ts(c, vd, shares, vn, legend_stats_labels(vn, shares, 'AVG_NONNAN_LAST', '{:.1%}'), &
      'Risk Attribution with '//trim(merge('Independent', 'Correlated ', k == 1))//' '//fv//'-freq 99%-VAR with '// &
      sp//'-span ewma '//trim(merge('vols ', 'covar', k == 1)), '{:.1%}', FS)
   call report_add_chart(r, c, 3, 4, 2*(k - 1), 2*k)
end do
! grouped VaR time series (independent / correlated)
do k = 1, 2
   call prd_compute_portfolio_vars(pd, part, gnames, vd, x, vn, iv, is_correlated=(k == 2), freq=fv, vol_span=span, &
      start_date=d0, end_date=d1)
   call report_canvas(r, 4, 5, 2*(k - 1), 2*k, c)
   call draw_series(c, trim(merge('Independent', 'Correlated ', k == 1))//' '//fv//'-freq 99%-VAR with '//sp// &
      '-span ewma '//trim(merge('vols ', 'covar', k == 1)), vd, x, legend_stats_labels(vn, x, 'AVG_MIN_MAX_LAST', &
      '{:.2%}'), '{:.2%}', sh)
   call report_add_chart(r, c, 4, 5, 2*(k - 1), 2*k)
end do
! portfolio vols
call prd_compute_portfolio_vol(pd, vd, x, pn, freq=trim(opt%freq_vol), span=opt%vol_window, start_date=d0, end_date=d1)
call report_canvas(r, 5, 6, 2, 4, c)
call draw_series(c, 'Portfolio EWM '//fmt_int(opt%vol_window)//'-span vols of '//trim(opt%freq_vol)// &
   '-freq returns', vd, x, legend_stats_labels(pn, x, 'AVG_LAST', '{:.2%}'), '{:.2%}', sh)
call report_add_chart(r, c, 5, 6, 2, 4)
! holdings-weighted benchmark beta and the return attribution
call pd_compute_portfolio_benchmark_betas(pd, bench, vd, x, freq_beta=trim(opt%freq_beta), factor_beta_span=opt%span)
call locate_rows_inplace(vd, x, d0, d1)
call report_canvas(r, 5, 6, 0, 2, c)
call draw_series(c, 'Rolling '//fmt_int(opt%span)//'-span holdings-weighted beta ('//trim(opt%freq_beta)// &
   '-freq),'//lf//fmt_int(opt%span)//'-return warm-up, '//first_label(first_valid_date(vd, x)), vd, x, &
   legend_stats_labels(bench%names, x, 'AVG_NONNAN_LAST', '{:,.2f}'), '{:,.2f}', sh)
call report_add_chart(r, c, 5, 6, 0, 2)
call pd_compute_portfolio_benchmark_attribution(pd, bench, vd, x, freq_beta=trim(opt%freq_beta), &
   factor_beta_span=opt%span, start_date=d0, end_date=d1)
do i = 1, size(x, 2)
   call nancumsum(x(:, i))
end do
call report_canvas(r, 6, 7, 0, 2, c)
call draw_series(c, 'Cumulative return attribution using rolling '//fmt_int(opt%span)//'-span beta of '// &
   trim(opt%freq_beta)//'-freq returns', vd, x, legend_stats_labels([character(len=64) :: bench%names(1), 'Alpha'], x, &
   'LAST_NONNAN', '{:,.0%}'), '{:,.0%}', sh)
call report_add_chart(r, c, 6, 7, 0, 2)
! returns of the nav and group navs conditional on the benchmark regimes
call prd_vol_regimes_data(pd, bench%dates, bench%x(:, 1), trim(bench%names(1)), sr, rid, partition=part, &
   group_names=gnames, is_grouped=.true., freq=trim(opt%freq_regime), start_date=d0, end_date=d1)
call report_canvas(r, 6, 7, 2, 4, c)
block
   integer, allocatable :: keep(:)
   keep = pack([(i, i = 1, size(rid))], rid >= 0)
   call chart_boxplot(c, sr%x(keep, :), rid(keep) + 1, [character(len=16) :: 'Bear', 'Normal', 'Bull'], sr%names, &
      trim(opt%freq_regime)//'-returns by groups conditional on vols '//trim(bench%names(1)), '{:.0%}', FS)
end block
call report_add_chart(r, c, 6, 7, 2, 4)
end subroutine var_risk_sheet

subroutine grouped_weights_sheet()
real(dp), allocatable :: agg(:, :, :), byi(:, :, :), v(:, :)
logical, allocatable :: members(:, :)
character(len=group_len), allocatable :: gn(:)
character(len=64), allocatable :: cats(:)
character(len=16) :: dl(2)
integer, allocatable :: dates(:), sel(:)
integer :: ic, ip, g, nrows, k, i
call prd_get_grouped_long_short_weights(pd, part, gnames, dates, agg, byi, members, gn, weights_freq='', &
   total_column='Total', start_date=d0, end_date=d1)
call prd_compact_groups(agg, byi, members, gn)
ic = size(dates)
ip = searchsorted_right(dates, dates(ic) - opt%lag)
ip = max(1, ip)
dl(1) = fmt_date(dates(ip), '%d%b%Y'); dl(2) = fmt_date(dates(ic), '%d%b%Y')
nrows = 1 + (size(gn) - 1 + 1)/2
call report_add_page(r, tk//' Weights by groups for past date '//trim(dl(1))//'  and current date '//trim(dl(2)), &
   nrows, 2)
allocate (v(size(gn), 3), cats(size(gn)))
do k = 1, 2
   do g = 1, size(gn)
      cats(g) = gn(g)
      v(g, :) = agg(merge(ip, ic, k == 1), :, g)
   end do
   call grouped_bars(0, 1, k - 1, k, v, cats, LS_COLUMNS, pick(k == 1, 'Aggregated by groups on past date', &
      'Weights by groups on current date')//' '//trim(dl(k)))
end do
k = 0
do g = 1, size(gn)
   if (trim(gn(g)) == 'Total') cycle
   sel = pack([(i, i = 1, size(members, 1))], members(:, g))
   deallocate (v, cats)
   allocate (v(size(sel), 2), cats(size(sel)))
   do i = 1, size(sel)
      cats(i) = names(sel(i))
      v(i, 1) = byi(ip, sel(i), g)
      v(i, 2) = byi(ic, sel(i), g)
   end do
   call grouped_bars(1 + k/2, 2 + k/2, mod(k, 2), mod(k, 2) + 1, v, cats, dl, trim(gn(g))//' by instrument')
   k = k + 1
end do
end subroutine grouped_weights_sheet

subroutine attribution_sheet()
integer, parameter :: metrics(5) = [AM_PNL, AM_PNL_RISK, AM_TURNOVER, AM_VOL_ADJUSTED_TURNOVER, AM_COSTS]
real(dp), allocatable :: v(:)
integer :: k, j, p0, p1
character(len=:), allocatable :: title
call report_add_page(r, tk//' P&L and risk attribution by instrument', 5, 4)
do k = 1, 5
   do j = 1, 2
      if (j == 1) then
         p0 = d0; p1 = d1
      else
         p0 = opt%ytd0; p1 = opt%ytd1
      end if
      if (metrics(k) == AM_VOL_ADJUSTED_TURNOVER .and. .not. pd%has_dated_input_weights) then
         call report_add_text(r, 'Volatility-normalized weight turnover needs dated input weights', FS + 1.0_dp, &
            k - 1, k, 2*(j - 1), 2*j)
         cycle
      end if
      call prd_get_performance_attribution_data(pd, metrics(k), v, start_date=p0, end_date=p1)
      select case (metrics(k))
      case (AM_PNL); title = 'P&L Attribution, sum=portfolio performance'
      case (AM_PNL_RISK); title = 'P&L Risk Attribution, sum=100%'
      case (AM_TURNOVER); title = 'Instrument Annualised Turnover'
      case (AM_VOL_ADJUSTED_TURNOVER); title = 'Instrument Annualised Volatility-Normalized Weight Turnover'
      case default; title = 'Instrument Total Costs'
      end select
      call bar_panel(k - 1, k, 2*(j - 1), 2*j, v, names, title//', for period='//period_str(p0, p1), &
         merge('{:,.1%}', '{:,.2%}', metrics(k) /= AM_COSTS), totals=.true.)
   end do
end do
end subroutine attribution_sheet

subroutine grouped_panels_sheet(is_exposures)
! add_grouped_exposures (is_exposures) / add_grouped_cum_pnl: per group the aggregated
! Total / Net Long / Net Short and the instruments of the group
logical, intent(in) :: is_exposures
real(dp), allocatable :: agg(:, :, :), byi(:, :, :), x(:, :)
logical, allocatable :: members(:, :)
character(len=group_len), allocatable :: gn(:)
character(len=64), allocatable :: inames(:)
integer, allocatable :: dates(:), sel(:)
type(canvas_t) :: c
type(shading_t) :: sh1
character(len=16), allocatable :: lsn(:)
integer :: g, i
if (is_exposures) then
   call prd_get_grouped_long_short_weights(pd, part, gnames, dates, agg, byi, members, gn, start_date=e0, end_date=e1)
   call prd_compact_groups(agg, byi, members, gn)
   call report_add_page(r, tk//' Exposures by groups for period '//period_str(e0, e1), size(gn), 2)
else
   call prd_get_grouped_cum_pnls(pd, part, gnames, dates, agg, byi, members, gn, start_date=e0, end_date=e1)
   call report_add_page(r, tk//' P&L by groups for period '//period_str(e0, e1), size(gn), 2)
end if
if (opt%one_year) then
   call regime_shading(pivot%dates, pivot%x(:, 1), 'ME', sh1)
else
   sh1 = sh
end if
lsn = LS_COLUMNS
do g = 1, size(gn)
   x = agg(:, :, g)
   call report_canvas(r, g - 1, g, 0, 1, c)
   if (is_exposures) then
      call draw_series(c, trim(gn(g))//' aggregated', dates, x, legend_stats_labels(lsn, x, 'AVG_MIN_MAX_LAST', &
         '{:,.0%}'), '{:,.0%}', sh1, zero_line=.true.)
   else
      call draw_series(c, trim(gn(g))//' aggregated', dates, x, legend_stats_labels(lsn, x, 'LAST_NONNAN', &
         '{:,.0%}'), '{:,.0%}', sh1)
   end if
   call report_add_chart(r, c, g - 1, g, 0, 1)
   sel = pack([(i, i = 1, size(members, 1))], members(:, g))
   x = byi(:, sel, g)
   allocate (inames(size(sel)))
   do i = 1, size(sel)
      inames(i) = names(sel(i))
   end do
   call report_canvas(r, g - 1, g, 1, 2, c)
   if (is_exposures) then
      call draw_series(c, trim(gn(g))//' by instrument', dates, x, legend_stats_labels(inames, x, 'AVG_MIN_MAX_LAST', &
         '{:,.0%}'), '{:,.0%}', sh1, zero_line=.true.)
   else
      call draw_series(c, trim(gn(g))//' by instrument', dates, x, legend_stats_labels(inames, x, 'LAST_NONNAN', &
         '{:,.0%}'), '{:,.0%}', sh1)
   end if
   call report_add_chart(r, c, g - 1, g, 1, 2)
   deallocate (inames)
end do
end subroutine grouped_panels_sheet

subroutine history_sheet()
! generate_price_history_report on the located instrument prices: the risk-adjusted table
! (start / end date, P.a. return, vol, Sharpe, max DD, max DD / vol, skewness) and the price
! history (years of data per instrument)
integer, parameter :: hcols(8) = [COL_START_DATE, COL_END_DATE, PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0, PS_MAX_DD, &
   PS_MAX_DD_VOL, PS_SKEWNESS]
type(tseries) :: px
type(table_t) :: tbl
type(canvas_t) :: c
real(dp), allocatable :: dur(:)
integer :: j, i0, i1
character(len=64), allocatable :: rev(:)
px = ts_locate(ts_new(pd%dates, pd%prices, names), d0, d1)
call report_add_page(r, 'Program Instrument Universe', 1, 2)
tbl = ra_perf_table(px, perf_params(freq=trim(infer_freq(px%dates))), hcols, 'Asset', 'Risk-Adjusted Performance', &
   digits_to_show=1)
call report_add_table(r, tbl, 0, 1, 0, 1)
allocate (dur(size(names)), rev(size(names)))
do j = 1, size(names)
   i0 = 0; i1 = 0
   do i0 = 1, size(px%dates)
      if (.not. is_nan(px%x(i0, j))) exit
   end do
   do i1 = size(px%dates), 1, -1
      if (.not. is_nan(px%x(i1, j))) exit
   end do
   rev(size(names) - j + 1) = names(j)
   if (i0 <= size(px%dates) .and. i1 >= 1) then
      dur(size(names) - j + 1) = (px%dates(i1) - px%dates(i0))/365.0_dp
   else
      dur(size(names) - j + 1) = nan()
   end if
end do
call report_canvas(r, 0, 1, 1, 2, c)
call chart_hbars(c, reshape(dur, [size(dur), 1]), rev, 'Price History', '{:.1f}', FS)
call report_add_chart(r, c, 0, 1, 1, 2)
end subroutine history_sheet

subroutine bar_panel(r0, r1, c0, c1, v, cats, title, vfmt, totals)
integer, intent(in) :: r0, r1, c0, c1
real(dp), intent(in) :: v(:)
character(len=*), intent(in) :: cats(:), title, vfmt
logical, intent(in), optional :: totals
type(canvas_t) :: c
logical :: tot
tot = .false.; if (present(totals)) tot = totals
call report_canvas(r, r0, r1, c0, c1, c)
call chart_stacked_bars(c, reshape(v, [size(v), 1]), cats, [character(len=8) :: 'value'], &
   [character(len=7) :: '#1f77b4'], title, vfmt, FS, add_totals=tot, add_values=.not. tot, legend_loc='none')
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine bar_panel

subroutine grouped_bars(r0, r1, c0, c1, v, cats, series, title)
integer, intent(in) :: r0, r1, c0, c1
real(dp), intent(in) :: v(:, :)
character(len=*), intent(in) :: cats(:), series(:), title
type(canvas_t) :: c
character(len=7) :: cols(size(series))
integer :: k
do k = 1, size(series)
   cols(k) = palette_color(k)
end do
call report_canvas(r, r0, r1, c0, c1, c)
call chart_stacked_bars(c, v, cats, series, cols, title, '{:,.1%}', FS, add_values=.true., stacked=.false., &
   legend_loc='upper right')
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine grouped_bars

end subroutine strategy_optional_sheets

subroutine signal_groups(labels, order_labels, sig)
! PortfolioData.group_data / group_order as group codes: codes by first appearance of the
! labels; the display order is order_labels (labels present, merge_lists_unique with the sorted
! labels) or, by default, the order of first appearance (group_data.unique())
character(len=*), intent(in) :: labels(:)
character(len=*), intent(in), optional :: order_labels(:)
type(signal_sheets_t), intent(inout) :: sig
character(len=64) :: gn(size(labels)), tmp
integer :: i, k, ng, j
integer, allocatable :: srt(:)
ng = 0
allocate (sig%codes(size(labels)))
do i = 1, size(labels)
   k = 0
   do j = 1, ng
      if (trim(gn(j)) == trim(labels(i))) k = j
   end do
   if (k == 0) then
      ng = ng + 1
      gn(ng) = labels(i)
      k = ng
   end if
   sig%codes(i) = k
end do
allocate (sig%gnames(ng))
do j = 1, ng
   sig%gnames(j) = gn(j)
end do
if (.not. present(order_labels)) then
   sig%order = [(k, k = 1, ng)]
   return
end if
allocate (sig%order(0))
do i = 1, size(order_labels)
   do j = 1, ng
      if (trim(gn(j)) == trim(order_labels(i)) .and. .not. any(sig%order == j)) sig%order = [sig%order, j]
   end do
end do
! the remaining labels sorted (np.unique)
srt = [(k, k = 1, ng)]
do i = 2, ng
   k = srt(i); tmp = gn(k)
   j = i - 1
   do while (j >= 1)
      if (gn(srt(j)) <= tmp) exit
      srt(j + 1) = srt(j)
      j = j - 1
   end do
   srt(j + 1) = k
end do
do i = 1, ng
   if (.not. any(sig%order == srt(i))) sig%order = [sig%order, srt(i)]
end do
end subroutine signal_groups

subroutine current_signal_sheet(r, tk, names, ssd, sig, tail)
! generate_current_signal_report: 'Total by groups' (nan-mean signal of each group 20
! observations before the end and at the end) and one panel per group with the signals of its
! instruments (one 'All instruments' panel when there are more than 10 groups); side-by-side bars
! with the signal y limits
type(report_t), intent(inout) :: r
character(len=*), intent(in) :: tk, names(:)
type(strategy_signal_data_t), intent(in) :: ssd
type(signal_sheets_t), intent(in) :: sig
integer, intent(in) :: tail
type(current_signal_by_groups_t) :: cs
character(len=16) :: ser(2)
character(len=64), allocatable :: cats(:)
real(dp), allocatable :: v(:, :)
integer, allocatable :: sel(:)
integer :: ng, nk, g, i
cs = get_current_signal_by_groups(ssd, sig%codes, sig%order)
ser(1) = fmt_date(cs%last_date, DATE_FORMAT); ser(2) = fmt_date(cs%current_date, DATE_FORMAT)
ng = size(cs%group_ids)
nk = merge(2, ng + 1, ng > MAX_GROUPS_FOR_DETAIL_PANELS)
call report_add_page(r, tk//' Signals for period '//trim(ser(1))//' and '//trim(ser(2))//'; min, max = ['// &
   fmt_py(sig%y_limits(1), '{:0.2f}')//', '//fmt_py(sig%y_limits(2), '{:0.2f}')//']', nk/2 + mod(nk, 2), 2)
allocate (v(ng, 2), cats(ng))
do g = 1, ng
   cats(g) = sig%gnames(cs%group_ids(g))
   v(g, 1) = cs%last_mean(g); v(g, 2) = cs%current_mean(g)
end do
call asset_bars_panel(r, 0, v, cats, ser, 'Total by groups', '{:,.1f}', .false., .false., v(:, 2), 2, tail, &
   y_limits=sig%y_limits)
if (ng > MAX_GROUPS_FOR_DETAIL_PANELS) then
   allocate (sel(0))
   do g = 1, ng
      sel = [sel, pack([(i, i = 1, size(names))], sig%codes == cs%group_ids(g))]
   end do
   call instrument_panel(1, 'All instruments')
else
   do g = 1, ng
      sel = pack([(i, i = 1, size(names))], sig%codes == cs%group_ids(g))
      call instrument_panel(g, trim(sig%gnames(cs%group_ids(g))))
   end do
end if
contains
subroutine instrument_panel(idx, title)
   integer, intent(in) :: idx
   character(len=*), intent(in) :: title
   real(dp), allocatable :: w(:, :)
   character(len=64), allocatable :: nm(:)
   integer :: k
   allocate (w(size(sel), 2), nm(size(sel)))
   do k = 1, size(sel)
      nm(k) = names(sel(k))
      w(k, 1) = cs%last_signals(sel(k)); w(k, 2) = cs%current_signals(sel(k))
   end do
   call asset_bars_panel(r, idx, w, nm, ser, title, '{:,.1f}', .false., .false., w(:, 2), 2, tail, &
      y_limits=sig%y_limits)
end subroutine instrument_panel
end subroutine current_signal_sheet

subroutine weight_change_sheet(r, tk, names, ssd, sig, lag, tail)
! generate_weight_change_report(is_grouped=True, is_add_residual_to_momentum=True,
! group_deflator={'STIR': 0.1}): the joint attribution of the last weight change of each group
! (estimate_signal_changes_by_groups over the weight report period, sample_size = lag) as
! stacked bars of momentum (with the residual), carry, target vol and portfolio leverage
! changes per instrument with their totals, and the sums by group (deflated for STIR); one
! 'All instruments' panel replaces the group panels when there are more than 10 groups
type(report_t), intent(inout) :: r
character(len=*), intent(in) :: tk, names(:)
type(strategy_signal_data_t), intent(in) :: ssd
type(signal_sheets_t), intent(in) :: sig
integer, intent(in) :: lag, tail
type(signal_change_prediction_t), allocatable :: preds(:)
type(strategy_signal_data_t) :: loc
character(len=24), allocatable :: cols(:)
character(len=64), allocatable :: cats(:), allcats(:), gcats(:)
real(dp), allocatable :: agg(:, :), ac(:, :), allac(:, :), tmp(:, :)
integer :: ng, nk, g, j, nx, nc, ps, pe, n0
character(len=*), parameter :: post = ' (using deflator for STIR=0.10)'
if (sig%has_period) then
   loc = locate_period(ssd, sig%p0, sig%p1)
   preds = estimate_signal_changes_by_groups(loc, sig%codes, sig%order, sample_size=lag)
else
   preds = estimate_signal_changes_by_groups(ssd, sig%codes, sig%order, sample_size=lag)
end if
ng = size(preds)
nx = size(preds(1)%contributions, 2)
if (nx == 4) then
   cols = [character(len=24) :: 'momentum_change', 'carry_change', 'target_vol_change', 'port_leverage_change']
else
   cols = [character(len=24) :: 'momentum_change', 'target_vol_change', 'port_leverage_change']
end if
nc = size(cols)
ps = preds(1)%period_start; pe = preds(1)%period_end
nk = merge(2, ng + 1, ng > MAX_GROUPS_FOR_DETAIL_PANELS)
call report_add_page(r, tk//' Attribution of changes in weights for period '//fmt_date(ps, DATE_FORMAT)//' - '// &
   fmt_date(pe, DATE_FORMAT)//' using last '//fmt_int(lag)//' '//trim(infer_freq(ssd%dates))//'-freq periods', &
   nk/2 + mod(nk, 2), 2)
allocate (agg(ng, nc), cats(ng), allac(0, nc), allcats(0))
do g = 1, ng
   cats(g) = sig%gnames(sig%order(g))
   call group_frame(preds(g), ac)
   agg(g, :) = sum(merge(ac, 0.0_dp, .not. is_nan(ac)), dim=1)
   if (trim(cats(g)) == 'STIR') agg(g, :) = sum(merge(ac*0.1_dp, 0.0_dp, .not. is_nan(ac)), dim=1)
end do
call asset_bars_panel(r, 0, agg, cats, cols, 'Total by groups '//post, '{:,.1%}', .true., .true., &
   row_sums(agg), nc/2, tail, total_lines=.true.)
do g = 1, ng
   call group_frame(preds(g), ac)
   allocate (gcats(size(preds(g)%tickers)))
   do j = 1, size(gcats)
      gcats(j) = names(preds(g)%tickers(j))
   end do
   if (ng > MAX_GROUPS_FOR_DETAIL_PANELS) then
      n0 = size(allac, 1)
      allocate (tmp(n0 + size(ac, 1), nc))
      tmp(1:n0, :) = allac
      tmp(n0 + 1:, :) = ac
      call move_alloc(tmp, allac)
      allcats = [character(len=len(allcats)) :: allcats, gcats]
   else
      call asset_bars_panel(r, g, ac, gcats, cols, trim(cats(g)), '{:,.1%}', .true., .true., row_sums(ac), &
         nc/2, tail, total_lines=.true.)
   end if
   deallocate (gcats)
end do
if (ng > MAX_GROUPS_FOR_DETAIL_PANELS) call asset_bars_panel(r, 1, allac, allcats, cols, 'All instruments', &
   '{:,.1%}', .true., .true., row_sums(allac), nc/2, tail, total_lines=.true.)
contains
subroutine group_frame(p, f)
   ! df_ac: momentum_change + residual, (carry_change), target_vol_change, port_leverage_change
   type(signal_change_prediction_t), intent(in) :: p
   real(dp), allocatable, intent(out) :: f(:, :)
   allocate (f(size(p%tickers), nc))
   if (nx == 4) then
      f(:, 1) = p%contributions(:, 2) + p%residual
      f(:, 2) = p%contributions(:, 1)
      f(:, 3) = p%contributions(:, 3)
      f(:, 4) = p%contributions(:, 4)
   else
      f(:, 1) = p%contributions(:, 1) + p%residual
      f(:, 2) = p%contributions(:, 2)
      f(:, 3) = p%contributions(:, 3)
   end if
end subroutine group_frame
end subroutine weight_change_sheet

function row_sums(x) result(s)
! DataFrame.sum(axis=1) (NaN skipped)
real(dp), intent(in) :: x(:, :)
real(dp), allocatable :: s(:)
integer :: i
allocate (s(size(x, 1)))
do i = 1, size(x, 1)
   s(i) = sum(x(i, :), mask=.not. is_nan(x(i, :)))
end do
end function row_sums

subroutine asset_bars_panel(r, idx, v, cats, series, title, vfmt, stacked, additive, scores, ncols, tail, &
   y_limits, total_lines)
! plot_asset_bars on panel idx (row-major in a two-column page): more than 2 * tail rows keep
! the bottom / top tail by score (the title discloses the selection and, for additive data, the
! omitted sum); a percentage format becomes '{:.4%}' when every value is below 0.1%; then
! plot_bars with the legend at 'upper center' in ncols columns
type(report_t), intent(inout) :: r
integer, intent(in) :: idx, ncols, tail
real(dp), intent(in) :: v(:, :), scores(:)
character(len=*), intent(in) :: cats(:), series(:), title, vfmt
logical, intent(in) :: stacked, additive
real(dp), intent(in), optional :: y_limits(2)
logical, intent(in), optional :: total_lines
type(canvas_t) :: c
integer, allocatable :: sel(:), rk(:)
character(len=7), allocatable :: cols(:)
character(len=:), allocatable :: t, f
real(dp), allocatable :: rem(:)
real(dp) :: remv
integer :: n, i, j, k, r0, c0
n = size(v, 1)
t = title
f = trim(vfmt)
sel = [(i, i = 1, n)]
if (n > 2*tail) then
   ! stable ascending sort of the finite scores
   rk = pack([(i, i = 1, n)], is_finite(scores))
   do i = 2, size(rk)
      k = rk(i)
      j = i - 1
      do while (j >= 1)
         if (scores(rk(j)) <= scores(k)) exit
         rk(j + 1) = rk(j)
         j = j - 1
      end do
      rk(j + 1) = k
   end do
   sel = rk(1:min(tail, size(rk)))
   do i = max(1, size(rk) - tail + 1), size(rk)
      if (.not. any(sel == rk(i))) sel = [sel, rk(i)]
   end do
   if (size(sel) /= n) then
      ! selection_title: f'{title}\nBottom/top {count} by value; {omitted} omitted'.strip()
      t = title//achar(10)//'Bottom/top '//fmt_int(tail)//' by value; '//fmt_int(n - size(sel))//' omitted'
      do while (len(t) > 0)
         if (t(1:1) /= achar(10) .and. t(1:1) /= ' ') exit
         t = t(2:)
      end do
      if (additive) then
         allocate (rem(size(v, 2)))
         do j = 1, size(v, 2)
            rem(j) = sum_min1(v(:, j)) - sum_min1(v(sel, j))
         end do
         if (stacked) then
            remv = sum_min1(rem)
         else
            remv = rem(size(rem))
         end if
         t = t//'; omitted sum '//fmt_py(remv, f)
      end if
   else
      sel = [(i, i = 1, n)]
   end if
end if
if (index(f, '%') > 0 .and. size(sel) > 0) then
   if (any(.not. is_nan(v(sel, :)))) then
      if (maxval(abs(v(sel, :)), mask=.not. is_nan(v(sel, :))) < 0.001_dp) f = '{:.4%}'
   end if
end if
allocate (cols(size(series)))
do j = 1, size(series)
   cols(j) = palette_color(j)
end do
r0 = idx/2; c0 = mod(idx, 2)
call report_canvas(r, r0, r0 + 1, c0, c0 + 1, c)
if (present(y_limits)) then
   call chart_stacked_bars(c, v(sel, :), cats(sel), series, cols, t, f, FS, add_totals=.false., add_values=.false., &
      stacked=stacked, legend_loc='upper center', legend_ncols=max(1, ncols), total_lines=total_lines, &
      y_min=y_limits(1), y_max=y_limits(2))
else
   call chart_stacked_bars(c, v(sel, :), cats(sel), series, cols, t, f, FS, add_totals=.false., add_values=.false., &
      stacked=stacked, legend_loc='upper center', legend_ncols=max(1, ncols), total_lines=total_lines)
end if
call report_add_chart(r, c, r0, r0 + 1, c0, c0 + 1)
contains
real(dp) function sum_min1(x)
   ! sum(min_count=1): NaN when no value
   real(dp), intent(in) :: x(:)
   if (all(is_nan(x))) then
      sum_min1 = nan()
   else
      sum_min1 = sum(x, mask=.not. is_nan(x))
   end if
end function sum_min1
end subroutine asset_bars_panel
subroutine group_exposures_pnl_pages(r, pds, d0, d1, bench, rfreq, group_data, lookthrough_matrix, &
   lookthrough_groups, tail)
! MultiPortfolioData.plot_group_exposures_and_pnl: for each group (both tails of the first
! portfolio's cumulative group P&L) one page with the total exposure of every portfolio to the
! group (AVG_MIN_MAX_LAST) and their cumulative group P&L (LAST); d0 / d1 = NAT_DATE: no
! time period (the weekly weights keep their last bin)
type(report_t), intent(inout) :: r
type(portfolio_data_t), intent(in) :: pds(:)
integer, intent(in) :: d0, d1
type(tseries), intent(in) :: bench
character(len=*), intent(in) :: rfreq
character(len=*), intent(in), optional :: group_data(:), lookthrough_groups(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
integer, intent(in), optional :: tail
real(dp), allocatable :: part(:, :), agg(:, :, :), byi(:, :, :), ex(:, :, :), pn(:, :, :), score(:), t1(:, :)
character(len=64), allocatable :: gnames(:), tk(:)
character(len=group_len), allocatable :: gn(:)
logical, allocatable :: mem(:, :)
integer, allocatable :: wd(:), pdt(:), wd1(:), pd1(:), ord(:)
type(shading_t) :: sh
type(canvas_t) :: c
integer :: k, g, ii, ng, tl
logical :: open_period
tl = 10; if (present(tail)) tl = tail
call resolve_groups(group_data, lookthrough_matrix, lookthrough_groups, part, gnames)
ng = size(gnames)
call regime_shading(bench%dates, bench%x(:, 1), rfreq, sh)
open_period = d0 == NAT_DATE .or. d1 == NAT_DATE
allocate (tk(size(pds)))
do k = 1, size(pds)
   tk(k) = pds(k)%ticker
   if (open_period) then
      call prd_get_grouped_long_short_weights(pds(k), part, gnames, wd, agg, byi, mem, gn)
   else
      call prd_get_grouped_long_short_weights(pds(k), part, gnames, wd, agg, byi, mem, gn, start_date=d0, end_date=d1)
   end if
   if (k == 1) then
      wd1 = wd
      allocate (ex(size(wd1), ng, size(pds)))
   end if
   do g = 1, ng
      t1 = reindex_exact(wd, agg(:, 1:1, g), wd1)
      ex(:, g, k) = t1(:, 1)
   end do
   if (open_period) then
      call prd_get_grouped_cum_pnls(pds(k), part, gnames, pdt, agg, byi, mem, gn)
   else
      call prd_get_grouped_cum_pnls(pds(k), part, gnames, pdt, agg, byi, mem, gn, start_date=d0, end_date=d1)
   end if
   if (k == 1) then
      pd1 = pdt
      allocate (pn(size(pd1), ng, size(pds)))
   end if
   do g = 1, ng
      t1 = reindex_exact(pdt, agg(:, 1:1, g), pd1)
      pn(:, g, k) = t1(:, 1)
   end do
end do
allocate (score(ng))
do g = 1, ng
   score(g) = pn(size(pd1), g, 1)
end do
ord = tail_order(score, tl)
do ii = 1, size(ord)
   g = ord(ii)
   call report_add_page(r, 'Total Exposures and P&L'//achar(10)//trim(gnames(g)), 2, 1)
   call report_canvas(r, 0, 1, 0, 1, c)
   call draw_series(c, 'Exposure by '//trim(gnames(g)), wd1, ex(:, g, :), legend_stats_labels(tk, ex(:, g, :), &
      'AVG_MIN_MAX_LAST', '{:,.2%}'), '{:,.2%}', sh)
   call report_add_chart(r, c, 0, 1, 0, 1)
   call report_canvas(r, 1, 2, 0, 1, c)
   call draw_series(c, 'Cumulative P&L by '//trim(gnames(g)), pd1, pn(:, g, :), legend_stats_labels(tk, pn(:, g, :), &
      'LAST', '{:,.2%}'), '{:,.2%}', sh)
   call report_add_chart(r, c, 1, 2, 0, 1)
end do
end subroutine group_exposures_pnl_pages
function strategy_ra_table(prices, benchmark, pp, for_title, cols, short) result(tbl)
! PortfolioData.plot_ra_perf_table(benchmark_price=...): 'Portfolio' index header, digits 1,
! special rows (1, 'deepskyblue') and (last, 'lightskyblue')
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark, for_title
type(perf_params_t), intent(in) :: pp
integer, intent(in) :: cols(:)
logical, intent(in), optional :: short
type(table_t) :: tbl
character(len=:), allocatable :: title
title = 'RA performance table '//for_title//' for '//trim(pp%freq_vol)//'-freq returns with beta to '// &
   benchmark//': '//ts_period_str(prices)
tbl = ra_perf_benchmark_table(prices, benchmark, pp, cols, 'Portfolio', title, &
   digits_to_show=1, sharpe_digits=2, short=short)
tbl%row_colors = ''
tbl%row_colors(1) = '#00bfff'
tbl%row_colors(size(tbl%row_colors)) = '#87cefa'
end function strategy_ra_table

function asset_names(pd) result(names)
! instrument names of a backtest (PortfolioData.weights.columns): 'Asset k' when unnamed
type(portfolio_data_t), intent(in) :: pd
character(len=64), allocatable :: names(:)
integer :: j
allocate (names(size(pd%weights, 2)))
do j = 1, size(names)
   names(j) = 'Asset '//fmt_int(j)
end do
end function asset_names

! ================================================================ inference / drawdown pages

subroutine inference_page(r, inf, strategy_name, freq, freq_beta, span, benchmark, paired, coverage_enabled)
! plot_performance_inference: Sharpe (left) and holdings alpha (right) - the windows table
! (full history, recent 5 and 3 years: estimate, HAC 95% CI, IID CI or p-value; the alpha column
! with the Bartlett (B) primary and the prewhitened (PW) sensitivity), the excluded-dates note of
! a single-strategy alpha sample, the expanding and rolling histories with their confidence bands
! and the methodology footer; coverage_enabled (an alpha_coverage policy) relabels the alpha
! column as coverage-adjusted / proxy-assisted
type(report_t), intent(inout) :: r
type(performance_inference_t), intent(in) :: inf
character(len=*), intent(in) :: strategy_name, freq, freq_beta, benchmark
integer, intent(in) :: span
logical, intent(in) :: paired
logical, intent(in), optional :: coverage_enabled
type(table_t) :: tbl
type(canvas_t) :: c
integer :: col, k
character(len=:), allocatable :: heading, subtitle, title, footer, alpha_start, history_note
real(dp) :: x, y, w, h
logical :: assisted, proxy
! the views of the current column; a typed variable rather than associating with the function
! result, whose type gfortran can mis-infer because merge_views is defined later in the module
type(inference_views_t) :: views
character(len=*), parameter :: lf = achar(10)
assisted = .false.; if (present(coverage_enabled)) assisted = coverage_enabled
proxy = .false.
if (allocated(inf%holdings)) then
   do k = 1, size(inf%holdings)
      proxy = proxy .or. inf%holdings(k)%proxy_assisted
   end do
end if
call report_add_page(r, strategy_name//lf//pick(paired, 'Incremental performance', &
   'Performance confidence and stability'), 13, 2)
do col = 1, 2
   views = merge_views(inf, col)
   associate (v => views)
      if (col == 1) then
         heading = pick(paired, 'Paired Sharpe difference', 'Sharpe diagnosis')
         subtitle = pick(paired, 'Difference in arithmetic Sharpe', 'Arithmetic Sharpe')
         subtitle = subtitle//' | '//freq//' | af='//fmt_g(v%af)
      else
         if (assisted) then
            if (proxy) then
               heading = pick(paired, 'Proxy-assisted marginal alpha', 'Proxy-assisted holdings alpha')
            else
               heading = pick(paired, 'Coverage-adjusted marginal alpha', 'Coverage-adjusted holdings alpha')
            end if
         else
            heading = pick(paired, 'Marginal holdings alpha', 'Alpha diagnosis')
         end if
         subtitle = 'Holdings-weighted vs '//benchmark//' (first benchmark)'//lf//freq_beta//' | af='// &
            fmt_g(v%af)//' | beta span / warm-up: '//fmt_int(span)//lf// &
            'Primary: B | same-sample sensitivity: PW'
      end if
      call report_cell(r, 0, 1, col - 1, col, x, y, w, h)
      call report_add_text(r, heading, merge(7.5_dp, 9.0_dp, col == 2 .and. assisted), x=x, y=y, w=w, &
         h=12.0_dp, color='#164773')
      call report_add_text(r, subtitle, 6.0_dp, x=x, y=y + 13.0_dp, w=w, h=h, color='#333333')
      tbl = inference_windows_table(v, col == 2, paired)
      call report_add_table(r, tbl, 1, 4, col - 1, col)
      if (col == 2 .and. .not. paired .and. allocated(v%excluded_start)) then
         if (size(v%excluded_start) > 0) then
            block
               character(len=:), allocatable :: excluded
               excluded = ''
               do k = 1, size(v%excluded_start)
                  if (k > 1) excluded = excluded//';'//lf
                  excluded = excluded//fmt_date(v%excluded_start(k), '%d%b%Y')//'-'// &
                     fmt_date(v%excluded_end(k), '%d%b%Y')//' ('//fmt_int(v%excluded_n(k))//')'
               end do
               call report_cell(r, 4, 5, col - 1, col, x, y, w, h)
               call report_add_text(r, 'Selected: '//fmt_int(v%windows(1)%n_obs)//' valid returns; '// &
                  'report grid: '//fmt_int(v%report_n_periods)//'. N = valid/grid if incomplete.'//lf// &
                  'Excluded from history/expanding: '//excluded//'.'//lf// &
                  fmt_int(v%unavailable_n_obs)//' unavailable; '//fmt_int(v%discarded_valid_n_obs)// &
                  ' earlier valid. No gaps filled.', 5.0_dp, x=x, y=y - 2.0_dp, w=w, h=h, color='#595959')
            end block
         end if
      end if
      ! expanding and rolling histories
      do k = 1, 2
         call report_canvas(r, 4 + 4*(k - 1) + 1, 8 + 4*(k - 1), col - 1, col, c)
         if (k == 1) then
            title = 'Expanding history'
            if (col == 2 .and. v%sample_fallback) title = 'Expanding latest continuous sample'
            call draw_band(c, v%expanding, title, col, paired)
         else
            if (v%rolling_years > 0) then
               title = fmt_int(v%rolling_years)//'-year rolling'
            else
               title = 'Rolling history — unavailable'
            end if
            call draw_band(c, v%rolling, title, col, paired)
         end if
         call report_add_chart(r, c, 4 + 4*(k - 1) + 1, 8 + 4*(k - 1), col - 1, col)
      end do
   end associate
end do
alpha_start = 'unavailable'
if (allocated(inf%alpha_returns)) then
   do k = 1, size(inf%alpha_returns)
      if (is_finite(inf%alpha_returns(k))) then
         alpha_start = fmt_date(inf%alpha_dates(k), '%d%b%Y')
         exit
      end if
   end do
end if
if (paired) then
   footer = 'Strategy minus comparison portfolio: positive favours strategy. Simple returns.'//lf// &
      'ΔAlpha = strategy return − comparison return − prior holdings beta difference × market excess return.'//lf// &
      'Paired HAC retains covariance. Betas: EWMA-demeaned instrument log returns; simple-return '// &
      'application is approximate.'//lf// &
      'Minimum N: Sharpe '//fmt_int(inf%sharpe%minimum_observations)//', alpha '// &
      fmt_int(inf%alpha%minimum_observations)//'; each ≥24 and ≥2 years; HAC needs N ≥5(L+1). Automatic lags.'//lf// &
      'First jointly covered alpha return: '//alpha_start//'. No beta=1 prior, NAV regression, padded '// &
      'zeros or dropped interior gaps.'//lf// &
      'Expanding warm-up: normally 3 years. Rolling: 6 years at quarterly; otherwise 5 → 3 → 2 with '// &
      'warning. Existing NAV costs retained.'//lf// &
      'Pointwise asymptotic intervals, not simultaneous or selection-adjusted. Overlapping windows are dependent.'//lf// &
      SUP1()//' Annualised mean residual difference; not pure manager skill or certainty about true beta. '// &
      'Coverage is not guaranteed.'
else
   history_note = 'First eligible alpha return: '//alpha_start//'. Warm-up excluded, no padded zeros; '// &
      'interior gaps stay gaps.'
   if (inf%alpha%sample_fallback) history_note = 'Alpha inference starts '// &
      fmt_date(inf%alpha%windows(1)%start_date, '%d%b%Y')//': latest continuous sample. Excluded dates '// &
      'above; no gap filling or shorter beta warm-up.'
   footer = 'Basis: simple returns; existing NAV costs retained. All intervals: 95%.'//lf// &
      'Alpha = portfolio excess return − prior holdings beta × benchmark excess return. No NAV regression.'//lf// &
      'Betas: EWMA-demeaned instrument log returns; applied to simple returns (approximation). No beta=1 prior.'//lf// &
      'Minimum N: Sharpe '//fmt_int(inf%sharpe%minimum_observations)//', alpha '// &
      fmt_int(inf%alpha%minimum_observations)//'; each ≥24 and ≥2 years; HAC needs N ≥5(L+1). Automatic lags.'//lf// &
      history_note//lf// &
      'Expanding warm-up: normally 3 years. Rolling: 6 years at quarterly; otherwise 5 → 3 → 2 with warning. '// &
      'Unavailable fits stay unavailable.'//lf// &
      'Pointwise asymptotic diagnostics, not simultaneous or selection-adjusted. Overlapping windows are dependent.'//lf// &
      SUP1()//' Alpha is annualised mean adjusted return, not certainty about true beta. Finite-sample '// &
      'coverage is not guaranteed.'
end if
if (assisted) footer = footer//lf//'Coverage assistance: see audit pages for exposure and excluded dates. '// &
   'CIs exclude proxy/omission uncertainty.'
footer = footer//lf//'Alpha only: B = Bartlett HAC; PW = AR(1)-prewhitened Bartlett. Same N/L; sensitivity '// &
   'p-values unadjusted; no method selection by p.'
call report_cell(r, 11, 13, 0, 2, x, y, w, h)
call report_add_text(r, footer, 5.5_dp, x=x, y=y, w=w, h=h, color='#595959')
end subroutine inference_page

function inference_windows_table(v, is_alpha, paired) result(tbl)
! the axis.table of plot_performance_inference: Sample | Sharpe (or Alpha¹ / ΔSharpe / ΔAlpha¹) |
! HAC 95% CI | IID 95% CI (or p (2-sided)), one row per window
type(inference_views_t), intent(in) :: v
logical, intent(in) :: is_alpha, paired
type(table_t) :: tbl
integer :: k
character(len=:), allocatable :: shown, dates, count, lag
character(len=*), parameter :: lf = achar(10)
call table_new(tbl, 3, 4, fontsize=6.0_dp)
tbl%header_color = '#164773'
tbl%header(1) = 'Sample'
if (is_alpha) then
   tbl%header(2) = pick(paired, 'ΔAlpha'//SUP1(), 'Alpha'//SUP1())
   tbl%header(4) = 'p (2-sided)'
else
   tbl%header(2) = pick(paired, 'ΔSharpe', 'Sharpe')
   tbl%header(4) = pick(paired, 'p (2-sided)', 'IID 95% CI')
end if
tbl%header(3) = 'HAC 95% CI'
do k = 1, 3
   associate (wd => v%windows(k))
      shown = trim(WINDOW_LABELS(k))
      if (wd%start_date /= NAT_DATE) then
         dates = fmt_date(wd%start_date, '%b%Y')//'–'//fmt_date(wd%end_date, '%b%Y')
      else
         dates = 'No sample'
      end if
      if (is_alpha .and. k == 1) then
         shown = 'Full eligible history'
         if (v%sample_fallback) then
            shown = 'Latest continuous'//lf//'sample'
            dates = fmt_date(wd%start_date, '%d%b%y')//'-'//fmt_date(wd%end_date, '%d%b%y')
         end if
      end if
      count = fmt_int(wd%n_obs)
      if (is_alpha .and. wd%n_obs < wd%n_periods) count = count//'/'//fmt_int(wd%n_periods)
      lag = lag_str(wd%hac_lags)
      tbl%cells(k, 1) = shown//lf//dates//lf//'N='//count//'; L='//lag
      if (is_alpha) then
         tbl%cells(k, 2) = dash_or(wd%estimate, '{:.1%}')
         tbl%cells(k, 3) = 'B: '//interval(wd%hac_lower, wd%hac_upper, '{:.1%}')//lf//'PW: '// &
            interval(wd%comparison_lower, wd%comparison_upper, '{:.1%}')
         tbl%cells(k, 4) = 'B: '//p_label(wd%pvalue)//lf//'PW: '//p_label(wd%comparison_pvalue)
      else
         tbl%cells(k, 2) = dash_or(wd%estimate, '{:.2f}')
         tbl%cells(k, 3) = interval(wd%hac_lower, wd%hac_upper, '{:.2f}')
         if (paired) then
            tbl%cells(k, 4) = dash_or(wd%pvalue, '{:.3f}')
         else
            tbl%cells(k, 4) = interval(wd%iid_lower, wd%iid_upper, '{:.2f}')
         end if
      end if
      tbl%row_colors(k) = merge('#edf3f8', '#f7f9fb', mod(k, 2) == 1)
   end associate
end do
end function inference_windows_table
function merge_views(inf, col) result(v)
type(performance_inference_t), intent(in) :: inf
integer, intent(in) :: col
type(inference_views_t) :: v
if (col == 1) then
   v = inf%sharpe
else
   v = inf%alpha
end if
end function merge_views

function SUP1() result(s)
character(len=2) :: s
s = char(194)//char(185)
end function SUP1

function lag_str(x) result(s)
real(dp), intent(in) :: x
character(len=:), allocatable :: s
if (is_finite(x)) then
   s = fmt_py(x, '{:.0f}')
else
   s = '—'
end if
end function lag_str

function dash_or(x, f) result(s)
real(dp), intent(in) :: x
character(len=*), intent(in) :: f
character(len=:), allocatable :: s
if (is_finite(x)) then
   s = fmt_py(x, f)
else
   s = '—'
end if
end function dash_or

function interval(lo, hi, f) result(s)
real(dp), intent(in) :: lo, hi
character(len=*), intent(in) :: f
character(len=:), allocatable :: s
if (is_finite(lo) .and. is_finite(hi)) then
   s = '['//fmt_py(lo, f)//', '//fmt_py(hi, f)//']'
else
   s = '—'
end if
end function interval

function p_label(p) result(s)
real(dp), intent(in) :: p
character(len=:), allocatable :: s
if (.not. is_finite(p)) then
   s = 'N/A'
else if (p < 0.001_dp) then
   s = '<.001'
else
   s = fmt_py(p, '{:.3f}')
end if
end function p_label

subroutine draw_band(c, path, title, col, paired)
type(canvas_t), intent(inout) :: c
type(inference_path_t), intent(in) :: path
character(len=*), intent(in) :: title
integer, intent(in) :: col
logical, intent(in) :: paired
if (.not. allocated(path%dates)) then
   call chart_message(c, title, 'Insufficient eligible history', FS + 1)
   return
end if
if (size(path%dates) == 0) then
   call chart_message(c, title, 'Insufficient eligible history', FS + 1)
   return
end if
if (col == 1) then
   call chart_bands(c, path%dates, path%estimate, path%ci_lower, path%ci_upper, title, &
      pick(paired, 'Annualised ΔSharpe', 'Annualised Sharpe'), '{:.2f}', FS + 1, &
      pick(paired, 'Sharpe difference', 'Arithmetic Sharpe'), 'HAC 95% CI')
else
   call chart_bands(c, path%dates, path%estimate, path%ci_lower, path%ci_upper, title, &
      pick(paired, 'Annualised marginal alpha', 'Annualised mean alpha'), '{:.1%}', FS + 1, &
      pick(paired, 'Marginal alpha / year', 'Mean alpha / year'), 'B 95% CI (primary)', &
      path%comparison_lower, path%comparison_upper, 'PW 95% CI (sensitivity)')
end if
end subroutine draw_band

subroutine drawdown_analysis_page(r, strategy, benchmark, min_depth)
! plot_drawdown_analysis: strategy drawdown episodes (table and paths from each peak), the
! benchmark drawdowns deeper than min_depth with the strategy's paired returns over the same
! episodes, and the NAVs over the deepest benchmark event
type(report_t), intent(inout) :: r
type(tseries), intent(in) :: strategy, benchmark
real(dp), intent(in) :: min_depth
type(dd_episode_t), allocatable :: eps(:)
type(dd_event_t), allocatable :: ev(:)
type(table_t) :: tbl
type(canvas_t) :: c
real(dp) :: mx, cur
real(dp), allocatable :: paths(:, :), vals(:, :), navs(:, :), tmp2(:, :)
integer, allocatable :: pd_(:)
character(len=64), allocatable :: labels(:)
character(len=CELL_LEN), allocatable :: cats(:)
integer :: k, i, n, ip, ie, maxlen, nshow
character(len=*), parameter :: lf = achar(10)
call report_add_page(r, 'Drawdown analysis'//lf//'Strategy: '//trim(strategy%names(1))// &
   '    |    Benchmark: '//trim(benchmark%names(1)), 16, 2)
call compute_max_current_drawdown(strategy%x(:, 1), mx, cur)
eps = compute_drawdowns_stats_table(strategy%dates, strategy%x(:, 1), max_num=4, freq='')
call table_new(tbl, size(eps), 6, 'Strategy episodes    |    Maximum '//fmt_py(mx, '{:.1%}')// &
   '    Current '//fmt_py(cur, '{:.1%}'), 7.0_dp)
tbl%header_color = '#24597b'
tbl%header(1) = 'Peak'; tbl%header(2) = 'Trough'; tbl%header(3) = 'Depth'
tbl%header(4) = 'Recovery'; tbl%header(5) = 'Peak to trough'//lf//'(observations)'
tbl%header(6) = 'Trough to recovery'//lf//'(observations)'
allocate (labels(size(eps)))
do k = 1, size(eps)
   tbl%cells(k, 1) = fmt_date(eps(k)%start, '%d %b %y')
   tbl%cells(k, 2) = fmt_date(eps(k)%trough, '%d %b %y')
   tbl%cells(k, 3) = fmt_py(eps(k)%max_dd, '{:.1%}')
   if (eps(k)%is_recovered) then
      tbl%cells(k, 4) = fmt_date(eps(k)%end, '%d %b %y')
      tbl%cells(k, 6) = fmt_int(int(eps(k)%days_recovery))
   else
      tbl%cells(k, 4) = 'Open'
      tbl%cells(k, 6) = '—'
   end if
   tbl%cells(k, 5) = fmt_int(int(eps(k)%days_to_trough))
   labels(k) = fmt_date(eps(k)%start, '%d %b %y')//merge('       ', ' (open)', eps(k)%is_recovered)
end do
call report_add_table(r, tbl, 0, 3, 0, 2)
! paths from each peak in observations
if (size(eps) > 0) then
   maxlen = 0
   do k = 1, size(eps)
      ip = searchsorted_left(strategy%dates, eps(k)%start)
      if (eps(k)%is_recovered) then
         ie = searchsorted_left(strategy%dates, eps(k)%end)
      else
         ie = size(strategy%dates)
      end if
      maxlen = max(maxlen, ie - ip + 1)
   end do
   allocate (paths(maxlen, size(eps)), pd_(maxlen))
   paths = nan()
   pd_ = [(i, i = 0, maxlen - 1)]
   do k = 1, size(eps)
      ip = searchsorted_left(strategy%dates, eps(k)%start)
      if (eps(k)%is_recovered) then
         ie = searchsorted_left(strategy%dates, eps(k)%end)
      else
         ie = size(strategy%dates)
      end if
      paths(1:ie - ip + 1, k) = strategy%x(ip:ie, 1)/strategy%x(ip, 1) - 1.0_dp
   end do
   call report_canvas(r, 3, 7, 0, 2, c)
   call chart_lines(c, pd_, paths, labels, 'Strategy paths from each peak (observations from the peak)', &
      '{:.1%}', FS + 1, 'lower left', zero_line=.true., x_date_freq='none')
   call report_add_chart(r, c, 3, 7, 0, 2)
end if
! benchmark events
ev = compute_benchmark_drawdown_events(strategy%dates, strategy%x(:, 1), benchmark%dates, &
   benchmark%x(:, 1), min_depth)
n = size(ev)
if (n == 0) then
   call report_add_text(r, 'Benchmark drawdowns: no benchmark event deeper than '//fmt_py(min_depth, '{:.1%}')//'.', &
      8.0_dp, 7, 8, 0, 2)
   return
end if
nshow = min(4, n)
allocate (vals(nshow, 2), cats(nshow))
do k = 1, nshow
   cats(k) = fmt_date(ev(k)%peak, '%d %b %y')//' – '//fmt_date(ev(k)%trough, '%d %b %y')
   vals(k, :) = [ev(k)%strategy_trough_return, ev(k)%benchmark_trough_return]
end do
call report_canvas(r, 7, 11, 0, 1, c)
call chart_hbars(c, vals, cats, fmt_int(nshow)//' of '//fmt_int(n)//' benchmark declines deeper than '// &
   fmt_py(min_depth, '{:.1%}')//lf//'Peak to trough', '{:+.1%}', FS + 1, &
   series=[character(len=16) :: 'Strategy', 'Benchmark'], series_colors=['#24597b', '#ad582c'])
call report_add_chart(r, c, 7, 11, 0, 1)
do k = 1, nshow
   vals(k, :) = [ev(k)%strategy_recovery_return, ev(k)%benchmark_recovery_return]
   if (ev(k)%recovery == -huge(1)) vals(k, :) = nan()
end do
call report_canvas(r, 7, 11, 1, 2, c)
call chart_hbars(c, vals, cats, 'Same benchmark episodes'//lf//'Peak to recovery', '{:+.1%}', FS + 1, &
   series=[character(len=16) :: 'Strategy', 'Benchmark'], series_colors=['#24597b', '#ad582c'])
call report_add_chart(r, c, 7, 11, 1, 2)
! deepest event NAVs (peak = 100)
ip = searchsorted_left(benchmark%dates, ev(1)%peak)
ie = searchsorted_left(benchmark%dates, ev(1)%end)
ie = min(max(ie, ip + 1), size(benchmark%dates))
allocate (navs(ie - ip + 1, 2))
navs(:, 2) = 100.0_dp*benchmark%x(ip:ie, 1)/benchmark%x(ip, 1)
tmp2 = reindex_ffill(strategy%dates, strategy%x, benchmark%dates(ip:ie))
navs(:, 1) = tmp2(:, 1)
navs(:, 1) = 100.0_dp*navs(:, 1)/navs(1, 1)
call report_canvas(r, 11, 16, 0, 2, c)
call chart_lines(c, benchmark%dates(ip:ie), navs, [character(len=64) :: strategy%names(1), benchmark%names(1)], &
   'Deepest benchmark event    |    '//fmt_date(ev(1)%peak, '%d %b %Y')//' to '//fmt_date(ev(1)%trough, '%d %b %Y')// &
   '    |    '//pick(ev(1)%recovery /= -huge(1), 'recovered', 'open at')//' '//fmt_date(ev(1)%end, '%d %b %Y'), &
   '{:.0f}', FS + 1, 'lower left', colors=['#24597b', '#ad582c'], x_date_freq='QE', date_format='%b-%y')
call report_add_chart(r, c, 11, 16, 0, 2)
end subroutine drawdown_analysis_page

! ================================================================ coverage audit pages

function fmt_g(x, prec) result(s)
! python '{:.<prec>g}' (prec default 6, as '{:g}'): prec significant digits, fixed notation for
! decimal exponents in [-4, prec), scientific otherwise, trailing zeros removed
real(dp), intent(in) :: x
integer, intent(in), optional :: prec
character(len=:), allocatable :: s, mant
character(len=64) :: buf
character(len=24) :: f
integer :: p, e, k
p = 6; if (present(prec)) p = max(1, prec)
if (is_nan(x)) then
   s = 'nan'
   return
end if
if (x == 0.0_dp) then
   s = '0'
   return
end if
write (f, "('(es40.',i0,'e3)')") p - 1
write (buf, f, round='nearest') x
buf = adjustl(buf)
k = index(buf, 'E')
read (buf(k + 1:), *) e
if (e >= -4 .and. e < p) then
   s = fmt_py(x, '{:.'//fmt_int(max(0, p - 1 - e))//'f}')
   if (index(s, '.') > 0) then
      do while (s(len(s):len(s)) == '0')
         s = s(1:len(s) - 1)
      end do
      if (s(len(s):len(s)) == '.') s = s(1:len(s) - 1)
   end if
else
   mant = trim(buf(1:k - 1))
   if (index(mant, '.') > 0) then
      do while (mant(len(mant):len(mant)) == '0')
         mant = mant(1:len(mant) - 1)
      end do
      if (mant(len(mant):len(mant)) == '.') mant = mant(1:len(mant) - 1)
   end if
   if (abs(e) < 10) then
      s = mant//'e'//merge('-', '+', e < 0)//'0'//fmt_int(abs(e))
   else
      s = mant//'e'//merge('-', '+', e < 0)//fmt_int(abs(e))
   end if
end if
end function fmt_g

subroutine wrap_lines(text, width, lines, n)
! textwrap.wrap(text, width): words joined greedily up to width characters, leading spaces of
! the paragraph kept; appends to lines(n+1:)
character(len=*), intent(in) :: text
integer, intent(in) :: width
character(len=256), intent(inout) :: lines(:)
integer, intent(inout) :: n
character(len=:), allocatable :: cur, word
integer :: i, j, lead
logical :: empty
lead = 0
do while (lead < len_trim(text))
   if (text(lead + 1:lead + 1) /= ' ') exit
   lead = lead + 1
end do
cur = text(1:lead)
empty = .true.
i = lead + 1
do while (i <= len_trim(text))
   j = index(text(i:len_trim(text)), ' ')
   if (j == 0) then
      word = text(i:len_trim(text))
      i = len_trim(text) + 1
   else
      word = text(i:i + j - 2)
      i = i + j
   end if
   if (len(word) == 0) cycle
   if (empty) then
      cur = cur//word
      empty = .false.
   else if (len(cur) + 1 + len(word) <= width) then
      cur = cur//' '//word
   else
      n = n + 1
      if (n <= size(lines)) lines(n) = cur
      cur = word
   end if
end do
n = n + 1
if (n <= size(lines)) lines(n) = cur
end subroutine wrap_lines

subroutine coverage_audit_lines(h, returns, joint, benchmark, freq, span, coverage, instrument_names, &
   lines, n, paired, discarded, excl_start, excl_end, excl_n)
! the text lines of plot_alpha_coverage for one portfolio: settings, exposure statistics of
! the holdings diagnostics, the proxy map, the excluded alpha dates (paired: also the joint
! marginal-alpha exclusions; single: the dates outside the selected latest block), wrapped at 98
type(holdings_alpha_t), intent(in) :: h
real(dp), intent(in) :: returns(:), joint(:)
character(len=*), intent(in) :: benchmark, freq, instrument_names(:)
integer, intent(in) :: span
type(holdings_alpha_coverage_t), intent(in) :: coverage
character(len=256), intent(out) :: lines(:)
integer, intent(out) :: n
logical, intent(in) :: paired
integer, intent(in) :: discarded
integer, intent(in), optional :: excl_start(:), excl_end(:), excl_n(:)
integer :: k, j, nv, ns
character(len=9), parameter :: kinds(4) = ['direct   ', 'proxy    ', 'omitted  ', 'uncovered']
real(dp), allocatable :: v(:)
logical :: any_map
n = 0
call wrap_lines('Benchmark: '//benchmark//'; grid '//freq//'; beta span/warm-up '//fmt_int(span)//'.', 98, lines, n)
call wrap_lines('Actual signed holdings weight betas; exposure chart uses absolute NAV weights.', 98, lines, n)
call wrap_lines('Own eligible beta first; mapped proxy second; bounded missing-beta dust last.', 98, lines, n)
call wrap_lines('Dust caps: '//fmt_g(coverage%weight_tolerance*10000.0_dp)//' bp per instrument; '// &
   fmt_g(coverage%total_weight_tolerance*10000.0_dp)//' bp gross total.', 98, lines, n)
if (allocated(h%direct_gross)) then
   nv = count(is_finite(returns))
   ns = count(is_finite(h%strict_alpha))
   call wrap_lines('Eligible alpha returns: '//fmt_int(nv)//'/'//fmt_int(size(returns))//'; strict comparator: '// &
      fmt_int(ns)//'/'//fmt_int(size(h%strict_alpha))//'.', 98, lines, n)
   do k = 1, 4
      select case (k)
      case (1); v = h%direct_gross
      case (2); v = h%proxy_gross
      case (3); v = h%omitted_gross
      case default; v = h%uncovered_gross
      end select
      call wrap_lines(capitalize(trim(kinds(k)))//' exposure: mean '//fmt_g(10000.0_dp*nanmean(v), 4)// &
         ' bp; max '//fmt_g(10000.0_dp*maxval(v, mask=is_finite(v)), 4)//' bp; '// &
         fmt_int(count(v > 0.0_dp .and. is_finite(v)))//' dates >0.', 98, lines, n)
   end do
   call wrap_lines('Unknown opening weights: '//fmt_int(count(h%unknown_weights))// &
      ' dates; their exposure is unknown, not zero.', 98, lines, n)
else
   call wrap_lines('Holdings coverage diagnostics unavailable; see inference warnings.', 98, lines, n)
end if
call wrap_lines('Explicit instrument -> proxy mappings (no automatic selection):', 98, lines, n)
any_map = .false.
if (allocated(coverage%proxy_map)) then
   do j = 1, size(coverage%proxy_map)
      if (coverage%proxy_map(j) <= 0) cycle
      any_map = .true.
      call wrap_lines('  '//trim(instrument_names(j))//' -> '// &
         trim(coverage%proxy_prices%names(coverage%proxy_map(j))), 98, lines, n)
   end do
end if
if (.not. any_map) call wrap_lines('  None.', 98, lines, n)
call wrap_lines('Excluded alpha return dates (coverage or nonfinite realised returns):', 98, lines, n)
call ranges_lines(h%dates, .not. is_finite(returns))
if (paired) then
   call wrap_lines('Joint marginal-alpha exclusions (either portfolio or realised input):', 98, lines, n)
   call ranges_lines(h%dates, .not. is_finite(joint))
else if (discarded > 0 .and. present(excl_start)) then
   call wrap_lines('Full/expanding latest-block selection also excludes earlier valid dates;', 98, lines, n)
   call wrap_lines('all dates outside that selected block:', 98, lines, n)
   do k = 1, size(excl_start)
      call wrap_lines('  '//fmt_date(excl_start(k), '%d%b%Y')//' - '//fmt_date(excl_end(k), '%d%b%Y')// &
         ' ('//fmt_int(excl_n(k))//' dates)', 98, lines, n)
   end do
end if
n = min(n, size(lines))
contains
subroutine ranges_lines(dates, mask)
integer, intent(in) :: dates(:)
logical, intent(in) :: mask(:)
integer :: i, first
logical :: any_range
any_range = .false.
first = 0
do i = 1, size(mask)
   if (.not. mask(i)) cycle
   if (i == 1) then
      first = i
   else if (.not. mask(i - 1)) then
      first = i
   end if
   if (i == size(mask)) then
      any_range = .true.
      call wrap_lines('  '//fmt_date(dates(first), '%d%b%Y')//' - '//fmt_date(dates(i), '%d%b%Y')//' ('// &
         fmt_int(i - first + 1)//' dates)', 98, lines, n)
   else if (.not. mask(i + 1)) then
      any_range = .true.
      call wrap_lines('  '//fmt_date(dates(first), '%d%b%Y')//' - '//fmt_date(dates(i), '%d%b%Y')//' ('// &
         fmt_int(i - first + 1)//' dates)', 98, lines, n)
   end if
end do
if (.not. any_range) call wrap_lines('  None.', 98, lines, n)
end subroutine ranges_lines
end subroutine coverage_audit_lines

function capitalize(s) result(t)
character(len=*), intent(in) :: s
character(len=len(s)) :: t
t = s
if (len(s) > 0) then
   if (s(1:1) >= 'a' .and. s(1:1) <= 'z') t(1:1) = achar(iachar(s(1:1)) - 32)
end if
end function capitalize

subroutine coverage_audit_pages(r, inf, strategy_name, tickers, benchmark, freq_beta, span, coverage, &
   strategy_only, instrument_names)
! plot_alpha_coverage: for each portfolio of the (single or paired) inference, pages of at most
! 27 text lines under the gross direct / proxy / omitted / uncovered exposure chart; tickers =
! [strategy] or [strategy, comparison]; strategy_only keeps only the strategy of a pair (the
! multi-strategy report audits the base once)
type(report_t), intent(inout) :: r
type(performance_inference_t), intent(in) :: inf
character(len=*), intent(in) :: strategy_name, tickers(:), benchmark, freq_beta
integer, intent(in) :: span
type(holdings_alpha_coverage_t), intent(in) :: coverage
logical, intent(in), optional :: strategy_only
character(len=*), intent(in), optional :: instrument_names(:)
character(len=256), allocatable :: lines(:)
character(len=64), allocatable :: inames(:)
character(len=:), allocatable :: label, txt
type(canvas_t) :: c
real(dp), allocatable :: x(:, :), returns(:), joint(:)
integer :: k, n, off, i, npg, nport
logical :: only
character(len=*), parameter :: lf = achar(10)
if (.not. allocated(inf%holdings)) return
allocate (lines(400))
only = .false.; if (present(strategy_only)) only = strategy_only
nport = size(inf%holdings)
if (only) nport = 1
allocate (inames(size(coverage%proxy_map)))
do k = 1, size(inames)
   inames(k) = 'Asset '//fmt_int(k)
end do
if (present(instrument_names)) inames = instrument_names
do k = 1, nport
   associate (h => inf%holdings(k))
      if (inf%paired) then
         label = trim(merge('Strategy  ', 'Comparison', k == 1))//': '//trim(tickers(k))
         returns = h%alpha
         joint = reindex_vec(inf%alpha_dates, inf%alpha_returns, h%dates)
         call coverage_audit_lines(h, returns, joint, benchmark, freq_beta, span, coverage, inames, lines, n, &
            .true., 0)
      else
         label = strategy_name
         returns = reindex_vec(inf%alpha_dates, inf%alpha_returns, h%dates)
         call coverage_audit_lines(h, returns, returns, benchmark, freq_beta, span, coverage, inames, lines, n, &
            .false., inf%alpha%discarded_valid_n_obs, inf%alpha%excluded_start, inf%alpha%excluded_end, &
            inf%alpha%excluded_n)
      end if
      npg = (n + 26)/27
      do off = 0, n - 1, 27
         call report_add_page(r, 'Holdings alpha coverage audit'//lf//label, 40, 1)
         if (allocated(h%direct_gross)) then
            allocate (x(size(h%dates), 4))
            x(:, 1) = h%direct_gross; x(:, 2) = h%proxy_gross
            x(:, 3) = h%omitted_gross; x(:, 4) = h%uncovered_gross
            call report_canvas(r, 1, 11, 0, 1, c)
            call chart_lines(c, h%dates, x, [character(len=16) :: 'direct', 'proxy', 'omitted', 'uncovered'], &
               '', '{:.0%}', FS + 2.0_dp, 'upper center', colors=['#1764a0', '#ba7539', '#6b4c9a', '#b03030'], &
               legend_ncols=4)
            call report_add_chart(r, c, 1, 11, 0, 1)
            deallocate (x)
         end if
         txt = ''
         do i = off + 1, min(n, off + 27)
            txt = txt//trim(lines(i))
            if (i < min(n, off + 27)) txt = txt//lf
         end do
         call report_add_text(r, txt, 8.0_dp, 12, 36, 0, 1, color='#000000')
         call report_add_text(r, 'Proxy-assisted/dust-adjusted alpha is approximate. CIs do not include '// &
            'proxy or omission model uncertainty.'//lf//'No shorter beta warm-up, future-data fill, weight '// &
            'renormalisation or NAV changes. Strict alpha is retained in diagnostics.', 6.5_dp, 37, 39, 0, 1, &
            color='#595959')
         call report_add_text(r, 'Coverage '//fmt_int(off/27 + 1)//'/'//fmt_int(npg), 7.0_dp, 39, 40, 0, 1)
      end do
   end associate
end do
end subroutine coverage_audit_pages

function coverage_lines_table(inf, strategy_name, tickers, benchmark, freq_beta, span, coverage, &
   instrument_names, portfolio) result(tbl)
! the text lines of one coverage audit (portfolio 1 = strategy, 2 = comparison) as a one-column
! table, for comparisons with plot_alpha_coverage
type(performance_inference_t), intent(in) :: inf
character(len=*), intent(in) :: strategy_name, tickers(:), benchmark, freq_beta, instrument_names(:)
integer, intent(in) :: span, portfolio
type(holdings_alpha_coverage_t), intent(in) :: coverage
type(table_t) :: tbl
character(len=256), allocatable :: lines(:)
integer :: n, i
allocate (lines(400))
associate (h => inf%holdings(portfolio))
   if (inf%paired) then
      call coverage_audit_lines(h, h%alpha, reindex_vec(inf%alpha_dates, inf%alpha_returns, h%dates), &
         benchmark, freq_beta, span, coverage, instrument_names, lines, n, .true., 0)
   else
      call coverage_audit_lines(h, reindex_vec(inf%alpha_dates, inf%alpha_returns, h%dates), &
         reindex_vec(inf%alpha_dates, inf%alpha_returns, h%dates), benchmark, freq_beta, span, coverage, &
         instrument_names, lines, n, .false., inf%alpha%discarded_valid_n_obs, inf%alpha%excluded_start, &
         inf%alpha%excluded_end, inf%alpha%excluded_n)
   end if
end associate
call table_new(tbl, n, 1, 'Holdings alpha coverage audit'//achar(10)//strategy_name)
tbl%header(1) = 'line'
do i = 1, n
   tbl%cells(i, 1) = lines(i)(1:CELL_LEN)
end do
end function coverage_lines_table

function reindex_vec(dates, x, new_dates) result(y)
! series.reindex(new_dates)
integer, intent(in) :: dates(:), new_dates(:)
real(dp), intent(in) :: x(:)
real(dp), allocatable :: y(:)
real(dp), allocatable :: t(:, :)
t = reindex_exact(dates, reshape(x, [size(x), 1]), new_dates)
y = t(:, 1)
end function reindex_vec

subroutine append_report(r, s)
! the pages of report s appended to report r (qis.to_flat_list of the figure lists)
type(report_t), intent(inout) :: r
type(report_t), intent(in) :: s
type(page_t), allocatable :: tmp(:)
integer :: k, n
if (s%npages == 0) return
n = r%npages
if (.not. allocated(r%pages)) allocate (r%pages(max(4, s%npages)))
if (n + s%npages > size(r%pages)) then
   allocate (tmp(n + s%npages))
   do k = 1, n
      tmp(k) = r%pages(k)
   end do
   call move_alloc(tmp, r%pages)
end if
do k = 1, s%npages
   r%pages(n + k) = s%pages(k)
end do
r%npages = n + s%npages
end subroutine append_report

! ================================================================ multi-strategy inference overview

function p_label0(p) result(s)
! _pvalue_label of the multi-strategy overview: '<0.001' for tiny p-values
real(dp), intent(in) :: p
character(len=:), allocatable :: s
if (.not. is_finite(p)) then
   s = 'N/A'
else if (p < 0.001_dp) then
   s = '<0.001'
else
   s = fmt_py(p, '{:.3f}')
end if
end function p_label0

function multi_inference_summary_table(res, tickers) result(tbl)
! the strings of plot_multi_performance_inference for every row of the Holm family (portfolio
! position, metric, window): '<0-based position>: <ticker>', the sample line
! '<start>-<end>; N=..; L=..', 'estimate [lower, upper]', 'p: raw / Holm' and, for alpha, the
! alternate-method interval and p-value
type(multi_performance_inference_t), intent(in) :: res
character(len=*), intent(in) :: tickers(:)
type(table_t) :: tbl
integer :: k, n
character(len=:), allocatable :: f, dates, lag
n = size(res%estimate)
call table_new(tbl, n, 8, 'family_size='//fmt_int(res%family_size)//' status='// &
   trim(merge('unavailable   ', 'complete      ', res%adjustment_status /= 1)), 6.0_dp)
if (res%adjustment_status == 2) tbl%title = 'family_size=0 status=no comparisons'
tbl%header(1) = 'Portfolio'; tbl%header(2) = 'Metric'; tbl%header(3) = 'Window'
tbl%header(4) = 'Sample'; tbl%header(5) = 'Estimate [95% CI]'; tbl%header(6) = 'p raw / Holm'
tbl%header(7) = 'Alternate CI'; tbl%header(8) = 'Alternate p'
do k = 1, n
   f = merge('{:.1%}', '{:.2f}', res%metric(k) == 2)
   tbl%cells(k, 1) = fmt_int(res%portfolio_id(k) - 1)//': '//trim(tickers(res%portfolio_id(k)))
   tbl%cells(k, 2) = trim(merge('alpha ', 'sharpe', res%metric(k) == 2))
   tbl%cells(k, 3) = trim(WINDOW_LABELS(res%window(k)))
   if (res%start_date(k) /= NAT_DATE) then
      dates = fmt_date(res%start_date(k), '%b%Y')//'-'//fmt_date(res%end_date(k), '%b%Y')
   else
      dates = 'No sample'
   end if
   if (is_finite(res%hac_lags(k))) then
      lag = fmt_g(res%hac_lags(k))
   else
      lag = 'N/A'
   end if
   tbl%cells(k, 4) = dates//'; N='//fmt_int(res%n_obs(k))//'; L='//lag
   if (is_finite(res%estimate(k)) .and. is_finite(res%ci_lower(k)) .and. is_finite(res%ci_upper(k))) then
      tbl%cells(k, 5) = fmt_py(res%estimate(k), f)//' ['//fmt_py(res%ci_lower(k), f)//', '// &
         fmt_py(res%ci_upper(k), f)//']'
   else
      tbl%cells(k, 5) = 'N/A'
   end if
   tbl%cells(k, 6) = 'p: '//p_label0(res%pvalue(k))//' / '//p_label0(res%pvalue_holm(k))
   if (res%metric(k) == 2) then
      if (is_finite(res%comparison_lower(k)) .and. is_finite(res%comparison_upper(k))) then
         tbl%cells(k, 7) = '['//fmt_py(res%comparison_lower(k), f)//', '//fmt_py(res%comparison_upper(k), f)//']'
      else
         tbl%cells(k, 7) = 'N/A'
      end if
      tbl%cells(k, 8) = p_label0(res%comparison_pvalue(k))
   end if
end do
end function multi_inference_summary_table

subroutine multi_inference_pages(r, res, tickers, freq, freq_beta, span, benchmark, af, alpha_af, &
   coverage_enabled)
! plot_multi_performance_inference: pages of at most six comparisons; per page a 3 x 2 grid
! (windows x {paired Sharpe, marginal alpha}) of forest panels - one banded row per portfolio
! with its label, sample line, the HAC interval and estimate on an axis shared within each
! metric (1.1 x the largest |bound|), the estimate [CI] and 'p: raw / Holm' strings and, for
! alpha, the dashed alternate (PW) interval - plus the headings and the methodology footer
type(report_t), intent(inout) :: r
type(multi_performance_inference_t), intent(in) :: res
character(len=*), intent(in) :: tickers(:), freq, freq_beta, benchmark
integer, intent(in) :: span
real(dp), intent(in) :: af, alpha_af
logical, intent(in) :: coverage_enabled
type(table_t) :: s
type(canvas_t) :: c
real(dp) :: bound(2), x, y, w, h, m
integer :: npos, page, npages, off, row, col, k, metric
character(len=*), parameter :: lf = achar(10)
character(len=:), allocatable :: footer
npos = size(res%positions)
if (npos == 0) return
s = multi_inference_summary_table(res, tickers)
do metric = 1, 2
   m = 0.0_dp
   do k = 1, size(res%estimate)
      if (res%metric(k) /= metric) cycle
      if (is_finite(res%ci_lower(k))) m = max(m, abs(res%ci_lower(k)))
      if (is_finite(res%ci_upper(k))) m = max(m, abs(res%ci_upper(k)))
      if (metric == 2) then
         if (is_finite(res%comparison_lower(k))) m = max(m, abs(res%comparison_lower(k)))
         if (is_finite(res%comparison_upper(k))) m = max(m, abs(res%comparison_upper(k)))
      end if
   end do
   if (m > 0.0_dp) then
      bound(metric) = 1.1_dp*m
   else
      bound(metric) = merge(1.0_dp, 0.01_dp, metric == 1)
   end if
end do
npages = (npos + 5)/6
footer = 'Base: portfolio '//fmt_int(res%base_portfolio_id - 1)//'. Differences = portfolio minus base; '// &
   'positive favours portfolio.'//lf// &
   'Basis: simple returns; costs already in NAV retained. Shared axes within each metric.'//lf// &
   'Marginal alpha = return difference − prior holdings beta difference × market excess return. '// &
   'No NAV regression.'//lf// &
   'EWMA-demeaned instrument log betas; simple-return application is approximate. Both portfolios '// &
   'must meet the declared coverage policy.'//lf// &
   'Minimum: 24 returns and 2 observation-equivalent years; HAC needs N ≥5(L+1). Automatic lags; '// &
   'actual paired dates shown.'//lf// &
   'Unavailable tests stay N/A; no padded zeros, beta=1 prior or dropped interior gaps. '// &
   'Different pairs may use different dates.'//lf// &
   'Holm: '//fmt_int(res%family_size)//' tests across ALL portfolios, metrics and windows; status: '// &
   trim(merge('unavailable', 'complete   ', res%adjustment_status /= 1))//'.'//lf// &
   'If any declared test is missing, all Holm values are N/A; the family is never reduced or split by page.'//lf// &
   'CIs are pointwise/asymptotic, not simultaneous or Holm-adjusted. No guarantee of finite-sample '// &
   'coverage or pure manager skill.'//lf// &
   'Alpha: B = Bartlett; PW = AR(1)-prewhitened Bartlett. Same N/L; alternate raw p is sensitivity '// &
   'only, outside Holm.'
if (coverage_enabled) footer = footer//lf//'See coverage audit pages for assisted exposures and '// &
   'excluded dates. CIs exclude proxy/omission uncertainty.'
do page = 1, npages
   off = (page - 1)*6
   call report_add_page(r, 'Incremental performance vs base'//lf//trim(tickers(res%base_portfolio_id)), 40, 2)
   call report_cell(r, 0, 3, 0, 1, x, y, w, h)
   call report_add_text(r, 'Paired Sharpe difference', 10.0_dp, x=x, y=y, w=w, h=12.0_dp, color='#164773')
   call report_add_text(r, 'Arithmetic | '//freq//' | af='//fmt_g(af), 6.5_dp, x=x, y=y + 14.0_dp, &
      w=w, h=h, color='#333333')
   call report_cell(r, 0, 3, 1, 2, x, y, w, h)
   call report_add_text(r, pick(coverage_enabled, 'Coverage-adjusted marginal alpha', &
      'Marginal holdings alpha'), 10.0_dp, x=x, y=y, w=w, h=12.0_dp, color='#164773')
   call report_add_text(r, 'Market: '//benchmark//' (first reference)'//lf//freq_beta//' | af='// &
      fmt_g(alpha_af)//' | beta span/warm-up: '//fmt_int(span)//lf// &
      'Primary: B | dashed sensitivity: PW', 6.5_dp, x=x, y=y + 14.0_dp, w=w, h=h, color='#333333')
   do row = 1, 3
      do col = 1, 2
         call report_canvas(r, 3 + 9*(row - 1), 3 + 9*row, col - 1, col, c)
         call forest_panel(c, s, res, row, col, off, min(6, npos - off), bound(col))
         call report_add_chart(r, c, 3 + 9*(row - 1), 3 + 9*row, col - 1, col)
      end do
   end do
   call report_add_text(r, footer, 5.0_dp, 30, 40, 0, 2, color='#595959')
   call report_cell(r, 39, 40, 1, 2, x, y, w, h)
   call report_add_text(r, 'Inference '//fmt_int(page)//'/'//fmt_int(npages), 5.5_dp, &
      x=x + w - 50.0_dp, y=y + h - 6.0_dp, w=50.0_dp, h=8.0_dp)
end do
end subroutine multi_inference_pages

subroutine forest_panel(c, s, res, row, col, off, nsel, b)
! one window x metric panel of the multi-strategy overview (axes fractions as in qis:
! location(value) = .48 + .12 value / bound, the strings from x = .64)
type(canvas_t), intent(inout) :: c
type(table_t), intent(in) :: s
type(multi_performance_inference_t), intent(in) :: res
integer, intent(in) :: row, col, off, nsel
real(dp), intent(in) :: b
real(dp) :: ytop, rowh, y0, yc
character(len=:), allocatable :: f
integer :: i, j, kk, idx
real(dp), parameter :: fsz = 5.6_dp
call chart_title(c, pick(row == 1, 'Full eligible history', trim(WINDOW_LABELS(row))), 7.0_dp, ytop)
f = merge('{:.1%}', '{:.2f}', col == 2)
call cv_text(c, 0.64_dp*c%w, ytop + fsz, 'Estimate [95% CI]; p raw / Holm', fsz - 0.3_dp)
y0 = ytop + fsz + 3.0_dp
rowh = (c%h - y0 - 10.0_dp)/real(max(nsel, 1), dp)
call cv_line(c, xloc(0.0_dp), y0, xloc(0.0_dp), y0 + nsel*rowh, '#8c8c8c', 0.6_dp, .true.)
do i = 1, nsel
   idx = res%positions(off + i)
   kk = 0
   do j = 1, size(res%estimate)
      if (res%portfolio_id(j) == idx .and. res%metric(j) == col .and. res%window(j) == row) kk = j
   end do
   if (kk == 0) cycle
   yc = y0 + (i - 0.5_dp)*rowh
   call cv_rect(c, 0.0_dp, y0 + (i - 1)*rowh + 0.05_dp*rowh, c%w, 0.9_dp*rowh, &
      merge('#edf3f8', '#f7f9fb', mod(i, 2) == 1))
   call cv_text(c, 1.0_dp, yc - 0.12_dp*rowh, shorten(s%cells(kk, 1), 25), fsz + 0.6_dp, bold=.true.)
   call cv_text(c, 1.0_dp, yc + 0.28_dp*rowh, trim(s%cells(kk, 4)), fsz - 0.4_dp, color='#595959')
   if (trim(s%cells(kk, 5)) /= 'N/A') then
      call cv_line(c, xloc(res%ci_lower(kk)), yc, xloc(res%ci_upper(kk)), yc, '#1764a0', 1.3_dp)
      call cv_rect(c, xloc(res%estimate(kk)) - 1.3_dp, yc - 1.3_dp, 2.6_dp, 2.6_dp, '#1764a0')
   end if
   if (col == 2) then
      call cv_text(c, 0.64_dp*c%w, yc - 0.22_dp*rowh, 'B: '//trim(s%cells(kk, 5)), fsz - 0.4_dp)
      call cv_text(c, 0.64_dp*c%w, yc + 0.06_dp*rowh, trim(s%cells(kk, 6)), fsz - 0.5_dp, color='#595959')
      if (trim(s%cells(kk, 7)) /= 'N/A') &
         call cv_line(c, xloc(res%comparison_lower(kk)), yc + 0.18_dp*rowh, &
            xloc(res%comparison_upper(kk)), yc + 0.18_dp*rowh, '#ba7539', 0.9_dp, .true.)
      call cv_text(c, 0.64_dp*c%w, yc + 0.34_dp*rowh, 'PW: '//trim(s%cells(kk, 7))//'; p '// &
         trim(s%cells(kk, 8)), fsz - 0.6_dp, color='#8b5427')
   else
      call cv_text(c, 0.64_dp*c%w, yc - 0.08_dp*rowh, trim(s%cells(kk, 5)), fsz)
      call cv_text(c, 0.64_dp*c%w, yc + 0.28_dp*rowh, trim(s%cells(kk, 6)), fsz, color='#595959')
   end if
end do
call cv_text(c, xloc(-b), c%h - 3.0_dp, fmt_py(-b, f), fsz, 'middle', '#595959')
call cv_text(c, xloc(0.0_dp), c%h - 3.0_dp, fmt_py(0.0_dp, f), fsz, 'middle', '#595959')
call cv_text(c, xloc(b), c%h - 3.0_dp, fmt_py(b, f), fsz, 'middle', '#595959')
contains
real(dp) function xloc(v)
real(dp), intent(in) :: v
xloc = (0.48_dp + 0.12_dp*v/b)*c%w
end function xloc
end subroutine forest_panel

function shorten(s, width) result(t)
! textwrap.shorten(s, width, placeholder='…') for single-line labels
character(len=*), intent(in) :: s
integer, intent(in) :: width
character(len=:), allocatable :: t
t = trim(s)
if (len(t) > width) t = t(1:width - 1)//'…'
end function shorten

! ================================================================ multi-portfolio factsheets

function navs_ts(pds, benchmark_prices, add_benchmarks, benchmark_first, benchmark) result(o)
! MultiPortfolioData.get_navs: portfolio navs on the dates of the first portfolio, with the
! benchmarks appended (add_benchmarks_to_navs) or one benchmark prepended (benchmark=...)
type(portfolio_data_t), intent(in) :: pds(:)
type(tseries), intent(in) :: benchmark_prices
logical, intent(in) :: add_benchmarks
logical, intent(in), optional :: benchmark_first
character(len=*), intent(in), optional :: benchmark
type(tseries) :: o
real(dp), allocatable :: x(:, :), tmp(:, :)
character(len=64), allocatable :: names(:)
integer :: k, jb
allocate (x(size(pds(1)%dates), size(pds)), names(size(pds)))
do k = 1, size(pds)
   tmp = reindex_ffill(pds(k)%dates, reshape(pds(k)%nav, [size(pds(k)%nav), 1]), pds(1)%dates)
   x(:, k) = tmp(:, 1)
   names(k) = pds(k)%ticker
end do
o = ts_new(pds(1)%dates, x, names)
if (present(benchmark)) then
   jb = col_index(benchmark_prices, benchmark)
   o = ts_hcat(o, ts_new(benchmark_prices%dates, benchmark_prices%x(:, jb:jb), [benchmark]), b_first=.true.)
else if (add_benchmarks) then
   o = ts_hcat(o, benchmark_prices, benchmark_first)
end if
end function navs_ts

subroutine mpd_left_column(r, pds, bp, pp, rfreq, add_b, rows, d0, d1, sh, nav_freq, swin, fsharpe, &
   tw, cw, weights_freq, freq_turnover, freq_cost, plabels, short, loc0, loc1)
! the common left column of the multi-portfolio factsheets: navs, drawdowns, time under water,
! rolling Sharpe, net exposures, turnover and costs of all portfolios (rows = gridspec rows of
! each panel)
type(report_t), intent(inout) :: r
type(portfolio_data_t), intent(in) :: pds(:)
type(tseries), intent(in) :: bp
type(perf_params_t), intent(in) :: pp
character(len=*), intent(in) :: rfreq, nav_freq, fsharpe, weights_freq
logical, intent(in) :: add_b
integer, intent(in) :: rows, d0, d1, swin, tw, cw
type(shading_t), intent(in) :: sh
character(len=*), intent(in), optional :: freq_turnover, freq_cost
integer, intent(in), optional :: plabels(:), loc0, loc1
logical, intent(in), optional :: short
integer :: lo, hi
type(tseries) :: navs
type(canvas_t) :: c
real(dp), allocatable :: x(:, :), y(:, :)
character(len=64), allocatable :: names(:)
character(len=256), allocatable :: labels(:)
integer, allocatable :: od(:), sel(:)
integer :: k, i
character(len=:), allocatable :: rb
rb = trim(bp%names(1))
navs = ts_locate(navs_ts(pds, bp, add_b), d0, d1)
call panel_prices(r, 0, rows, 0, 2, navs, pp, 'Cumulative performance ('//trim(pp%freq)// &
   '-freq stats) with bear/normal/bull regimes of '//rb//' '//rfreq//'-returns', '{:,.1f}', sh, &
   stats=plabels, short=short)
call panel_drawdowns(r, rows, 2*rows, 0, 2, navs, 'Running Drawdowns ('//nav_freq//'-freq)', sh)
call panel_time_under_water(r, 2*rows, 3*rows, 0, 2, navs, 'Rolling time under water ('//nav_freq//'-freq)', sh)
call panel_rolling_perf(r, 3*rows, 4*rows, 0, 2, navs_ts(pds, bp, add_b), RPS_SHARPE, swin, fsharpe, &
   'AVG_LAST', sh, d0, d1)
! net exposures: the weekly (get_weights default 'W-WED') weights summed, then resampled to
! weights_freq; located only when the report has a time period (lo, hi)
lo = d0; hi = d1
if (present(loc0)) lo = loc0
if (present(loc1)) hi = loc1
allocate (names(size(pds)))
do k = 1, size(pds)
   if (lo == NAT_DATE .or. hi == NAT_DATE) then
      call pd_get_weights_freq(pds(k), 'W-WED', od, y)
   else
      call pd_get_weights_freq(pds(k), 'W-WED', od, y, start_date=lo, end_date=hi)
   end if
   if (k == 1) then
      allocate (x(size(od), size(pds)))
      sel = od
   end if
   do i = 1, size(od)
      y(i, 1) = sum(y(i, :), mask=.not. is_nan(y(i, :)))
   end do
   x(:, k) = reindex_vec(od, y(:, 1), sel)
   names(k) = pds(k)%ticker
end do
od = sel
if (len_trim(weights_freq) > 0) then
   call resample_last_ffill(sel, x, weights_freq, od, y)
else
   y = x
end if
labels = legend_stats_labels(names, y, 'AVG_NONNAN_LAST', '{:.0%}')
call report_canvas(r, 4*rows, 5*rows, 0, 2, c)
call draw_series(c, 'Portfolio net exposures ('//trim(freq_label('', od))//'-freq)', od, y, labels, '{:.0%}', sh)
call report_add_chart(r, c, 4*rows, 5*rows, 0, 2)
! turnover and costs (totals of each portfolio) on the freq_turnover / freq_cost grids
call mpd_turnover_costs(pds, .true., tw, opt_str(freq_turnover, 'B'), lo, hi, od, x)
labels = legend_stats_labels(names, x, 'AVG_NONNAN_LAST', '{:.0%}')
call report_canvas(r, 5*rows, 6*rows, 0, 2, c)
call draw_series(c, fmt_int(tw)//'-period rolling '//freq_label(opt_str(freq_turnover, 'B'), od)// &
   '-freq Two-sided Turnover', od, x, labels, '{:.0%}', sh, y_min=0.0_dp)
call report_add_chart(r, c, 5*rows, 6*rows, 0, 2)
call mpd_turnover_costs(pds, .false., cw, opt_str(freq_cost, 'B'), lo, hi, od, x)
labels = legend_stats_labels(names, x, 'AVG_NONNAN_LAST', '{:.2%}')
call report_canvas(r, 6*rows, 7*rows, 0, 2, c)
call draw_series(c, fmt_int(cw)//'-period rolling '//freq_label(opt_str(freq_cost, 'B'), od)// &
   '-freq Costs %', od, x, labels, '{:.2%}', sh, y_min=0.0_dp)
call report_add_chart(r, c, 6*rows, 7*rows, 0, 2)
end subroutine mpd_left_column

function opt_str(s, default) result(t)
character(len=*), intent(in), optional :: s
character(len=*), intent(in) :: default
character(len=:), allocatable :: t
t = default
if (present(s)) t = trim(s)
end function opt_str

function freq_label(freq, dates) result(s)
! `freq or _infer_freq(index)`
character(len=*), intent(in) :: freq
integer, intent(in) :: dates(:)
character(len=:), allocatable :: s
if (len_trim(freq) > 0) then
   s = trim(freq)
else
   s = trim(infer_freq(dates))
end if
end function freq_label

subroutine pd_turnover_freq(pd, roll, freq, dates, x, add_total, partition, is_agg)
! PortfolioData.get_turnover(roll_period, freq, ...): turnover summed into freq bins (min_count 1)
! before the trailing rolling sum; freq '' = None
type(portfolio_data_t), intent(in) :: pd
integer, intent(in) :: roll
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: x(:, :)
logical, intent(in), optional :: add_total, is_agg
real(dp), intent(in), optional :: partition(:, :)
call pd_get_turnover_ext(pd, dates, x, is_agg=is_agg, add_total=add_total, roll_period=roll, &
   partition=partition, freq=freq)
end subroutine pd_turnover_freq

subroutine pd_costs_freq(pd, roll, freq, dates, x, add_total, partition, is_agg)
! PortfolioData.get_costs(roll_period, freq, ...): nav-normalised costs, resample(freq).sum()
! (empty bins zero) before the trailing rolling sum; freq '' = None
type(portfolio_data_t), intent(in) :: pd
integer, intent(in) :: roll
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: x(:, :)
logical, intent(in), optional :: add_total, is_agg
real(dp), intent(in), optional :: partition(:, :)
real(dp), allocatable :: c(:, :)
c = get_costs(pd, is_agg=is_agg, add_total=add_total, roll_period=0, partition=partition)
if (len_trim(freq) > 0) then
   call resample_sum(pd%dates, c, trim(freq), dates, x)
else
   dates = pd%dates
   x = c
end if
if (roll > 0) x = rolling_sum(x, roll)
end subroutine pd_costs_freq

subroutine mpd_turnover_costs(pds, is_turnover, roll, freq, d0, d1, dates, x)
! MultiPortfolioData.get_turnover / plot_costs: the aggregated turnover (or costs) of every
! portfolio on its freq grid, concatenated on the dates of the first and located to [d0, d1]
type(portfolio_data_t), intent(in) :: pds(:)
logical, intent(in) :: is_turnover
integer, intent(in) :: roll, d0, d1
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: x(:, :)
integer, allocatable :: dk(:), rows(:)
real(dp), allocatable :: xk(:, :), tmp(:, :)
integer :: k, i
do k = 1, size(pds)
   if (is_turnover) then
      call pd_turnover_freq(pds(k), roll, freq, dk, xk, is_agg=.true.)
   else
      call pd_costs_freq(pds(k), roll, freq, dk, xk, is_agg=.true.)
   end if
   if (k == 1) then
      dates = dk
      allocate (x(size(dk), size(pds)))
      x(:, 1) = xk(:, 1)
   else
      tmp = reindex_exact(dk, xk(:, 1:1), dates)
      x(:, k) = tmp(:, 1)
   end if
end do
rows = pack([(i, i = 1, size(dates))], (dates >= d0 .or. d0 == NAT_DATE) .and. (dates <= d1 .or. d1 == NAT_DATE))
dates = dates(rows)
x = x(rows, :)
end subroutine mpd_turnover_costs

function reindex_exact(dates, x, new_dates) result(y)
! df.reindex(new_dates): rows at equal dates, NaN elsewhere
integer, intent(in) :: dates(:), new_dates(:)
real(dp), intent(in) :: x(:, :)
real(dp), allocatable :: y(:, :)
integer :: i, k
allocate (y(size(new_dates), size(x, 2)))
y = nan()
k = 1
do i = 1, size(new_dates)
   do while (k <= size(dates))
      if (dates(k) >= new_dates(i)) exit
      k = k + 1
   end do
   if (k > size(dates)) exit
   if (dates(k) == new_dates(i)) y(i, :) = x(k, :)
end do
end function reindex_exact

function merge_str(a, b) result(s)
character(len=*), intent(in) :: a, b
character(len=:), allocatable :: s
if (len_trim(a) > 0) then
   s = trim(a)
else
   s = trim(b)
end if
end function merge_str

subroutine panel_factor_betas(r, r0, r1, c0, c1, pds, bp, benchmark, freq_beta, span, d0, d1, sh)
! MultiPortfolioData.plot_factor_betas: holdings-weighted EWM betas of each portfolio to the
! benchmark ('{:,.2f}', AVG_NONNAN_LAST)
type(report_t), intent(inout) :: r
integer, intent(in) :: r0, r1, c0, c1, span, d0, d1
type(portfolio_data_t), intent(in) :: pds(:)
type(tseries), intent(in) :: bp
character(len=*), intent(in) :: benchmark, freq_beta
type(shading_t), intent(in) :: sh
type(canvas_t) :: c
integer, allocatable :: bd(:), bd1(:)
real(dp), allocatable :: betas(:, :), x(:, :), tmp(:, :)
character(len=64), allocatable :: names(:)
character(len=256), allocatable :: labels(:)
integer :: k, jb, first
type(tseries) :: s
jb = col_index(bp, benchmark)
allocate (names(size(pds)))
do k = 1, size(pds)
   call pd_compute_portfolio_benchmark_betas(pds(k), ts_new(bp%dates, bp%x(:, jb:jb), [benchmark]), bd, betas, &
      freq_beta=freq_beta, factor_beta_span=span)
   if (k == 1) then
      allocate (x(size(bd), size(pds)))
      bd1 = bd
   end if
   tmp = reindex_ffill(bd, betas(:, 1:1), bd1)
   x(:, k) = tmp(:, 1)
   names(k) = pds(k)%ticker
end do
s = ts_locate(ts_new(bd1, x, names), d0, d1)
first = first_valid_date(s%dates, s%x)
labels = legend_stats_labels(names, s%x, 'AVG_NONNAN_LAST', '{:,.2f}')
call report_canvas(r, r0, r1, c0, c1, c)
call draw_series(c, fmt_int(span)//'-span rolling holdings-weighted Beta to '//benchmark//' ('//freq_beta// &
   '-freq),'//achar(10)//fmt_int(span)//'-return warm-up, '//first_label(first), s%dates, s%x, labels, &
   '{:,.2f}', sh)
call report_add_chart(r, c, r0, r1, c0, c1)
end subroutine panel_factor_betas

function first_label(d) result(s)
! first_estimate_label
integer, intent(in) :: d
character(len=:), allocatable :: s
if (d == NAT_DATE) then
   s = 'no eligible estimate'
else
   s = 'first shown '//fmt_date(d, DATE_FORMAT)
end if
end function first_label

subroutine generate_multi_portfolio_factsheet(pds, benchmark_prices, file, params, regime_freq, &
   regime_benchmark, backtest_name, heatmap_freq, add_benchmarks_to_navs, start_date, end_date, &
   freq_beta, factor_beta_span, add_performance_inference_sheet, config, report, rate_dates, rates, &
   perf_columns, perf_stats_labels, base_portfolio_id, add_pairwise_inference_sheets, alpha_coverage, &
   group_data, lookthrough_matrix, lookthrough_groups, add_group_exposures_and_pnl, &
   add_strategy_factsheets, instrument_names)
! generate_multi_portfolio_factsheet: one A4 page (gridspec 7 x 4) - left: navs, drawdowns,
! time under water, rolling Sharpe, net exposures, turnover and costs of all portfolios; right:
! Sharpe and max-drawdown bars, RA performance table, YE returns, correlations, regime Sharpe
! bars per benchmark (one or two), returns scatter and rolling betas. Then (default on) the
! multi-strategy inference overview of compute_multi_performance_inference (every portfolio
! minus the base portfolio base_portfolio_id, 1-based, default 1: paired Sharpe and marginal
! holdings alpha for the full / 5y / 3y windows with one Holm family), the optional pairwise
! expanding / rolling pages (add_pairwise_inference_sheets), the coverage audit pages when an
! alpha_coverage policy is given, the per-group exposure / P&L pages of every portfolio
! (add_group_exposures_and_pnl, needs group_data labels per instrument or a look-through matrix
! aligned to the instruments) and a strategy factsheet per portfolio
! (add_strategy_factsheets). rate_dates / rates (or config) are the rates_data of PerfParams.
type(portfolio_data_t), intent(in) :: pds(:)
type(tseries), intent(in) :: benchmark_prices
character(len=*), intent(in), optional :: file, regime_freq, regime_benchmark, backtest_name, &
   heatmap_freq, freq_beta
type(perf_params_t), intent(in), optional :: params
logical, intent(in), optional :: add_benchmarks_to_navs, add_performance_inference_sheet, &
   add_pairwise_inference_sheets, add_group_exposures_and_pnl, add_strategy_factsheets
integer, intent(in), optional :: start_date, end_date, factor_beta_span, base_portfolio_id
type(factsheet_config_t), intent(in), optional :: config
type(report_t), intent(out), optional :: report
integer, intent(in), optional :: rate_dates(:), perf_columns(:), perf_stats_labels(:)
real(dp), intent(in), optional :: rates(:)
type(holdings_alpha_coverage_t), intent(in), optional :: alpha_coverage
character(len=*), intent(in), optional :: group_data(:), lookthrough_groups(:), instrument_names(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
type(report_t) :: r
type(perf_params_t) :: pp
type(tseries) :: bp, navs, navsb, nb
type(shading_t) :: sh
type(table_t) :: tbl
character(len=:), allocatable :: rfreq, rb, hfreq, name, fbeta, nav_freq, fsharpe, fturn, fcost, wfreq
integer, allocatable :: cols(:), plabels(:)
integer :: d0, d1, span, jb, k, swin, tw, cw, base, loc0, loc1
logical :: add_b, add_inf, add_pair
pp = perf_params(freq='W-WED')
rfreq = 'QE'; hfreq = 'YE'; fbeta = 'B'; span = 260
swin = 260; fsharpe = ''; tw = 260; cw = 260; fturn = 'B'; fcost = 'B'; wfreq = ''
if (present(config)) then
   pp = factsheet_perf_params(config)
   rfreq = trim(config%freq_regime); hfreq = trim(config%heatmap_freq)
   fbeta = trim(config%freq_beta); span = config%factor_beta_span
   swin = config%sharpe_rolling_window; fsharpe = trim(config%freq_sharpe)
   tw = config%turnover_rolling_period; cw = config%cost_rolling_period
   fturn = trim(config%freq_turnover); fcost = trim(config%freq_cost); wfreq = trim(config%weights_freq)
end if
if (present(params)) pp = params
call set_rates(pp, rate_dates, rates)
call resolve_columns(config, perf_columns, perf_stats_labels, cols, plabels)
if (present(regime_freq)) rfreq = regime_freq
if (present(heatmap_freq)) hfreq = heatmap_freq
if (present(freq_beta)) fbeta = freq_beta
if (present(factor_beta_span)) span = factor_beta_span
add_b = .false.; if (present(add_benchmarks_to_navs)) add_b = add_benchmarks_to_navs
add_inf = .true.; if (present(add_performance_inference_sheet)) add_inf = add_performance_inference_sheet
add_pair = .false.; if (present(add_pairwise_inference_sheets)) add_pair = add_pairwise_inference_sheets
base = 1; if (present(base_portfolio_id)) base = base_portfolio_id
bp = ts_new(pds(1)%dates, reindex_ffill(benchmark_prices%dates, benchmark_prices%x, pds(1)%dates), &
   benchmark_prices%names)
rb = trim(bp%names(1))
if (present(regime_benchmark)) rb = regime_benchmark
jb = col_index(bp, rb)
d0 = NAT_DATE; d1 = NAT_DATE
if (present(start_date)) d0 = start_date
if (present(end_date)) d1 = end_date
loc0 = d0; loc1 = d1
navs = ts_locate(navs_ts(pds, bp, .false.), d0, d1)
d0 = navs%dates(1); d1 = navs%dates(size(navs%dates))
if (loc0 /= NAT_DATE .and. loc1 == NAT_DATE) loc1 = d1
if (loc1 /= NAT_DATE .and. loc0 == NAT_DATE) loc0 = d0
navsb = ts_locate(navs_ts(pds, bp, add_b), d0, d1)
nav_freq = infer_freq(navs%dates)
name = ''
if (present(backtest_name)) name = backtest_name
call report_new(r, merge_str(name, 'Multi-portfolio factsheet'))
call report_add_page(r, name, 7, 4)
call regime_shading(bp%dates, bp%x(:, jb), rfreq, sh)
call mpd_left_column(r, pds, bp, pp, rfreq, add_b, 1, d0, d1, sh, nav_freq, swin, fsharpe, tw, cw, &
   wfreq, fturn, fcost, plabels, cfg_short(config), loc0, loc1)
! right column
call panel_perf_bars(r, 0, 1, 2, 3, navsb, '', pp, PS_SHARPE_RF0, &
   trim(perf_stat_names(PS_SHARPE_RF0))//': '//ts_period_str(navsb), digits_to_show=1)
call panel_perf_bars(r, 0, 1, 3, 4, navsb, '', pp, PS_MAX_DD, &
   trim(perf_stat_names(PS_MAX_DD))//': '//ts_period_str(navsb), digits_to_show=1)
nb = ts_locate(navs_ts(pds, bp, add_b, benchmark=rb), d0, d1)
tbl = ra_perf_benchmark_table(nb, rb, pp, cols, 'Asset', &
   'RA performance table for '//trim(pp%freq_vol)//'-freq returns with beta to '//rb//': '// &
   ts_period_str(nb), digits_to_show=1, short=cfg_short(config))
call report_add_table(r, tbl, 1, 2, 2, 4)
tbl = periodic_returns_table(navsb, hfreq, title=hfreq//' returns', hline_rows=[2], &
   date_format=cfg_date_format(config, hfreq))
call report_add_table(r, tbl, 2, 3, 2, 4)
if (size(navsb%names) > 1) then
   tbl = returns_corr_table(navsb, trim(pp%freq), 'Correlation of '//trim(pp%freq)//'-freq returns')
   call report_add_table(r, tbl, 3, 4, 2, 4)
end if
if (size(bp%names) > 1) then
   do k = 1, 2
      call panel_regime_data(r, 4, 5, 1 + k, 2 + k, ts_locate(navs_ts(pds, bp, .false., benchmark=trim(bp%names(k))), &
         d0, d1), trim(bp%names(k)), pp, rfreq, 'Sharpe ratio attribution to '//trim(bp%names(k))// &
         ' Bear/Normal/Bull regimes of '//rfreq//' returns')
   end do
   call panel_factor_betas(r, 5, 6, 2, 4, pds, bp, trim(bp%names(1)), fbeta, span, d0, d1, sh)
   call panel_factor_betas(r, 6, 7, 2, 4, pds, bp, trim(bp%names(2)), fbeta, span, d0, d1, sh)
else
   call panel_regime_data(r, 4, 5, 2, 4, nb, rb, pp, rfreq, 'Sharpe in '//rb// &
      ' Bear/Normal/Bull '//rfreq//'-freq regimes')
   call panel_returns_scatter(r, 5, 6, 2, 4, nb, rb, trim(pp%freq_reg), 'Scatterplot of '// &
      trim(pp%freq_reg)//'-freq returns vs '//rb, ci_band=.true.)
   call panel_factor_betas(r, 6, 7, 2, 4, pds, bp, rb, fbeta, span, d0, d1, sh)
end if
! ---- inference overview, pairwise pages and coverage audits
if ((add_inf .or. add_pair) .and. size(pds) > 1) then
   block
      type(multi_performance_inference_t) :: res
      character(len=64), allocatable :: tickers(:)
      allocate (tickers(size(pds)))
      do k = 1, size(pds)
         tickers(k) = pds(k)%ticker
      end do
      call compute_multi_performance_inference(pds, ts_new(bp%dates, bp%x(:, 1:1), bp%names(1:1)), res, &
         base_portfolio_id=base, start_date=d0, end_date=d1, freq=trim(pp%freq_vol), &
         rate_dates=pp%rate_dates, rates=pp%rates, freq_beta=fbeta, factor_beta_span=span, &
         alpha_coverage=alpha_coverage, include_paths=add_pair)
      if (add_inf) call multi_inference_pages(r, res, tickers, trim(pp%freq_vol), fbeta, span, &
         trim(bp%names(1)), res%pairs(1)%sharpe%af, res%pairs(1)%alpha%af, present(alpha_coverage))
      if (add_pair) then
         do k = 1, size(res%positions)
            call inference_page(r, res%pairs(k), trim(tickers(res%positions(k)))//' vs '//trim(tickers(base)), &
               trim(pp%freq_vol), fbeta, span, trim(bp%names(1)), .true., present(alpha_coverage))
         end do
      end if
      if (present(alpha_coverage)) then
         do k = 1, size(res%positions)
            call coverage_audit_pages(r, res%pairs(k), 'Portfolio versus base', &
               [character(len=64) :: tickers(res%positions(k)), tickers(base)], trim(bp%names(1)), &
               fbeta, span, alpha_coverage, strategy_only=(k > 1), instrument_names=instrument_names)
         end do
      end if
   end block
end if
if (present(add_group_exposures_and_pnl)) then
   if (add_group_exposures_and_pnl .and. (present(group_data) .or. present(lookthrough_matrix))) then
      call group_exposures_pnl_pages(r, pds, loc0, loc1, ts_new(bp%dates, bp%x(:, jb:jb), [rb]), rfreq, &
         group_data, lookthrough_matrix, lookthrough_groups)
   end if
end if
if (present(add_strategy_factsheets)) then
   if (add_strategy_factsheets) then
      do k = 1, size(pds)
         block
            type(report_t) :: rs
            call generate_strategy_factsheet(pds(k), benchmark_prices, params=pp, regime_freq=rfreq, &
               start_date=d0, end_date=d1, add_performance_inference_sheet=add_inf, config=config, &
               report=rs, group_data=group_data, lookthrough_matrix=lookthrough_matrix, &
               lookthrough_groups=lookthrough_groups, is_grouped=(present(group_data) .or. &
               present(lookthrough_matrix)), add_grouped_exposures=(present(group_data) .or. &
               present(lookthrough_matrix)), alpha_coverage=alpha_coverage, instrument_names=instrument_names)
            call append_report(r, rs)
         end block
      end do
   end if
end if
if (present(file)) call write_report(r, file)
if (present(report)) report = r
end subroutine generate_multi_portfolio_factsheet
subroutine generate_strategy_benchmark_factsheet(pds, benchmark_prices, file, params, regime_freq, &
   backtest_name, add_benchmarks_to_navs, start_date, end_date, freq_beta, factor_beta_span, &
   recent_ra_perf_table_start_date, add_performance_inference_sheet, strategy_idx, benchmark_idx, &
   config, report, rate_dates, rates, perf_columns, perf_stats_labels, group_data, lookthrough_matrix, &
   lookthrough_groups, brinson_group_data, add_brinson_attribution, add_tracking_error_table, &
   add_exposures_comp, add_exposures_pnl_attribution, add_joint_instrument_history_report, &
   add_strategy_factsheet, add_grouped_exposures, add_grouped_cum_pnl, alpha_coverage, instrument_names, &
   asset_tail_count)
! generate_strategy_benchmark_factsheet_plt: strategy vs benchmark portfolio on one A4 page
! (gridspec 14 x 4) - left: navs, drawdowns, time under water, rolling Sharpe, exposures,
! turnover, costs; right: RA tables (full and recent), YE returns, regime Sharpe bars (one or
! two benchmarks), rolling annualised benchmark alpha, rolling holdings betas, returns scatter;
! then the paired performance inference page (strategy minus benchmark portfolio) with the
! coverage audit pages of an alpha_coverage policy, the Brinson attribution page (default on;
! brinson_group_data or group_data labels, else one group per instrument) and the optional
! sheets: per-instrument attribution / IR table (add_tracking_error_table), strategy vs
! benchmark exposure and turnover per instrument (add_exposures_comp), exposures and cumulative
! P&L by group (add_exposures_pnl_attribution), the joint instrument history and a strategy
! factsheet per portfolio (add_strategy_factsheet). With group_data (or a look-through matrix)
! the RA tables add the group navs of each portfolio ('<portfolio>-<group>', benchmark row
! dropped). The report period is always located (time_period = the first nav span by default).
type(portfolio_data_t), intent(in) :: pds(:)
type(tseries), intent(in) :: benchmark_prices
character(len=*), intent(in), optional :: file, regime_freq, backtest_name, freq_beta, &
   recent_ra_perf_table_start_date
type(perf_params_t), intent(in), optional :: params
logical, intent(in), optional :: add_benchmarks_to_navs, add_performance_inference_sheet
integer, intent(in), optional :: start_date, end_date, factor_beta_span, strategy_idx, benchmark_idx
type(factsheet_config_t), intent(in), optional :: config
type(report_t), intent(out), optional :: report
integer, intent(in), optional :: rate_dates(:), perf_columns(:), perf_stats_labels(:), asset_tail_count
real(dp), intent(in), optional :: rates(:)
character(len=*), intent(in), optional :: group_data(:), lookthrough_groups(:), brinson_group_data(:), &
   instrument_names(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
logical, intent(in), optional :: add_brinson_attribution, add_tracking_error_table, add_exposures_comp, &
   add_exposures_pnl_attribution, add_joint_instrument_history_report, add_strategy_factsheet, &
   add_grouped_exposures, add_grouped_cum_pnl
type(holdings_alpha_coverage_t), intent(in), optional :: alpha_coverage
type(report_t) :: r
type(perf_params_t) :: pp, pp_recent
type(tseries) :: bp, navs, nb
real(dp), allocatable :: part(:, :)
character(len=64), allocatable :: gnames(:), inames(:)
logical :: grouped
integer :: tail
type(shading_t) :: sh
type(table_t) :: tbl
type(canvas_t) :: c
character(len=:), allocatable :: rfreq, rb, name, fbeta, nav_freq, fsharpe, fturn, fcost, wfreq
integer, allocatable :: cols(:), plabels(:)
integer :: d0, d1, span, jb, k, d_recent, is, ib, swin, tw, cw, loc0, loc1
integer, allocatable :: ad(:)
real(dp), allocatable :: alphas(:, :)
character(len=64), allocatable :: names(:)
character(len=256), allocatable :: labels(:)
logical :: add_b, add_inf
pp = perf_params(freq='W-WED')
rfreq = 'QE'; fbeta = 'B'; span = 260
swin = 260; fsharpe = ''; tw = 260; cw = 260; fturn = 'B'; fcost = 'B'; wfreq = ''
if (present(config)) then
   pp = factsheet_perf_params(config)
   rfreq = trim(config%freq_regime); fbeta = trim(config%freq_beta); span = config%factor_beta_span
   swin = config%sharpe_rolling_window; fsharpe = trim(config%freq_sharpe)
   tw = config%turnover_rolling_period; cw = config%cost_rolling_period
   fturn = trim(config%freq_turnover); fcost = trim(config%freq_cost); wfreq = trim(config%weights_freq)
end if
if (present(params)) pp = params
call set_rates(pp, rate_dates, rates)
call resolve_columns(config, perf_columns, perf_stats_labels, cols, plabels)
if (.not. present(config) .and. trim(pp%freq) == 'QE') wfreq = 'ME'
if (present(regime_freq)) rfreq = regime_freq
if (present(freq_beta)) fbeta = freq_beta
if (present(factor_beta_span)) span = factor_beta_span
add_b = .false.; if (present(add_benchmarks_to_navs)) add_b = add_benchmarks_to_navs
add_inf = .true.; if (present(add_performance_inference_sheet)) add_inf = add_performance_inference_sheet
is = 1; if (present(strategy_idx)) is = strategy_idx
ib = 2; if (present(benchmark_idx)) ib = benchmark_idx
bp = ts_new(pds(1)%dates, reindex_ffill(benchmark_prices%dates, benchmark_prices%x, pds(1)%dates), &
   benchmark_prices%names)
rb = trim(bp%names(1))
jb = 1
d0 = NAT_DATE; d1 = NAT_DATE
if (present(start_date)) d0 = start_date
if (present(end_date)) d1 = end_date
navs = ts_locate(navs_ts(pds, bp, .false.), d0, d1)
d0 = navs%dates(1); d1 = navs%dates(size(navs%dates))
loc0 = d0; loc1 = d1
nav_freq = infer_freq(navs%dates)
name = ''
if (present(backtest_name)) name = backtest_name
tail = 10; if (present(asset_tail_count)) tail = asset_tail_count
inames = asset_names(pds(is))
if (present(instrument_names)) inames = instrument_names
grouped = present(group_data) .or. present(lookthrough_matrix)
if (grouped) call resolve_groups(group_data, lookthrough_matrix, lookthrough_groups, part, gnames)
call report_new(r, merge_str(name, 'Strategy vs benchmark factsheet'))
call report_add_page(r, name, 14, 4)
call regime_shading(bp%dates, bp%x(:, jb), rfreq, sh)
call mpd_left_column(r, pds, bp, pp, rfreq, add_b, 2, d0, d1, sh, nav_freq, swin, fsharpe, tw, cw, &
   wfreq, fturn, fcost, plabels, cfg_short(config), loc0, loc1)
! RA tables of the portfolios with the benchmark (plot_ac_ra_perf_table; grouped: the group navs
! of each portfolio after the benchmark, which is dropped from the rows)
nb = ts_locate(navs_ts(pds, bp, add_b), d0, d1)
if (.not. add_b) nb = ts_hcat(nb, ts_new(bp%dates, bp%x(:, jb:jb), [rb]))
if (grouped .and. .not. add_b) nb = with_group_navs(nb, d0, d1)
tbl = ra_perf_benchmark_table(nb, rb, pp, cols, 'Asset', &
   'RA performance table for '//trim(pp%freq_vol)//'-freq returns with beta to '//rb//': '// &
   ts_period_str(nb), digits_to_show=1, short=cfg_short(config), drop_benchmark=(grouped .and. .not. add_b))
call ac_table_lines(tbl)
call report_add_table(r, tbl, 0, 2, 2, 4)
if (present(recent_ra_perf_table_start_date)) then
   d_recent = parse_date(recent_ra_perf_table_start_date)
else
   d_recent = parse_date(DEFAULT_RECENT_RA_PERF_TABLE_START_DATE)
end if
if (d_recent > d1) d_recent = d0
pp_recent = pp
if (trim(infer_freq(bp%dates)) == 'B' .or. trim(infer_freq(bp%dates)) == 'D') pp_recent%freq_reg = 'W-WED'
block
   type(tseries) :: pr
   pr = ts_locate(nb, d_recent, d1)
   if (grouped .and. .not. add_b) then
      pr = ts_locate(navs_ts(pds, bp, .false.), d_recent, d1)
      pr = ts_hcat(pr, ts_new(bp%dates, bp%x(:, jb:jb), [rb]))
      pr = with_group_navs(pr, d_recent, d1)
   end if
   tbl = ra_perf_benchmark_table(pr, rb, pp_recent, cols, 'Asset', &
      'RA performance table for '//trim(pp%freq_vol)//'-freq returns with beta to '//rb//': '// &
      ts_period_str(pr), digits_to_show=1, short=cfg_short(config), drop_benchmark=(grouped .and. .not. add_b))
   call ac_table_lines(tbl)
   call report_add_table(r, tbl, 2, 4, 2, 4)
end block
tbl = periodic_returns_table(ts_locate(navs_ts(pds, bp, add_b), d0, d1), 'YE', title='YE-returns', hline_rows=[2], &
   date_format=cfg_date_format(config, 'YE'))
call report_add_table(r, tbl, 4, 6, 2, 4)
if (size(bp%names) == 1) then
   call panel_regime_data(r, 6, 8, 2, 4, ts_locate(navs_ts(pds, bp, .false., benchmark=rb), d0, d1), rb, pp, &
      rfreq, 'Sharpe in '//rb//' Bear/Normal/Bull '//rfreq//'-freq regimes')
else
   do k = 1, 2
      call panel_regime_data(r, 6, 8, 1 + k, 2 + k, ts_locate(navs_ts(pds, bp, .false., &
         benchmark=trim(bp%names(k))), d0, d1), trim(bp%names(k)), pp, rfreq, 'Sharpe in '// &
         trim(bp%names(k))//' Bear/Normal/Bull '//rfreq//'-freq regimes')
   end do
end if
! rolling benchmark alpha
call mpd_compute_rolling_benchmark_alpha(pds, ts_new(bp%dates, bp%x(:, jb:jb), [rb]), ad, alphas, &
   freq_beta=fbeta, factor_beta_span=span)
allocate (names(size(pds)))
do k = 1, size(pds)
   names(k) = pds(k)%ticker
end do
labels = legend_stats_labels(names, alphas, 'AVG_NONNAN_LAST', '{:.1%}')
call report_canvas(r, 8, 10, 2, 4, c)
call draw_series(c, fmt_int(span)//'-span rolling annualised Alpha of '//fbeta//'-freq returns to '//rb// &
   ','//achar(10)//'prior-period beta, '//first_label(first_valid_date(ad, alphas)), ad, alphas, labels, &
   '{:.1%}', sh, 'lower left')
call report_add_chart(r, c, 8, 10, 2, 4)
call panel_factor_betas(r, 10, 12, 2, 4, pds, bp, rb, fbeta, span, d0, d1, sh)
call panel_returns_scatter(r, 12, 14, 2, 4, ts_locate(navs_ts(pds, bp, .false., benchmark=rb), d0, d1), rb, &
   trim(pp%freq_reg), 'Scatterplot of '//trim(pp%freq_reg)//'-freq returns vs '//rb, ci_band=.true.)
if (add_inf) then
   block
      type(performance_inference_t) :: inf
      call compute_paired_performance_inference(pds(is), pds(ib), ts_new(bp%dates, bp%x(:, 1:1), bp%names(1:1)), &
         d0, d1, trim(pp%freq_vol), inf, rate_dates=pp%rate_dates, rates=pp%rates, freq_beta=fbeta, &
         factor_beta_span=span)
      call inference_page(r, inf, trim(pds(is)%ticker)//' vs '//trim(pds(ib)%ticker), trim(pp%freq_vol), &
         fbeta, span, rb, .true., present(alpha_coverage))
      if (present(alpha_coverage)) call coverage_audit_pages(r, inf, 'Paired portfolios', &
         [character(len=64) :: pds(is)%ticker, pds(ib)%ticker], rb, fbeta, span, alpha_coverage, &
         instrument_names=inames)
   end block
end if
block
   logical :: flag
   flag = .true.; if (present(add_brinson_attribution)) flag = add_brinson_attribution
   if (flag) call brinson_page()
   flag = .false.; if (present(add_tracking_error_table)) flag = add_tracking_error_table
   if (flag) call tracking_error_table_page()
   flag = .false.; if (present(add_exposures_comp)) flag = add_exposures_comp
   if (flag) call exposures_comp_pages()
   flag = .false.; if (present(add_exposures_pnl_attribution)) flag = add_exposures_pnl_attribution
   if (flag .and. grouped) call exposures_pnl_pages()
   flag = .false.; if (present(add_joint_instrument_history_report)) flag = add_joint_instrument_history_report
   if (flag) call joint_history_page()
   flag = .false.; if (present(add_strategy_factsheet)) flag = add_strategy_factsheet
   if (flag) then
      do k = 1, size(pds)
         block
            type(report_t) :: rs
            call generate_strategy_factsheet(pds(k), benchmark_prices, params=pp, regime_freq=rfreq, &
               start_date=d0, end_date=d1, add_performance_inference_sheet=add_inf, config=config, &
               recent_ra_perf_table_start_date=recent_ra_perf_table_start_date, instrument_names=inames, &
               report=rs, group_data=group_data, lookthrough_matrix=lookthrough_matrix, &
               lookthrough_groups=lookthrough_groups, is_grouped=grouped, &
               add_grouped_exposures=add_grouped_exposures, add_grouped_cum_pnl=add_grouped_cum_pnl, &
               alpha_coverage=alpha_coverage)
            call append_report(r, rs)
         end block
      end do
   end if
end block
if (present(file)) call write_report(r, file)
if (present(report)) report = r

contains

function with_group_navs(p, a0, a1) result(o)
! the panel p with the group navs of every portfolio appended as '<portfolio>-<group>'
type(tseries), intent(in) :: p
integer, intent(in) :: a0, a1
type(tseries) :: o
type(tseries) :: g
integer :: kk, jj
o = p
do kk = 1, size(pds)
   g = group_navs(pds(kk), part, gnames, a0, a1)
   do jj = 1, size(g%names)
      g%names(jj) = trim(pds(kk)%ticker)//'-'//trim(gnames(jj))
   end do
   o = ts_hcat(o, g)
end do
end function with_group_navs

subroutine ac_table_lines(t)
! rows_edge_lines: after the portfolios and after the groups of each portfolio
type(table_t), intent(inout) :: t
integer :: kk, nrow
t%row_colors = ''
nrow = size(t%line_after)
t%line_after(min(size(pds), nrow)) = .true.
if (grouped .and. .not. add_b) then
   do kk = 1, size(pds)
      if (size(pds) + kk*size(gnames) <= nrow) t%line_after(size(pds) + kk*size(gnames)) = .true.
   end do
end if
end subroutine ac_table_lines

subroutine brinson_page()
! the Brinson performance attribution page: the totals table, the cumulative active total,
! total active effects by group, grouped allocation and selection effects and the average
! active weights by group
type(brinson_t) :: res
integer, allocatable :: bdates(:)
real(dp), allocatable :: bpart(:, :), avg(:, :), cur(:, :), x(:, :)
character(len=64), allocatable :: bg(:), cats(:)
integer :: baseline, last_date, nbg
type(canvas_t) :: cc
type(tseries) :: shared
if (present(brinson_group_data)) then
   call resolve_groups(brinson_group_data, part=bpart, gnames=bg)
else if (grouped) then
   bpart = part
   bg = gnames
else
   call identity_partition(size(pds(is)%weights, 2), inames, bpart, bg)
end if
nbg = size(bg)
call prd_compute_brinson_attribution(pds(is), pds(ib), bpart, bg, res, bdates, start_date=d0, end_date=d1)
shared = ts_dropna_rows(ts_hcat(ts_locate(nav_ts(pds(is)), d0, d1), ts_locate(nav_ts(pds(ib)), d0, d1)))
call report_add_page(r, trim(name)//' Brinson performance attribution report: '//period_str(shared%dates(1), &
   shared%dates(size(shared%dates)))//achar(10)//'Gross of realised trading costs. Interaction returns added '// &
   '100% to instrument selection', 3, 2)
call report_add_table(r, brinson_table(res, trim(pds(is)%ticker), trim(pds(ib)%ticker)), 0, 1, 0, 1)
x = res%active_total(:, 1:2)
call cum_panel(1, 2, 0, 1, x, [character(len=64) :: 'Allocation Total', 'Selection Total'], &
   'Cumulative Active Attribution Effects', bdates)
x = res%allocation(:, 1:nbg) + res%selection(:, 1:nbg)
call cum_panel(0, 1, 1, 2, x, bg, 'Total Cumulative Active Effects by Groups', bdates)
allocate (cats(nbg + 1))
cats(1:nbg) = bg
cats(nbg + 1) = 'Total Sum'
x = res%allocation
call cum_panel(1, 2, 1, 2, x, cats, 'Cumulative Asset Class Allocation Effects', bdates)
x = res%selection
call cum_panel(2, 3, 1, 2, x, cats, 'Cumulative Instrument Selection Effects', bdates)
call prd_exposure_tables(pds([is, ib]), bpart, avg, cur, baseline, last_date, start_date=d0, end_date=d1)
call report_canvas(r, 2, 3, 0, 1, cc)
call chart_hbars(cc, reshape(avg(:, 1) - avg(:, 2), [nbg, 1]), bg, 'Average look-through active weights', &
   '{:.0%}', FS)
call report_add_chart(r, cc, 2, 3, 0, 1)
end subroutine brinson_page

subroutine cum_panel(r0, r1, c0, c1, xx, nm, title, dd)
! cumulative Brinson effects with LAST_NONNAN legends ('name = x')
integer, intent(in) :: r0, r1, c0, c1, dd(:)
real(dp), intent(inout) :: xx(:, :)
character(len=*), intent(in) :: nm(:), title
type(canvas_t) :: cc
integer :: jj
do jj = 1, size(xx, 2)
   call nancumsum(xx(:, jj))
end do
call report_canvas(r, r0, r1, c0, c1, cc)
call draw_series(cc, title, dd, xx, legend_stats_labels(nm, xx, 'LAST_NONNAN', '{:.0%}'), '{:.0%}', sh)
call report_add_chart(r, cc, r0, r1, c0, c1)
end subroutine cum_panel

subroutine tracking_error_table_page()
! MultiPortfolioData.compute_tracking_error_table: per-instrument P&L difference, IR, total
! performance, annualised turnover and cost of both portfolios ('{:.2%}', instruments sorted)
type(tracking_error_table_t) :: te
type(table_t) :: t
integer, allocatable :: ord(:)
integer :: ii, jj, n
character(len=64) :: sn, bn
call mpd_compute_tracking_error_table_ext(pds(is), pds(ib), te, freq='B', start_date=d0, end_date=d1)
n = size(te%total_diff)
ord = name_order(inames(1:n))
sn = pds(is)%ticker; bn = pds(ib)%ticker
call table_new(t, n, 9, '', 6.0_dp)
t%header(1) = ''
t%header(2) = trim(sn)//'-'//trim(bn)//' total perf'
t%header(3) = 'IR'
t%header(4) = trim(sn)//' total perf'
t%header(5) = trim(bn)//' total perf'
t%header(6) = trim(sn)//' an turnover'
t%header(7) = trim(bn)//' an turnover'
t%header(8) = trim(sn)//' an cost'
t%header(9) = trim(bn)//' an cost'
do ii = 1, n
   jj = ord(ii)
   t%cells(ii, 1) = inames(jj)
   t%cells(ii, 2) = fmt_cell(te%total_diff(jj), '{:.2%}')
   t%cells(ii, 3) = fmt_cell(te%ir(jj), '{:.2%}')
   t%cells(ii, 4) = fmt_cell(te%strategy_perf(jj), '{:.2%}')
   t%cells(ii, 5) = fmt_cell(te%benchmark_perf(jj), '{:.2%}')
   t%cells(ii, 6) = fmt_cell(te%strategy_turnover(jj), '{:.2%}')
   t%cells(ii, 7) = fmt_cell(te%benchmark_turnover(jj), '{:.2%}')
   t%cells(ii, 8) = fmt_cell(te%strategy_cost(jj), '{:.2%}')
   t%cells(ii, 9) = fmt_cell(te%benchmark_cost(jj), '{:.2%}')
end do
call report_add_page(r, trim(name)//' Per-instrument attribution and IR', 1, 1)
call report_add_table(r, t, 0, 1, 0, 1)
end subroutine tracking_error_table_page

subroutine exposures_comp_pages()
! add_exposures_comp: for each instrument (both tails of the last active exposure) the weights
! and the two-sided turnover of strategy and benchmark (AVG_MIN_MAX_LAST)
integer, allocatable :: sd(:), bd2(:), td1(:), td2(:), ord(:)
real(dp), allocatable :: sw(:, :), bw(:, :), st(:, :), bt(:, :), score(:), x(:, :), t1(:, :)
integer, allocatable :: ud(:)
character(len=64) :: nm2(2)
type(canvas_t) :: cc
integer :: ii, jj, n
call prd_get_aligned_weights(pds(is), pds(ib), sd, sw, bd2, bw, start_date=d0, end_date=d1)
call prd_get_aligned_turnover(pds(is), pds(ib), td1, st, td2, bt, start_date=d0, end_date=d1)
n = size(sw, 2)
allocate (score(n))
do jj = 1, n
   score(jj) = last_nonnan(sw(:, jj)) - last_nonnan(bw(:, jj))
end do
ord = tail_order(score, tail)
nm2(1) = pds(is)%ticker; nm2(2) = pds(ib)%ticker
do ii = 1, size(ord)
   jj = ord(ii)
   call report_add_page(r, trim(inames(jj))//' Exposures and Two-sided Turnover', 2, 1)
   ud = union_dates(sd, bd2)
   allocate (x(size(ud), 2))
   t1 = reindex_exact(sd, sw(:, jj:jj), ud); x(:, 1) = t1(:, 1)
   t1 = reindex_exact(bd2, bw(:, jj:jj), ud); x(:, 2) = t1(:, 1)
   call report_canvas(r, 0, 1, 0, 1, cc)
   call draw_series(cc, 'Exposures', ud, x, legend_stats_labels(nm2, x, 'AVG_MIN_MAX_LAST', '{:,.2%}'), '{:,.2%}')
   call report_add_chart(r, cc, 0, 1, 0, 1)
   deallocate (x)
   ud = union_dates(td1, td2)
   allocate (x(size(ud), 2))
   t1 = reindex_exact(td1, st(:, jj:jj), ud); x(:, 1) = t1(:, 1)
   t1 = reindex_exact(td2, bt(:, jj:jj), ud); x(:, 2) = t1(:, 1)
   call report_canvas(r, 1, 2, 0, 1, cc)
   call draw_series(cc, 'Two-sided Turnover', ud, x, legend_stats_labels(nm2, x, 'AVG_MIN_MAX_LAST', '{:,.2%}'), &
      '{:,.2%}')
   call report_add_chart(r, cc, 1, 2, 0, 1)
   deallocate (x)
end do
end subroutine exposures_comp_pages

subroutine exposures_pnl_pages()
! add_exposures_pnl_attribution: per group (both tails of the active cumulative P&L) the
! aggregated net exposures and the cumulative P&L of strategy and benchmark, four groups a page
real(dp), allocatable :: sa(:, :, :), ba(:, :, :), sp(:, :, :), bpn(:, :, :), byi(:, :, :), x(:, :), score(:), &
   t1(:, :)
logical, allocatable :: mem(:, :)
character(len=group_len), allocatable :: gn(:)
integer, allocatable :: wd1(:), wd2(:), pd1(:), pd2(:), ord(:), ud(:)
character(len=64) :: nm2(2)
type(canvas_t) :: cc
integer :: ii, g, row, nrows
call prd_get_grouped_long_short_weights(pds(is), part, gnames, wd1, sa, byi, mem, gn, start_date=d0, end_date=d1)
call prd_get_grouped_long_short_weights(pds(ib), part, gnames, wd2, ba, byi, mem, gn, start_date=d0, end_date=d1)
call prd_get_grouped_cum_pnls(pds(is), part, gnames, pd1, sp, byi, mem, gn, start_date=d0, end_date=d1)
call prd_get_grouped_cum_pnls(pds(ib), part, gnames, pd2, bpn, byi, mem, gn, start_date=d0, end_date=d1)
allocate (score(size(gn)))
do g = 1, size(gn)
   score(g) = last_nonnan(sp(:, 1, g)) - last_nonnan(bpn(:, 1, g))
end do
ord = tail_order(score, tail)
nm2(1) = pds(is)%ticker; nm2(2) = pds(ib)%ticker
do ii = 1, size(ord)
   g = ord(ii)
   row = mod(ii - 1, 4)
   if (row == 0) then
      nrows = min(4, size(ord) - ii + 1)
      call report_add_page(r, trim(name)//': Strategy vs Benchmark exposures and P&L '//period_str(d0, d1), nrows, 2)
   end if
   ud = union_dates(wd1, wd2)
   if (allocated(x)) deallocate (x)
   allocate (x(size(ud), 2))
   t1 = reindex_exact(wd1, sa(:, 1:1, g), ud); x(:, 1) = t1(:, 1)
   t1 = reindex_exact(wd2, ba(:, 1:1, g), ud); x(:, 2) = t1(:, 1)
   call report_canvas(r, row, row + 1, 0, 1, cc)
   call draw_series(cc, trim(gn(g))//' aggregated net exposures', ud, x, legend_stats_labels(nm2, x, &
      'AVG_MIN_MAX_LAST', '{:,.2%}'), '{:,.2%}', sh)
   call report_add_chart(r, cc, row, row + 1, 0, 1)
   ud = union_dates(pd1, pd2)
   deallocate (x)
   allocate (x(size(ud), 2))
   t1 = reindex_exact(pd1, sp(:, 1:1, g), ud); x(:, 1) = t1(:, 1)
   t1 = reindex_exact(pd2, bpn(:, 1:1, g), ud); x(:, 2) = t1(:, 1)
   call report_canvas(r, row, row + 1, 1, 2, cc)
   call draw_series(cc, trim(gn(g))//' cumulative P&L attribution', ud, x, legend_stats_labels(nm2, x, &
      'AVG_MIN_MAX_LAST', '{:,.2%}'), '{:,.2%}', sh)
   call report_add_chart(r, cc, row, row + 1, 1, 2)
end do
end subroutine exposures_pnl_pages

subroutine joint_history_page()
! add_joint_instrument_history_report: the risk-adjusted table and price history of the joint
! instrument universe
integer, parameter :: hcols(8) = [COL_START_DATE, COL_END_DATE, PS_PA_RETURN, PS_VOL, PS_SHARPE_RF0, PS_MAX_DD, &
   PS_MAX_DD_VOL, PS_SKEWNESS]
type(tseries) :: px
type(table_t) :: t
px = ts_locate(ts_new(pds(is)%dates, pds(is)%prices, inames), d0, d1)
call report_add_page(r, 'Instruments in Joint Universe', 1, 2)
t = ra_perf_table(px, perf_params(freq=trim(infer_freq(px%dates))), hcols, 'Asset', 'Risk-Adjusted Performance', &
   digits_to_show=1, short=cfg_short(config))
call report_add_table(r, t, 0, 1, 0, 1)
end subroutine joint_history_page

end subroutine generate_strategy_benchmark_factsheet

function name_order(names) result(ord)
! the permutation sorting names alphabetically (insertion sort)
character(len=*), intent(in) :: names(:)
integer, allocatable :: ord(:)
integer :: i, j, t
ord = [(i, i = 1, size(names))]
do i = 2, size(ord)
   t = ord(i)
   j = i - 1
   do while (j >= 1)
      if (names(ord(j)) <= names(t)) exit
      ord(j + 1) = ord(j)
      j = j - 1
   end do
   ord(j + 1) = t
end do
end function name_order

function tail_order(score, count) result(ord)
! qis _asset_display.tail_index: all positions when there are at most 2 count, else the count
! lowest and the count highest scores (ascending)
real(dp), intent(in) :: score(:)
integer, intent(in) :: count
integer, allocatable :: ord(:)
integer :: i, j, t
ord = [(i, i = 1, size(score))]
if (size(score) <= 2*count) return
do i = 2, size(ord)
   t = ord(i)
   j = i - 1
   do while (j >= 1)
      if (score(ord(j)) <= score(t)) exit
      ord(j + 1) = ord(j)
      j = j - 1
   end do
   ord(j + 1) = t
end do
ord = [ord(1:count), ord(size(ord) - count + 1:)]
end function tail_order

subroutine generate_strategy_benchmark_tre_factsheet(pds, benchmark_prices, file, ac_partition, &
   ac_names, params, regime_freq, start_date, end_date, strategy_idx, benchmark_idx, report, &
   ac_group_data, sub_ac_group_data, turnover_groups, lookthrough_matrix, lookthrough_groups, &
   covar_dates, covar, factor_loadings, factor_covar, residual_vars, factor_names, tre_max_clip, &
   add_benchmarks_to_navs, config, rate_dates, rates, perf_columns)
! weights_tracking_error_report_by_ac_subac: landscape pages keyed as the Python figure dict -
! navs with regime shading; the RA table with average turnover; strategy / benchmark weights by
! asset class (stacked, weekly input weights) and their boxplots by asset class and sub-asset
! class; without a covariance: the realised 36m EWMA tracking error and the annualised ex-post
! alpha (ex-post beta). With covar_dates / covar(n, n, t) (the covar_dict of
! MultiPortfolioData, e.g. estimate_rolling_ewma_covar; or the covariance of a RiskModel):
! ex-ante portfolio volatilities, risk contributions by asset class (stacked) and their
! boxplots, Brinson attribution tables (asset class, sub-asset class) with the cumulative active
! total / grouped allocation / grouped selection returns, the ex-ante tracking error (total and
! by asset class, tre_max_clip), ex-ante vs realised tracking error, ex-ante vs ex-post
! benchmark beta, ex-post alpha, joint and grouped turnover and the return densities; a complete
! factor block (factor_loadings(n, k, t), factor_covar(k, k, t), residual_vars(n, t)) adds the
! systematic / residual tracking-error decomposition and the strategy factor exposures.
! Groups: ac_group_data / sub_ac_group_data / turnover_groups labels per instrument (or the
! legacy ac_partition / ac_names), sorted as the categorical df_groups path.
type(portfolio_data_t), intent(in) :: pds(:)
type(tseries), intent(in) :: benchmark_prices
character(len=*), intent(in), optional :: file, regime_freq
real(dp), intent(in), optional :: ac_partition(:, :)
character(len=*), intent(in), optional :: ac_names(:)
type(perf_params_t), intent(in), optional :: params
integer, intent(in), optional :: start_date, end_date, strategy_idx, benchmark_idx
type(report_t), intent(out), optional :: report
character(len=*), intent(in), optional :: ac_group_data(:), sub_ac_group_data(:), turnover_groups(:), &
   lookthrough_groups(:), factor_names(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
integer, intent(in), optional :: covar_dates(:)
real(dp), intent(in), optional :: covar(:, :, :), factor_loadings(:, :, :), factor_covar(:, :, :), &
   residual_vars(:, :), tre_max_clip
logical, intent(in), optional :: add_benchmarks_to_navs
type(factsheet_config_t), intent(in), optional :: config
integer, intent(in), optional :: rate_dates(:), perf_columns(:)
real(dp), intent(in), optional :: rates(:)
type(report_t) :: r
type(perf_params_t) :: pp
type(tseries) :: bp, navs, nb
type(shading_t) :: sh
type(table_t) :: tbl, tfull
character(len=:), allocatable :: rfreq, rb, sname, bname
real(dp), allocatable :: part(:, :), spart(:, :), tpart(:, :), tre(:), beta(:), alpha(:), tv(:, :), &
   ws(:, :), wb(:, :)
character(len=64), allocatable :: groups(:), sgroups(:), tgroups(:), inames(:)
integer, allocatable :: sel(:), ted(:), bed(:), wd(:), cols(:), dummy(:)
integer :: d0, d1, is, ib, k, i, nt
logical :: add_b, has_covar
character(len=*), parameter :: lf = achar(10)
pp = perf_params(freq='W-WED')
if (present(config)) pp = factsheet_perf_params(config)
if (present(params)) pp = params
call set_rates(pp, rate_dates, rates)
call resolve_columns(config, perf_columns, perf_columns, cols, dummy)
rfreq = 'QE'; if (present(regime_freq)) rfreq = regime_freq
if (present(config) .and. .not. present(regime_freq)) rfreq = trim(config%freq_regime)
is = 1; if (present(strategy_idx)) is = strategy_idx
ib = 2; if (present(benchmark_idx)) ib = benchmark_idx
add_b = .true.; if (present(add_benchmarks_to_navs)) add_b = add_benchmarks_to_navs
has_covar = present(covar_dates) .and. present(covar)
sname = trim(pds(is)%ticker); bname = trim(pds(ib)%ticker)
bp = ts_new(pds(1)%dates, reindex_ffill(benchmark_prices%dates, benchmark_prices%x, pds(1)%dates), &
   benchmark_prices%names)
rb = trim(bp%names(1))
d0 = NAT_DATE; d1 = NAT_DATE
if (present(start_date)) d0 = start_date
if (present(end_date)) d1 = end_date
navs = ts_locate(navs_ts(pds, bp, add_b), d0, d1)
d0 = navs%dates(1); d1 = navs%dates(size(navs%dates))
nt = size(pds(1)%dates)
sel = pack([(i, i = 1, nt)], pds(1)%dates >= d0 .and. pds(1)%dates <= d1)
inames = asset_names(pds(1))
! asset-class, sub-asset-class and turnover partitions (default: one group per instrument)
if (present(ac_group_data) .or. present(lookthrough_matrix)) then
   call resolve_groups(ac_group_data, lookthrough_matrix, lookthrough_groups, part, groups)
else if (present(ac_partition)) then
   part = ac_partition
   allocate (groups(size(ac_names)))
   groups = ac_names
else
   call identity_partition(size(pds(1)%weights, 2), inames, part, groups)
end if
if (present(sub_ac_group_data)) then
   call resolve_groups(sub_ac_group_data, part=spart, gnames=sgroups)
else
   spart = part
   sgroups = groups
end if
if (present(turnover_groups)) then
   call resolve_groups(turnover_groups, part=tpart, gnames=tgroups)
else
   tpart = part
   tgroups = groups
end if
call report_new(r, sname//' vs '//bname//' tracking error report')
call regime_shading(bp%dates, bp%x(:, 1), rfreq, sh)
! navs (the Python title string stops after 'bear/normal/bull ')
call report_add_page(r, '', 1, 1, landscape=.true.)
call panel_prices(r, 0, 1, 0, 1, navs, pp, 'Cumulative performance with background colors using bear/'// &
   'normal/bull ', '{:,.1f}', sh)
! ra table with turnover: benchmark first
call report_add_page(r, '', 1, 1, landscape=.true.)
nb = ts_locate(navs_ts(pds, bp, .false., benchmark=rb), d0, d1)
tfull = ra_perf_benchmark_table(nb, rb, pp, cols, 'Asset', 'RA performance table for '// &
   trim(pp%freq_vol)//'-freq returns with beta to '//rb//': '//ts_period_str(nb))
call table_new(tbl, size(tfull%cells, 1), size(tfull%cells, 2) + 1, tfull%title, 8.0_dp)
tbl%header(1:size(tfull%header)) = tfull%header
! with the turnover column the table has more than ten columns: short_n headers
do k = 1, size(cols)
   tbl%header(k + 1) = perf_column_name(cols(k), size(cols) + 1 > 10)
end do
tbl%header(size(tbl%header)) = 'Turnover'
tbl%cells(:, 1:size(tfull%header)) = tfull%cells
tbl%col_colors(1) = tfull%col_colors(1)
tbl%row_colors = tfull%row_colors
! MultiPortfolioData.get_turnover(time_period).mean(): 12-period rolling 'ME'-freq turnover
if (present(start_date) .or. present(end_date)) then
   call mpd_turnover_costs(pds, .true., 12, 'ME', d0, d1, wd, tv)
else
   call mpd_turnover_costs(pds, .true., 12, 'ME', NAT_DATE, NAT_DATE, wd, tv)
end if
do k = 1, size(pds)
   do i = 1, size(tbl%cells, 1)
      if (trim(tbl%cells(i, 1)) == trim(pds(k)%ticker)) tbl%cells(i, size(tbl%header)) = &
         fmt_py(nanmean(tv(:, k)), '{:,.0%}')
   end do
end do
call report_add_table(r, tbl, 0, 1, 0, 1)
! weights by asset class: weekly input weights, (A) benchmark, (B) strategy; located only with
! a report time period
call weekly_group_weights(pds(ib), part, wd, wb)
call weekly_group_weights(pds(is), part, wd, ws)
call report_add_page(r, 'Time series of weights by asset classes', 1, 2, landscape=.true.)
call stack_pair(r, wd, wb, ws, groups, '(A) '//bname, '(B) '//sname, '{:.1%}')
! boxplots of weights: (A) by asset class, (B) by sub-asset class
call report_add_page(r, 'Boxplot of weights', 1, 2, landscape=.true.)
call boxplot_pair_panel(r, 0, wb, ws, groups, '(A) '//bname, '(B) '//sname, '(A) Weights by asset classes', &
   'Weights')
call weekly_group_weights(pds(ib), spart, wd, wb)
call weekly_group_weights(pds(is), spart, wd, ws)
call boxplot_pair_panel(r, 1, wb, ws, sgroups, '(A) '//bname, '(B) '//sname, &
   '(B) Weights by sub-asset classes', 'Weights')
! ex-post tracking error, beta and alpha of the strategy against the benchmark portfolio
block
   integer, allocatable :: rows(:)
   rows = pack([(i, i = 1, nt)], pds(1)%dates >= d0 .and. pds(1)%dates <= d1)
   call compute_ex_post_benchmark_series(pds(1)%dates(rows), pds(is)%nav(rows), pds(ib)%nav(rows), ted, tre, &
      bed, beta, alpha)
end block
if (.not. has_covar) then
   call ex_post_pages(r, ted, tre, bed, beta, alpha, sh)
   if (present(file)) call write_report(r, file)
   if (present(report)) report = r
   return
end if
call tre_covar_pages(r, pds, is, ib, covar_dates, covar, part, groups, spart, sgroups, tpart, tgroups, &
   d0, d1, sh, ted, tre, bed, beta, alpha, tre_max_clip, factor_loadings, factor_covar, residual_vars, &
   factor_names, ac_group_data, lookthrough_matrix, lookthrough_groups)
if (present(file)) call write_report(r, file)
if (present(report)) report = r
contains
subroutine weekly_group_weights(pd, p, dates, w)
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: p(:, :)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: w(:, :)
if (present(start_date) .or. present(end_date)) then
   call pd_get_weights_freq(pd, 'W-WED', dates, w, is_input_weights=.true., partition=p, &
      add_total=.false., start_date=d0, end_date=d1)
else
   call pd_get_weights_freq(pd, 'W-WED', dates, w, is_input_weights=.true., partition=p, add_total=.false.)
end if
end subroutine weekly_group_weights
end subroutine generate_strategy_benchmark_tre_factsheet

subroutine identity_partition(n, names, part, groups)
integer, intent(in) :: n
character(len=*), intent(in) :: names(:)
real(dp), allocatable, intent(out) :: part(:, :)
character(len=64), allocatable, intent(out) :: groups(:)
integer :: k
allocate (part(n, n), groups(n))
part = 0.0_dp
do k = 1, n
   part(k, k) = 1.0_dp
   groups(k) = names(k)
end do
end subroutine identity_partition

subroutine stack_pair(r, dates, xa, xb, groups, ta, tb, vfmt)
! plot_exposures_strategy_vs_benchmark_stack: (A) benchmark and (B) strategy stacked bars with
! AVG_NONNAN_LAST legends above the axes (one column)
type(report_t), intent(inout) :: r
integer, intent(in) :: dates(:)
real(dp), intent(in) :: xa(:, :), xb(:, :)
character(len=*), intent(in) :: groups(:), ta, tb, vfmt
type(canvas_t) :: c
character(len=256), allocatable :: labels(:)
labels = legend_stats_labels(groups, xa, 'AVG_NONNAN_LAST', vfmt)
call report_canvas(r, 0, 1, 0, 1, c)
call chart_stack_ts(c, dates, xa, groups, labels, ta, vfmt, FS + 2.0_dp, legend_loc='upper center', &
   legend_ncols=1, legend_framealpha=0.9_dp, legend_bbox=[0.5_dp, 1.01_dp])
call report_add_chart(r, c, 0, 1, 0, 1)
labels = legend_stats_labels(groups, xb, 'AVG_NONNAN_LAST', vfmt)
call report_canvas(r, 0, 1, 1, 2, c)
call chart_stack_ts(c, dates, xb, groups, labels, tb, vfmt, FS + 2.0_dp, legend_loc='upper center', &
   legend_ncols=1, legend_framealpha=0.9_dp, legend_bbox=[0.5_dp, 1.01_dp])
call report_add_chart(r, c, 0, 1, 1, 2)
end subroutine stack_pair

subroutine boxplot_pair_panel(r, col, xa, xb, groups, ha, hb, title, ylabel)
! plot_exposures_strategy_vs_benchmark_boxplot: groups on x, the benchmark (A) and strategy (B)
! as hues
type(report_t), intent(inout) :: r
integer, intent(in) :: col
real(dp), intent(in) :: xa(:, :), xb(:, :)
character(len=*), intent(in) :: groups(:), ha, hb, title, ylabel
type(canvas_t) :: c
real(dp), allocatable :: vals(:, :)
integer, allocatable :: gid(:)
character(len=64) :: hues(2)
integer :: m, g, ng
hues(1) = ha
hues(2) = hb
m = size(xa, 1)
ng = size(groups)
allocate (vals(m*ng, 2), gid(m*ng))
do g = 1, ng
   vals((g - 1)*m + 1:g*m, 1) = xa(:, g)
   vals((g - 1)*m + 1:g*m, 2) = xb(:, g)
   gid((g - 1)*m + 1:g*m) = g
end do
call report_canvas(r, 0, 1, col, col + 1, c)
call chart_boxplot(c, vals, gid, groups, hues, title, '{:.1%}', FS + 2.0_dp, ylabel)
call report_add_chart(r, c, 0, 1, col, col + 1)
end subroutine boxplot_pair_panel

subroutine ex_post_pages(r, ted, tre, bed, beta, alpha, sh, ex_ante_dates, ex_ante_tre, ex_ante_beta_dates, &
   ex_ante_beta)
! _add_ex_post_benchmark_panels: tre_ex_ante_vs_ex_post, benchmark_beta_time_series (with an
! ex-ante beta), ex_post_alpha_time_series
type(report_t), intent(inout) :: r
integer, intent(in) :: ted(:), bed(:)
real(dp), intent(in) :: tre(:), beta(:), alpha(:)
type(shading_t), intent(in) :: sh
integer, intent(in), optional :: ex_ante_dates(:), ex_ante_beta_dates(:)
real(dp), intent(in), optional :: ex_ante_tre(:), ex_ante_beta(:)
type(canvas_t) :: c
integer, allocatable :: ud(:)
real(dp), allocatable :: x(:, :), t1(:, :)
character(len=64) :: names(2)
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_canvas(r, 0, 1, 0, 1, c)
if (present(ex_ante_tre)) then
   ud = union_dates(ex_ante_dates, ted)
   allocate (x(size(ud), 2))
   t1 = reindex_exact(ex_ante_dates, reshape(ex_ante_tre, [size(ex_ante_tre), 1]), ud)
   x(:, 1) = t1(:, 1)
   t1 = reindex_exact(ted, reshape(tre, [size(tre), 1]), ud)
   x(:, 2) = t1(:, 1)
   names(1) = 'Ex-ante TRE'
   names(2) = 'Realised TRE (EWMA 36m)'
   call draw_series(c, 'Ex-ante vs realised tracking error', ud, x, legend_stats_labels(names, x, &
      'AVG_LAST', '{:.2%}'), '{:.2%}', sh, y_min=0.0_dp)
else
   names(1) = 'Realised TRE (EWMA 36m)'
   call draw_series(c, 'Ex-ante vs realised tracking error', ted, reshape(tre, [size(tre), 1]), &
      legend_stats_labels(names(1:1), reshape(tre, [size(tre), 1]), 'AVG_LAST', '{:.2%}'), '{:.2%}', sh, &
      y_min=0.0_dp)
end if
call report_add_chart(r, c, 0, 1, 0, 1)
if (present(ex_ante_beta)) then
   call report_add_page(r, '', 1, 1, landscape=.true.)
   ud = union_dates(ex_ante_beta_dates, bed)
   if (allocated(x)) deallocate (x)
   allocate (x(size(ud), 2))
   t1 = reindex_exact(ex_ante_beta_dates, reshape(ex_ante_beta, [size(ex_ante_beta), 1]), ud)
   x(:, 1) = t1(:, 1)
   t1 = reindex_exact(bed, reshape(beta, [size(beta), 1]), ud)
   x(:, 2) = t1(:, 1)
   names(1) = 'Ex-ante beta'
   names(2) = 'Ex-post beta (EWMA 36m)'
   call report_canvas(r, 0, 1, 0, 1, c)
   call draw_series(c, 'Ex-ante vs ex-post benchmark beta', ud, x, legend_stats_labels(names, x, 'AVG_LAST', &
      '{:,.2f}'), '{:,.2f}', sh)
   call report_add_chart(r, c, 0, 1, 0, 1)
end if
call report_add_page(r, '', 1, 1, landscape=.true.)
names(1) = 'Ex-post alpha (EWMA 36m, annualised)'
call report_canvas(r, 0, 1, 0, 1, c)
call draw_series(c, 'Annualised ex-post alpha (EWMA 36m)', bed, reshape(alpha, [size(alpha), 1]), &
   legend_stats_labels(names(1:1), reshape(alpha, [size(alpha), 1]), 'AVG_LAST', '{:.2%}'), '{:.2%}', sh)
call report_add_chart(r, c, 0, 1, 0, 1)
end subroutine ex_post_pages

function union_dates(a, b) result(u)
integer, intent(in) :: a(:), b(:)
integer, allocatable :: u(:)
integer :: i, j, n
allocate (u(size(a) + size(b)))
i = 1; j = 1; n = 0
do while (i <= size(a) .or. j <= size(b))
   n = n + 1
   if (j > size(b)) then
      u(n) = a(i); i = i + 1
   else if (i > size(a)) then
      u(n) = b(j); j = j + 1
   else if (a(i) < b(j)) then
      u(n) = a(i); i = i + 1
   else if (b(j) < a(i)) then
      u(n) = b(j); j = j + 1
   else
      u(n) = a(i); i = i + 1; j = j + 1
   end if
end do
u = u(1:n)
end function union_dates
subroutine tre_covar_pages(r, pds, is, ib, covar_dates, covar, part, groups, spart, sgroups, tpart, tgroups, &
   d0, d1, sh, ted, tre, bed, beta, alpha, tre_max_clip, factor_loadings, factor_covar, residual_vars, &
   factor_names, ac_group_data, lookthrough_matrix, lookthrough_groups)
! the covariance pages of weights_tracking_error_report_by_ac_subac (see
! generate_strategy_benchmark_tre_factsheet)
type(report_t), intent(inout) :: r
type(portfolio_data_t), intent(in) :: pds(:)
integer, intent(in) :: is, ib, covar_dates(:), d0, d1, ted(:), bed(:)
real(dp), intent(in) :: covar(:, :, :), part(:, :), spart(:, :), tpart(:, :), tre(:), beta(:), alpha(:)
character(len=*), intent(in) :: groups(:), sgroups(:), tgroups(:)
type(shading_t), intent(in) :: sh
real(dp), intent(in), optional :: tre_max_clip, factor_loadings(:, :, :), factor_covar(:, :, :), &
   residual_vars(:, :)
character(len=*), intent(in), optional :: factor_names(:), ac_group_data(:), lookthrough_groups(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
type(canvas_t) :: c
integer, allocatable :: vd(:), vd2(:), rd(:), rd2(:), sw_dates(:), bw_dates(:), bdates(:), tdates(:), rows(:)
real(dp), allocatable :: v1(:), v2(:), x(:, :), rcs(:, :), rcb(:, :), sw(:, :), bw(:, :), te(:), teg(:, :), bbeta(:), &
   t1(:, :)
character(len=64), allocatable :: names(:), te_names(:)
character(len=group_name_len), allocatable :: tn(:)
character(len=:), allocatable :: sname, bname
integer :: i, k
sname = trim(pds(is)%ticker); bname = trim(pds(ib)%ticker)
! ---- ex-ante portfolio volatility (covariance dates, input weights as of each date)
call pd_compute_ex_anti_portfolio_vol_implied_by_covar_ext(pds(is), covar_dates, covar, vd, v1)
call pd_compute_ex_anti_portfolio_vol_implied_by_covar_ext(pds(ib), covar_dates, covar, vd2, v2)
rd = union_dates(vd, vd2)
allocate (x(size(rd), 2), names(2))
t1 = reindex_exact(vd, reshape(v1, [size(v1), 1]), rd)
x(:, 1) = t1(:, 1)
t1 = reindex_exact(vd2, reshape(v2, [size(v2), 1]), rd)
x(:, 2) = t1(:, 1)
vd = rd
names(1) = sname; names(2) = bname
call report_add_page(r, 'Ex-anti portfolio volatility', 1, 1, landscape=.true.)
call report_canvas(r, 0, 1, 0, 1, c)
call draw_series(c, '', vd, x, legend_stats_labels(names, x, 'AVG_LAST', '{:.2%}'), '{:.2%}', sh)
call report_add_chart(r, c, 0, 1, 0, 1)
! ---- risk contributions (QE, normalised) by asset class: stacks and boxplots
call pd_compute_risk_contributions_implied_by_covar_ext(pds(is), covar_dates, covar, rd, rcs, freq='QE', &
   partition=part, normalise=.true., start_date=d0, end_date=d1)
call pd_compute_risk_contributions_implied_by_covar_ext(pds(ib), covar_dates, covar, rd2, rcb, freq='QE', &
   partition=part, normalise=.true., start_date=d0, end_date=d1)
call report_add_page(r, 'Time Series of risk contributions by asset classes', 1, 2, landscape=.true.)
call stack_pair2(r, rd2, rcb, rd, rcs, groups, '(A) '//bname, '(B) '//sname, '{:.1%}')
call report_add_page(r, 'Boxplot of risk contributions', 1, 2, landscape=.true.)
call boxplot_pair_panel(r, 0, rcb, rcs, groups, '(A) '//bname, '(B) '//sname, &
   '(A) Risk contributions by asset classes', 'Risk contributions')
call pd_compute_risk_contributions_implied_by_covar_ext(pds(is), covar_dates, covar, rd, rcs, freq='QE', &
   partition=spart, normalise=.true., start_date=d0, end_date=d1)
call pd_compute_risk_contributions_implied_by_covar_ext(pds(ib), covar_dates, covar, rd2, rcb, freq='QE', &
   partition=spart, normalise=.true., start_date=d0, end_date=d1)
call boxplot_pair_panel(r, 1, rcb, rcs, sgroups, '(A) '//bname, '(B) '//sname, &
   '(B) Risk contributions by sub-asset classes', 'Risk contributions')
! ---- Brinson attribution by asset class and sub-asset class
call brinson_tre_pages(r, pds(is), pds(ib), part, groups, spart, sgroups, d0, d1, sh)
! ---- ex-ante tracking error: total and by asset class (dated input weights)
call input_weights_of(pds(is), sw_dates, sw)
call input_weights_of(pds(ib), bw_dates, bw)
te = mpd_compute_tracking_error_implied_by_covar(covar_dates, covar, sw_dates, sw, bw_dates, bw)
rows = pack([(i, i = 1, size(covar_dates))], covar_dates >= d0 .and. covar_dates <= d1)
tdates = covar_dates(rows)
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_canvas(r, 0, 1, 0, 1, c)
names(1) = 'Tracking error'
call draw_series(c, 'Tracking Error', tdates, reshape(te(rows), [size(rows), 1]), &
   legend_stats_labels(names(1:1), reshape(te(rows), [size(rows), 1]), 'AVG_NONNAN_LAST', '{:.2%}'), &
   '{:.2%}', sh, y_min=0.0_dp)
call report_add_chart(r, c, 0, 1, 0, 1)
if (present(ac_group_data) .or. present(lookthrough_matrix)) then
   block
      character(len=64), allocatable :: labels_ac(:)
      if (present(ac_group_data)) then
         labels_ac = ac_group_data
      else
         labels_ac = group_labels_of(part, groups)
      end if
      call mpd_compute_tracking_error_implied_by_covar_grouped(covar_dates, covar, sw_dates, sw, bw_dates, bw, &
         labels_ac, teg, tn, group_order=sorted_labels(labels_ac), lookthrough_matrix=lookthrough_matrix, &
         lookthrough_groups=lookthrough_groups)
   end block
else
   call mpd_compute_tracking_error_implied_by_covar_grouped(covar_dates, covar, sw_dates, sw, bw_dates, bw, &
      group_labels_of(part, groups), teg, tn, group_order=groups)
end if
allocate (te_names(size(tn)))
do k = 1, size(tn)
   te_names(k) = tn(k)
end do
if (present(tre_max_clip)) then
   do k = 1, size(te_names)
      if (trim(te_names(k)) /= 'Total') where (teg(:, k) > tre_max_clip) teg(:, k) = tre_max_clip
   end do
end if
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_canvas(r, 0, 1, 0, 1, c)
call draw_series(c, 'Asset Class Tracking Error', tdates, teg(rows, :), legend_stats_labels(te_names, teg(rows, :), &
   'AVG_NONNAN_LAST', '{:.2%}'), '{:.2%}', sh, y_min=0.0_dp)
call report_add_chart(r, c, 0, 1, 0, 1)
! ---- ex-ante vs realised tracking error, ex-ante vs ex-post beta, ex-post alpha
bbeta = compute_ex_ante_benchmark_beta(covar_dates, covar, bw_dates, bw, sw_dates, sw, d0, d1, bdates)
call ex_post_pages(r, ted, tre, bed, beta, alpha, sh, tdates, teg(rows, 1), bdates, bbeta)
! ---- turnover of both portfolios and the strategy turnover by turnover group
call mpd_turnover_costs(pds([is, ib]), .true., 260, 'B', d0, d1, vd, x)
names(1) = sname; names(2) = bname
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_canvas(r, 0, 1, 0, 1, c)
call draw_series(c, '260-period rolling B-freq Two-sided Turnover', vd, x, legend_stats_labels(names, x, &
   'AVG_NONNAN_LAST', '{:.0%}'), '{:.0%}', sh, y_min=0.0_dp)
call report_add_chart(r, c, 0, 1, 0, 1)
call pd_turnover_freq(pds(is), 260, 'B', vd, x, add_total=.false., partition=tpart)
call locate_rows_inplace(vd, x, d0, d1)
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_canvas(r, 0, 1, 0, 1, c)
call draw_series(c, '260-period rolling B-freq Two-sided Turnover', vd, x, legend_stats_labels(tgroups, x, &
   'AVG_NONNAN_LAST', '{:.1%}'), '{:.1%}', sh)
call report_add_chart(r, c, 0, 1, 0, 1)
! ---- densities of the monthly / quarterly / annual returns of the portfolios
call returns_pdfs_page(r, pds, d0, d1)
! ---- tracking-error decomposition and factor exposures of a complete factor block
if (present(factor_loadings) .and. present(factor_covar) .and. present(residual_vars)) then
   call factor_block_pages(r, covar_dates, covar, factor_loadings, factor_covar, residual_vars, factor_names, &
      sw_dates, sw, bw_dates, bw, sname, d0, d1)
end if
end subroutine tre_covar_pages


subroutine input_weights_of(pd, dates, w)
! get_weights(freq=None, is_input_weights=True): the dated input weights, else the realised
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: w(:, :)
if (pd%has_dated_input_weights) then
   dates = pd%input_weight_dates
   w = pd%input_weights
else
   dates = pd%dates
   w = pd%weights
end if
end subroutine input_weights_of

function group_labels_of(part, groups) result(labels)
! the label of each instrument of a categorical partition (its largest group)
real(dp), intent(in) :: part(:, :)
character(len=*), intent(in) :: groups(:)
character(len=64), allocatable :: labels(:)
integer :: i
allocate (labels(size(part, 1)))
do i = 1, size(part, 1)
   labels(i) = groups(maxloc(part(i, :), dim=1))
end do
end function group_labels_of

subroutine stack_pair2(r, da, xa, db, xb, groups, ta, tb, vfmt)
! plot_exposures_strategy_vs_benchmark_stack with separate date grids for (A) and (B)
type(report_t), intent(inout) :: r
integer, intent(in) :: da(:), db(:)
real(dp), intent(in) :: xa(:, :), xb(:, :)
character(len=*), intent(in) :: groups(:), ta, tb, vfmt
type(canvas_t) :: c
character(len=256), allocatable :: labels(:)
labels = legend_stats_labels(groups, xa, 'AVG_NONNAN_LAST', vfmt)
call report_canvas(r, 0, 1, 0, 1, c)
call chart_stack_ts(c, da, xa, groups, labels, ta, vfmt, FS + 2.0_dp, legend_loc='upper center', &
   legend_ncols=1, legend_framealpha=0.9_dp, legend_bbox=[0.5_dp, 1.01_dp])
call report_add_chart(r, c, 0, 1, 0, 1)
labels = legend_stats_labels(groups, xb, 'AVG_NONNAN_LAST', vfmt)
call report_canvas(r, 0, 1, 1, 2, c)
call chart_stack_ts(c, db, xb, groups, labels, tb, vfmt, FS + 2.0_dp, legend_loc='upper center', &
   legend_ncols=1, legend_framealpha=0.9_dp, legend_bbox=[0.5_dp, 1.01_dp])
call report_add_chart(r, c, 0, 1, 1, 2)
end subroutine stack_pair2

subroutine returns_pdfs_page(r, pds, d0, d1)
! the returns_pdfs figure: kernel densities (seaborn kdeplot: Gaussian kernel, Scott bandwidth,
! cut 3) of the ME / QE / YE returns of the portfolios with a dashed line at each peak
type(report_t), intent(inout) :: r
type(portfolio_data_t), intent(in) :: pds(:)
integer, intent(in) :: d0, d1
character(len=2), parameter :: freqs(3) = ['ME', 'QE', 'YE']
character(len=24), parameter :: titles(3) = [character(len=24) :: '(A) Monthly Returns', &
   '(B) Quarterly Returns', '(C) Annual Returns']
type(tseries) :: rt
type(canvas_t) :: c
character(len=64), allocatable :: names(:)
integer :: k, j
allocate (names(size(pds)))
do j = 1, size(pds)
   names(j) = pds(j)%ticker
end do
call report_add_page(r, '', 1, 3, landscape=.true.)
do k = 1, 3
   rt = to_returns(ts_locate(navs_ts(pds, ts_new(pds(1)%dates, reshape(pds(1)%nav, [size(pds(1)%nav), 1]), &
      [pds(1)%ticker]), .false.), d0, d1), return_type=RT_RELATIVE, freq=freqs(k), drop_first=.true.)
   call report_canvas(r, 0, 1, k - 1, k, c)
   if (size(rt%dates) > 3) then
      call chart_kde(c, rt%x, names, trim(titles(k)), '{:.0%}', FS + 2.0_dp)
   else
      call chart_message(c, trim(titles(k)), 'too few returns', FS + 2.0_dp)
   end if
   call report_add_chart(r, c, 0, 1, k - 1, k)
end do
end subroutine returns_pdfs_page

subroutine chart_kde(c, x, names, title, xfmt, fs)
! qis plot_histogram(pdf_type=KDE, add_bar_at_peak=True): one Gaussian kernel density per column
! (seaborn defaults: Scott's bandwidth n^-1/5 * std(ddof=1), 200 grid points over min - 3 bw ..
! max + 3 bw) with the dashed vertical line at each peak; legend = the column names
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: names(:), title, xfmt
real(dp), intent(in) :: fs
integer, parameter :: ng = 200
real(dp), allocatable :: v(:), gx(:, :), gy(:, :)
real(dp) :: bw, sd, mu, xmin, xmax, ymax, ytop, x0, x1, y0, y1
real(dp), allocatable :: ticks(:)
character(len=7), allocatable :: cols(:)
integer :: j, i, n, ip
real(dp), parameter :: pi = 3.141592653589793_dp
allocate (gx(ng, size(x, 2)), gy(ng, size(x, 2)), cols(size(x, 2)))
xmin = huge(1.0_dp); xmax = -huge(1.0_dp); ymax = 0.0_dp
do j = 1, size(x, 2)
   cols(j) = palette_color(j)
   v = pack(x(:, j), is_finite(x(:, j)))
   n = size(v)
   gy(:, j) = nan()
   if (n < 2) cycle
   mu = sum(v)/n
   sd = sqrt(sum((v - mu)**2)/(n - 1))
   bw = sd*real(n, dp)**(-0.2_dp)
   if (bw <= 0.0_dp) cycle
   do i = 1, ng
      gx(i, j) = minval(v) - 3.0_dp*bw + (maxval(v) - minval(v) + 6.0_dp*bw)*(i - 1)/real(ng - 1, dp)
      gy(i, j) = sum(exp(-0.5_dp*((gx(i, j) - v)/bw)**2))/(n*bw*sqrt(2.0_dp*pi))
   end do
   xmin = min(xmin, gx(1, j)); xmax = max(xmax, gx(ng, j)); ymax = max(ymax, maxval(gy(:, j)))
end do
call chart_title(c, title, fs, ytop)
if (xmax <= xmin .or. ymax <= 0.0_dp) then
   call cv_text(c, 0.5_dp*c%w, 0.5_dp*c%h, 'no data', fs, 'middle')
   return
end if
x0 = 6.0_dp; x1 = c%w - 4.0_dp; y0 = ytop + 2.0_dp; y1 = c%h - fs - 6.0_dp
call cv_rect(c, x0, y0, x1 - x0, y1 - y0, stroke='#999999', width=0.3_dp)
do j = 1, size(x, 2)
   if (all(is_nan(gy(:, j)))) cycle
   call cv_polyline(c, x0 + (gx(:, j) - xmin)/(xmax - xmin)*(x1 - x0), y1 - gy(:, j)/(1.05_dp*ymax)*(y1 - y0), &
      cols(j), 1.0_dp)
   ip = maxloc(gy(:, j), dim=1)
   call cv_line(c, x0 + (gx(ip, j) - xmin)/(xmax - xmin)*(x1 - x0), y1, x0 + (gx(ip, j) - xmin)/(xmax - xmin)* &
      (x1 - x0), y1 - gy(ip, j)/(1.05_dp*ymax)*(y1 - y0), cols(j), 0.8_dp, .true.)
end do
call nice_ticks_local(xmin, xmax, ticks)
do i = 1, size(ticks)
   if (ticks(i) < xmin .or. ticks(i) > xmax) cycle
   call cv_text(c, x0 + (ticks(i) - xmin)/(xmax - xmin)*(x1 - x0), c%h - 3.0_dp, fmt_py(ticks(i), xfmt), &
      fs - 1.0_dp, 'middle')
end do
call cv_text(c, 0.5_dp*(x0 + x1), c%h - 3.0_dp + 0.0_dp*fs, '', fs - 1.0_dp, 'middle')
call kde_legend(c, names, cols, x0 + 3.0_dp, y0 + 3.0_dp, fs - 0.5_dp)
end subroutine chart_kde

subroutine nice_ticks_local(lo, hi, ticks)
! about five round ticks over [lo, hi]
real(dp), intent(in) :: lo, hi
real(dp), allocatable, intent(out) :: ticks(:)
real(dp) :: step, mag, f, t0
integer :: n, i
step = (hi - lo)/5.0_dp
mag = 10.0_dp**floor(log10(step))
f = step/mag
if (f < 1.5_dp) then
   step = mag
else if (f < 3.0_dp) then
   step = 2.0_dp*mag
else if (f < 7.0_dp) then
   step = 5.0_dp*mag
else
   step = 10.0_dp*mag
end if
t0 = ceiling(lo/step)*step
n = max(1, floor((hi - t0)/step) + 1)
allocate (ticks(n))
do i = 1, n
   ticks(i) = t0 + (i - 1)*step
end do
end subroutine nice_ticks_local

subroutine kde_legend(c, names, cols, x, y, fs)
! a framed legend of coloured line keys in the upper left corner; records c%legend
type(canvas_t), intent(inout) :: c
character(len=*), intent(in) :: names(:), cols(:)
real(dp), intent(in) :: x, y, fs
real(dp) :: w
integer :: k
w = 0.0_dp
do k = 1, size(names)
   w = max(w, text_width(trim(names(k)), fs))
end do
call cv_rect(c, x, y, w + 18.0_dp, size(names)*fs*1.3_dp + 3.0_dp, '#ffffff', '#cccccc', 0.4_dp, alpha=0.75_dp)
if (allocated(c%legend)) deallocate (c%legend)
allocate (c%legend(size(names)))
do k = 1, size(names)
   call cv_line(c, x + 2.0_dp, y + (k - 0.5_dp)*fs*1.3_dp + 1.5_dp, x + 12.0_dp, y + (k - 0.5_dp)*fs*1.3_dp + 1.5_dp, &
      cols(k), 1.2_dp)
   call cv_text(c, x + 14.0_dp, y + k*fs*1.3_dp, trim(names(k)), fs)
   c%legend(k) = names(k)
end do
end subroutine kde_legend

subroutine factor_block_pages(r, covar_dates, covar, factor_loadings, factor_covar, residual_vars, factor_names, &
   sw_dates, sw, bw_dates, bw, sname, d0, d1)
! RiskModel.compute_tre_decomposition_history and compute_exposures_history of the strategy
type(report_t), intent(inout) :: r
integer, intent(in) :: covar_dates(:), sw_dates(:), bw_dates(:), d0, d1
real(dp), intent(in) :: covar(:, :, :), factor_loadings(:, :, :), factor_covar(:, :, :), residual_vars(:, :), &
   sw(:, :), bw(:, :)
character(len=*), intent(in), optional :: factor_names(:)
character(len=*), intent(in) :: sname
type(risk_model_t) :: rm
type(canvas_t) :: c
real(dp), allocatable :: dec(:, :), expo(:, :)
character(len=64), allocatable :: fnames(:), dnames(:)
integer :: k
rm = risk_model_new(covar_dates, covar, factor_loadings, factor_covar, residual_vars)
dec = compute_tre_decomposition_history(rm, bw, sw, bw_dates, sw_dates)
allocate (dnames(size(dec, 2)))
dnames(1) = 'tracking_error'
if (size(dnames) >= 2) dnames(2) = 'factor_te'
if (size(dnames) >= 3) dnames(3) = 'residual_te'
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_canvas(r, 0, 1, 0, 1, c)
call draw_series(c, 'Tracking Error Decomposition', covar_dates, dec, legend_stats_labels(dnames, dec, 'AVG_LAST', &
   '{:.2%}'), '{:.2%}')
call report_add_chart(r, c, 0, 1, 0, 1)
expo = compute_exposures_history(rm, sw, sw_dates)
allocate (fnames(size(expo, 2)))
do k = 1, size(fnames)
   fnames(k) = 'Factor '//fmt_int(k)
end do
if (present(factor_names)) then
   do k = 1, min(size(fnames), size(factor_names))
      fnames(k) = factor_names(k)
   end do
end if
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_canvas(r, 0, 1, 0, 1, c)
call draw_series(c, sname//' Factor Exposures', covar_dates, expo, legend_stats_labels(fnames, expo, 'AVG_LAST', &
   '{:,.2f}'), '{:,.2f}')
call report_add_chart(r, c, 0, 1, 0, 1)
end subroutine factor_block_pages

subroutine brinson_tre_pages(r, strategy, benchmark, part, groups, spart, sgroups, d0, d1, sh)
! the Brinson pages of the tracking-error report: compute_brinson_attribution by asset class
! (freq None, interaction folded into selection, 'Total Sum'): the totals table, the cumulative
! active total ('Allocation Total', 'Selection Total'), grouped allocation and grouped selection
! returns; then the totals table by sub-asset class
type(report_t), intent(inout) :: r
type(portfolio_data_t), intent(in) :: strategy, benchmark
real(dp), intent(in) :: part(:, :), spart(:, :)
character(len=*), intent(in) :: groups(:), sgroups(:)
integer, intent(in) :: d0, d1
type(shading_t), intent(in) :: sh
type(brinson_t) :: res
integer, allocatable :: dates(:)
call prd_compute_brinson_attribution(strategy, benchmark, part, groups, res, dates, start_date=d0, end_date=d1)
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_add_table(r, brinson_table(res, trim(strategy%ticker), trim(benchmark%ticker)), 0, 1, 0, 1)
call brinson_series_page(r, res, dates, groups, 1, 'Active total return', sh)
call brinson_series_page(r, res, dates, groups, 2, 'Grouped allocation return', sh)
call brinson_series_page(r, res, dates, groups, 3, 'Grouped selection return', sh)
call prd_compute_brinson_attribution(strategy, benchmark, spart, sgroups, res, dates, start_date=d0, end_date=d1)
call report_add_page(r, '', 1, 1, landscape=.true.)
call report_add_table(r, brinson_table(res, trim(strategy%ticker), trim(benchmark%ticker)), 0, 1, 0, 1)
end subroutine brinson_tre_pages

function brinson_table(res, sname, bname, vfmt) result(tbl)
! plot_brinson_totals_table: rows = groups and 'Total Sum', columns as
! prd_brinson_totals_columns, values '{:.0%}' (var_format)
type(brinson_t), intent(in) :: res
character(len=*), intent(in) :: sname, bname
character(len=*), intent(in), optional :: vfmt
type(table_t) :: tbl
character(len=prd_name_len), allocatable :: cols(:)
character(len=:), allocatable :: f
integer :: i, j, ng
f = '{:.0%}'; if (present(vfmt)) f = vfmt
call prd_brinson_totals_columns(sname, bname, cols, is_exclude_interaction_term=size(res%totals, 2) == 7)
ng = size(res%totals, 1)
call table_new(tbl, ng, size(cols) + 1, fontsize=7.0_dp)
tbl%header(1) = ' '
do j = 1, size(cols)
   tbl%header(j + 1) = cols(j)
end do
do i = 1, ng
   if (i < ng) then
      tbl%cells(i, 1) = res%group_names(i)
   else
      tbl%cells(i, 1) = 'Total Sum'
   end if
   do j = 1, size(cols)
      tbl%cells(i, j + 1) = fmt_cell(res%totals(i, j), f)
   end do
end do
tbl%line_after(max(1, ng - 1)) = .true.
end function brinson_table

subroutine brinson_series_page(r, res, dates, groups, kind, title, sh, r0, r1, c0, c1, new_page)
! cumulative Brinson effects (LegendStats.LAST, '{:.0%}'): kind 1 = active total (allocation /
! selection totals), 2 = grouped allocation, 3 = grouped selection (groups and 'Total Sum')
type(report_t), intent(inout) :: r
type(brinson_t), intent(in) :: res
integer, intent(in) :: dates(:), kind
character(len=*), intent(in) :: groups(:), title
type(shading_t), intent(in) :: sh
integer, intent(in), optional :: r0, r1, c0, c1
logical, intent(in), optional :: new_page
type(canvas_t) :: c
real(dp), allocatable :: x(:, :)
character(len=64), allocatable :: names(:)
integer :: j, ng
logical :: np
ng = size(groups)
select case (kind)
case (1)
   x = res%active_total(:, 1:2)
   allocate (names(2))
   names(1) = 'Allocation Total'; names(2) = 'Selection Total'
case (2)
   x = res%allocation
case default
   x = res%selection
end select
if (kind /= 1) then
   allocate (names(ng + 1))
   names(1:ng) = groups
   names(ng + 1) = 'Total Sum'
end if
do j = 1, size(x, 2)
   call nancumsum(x(:, j))
end do
np = .true.; if (present(new_page)) np = new_page
if (present(r0)) then
   call report_canvas(r, r0, r1, c0, c1, c)
   call draw_series(c, title, dates, x, legend_stats_labels(names, x, 'LAST', '{:.0%}'), '{:.0%}', sh)
   call report_add_chart(r, c, r0, r1, c0, c1)
else
   if (np) call report_add_page(r, '', 1, 1, landscape=.true.)
   call report_canvas(r, 0, 1, 0, 1, c)
   call draw_series(c, title, dates, x, legend_stats_labels(names, x, 'LAST', '{:.0%}'), '{:.0%}', sh)
   call report_add_chart(r, c, 0, 1, 0, 1)
end if
end subroutine brinson_series_page

subroutine generate_multi_portfolio_factsheet_pybloqs(pds, benchmark_prices, file, params, &
   regime_freq, backtest_name, heatmap_freq, start_date, end_date, recent_start_date, report, &
   param_name, rate_dates, rates)
! generate_multi_portfolio_factsheet_with_pybloqs: a VStack of titled blocks for many strategies -
! RA performance tables for the full and the recent period (beta to the first benchmark, the
! benchmark row dropped, heatmap colours on P.a. return / Sharpe / alpha / beta and max DD /
! skewness), performance bars (Ex Sharpe, Max DD, Beta), regime Sharpe bars per benchmark, the
! annual returns table and, with param_name (Python default 'gamma'; tickers named
! '<group> <param_name>=<value>', a 'base' row is dropped), the parameter-sensitivity scatters
! of Ex Sharpe and Max DD against the parameter by group with the full-sample and per-group
! quadratic fits. rate_dates / rates are the rates_data of PerfParams.
type(portfolio_data_t), intent(in) :: pds(:)
type(tseries), intent(in) :: benchmark_prices
character(len=*), intent(in), optional :: file, regime_freq, backtest_name, heatmap_freq, &
   recent_start_date, param_name
type(perf_params_t), intent(in), optional :: params
integer, intent(in), optional :: start_date, end_date, rate_dates(:)
real(dp), intent(in), optional :: rates(:)
type(report_t), intent(out), optional :: report
type(report_t) :: r
type(perf_params_t) :: pp
type(tseries) :: bp, nb, nbl
type(table_t) :: tbl
type(canvas_t) :: c
type(perf_table_t) :: t
character(len=:), allocatable :: rfreq, hfreq, name, rb
real(dp) :: x, y, w, h
integer :: d0, d1, d_recent, k, s, rowsn
integer, parameter :: stats3(3) = [PS_SHARPE_EXCESS, PS_MAX_DD, PS_BETA]
pp = perf_params(freq='W-WED')
if (present(params)) pp = params
call set_rates(pp, rate_dates, rates)
rfreq = 'QE'; if (present(regime_freq)) rfreq = regime_freq
hfreq = 'YE'; if (present(heatmap_freq)) hfreq = heatmap_freq
name = 'Multi-portfolio report'
if (present(backtest_name)) name = backtest_name
bp = ts_new(pds(1)%dates, reindex_ffill(benchmark_prices%dates, benchmark_prices%x, pds(1)%dates), &
   benchmark_prices%names)
rb = trim(bp%names(1))
d0 = NAT_DATE; d1 = NAT_DATE
if (present(start_date)) d0 = start_date
if (present(end_date)) d1 = end_date
nb = ts_locate(navs_ts(pds, bp, .false., benchmark=rb), d0, d1)
d0 = nb%dates(1); d1 = nb%dates(size(nb%dates))
if (present(recent_start_date)) then
   d_recent = parse_date(recent_start_date)
else
   d_recent = parse_date(DEFAULT_RECENT_RA_PERF_TABLE_START_DATE)
end if
if (d_recent > d1) d_recent = d0
nbl = ts_locate(nb, d_recent, d1)
call report_new(r, name)
rowsn = size(pds) + 1
do k = 1, 2
   if (k == 1) then
      tbl = ra_perf_benchmark_table(nb, rb, pp, PERF_COLUMNS, 'Strategy', &
         'Risk-adjusted Performance table for '//ts_period_str(nb), 2, 2, .true.)
      t = compute_ra_perf_table_with_benchmark(nb, rb, pp)
   else
      tbl = ra_perf_benchmark_table(nbl, rb, pp, PERF_COLUMNS, 'Strategy', &
         'Risk-adjusted Performance table for '//ts_period_str(nbl), 2, 2, .true.)
      t = compute_ra_perf_table_with_benchmark(nbl, rb, pp)
   end if
   tbl%header_color = '#1f4e79'
   call heat_columns(tbl, t, rb)
   call report_flow_slot(r, 30.0_dp + 11.0_dp*rowsn, name, x, y, w)
   call report_add_table(r, tbl, x=x, y=y, w=w, h=26.0_dp + 11.0_dp*rowsn)
end do
call report_flow_slot(r, 14.0_dp, name, x, y, w)
call report_add_text(r, ' beta to '//rb, 7.0_dp, x=x, y=y, w=w, h=12.0_dp)
! performance bars
h = max(90.0_dp, 14.0_dp*rowsn + 30.0_dp)
call report_flow_slot(r, h + 14.0_dp, name, x, y, w)
call report_add_text(r, 'Performance statistics', 8.0_dp, x=x, y=y, w=w, h=12.0_dp, color='#0000ff')
t = compute_ra_perf_table_with_benchmark(nb, rb, pp)
do s = 1, 3
   call canvas_new(c, w/3.0_dp - 4.0_dp, h)
   block
      character(len=7), allocatable :: cols(:)
      real(dp), allocatable :: v(:)
      character(len=64), allocatable :: an(:)
      real(dp) :: vmin, vmax
      integer :: i
      an = pack(t%assets, t%assets /= rb)
      v = pack(t%values(:, stats3(s)), t%assets /= rb)
      allocate (cols(size(v)))
      vmin = minval(v, mask=is_finite(v)); vmax = maxval(v, mask=is_finite(v))
      do i = 1, size(v)
         cols(i) = blend(heat_color(v(i), vmin, vmax), 0.75_dp)
      end do
      call chart_hbars(c, reshape(v, [size(v), 1]), an, trim(perf_stat_names(stats3(s))), &
         perf_column_format(stats3(s)), 7.0_dp, colors=cols)
   end block
   call report_add_chart(r, c, x=x + (s - 1)*w/3.0_dp, y=y + 14.0_dp)
end do
! regime data
call report_flow_slot(r, h + 14.0_dp, name, x, y, w)
call report_add_text(r, 'Sharpe in '//rb//' Bear/Normal/Bull '//rfreq//'-freq regimes', 8.0_dp, &
   x=x, y=y, w=w, h=12.0_dp, color='#0000ff')
do k = 1, size(bp%names)
   block
      real(dp), allocatable :: ravg(:, :), rpa(:, :), rsh(:, :)
      type(perf_table_t) :: tr
      call compute_bnb_regimes_pa_perf_table(ts_locate(navs_ts(pds, bp, .false., benchmark=trim(bp%names(k))), d0, d1), &
         trim(bp%names(k)), ravg, rpa, rsh, tr, freq=rfreq, perf_params=pp)
      call canvas_new(c, w/size(bp%names) - 4.0_dp, h)
      call chart_stacked_bars(c, rsh, tr%assets, [character(len=24) :: 'Bear-Sharpe', 'Normal-Sharpe', &
         'Bull-Sharpe'], REGIME_COLORS, trim(bp%names(k)), '{:.2f}', 7.0_dp)
      call report_add_chart(r, c, x=x + (k - 1)*w/size(bp%names), y=y + 14.0_dp)
   end block
end do
! annual returns
tbl = periodic_returns_table(ts_locate(navs_ts(pds, bp, .false.), d0, d1), hfreq, title='Annual returns table')
tbl%header_color = '#1f4e79'
call report_flow_slot(r, 30.0_dp + 11.0_dp*rowsn, name, x, y, w)
call report_add_table(r, tbl, x=x, y=y, w=w, h=26.0_dp + 11.0_dp*rowsn)
! parameter-sensitivity scatters
if (present(param_name)) then
   t = compute_ra_perf_table_with_benchmark(nb, rb, pp)
   do s = 1, 2
      call report_flow_slot(r, 150.0_dp, name, x, y, w)
      call report_add_text(r, 'Scatter of '//trim(perf_stat_names(merge(PS_SHARPE_EXCESS, PS_MAX_DD, s == 1)))// &
         ' for '//param_name//' sensitivity', 8.0_dp, x=x, y=y, w=w, h=12.0_dp, color='#0000ff')
      call canvas_new(c, w, 134.0_dp)
      call sensitivity_scatter(c, t, rb, param_name, merge(PS_SHARPE_EXCESS, PS_MAX_DD, s == 1), &
         trim(merge('Sharpe', 'Max DD', s == 1)), trim(merge('{:.2f}', '{:.2%}', s == 1)))
      call report_add_chart(r, c, x=x, y=y + 14.0_dp)
   end do
end if
if (present(file)) call write_report(r, file)
if (present(report)) report = r
end subroutine generate_multi_portfolio_factsheet_pybloqs

subroutine sensitivity_scatter(c, t, benchmark, param_name, stat, title, vfmt)
! the param sensitivity scatter of multi_strategy_factsheet_pybloqs: x = the value after the last
! '=' of each strategy name, hue = its first word, y = the statistic; qis.plot_scatter with the
! full-sample fit ('Full sample:  y=...', order 2) and one quadratic fit per group
type(canvas_t), intent(inout) :: c
type(perf_table_t), intent(in) :: t
character(len=*), intent(in) :: benchmark, param_name, title, vfmt
integer, intent(in) :: stat
character(len=64), allocatable :: grp(:), hues(:)
real(dp), allocatable :: xv(:), yv(:), xs(:), ys(:, :)
character(len=256), allocatable :: labels(:)
real(dp) :: coef(0:2)
integer :: i, n, ng, k, ios, p
character(len=64) :: nm
n = 0
allocate (grp(size(t%assets)), xv(size(t%assets)), yv(size(t%assets)))
do i = 1, size(t%assets)
   nm = t%assets(i)
   if (trim(nm) == trim(benchmark) .or. trim(nm) == 'base') cycle
   p = index(nm, '=', back=.true.)
   if (p == 0) cycle
   n = n + 1
   read (nm(p + 1:), *, iostat=ios) xv(n)
   if (ios /= 0) then
      n = n - 1
      cycle
   end if
   k = index(trim(nm), ' ')
   if (k == 0) k = len_trim(nm) + 1
   grp(n) = nm(1:k - 1)
   yv(n) = t%values(i, stat)
end do
if (n == 0) then
   call chart_message(c, title, 'no strategies named <group> '//param_name//'=<value>', FS + 2.0_dp)
   return
end if
! hues in first-seen order; the full sample first
ng = 0
allocate (hues(n))
do i = 1, n
   if (ng > 0) then
      if (any(hues(1:ng) == grp(i))) cycle
   end if
   ng = ng + 1
   hues(ng) = grp(i)
end do
allocate (xs(2*n), ys(2*n, ng + 1), labels(ng + 1))
xs(1:n) = xv(1:n); xs(n + 1:) = xv(1:n)
ys = nan()
ys(1:n, 1) = yv(1:n)
do k = 1, ng
   do i = 1, n
      if (grp(i) == hues(k)) ys(n + i, k + 1) = yv(i)
   end do
end do
do k = 1, ng + 1
   call polyfit_eval(xs, ys(:, k), 2, coef)
   if (k == 1) then
      labels(k) = 'Full sample:  y='
   else
      labels(k) = trim(hues(k - 1))//': y='
   end if
   labels(k) = trim(labels(k))//fmt_py(coef(2), '{0:+0.2f}')//'X'//SUP2()//fmt_py(coef(1), '{0:+0.2f}')// &
      'X'//fmt_py(coef(0), '{0:+0.2f}')//', R'//SUP2()//'='//fmt_py(poly_r2(xs, ys(:, k), coef), '{0:.0%}')
end do
call chart_scatter(c, xs, ys, [character(len=64) :: 'Full sample', hues(1:ng)], title, param_name, &
   trim(perf_stat_names(stat)), vfmt, FS + 2.0_dp, 2, labels)
end subroutine sensitivity_scatter

subroutine heat_columns(tbl, t, benchmark)
! tf.FmtHeatmap on P.a. return, Ex Sharpe, An Alpha, Beta and (magenta scale) Max DD, Skewness
type(table_t), intent(inout) :: tbl
type(perf_table_t), intent(in) :: t
character(len=*), intent(in) :: benchmark
integer :: j, i, k, stat
real(dp), allocatable :: v(:)
real(dp) :: vmin, vmax
do j = 2, size(tbl%header)
   stat = 0
   do k = 1, N_PERF_STATS
      if (trim(tbl%header(j)) == trim(perf_stat_names(k)) .or. trim(tbl%header(j)) == &
         trim(perf_column_name(k, .true.))) stat = k
   end do
   if (.not. any(stat == [PS_PA_RETURN, PS_SHARPE_EXCESS, PS_ALPHA_AN, PS_BETA, PS_MAX_DD, PS_SKEWNESS])) cycle
   v = pack(t%values(:, stat), t%assets /= benchmark)
   if (.not. any(is_finite(v))) cycle
   vmin = minval(v, mask=is_finite(v)); vmax = maxval(v, mask=is_finite(v))
   do i = 1, size(v)
      if (any(stat == [PS_MAX_DD, PS_SKEWNESS])) then
         tbl%cell_colors(i, j) = blend('#ff00ff', 0.6_dp*(vmax - v(i))/max(1.0e-12_dp, vmax - vmin))
      else
         tbl%cell_colors(i, j) = blend(heat_color(v(i), vmin, vmax), 0.6_dp)
      end if
   end do
end do
end subroutine heat_columns

end module qis_factsheets
