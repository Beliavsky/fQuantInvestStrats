"""Reference tables of the qis factsheets (qis.portfolio.reports): runs the real factsheet
generators on data/prices.csv (and data/rates.csv as rates_data) with qis.plot_df_table /
plot_heatmap and matplotlib's Axes.table wrapped so that every table drawn on the pages is
recorded with its exact formatted strings; the legends of the chart panels, the multi-strategy
inference summary and the coverage-audit text are recorded too. Writes
data/ref/factsheets_tables.txt:

    TABLE <factsheet> <index> <kind> <nrows> <ncols>
    TITLE <title>
    H <header cells separated by |>
    R <row cells separated by |>          (one line per row; newlines written as \\n)

kind is 'table' (plot_df_table: the index is the first column) or 'heatmap' (plot_heatmap, values
formatted with its var_format); these share one counter per factsheet. The other kinds use their
own record names '<factsheet>.<kind>' with their own counters:
    mpl      matplotlib Axes.table (the performance-inference window tables): header = colLabels
    legend   one record per chart panel with a legend: TITLE = axes title, one row per label
    summary  the multi-strategy inference overview (compute_multi_performance_inference) as the
             strings drawn on the page: portfolio, sample line, estimate [CI] and p raw / Holm
    text     the coverage-audit pages: one row per text line
    xy       the PyBloqs parameter-sensitivity scatter data
With an argument, the matplotlib figures are also saved as PDFs in that folder for a visual
comparison."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.axes
import qis
import qis.plots.table as ptb
import qis.plots.heatmap as phe
from qis import PerfStat
from qis.portfolio.backtester import backtest_model_portfolio
from qis.portfolio.multi_portfolio_data import MultiPortfolioData
from qis.portfolio.reports.multi_assets_factsheet import generate_multi_asset_factsheet
from qis.portfolio.reports.strategy_factsheet import generate_strategy_factsheet
from qis.portfolio.reports.strategy_benchmark_factsheet import generate_strategy_benchmark_factsheet_plt
from qis.portfolio.reports.strategy_benchmark_tre_factsheet import weights_tracking_error_report_by_ac_subac
from qis.portfolio.reports.multi_strategy_factsheet import generate_multi_portfolio_factsheet
from qis.portfolio.reports.alpha_coverage import HoldingsAlphaCoverage
from qis.portfolio.reports.config import (fetch_factsheet_config_kwargs,
                                          FACTSHEET_CONFIG_WEEKLY_DATA_LONG_PERIOD, PERF_COLUMNS)
import qis.portfolio.reports.multi_strategy_factsheet as msf
import qis.portfolio.reports._multi_performance_inference as mpi
import qis.portfolio.reports._alpha_coverage_report as acr
import qis.portfolio.reports.strategy_factsheet as sfm
import qis.portfolio.reports.strategy_benchmark_factsheet as sbf

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
os.makedirs(out, exist_ok=True)
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
rates = pd.read_csv(os.path.join(data, 'rates.csv'), index_col=0, parse_dates=True).iloc[:, 0]
pdf_dir = sys.argv[1] if len(sys.argv) > 1 else None
group_data = pd.Series({'SPY': 'Equities', 'TLT': 'Bonds', 'GLD': 'Commodities', 'HYG': 'Bonds',
                        'EEM': 'Equities'})
sub_group_data = pd.Series({'SPY': 'US equities', 'TLT': 'Treasuries', 'GLD': 'Gold',
                            'HYG': 'Credit', 'EEM': 'EM equities'})
kw_rates = fetch_factsheet_config_kwargs(FACTSHEET_CONFIG_WEEKLY_DATA_LONG_PERIOD, rates_data=rates,
                                         add_rates_data=True)

records = []
current = {'name': None, 'in_table': False}
_plot_df_table = ptb.plot_df_table
_plot_heatmap = phe.plot_heatmap
_axes_table = matplotlib.axes.Axes.table


def clean(x):
    return str(x).replace('\n', '\\n').replace('|', '/')


def rec(kind, title, header, rows):
    if current['name'] is not None:
        records.append((current['name'], kind, title or '', header, rows))


def rec_table(df, add_index_as_column=True, **kwargs):
    d = df if isinstance(df, pd.DataFrame) else df.to_frame()
    if kwargs.get('var_format') is not None:
        import qis.utils.df_str as dfs
        d = dfs.df_to_str(df=d, var_format=kwargs['var_format'])
    if kwargs.get('transpose', False):
        d = d.T
    header = ([str(d.index.name or '')] if add_index_as_column else []) + [str(c) for c in d.columns]
    rows = []
    for idx, row in d.iterrows():
        cells = ([str(idx)] if add_index_as_column else []) + [str(v) for v in row.to_list()]
        rows.append(cells)
    rec('table', kwargs.get('title'), header, rows)
    current['in_table'] = True
    try:
        return _plot_df_table(df=df, add_index_as_column=add_index_as_column, **kwargs)
    finally:
        current['in_table'] = False


def rec_heatmap(df, var_format='{:.2f}', transpose=False, date_format=None, **kwargs):
    d = df.T if transpose else df
    vf = var_format or '{:.2f}'
    fmt = lambda v: '' if pd.isna(v) else (vf.format(v) if not isinstance(v, str) else v)
    cols = [c.strftime(date_format) if (date_format and isinstance(c, pd.Timestamp)) else str(c)
            for c in d.columns]
    header = [str(d.index.name or '')] + cols
    rows = []
    for idx, row in d.iterrows():
        name = idx.strftime(date_format) if (date_format and isinstance(idx, pd.Timestamp)) else str(idx)
        rows.append([name] + [fmt(v) for v in row.to_list()])
    rec('heatmap', kwargs.get('title'), header, rows)
    current['in_table'] = True
    try:
        return _plot_heatmap(df=df, var_format=var_format, transpose=transpose, date_format=date_format,
                             **kwargs)
    finally:
        current['in_table'] = False


def rec_axes_table(self, cellText=None, colLabels=None, **kwargs):
    if cellText is not None and not current['in_table'] and current['name'] is not None:
        records.append((current['name'] + '.mpl', 'mpl', '', [str(c) for c in (colLabels or [])],
                        [[str(c) for c in r] for r in cellText]))
    return _axes_table(self, cellText=cellText, colLabels=colLabels, **kwargs)


ptb.plot_df_table = rec_table
qis.plot_df_table = rec_table
phe.plot_heatmap = rec_heatmap
qis.plot_heatmap = rec_heatmap
matplotlib.axes.Axes.table = rec_axes_table
import qis.plots.derived.returns_heatmap as rhe
import qis.models.linear.plot_correlations as pcorr
rhe.plot_heatmap = rec_heatmap
pcorr.phe.plot_heatmap = rec_heatmap
import qis.plots.derived.perf_table as ppt
ppt.plot_df_table = rec_table
import qis.portfolio.attribution.brinson as qbr
if hasattr(qbr, 'plot_df_table'):
    qbr.plot_df_table = rec_table

# multi-strategy inference overview: the strings drawn on the page
_plot_multi = mpi.plot_multi_performance_inference


def pvalue_label(value):
    if not np.isfinite(value):
        return 'N/A'
    return '<0.001' if value < .001 else f'{value:.3f}'


def rec_multi(data, figsize=(8.3, 11.7)):
    rows = []
    for (position, metric, window), r in data.summary.iterrows():
        number = (lambda v: f'{v:.1%}') if metric == 'alpha' else (lambda v: f'{v:.2f}')
        dates = f'{r.start:%b%Y}-{r.end:%b%Y}' if pd.notna(r.start) else 'No sample'
        lag = f'{r.hac_lags:g}' if np.isfinite(r.hac_lags) else 'N/A'
        if np.isfinite([r.estimate, r.ci_lower, r.ci_upper]).all():
            est = f'{number(r.estimate)} [{number(r.ci_lower)}, {number(r.ci_upper)}]'
        else:
            est = 'N/A'
        other = 'N/A'
        if metric == 'alpha' and np.isfinite([r.comparison_lower, r.comparison_upper]).all():
            other = f'[{number(r.comparison_lower)}, {number(r.comparison_upper)}]'
        rows.append([f'{position}: {r.portfolio}', metric, window, f'{dates}; N={r.n_obs:.0f}; L={lag}',
                     est, f'p: {pvalue_label(r.pvalue)} / {pvalue_label(r.pvalue_holm)}',
                     other if metric == 'alpha' else '',
                     pvalue_label(r.comparison_pvalue) if metric == 'alpha' else ''])
    meta = data.metadata
    records.append((current['name'] + '.summary', 'summary',
                    f"family_size={meta['family_size']} status={meta['adjustment_status']}",
                    ['Portfolio', 'Metric', 'Window', 'Sample', 'Estimate [95% CI]', 'p raw / Holm',
                     'Alternate CI', 'Alternate p'], rows))
    return _plot_multi(data, figsize=figsize)


mpi.plot_multi_performance_inference = rec_multi
msf.plot_multi_performance_inference = rec_multi

# coverage audit: the text lines of each page
_plot_cov = acr.plot_alpha_coverage


def rec_coverage(data, strategy_name, figsize=(8.5, 11.7), portfolio_keys=None):
    figs = _plot_cov(data, strategy_name, figsize=figsize, portfolio_keys=portfolio_keys)
    for f in figs:
        texts = [t.get_text() for t in f.texts]
        body = [t for t in texts if t.startswith('Benchmark:')]
        lines = body[0].split('\n') if body else []
        records.append((current['name'] + '.text', 'text', f._suptitle.get_text() if f._suptitle else '',
                        ['line'], [[ln] for ln in lines]))
    return figs


acr.plot_alpha_coverage = rec_coverage
sfm.plot_alpha_coverage = rec_coverage
msf.plot_alpha_coverage = rec_coverage
sbf.plot_alpha_coverage = rec_coverage


def rec_legends(name, figs):
    # one record per axes with a legend, in figure / axes order
    if not isinstance(figs, (list, tuple)):
        figs = [figs]
    for f in figs:
        for ax in f.axes:
            leg = ax.get_legend()
            if leg is None:
                continue
            labels = [t.get_text() for t in leg.get_texts()]
            if not labels:
                continue
            records.append((name + '.legend', 'legend', ax.get_title(), ['label'], [[s] for s in labels]))


def save(figs, file):
    if pdf_dir:
        if isinstance(figs, dict):
            figs = list(figs.values())
        if not isinstance(figs, (list, tuple)):
            figs = [figs]
        qis.save_figs_to_pdf(figs, file_name=file, local_path=pdf_dir + os.sep)


portfolio = backtest_model_portfolio(prices=prices, weights=np.array([0.3, 0.3, 0.2, 0.1, 0.1]),
                                     rebalancing_freq='QE', ticker='Portfolio')
benchmark60 = backtest_model_portfolio(prices=prices, weights=np.array([0.5, 0.3, 0.2, 0.0, 0.0]),
                                       rebalancing_freq='ME', ticker='Benchmark60/40')
equal = backtest_model_portfolio(prices=prices, weights=np.array([0.2, 0.2, 0.2, 0.2, 0.2]),
                                 rebalancing_freq='W-FRI', ticker='EqualWeight')

# 1. multi-asset factsheet with SPY as the benchmark (defaults of the Python function)
current['name'] = 'multi_asset'
fig = generate_multi_asset_factsheet(prices=prices, benchmark='SPY', factsheet_name='Multi-asset report')
save(fig, 'py_multi_asset_factsheet')
plt.close('all')

# 2. strategy factsheet: quarterly rebalanced 30/30/20/10/10 portfolio against SPY
current['name'] = 'strategy'
figs = generate_strategy_factsheet(portfolio_data=portfolio, benchmark_prices=prices[['SPY']],
                                   add_performance_inference_sheet=False,
                                   add_drawdown_analysis_sheet=False)
save(figs, 'py_strategy_factsheet')
plt.close('all')

# 3. multi-asset factsheet with rates: weekly long-period preset with rates_data
current['name'] = 'multi_asset_rates'
fig = generate_multi_asset_factsheet(prices=prices, benchmark='SPY', factsheet_name='Multi-asset report',
                                     **kw_rates)
rec_legends('multi_asset_rates', fig)
save(fig, 'py_multi_asset_rates')
plt.close('all')

# 4. strategy factsheet with rates (weekly preset) and the inference appendix
current['name'] = 'strategy_rates'
figs = generate_strategy_factsheet(portfolio_data=portfolio, benchmark_prices=prices[['SPY']],
                                   add_drawdown_analysis_sheet=False, **kw_rates)
rec_legends('strategy_rates', figs)
save(figs, 'py_strategy_rates')
plt.close('all')

# 5. grouped strategy factsheet with every optional sheet and an EEM -> SPY coverage proxy
#    (static weights schedule: the input weights are a DataFrame, as the volatility-adjusted
#    turnover attribution needs)
current['name'] = 'strategy_grouped'
schedule = qis.generate_static_weights_schedule(
    prices=prices, weights=pd.Series([0.3, 0.3, 0.2, 0.1, 0.1], index=prices.columns), rebalancing_freq='QE') \
    if hasattr(qis, 'generate_static_weights_schedule') else None
if schedule is None:
    from qis.utils.df_to_weights import generate_static_weights_schedule
    schedule = generate_static_weights_schedule(
        prices=prices, weights=pd.Series([0.3, 0.3, 0.2, 0.1, 0.1], index=prices.columns), rebalancing_freq='QE')
grouped = backtest_model_portfolio(prices=prices, weights=schedule, ticker='Portfolio')
grouped.group_data = group_data
coverage = HoldingsAlphaCoverage(proxy_map={'EEM': 'SPY'}, proxy_prices=prices[['SPY']])
figs = generate_strategy_factsheet(portfolio_data=grouped, benchmark_prices=prices[['SPY']],
                                   ytd_attribution_time_period=qis.TimePeriod('31Dec2023', '31Dec2024'),
                                   is_grouped=True, group_data=group_data,
                                   add_current_position_var_risk_sheet=True,
                                   add_grouped_weights_sheet=True,
                                   add_performance_risk_attribution_sheet=True,
                                   add_grouped_exposures=True, add_grouped_cum_pnl=True,
                                   add_instrument_history_report=True,
                                   add_drawdown_analysis_sheet=False,
                                   alpha_coverage=coverage)
rec_legends('strategy_grouped', figs)
save(figs, 'py_strategy_grouped')
plt.close('all')

# 5b. strategy factsheet with a StrategySignalData: the current-signal and weight-change sheets
#     (strategy_signal_factsheet.generate_current_signal_report / generate_weight_change_report).
#     The signal panels of a simple trend / carry vol-targeting strategy are built here, written
#     to data/ref/signal_data.csv (columns '<panel>:<ticker>', the last 750 rows after warm-up) and
#     the portfolio is backtested on their weights; plot_bars records the frames of the bar panels
#     ('<name>.bars' full precision, '<name>.barsfmt' formatted with the effective yvar_format)
#     and '<name>.suptitle' the page titles.
from qis.portfolio.signal_data import StrategySignalData
import qis.portfolio.reports.strategy_signal_factsheet as ssf
from qis.portfolio._asset_display import plot_asset_bars as _plot_asset_bars
_plot_bars = qis.plot_bars
bars_flag = {'on': False}


def rec_plot_bars(df, *args, title=None, **kwargs):
    if bars_flag['on'] and current['name'] is not None:
        d = df if isinstance(df, pd.DataFrame) else df.to_frame()
        vf = kwargs.get('yvar_format', '{:,.2f}')
        header = [''] + [str(c) for c in d.columns]
        records.append((current['name'] + '.bars', 'bars', title or '', header,
                        [[str(i)] + [repr(float(v)) for v in r] for i, r in zip(d.index, d.to_numpy())]))
        records.append((current['name'] + '.barsfmt', 'barsfmt', title or '', [vf] + header[1:],
                        [[str(i)] + ['' if pd.isna(v) else vf.format(v) for v in r]
                         for i, r in zip(d.index, d.to_numpy())]))
    return _plot_bars(df, *args, title=title, **kwargs)


def rec_asset_bars(df, *args, **kwargs):
    bars_flag['on'] = True
    try:
        return _plot_asset_bars(df, *args, **kwargs)
    finally:
        bars_flag['on'] = False


qis.plot_bars = rec_plot_bars
ssf.plot_asset_bars = rec_asset_bars

lr = np.log(prices).diff()
vol = lr.ewm(span=60, adjust=False, ignore_na=True).std() * np.sqrt(260.0)
momentum = np.tanh(lr.ewm(span=130, adjust=False, ignore_na=True).mean() * 260.0 / vol)
ra_carry = np.tanh(lr.rolling(260, min_periods=200).mean() * 260.0 / vol)
signal = np.tanh(momentum + 0.5 * ra_carry)
target_vols = 0.10 / vol
target_signal = target_vols * signal
gross = target_signal.abs().sum(axis=1)
leverage = pd.DataFrame(np.repeat((1.0 / np.maximum(gross, 1.0)).to_numpy()[:, None], 5, axis=1),
                        index=prices.index, columns=prices.columns)
weights = (target_signal * leverage).fillna(0.0)
panels = dict(log_returns=lr, ra_carry=ra_carry, momentum=momentum, signal=signal, instrument_vols=vol,
              instrument_target_vols=target_vols, instrument_target_signal_vol_weights=target_signal,
              instrument_portfolio_leverages=leverage, weights=weights)
panels = {k: v.iloc[-750:] for k, v in panels.items()}
flat = pd.concat({k: v for k, v in panels.items()}, axis=1)
flat.columns = [f'{a}:{b}' for a, b in flat.columns]
flat.index.name = 'date'
flat.to_csv(os.path.join(out, 'signal_data.csv'), float_format='%.17g')
flat = pd.read_csv(os.path.join(out, 'signal_data.csv'), index_col=0, parse_dates=True)
panels = {k: flat[[f'{k}:{t}' for t in prices.columns]].set_axis(prices.columns, axis=1) for k in panels}
ssd = StrategySignalData(**panels)
sprices = prices.loc[panels['weights'].index[0]:]
signal_group_data = pd.Series({'SPY': 'Equities', 'TLT': 'Bonds', 'GLD': 'Commodities', 'HYG': 'Credit',
                               'EEM': 'Equities'})


def rec_suptitles(name, figs):
    for f in figs:
        if f._suptitle is not None:
            records.append((name + '.suptitle', 'suptitle', f._suptitle.get_text(), ['suptitle'],
                            [[f._suptitle.get_text()]]))


current['name'] = 'strategy_signal'
sp = backtest_model_portfolio(prices=sprices, weights=panels['weights'], ticker='TrendCarry')
sp.group_data = signal_group_data
sp.group_order = list(signal_group_data.unique())
sp.strategy_signal_data = ssd
figs = generate_strategy_factsheet(portfolio_data=sp, benchmark_prices=sprices[['SPY']],
                                   add_current_signal_report=True, add_weight_change_report=True,
                                   add_performance_inference_sheet=False, add_drawdown_analysis_sheet=False)
rec_suptitles('strategy_signal', figs)
rec_legends('strategy_signal', figs[1:])
save(figs, 'py_strategy_signal')
plt.close('all')

# the same without ra_carry, a STIR group (deflated in the total), a weight report time period,
# a 10-period lag and narrower signal y limits
current['name'] = 'strategy_signal_stir'
ssd2 = StrategySignalData(**{k: v for k, v in panels.items() if k != 'ra_carry'})
sp2 = backtest_model_portfolio(prices=sprices, weights=panels['weights'], ticker='TrendNoCarry')
sp2.group_data = pd.Series({'SPY': 'Equities', 'TLT': 'STIR', 'GLD': 'Commodities', 'HYG': 'STIR',
                            'EEM': 'Equities'})
sp2.group_order = ['STIR', 'Equities', 'Commodities']
sp2.strategy_signal_data = ssd2
figs = generate_strategy_factsheet(portfolio_data=sp2, benchmark_prices=sprices[['SPY']],
                                   add_current_signal_report=True, add_weight_change_report=True,
                                   weight_report_time_period=qis.TimePeriod('30Jun2023', '29Nov2024'),
                                   weights_change_lag=10, y_limits_signal=(-0.5, 0.75),
                                   add_performance_inference_sheet=False, add_drawdown_analysis_sheet=False)
rec_suptitles('strategy_signal_stir', figs)
rec_legends('strategy_signal_stir', figs[1:])
save(figs, 'py_strategy_signal_stir')
plt.close('all')
qis.plot_bars = _plot_bars

# 6. strategy vs benchmark portfolio with rates, Brinson by asset class and the optional sheets
current['name'] = 'strategy_benchmark'
mpd2 = MultiPortfolioData(portfolio_datas=[portfolio, benchmark60], benchmark_prices=prices[['SPY']])
figs = generate_strategy_benchmark_factsheet_plt(multi_portfolio_data=mpd2,
                                                 backtest_name='Portfolio vs Benchmark60/40',
                                                 brinson_group_data=group_data, group_data=group_data,
                                                 add_tracking_error_table=True,
                                                 add_exposures_pnl_attribution=True,
                                                 add_joint_instrument_history_report=True,
                                                 time_period=qis.get_time_period(prices),
                                                 **kw_rates)
rec_legends('strategy_benchmark', figs)
save(figs, 'py_strategy_benchmark')
plt.close('all')

# 7. tracking-error report with an EWMA covariance (52-week span, quarterly) as covar_dict
current['name'] = 'tre'
covar_dict = qis.estimate_rolling_ewma_covar(prices=prices, returns_freq='W-WED', rebalancing_freq='QE',
                                             span=52)
mpd_tre = MultiPortfolioData(portfolio_datas=[portfolio, benchmark60], benchmark_prices=prices[['SPY']],
                             covar_dict=covar_dict)
figs, dfs = weights_tracking_error_report_by_ac_subac(multi_portfolio_data=mpd_tre,
                                                      ac_group_data=group_data,
                                                      sub_ac_group_data=sub_group_data,
                                                      turnover_groups=group_data)
rec_legends('tre', list(figs.values()))
for key in ('tre_ex_ante_vs_ex_post', 'benchmark_beta_time_series', 'ex_anti_vols', 'ac_tracking_error',
            'ex_post_alpha_time_series'):
    df = dfs[key]
    rows = []
    for column in df.columns:
        x = df[column].dropna()
        for i in np.linspace(0, len(x.index) - 1, 6).astype(int):
            rows.append([str(column), x.index[i].strftime('%Y-%m-%d'), f'{x.iloc[i]:.10f}'])
    records.append(('tre.df', 'df', key, ['column', 'date', 'value'], rows))
save(figs, 'py_tre')
plt.close('all')

# 8. multi-portfolio factsheet with rates: page one and the multi-strategy inference overview
current['name'] = 'multi_portfolio'
mpd3 = MultiPortfolioData(portfolio_datas=[portfolio, benchmark60, equal], benchmark_prices=prices[['SPY']])
figs = generate_multi_portfolio_factsheet(multi_portfolio_data=mpd3, backtest_name='Three portfolios',
                                          **kw_rates)
rec_legends('multi_portfolio', figs)
save(figs, 'py_multi_portfolio')
plt.close('all')

# 8b. grouped multi-portfolio factsheet: group exposure / P&L pages, the pairwise inference pages
#     and the coverage audits of an EEM -> SPY proxy policy (no rates)
#     (plot_group_exposures_and_pnl raises a KeyError when group_data is only passed as a keyword:
#     the group order of the first portfolio is then its ticker list, so the portfolios carry it)
current['name'] = 'multi_portfolio_grouped'
import copy
mpd3g = MultiPortfolioData(portfolio_datas=[copy.deepcopy(x) for x in (portfolio, benchmark60, equal)],
                           benchmark_prices=prices[['SPY']])
for x in mpd3g.portfolio_datas:
    x.set_group_data(group_data=group_data, group_order=sorted(group_data.unique()))
figs = generate_multi_portfolio_factsheet(multi_portfolio_data=mpd3g, backtest_name='Three portfolios',
                                          group_data=group_data, add_group_exposures_and_pnl=True,
                                          add_pairwise_inference_sheets=True, alpha_coverage=coverage)
rec_legends('multi_portfolio_grouped', figs)
save(figs, 'py_multi_portfolio_grouped')
plt.close('all')

# 9. PyBloqs parameter-sensitivity scatter (pybloqs itself is not needed for these panels):
#    tickers '<group> gamma=<value>', Ex Sharpe and Max DD against gamma by group
current['name'] = 'pybloqs'
sens = []
for grp, base_w in (('Eq', np.array([0.6, 0.2, 0.1, 0.1, 0.0])), ('Bd', np.array([0.2, 0.5, 0.1, 0.2, 0.0]))):
    for gamma in (0.25, 0.5, 1.0):
        w = base_w*gamma + (1.0 - gamma)*np.array([0.2, 0.2, 0.2, 0.2, 0.2])
        sens.append(backtest_model_portfolio(prices=prices, weights=w, rebalancing_freq='QE',
                                             ticker=f'{grp} gamma={gamma}'))
mpd_s = MultiPortfolioData(portfolio_datas=sens, benchmark_prices=prices[['SPY']])
pp = qis.PerfParams(freq='W-WED', freq_reg='W-WED', rates_data=rates)
kw = qis.update_kwargs(dict(fontsize=4, linewidth=0.5, digits_to_show=1, sharpe_digits=2, weight='normal',
                            markersize=1, framealpha=0.75), dict(perf_columns=PERF_COLUMNS))
tp = qis.get_time_period(prices)
ra = mpd_s.get_ra_perf_table(benchmark='SPY', drop_benchmark=True, is_convert_to_str=False, perf_params=pp,
                             time_period=tp, column_header='Strategy', **kw)
xy = ra.copy()
xy['group'] = [x.split(' ')[0] for x in ra.index]
xy['gamma'] = [float(x.split('=')[-1]) for x in ra.index]
records.append(('pybloqs.xy', 'xy', 'sensitivity', ['Strategy', 'group', 'gamma', 'Ex Sharpe', 'Max DD'],
                [[i, r['group'], f"{r['gamma']:g}", f"{r[PerfStat.SHARPE_EXCESS.to_str()]:.4f}",
                  f"{r[PerfStat.MAX_DD.to_str()]:.4f}"] for i, r in xy.iterrows()]))
for y, title, vf in ((PerfStat.SHARPE_EXCESS.to_str(), 'Sharpe', '{:.2f}'), (PerfStat.MAX_DD.to_str(), 'Max DD', '{:.2%}')):
    fig, ax = plt.subplots(1, 1, figsize=(14, 4.5), constrained_layout=True)
    qis.plot_scatter(df=xy, x='gamma', y=y, hue='group', title=title, var_format=vf,
                     x_limits=(np.nanmin(xy['gamma']), np.nanmax(xy['gamma'])), ax=ax, **kw)
    rec_legends('pybloqs', fig)
plt.close('all')

with open(os.path.join(out, 'factsheets_tables.txt'), 'w', encoding='utf-8') as fh:
    counts = {}
    for name, kind, title, header, rows in records:
        key = name
        k = counts.get(key, 0) + 1
        counts[key] = k
        fh.write(f'TABLE {name} {k} {kind} {len(rows)} {len(header)}\n')
        fh.write(f'TITLE {clean(title)}\n')
        fh.write('H ' + '|'.join(clean(h) for h in header) + '\n')
        for r in rows:
            fh.write('R ' + '|'.join(clean(c) for c in r) + '\n')
print(f'wrote {len(records)} records to data/ref/factsheets_tables.txt')
