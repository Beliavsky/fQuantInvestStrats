"""Reference outputs for qis_portfolio_report_data: the data behind the optional pages of
qis/portfolio/reports/strategy_factsheet.py and strategy_benchmark_factsheet.py, taken from the
PortfolioData / MultiPortfolioData methods (and the plot_* methods' own data preparation).
Writes data/ref/portfolio_report_data.txt (numbers) and data/ref/portfolio_report_data_str.txt
(names, labels).

Numeric records: ``key n v1 ... vn``. A frame ``key`` is written as ``key_d`` (serial dates, days
since 1970-01-01), ``key_shape`` (rows, cols) and ``key`` (values flattened column-major, the
Fortran order); its column names go to the string file as ``key<TAB>name1<TAB>name2...``."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
from qis import TimePeriod
from qis.portfolio.backtester import backtest_model_portfolio
from qis.portfolio.portfolio_data import AttributionMetric, SnapshotPeriod
from qis.portfolio.multi_portfolio_data import MultiPortfolioData
from qis.portfolio.reports.lookthrough_exposures import _exposure_tables
from qis.utils.df_to_weights import generate_static_weights_schedule
from qis.perfstats.regime_classifier import BenchmarkReturnsQuantilesRegime, BenchmarkVolsQuantilesRegime

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
os.makedirs(out, exist_ok=True)
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
tickers = list(prices.columns)

fnum = open(os.path.join(out, 'portfolio_report_data.txt'), 'w')
fstr = open(os.path.join(out, 'portfolio_report_data_str.txt'), 'w', encoding='utf-8')
EPOCH = pd.Timestamp('1970-01-01')


def put(key, values):
    v = np.atleast_1d(np.asarray(values, dtype=float)).ravel(order='F')
    fnum.write(f'{key} {len(v)} ' + ' '.join('nan' if np.isnan(x) else f'{x:.17g}' for x in v) + '\n')


def put_str(key, names):
    fstr.write(key + '\t' + '\t'.join(str(x).replace('\n', '\\n') for x in names) + '\n')


def serial(index):
    return np.array([(pd.Timestamp(t) - EPOCH).days for t in index], dtype=float)


def put_df(key, df):
    if isinstance(df, pd.Series):
        df = df.to_frame()
    put(key + '_d', serial(df.index))
    put(key + '_shape', [df.shape[0], df.shape[1]])
    put(key, df.to_numpy(dtype=float))
    put_str(key, df.columns)


def put_series(key, s):
    """a Series indexed by labels: values and labels"""
    put(key, s.to_numpy(dtype=float))
    put_str(key, s.index)


# ---------------------------------------------------------------- portfolios
P = backtest_model_portfolio(prices, weights=[0.3, 0.3, 0.2, 0.1, 0.1], rebalancing_freq='QE', ticker='Portfolio')
B = backtest_model_portfolio(prices, weights=[0.5, 0.3, 0.2, 0.0, 0.0], rebalancing_freq='ME',
                             ticker='Benchmark60/40')
G = backtest_model_portfolio(prices, weights=generate_static_weights_schedule(
    prices, pd.Series([0.3, 0.3, 0.2, 0.1, 0.1], index=prices.columns), rebalancing_freq='QE'), ticker='Portfolio')
# with trading costs, for the costs attribution
C = backtest_model_portfolio(prices, weights=[0.3, 0.3, 0.2, 0.1, 0.1], rebalancing_freq='ME',
                             rebalancing_costs=0.001, ticker='PortfolioC')
group_data = pd.Series({'SPY': 'Equities', 'TLT': 'Bonds', 'GLD': 'Commodities', 'HYG': 'Bonds', 'EEM': 'Equities'})
sub_group_data = pd.Series({'SPY': 'US equities', 'TLT': 'Treasuries', 'GLD': 'Gold', 'HYG': 'Credit',
                            'EEM': 'EM equities'})
periods = {'f': None, 'y': TimePeriod('31Dec2023', '31Dec2024')}
ports = {'P': P, 'B': B, 'G': G, 'C': C}

# ---------------------------------------------------------------- 1. group navs
for pt in ['f', 'y']:
    tp = periods[pt]
    put_df(f'gnav_P{pt}', P.get_group_navs(time_period=tp, group_data=group_data))
    put_df(f'gnavt_P{pt}', P.get_group_navs(time_period=tp, is_add_group_total=True, group_data=group_data))
    put_df(f'tgnav_P{pt}', P.get_total_nav_with_group_navs(time_period=tp, group_data=group_data))
put_df('gnavc_Gy', G.get_group_navs(time_period=periods['y'], constant_trade_level=True,
                                    is_add_group_total=True, group_data=sub_group_data))

# ---------------------------------------------------------------- 2. grouped long / short weights
ls_cases = {'Gf': (G, 'f', 'W-WED', None), 'Gy': (G, 'y', None, 'Total'), 'Pf': (P, 'f', 'W-WED', 'Total')}
for key, (pdata, pt, wf, tc) in ls_cases.items():
    agg, by_inst = pdata.get_grouped_long_short_weights(time_period=periods[pt], weights_freq=wf,
                                                        total_column=tc, group_data=group_data)
    put_str(f'lsw_{key}_groups', list(agg.keys()))
    for i, g in enumerate(agg.keys()):
        put_df(f'lsw_{key}_agg{i + 1}', agg[g])
        put_df(f'lsw_{key}_inst{i + 1}', by_inst[g])

# ---------------------------------------------------------------- 3. grouped cumulative pnls
for key, (pdata, pt) in {'Pf': (P, 'f'), 'Gy': (G, 'y')}.items():
    agg, by_inst = pdata.get_grouped_cum_pnls(time_period=periods[pt], group_data=group_data)
    put_str(f'cpnl_{key}_groups', list(agg.keys()))
    for i, g in enumerate(agg.keys()):
        put_df(f'cpnl_{key}_agg{i + 1}', agg[g])
        put_df(f'cpnl_{key}_inst{i + 1}', by_inst[g])

# ---------------------------------------------------------------- 4. VaR
for name, pdata in {'G': G, 'P': P}.items():
    for pt in ['f', 'y']:
        tp = periods[pt]
        for corr, ck in [(False, 'i'), (True, 'c')]:
            pv, iv = pdata.compute_portfolio_vars(is_correlated=corr, time_period=tp, group_data=group_data)
            put_df(f'var_{name}{pt}_{ck}', pv)
            if iv is not None:
                put_df(f'ivar_{name}{pt}_{ck}', iv)
            # plot_current_var grouped LAST / MAX
            put_series(f'cvar_{name}{pt}_{ck}_last', pv.iloc[-1, :])
            put_series(f'cvar_{name}{pt}_{ck}_max', pv.max(axis=0))
            put_series(f'cvar_{name}{pt}_{ck}_avg', pv.mean(axis=0))
            if not corr:
                put_series(f'cvar_{name}{pt}_inst_last', iv.iloc[-1, :])
                put_series(f'cvar_{name}{pt}_inst_max', iv.max(axis=0))
            # plot_var_stack (grouped): total_column=None, located, asfreq W-WED ffill, row shares
            pv0, iv0 = pdata.compute_portfolio_vars(is_correlated=corr, time_period=tp, total_column=None,
                                                    group_data=group_data)
            var_1 = pv0 if tp is None else tp.locate(pv0)
            var_1 = var_1.asfreq('W-WED', method='ffill')
            put_df(f'vstack_{name}{pt}_{ck}', var_1.divide(np.nansum(var_1, axis=1, keepdims=True)))
            if not corr:
                var_1 = iv0 if tp is None else tp.locate(iv0)
                var_1 = var_1.asfreq('W-WED', method='ffill')
                put_df(f'vstacki_{name}{pt}', var_1.divide(np.nansum(var_1, axis=1, keepdims=True)))
pv, iv = G.compute_portfolio_vars(is_correlated=False, group_data=sub_group_data, vol_span=20)
put_df('var_Gsub_i', pv)
pv, _ = G.compute_portfolio_vars(is_correlated=True, group_data=sub_group_data, vol_span=20)
put_df('var_Gsub_c', pv)

# ---------------------------------------------------------------- 5. best / worst returns
for key, (pdata, pt, num) in {'Gf': (G, 'f', 10), 'Gy': (G, 'y', 10), 'Pf': (P, 'f', 5)}.items():
    price = pdata.get_portfolio_nav(time_period=periods[pt])
    returns = qis.to_returns(price, freq=None).sort_values().dropna()
    if len(returns.index) > 2 * num:
        returns = pd.concat([returns.iloc[:num], returns.iloc[-num:]])
    put(f'bw_{key}', returns.to_numpy())
    put(f'bw_{key}_d', serial(returns.index))
    put_str(f'bw_{key}', [t.strftime('%d%b%Y') for t in returns.index])

# ---------------------------------------------------------------- 6. contributors
for key, (pdata, pt, num) in {'Gf2': (G, 'f', 2), 'Gy2': (G, 'y', 2), 'Gf10': (G, 'f', 10),
                              'Py1': (P, 'y', 1)}.items():
    navs = pdata.get_instruments_navs(time_period=periods[pt])
    returns = qis.to_total_returns(prices=navs).sort_values().dropna()
    if num is not None and len(returns.index) > 2 * num:
        returns = pd.concat([returns.iloc[:num], returns.iloc[-num:]])
    put_series(f'contrib_{key}', returns)

# ---------------------------------------------------------------- 7. attribution data
for name in ['P', 'G', 'C']:
    for pt in ['f', 'y']:
        tp = periods[pt]
        put_series(f'attr_turn_{name}{pt}', ports[name].get_performance_attribution_data(
            AttributionMetric.TURNOVER, time_period=tp))
        put_series(f'attr_cost_{name}{pt}', ports[name].get_performance_attribution_data(
            AttributionMetric.COSTS, time_period=tp))
for pt in ['f', 'y']:
    put_series(f'attr_vturn_G{pt}', G.get_performance_attribution_data(
        AttributionMetric.VOL_ADJUSTED_TURNOVER, time_period=periods[pt]))

# ---------------------------------------------------------------- 8. portfolio vols
for pt in ['f', 'y']:
    put_df(f'pvol_G{pt}', G.compute_portfolio_vol(time_period=periods[pt], freq='W-WED', span=13))

# ---------------------------------------------------------------- 9. vol regimes (plot_vol_regimes data)
bench = prices['SPY']
for key, (pt, grouped, rc) in {'rq_f': ('f', True, BenchmarkReturnsQuantilesRegime(freq='ME')),
                               'vq_f': ('f', True, BenchmarkVolsQuantilesRegime(freq='QE')),
                               'rq_y': ('y', False, BenchmarkReturnsQuantilesRegime(freq='ME'))}.items():
    tp = periods[pt]
    if grouped:
        px = G.get_total_nav_with_group_navs(time_period=tp, group_data=group_data)
    else:
        px = G.get_portfolio_nav(time_period=tp)
    px = pd.concat([bench.reindex(index=px.index, method='ffill'), px], axis=1, sort=True)
    df = rc.compute_sampled_returns_with_regime_id(prices=px, benchmark=str(bench.name)).iloc[1:, :]
    regime = df.pop(rc.REGIME_COLUMN)
    put_df(f'regime_{key}', df)
    put_str(f'regime_{key}_labels', [str(x) for x in regime.to_list()])
    order = list(rc.get_regime_ids_colors().keys())
    put(f'regime_{key}_ids', [order.index(x) if x in order else -1 for x in regime.to_list()])
    put_str(f'regime_{key}_order', order)

# ---------------------------------------------------------------- 10. multi-portfolio exposures
# get_aligned_weights / get_aligned_turnover reindex grouped columns to the benchmark's group_order,
# which is the default ticker list unless group data is set on the portfolios (with group_data
# passed only as a keyword every grouped column would be NaN): use portfolios carrying the groups,
# group_order = first-seen labels [Equities, Bonds, Commodities]
import copy
def with_groups(pdata):
    pdata = copy.deepcopy(pdata)
    pdata.set_group_data(group_data)
    return pdata
for mk, (s, b) in {'PB': (P, B), 'GB': (G, B)}.items():
    mpd = MultiPortfolioData([s, b], benchmark_prices=prices[['SPY']])
    mpd2 = MultiPortfolioData([with_groups(s), with_groups(b)], benchmark_prices=prices[['SPY']])
    for pt in ['f', 'y']:
        tp = periods[pt]
        for grouped, gk in [(False, 'n'), (True, 'g')]:
            sw, bw = mpd2.get_aligned_weights(time_period=tp, is_grouped=grouped)
            put_df(f'aw_{mk}{pt}{gk}_s', sw)
            put_df(f'aw_{mk}{pt}{gk}_b', bw)
            st, bt = mpd2.get_aligned_turnover(time_period=tp, is_grouped=grouped)
            put_df(f'at_{mk}{pt}{gk}_s', st)
            put_df(f'at_{mk}{pt}{gk}_b', bt)
        # plot_exposures_diff data
        e1 = s.get_weights(is_grouped=True, time_period=tp, add_total=False, group_data=group_data)
        e2 = b.get_weights(is_grouped=True, time_period=tp, add_total=False, group_data=group_data)
        put_df(f'ediff_{mk}{pt}', e1.subtract(e2))
        # _exposure_tables
        average, current, period = _exposure_tables(mpd, time_period=tp, group_data=group_data)
        put(f'etab_{mk}{pt}_avg', average.to_numpy(dtype=float))
        put(f'etab_{mk}{pt}_cur', current.to_numpy(dtype=float))
        put_str(f'etab_{mk}{pt}_rows', average.index)
        put_str(f'etab_{mk}{pt}_cols', average.columns)
        put(f'etab_{mk}{pt}_period', serial([period.start, period.end]))

# ---------------------------------------------------------------- 11. Brinson
for key, (s, b, pt, gd, linked, excl, net) in {
        'PBf': (P, B, 'f', group_data, True, True, False),
        'PBy': (P, B, 'y', group_data, True, True, False),
        'GBf': (G, B, 'f', sub_group_data, True, False, False),
        'CBy': (C, B, 'y', group_data, False, True, True)}.items():
    mpd = MultiPortfolioData([s, b], benchmark_prices=prices[['SPY']])
    totals, active, alloc, sel, inter = mpd.compute_brinson_attribution(
        group_data=gd, time_period=periods[pt], is_exclude_interaction_term=excl, is_linked=linked, is_net=net)
    put(f'br_{key}_totals', totals.to_numpy(dtype=float))
    put_str(f'br_{key}_totals_rows', totals.index)
    put_str(f'br_{key}_totals_cols', totals.columns)
    put_df(f'br_{key}_active', active)
    put_df(f'br_{key}_alloc', alloc)
    put_df(f'br_{key}_sel', sel)
    put_df(f'br_{key}_inter', inter)
mpd = MultiPortfolioData([P, B], benchmark_prices=prices[['SPY']])
res = mpd.compute_brinson_attribution(group_data=group_data, freq='ME')
put_df('br_PBf_me_active', res[1])
put_df('br_PBf_me_alloc', res[2])
# get_brinson_inputs with a display frequency
pnl, w = C.get_brinson_inputs(time_period=periods['y'], freq='ME', is_net=True)
put_df('brin_Cy_me_pnl', pnl)
put_df('brin_Cy_me_w', w)

fnum.close()
fstr.close()
print('written', os.path.join(out, 'portfolio_report_data.txt'))
