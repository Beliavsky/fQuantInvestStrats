"""Reference outputs for the numeric options added in the *_ext modules (test/test_gaps.f90):
qis.portfolio.attribution.group_exposures (split_grouped_data, resolve_reporting_inputs),
qis.portfolio.risk.ewm_covar_risk (lookthrough_matrix), PortfolioData / MultiPortfolioData
variants (vol-adjusted turnover, freq paths of the covariance-implied risk, grouped and
look-through risk / tracking error, compute_portfolio_vars, input-weight attribution, tracking-
error table costs at freq, compute_distribution_yield), df_to_equal_weight_allocation freq /
index and qis.fx.fx_returns dated local_ccys with currency_changes.

CSV files are data/ref/gaps_*.csv; text files hold one record per line ``key n v1 ... vn``."""
import os, sys, warnings
from types import SimpleNamespace
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
from qis.portfolio.backtester import backtest_model_portfolio
from qis.portfolio.multi_portfolio_data import MultiPortfolioData
from qis.portfolio.attribution.group_exposures import split_grouped_data, resolve_reporting_inputs
from qis.portfolio.risk.ewm_covar_risk import (compute_portfolio_correlated_var_by_groups,
                                                compute_portfolio_independent_var_by_ac)
from qis.utils import df_to_weights as dtw
from qis.fx.fx_rates_data import FxRatesData
from qis.fx.fx_returns import (FxReturnType as RT, FxReturnCoordinate as CO, FxIndexNormalization,
                               FxAssetReturnsRequest, compute_fx_returns)

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
os.makedirs(out, exist_ok=True)
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
tickers = list(prices.columns)


def save(df, name):
    if isinstance(df, pd.Series):
        df = df.to_frame()
    df = df.copy()
    df.index.name = 'date'
    df.to_csv(os.path.join(out, f'gaps_{name}.csv'), float_format='%.17g', date_format='%Y-%m-%d')


class KV:
    def __init__(self, name):
        self.fh = open(os.path.join(out, f'gaps_{name}.txt'), 'w')

    def put(self, key, values):
        v = np.atleast_1d(np.asarray(values, dtype=float)).ravel()
        self.fh.write(f'{key} {len(v)} ' + ' '.join('nan' if np.isnan(x) else f'{x:.17g}' for x in v) + '\n')

    def names(self, key, names):
        self.fh.write(f'{key} {len(names)} ' + ' '.join(str(x) for x in names) + '\n')

    def close(self):
        self.fh.close()


kv = KV('kv')
rng = np.random.default_rng(11)
group_data = pd.Series(['Equity', 'Bonds', 'Commodities', 'Credit', 'Equity'], index=tickers)
group_order = ['Bonds', 'Equity', 'Credit', 'Commodities']
lookthrough = pd.DataFrame({'Credit': [0.6, 0.0], 'Bonds': [0.4, 0.3], 'EM': [0.0, 0.7]}, index=['HYG', 'EEM'])

# ---------------------------------------------------------------- backtests (as python/ref_portfolio.py)
dated_weights = pd.read_csv(os.path.join(out, 'portfolio_in_dated_weights.csv'), index_col=0, parse_dates=True)
carry = pd.read_csv(os.path.join(out, 'portfolio_in_carry.csv'), index_col=0, parse_dates=True)
cost_vec = pd.Series([0.0002, 0.0004, 0.0006, 0.0008, 0.001], index=tickers)
pc = backtest_model_portfolio(prices=prices, ticker='port_c', weights=dated_weights, weight_implementation_lag=1,
                              rebalancing_costs=cost_vec, instruments_carry=carry, constant_trade_level=100.0)
pa = backtest_model_portfolio(prices=prices, ticker='port_a', weights=[0.3, 0.3, 0.2, 0.1, 0.1],
                              rebalancing_freq='QE', rebalancing_costs=0.0005)
for p in (pc, pa):
    p.group_data = group_data
    p.group_order = group_order
tp = qis.TimePeriod('2017-01-01', '2022-12-31')

# ---------------------------------------------------------------- group_exposures
w_daily = pc.weights
split = split_grouped_data(dated_weights, group_data, None, 'Total', lookthrough_matrix=lookthrough)
kv.names('split_lt_names', list(split.keys()))
for k, (g, df) in enumerate(split.items()):
    kv.names(f'split_lt_cols_{k}', list(df.columns))
    save(df, f'split_lt_{k}')
split = split_grouped_data(dated_weights, group_data, ['Credit', 'Equity'], None, lookthrough_matrix=lookthrough)
kv.names('split_lt2_names', list(split.keys()))
for k, (g, df) in enumerate(split.items()):
    save(df, f'split_lt2_{k}')
split = split_grouped_data(dated_weights, group_data, ['Credit'], 'All')
kv.names('split_cat_names', list(split.keys()))
for k, (g, df) in enumerate(split.items()):
    kv.names(f'split_cat_cols_{k}', list(df.columns))
    save(df, f'split_cat_{k}')
# resolve_reporting_inputs: two universes, HYG labelled differently but looked through
port1 = SimpleNamespace(weights=pd.DataFrame(columns=['SPY', 'TLT', 'HYG']),
                        group_data=pd.Series(['Equity', 'Bonds', 'Credit'], index=['SPY', 'TLT', 'HYG']))
port2 = SimpleNamespace(weights=pd.DataFrame(columns=['TLT', 'GLD', 'EEM', 'HYG']),
                        group_data=pd.Series(['Bonds', 'Commodities', 'Equity', 'HighYield'],
                                             index=['TLT', 'GLD', 'EEM', 'HYG']))
lt_super = pd.concat([lookthrough, pd.DataFrame({'Credit': [0.5], 'Bonds': [0.5], 'EM': [0.0]}, index=['XYZ'])])
labels, part = resolve_reporting_inputs([port1, port2], None, lt_super)
kv.names('rri_assets', list(part.index))
kv.names('rri_groups', list(part.columns))
kv.put('rri_partition', part.to_numpy())
labels2, part2 = resolve_reporting_inputs([port1, port2], pd.Series(['E', 'B', 'C', 'X', 'Y'], index=tickers),
                                          lookthrough)
kv.names('rri2_groups', list(part2.columns))
kv.put('rri2_partition', part2.to_numpy())

# ---------------------------------------------------------------- ewm_covar_risk look-through
v = compute_portfolio_correlated_var_by_groups(prices, w_daily, group_data=group_data, lookthrough_matrix=lookthrough)
kv.names('cvar_lt_names', list(v.columns)); save(v, 'cvar_lt')
v = compute_portfolio_correlated_var_by_groups(prices, w_daily, group_data=group_data, group_order=['EM', 'Equity'],
                                               total_column=None, vol_span=20, time_period=tp,
                                               lookthrough_matrix=lookthrough)
kv.names('cvar_lt2_names', list(v.columns)); save(v, 'cvar_lt2')
iv, av = compute_portfolio_independent_var_by_ac(prices, w_daily, group_data=group_data, lookthrough_matrix=lookthrough)
kv.names('ivar_lt_names', list(av.columns)); save(iv, 'ivar_lt_inst'); save(av, 'ivar_lt')
iv, av = compute_portfolio_independent_var_by_ac(prices, w_daily, group_data=group_data, total_column=None,
                                                 group_order=['Equity'], freq='W-WED', vol_span=13,
                                                 lookthrough_matrix=lookthrough)
kv.names('ivar_lt2_names', list(av.columns)); save(av, 'ivar_lt2')

# ---------------------------------------------------------------- PortfolioData turnover
save(pc.get_turnover(is_vol_adjusted=True, roll_period=None), 'to_va')
save(pa.get_turnover(is_vol_adjusted=True, is_agg=True, roll_period=260, vol_span=20), 'to_va_agg')
save(pc.get_turnover(is_vol_adjusted=True, is_grouped=True, roll_period=None, lookthrough_matrix=lookthrough),
     'to_va_lt')
save(pc.get_turnover(freq='ME', roll_period=None), 'to_me')
save(pc.get_turnover(is_vol_adjusted=True, freq='W-WED', roll_period=4, time_period=tp, add_total=False), 'to_va_w')

# ---------------------------------------------------------------- covariance-implied risk
wret = prices.ffill().resample('W-FRI').last().pct_change()
covar_dates = pd.to_datetime(['2015-12-31', '2017-06-30', '2019-12-31', '2022-06-30'])
covar_dict = {}
for k, d in enumerate(covar_dates):
    covar_dict[d] = 52.0 * wret.loc[:d].iloc[-52:].cov(min_periods=20)
    kv.put(f'covar_{k}', covar_dict[d].to_numpy())
save(pc.compute_ex_anti_portfolio_vol_implied_by_covar(covar_dict=covar_dict, freq='ME'), 'exante_me')
save(pa.compute_ex_anti_portfolio_vol_implied_by_covar(covar_dict=covar_dict, freq='W-WED'), 'exante_w')
save(pc.compute_risk_contributions_implied_by_covar(covar_dict=covar_dict, freq='ME'), 'rc_me')
save(pc.compute_risk_contributions_implied_by_covar(covar_dict=covar_dict, freq='QE', group_data=group_data,
                                                    lookthrough_matrix=lookthrough, normalise=True), 'rc_qe_lt')
save(pc.compute_risk_contributions_implied_by_covar(covar_dict=covar_dict, lookthrough_matrix=lookthrough),
     'rc_lt')
save(pc.compute_risk_contributions_implied_by_covar(covar_dict=covar_dict, group_data=group_data,
                                                    time_period=qis.TimePeriod('2017-01-01', '2020-12-31')),
     'rc_grouped_tp')
save(pa.compute_risk_contributions_implied_by_covar(covar_dict=covar_dict, freq='ME', time_period=tp,
                                                    group_data=group_data), 'rc_me_grouped_tp')

# ---------------------------------------------------------------- compute_portfolio_vars
v, _ = pc.compute_portfolio_vars()
kv.names('pvars_names', list(v.columns)); save(v, 'pvars')
v, _ = pc.compute_portfolio_vars(lookthrough_matrix=lookthrough, vol_span=20)
kv.names('pvars_lt_names', list(v.columns)); save(v, 'pvars_lt')
v, iv = pa.compute_portfolio_vars(is_correlated=False, freq='W-WED', time_period=tp)
kv.names('pvars_ind_names', list(v.columns)); save(v, 'pvars_ind'); save(iv, 'pvars_ind_inst')

# ---------------------------------------------------------------- attribution, tracking error
save(pc.get_attribution_table_by_instrument(is_input_weights=True), 'attr_input')
mpd = SimpleNamespace(portfolio_datas=[pc, pa], covar_dict=covar_dict)
for name, kw in [('te_me', dict(freq='ME')), ('te_qe_tp', dict(freq='QE', time_period=tp, annualization_factor=4)),
                 ('te_wwed', dict(freq='W-WED', annualization_factor=52))]:
    t = MultiPortfolioData.compute_tracking_error_table(mpd, **kw)
    kv.put(name, t.reindex(tickers).to_numpy())
t = MultiPortfolioData.compute_tracking_error_implied_by_covar(mpd, is_grouped=True)
kv.names('tre_g_names', list(t.columns)); save(t, 'tre_g')
t = MultiPortfolioData.compute_tracking_error_implied_by_covar(mpd, is_grouped=True, total_column=None,
                                                              group_order=['Credit', 'Bonds'])
kv.names('tre_g2_names', list(t.columns)); save(t, 'tre_g2')
t = MultiPortfolioData.compute_tracking_error_implied_by_covar(mpd, is_grouped=True, lookthrough_matrix=lookthrough)
kv.names('tre_lt_names', list(t.columns)); save(t, 'tre_lt')

# ---------------------------------------------------------------- compute_distribution_yield
qdates = pd.date_range('2015-03-31', '2024-12-31', freq='QE')
qdates = pd.DatetimeIndex([prices.index[prices.index.get_indexer([d], method='ffill')[0]] for d in qdates])
qdates = qdates.union(pd.DatetimeIndex(['2018-06-16']))  # a Saturday: no position on that date
divs = pd.DataFrame(rng.uniform(0.2, 1.0, (len(qdates), 5)), index=qdates, columns=tickers)
divs.iloc[::3, 2] = np.nan
divs['GLD'] = np.nan
save(divs, 'in_divs')
r1, r2, r3 = pc.compute_distribution_yield(divs)
save(r1, 'dy_inst'); save(pd.concat([r2, r3], axis=1), 'dy_total')
r1, r2, r3 = pa.compute_distribution_yield(divs, div_rolling_freq='QE', div_rolling_period=4, time_period=tp)
save(r1, 'dy2_inst'); save(pd.concat([r2, r3], axis=1), 'dy2_total')

# ---------------------------------------------------------------- df_to_equal_weight_allocation
sdates = pd.bdate_range('2020-01-01', periods=60)
panel = pd.DataFrame(rng.normal(0.0, 1.0, (60, 5)), index=sdates, columns=tickers)
panel.iloc[:10, 4] = np.nan; panel.iloc[30:, 2] = np.nan; panel.iloc[17, :] = np.nan
save(panel, 'in_panel')
save(dtw.df_to_equal_weight_allocation(panel, freq='W-FRI'), 'ew_wfri')
save(dtw.df_to_equal_weight_allocation(panel, freq='ME'), 'ew_me')
idx = pd.DatetimeIndex(['2019-12-25', '2020-01-04', '2020-02-15', '2020-03-31', '2020-06-30'])
save(dtw.df_to_equal_weight_allocation(panel, index=idx), 'ew_index')

# ---------------------------------------------------------------- fx dated currency spells
spots = pd.read_csv(os.path.join(out, 'fx_in_spots.csv'), index_col=0, parse_dates=True)
rates = pd.read_csv(os.path.join(out, 'fx_in_rates.csv'), index_col=0, parse_dates=True)
fx_prices = pd.read_csv(os.path.join(out, 'fx_in_prices.csv'), index_col=0, parse_dates=True)
hpanel = pd.read_csv(os.path.join(out, 'fx_in_hedge_panel.csv'), index_col=0, parse_dates=True)
fx = FxRatesData(fx_spots=spots.copy(), domestic_rates=rates.copy())
spell_dates = pd.DatetimeIndex(['2020-01-02', '2020-06-13', '2020-09-30', '2021-03-17'])
spells = pd.DataFrame({'EQ_EUR': ['EUR', 'GBP', None, 'EUR'],
                       'BD_GBP': ['GBP', None, 'USD', None],
                       'EQ_USD': ['USD', 'USD', 'USD', 'USD'],
                       'EQ_JPY': ['JPY', None, 'CHF', 'JPY']}, index=spell_dates)
static_spells = pd.DataFrame({'EQ_EUR': ['EUR', 'EUR'], 'BD_GBP': ['GBP', None], 'EQ_USD': ['USD', 'USD'],
                              'EQ_JPY': ['JPY', 'JPY']}, index=pd.DatetimeIndex(['2020-01-03', '2020-11-21']))
fcases = [
    ('rt', spells, dict(return_type=RT.REFERENCE_TOTAL, coordinate=CO.SIMPLE, reference_ccy='USD', hedge_ratios=0.5,
                        currency_changes='mask_boundary')),
    ('lt_log_w', spells, dict(return_type=RT.LOCAL_TOTAL, coordinate=CO.LOG, frequency='W-FRI',
                              currency_changes='mask_boundary')),
    ('le_diag', spells, dict(return_type=RT.LOCAL_EXCESS, coordinate=CO.SIMPLE, diagnostics=True,
                             currency_changes='mask_boundary', zero_return_to_nan=True)),
    ('re_hp', spells, dict(return_type=RT.REFERENCE_EXCESS, coordinate=CO.SIMPLE, reference_ccy='CHF',
                           hedge_ratios=hpanel, diagnostics=True, currency_changes='mask_boundary',
                           normalization=FxIndexNormalization.compounded('ME', initial_value=100.0))),
    ('let', spells, dict(return_type=RT.LOCAL_EXCESS_TRANSLATED, coordinate=CO.SIMPLE, reference_ccy='USD',
                         currency_changes='mask_boundary')),
    ('freqs', spells, dict(return_type=RT.REFERENCE_TOTAL, coordinate=CO.SIMPLE, reference_ccy='USD',
                           hedge_ratios=pd.Series({'EQ_EUR': 0.7, 'BD_GBP': 1.0, 'EQ_USD': 0.5, 'EQ_JPY': 0.3}),
                           frequency=pd.Series({'EQ_EUR': 'ME', 'BD_GBP': 'QE', 'EQ_USD': 'ME', 'EQ_JPY': 'QE'}),
                           currency_changes='mask_boundary')),
    ('reject_static', static_spells, dict(return_type=RT.REFERENCE_TOTAL, coordinate=CO.SIMPLE, reference_ccy='EUR',
                                          hedge_ratios=0.25)),
]
with open(os.path.join(out, 'gaps_fx_cases.txt'), 'w') as fh:
    for name, sp, kw in fcases:
        res = compute_fx_returns(fx, FxAssetReturnsRequest(prices=fx_prices, local_ccys=sp, **kw))
        fh.write(f'{name} {len(res)} ' + ' '.join(res.keys()) + '\n')
        for freq, r in res.items():
            tag = f'{name}_{freq}'
            save(r.values, f'fx_{tag}_values')
            save(r.opening_hedge_ratios, f'fx_{tag}_hedges')
            codes = r.local_ccys.fillna('-')
            codes.index.name = 'date'
            codes.to_csv(os.path.join(out, f'gaps_fx_{tag}_ccys.txt'), sep=' ', header=False,
                         date_format='%Y-%m-%d')
            for k, dv in r.diagnostics.items():
                save(dv, f'fx_{tag}_diag_{k}')
            if r.synthetic_index is not None:
                save(r.synthetic_index, f'fx_{tag}_index')
# the reject policy refuses a currency change
try:
    compute_fx_returns(fx, FxAssetReturnsRequest(prices=fx_prices, local_ccys=spells, return_type=RT.LOCAL_TOTAL,
                                                 coordinate=CO.SIMPLE))
    kv.put('reject_raises', 0.0)
except ValueError:
    kv.put('reject_raises', 1.0)
kv.close()
print('ok')
