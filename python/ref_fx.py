"""Reference outputs of qis.fx (fx_rates_data, cash_index, fx_hedging, fx_returns) and
qis.portfolio.fx_accounting / fx_liquidity for test/test_fx.f90.
Inputs are synthetic and offline; inputs and references are written to data/ref/fx_*."""
import os, sys, warnings
from dataclasses import replace
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.fx.fx_rates_data import FxRatesData, load_fx_rates_data
from qis.fx.cash_index import compute_monthly_cash_index
from qis.fx import fx_hedging as fh
from qis.fx.fx_returns import (FxReturnType as RT, FxReturnCoordinate as CO, FxCashAccrual,
                               FxCashPolicy, FxIndexNormalization, FxAssetReturnsRequest,
                               FxCurrencyReturnsRequest, compute_fx_returns)
from qis.portfolio.fx_accounting import FxAccountSpec, backtest_fx_account
from qis.portfolio.fx_liquidity import compute_fx_liquidity

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'ref')
os.makedirs(out, exist_ok=True)


def save(df, name):
    if isinstance(df, pd.Series):
        df = df.to_frame()
    df = df.copy()
    df.index.name = 'date'
    df.to_csv(os.path.join(out, 'fx_' + name + '.csv'), float_format='%.17g', date_format='%Y-%m-%d')


def num(x):
    return 'NaN' if pd.isna(x) else f'{float(x):.17g}'


def ns(t):
    return '-9223372036854775807' if pd.isna(t) else str(pd.Timestamp(t).value)


# ---------------------------------------------------------------- synthetic market
rng = np.random.default_rng(7)
bdays = pd.bdate_range('2020-01-01', '2021-12-31')
keep = rng.random(len(bdays)) > 0.04          # irregular holidays
sdates = bdays[keep]
ccys = ['USD', 'EUR', 'GBP', 'JPY', 'CHF']
start = {'EUR': 1.10, 'GBP': 1.30, 'JPY': 0.0091, 'CHF': 1.03}
spots = pd.DataFrame(index=sdates, columns=ccys, dtype=float)
spots['USD'] = 1.0
for c in ccys[1:]:
    spots[c] = start[c] * np.exp(np.cumsum(0.006 * rng.standard_normal(len(sdates))))
spots.iloc[:6, ccys.index('GBP')] = np.nan     # GBP spot starts later
spots.iloc[100:103, ccys.index('CHF')] = np.nan  # interior gap
# rates: weekly Wednesday fixings plus some weekend (off-grid) updates
rdates = pd.date_range('2019-12-04', '2021-12-31', freq='W-WED')
extra = pd.DatetimeIndex(['2020-03-14', '2020-06-27', '2021-02-06', '2021-09-18'])
rdates = rdates.union(extra)
rates = pd.DataFrame(index=rdates, columns=ccys, dtype=float)
base = {'USD': 0.015, 'EUR': -0.004, 'GBP': 0.007, 'JPY': -0.001, 'CHF': -0.0075}
for c in ccys:
    rates[c] = base[c] + np.cumsum(0.0006 * rng.standard_normal(len(rdates)))
rates.loc[rates.index < '2020-03-01', 'JPY'] = np.nan   # JPY rate known later
# write raw inputs (spots rows shuffled to exercise the chronological sort)
perm = np.arange(len(spots))
perm[[10, 11, 12]] = perm[[12, 10, 11]]
save(spots.iloc[perm], 'in_spots')
save(rates, 'in_rates')
fx = FxRatesData(fx_spots=spots.iloc[perm].copy(), domestic_rates=rates.copy())
save(fx.fx_spots, 'data_spots')
save(fx.domestic_rates, 'data_rates')

# asset prices on a subset of spot dates with gaps
pdates = sdates[(sdates >= '2020-01-15')]
pdates = pdates[rng.random(len(pdates)) > 0.05]
assets = ['EQ_EUR', 'BD_GBP', 'EQ_USD', 'EQ_JPY']
local_ccys = pd.Series({'EQ_EUR': 'EUR', 'BD_GBP': 'GBP', 'EQ_USD': 'USD', 'EQ_JPY': 'JPY'})
prices = pd.DataFrame(index=pdates, columns=assets, dtype=float)
for k, a in enumerate(assets):
    prices[a] = 100.0 * np.exp(np.cumsum(0.0003 + (0.004 + 0.004 * k) * rng.standard_normal(len(pdates))))
prices.iloc[40:43, 0] = np.nan
prices.iloc[200, 2] = np.nan
save(prices, 'in_prices')

# ---------------------------------------------------------------- FxRatesData methods
save(fx.get_local_to_reference_fx_rate('EUR', 'CHF'), 'cross_eur_chf')
save(fx.get_local_rate('ME', 'EUR', annualise=True), 'local_rate_me_ann')
save(fx.get_local_rate('ME', 'GBP', annualise=False), 'local_rate_me')
save(fx.get_local_rate('W-FRI', 'JPY', annualise=False), 'local_rate_wfri_jpy')
save(fx.get_forward_rate_for_local_ccy('EUR', 'USD', freq='ME'), 'fwd_eur_usd_me')
save(fx.get_forward_rate_for_local_ccy('GBP', 'CHF', freq='QE', is_log_returns=True), 'fwd_gbp_chf_qe_log')
pd_q = pd.date_range('2020-02-15', '2021-11-15', freq='MS') + pd.Timedelta(days=14)
save(pd.Series(0.0, index=pd_q), 'in_period_dates')
save(fx.get_forward_rate_for_local_ccy('JPY', 'USD', period_dates=pd_q), 'fwd_jpy_usd_custom')
cash_dates = pd.DatetimeIndex(['2020-01-02', '2020-01-31', '2020-02-20', '2020-03-31', '2020-04-02',
                               '2020-07-04', '2020-12-31', '2021-06-30', '2021-12-31'])
cash = pd.DataFrame({f'lag{lag}': fx.get_period_cash_returns(cash_dates, 'JPY', quote_lag=lag)
                     for lag in (0, 1, 2)})
cash['log1'] = fx.get_period_cash_returns(cash_dates, 'EUR', quote_lag=1, is_log_returns=True)
save(cash, 'period_cash')
save(fx.build_local_cash_nav('EUR', freq='B'), 'cash_nav_eur_b')
save(fx.build_local_cash_nav('JPY', freq='W-FRI'), 'cash_nav_jpy_wfri')
save(fx.build_cross_fx_cash_nav('EUR', 'USD'), 'cross_cash_nav_eur_usd')
save(fx.build_cross_fx_cash_nav('GBP', 'CHF', freq='B', output_freq='QE'), 'cross_cash_nav_gbp_chf_qe')
save(fx.fetch_local_rates(local_ccys, freq='ME'), 'fetch_local_rates')
save(fx.fetch_local_rates(local_ccys, freq='QE', annualise=True), 'fetch_local_rates_ann')
mci_dates = pd.DatetimeIndex(sdates[::7])
save(pd.DataFrame({c: compute_monthly_cash_index(fx, c, mci_dates) for c in ['USD', 'JPY', 'GBP']}),
     'monthly_cash_index')

# load_fx_rates_data with a stale GBp mapping
ld_sp = spots.iloc[:30].copy()
ld_sp['GBp'] = ld_sp['GBP']
ld_sp.index.name = 'date'
ld_sp.to_csv(os.path.join(out, 'fx_load_fx_spots.csv'), float_format='%.17g', date_format='%Y-%m-%d')
ld_r = rates.iloc[:8].copy()
ld_r.index.name = 'date'
ld_r.to_csv(os.path.join(out, 'fx_load_domestic_rates.csv'), float_format='%.17g', date_format='%Y-%m-%d')
l_sp, l_r = load_fx_rates_data(out, file_name='fx_load')
save(l_sp, 'load_spots_out')

# ---------------------------------------------------------------- fx_hedging
eq = prices['EQ_EUR']
cross = fx.get_local_to_reference_fx_rate('EUR', 'USD')
for name, freq, lg in [('me', 'ME', False), ('wfri_log', 'W-FRI', True)]:
    lr, fr = fh.compute_local_and_fx_return(eq, cross, freq=freq, is_log_returns=lg)
    save(pd.DataFrame({'local': lr, 'fx': fr}), f'local_and_fx_{name}')
fwd = fx.get_forward_rate_for_local_ccy('EUR', 'USD', freq='ME')
fwd_log = fx.get_forward_rate_for_local_ccy('EUR', 'USD', freq='ME', is_log_returns=True)
nav, ret = fh.compute_performance_of_local_ccy_asset_in_reference_ccy(eq, cross, fwd, 0.5, freq='ME')
save(pd.DataFrame({'nav': nav, 'ret': ret}), 'perf_h05')
hser = pd.Series(np.linspace(0.0, 1.0, 9), index=pd.date_range('2020-01-20', periods=9, freq='75D'))
save(hser, 'in_hedge_series')
nav, ret = fh.compute_performance_of_local_ccy_asset_in_reference_ccy(eq, cross, fwd_log, hser, freq='ME',
                                                                      is_log_returns=True)
save(pd.DataFrame({'nav': nav, 'ret': ret}), 'perf_hser_log')
vol, beta = fh.compute_fx_vol_beta(eq, cross, freq='ME', span=12)
save(pd.DataFrame({'vol': vol, 'beta': beta}), 'vol_beta')
oh, mc, bh = fh.compute_fx_optimal_hedge(eq, cross, fwd, freq='ME', span=12)
save(pd.DataFrame({'opt': oh, 'maxc': mc, 'beta': bh}), 'optimal_hedge')
oh, mc, bh = fh.compute_fx_optimal_hedge(eq, cross, fwd, freq='ME', span=6, risk_aversion_lambda=2.0,
                                         min_max_hedge=None)
save(pd.DataFrame({'opt': oh, 'maxc': mc, 'beta': bh}), 'optimal_hedge_noclip')
aligned = fh.get_aligned_fx_spots(prices, local_ccys, spots, quote_currency='USD')
save(aligned, 'aligned_spots')
aligned_b = fh.get_aligned_fx_spots(prices.iloc[:30], local_ccys, spots.iloc[8:], quote_currency='USD',
                                    bfill_fx=True)
save(aligned_b, 'aligned_spots_bfill')
save(fh.compute_futures_fx_adjusted_returns(prices, aligned), 'futures_adj')
save(fh.compute_futures_fx_adjusted_returns(prices, aligned, periods=5, is_log_returns=True), 'futures_adj_log5')
save(fh.compute_cash_fx_adjusted_returns(prices, aligned), 'cash_adj')
save(fh.compute_cash_fx_adjusted_returns(prices, aligned, periods=3, is_log_returns=True), 'cash_adj_log3')

# ---------------------------------------------------------------- compute_fx_returns
hpanel = pd.DataFrame({'EQ_EUR': [0.5, np.nan, 1.0, 0.25], 'BD_GBP': [1.0, 0.8, np.nan, 0.6],
                       'EQ_USD': [0.0, 0.3, 0.3, 0.3], 'EQ_JPY': [0.2, 0.4, 0.6, 0.8]},
                      index=pd.DatetimeIndex(['2020-01-10', '2020-05-16', '2020-11-03', '2021-06-12']))
save(hpanel, 'in_hedge_panel')
hassets = pd.Series({'EQ_EUR': 0.7, 'BD_GBP': 1.0, 'EQ_USD': 0.5, 'EQ_JPY': 0.3})
cases = []


def add(name, **kw):
    cases.append((name, kw))


add('lt_simple', return_type=RT.LOCAL_TOTAL, coordinate=CO.SIMPLE)
add('lt_log_qe', return_type=RT.LOCAL_TOTAL, coordinate=CO.LOG, frequency='QE')
add('le_simple', return_type=RT.LOCAL_EXCESS, coordinate=CO.SIMPLE)
add('le_crs', return_type=RT.LOCAL_EXCESS, coordinate=CO.CASH_RELATIVE_SIMPLE)
add('le_log_lag0', return_type=RT.LOCAL_EXCESS, coordinate=CO.LOG, cash_policy=FxCashPolicy(quote_lag=0))
add('le_monthly_wfri', return_type=RT.LOCAL_EXCESS, coordinate=CO.SIMPLE, frequency='W-FRI',
    cash_policy=FxCashPolicy(accrual=FxCashAccrual.MONTHLY_INDEX))
add('rt_h0', return_type=RT.REFERENCE_TOTAL, coordinate=CO.SIMPLE, reference_ccy='USD')
add('rt_h05_log', return_type=RT.REFERENCE_TOTAL, coordinate=CO.LOG, reference_ccy='USD', hedge_ratios=0.5)
add('rt_hassets_chf', return_type=RT.REFERENCE_TOTAL, coordinate=CO.SIMPLE, reference_ccy='CHF',
    hedge_ratios=hassets, diagnostics=True)
add('re_hpanel', return_type=RT.REFERENCE_EXCESS, coordinate=CO.SIMPLE, reference_ccy='USD',
    hedge_ratios=hpanel, diagnostics=True)
add('re_crs_eur', return_type=RT.REFERENCE_EXCESS, coordinate=CO.CASH_RELATIVE_SIMPLE, reference_ccy='EUR',
    hedge_ratios=1.0, frequency='QE')
add('re_log_monthly', return_type=RT.REFERENCE_EXCESS, coordinate=CO.LOG, reference_ccy='GBP',
    hedge_ratios=0.25, cash_policy=FxCashPolicy(accrual=FxCashAccrual.MONTHLY_INDEX), diagnostics=True)
add('let_usd', return_type=RT.LOCAL_EXCESS_TRANSLATED, coordinate=CO.SIMPLE, reference_ccy='USD',
    zero_return_to_nan=True)
add('rt_freqs', return_type=RT.REFERENCE_TOTAL, coordinate=CO.SIMPLE, reference_ccy='USD', hedge_ratios=0.5,
    frequency=pd.Series({'EQ_EUR': 'ME', 'BD_GBP': 'QE', 'EQ_USD': 'ME', 'EQ_JPY': 'W-FRI'}))
norm_c = FxIndexNormalization.compounded('ME', initial_value=100.0)
norm_f = FxIndexNormalization(initial_value=50.0, notional_to_capital=2.0, notional_rule='fixed',
                              settlement_frequency='ME', reinvestment='none', cash_treatment='as_returned',
                              missing_returns='stop')
add('rt_norm', return_type=RT.REFERENCE_TOTAL, coordinate=CO.LOG, reference_ccy='USD', hedge_ratios=0.5,
    normalization=norm_c)
add('le_norm_fixed', return_type=RT.LOCAL_EXCESS, coordinate=CO.SIMPLE, normalization=norm_f)
with open(os.path.join(out, 'fx_returns_cases.txt'), 'w') as f:
    for name, kw in cases:
        req = FxAssetReturnsRequest(prices=prices, local_ccys=local_ccys, **kw)
        res = compute_fx_returns(fx, req)
        f.write(f'{name} {len(res)} ' + ' '.join(res.keys()) + '\n')
        for freq, r in res.items():
            tag = f'{name}_{freq}'
            save(r.values, f'ret_{tag}_values')
            save(r.opening_hedge_ratios, f'ret_{tag}_hedges')
            for k, v in r.diagnostics.items():
                save(v, f'ret_{tag}_diag_{k}')
            if r.synthetic_index is not None:
                save(r.synthetic_index, f'ret_{tag}_index')
# currency requests
ccases = [('spot_simple', dict(return_type=RT.FX_SPOT, coordinate=CO.SIMPLE, diagnostics=True)),
          ('spot_log_qe', dict(return_type=RT.FX_SPOT, coordinate=CO.LOG, frequency='QE')),
          ('fwd_me', dict(return_type=RT.FX_FORWARD, diagnostics=True)),
          ('fwd_wfri_norm', dict(return_type=RT.FX_FORWARD, frequency='W-FRI',
                                 normalization=FxIndexNormalization.compounded('W-FRI', missing_returns='stop')))]
for name, kw in ccases:
    req = FxCurrencyReturnsRequest(currencies=('EUR', 'GBP', 'JPY'), reference_ccy='CHF', **kw)
    r = compute_fx_returns(fx, req)[req.frequency]
    save(r.values, f'cret_{name}_values')
    for k, v in r.diagnostics.items():
        save(v, f'cret_{name}_diag_{k}')
    if r.synthetic_index is not None:
        save(r.synthetic_index, f'cret_{name}_index')
# an explicit to_index with a fixed-notional skip normalization
r = compute_fx_returns(fx, FxAssetReturnsRequest(prices=prices, local_ccys=local_ccys,
                       return_type=RT.REFERENCE_TOTAL, coordinate=CO.SIMPLE, reference_ccy='USD'))['ME']
save(r.to_index(replace(norm_f, missing_returns='skip')), 'ret_to_index_fixed_skip')

# ---------------------------------------------------------------- backtest_fx_account
COLS = ['trade_date', 'fixing_date', 'settlement_date', 'currency', 'notional_weight', 'notional_basis']
adates = pd.DatetimeIndex(sdates[(sdates >= '2021-01-04') & (sdates <= '2021-04-30')])
aprices = prices.reindex(adates).ffill().bfill()[['EQ_EUR', 'BD_GBP', 'EQ_USD']]
accys = local_ccys[aprices.columns]
afx = FxRatesData(spots.copy(), rates.copy())
observed = afx.fx_spots.notna().reindex(adates)
tw_dates = adates[[0, 15, 40, 60]]
tw = pd.DataFrame([[0.6, 0.3, 0.2], [0.8, -0.2, 0.1], [0.0, 0.4, 0.5], [0.5, 0.5, -0.1]],
                  index=tw_dates, columns=aprices.columns)
fwds = pd.DataFrame([[adates[0], adates[20], adates[22], 'EUR', -1.0, 'asset_currency_value'],
                     [adates[5], adates[30], adates[30], 'GBP', 0.5, 'capital'],
                     [adates[20], adates[50], adates[55], 'EUR', -0.8, 'asset_currency_value'],
                     [adates[40], adates[-1], adates[-1] + pd.Timedelta(days=10), 'JPY', 0.3, 'capital'],
                     [adates[45], adates[70], adates[75], 'CHF', -0.4, 'capital']],
                    columns=COLS, index=['f1', 'f2', 'f3', 'f4', 'f5'])
settle = adates[[10, 30, 50]]
save(aprices, 'acc_in_prices')
save(tw, 'acc_in_weights')
acc_cases = {
    'local_fixed': dict(spec=FxAccountSpec('USD', 1000.0, 'local', 'fixed', 'reference'),
                        local_settlement_dates=settle, forwards=fwds),
    'local_nav_chf': dict(spec=FxAccountSpec('CHF', 500.0, 'local', 'current_nav', 'reference'),
                          local_settlement_dates=pd.DatetimeIndex([]), forwards=fwds.iloc[:4]),
    'ref_nav_zero': dict(spec=FxAccountSpec('USD', 1000.0, 'reference', 'current_nav', 'zero'),
                         local_settlement_dates=pd.DatetimeIndex([]), forwards=fwds),
    'ref_fixed_nofwd': dict(spec=FxAccountSpec('EUR', 2000.0, 'reference', 'fixed', 'reference'),
                            local_settlement_dates=pd.DatetimeIndex([]), forwards=None),
}
# carry valuation case: some unobserved spots/prices on non-trading dates
obs2 = observed.copy()
obs2.iloc[[3, 4, 25], obs2.columns.get_loc('GBP')] = False
obs2.iloc[[33], obs2.columns.get_loc('EUR')] = False
aprices2 = aprices.copy()
aprices2.iloc[[7, 8], 1] = np.nan
acc_cases['carry'] = dict(spec=FxAccountSpec('USD', 1000.0, 'local', 'fixed', 'reference',
                                             missing_quotes='carry_valuation'),
                          local_settlement_dates=settle, forwards=fwds, spot_is_observed=obs2,
                          local_prices=aprices2)
save(obs2.astype(int), 'acc_in_observed2')
save(aprices2, 'acc_in_prices2')
with open(os.path.join(out, 'fx_acc_in_forwards.txt'), 'w') as f:
    for i, row in fwds.iterrows():
        f.write(f"{i} {row.trade_date.date()} {row.fixing_date.date()} {row.settlement_date.date()} "
                f"{row.currency} {row.notional_weight!r} {row.notional_basis}\n")
books = {}
for name, kw in acc_cases.items():
    kw = dict(kw)
    lp = kw.pop('local_prices', aprices)
    obs = kw.pop('spot_is_observed', observed)
    res = backtest_fx_account(lp, accys, tw, afx, spot_is_observed=obs, **kw)
    books[name] = res
    save(res.accounts, f'acc_{name}_accounts')
    save(res.pnl, f'acc_{name}_pnl')
    save(res.cash_flows, f'acc_{name}_flows')
    save(res.asset_units, f'acc_{name}_units')
    save(res.local_balances, f'acc_{name}_loans')
    save(res.diagnostics.astype(float), f'acc_{name}_diag')
    if len(res.contract_values.columns):
        save(res.contract_values, f'acc_{name}_marks')
    with open(os.path.join(out, f'fx_acc_{name}_contracts.txt'), 'w') as f:
        c = res.contracts
        f.write(f'{len(c)}\n')
        for i, row in c.iterrows():
            f.write(f"{i} {num(row.reference_notional)} {num(row.local_quantity)} {num(row.strike)} "
                    f"{num(row.fixed_payoff)} {int(bool(row.paid))}\n")


# ---------------------------------------------------------------- compute_fx_liquidity
def write_liq(name, res):
    t = res.reconciliation
    with open(os.path.join(out, f'fx_liq_{name}.txt'), 'w') as f:
        f.write(f'{len(t)} {len(t.columns)}\n')
        f.write(' '.join(t.columns) + '\n')
        for (at, c, a), row in t.iterrows():
            f.write(f'{ns(at)} {c} {a} ' + ' '.join(num(v) for v in row.to_numpy()) + '\n')
        s = res.summary
        f.write(f'{len(s)}\n')
        for (c, a), row in s.iterrows():
            f.write(f'{c} {a} {num(row.minimum_free_cash)} {num(row.peak_shortfall)} {ns(row.binding_cutoff)}\n')
        s = res.currency_summary
        f.write(f'{len(s)}\n')
        for c, row in s.iterrows():
            f.write(f'{c} {num(row.minimum_free_cash)} {num(row.peak_shortfall)} {ns(row.binding_cutoff)}\n')


def small_account(capital, spot, targets, notional_basis):
    """examples/fx/fx_collateral_liquidity.py: a short EUR forward at zero rates."""
    dates = targets.index.union(spot.index)
    assets_ = pd.DataFrame(100.0, index=dates, columns=targets.columns)
    ccys_ = pd.Series('EUR', index=assets_.columns, dtype=object)
    spots_ = pd.DataFrame({'EUR': spot, 'USD': 1.0}, index=dates)
    fx_ = FxRatesData(spots_, pd.DataFrame(0.0, index=dates, columns=spots_.columns))
    forwards = pd.DataFrame([dict(trade_date=dates[0], fixing_date=dates[2], settlement_date=dates[-1],
                                  currency='EUR', notional_weight=-1.0, notional_basis=notional_basis)],
                            index=['EUR_hedge'])
    return backtest_fx_account(assets_, ccys_, targets, fx_,
                               spec=FxAccountSpec('USD', capital, 'reference', 'fixed', 'zero'),
                               local_settlement_dates=pd.DatetimeIndex([]), spot_is_observed=spots_.notna(),
                               forwards=forwards)


H = pd.Timedelta(hours=1)
ldates = pd.date_range('2025-02-03', periods=5)
# case 1: initial margin on a capital-sized short forward
margin_book = small_account(50_000.0, pd.Series(1.0, index=ldates), pd.DataFrame(index=ldates[:1]), 'capital')
coll = 0.05 * abs(margin_book.contracts.loc['EUR_hedge', 'reference_notional'])
flows1 = pd.DataFrame([(ldates[1] + 10 * H, 'USD', 'Treasury', 'initial_margin', coll),
                       (ldates[-1] + 16 * H, 'USD', 'Treasury', 'initial_margin', -coll)],
                      columns=['at', 'currency', 'agreement', 'kind', 'amount'])
write_liq('margin', compute_fx_liquidity(margin_book, flows1))
# case 2: principal hedge cash call with settled VM and deferred equity cash
capital = 8_750_000.0
targets = pd.DataFrame({'EUR_equity': 8_000_000.0 / capital}, index=ldates[[0, 1]])
book = small_account(capital, pd.Series([1.0, 1.15, 1.15, 1.15, 1.15], index=ldates), targets,
                     'asset_currency_value')
vm = pd.DataFrame([dict(at=ldates[1] + 10 * H, currency='USD', agreement='Treasury', kind='settled_vm',
                        amount=-1_200_000.0, contract_id='EUR_hedge')])
timings = pd.DataFrame({'equity_trades': ldates[[0, 3]] + 15 * H}, index=ldates[[0, 1]])
write_liq('hedge', compute_fx_liquidity(book, vm, ledger_flow_times=timings))
# case 3: multi-agreement book from the local_fixed account with collateral and opening cash
lb = books['local_fixed']
d = adates
flows3 = pd.DataFrame([
    (d[2] + 9 * H, 'USD', 'Treasury', 'initial_margin', 60.0, None),
    (d[3] + 11 * H, 'USD', 'CSA1', 'collateralised_vm', 80.0, None),
    (d[6], 'EUR', 'Treasury', 'cash_flow', -20.0, None),
    (d[8] + 12 * H, 'USD', 'CSA1', 'funding', 150.0, None),
    (d[12] + 13 * H, 'USD', 'CSA1', 'received_vm', 25.0, None),
    (d[18] + 13 * H, 'USD', 'CSA1', 'settled_vm', -30.0, 'f2'),
    (d[25] + 8 * H, 'USD', 'CSA1', 'collateralised_vm', -50.0, None),
    (d[26] + 14 * H, 'USD', 'Treasury', 'initial_margin', -60.0, None),
    (d[40] + 9 * H, 'USD', 'CSA1', 'received_vm', -25.0, None),
], columns=['at', 'currency', 'agreement', 'kind', 'amount', 'contract_id'])
collateral3 = pd.DataFrame([
    (d[3], 'USD', 'CSA1', 40.0, 0.1, True),
    (d[3], 'USD', 'CSA1', 100.0, 0.5, False),
    (d[10] + 10 * H, 'USD', 'CSA1', 20.0, 0.0, True),
    (d[2] + 8 * H, 'USD', 'Treasury', 100.0, 0.2, True),
], columns=['at', 'currency', 'agreement', 'value', 'haircut', 'eligible'])
opening3 = pd.Series([700.0, 300.0, 50.0], index=pd.MultiIndex.from_tuples(
    [('USD', 'Treasury'), ('USD', 'CSA1'), ('EUR', 'Treasury')]))
terms3 = pd.DataFrame({'agreement': ['Treasury', 'CSA1', 'CSA1', 'Treasury', 'Treasury'],
                       'settlement_at': [pd.NaT, d[30] + 14 * H, pd.NaT, pd.NaT, d[75] + 7 * H]},
                      index=['f1', 'f2', 'f3', 'f4', 'f5'])
cutoffs3 = pd.DatetimeIndex([d[5] + 12 * H, d[33] + 6 * H])
write_liq('multi', compute_fx_liquidity(lb, flows3, collateral=collateral3, opening_cash=opening3,
                                        contract_terms=terms3, payment_cutoffs=cutoffs3))
# case 4: reference-financed NAV-sized book with deferred equity trade cash
rb = books['ref_nav_zero']
timings4 = pd.DataFrame({'equity_trades': [d[0] + 15 * H, d[17] + 10 * H, pd.NaT, d[-1] + 2 * 24 * H]},
                        index=tw_dates)
write_liq('deferred', compute_fx_liquidity(rb, None, ledger_agreement='Ops', ledger_flow_times=timings4))
print('done')
