"""Reference values from qis for the Fortran regression / inference tests
(test/test_regression.f90 and test/test_inference.f90).

Inputs are derived from data/prices.csv and written to data/ref/inference_returns_d.csv and
inference_returns_m.csv; reference outputs go to data/ref/inference_regression.txt and
inference_tests.txt as lines 'key n v1 ... vn' (arrays of 2-D results flattened in Fortran
column order), plus the synthetic paired-signal panel and its recorded bootstrap weights."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from qis.utils import regression as reg
from qis.utils.hac_intercept_prewhitening import estimate_prewhitened_intercepts
from qis.utils.rolling_regression import estimate_rolling_hac_regression
from qis.perfstats.multiple_testing import adjust_pvalues, MultipleTestingMethod
from qis.perfstats.sharpe_inference import sharpe_ratio_test, sharpe_difference_test, SharpeInference
from qis.perfstats.tail_risk import compute_cvar
import qis.perfstats.paired_signal_inference as psi
from qis.models.unsmoothing.dimson_beta import estimate_dimson_beta

root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
out = os.path.join(root, 'data', 'ref')
os.makedirs(out, exist_ok=True)

prices = pd.read_csv(os.path.join(root, 'data', 'prices.csv'), index_col=0, parse_dates=True)
rd = prices.pct_change(fill_method=None)
rm = prices.resample('ME').last().pct_change(fill_method=None)
rd.to_csv(os.path.join(out, 'inference_returns_d.csv'), float_format='%.17g', date_format='%Y-%m-%d')
rm.to_csv(os.path.join(out, 'inference_returns_m.csv'), float_format='%.17g', date_format='%Y-%m-%d')
mc = rm.dropna()

lines = []


def put(key, values):
    v = np.atleast_1d(np.asarray(values, dtype=float)).ravel(order='F')
    lines.append(f'{key} {len(v)} ' + ' '.join('%.17g' % x for x in v))


def fl(df):
    return np.asarray(df, dtype=float).ravel(order='F')


# ---------------------------------------------------------------- OLS
for o in (1, 2, 3):
    for fi in (True, False):
        m = reg.fit_ols(x=rd.SPY, y=rd.TLT, order=o, fit_intercept=fi)
        key = f'ols_o{o}_fi{int(fi)}'
        put(key + '_params', m.params)
        put(key + '_bse', m.bse)
        put(key + '_tvalues', m.tvalues)
        put(key + '_pvalues', m.pvalues)
        put(key + '_stats', [m.nobs, m.df_resid, m.df_model, m.ssr, m.rsquared, m.rsquared_adj,
                             m.fvalue, m.f_pvalue, m.centered_tss, m.ess])
        ci = np.asarray(m.conf_int(alpha=0.1))
        put(key + '_ci_lower', ci[:, 0])
        put(key + '_ci_upper', ci[:, 1])
        for lags, corr in ((5, True), (0, False)):
            hac = m.get_robustcov_results(cov_type='HAC', maxlags=lags, use_correction=corr, use_t=False)
            put(key + f'_hac{lags}_bse', hac.bse)

for col in ('TLT', 'GLD', 'HYG', 'EEM'):
    for o in (0, 1, 2, 3, 4):
        for fi in (True, False):
            put(f'ab_{col}_o{o}_fi{int(fi)}', reg.estimate_ols_alpha_beta(x=rd.SPY, y=rd[col], order=o, fit_intercept=fi))
x_const = np.ones(50); y_r = np.linspace(-1, 1, 50) ** 3
put('ab_const_x', reg.estimate_ols_alpha_beta(x=x_const, y=y_r))
put('ab_zero_x', reg.estimate_ols_alpha_beta(x=np.zeros(50), y=y_r))
put('ab_one_obs', reg.estimate_ols_alpha_beta(x=np.array([1.0, np.nan]), y=np.array([2.0, 1.0])))

for col in ('TLT', 'GLD', 'HYG', 'EEM'):
    for lags in (0, 3, 12):
        r = reg.estimate_ols_alpha_beta_hac(x=rm.SPY, y=rm[col], hac_lags=lags, confidence_level=0.9)
        put(f'abhac_{col}_l{lags}', [r.alpha, r.beta, r.r_squared, r.alpha_pvalue, r.alpha_hac_se,
                                    *r.alpha_confidence_interval])

# ---------------------------------------------------------------- joint HAC regression
cases = {
    'hr1': dict(y=rm[['TLT', 'GLD', 'HYG']], x=rm[['SPY', 'EEM']], span=None, hac_lags=3),
    'hr2': dict(y=rm[['TLT', 'GLD', 'HYG']], x=rm[['SPY', 'EEM']], span=24.0, hac_lags=3, confidence_level=0.9),
    'hr3': dict(y=rm[['TLT', 'GLD']], x=None, span=12.0, hac_lags=200),
    'hr4': dict(y=rd[['SPY', 'GLD']], x=None, span=None, hac_lags=5),
}
for key, kw in cases.items():
    r = reg.estimate_hac_regression(**kw)
    put(key + '_coef', fl(r.coefficients))
    put(key + '_se', fl(r.hac_se))
    put(key + '_pv', fl(r.pvalues))
    put(key + '_lo', fl(r.confidence_lower))
    put(key + '_hi', fl(r.confidence_upper))
    put(key + '_cov', fl(r.parameter_covariance))
    put(key + '_r2', r.r_squared)
    put(key + '_w', r.weights)
    put(key + '_meta', [r.nobs, r.effective_nobs, r.hac_lags,
                        np.nan if r.ewm_lambda is None else r.ewm_lambda])

for key, (y, lags, cl) in {'hm1': (rd.SPY, 5, 0.95), 'hm2': (rm.GLD, 3, 0.9), 'hm3': (rm.EEM, 500, 0.95)}.items():
    r = reg.estimate_hac_mean(y.to_numpy(), hac_lags=lags, confidence_level=cl)
    put(key, [r.mean, r.hac_se, r.pvalue, *r.confidence_interval, r.nobs])

r = reg.estimate_ewma_alpha_beta_hac(x=rm.SPY, y=rm[['TLT', 'GLD']], span=36.0, hac_lags=3)
put('ewab', np.concatenate([r.alpha, r.beta, r.r_squared, r.alpha_pvalue, r.alpha_hac_se,
                            r.alpha_confidence_interval['Lower'], r.alpha_confidence_interval['Upper']]))
put('ewab_cov', fl(r.parameter_covariance))
put('ewab_meta', [r.nobs, r.effective_nobs, r.hac_lags, r.ewm_lambda])

put('nw_lags', [reg.newey_west_lag_rule(n) for n in (1, 24, 99, 100, 500, 2608, 10000)])

actual = mc.TLT
pred = 0.5 * mc.TLT + 0.3 * mc.SPY + 0.001
bench = 0.2 * mc.GLD
wts = pd.Series(np.linspace(0.5, 1.5, len(mc)), index=mc.index)
put('pr2', [reg.prediction_r_squared(actual, pred),
            reg.prediction_r_squared(actual, pred, benchmark=0.002),
            reg.prediction_r_squared(actual, pred, benchmark=bench),
            reg.prediction_r_squared(actual, pred, weights=wts),
            reg.prediction_r_squared(actual, pred, benchmark=bench, weights=wts)])

# ---------------------------------------------------------------- prewhitened intercepts
for key, kw in {'pw1': dict(y=mc[['TLT', 'GLD']], x=mc[['SPY']], hac_lags=3),
                'pw2': dict(y=mc[['TLT', 'GLD', 'EEM']], x=None, hac_lags=2, confidence_level=0.9),
                'pw3': dict(y=mc[['HYG']], x=mc[['SPY', 'EEM']], hac_lags=0)}.items():
    r = estimate_prewhitened_intercepts(**kw)
    t = r.table
    for c in t.columns:
        put(f'{key}_{c}', t[c])
    put(key + '_influence', fl(r.influence))
    put(key + '_innovations', fl(r.innovations))
    put(key + '_meta', [r.nobs, r.n_parameters, r.hac_lags])

# ---------------------------------------------------------------- rolling regression
for key, kw in {'rr1': dict(y=mc[['TLT', 'GLD']], x=mc[['SPY']], window=36, hac_lags=3),
                'rr2': dict(y=mc[['TLT', 'GLD']], x=mc[['SPY', 'EEM']], window=None, span=24.0,
                            min_periods=30, hac_lags=2, confidence_level=0.9, include_covariance=True),
                'rr3': dict(y=mc[['HYG']], x=None, window=40, span=12.0, min_periods=20, hac_lags=4,
                            fit_dates=mc.index[::7])}.items():
    r = estimate_rolling_hac_regression(expected_index=mc.index, **kw)
    for name in ('coefficients', 'hac_se', 'pvalues', 'confidence_lower', 'confidence_upper'):
        put(f'{key}_{name}', fl(getattr(r, name)))
    d = r.diagnostics
    put(key + '_nobs', d.nobs)
    put(key + '_effective_nobs', d.effective_nobs)
    put(key + '_hac_lags', d.hac_lags)
    put(key + '_status', [1 if s.value == 'warmup' else 2 for s in d.status])
    pos = mc.index.get_indexer(d.index) + 1
    rs = [0 if pd.isna(s) else mc.index.get_loc(s) + 1 for s in d.requested_start]
    put(key + '_fit_rows', pos)
    put(key + '_requested_start', rs)
    put(key + '_actual_start', mc.index.get_indexer(d.actual_start) + 1)
    if r.parameter_covariance is not None:
        last = list(r.parameter_covariance.keys())[-1]
        put(key + '_cov_last', fl(r.parameter_covariance[last]))

# ---------------------------------------------------------------- Dimson beta
for key, (a, mkt, nl, mo) in {'dim1': (rm[['TLT', 'GLD', 'HYG', 'EEM']], rm.SPY, 3, 36),
                             'dim2': (rm[['TLT', 'GLD', 'HYG', 'EEM']], rm.SPY, 0, 36),
                             'dim3': (rd[['TLT', 'EEM']], rd.SPY, 2, 36),
                             'dim4': (rm[['TLT']], rm.SPY, 1, 1000)}.items():
    r = estimate_dimson_beta(a, mkt, num_lags=nl, min_obs=mo)
    for c in r.columns:
        put(f'{key}_{c}', r[c].astype(float))

open(os.path.join(out, 'inference_regression.txt'), 'w').write('\n'.join(lines) + '\n')

# ================================================================ inference tests
lines = []
pv = pd.Series([0.01, 0.04, 0.03, 0.005, 0.2, 0.04, 0.9, 0.0, 1.0, 0.049, 0.03, 0.0125],
               index=[f'h{i}' for i in range(12)])
put('mt_p', pv)
for lvl in (0.05, 0.1):
    for name, meth in (('holm', MultipleTestingMethod.HOLM), ('bhy', MultipleTestingMethod.BHY)):
        r = adjust_pvalues(pv, 'fam', method=meth, significance_level=lvl)
        put(f'mt_{name}_{lvl}_adj', r.pvalue_adjusted)
        put(f'mt_{name}_{lvl}_rej', r.reject.astype(float))
    for name in ('bonferroni', 'fdr_bh'):
        rej, adj, _, _ = multipletests(pv.to_numpy(), alpha=lvl, method=name)
        put(f'mt_{name}_{lvl}_adj', adj)
        put(f'mt_{name}_{lvl}_rej', rej.astype(float))


def srt(r):
    return [r.sr_an, r.se_an, r.ci_lower, r.ci_upper, r.t_stat, r.p_value, r.n_obs, r.n_lags]


spy_m = rm.SPY.dropna()
hyg_d = rd.HYG.dropna()
put('srt1', srt(sharpe_ratio_test(spy_m, method=SharpeInference.IID_NORMAL, af=12.0)))
put('srt2', srt(sharpe_ratio_test(spy_m, method=SharpeInference.HAC, af=12.0)))
put('srt3', srt(sharpe_ratio_test(spy_m, method=SharpeInference.HAC, af=12.0, n_lags=3,
                                  confidence_level=0.9, null_sharpe=0.5)))
put('srt4', srt(sharpe_ratio_test(hyg_d, method=SharpeInference.HAC, af=252.0)))
put('srt5', srt(sharpe_ratio_test(hyg_d, method=SharpeInference.IID_NORMAL, af=252.0, n_lags=0,
                                  null_sharpe=-0.2)))


def sdt(r):
    return [r.sr1_an, r.sr2_an, r.diff_an, r.se_an, r.t_stat, r.p_value, r.n_obs, r.n_lags]


put('sdt1', sdt(sharpe_difference_test(rm.SPY, rm.EEM)))
put('sdt2', sdt(sharpe_difference_test(rm.SPY, rm.EEM, n_lags=None)))
put('sdt3', sdt(sharpe_difference_test(rm.SPY, rm.EEM, n_lags=0, af=4.0)))
put('sdt4', sdt(sharpe_difference_test(rd.SPY, rd.GLD, n_lags=5, af=252.0)))
put('sdt5', sdt(sharpe_difference_test(rm.SPY, 2.0 * rm.SPY)))

for cl in (0.95, 0.99, 0.5):
    put(f'cvar_{cl}', compute_cvar(rd, confidence_level=cl))
put('cvar_ties', [compute_cvar(pd.Series([-0.01] * 5 + [0.02] * 5 + [np.nan]), confidence_level=0.75)])
open(os.path.join(out, 'inference_tests.txt'), 'w').write('\n'.join(lines) + '\n')

# ================================================================ paired signal panel
rng = np.random.default_rng(7)
dates = pd.date_range('2010-01-31', periods=120, freq='ME')
assets = ['A', 'B', 'C', 'D', 'E', 'F', 'G']
group_of = {'A': 'X', 'B': 'X', 'C': 'X', 'D': 'Y', 'E': 'Y', 'F': 'X', 'G': 'Y'}
rows = []
for horizon in (1, 3):
    for t in range(horizon, len(dates)):
        for a in assets:
            if a == 'E' and t % 5 != 0:      # sparse history: dropped by min_dates
                continue
            grp = group_of[a]
            if a == 'F' and t >= 60:         # moving asset
                grp = 'Y'
            tgt = rng.normal(0.0, 0.05)
            sig = rng.normal()
            cand = 0.4 * tgt / 0.05 + sig
            ref = 0.2 * tgt / 0.05 + rng.normal()
            if a == 'G':
                tgt = 0.01                    # constant outcome: IC undefined, beta zero
            if rng.uniform() < 0.03:
                cand = np.nan
            rows.append(dict(asset=a, formation_date=dates[t - horizon], realisation_date=dates[t],
                             eligible=bool(rng.uniform() > 0.05), cand=cand, ref=ref, tgt=tgt,
                             grp=grp, horizon=horizon))
panel = pd.DataFrame(rows)
epoch = pd.Timestamp('1970-01-01')
with open(os.path.join(out, 'inference_paired_panel.txt'), 'w') as f:
    f.write(f'{len(panel)} {len(dates)}\n')
    f.write(' '.join(str((d - epoch).days) for d in dates) + '\n')
    for r in panel.itertuples():
        f.write('%d %d %d %d %s %s %s %d %d\n' % (
            assets.index(r.asset) + 1, (r.formation_date - epoch).days, (r.realisation_date - epoch).days,
            int(r.eligible), '%.17g' % r.cand, '%.17g' % r.ref, '%.17g' % r.tgt, 1 if r.grp == 'X' else 2,
            r.horizon))

# record the multinomial block weights drawn by numpy so that Fortran can replay them
recorded = []
_orig = np.random.default_rng


class _Rec:
    def __init__(self, g):
        self.g = g

    def multinomial(self, *a, **k):
        w = self.g.multinomial(*a, **k)
        recorded.append(w)
        return w


np.random.default_rng = lambda *a, **k: _Rec(_orig(*a, **k))
paired_cases = [
    dict(horizon=1, offsets=1, min_dates=12, min_block_rows=6, draws=199, label=1),
    dict(horizon=3, offsets=3, min_dates=8, min_block_rows=6, draws=149, label=3),
    dict(horizon=1, offsets=1, min_dates=12, min_block_rows=100, draws=99, label=1),
]
lines = []
tables = []
for ic, kw in enumerate(paired_cases):
    recorded.clear()
    sub = panel[panel.horizon == kw['horizon']]
    tab = psi.compute_paired_lag_tests(sub, candidate='cand', reference='ref', target='tgt',
                                       group_column='grp', dates=dates, groups=['X', 'Y'], seed=11, **kw)
    w = np.concatenate(recorded, axis=0) if recorded else np.zeros((0, 0))
    np.savetxt(os.path.join(out, f'inference_paired_weights{ic + 1}.txt'), w, fmt='%d',
               header=f'{w.shape[0]} {w.shape[1] if w.ndim == 2 else 0}', comments='')
    code = {'Total': 0, 'X': 1, 'Y': 2}
    status = {'ok': 1, 'all_draws_undefined': 2, 'no_qualifying_assets': 3, 'fewer_than_two_blocks': 4}
    for name in ('n_assets', 'candidate_median', 'reference_median', 'effect', 'time_blocks',
                 'min_block_rows', 'max_block_rows', 'draws', 'undefined_draws', 'ci95_low',
                 'ci95_high', 'p_one_sided'):
        put(f'pc{ic + 1}_{name}', tab[name].astype(float))
    put(f'pc{ic + 1}_group', tab.group.map(code))
    put(f'pc{ic + 1}_metric', (tab.metric == 'beta_per_signal_sd').astype(float) + 1)
    put(f'pc{ic + 1}_status', tab.status.map(status))
    tables.append(tab)
np.random.default_rng = _orig
for metric in psi.METRICS:
    sub = [t[t.metric == metric] for t in tables[:2]]
    cells, joint = psi.adjust_paired_tests(sub)
    put(f'adj_{metric}_family', cells.p_holm_family)
    put(f'adj_{metric}_in_group', cells.p_holm_in_group)
    put(f'adj_{metric}_joint', np.column_stack([joint.group.map({'Total': 0, 'X': 1, 'Y': 2}), joint.n_lags,
                                                joint.n_tested, joint.positive_lags, joint.p_all_lags,
                                                joint.p_all_lags_holm]))
open(os.path.join(out, 'inference_paired.txt'), 'w').write('\n'.join(lines) + '\n')
print('reference files written to', out)
