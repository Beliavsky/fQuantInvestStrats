"""Reference values from qis for the Fortran attribution tests (test/test_attribution.f90).

Covers qis/portfolio/attribution (model_layer, model_feature, decision_contributions,
asset_class_beta, brinson, portfolio_breadth, component_score_tilt, score_tilt) and
qis/portfolio/smart_diversification/overlay_curve. Inputs are simulated with seeded generators
(and data/prices.csv for the overlay curve) and written to data/ref/attrib_*.csv / *.txt;
reference outputs are lines 'key n v1 ... vn' (2-D arrays flattened in Fortran column order)
in data/ref/attrib_*.txt."""
import os, sys, warnings
from itertools import combinations
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
from qis.models.linear.ewm import MeanAdjType
import qis.portfolio.attribution.model_layer as ml
from qis.portfolio.attribution.model_feature import (ModelLayerNavs,
                                                     compute_model_feature_alpha_beta_attribution)
from qis.portfolio.attribution.decision_contributions import (link_return_contributions,
                                                              shapley_return_contributions)
from qis.portfolio.attribution.asset_class_beta import compute_asset_class_active_beta
from qis.portfolio.attribution.brinson import compute_brinson_attribution_table
from qis.portfolio.attribution.portfolio_breadth import compute_portfolio_breadth
from qis.portfolio.attribution.component_score_tilt import compute_component_score_tilt
from qis.portfolio.smart_diversification.overlay_curve import create_overlay_portfolio_curve

root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
out = os.path.join(root, 'data', 'ref')
os.makedirs(out, exist_ok=True)
EPOCH = pd.Timestamp('1970-01-01')


class Ref:
    def __init__(self, name):
        self.name = name
        self.lines = []

    def put(self, key, values):
        v = np.atleast_1d(np.asarray(values, dtype=float)).ravel(order='F')
        self.lines.append(f'{key} {len(v)} ' + ' '.join('%.17g' % x for x in v))

    def dates(self, key, index):
        self.put(key, [(pd.Timestamp(d) - EPOCH).days for d in index])

    def save(self):
        with open(os.path.join(out, self.name), 'w') as f:
            f.write('\n'.join(self.lines) + '\n')


def serial(d):
    return (pd.Timestamp(d) - EPOCH).days


def simulate_ar1(n, rho, sigma, rng):
    innovations = sigma * rng.standard_normal(n)
    s = np.zeros(n)
    for t in range(1, n):
        s[t] = rho * s[t - 1] + innovations[t]
    return s


# ======================================================================== model layer
def simulate_layer_navs(seed=169):
    rng = np.random.default_rng(seed)
    dates = pd.date_range('2005-12-31', '2025-12-31', freq='ME')
    n = len(dates) - 1
    mv = 1.0 / np.sqrt(12.0)
    r_b = 0.06 / 12 + 0.10 * mv * rng.standard_normal(n)
    rr = simulate_ar1(n, 0.3, 0.02 * mv, rng)
    rs = simulate_ar1(n, 0.3, 0.04 * mv, rng)
    rf = simulate_ar1(n, 0.3, 0.02 * mv, rng)
    r_r = 0.01 / 12 + 1.05 * r_b + rr
    r_s = 0.03 / 12 + 1.00 * r_b + rs
    r_f = 0.85 * r_b + (r_r - 1.05 * r_b) + 0.6 * (r_s - r_b) + rf
    r_n = r_f - 0.0015 / 12

    def nav(lr):
        return pd.Series(np.exp(np.concatenate([[0.0], np.cumsum(lr)])), index=dates)
    return pd.DataFrame({'bench': nav(r_b), 'risk': nav(r_r), 'signal': nav(r_s),
                         'full': nav(r_f), 'net': nav(r_n)})


navs = simulate_layer_navs()
navs.to_csv(os.path.join(out, 'attrib_navs.csv'), float_format='%.17g', date_format='%Y-%m-%d')
kw_net = dict(benchmark_nav=navs.bench, risk_layer_nav=navs.risk, signal_layer_nav=navs.signal,
              full_model_nav=navs.full, full_model_net_nav=navs.net)
kw = {k: v for k, v in kw_net.items() if k != 'full_model_net_nav'}

R = Ref('attrib_model_layer.txt')


def put_ab(key, a):
    R.dates(key + '_dates', a.periodic_returns.index)
    R.put(key + '_pr', a.periodic_returns)
    R.put(key + '_table', a.regression_table)
    R.put(key + '_comp', a.component_returns)
    R.put(key + '_ann', a.annualised_components)


ab_qe = ml.compute_model_layer_alpha_beta_attribution(**kw_net)          # QE resampling
put_ab('ab_qe', ab_qe)
ab_me = ml.compute_model_layer_alpha_beta_attribution(**kw, freq='ME', hac_lags=2,
                                                      confidence_level=0.9)
put_ab('ab_me', ab_me)
R.put('ab_qe_sharpe', ml.compute_model_layer_in_sample_sharpe_contributions(ab_qe))
R.put('ab_me_sharpe', ml.compute_model_layer_in_sample_sharpe_contributions(ab_me))

for key, kws, span in (('ew_net', kw_net, 36), ('ew', kw, 24)):
    e = ml.compute_model_layer_ewma_regression_attribution(**kws, freq='ME', span=span)
    put_ab(key, e)
    R.put(key + '_w', e.weights)
    R.put(key + '_acov', e.annualised_alpha_covariance)
    R.put(key + '_pcov', e.parameter_covariance)
    R.put(key + '_scal', [e.ewm_lambda, e.nobs, e.effective_nobs, e.hac_lags, e.confidence_level])
    R.put(key + '_stage2', ml.compute_model_layer_ewma_stage_sharpes(e))
    R.put(key + '_stage1', ml.compute_model_layer_ewma_stage_sharpes(e, span=12, norm_type=1))
    path = ml.compute_model_layer_rolling_ewma_regression_alpha(e)
    R.dates(key + '_roll_dates', path.index)
    R.put(key + '_roll', path)
    R.put(key + '_sharpe', ml.compute_model_layer_ewma_sharpe_contributions(e))

for key, kws, extra in (('pit_net', kw_net, {}),
                        ('pit_lag2', kw, dict(beta_span=24, beta_lag=2, beta_init_value=0.5,
                                              mean_adj_type=MeanAdjType.NONE))):
    a = ml.compute_model_layer_ewma_alpha_attribution(**kws, freq='ME', **extra)
    R.dates(key + '_dates', a.periodic_returns.index)
    R.put(key + '_est', a.estimated_betas)
    R.put(key + '_app', a.applied_betas)
    R.put(key + '_comp', a.component_returns)
    R.put(key + '_cum', a.cumulative_alpha)
    R.put(key + '_exp', a.expanding_annualised_alpha)
    R.put(key + '_ewc', a.ewma_annualised_components)
    R.put(key + '_ewa', a.ewma_annualised_alpha)
    R.put(key + '_navstart', [serial(a.nav_start_date)])
    for ck, base, warm in (('w24', a.periodic_returns.index[23], 12),
                           ('init', a.nav_start_date, 0)):
        c = ml.compute_model_layer_cumulative_alpha_after_warmup(a, base_date=base,
                                                                 warmup_periods=warm)
        R.dates(f'{key}_{ck}_cdates', c.cumulative_alpha.index)
        R.put(f'{key}_{ck}_cum', c.cumulative_alpha)
        R.put(f'{key}_{ck}_ret', c.alpha_returns)
        R.put(f'{key}_{ck}_get', c.get_cumulative_alpha())
        R.put(f'{key}_{ck}_get_gross', c.get_cumulative_alpha(is_net=False))
R.save()


# ======================================================================== model feature
def feature_scenarios(nf, with_net, seed):
    rng = np.random.default_rng(seed)
    base = np.log(navs).diff().dropna()
    n = len(base)
    features = [f'f{j + 1}' for j in range(nf)]
    eff = {f: {lay: 0.002 * (j + 1) + 0.01 * rng.standard_normal(n)
               for lay in ('risk', 'signal', 'full', 'net')} for j, f in enumerate(features)}
    inter = {lay: 0.003 * rng.standard_normal(n) for lay in ('risk', 'signal', 'full', 'net')}
    layers = ['bench', 'risk', 'signal', 'full'] + (['net'] if with_net else [])
    scen, cols = {}, {}
    for mask in range(2 ** nf):
        coal = frozenset(f for j, f in enumerate(features) if mask >> j & 1)
        d = {}
        for lay in layers:
            r = base[lay].to_numpy().copy()
            if lay != 'bench':
                for f in coal:
                    r = r + eff[f][lay]
                if len(coal) >= 2:
                    r = r + inter[lay] * (len(coal) - 1)
            d[lay] = pd.Series(np.exp(np.concatenate([[0.0], np.cumsum(r)])) * (1.0 + 0.1 * mask),
                               index=navs.index)
            cols[f'm{mask}_{lay}'] = d[lay]
        scen[coal] = ModelLayerNavs(benchmark_nav=d['bench'], risk_layer_nav=d['risk'],
                                    signal_layer_nav=d['signal'], full_model_nav=d['full'],
                                    full_model_net_nav=d.get('net'))
    return scen, pd.DataFrame(cols)


R = Ref('attrib_feature.txt')
for key, nf, with_net, freq, lags in (('mf3', 3, True, 'ME', 3), ('mf2', 2, False, 'QE', 1)):
    scen, frame = feature_scenarios(nf, with_net, 7 + nf)
    frame.to_csv(os.path.join(out, f'attrib_{key}_navs.csv'), float_format='%.17g',
                 date_format='%Y-%m-%d')
    res = compute_model_feature_alpha_beta_attribution(scen, freq=freq, hac_lags=lags)
    features = sorted(set().union(*scen))
    nl = 5 if with_net else 4
    fields = ['benchmark_nav', 'risk_layer_nav', 'signal_layer_nav', 'full_model_nav',
              'full_model_net_nav'][:nl]
    coalitions = [c for c in res.factorial_effect_navs]
    R.put(key + '_fact_navs', np.stack([np.column_stack([getattr(res.factorial_effect_navs[c], f)
                                                         for f in fields]) for c in coalitions], axis=2))
    R.put(key + '_shap_navs', np.stack([np.column_stack([getattr(res.shapley_feature_navs[f], g)
                                                         for g in fields]) for f in features], axis=2))
    R.put(key + '_joint_navs', np.column_stack([getattr(res.joint_effect_navs, f) for f in fields]))
    R.put(key + '_fact_masks', [sum(1 << features.index(f) for f in c) for c in coalitions])
    R.put(key + '_summary', res.summary)
    R.put(key + '_ident', res.identity_errors)
    for i, c in enumerate(coalitions):
        R.put(f'{key}_fact{i + 1}_table', res.factorial_effect_attributions[c].regression_table)
    R.put(key + '_joint_comp', res.joint_attribution.component_returns)

# decision contributions
rng = np.random.default_rng(11)
contrib = pd.DataFrame(0.01 * rng.standard_normal((30, 4)), index=pd.date_range('2020-01-31', periods=30, freq='ME'))
rets = contrib.sum(axis=1)
R.put('dc_contrib', contrib)
R.put('dc_link', link_return_contributions(contrib, rets))
features = ['a', 'b', 'c']
sc_in = np.zeros((5, 8))
scen = {}
for mask in range(8):
    v = pd.Series(0.01 * rng.standard_normal(5), index=list('ABCDE'))
    sc_in[:, mask] = v.to_numpy()
    scen[frozenset(f for j, f in enumerate(features) if mask >> j & 1)] = v
R.put('dc_scen', sc_in)
R.put('dc_shapley', shapley_return_contributions(scen))
R.save()


# ======================================================================== brinson
R = Ref('attrib_brinson.txt')
rng = np.random.default_rng(21)
assets = [f'A{i}' for i in range(6)]
bdates = pd.date_range('2021-01-31', periods=24, freq='ME')
labels = pd.Series(['Equity', 'Equity', 'Rates', 'Credit', 'Rates', 'Commodity'], index=assets)
inst_r = pd.DataFrame(0.03 * rng.standard_normal((24, 6)), index=bdates, columns=assets)
sw = pd.DataFrame(rng.uniform(0.0, 0.3, (24, 6)), index=bdates, columns=assets)
bw = pd.DataFrame(rng.uniform(0.05, 0.25, (24, 6)), index=bdates, columns=assets)
sw.iloc[3:6, 5] = 0.0     # a zero-weight group for a few dates
sp, bp = sw * inst_r, bw * inst_r
sp.iloc[4, 5] = 0.001     # residual P&L on a zero-weight group
for name, frame in (('sp', sp), ('bp', bp), ('sw', sw), ('bw', bw)):
    R.put('in_' + name, frame)
lt = pd.DataFrame({'Equity': [0.5, 0.25], 'Credit': [0.5, 0.75]}, index=['A1', 'A3'])
cases = {
    'lin': dict(group_data=labels, group_order=['Rates']),
    'ari': dict(group_data=labels, is_linked=False, is_exclude_interaction_term=False),
    'lt': dict(group_data=labels, lookthrough_matrix=lt, group_order=['Credit', 'Rates']),
}
for key, kws in cases.items():
    totals, active_total, alloc, sel, inter = compute_brinson_attribution_table(
        benchmark_pnl=bp, strategy_pnl=sp, strategy_weights=sw, benchmark_weights=bw, **kws)
    R.put(key + '_totals', totals)
    R.put(key + '_active', active_total)
    R.put(key + '_alloc', alloc)
    R.put(key + '_sel', sel)
    R.put(key + '_inter', inter)
    R.lines.append(f'{key}_groups ' + '|'.join(alloc.columns[:-1]))

# ======================================================================== asset-class beta
nwin = 36
cdates = pd.date_range('2019-12-31', periods=nwin + 1, freq='ME')
inst = [f'I{i}' for i in range(7)]
r = pd.DataFrame(0.004 + 0.04 * rng.standard_normal((nwin, 7)), index=cdates[1:], columns=inst)
bench_r = r.mean(axis=1) + 0.002 * rng.standard_normal(nwin)
fw = pd.DataFrame(rng.uniform(0.0, 0.3, (nwin, 7)), index=cdates[:-1], columns=inst)
rw = pd.DataFrame(rng.uniform(0.0, 0.3, (nwin, 7)), index=cdates[:-1], columns=inst)
fw['I6'] = 0.0
rw['I6'] = 0.0            # never held
fw.iloc[:10, 2] = 0.0     # partially held
fpnl = pd.DataFrame(fw.to_numpy() * r.to_numpy(), index=cdates[1:], columns=inst)
rpnl = pd.DataFrame(rw.to_numpy() * r.to_numpy(), index=cdates[1:], columns=inst)
f_ret = fpnl.sum(axis=1)
r_ret = rpnl.sum(axis=1) + 0.001 * rng.standard_normal(nwin)   # unexplained risk-layer P&L


def nav_s(simple):
    return pd.Series(np.concatenate([[1.0], np.cumprod(1.0 + simple.to_numpy())]), index=cdates)


bnav, fnav, rnav = nav_s(bench_r), nav_s(f_ret), nav_s(r_ret)
bridge = ml.compute_model_layer_alpha_beta_attribution(
    benchmark_nav=bnav, risk_layer_nav=rnav, signal_layer_nav=fnav * 0.5 + rnav * 0.5,
    full_model_nav=fnav, freq='ME')
classes = pd.Series(['Equity', 'Rates', 'Equity', np.nan, 'Credit', 'Rates', 'Equity'], index=inst)
acb = compute_asset_class_active_beta(bridge, fw, rw, fpnl, rpnl, classes, group_order=['Rates', 'Credit'])
for name, frame in (('fw', fw), ('rw', rw), ('fpnl', fpnl), ('rpnl', rpnl)):
    R.put('acb_' + name, frame)
R.put('acb_navs', np.column_stack([bnav, rnav, fnav * 0.5 + rnav * 0.5, fnav]))
R.dates('acb_dates', cdates)
R.put('acb_table', acb)
R.lines.append('acb_rows ' + '|'.join(acb.index))
R.save()


# ======================================================================== portfolio breadth
R = Ref('attrib_breadth.txt')
rng = np.random.default_rng(31)
pa = ['P0', 'P1', 'P2', 'P3', 'P4', 'CASH']
rdates = pd.date_range('2018-01-31', periods=48, freq='ME')
L = rng.standard_normal((6, 6)) * 0.02
pr = pd.DataFrame(rng.standard_normal((48, 6)) @ L.T + 0.005, index=rdates, columns=pa)
pr.iloc[:12, 3] = np.nan          # late starter
pr.iloc[20, 1] = np.nan           # gap
pr['CASH'] = 0.001
wdates = pd.DatetimeIndex(['2017-12-15'] + list(pd.date_range('2018-03-15', periods=15, freq='3ME')))
pw = pd.DataFrame(rng.uniform(-0.3, 0.5, (16, 6)), index=wdates, columns=pa)
pw.iloc[2, 0] = 5e-5              # immaterial
pw.iloc[5, 2] = np.nan
pw = pw.iloc[::-1]                # unsorted input
R.put('in_r', pr)
R.dates('in_rdates', pr.index)
R.put('in_w', pw)
R.dates('in_wdates', pw.index)
res = compute_portfolio_breadth(pr, pw, span=12, position_threshold=1e-4, cash_columns=['CASH'])
R.put('est_metrics', res.metrics)
R.put('est_avail', res.availability.astype(float))
R.put('est_ws', res.absolute_weight_shares)
R.put('est_rs', res.absolute_risk_contribution_shares)
R.put('est_cdates', [serial(d) if not pd.isna(d) else -2147483647 for d in res.covariance_dates])
# provided covariances
cov_dates = [pd.Timestamp('2018-06-30'), pd.Timestamp('2019-06-30'), pd.Timestamp('2018-12-31')]
covd, cov_arr = {}, np.full((3, 6, 6), np.nan)
for k, d in enumerate(cov_dates):
    M = rng.standard_normal((6, 6)) * 0.03
    C = M @ M.T
    if k == 0:
        C[3, :] = C[:, 3] = np.nan     # unavailable asset
    if k == 2:
        C[4, :] = C[:, 4] = 0.0        # zero variance
    covd[d] = pd.DataFrame(C, index=pa, columns=pa)
    cov_arr[k] = C
R.put('in_cov', cov_arr)
R.dates('in_cov_dates', cov_dates)
res = compute_portfolio_breadth(pr, pw, covar_dict=covd, position_threshold=0.05, cash_columns='CASH')
R.put('prov_metrics', res.metrics)
R.put('prov_avail', res.availability.astype(float))
R.put('prov_ws', res.absolute_weight_shares)
R.put('prov_rs', res.absolute_risk_contribution_shares)
R.put('prov_cdates', [serial(d) if not pd.isna(d) else -2147483647 for d in res.covariance_dates])
R.save()


# ======================================================================== overlay curve
R = Ref('attrib_overlay.txt')
prices = pd.read_csv(os.path.join(root, 'data', 'prices.csv'), index_col=0, parse_dates=True)
principal, overlay = prices['SPY'].copy(), prices['TLT'].copy()
principal.name, overlay.name = 'SPY', 'TLT'
overlay.iloc[:30] = np.nan       # overlay starts later
c1 = create_overlay_portfolio_curve(principal, overlay)
c2 = create_overlay_portfolio_curve(principal, overlay, max_overlay_weight=0.6,
                                    rebalancing_freq='ME', is_principal_weight_fixed=False)
R.put('ov_fixed', c1)
R.put('ov_funded', c2)
R.dates('ov_dates', c1.index)
R.save()


# ======================================================================== component score tilt
R = Ref('attrib_cst.txt')
rng = np.random.default_rng(41)
T, N = 30, 22
cst_dates = pd.date_range('2020-12-31', periods=T + 1, freq='ME')
starts, ends = cst_dates[:-1], cst_dates[1:]
ca = [f'S{i:02d}' for i in range(N)]
sleeve_lab = ['EQ'] * 10 + ['FI'] * 9 + ['X', 'X', None]
sleeves = pd.Series(sleeve_lab, index=ca)
score_names = ['value', 'momentum', 'carry']
sleeve_scores = {'EQ': ['value', 'momentum'], 'FI': ['carry']}
panels = {k: pd.DataFrame(rng.standard_normal((T, N)), index=starts, columns=ca) for k in score_names}
panels['value'].iloc[2, 0] = np.nan
panels['carry'].iloc[4, 12] = np.nan
aggregate = pd.DataFrame(rng.standard_normal((T, N)), index=starts, columns=ca)
aggregate.iloc[6, 3] = np.nan
priced = pd.DataFrame(rng.uniform(size=(T, N)) > 0.05, index=starts, columns=ca)
priced.iloc[8, 10:16] = False                         # fewer than five FI names
panels['carry'].iloc[10, 10:19] = 0.7                 # constant carry score
panels['momentum'].iloc[12] = 2.0 * panels['value'].iloc[12] + 1.0   # collinear EQ scores
cret = pd.DataFrame(0.005 + 0.04 * rng.standard_normal((T, N)), index=starts, columns=ca)
cret.iloc[5, 21] = np.nan                             # unscored, unheld name without return
rwt = pd.DataFrame(rng.uniform(0.0, 0.1, (T, N)), index=starts, columns=ca)
fwt = pd.DataFrame(rng.uniform(0.0, 0.1, (T, N)), index=starts, columns=ca)
rwt.iloc[5, 21] = fwt.iloc[5, 21] = 0.0
rwt.iloc[:, 20] = 0.0                                 # outside holding only in the full model
lay_r = (rwt * cret.fillna(0)).sum(axis=1).to_numpy() + 0.0005
lay_f = (fwt * cret.fillna(0)).sum(axis=1).to_numpy() - 0.0003
lay_b = cret.mean(axis=1).to_numpy()


def nav_l(simple):
    return pd.Series(np.concatenate([[1.0], np.cumprod(1.0 + simple)]), index=cst_dates)


cnavs = np.column_stack([nav_l(lay_b), nav_l(lay_r), nav_l(0.5 * (lay_r + lay_f)), nav_l(lay_f)])
cbridge = ml.compute_model_layer_alpha_beta_attribution(
    benchmark_nav=nav_l(lay_b), risk_layer_nav=nav_l(lay_r),
    signal_layer_nav=nav_l(0.5 * (lay_r + lay_f)), full_model_nav=nav_l(lay_f), freq='ME', hac_lags=2)
cst = compute_component_score_tilt(panels, aggregate, priced, cret, sleeves, sleeve_scores,
                                   rwt, fwt, cbridge)
R.dates('in_dates', cst_dates)
R.put('in_navs', cnavs)
R.put('in_panels', np.stack([panels[k].to_numpy() for k in score_names], axis=2))
R.put('in_agg', aggregate)
R.put('in_priced', priced.astype(float))
R.put('in_ret', cret)
R.put('in_rw', rwt)
R.put('in_fw', fwt)
R.put('summary', cst.summary)
R.dates('dates', cst.contributions.index)
R.put('contrib', cst.contributions)
cov = cst.coverage
codes = {'Fitted': 1, 'Fewer than five names in a sleeve': 2, 'Collinear component scores': 4}
R.put('status', [codes.get(s, 3) for s in cov['Status']])
R.put('coverage', cov.drop(columns=['Formation date', 'Status']).astype(float))
R.lines.append('coverage_columns ' + '|'.join(cov.drop(columns=['Formation date', 'Status']).columns))
R.put('fits', cst.fits)
R.lines.append('fit_columns ' + '|'.join(cst.fits.columns))
R.put('bridge', cst.signals_alpha_bridge(cbridge))
R.save()


# ======================================================================== score tilt
from qis.portfolio.attribution.score_tilt import compute_score_tilt_attribution
R = Ref('attrib_score_tilt.txt')
rng = np.random.default_rng(51)
T, N = 24, 15
st_dates = pd.date_range('2021-12-31', periods=T + 1, freq='ME')
names = [f'A{i + 1:02d}' for i in range(N)]
rows = []
for t in range(T):
    for i, a in enumerate(names):
        eligible = bool(rng.uniform() > 0.15)
        sc = rng.standard_normal()
        if t == 5:
            eligible = i < 3                     # insufficient breadth
        if t == 9:
            sc = 1.25                            # constant score
        if t == 3 and i == 4:
            sc = np.nan
        rows.append(dict(formation_date=st_dates[t], realisation_date=st_dates[t + 1], asset=a,
                         eligible=eligible, score=sc, **{'return': 0.004 + 0.05 * rng.standard_normal()}))
obs = pd.DataFrame(rows)
wr = pd.DataFrame(rng.uniform(0.0, 0.12, (T, N)), index=st_dates[:-1], columns=names)
wf = pd.DataFrame(rng.uniform(0.0, 0.12, (T, N)), index=st_dates[:-1], columns=names)
wr.iloc[:, 14] = 0.0
lev = lambda: pd.Series(np.cumprod(np.concatenate([[1.0], 1.0 + 0.004 + 0.03 * rng.standard_normal(T)])),
                        index=st_dates)
bn, rn, fn = lev(), lev(), lev()
st = compute_score_tilt_attribution(obs, wr, wf, bn, rn, fn, freq='ME', min_obs_per_date=5,
                                    hac_lags=2, confidence_level=0.9)
R.dates('in_fd', obs.formation_date)
R.dates('in_rd', obs.realisation_date)
R.put('in_asset', [names.index(a) + 1 for a in obs.asset])
R.put('in_elig', obs.eligible.astype(float))
R.put('in_score', obs.score)
R.put('in_ret', obs['return'])
R.put('in_wr', wr)
R.put('in_wf', wf)
R.dates('in_wdates', wr.index)
R.dates('in_navdates', st_dates)
R.put('in_navs', np.column_stack([bn, rn, fn]))
R.dates('dates', st.dated_terms.index)
R.put('dated', st.dated_terms)
R.put('summary', st.summary)
R.put('windows', st.window_statistics.drop(columns='formation_date'))
R.put('memo', st.memo)
R.dates('excl_dates', st.excluded_windows.index)
R.put('excl_n', st.excluded_windows.n_assets)
R.lines.append('excl_status ' + '|'.join(map(str, st.excluded_windows.status)))
R.save()
