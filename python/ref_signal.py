"""Reference outputs for the signal-evaluation family of qis.perfstats (signal_diagnostics,
signal_ic, signal_ic_attribution, grouped_asset_ic, rolling_signal_monitor) and
qis.portfolio.signal_data. Synthetic inputs are generated here and written to data/ref/sig_*."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.perfstats.signal_diagnostics import (estimate_signal_diagnostics, compute_per_asset_betas,
                                              compute_ic_timeseries, estimate_ic_ir)
from qis.perfstats.signal_ic import (compute_matched_signal_ic, compute_per_asset_ic,
                                     compute_dated_ic_dispersion, compute_signal_ic_summary,
                                     standardise_scores_at_formation)

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')
out = os.path.join(data, 'ref')
F = lambda v: 'nan' if v is None or (isinstance(v, float) and np.isnan(v)) or pd.isna(v) else f'{float(v):.17g}'
D = lambda d: pd.Timestamp(d).strftime('%Y-%m-%d')

# ---------------------------------------------------------------- signal diagnostics inputs
rng = np.random.default_rng(11)
me = pd.date_range('2010-01-31', '2019-12-31', freq='ME')
mon_names = [f'M{i:02d}' for i in range(1, 11)] + ['Z']   # Z has no signal column
qe_b = pd.date_range('2010-03-31', '2019-12-31', freq='BQE')  # business quarter ends: relabelled
q_names = ['Q1', 'Q2', 'Q3']
sig_names = [f'M{i:02d}' for i in range(1, 11)] + q_names + ['X']
mret = pd.DataFrame(rng.normal(0.005, 0.04, (len(me), len(mon_names))), index=me, columns=mon_names)
mret.iloc[:14, 2] = np.nan       # late start
mret.iloc[-7:, 5] = np.nan       # early end
mret.iloc[[30, 31, 77], 7] = np.nan  # interior gaps
qret = pd.DataFrame(rng.normal(0.012, 0.07, (len(qe_b), 3)), index=qe_b, columns=q_names)
qret.iloc[:3, 1] = np.nan
sig_dates = me
noise = rng.normal(size=(len(sig_dates), len(sig_names)))
signal = pd.DataFrame(noise, index=sig_dates, columns=sig_names)
# some predictive content: signal at t correlates with the next month return
nxt = mret.reindex(columns=sig_names).shift(-1).fillna(0.0).to_numpy()
signal = signal + 8.0 * nxt
signal.iloc[:5, 0] = np.nan
signal.iloc[50, :] = np.nan
groups = pd.Series(['g1', 'g2', 'g3', 'g1', 'g2', 'g3', 'g1', 'g2', 'g3', None, 'g1', 'g2', 'g3', 'g1'],
                   index=sig_names)
gcode = {'g1': 1, 'g2': 2, 'g3': 3}
for name, df in [('sig_ret_me.csv', mret), ('sig_ret_qe.csv', qret), ('sig_signal.csv', signal)]:
    df.index.name = 'date'
    df.to_csv(os.path.join(out, name), float_format='%.17g', date_format='%Y-%m-%d')
asset_idx = {n: i + 1 for i, n in enumerate(sig_names)}
with open(os.path.join(out, 'sig_meta.txt'), 'w') as f:
    f.write(' '.join(str(asset_idx.get(c, 0)) for c in mon_names) + '\n')
    f.write(' '.join(str(asset_idx.get(c, 0)) for c in q_names) + '\n')
    f.write(' '.join(str(gcode.get(g, 0)) for g in groups) + '\n')

returns_dict = {'ME': mret, 'QE': qret}
horizons = (1, 3, 'QE', 'YE')
runs = {'a': dict(group_data=groups),
        'b': dict(group_data=groups, fit_intercept=True, is_vol_normalised=False,
                  is_log_returns=False, min_obs_per_date=4, min_obs_per_group=6)}
for tag, kw in runs.items():
    res = estimate_signal_diagnostics(returns_dict, signal, horizons=horizons, **kw)
    freq_idx = {'ME': 1, 'QE': 2}
    with open(os.path.join(out, f'sig_diag_{tag}.txt'), 'w') as f:
        f.write(f"{D(res.start_date)} {D(res.end_date)}\n")
        for lab, row in res.pooled_universe.iterrows():
            f.write(f"{lab} " + ' '.join(F(row[c]) for c in ['n', 'beta', 'se', 't_stat', 'IC_pearson', 'IC_spearman']) + '\n')
        f.write(f"{len(res.per_group)}\n")
        for (lab, g), row in res.per_group.iterrows():
            f.write(f"{lab} {gcode[g]} " + ' '.join(F(row[c]) for c in ['n', 'beta', 'se', 't_stat', 'IC_pearson', 'IC_spearman']) + '\n')
        for lab in res.horizon_labels:
            p = res.pairs[lab]
            f.write(f"{len(p)}\n")
            for r in p.itertuples():
                g = 0 if (r.group is None or pd.isna(r.group)) else gcode[r.group]
                f.write(f"{D(r.date)} {asset_idx[r.asset]} {freq_idx[r.asset_freq]} {g} {F(r.z)} {F(r.r)} "
                        f"{F(r.r_norm_univ)} {F(r.r_norm_group)}\n")
        betas = compute_per_asset_betas(res, min_obs_per_asset=12, fit_intercept=kw.get('fit_intercept', False))
        f.write(f"{len(betas)}\n")
        for r in betas.itertuples():
            f.write(f"{res.horizon_labels.index(r.horizon) + 1} {asset_idx[r.asset]} {F(r.beta)} {F(r.t_stat)} {r.n}\n")
        for method, col in [('spearman', 'r_norm_univ'), ('pearson', 'r_norm_group')]:
            ts = compute_ic_timeseries(res, method=method, return_col=col, min_obs_per_date=3)
            for lab in res.horizon_labels:
                s = ts[lab]
                f.write(f"{len(s)}\n")
                for d, r in s.iterrows():
                    f.write(f"{D(d)} {int(r['n'])} {F(r['IC'])}\n")
        for method, col, ppy in [('spearman', 'r_norm_univ', None), ('pearson', 'r_norm_group', 12.0)]:
            ir = estimate_ic_ir(res, method=method, return_col=col, periods_per_year=ppy, min_obs_per_date=3)
            for lab, r in ir.iterrows():
                f.write(' '.join(F(r[c]) for c in ['n_dates', 'mean_IC', 'std_IC', 'IC_IR', 'IC_IR_an', 't_stat', 'hit_rate']) + '\n')

# ---------------------------------------------------------------- matched IC observation panel
rng = np.random.default_rng(23)
rows = []
fdates = pd.date_range('2015-01-31', periods=40, freq='ME')
n_assets = 9
for fund in (1, 2):
    for h in (1, 3):
        for i in range(len(fdates) - h):
            f0, f1 = fdates[i], fdates[i + h]
            for a in range(1, n_assets + 1):
                if fund == 2 and a == 9:
                    continue
                s1 = np.round(rng.normal(), 1)
                s2 = rng.normal()
                raw = 0.02 * s1 + rng.normal(0, 0.05) * np.sqrt(h)
                adj1 = raw - 0.5 * rng.normal(0, 0.03)
                adj2 = raw + rng.normal(0, 0.02)
                elig = rng.uniform() > 0.08
                rows.append((fund, h, f0, f1, a, elig, s1, s2, raw, adj1, adj2))
obs = pd.DataFrame(rows, columns=['fund', 'horizon', 'formation_date', 'realisation_date', 'asset',
                                  'eligible', 's1', 's2', 'raw', 'adj1', 'adj2'])
obs.loc[rng.uniform(size=len(obs)) < 0.05, 's2'] = np.nan
obs.loc[rng.uniform(size=len(obs)) < 0.05, 'adj1'] = np.nan
obs.loc[rng.uniform(size=len(obs)) < 0.03, 'raw'] = np.nan
w0 = (obs.fund == 1) & (obs.horizon == 1) & (obs.formation_date == fdates[4])
obs.loc[w0, 's2'] = 0.7                    # constant score window
w1 = (obs.fund == 1) & (obs.horizon == 3) & (obs.formation_date == fdates[6])
obs.loc[w1, 'adj2'] = 0.0                  # constant target window
w2 = (obs.fund == 2) & (obs.horizon == 1) & (obs.formation_date == fdates[8])
obs.loc[w2 & (obs.asset > 4), 'eligible'] = False   # insufficient assets
w3 = (obs.fund == 2) & (obs.asset == 3) & (obs.horizon == 1)
obs.loc[w3 & (obs.formation_date > fdates[20]), 'eligible'] = False  # short per-asset history
obs = obs.sample(frac=1.0, random_state=3).reset_index(drop=True)   # arbitrary row order
o = obs.copy()
o['formation_date'] = o.formation_date.dt.strftime('%Y-%m-%d')
o['realisation_date'] = o.realisation_date.dt.strftime('%Y-%m-%d')
o['eligible'] = o.eligible.astype(int)
o.to_csv(os.path.join(out, 'sig_obs.csv'), index=False, float_format='%.17g', na_rep='nan')

SAMPLE = {'common': 1, 'raw_vs_adj1': 2, 'raw_vs_adj2': 3, 'available_raw': 4}
SIG = {'s1': 1, 's2': 2}
TGT = {'raw': 1, 'adj1': 2, 'adj2': 3}
STATUS = {'insufficient_assets': 1, 'insufficient_dates': 2, 'constant_score': 3, 'constant_target': 4,
          'ok': 5, 'nonfinite_slope': 6}
INF = {'insufficient_history': 1, 'insufficient_dates': 2, 'zero_dispersion': 3, 'ok': 4}
args = dict(signals=['s1', 's2'], targets=['raw', 'adj1', 'adj2'], reference_target='raw', group_by=['fund'])
dated = compute_matched_signal_ic(obs, min_obs_per_date=4, slopes=True, n_quantiles=3, payoffs=True, **args)
with open(os.path.join(out, 'sig_matched.txt'), 'w') as f:
    f.write(f'{len(dated)}\n')
    for r in dated.itertuples():
        f.write(f"{r.fund} {r.horizon} {D(r.formation_date)} {D(r.realisation_date)} {SAMPLE[r.sample]} "
                f"{SIG[r.signal]} {TGT[r.target]} {r.n_assets} {STATUS[r.status]} {F(r.ic)} {F(r.ic_minus_reference)} "
                f"{F(r.slope)} {F(r.joint_slope)} {F(r.quantile_1)} {F(r.quantile_2)} {F(r.quantile_3)} "
                f"{F(r.quantile_spread)} {F(r.payoff)} {F(r.payoff_timing)} {F(r.payoff_selection)}\n")
dated_p = compute_matched_signal_ic(obs, min_obs_per_date=3, method='pearson', **args)
with open(os.path.join(out, 'sig_matched_p.txt'), 'w') as f:
    f.write(f'{len(dated_p)}\n')
    for r in dated_p.itertuples():
        f.write(f"{STATUS[r.status]} {F(r.ic)} {F(r.ic_minus_reference)}\n")

dated_r = compute_matched_signal_ic(obs, signals=['s1', 's2'], targets=['raw', 'adj1', 'adj2'],
                                   reference_target='adj1', group_by=['fund'], min_obs_per_date=4)
SAMPLE_R = {'common': 1, 'adj1_vs_raw': 2, 'adj1_vs_adj2': 3, 'available_adj1': 4}
with open(os.path.join(out, 'sig_matched_r.txt'), 'w') as f:
    f.write(f'{len(dated_r)}\n')
    for r in dated_r.itertuples():
        f.write(f"{SAMPLE_R[r.sample]} {SIG[r.signal]} {TGT[r.target]} {STATUS[r.status]} {F(r.ic)} "
                f"{F(r.ic_minus_reference)}\n")

pa = compute_per_asset_ic(obs, min_dates=10, slopes=True, as_of='2017-12-31', **args)
with open(os.path.join(out, 'sig_per_asset.txt'), 'w') as f:
    f.write(f'{len(pa)}\n')
    for r in pa.itertuples():
        f.write(f"{r.fund} {r.horizon} {r.asset} {SAMPLE[r.sample]} {SIG[r.signal]} {TGT[r.target]} {r.n_dates} "
                f"{STATUS[r.status]} {F(r.ic)} {F(r.ic_minus_reference)} {r.n_windows} {r.n_eligible} "
                f"{r.n_missing_score} {r.n_missing_target} {F(r.slope)} {STATUS[r.slope_status]}\n")

disp = compute_dated_ic_dispersion(dated, group_by=['fund'], as_of='2017-06-30')
with open(os.path.join(out, 'sig_dispersion.txt'), 'w') as f:
    f.write(f'{len(disp)}\n')
    for r in disp.itertuples():
        f.write(f"{r.fund} {r.horizon} {SAMPLE[r.sample]} {SIG[r.signal]} {TGT[r.target]} {r.n_dates} "
                f"{F(r.observed_std)} {F(r.null_std)} {F(r.dispersion_ratio)}\n")

EST = ['n_valid', 'n_selected', 'effective_n', 'mean', 'std', 'ic_ir', 'hit_rate', 'se', 'lower', 'upper', 'pvalue', 'status', 'effective_lags']
def summary_lines(rep, extras):
    s = rep.summary
    lines = [f'{len(s)}']
    for r in s.to_dict('records'):
        ic = [r['n_valid'], r['n_selected'], r['effective_n'], r['mean_ic'], r['std_ic'], r['ic_ir'], r['hit_rate'],
              r['ic_hac_se'], r['ic_lower'], r['ic_upper'], r['ic_pvalue'], INF[r['inference']], r['effective_hac_lags']]
        pr = [r['n_paired_valid'], r['n_paired_selected'], r['paired_effective_n'], r['mean_ic_minus_reference'],
              np.nan, np.nan, np.nan, r['difference_hac_se'], r['difference_lower'], r['difference_upper'],
              r['difference_pvalue'], INF[r['paired_inference']], r['paired_effective_hac_lags']]
        ex = []
        for e in extras:
            ex += [r[f'mean_{e}'], r[f'{e}_hac_se'], r[f'{e}_lower'], r[f'{e}_upper'], r[f'{e}_pvalue'], INF[r[f'{e}_inference']]]
        keys = [r.get('fund', r.get('hedge')), r['horizon'], r['sample'], r['signal'], r['target']]
        lines.append(' '.join(str(k) for k in keys) + ' ' + str(r['n_windows']) + ' ' + F(r['mean_n_assets']) + ' '
                     + F(r['ewma_span']) + ' ' + ' '.join(F(v) for v in ic + pr + ex))
    w = rep.dated
    lines.append(' '.join(F(v) for v in w.weight))
    lines.append(' '.join(F(v) for v in w.paired_weight))
    return lines

extras = ['slope', 'quantile_spread', 'payoff']
dn = dated.copy()
dn['sample'] = dn['sample'].map(SAMPLE); dn['signal'] = dn['signal'].map(SIG); dn['target'] = dn['target'].map(TGT)
settings = [dict(), dict(ewma_span=6.0, warmup_periods=4, extra_values=extras),
            dict(rolling_span=8, warmup_periods=0, hac_lags=2, confidence_level=0.9),
            dict(ewma_span=4.0, scale_ewma_span_by_horizon=True, warmup_periods=2, as_of='2017-09-30')]
with open(os.path.join(out, 'sig_summary.txt'), 'w') as f:
    for st in settings:
        rep = compute_signal_ic_summary(dn, group_by=['fund'], **st)
        f.write('\n'.join(summary_lines(rep, st.get('extra_values', []))) + '\n')

stdz = standardise_scores_at_formation(obs, signals=['s1', 's2'], group_by=['fund'], min_history=6)
with open(os.path.join(out, 'sig_standardise.txt'), 'w') as f:
    f.write(' '.join(F(v) for v in stdz['s1_std']) + '\n')
    f.write(' '.join(F(v) for v in stdz['s2_std']) + '\n')
print('part 1 done')

# ================================================================ part 2
from qis.perfstats.forward_return_targets import ForwardReturnAdjustment
from qis.perfstats.signal_ic_attribution import (compute_beta_reuse_ic, compute_cross_fit_ic,
                                                 decompose_rank_ic, decompose_signal_covariance)
from qis.perfstats.grouped_asset_ic import compute_grouped_asset_ic
from qis.perfstats.rolling_signal_monitor import compute_rolling_signal_monitor
from qis.portfolio.signal_data import StrategySignalData

HEDGE = {'score_factor': 1, 'joint': 2}
def write_cross_fit(fname, report, folds, hedge_map):
    with open(os.path.join(out, fname), 'w') as f:
        f.write(f'{len(folds)}\n')
        for r in folds.itertuples():
            f.write(f"{r.horizon} {D(r.formation_date)} {D(r.realisation_date)} {r.n_assets} {hedge_map[r.hedge]} "
                    f"{1 if r.score_fold == 'A' else 2} {F(r.same)} {F(r.disjoint)}\n")
        s = report.summary
        f.write(f'{len(s)}\n')
        for r in s.to_dict('records'):
            ic = [r['n_valid'], r['n_selected'], r['effective_n'], r['mean_ic'], r['std_ic'], r['ic_ir'], r['hit_rate'],
                  r['ic_hac_se'], r['ic_lower'], r['ic_upper'], r['ic_pvalue'], INF[r['inference']], r['effective_hac_lags']]
            pr = [r['n_paired_valid'], r['n_paired_selected'], r['paired_effective_n'], r['mean_ic_minus_reference'],
                  r['difference_hac_se'], r['difference_lower'], r['difference_upper'], r['difference_pvalue'],
                  INF[r['paired_inference']]]
            f.write(f"{hedge_map[r['hedge']]} {r['horizon']} {1 if r['target'] == 'same' else 2} {r['n_windows']} "
                    f"{F(r['mean_n_assets'])} " + ' '.join(F(v) for v in ic + pr) + '\n')

# beta reuse (as signal_ic_attribution_test)
rng = np.random.default_rng(427196)
bdates = pd.date_range('2010-01-31', periods=64, freq='ME')
bx = pd.DataFrame(rng.normal(size=(64, 2)), index=bdates, columns=['market', 'bond'])
by = pd.DataFrame(rng.normal(size=(64, 7)), index=bdates, columns=list('abcdefg'))
bx.index.name = 'date'; by.index.name = 'date'
bx.to_csv(os.path.join(out, 'sig_beta_x.csv'), float_format='%.17g', date_format='%Y-%m-%d')
by.to_csv(os.path.join(out, 'sig_beta_y.csv'), float_format='%.17g', date_format='%Y-%m-%d')
report, folds = compute_beta_reuse_ic(by, bx, bdates[25:], score_factor='market', beta_ewma_span=8,
                                      horizons=[1, 3], warmup_periods=4)
write_cross_fit('sig_beta_reuse.txt', report, folds, HEDGE)

# general cross fit with eligibility and random snapshots
rng = np.random.default_rng(77)
inc = by.iloc[:, :6]
decisions = bdates[10:50]
fac = bx
fold_scores = tuple(pd.DataFrame(rng.normal(size=(len(decisions), 6)), index=decisions, columns=inc.columns)
                    for _ in range(2))
fold_scores[1].iloc[3, 2] = np.nan
elig = pd.DataFrame(rng.uniform(size=(len(decisions), 6)) > 0.1, index=decisions, columns=inc.columns)
snap_dates = bdates[8:52:3]
hedges, snaps_out = {}, []
for hname in ('h1', 'h2'):
    pair = []
    for fold in range(2):
        snaps = {}
        for d in snap_dates:
            m = pd.DataFrame(rng.normal(0.4, 0.3, (6, 2)), index=inc.columns, columns=['market', 'bond'])
            snaps[d] = m
            snaps_out.append(m.to_numpy().ravel(order='F'))
        pair.append(ForwardReturnAdjustment({'ME': fac}, snaps))
    hedges[hname] = tuple(pair)
report, folds = compute_cross_fit_ic(decisions, {'ME': inc}, fold_scores, hedges, horizons=[1, 2], eligible=elig,
                                     min_obs_per_date=4, ewma_span=5.0, hac_lags=2, warmup_periods=3)
write_cross_fit('sig_cross_fit.txt', report, folds, {'h1': 1, 'h2': 2})
with open(os.path.join(out, 'sig_cross_fit_in.txt'), 'w') as f:
    f.write(f'{len(decisions)} {len(snap_dates)}\n')
    f.write(' '.join(D(d) for d in decisions) + '\n')
    f.write(' '.join(D(d) for d in snap_dates) + '\n')
    for fs in fold_scores:
        f.write(' '.join(F(v) for v in fs.to_numpy().ravel(order='F')) + '\n')
    f.write(' '.join(str(int(v)) for v in elig.to_numpy().ravel(order='F')) + '\n')
    for s_ in snaps_out:
        f.write(' '.join(F(v) for v in s_) + '\n')

# rank IC attribution and covariance split
rng = np.random.default_rng(5)
rdates = pd.date_range('2018-01-31', periods=30, freq='ME')
sc = pd.DataFrame(np.round(rng.normal(size=(30, 6)), 1), index=rdates, columns=list('abcdef'))
oc = pd.DataFrame(rng.normal(size=(30, 6)), index=rdates, columns=list('abcdef'))
wts = pd.Series(rng.uniform(size=30), index=rdates)
wts.iloc[[2, 9]] = 0.0; wts.iloc[5] = np.nan
fixed = decompose_rank_ic(sc, oc, wts)
sc2 = sc.copy(); oc2 = oc.copy()
sc2.iloc[[1, 7], [0, 3]] = np.nan; oc2.iloc[[2, 4], [5, 1]] = np.nan
vary = decompose_rank_ic(sc2, oc2, wts, varying_membership=True)
cov = decompose_signal_covariance(sc, oc[list('fedcba')])
with open(os.path.join(out, 'sig_rank_attr.txt'), 'w') as f:
    for df in (sc, oc, sc2, oc2):
        f.write(' '.join(F(v) for v in df.to_numpy().ravel(order='F')) + '\n')
    f.write(' '.join(F(v) for v in wts) + '\n')
    for res_ in (fixed, vary):
        for c in ['mean_score_rank', 'mean_outcome_rank', 'persistent', 'within']:
            f.write(' '.join(F(v) for v in res_[c]) + '\n')
    f.write(' '.join(F(cov[k]) for k in ['pooled', 'persistent', 'common', 'within']) + '\n')

# grouped asset IC on the matched panel
cls_static = {1: 1, 2: 2, 3: 3, 4: 1, 5: 2, 6: 3, 7: 1, 8: 2, 9: None}
obs_g = obs.copy()
obs_g['cls'] = obs_g.asset.map(cls_static).astype(object)
obs_d = obs_g.copy()
obs_d.loc[(obs_d.asset == 2) & (obs_d.formation_date > fdates[18]), 'cls'] = 3
obs_d.loc[(obs_d.asset == 5) & (obs_d.formation_date > fdates[25]), 'cls'] = None
with open(os.path.join(out, 'sig_grouped_cls.txt'), 'w') as f:
    for o_ in (obs_g, obs_d):
        f.write(' '.join('0' if v is None or pd.isna(v) else str(int(v)) for v in o_['cls']) + '\n')
gargs = dict(signals=['s1', 's2'], targets=['raw', 'adj1', 'adj2'], reference_target='raw', group_column='cls',
             scope={'fund': 1}, min_dates=8)
with open(os.path.join(out, 'sig_grouped.txt'), 'w') as f:
    for o_ in (obs_g, obs_d):
        g = compute_grouped_asset_ic(o_, **gargs)
        rws = g.rows
        f.write(f"{int(g.static)} {len(rws)}\n")
        for r in rws.itertuples():
            c = 0 if r.cls is None or pd.isna(r.cls) else int(r.cls)
            f.write(f"{int(r.is_total)} {c} {r.horizon} {r.asset} {SAMPLE[r.sample]} {SIG[r.signal]} {TGT[r.target]} "
                    f"{r.n_dates} {F(r.ic)} {F(r.slope)}\n")
        for (sg, tg, hz, order) in [('s1', 'raw', 1, None), ('s2', 'adj1', 3, None), ('s1', 'adj2', 3, [3, 1, 2, 4])]:
            pg = g.page(signal=sg, target=tg, horizon=hz, target_unit='u', horizon_unit='m', group_order=order)
            dd = pg.distributions
            f.write(f'{len(dd)}\n')
            for r in dd.itertuples():
                f.write(f"{r.population_id} {1 if r.metric == 'ic' else 2} {r.n_assets} {r.n_eligible_assets} "
                        f"{r.n_defined} {r.n_excluded} {r.n_windows} {r.n_eligible} {r.n_missing_score} "
                        f"{r.n_missing_target} {r.n_dates} {F(r.q1)} {F(r.median)} {F(r.q3)} {F(r.whisker_low)} "
                        f"{F(r.whisker_high)} {F(r.positive_fraction)} {F(r.std)}\n")

# rolling signal monitor
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
lr = np.log(prices).diff().loc['2019-01-01':'2021-06-30']
mom = np.log(prices).diff(60).loc['2019-01-01':'2021-06-30']
bme = pd.date_range('2019-01-01', '2021-06-30', freq='BME')
msig = mom.reindex(bme)
mgroups = pd.Series({'SPY': 'eq', 'TLT': 'rates', 'GLD': 'cmd', 'HYG': 'credit', 'EEM': 'eq'})
gc = {'eq': 1, 'rates': 2, 'cmd': 3, 'credit': 4}
qdates = pd.date_range('2018-12-31', '2021-06-30', freq='QE')
elig_m = pd.DataFrame(True, index=qdates, columns=lr.columns, dtype=object)
elig_m.iloc[3, 1] = False; elig_m.iloc[5, 4] = None; elig_m.iloc[7, 0] = False
lr.index.name = 'date'; msig.index.name = 'date'
lr.to_csv(os.path.join(out, 'sig_mon_returns.csv'), float_format='%.17g', date_format='%Y-%m-%d')
msig.to_csv(os.path.join(out, 'sig_mon_signals.csv'), float_format='%.17g', date_format='%Y-%m-%d')
em = elig_m.map(lambda v: 'nan' if v is None else str(int(bool(v))))
with open(os.path.join(out, 'sig_mon_meta.txt'), 'w') as f:
    f.write(' '.join(str(gc[g]) for g in mgroups) + '\n')
    f.write(f'{len(qdates)}\n')
    for d, row in em.iterrows():
        f.write(D(d) + ' ' + ' '.join(row) + '\n')
mlags = (('W', 7), ('1M', 30), ('Q', 91))
with open(os.path.join(out, 'sig_monitor.txt'), 'w') as f:
    for mode, kw in [('historical', dict(start='2020-01-01')),
                     ('pearson', dict(eligibility=elig_m, start='2019-09-01', as_of='2021-03-31'))]:
        mon = compute_rolling_signal_monitor(lr, msig, mgroups, mode=mode, lags=mlags, **kw)
        for lab, _ in mlags:
            a = mon.assets[lab]
            f.write(f'{a.shape[0]}\n')
            f.write(' '.join(F(v) for v in a.to_numpy().ravel(order='F')) + '\n')
        dd = mon.dated
        for lab, _ in mlags:
            for gname in ['Total', 'eq', 'rates', 'cmd', 'credit']:
                sub = dd[(dd.lag == lab) & (dd.group == gname)]
                f.write(' '.join(str(v) for v in sub.n_assets) + '\n')
                f.write(' '.join(F(v) for v in sub['median']) + '\n')
        for r in mon.boxes.itertuples():
            f.write(f"{r.n_dates} {F(r.q1)} {F(r.median)} {F(r.q3)} {F(r.whisker_low)} {F(r.whisker_high)}\n")

# strategy signal data attribution
rng = np.random.default_rng(91)
sdates = pd.bdate_range('2020-01-01', '2021-03-31'); NS = len(sdates)
tick = [f'T{i}' for i in range(6)]
mk = lambda s: pd.DataFrame(np.cumsum(rng.normal(0, s, (NS, 6)), axis=0), index=sdates, columns=tick)
mo_, ca_, tv_, lv_ = mk(0.1), mk(0.05), mk(0.01) + 1.0, mk(0.02) + 2.0
wt_ = 0.3 * mo_ + 0.2 * ca_ - 0.5 * tv_ + 0.1 * lv_ + mk(0.03)
mo_.iloc[[5, 100], 2] = np.nan
lrt = pd.DataFrame(rng.normal(0, 0.01, (NS, 6)), index=sdates, columns=tick)
sig_ = mk(0.2)
ssd = StrategySignalData(log_returns=lrt, ra_carry=ca_, momentum=mo_, signal=sig_, instrument_target_vols=tv_,
                         instrument_portfolio_leverages=lv_, weights=wt_)
ssd_nc = StrategySignalData(log_returns=lrt, momentum=mo_, signal=sig_, instrument_target_vols=tv_,
                            instrument_portfolio_leverages=lv_, weights=wt_)
with open(os.path.join(out, 'sig_data_in.txt'), 'w') as f:
    for df in (lrt, ca_, mo_, sig_, tv_, lv_, wt_):
        f.write(' '.join(F(v) for v in df.to_numpy().ravel(order='F')) + '\n')
    f.write(' '.join(D(d) for d in sdates) + '\n')
def pred_lines(pred):
    cols = list(pred.columns)
    lines = [f'{len(pred)} {len(cols)}']
    for t, r in pred.iterrows():
        lines.append(' '.join(F(r[c]) for c in cols))
    return lines
with open(os.path.join(out, 'sig_data.txt'), 'w') as f:
    p, m, per = ssd.estimate_signal_changes_joint(sample_size=21)
    f.write(' '.join(F(v) for v in m.params) + f' {F(m.rsquared)} {D(per.start)} {D(per.end)}\n')
    f.write('\n'.join(pred_lines(p)) + '\n')
    p, m, per = ssd_nc.estimate_signal_changes_joint(sample_size=None, freq='ME')
    f.write(' '.join(F(v) for v in m.params) + f' {F(m.rsquared)} {D(per.start)} {D(per.end)}\n')
    f.write('\n'.join(pred_lines(p)) + '\n')
    p, ms = ssd.estimate_signal_changes_individual(sample_size=21, tickers=['T1', 'T3', 'T4'])
    f.write('\n'.join(pred_lines(p)) + '\n')
    gd = pd.Series([2, 1, 2, 1, 1, 2], index=tick)
    ps, ms, per = ssd.estimate_signal_changes_by_groups(group_data=gd, sample_size=10)
    for gname, p in ps.items():
        f.write(f'{gname} ' + ' '.join(F(v) for v in ms[gname].params) + '\n')
        f.write('\n'.join(pred_lines(p)) + '\n')
    cur = ssd.get_current_signal_by_groups(group_data=gd)
    tot = cur['Total by groups']
    f.write(' '.join(F(v) for v in tot.to_numpy().ravel()) + '\n')
    d = ssd.asdiff(freq='ME', sample_size=None)
    f.write(f'{len(d.weights)} ' + ' '.join(D(x) for x in d.weights.index) + '\n')
    f.write(' '.join(F(v) for v in d.weights.to_numpy().ravel(order='F')) + '\n')
print('part 2 done')
