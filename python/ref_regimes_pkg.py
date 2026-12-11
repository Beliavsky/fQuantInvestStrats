"""Reference outputs of the qis.regimes package, estimate_cond_regression
(qis.plots.derived.regime_scatter), estimate_classification_scatter (qis.plots.scatter) and
x_bins_cut / add_quantile_classification (qis.utils.df_cut) for test/test_regimes_pkg.f90.
Matrices are written as text: a line 'nrows ncols' then the rows; label lists one per line.
Regime codes are the 0-based categorical codes, -1 for an unclassified period. Bootstrap
indices are written 0-based exactly as numpy generated them, so the Fortran kernels can be fed
the same resamples."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
from qis.regimes import (partition as pt, nulls as nl, covariance as cv, betas as bt,
                         premium as pr, ewma as ew)
from qis.perfstats.regime_classifier import BenchmarkReturnsQuantilesRegime, RegimeClassifier
from qis.plots.derived.regime_scatter import estimate_cond_regression
from qis.plots.scatter import estimate_classification_scatter
from qis.utils.df_cut import x_bins_cut, add_quantile_classification
from qis.models.bootstrap.bootstrap_numba import BootstrapType, generate_bootstrapped_indices

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')
out = os.path.join(data, 'ref')
os.makedirs(out, exist_ok=True)
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
RC = RegimeClassifier.REGIME_COLUMN


def save_mat(a, name, fmt='%.17g'):
    a = np.asarray(a, dtype=float)
    if a.ndim == 1:
        a = a.reshape(-1, 1)
    with open(os.path.join(out, 'regpkg_' + name), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        np.savetxt(f, a, fmt=fmt)


def save_labels(labels, name):
    with open(os.path.join(out, 'regpkg_' + name), 'w') as f:
        f.write(f'{len(labels)}\n')
        for x in labels:
            f.write(f'{x}\n')


def codes_of(sampled, labels):
    reg = sampled[RC].astype(object)
    return np.array([labels.index(v) if isinstance(v, str) else -1 for v in reg])


rets = qis.to_returns(prices, freq='ME')     # monthly, first row all NaN, EEM starts late
save_mat(rets.to_numpy(), 'returns.txt')
complete = rets.dropna()
save_mat(complete.to_numpy(), 'returns_complete.txt')
Q3 = [0.0, 0.16, 0.84, 1.0]
Q4 = [0.0, 0.1, 0.5, 0.9, 1.0]       # symmetric, Q1..Q4
QA = [0.0, 0.2, 0.7, 1.0]            # asymmetric three buckets
Q5 = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]

# ---- partition
probs = np.concatenate([pt.get_regime_probabilities(q).to_numpy() for q in (None, Q4, QA, Q5)])
save_mat(probs, 'probs.txt')
save_labels(pt.get_regime_ids(None) + pt.get_regime_ids(Q4), 'ids.txt')
codes = []
for q in (None, Q4, Q5):
    s = pt.create_sampled_returns_with_regime_id(rets, 'SPY', q=q)
    codes.append(codes_of(s, pt.get_regime_ids(q)))
save_mat(np.column_stack(codes), 'codes.txt', fmt='%d')
sampled3 = pt.create_sampled_returns_with_regime_id(rets, 'SPY')
sampled4 = pt.create_sampled_returns_with_regime_id(rets, 'SPY', q=Q4)

# ---- nulls
rows = []
for af in (4.0, 12.0):
    for q in (None, Q4, QA):
        for nu in (None, 5.0, 26.0):
            rows.append(nl.compute_regime_null_loadings(af=af, q=q, nu=nu).to_numpy())
save_mat(np.concatenate(rows), 'loadings.txt')
kap = [nl.compute_regime_kappa(af=af, tail_prob=tp, nu=nu)
       for af in (4.0, 12.0) for tp in (0.16, 0.1, 0.3) for nu in (None, 8.0)]
save_mat(kap, 'kappa.txt')
cal = [nl.calibrate_student_t_nu(k) for k in (0.1, 0.5, 2.0, 10.0)]
cal += [nl.calibrate_student_t_nu(2.0, min_nu=6.0)]
save_mat(cal, 'calibrate.txt')
contrib = np.concatenate([nl.compute_null_regime_contributions(0.6, 0.4, 4.0).to_numpy(),
                          nl.compute_null_regime_contributions(0.3, -0.5, 12.0, q=Q4, nu=7.0).to_numpy(),
                          nl.compute_null_regime_contributions(0.8, 0.9, 12.0, q=QA).to_numpy()])
save_mat(contrib, 'contrib.txt')
cp = [nl.compute_convexity_premium(-0.2, 0.5, 0.3, 4.0),
      nl.compute_convexity_premium(0.1, 0.4, -0.6, 12.0, tail_prob=0.1, nu=6.0)]
save_mat(cp, 'cp.txt')
w = np.array([1.0, 0.3, 0.2]); vols = np.array([0.15, 0.1, 0.2]); srs = np.array([0.5, 0.2, -0.1])
rhos = np.array([1.0, -0.3, 0.1]); prem = np.array([0.02, 0.15, 0.05])
save_mat([nl.compute_portfolio_bear_sharpe(w, vols, srs, rhos, prem, 0.14, 4.0),
          nl.compute_portfolio_bear_sharpe(w, vols, srs, rhos, prem, 0.14, 12.0, tail_prob=0.1)],
         'bear_sharpe.txt')
f1 = nl.compute_overlay_blend_frontier(0.5, 0.15, 0.1, 0.2, -0.4, 4.0, premium_a=0.2)
f2 = nl.compute_overlay_blend_frontier(0.5, 0.15, 0.1, 0.2, 0.3, 12.0,
                                       overlay_weights=np.array([0.0, 0.1, 0.5, 0.9]),
                                       tail_prob=0.1)
save_mat(np.vstack([f1.to_numpy(), f2.to_numpy()]), 'frontier.txt')

# ---- covariance
m1, s1 = cv.compute_gaussian_regime_moments(0.04)
m2, s2 = cv.compute_gaussian_regime_moments(0.05, benchmark_mean=0.006, q=Q4)
save_mat(np.concatenate([m1, s1, m2, s2]), 'gauss_moments.txt')
complete3 = pt.create_sampled_returns_with_regime_id(complete, 'SPY')
mom = cv.compute_sample_regime_moments(sampled3, 'SPY')
save_mat(mom.to_numpy(), 'sample_moments.txt')
cov_s = cv.compute_regime_mixture_covar_from_sample(complete3, 'SPY', af=12.0)
save_mat(cov_s.to_numpy(), 'covar_from_sample.txt')
frozen = bt.compute_regime_betas(complete3, 'SPY', af=12.0)
frozen = frozen * 1.1      # perturbed frozen sheet
cov_f = cv.compute_regime_mixture_covar_from_sample(complete3, 'SPY', af=12.0, betas=frozen)
save_mat(frozen[['beta_bear', 'beta_normal', 'beta_bull', 'idio_vol']].to_numpy(), 'frozen.txt')
save_mat(cov_f.to_numpy(), 'covar_frozen.txt')
betas_in = pd.DataFrame([[1.0, 1.0, 1.0], [0.5, 0.2, -0.1], [-0.3, 0.1, 0.4]],
                        index=['B', 'X', 'Y'], columns=['Bear', 'Normal', 'Bull'])
idio = pd.Series([0.0, 0.001, 0.002], index=['B', 'X', 'Y'])
cov_d = cv.compute_regime_mixture_covar(betas_in, idio, m1, s1, af=12.0)
pp = pd.Series([0.2, 0.5, 0.3], index=['Bear', 'Normal', 'Bull'])
cov_p = cv.compute_regime_mixture_covar(betas_in, idio, m1, s1, af=4.0, regime_probs=pp)
save_mat(np.vstack([cov_d.to_numpy(), cov_p.to_numpy()]), 'covar_direct.txt')

# ---- betas
b3 = bt.compute_regime_betas(sampled3, 'SPY', af=12.0)
b4 = bt.compute_regime_betas(sampled4, 'SPY', af=4.0, min_periods=10)
save_mat(b3.to_numpy(dtype=float), 'betas3.txt')
save_mat(b4.to_numpy(dtype=float), 'betas4.txt')
n_boot, block = 40, 12
idx = np.asarray(generate_bootstrapped_indices(num_data_index=len(complete),
                                               bootstrap_type=BootstrapType.STATIONARY,
                                               num_samples=n_boot, index_length=len(complete),
                                               block_size=block, seed=7))
save_mat(idx, 'betas_boot_idx.txt', fmt='%d')
bb = bt.compute_regime_betas_bootstrap(complete, 'SPY', af=12.0, block_size=block, n_boot=n_boot)
save_mat(bb.to_numpy(), 'betas_boot.txt')

# ---- premium
t1 = pr.compute_regime_premium_table(sampled3, 'SPY', af=12.0)
t2 = pr.compute_regime_premium_table(sampled3, 'SPY', af=12.0, nu=8.0)
t3 = pr.compute_regime_premium_table(sampled4, 'SPY', af=4.0, q=Q4)
save_mat(t1.to_numpy(), 'premium1.txt')
save_mat(t2.to_numpy(), 'premium2.txt')
save_mat(t3.to_numpy(), 'premium3.txt')
n_boot_p, block_p = 200, 8
pb = pr.compute_regime_premium_bootstrap(rets, 'SPY', af=12.0, block_size=block_p, n_boot=n_boot_p)
save_mat(pb.to_numpy(), 'premium_boot.txt')
pb2 = pr.compute_regime_premium_bootstrap(rets, 'SPY', af=12.0, q=Q4, block_size=6, n_boot=100,
                                          seed=3, ci=0.9)
save_mat(pb2.to_numpy(), 'premium_boot2.txt')
for tag, bs, nb, seed in (('1', block_p, n_boot_p, 7), ('2', 6, 100, 3)):
    for asset in ['TLT', 'GLD', 'HYG', 'EEM']:
        n = len(rets[[asset, 'SPY']].dropna())
        ii = np.asarray(generate_bootstrapped_indices(num_data_index=n,
                                                      bootstrap_type=BootstrapType.STATIONARY,
                                                      num_samples=nb, index_length=n,
                                                      block_size=bs, seed=seed))
        save_mat(ii, f'premium_boot{tag}_idx_{asset}.txt', fmt='%d')

# ---- regime-time EWMA
for span in (40.0, 10.0):
    a = ew.compute_regime_ewm_avg(sampled3, span=span)
    b, iv = ew.compute_regime_ewm_betas(sampled3, 'SPY', span=span)
    save_mat(a.to_numpy(dtype=float), f'ewm_avg_{int(span)}.txt')
    save_mat(b.to_numpy(dtype=float), f'ewm_betas_{int(span)}.txt')
    save_mat(iv.to_numpy(dtype=float), f'ewm_idio_{int(span)}.txt')
a = ew.compute_regime_ewm_avg(sampled4, span=20.0)
b, iv = ew.compute_regime_ewm_betas(sampled4, 'SPY', span=20.0)
save_mat(a.to_numpy(dtype=float), 'ewm_avg_q4.txt')
save_mat(b.to_numpy(dtype=float), 'ewm_betas_q4.txt')
save_mat(iv.to_numpy(dtype=float), 'ewm_idio_q4.txt')

# ---- conditional regression
c1 = estimate_cond_regression(prices, 'SPY')
c2 = estimate_cond_regression(prices, 'SPY', regime_classifier=BenchmarkReturnsQuantilesRegime(freq='ME'),
                              drop_benchmark=False, is_add_alpha=True)
c3 = estimate_cond_regression(prices, 'SPY', regime_classifier=BenchmarkReturnsQuantilesRegime(freq='ME', q=4),
                              min_period=110)
save_mat(c1.to_numpy(dtype=float), 'cond_reg1.txt')
save_mat(c2.to_numpy(dtype=float), 'cond_reg2.txt')
save_mat(c3.to_numpy(dtype=float), 'cond_reg3.txt')

# ---- df_cut and classification scatter
a = np.array([-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, np.nan, -1.0001, 3.0])
bins = np.array([-1.0, 0.0, 1.0, 2.0])
cut_codes, cut_labels = [], []
for kw in (dict(), dict(lower_infinite=False), dict(upper_infinite=False),
           dict(right=False), dict(include_lowest=True, upper_infinite=False),
           dict(is_value_labels=False, value_label='r', bucket_prefix='p_'),
           dict(xvar_format='{:.1f}', lower_infinite=False, upper_infinite=True, right=False)):
    c, lab = x_bins_cut(a, bins, **kw)
    c = pd.Series(pd.Categorical(c, categories=lab) if not hasattr(c, 'codes') else c)
    cut_codes.append(np.asarray(pd.Categorical(c).codes if not hasattr(c, 'cat') else c.cat.codes))
    cut_labels += list(lab)
c = x_bins_cut(a, bins, lower_infinite=False, upper_infinite=False)
cut_codes.append(np.asarray(c.codes))
c = x_bins_cut(a, bins, lower_infinite=False, upper_infinite=False, include_lowest=True)
cut_codes.append(np.asarray(c.codes))
c = x_bins_cut(a, bins, lower_infinite=False, upper_infinite=False, right=False)
cut_codes.append(np.asarray(c.codes))
save_mat(np.column_stack(cut_codes), 'cut_codes.txt', fmt='%d')
save_labels(cut_labels, 'cut_labels.txt')

df = 100.0 * complete[['SPY', 'HYG']]
for k, nbk in enumerate((None, 4, np.array([0.25, 0.5, 0.9]))):
    d, lab = add_quantile_classification(df, x_column='SPY', num_buckets=nbk)
    hue = d['hue'].reindex(df.index)
    save_mat(np.array([lab.index(h) for h in hue]), f'quantile_class{k + 1}.txt', fmt='%d')
    save_labels(lab, f'quantile_class{k + 1}_labels.txt')
s1 = estimate_classification_scatter(df[['SPY', 'HYG']])
s2 = estimate_classification_scatter(df[['SPY', 'HYG']], num_buckets=4)
save_mat(np.column_stack([s1.index.to_numpy(), s1.to_numpy()]), 'class_scatter1.txt')
save_mat(np.column_stack([s2.index.to_numpy(), s2.to_numpy()]), 'class_scatter2.txt')
print('written regpkg references to', out)
