"""Reference outputs of qis.perfstats.regime_classifier and qis.utils.quantile_buckets for
test/test_regimes.f90. Matrices are written as text: a line 'nrows ncols' then the rows.
Regime codes are the 0-based categorical codes, -1 for an unclassified period."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.perfstats.returns as ret
import qis.utils.quantile_buckets as qb
import qis.perfstats.regime_classifier as rc
from qis.perfstats.config import PerfParams, ReturnTypes, RegimeData, SharpeConvention
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')
out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)


def save_mat(a, name, fmt='%.17g'):
    a = np.asarray(a, dtype=float)
    if a.ndim == 1:
        a = a.reshape(-1, 1)
    with open(os.path.join(out, name), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        np.savetxt(f, a, fmt=fmt)


# ---- quantile buckets
probs = np.concatenate([qb.get_quantile_probabilities(3), qb.get_quantile_probabilities(7),
                        qb.get_quantile_probabilities(10)])
save_mat(probs, 'qb_probs.txt')
x = ret.to_returns(prices['SPY'], freq='W-FRI').to_numpy()
x = np.round(x, 3)  # ties on the edges
x[[5, 17]] = np.nan
x[40] = np.inf
save_mat(x, 'qb_x.txt')
p = np.array([0.0, 0.1, 0.16, 0.25, 1.0 / 3.0, 0.5, 0.84, 0.9, 1.0])
save_mat(qb.compute_sample_quantiles(x, p), 'qb_quantiles.txt')
codes = np.column_stack([qb.compute_bucket_codes(x, 3), qb.compute_bucket_codes(x, 10),
                         qb.compute_bucket_codes(x, np.array([0.0, 0.16, 0.84, 1.0])),
                         qb.compute_bucket_codes(x, 7)])
save_mat(codes, 'qb_codes.txt', fmt='%d')
y = np.array([-0.05, -0.01, 0.0, 0.002, 0.01, np.nan, 0.05])
save_mat(qb.assign_bucket_codes(y, qb.compute_quantile_edges(x, 4)), 'qb_assign.txt', fmt='%d')
try:
    qb.compute_bucket_codes(np.array([1.0, 1.0, 1.0, 1.0, 2.0]), 3)
    occupied = -1
except qb.EmptyQuantileBucketError as e:
    occupied = e.num_occupied
save_mat([occupied], 'qb_empty.txt', fmt='%d')

# ---- regime classifiers and tables
def regime_codes(df, labels):
    reg = df[rc.RegimeClassifier.REGIME_COLUMN]
    return np.array([labels.index(v) if isinstance(v, str) and v in labels else -1 for v in reg.astype(object)])


def save_case(name, classifier, sharpe_convention=SharpeConvention.PA, additive=True):
    kw = rc._regime_table_kwargs(prices, 'SPY', PerfParams(sharpe_convention=sharpe_convention), classifier.freq)
    sr = classifier.compute_sampled_returns_with_regime_id(**kw['regime_id_func_kwargs'])
    labels = classifier.get_regime_ids()
    save_mat(sr.drop(columns=['regime']).to_numpy(), f'regime_{name}_returns.txt')
    save_mat(regime_codes(sr, labels), f'regime_{name}_codes.txt', fmt='%d')
    _, datas = classifier.compute_regimes_pa_perf_table(
        prices=prices, benchmark='SPY', perf_params=PerfParams(sharpe_convention=sharpe_convention),
        additive_pa_returns_to_pa_total=additive)
    tabs = [datas[k].to_numpy() for k in (RegimeData.REGIME_AVG, RegimeData.REGIME_PA, RegimeData.REGIME_SHARPE)]
    save_mat(np.hstack(tabs), f'regime_{name}_tables.txt')


save_case('q_qe_pa', rc.BenchmarkReturnsQuantilesRegime(freq='QE'))
save_case('q_qe_arith', rc.BenchmarkReturnsQuantilesRegime(freq='QE'), SharpeConvention.ARITHMETIC)
save_case('q_qe_noadd', rc.BenchmarkReturnsQuantilesRegime(freq='QE'), additive=False)
save_case('q_me4_log', rc.BenchmarkReturnsQuantilesRegime(freq='ME', q=4, return_type=ReturnTypes.LOG),
          SharpeConvention.LOG)
save_case('q_me4_arith', rc.BenchmarkReturnsQuantilesRegime(freq='ME', q=4, return_type=ReturnTypes.LOG),
          SharpeConvention.ARITHMETIC)
save_case('pn_me', rc.BenchmarkReturnsPositiveNegativeRegime(freq='ME'))
save_case('pn_me_log', rc.BenchmarkReturnsPositiveNegativeRegime(freq='ME'), SharpeConvention.LOG)
save_case('vol_qe', rc.BenchmarkVolsQuantilesRegime(freq='QE', q=3), SharpeConvention.ARITHMETIC)
save_case('vol_me', rc.BenchmarkVolsQuantilesRegime(freq='ME', q=4))

# ---- returns-level decomposition
r = ret.to_returns(prices, freq='ME')
dec = [rc.compute_regime_sharpe_decomposition(r, r['SPY'], af=12.0),
       rc.compute_regime_sharpe_decomposition(r, r['SPY'], af=12.0, sharpe_convention=SharpeConvention.LOG,
                                              q=5, is_add_total=False),
       rc.compute_regime_sharpe_decomposition(r, r['SPY'], af=12.0, q=np.array([0.0, 0.25, 0.75, 1.0]), ddof=0)]
save_mat(r.to_numpy(), 'regime_dec_returns.txt')
save_mat(np.hstack([d.to_numpy() for d in dec]), 'regime_dec.txt')
print('done')
