"""Speed benchmark of the Python qis package; the Fortran counterpart is example/bench.f90 and
python/bench_report.py joins the two timing files into a markdown table.

Data sets (written to data/bench/ when missing, shared with the Fortran benchmark):
  S  data/prices.csv, 2608 business days x 5 ETFs with missing values (the test data)
  M  synthetic geometric random walks, 5000 business days x 25 assets
  L  synthetic geometric random walks, 10000 business days x 100 assets
plus, per data set, the bootstrap indices (0-based here, 1-based in the file) so that both sides
resample the same rows.

Every case is timed after one warm-up call (numba compilation, pandas caches), which is
reported separately as first_ms. Timed calls repeat until at least MIN_REPS calls and MIN_SEC
seconds (at most MAX_REPS calls); the median is reported. A checksum of each result lets the
report confirm that both sides computed the same thing.

With --impl qis_fast the same cases call the qis_fast package (pyqis/: the Fortran translation
through its C interface) instead of qis, and the timings go to data/bench/qis_fast_times.csv.

usage: python python/bench_qis.py [--sets S,M,L] [--min-sec 1.0] [--impl qis|qis_fast]
"""
import argparse, os, platform, statistics, sys, time, warnings
import numpy as np, pandas as pd

warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis
import qis.perfstats.returns as ret
import qis.perfstats.perf_stats as ps
import qis.models.linear.ewm as ewm
import qis.models.bootstrap.bootstrap_numba as bn
from qis.portfolio.backtester import backtest_model_portfolio
from qis.models.linear.corr_cov_matrix import estimate_rolling_ewma_covar

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(here, '..')
bdir = os.path.join(root, 'data', 'bench')

SETS = {'S': None, 'M': (5000, 25, 11), 'L': (10000, 100, 12)}
N_BOOT = 20          # bootstrap paths per data set
TENSOR_MAX_N = 25    # the (t, n, n) EWM covariance tensor is skipped above this n (memory)
PERF_COLS = ['Sharpe (rf=0)', 'Vol', 'Max DD', 'Skewness']


def prices_path(key):
    return os.path.join(root, 'data', 'prices.csv') if key == 'S' else os.path.join(bdir, f'prices_{key}.csv')


def make_data():
    os.makedirs(bdir, exist_ok=True)
    for key, spec in SETS.items():
        if spec is not None and not os.path.exists(prices_path(key)):
            t, n, seed = spec
            rng = np.random.default_rng(seed)
            vols = rng.uniform(0.05, 0.40, n) / np.sqrt(260.0)
            mus = rng.uniform(-0.02, 0.10, n) / 260.0
            common = rng.standard_normal((t, 1))
            eps = 0.5 * common + np.sqrt(0.75) * rng.standard_normal((t, n))
            lr = mus + vols * eps
            lr[0] = 0.0
            px = 100.0 * np.exp(np.cumsum(lr, axis=0))
            idx = pd.bdate_range('1985-01-01', periods=t)
            cols = [f'A{j + 1:03d}' for j in range(n)]
            df = pd.DataFrame(px, index=idx, columns=cols)
            df.index.name = 'date'
            df.to_csv(prices_path(key), float_format='%.12g', date_format='%Y-%m-%d')
        ipath = os.path.join(bdir, f'boot_idx_{key}.txt')
        if not os.path.exists(ipath):
            nt = len(load_prices(key).index)
            idx = bn.generate_bootstrapped_indices(nt - 1, bn.BootstrapType.STATIONARY, num_samples=N_BOOT,
                                                   index_length=nt - 1, block_size=20, seed=5)
            with open(ipath, 'w') as f:
                f.write(f'{idx.shape[0]} {idx.shape[1]}\n')
                for row in idx:
                    f.write(' '.join(str(int(v) + 1) for v in row) + '\n')


def load_prices(key):
    return pd.read_csv(prices_path(key), index_col=0, parse_dates=True)


def load_indices(key):
    with open(os.path.join(bdir, f'boot_idx_{key}.txt')) as f:
        f.readline()
        return np.loadtxt(f, dtype=np.int64, ndmin=2) - 1


def nsum(a):
    return float(np.nansum(np.asarray(a, dtype=float)))


def implementation(name):
    """the functions timed, from qis or from qis_fast (same signatures)"""
    if name == 'qis':
        return dict(to_returns=ret.to_returns, compute_ewm=ewm.compute_ewm, compute_ewm_vol=ewm.compute_ewm_vol,
                    compute_ewm_covar_tensor=ewm.compute_ewm_covar_tensor,
                    compute_ra_perf_table=ps.compute_ra_perf_table,
                    backtest_model_portfolio=backtest_model_portfolio,
                    estimate_rolling_ewma_covar=estimate_rolling_ewma_covar,
                    bootstrap_price_data=bn.bootstrap_price_data)
    sys.path.insert(0, os.path.join(root, 'pyqis'))
    import qis_fast
    if not qis_fast.available():
        sys.exit('qis_fast library not available: ' + str(qis_fast.load_error()))
    return {k: getattr(qis_fast, k) for k in implementation('qis')}


def cases(prices, idx, f):
    """(name, function, checksum) for one data set, with the functions f of one implementation"""
    r = ret.to_returns(prices)          # inputs of the EWM cases (not timed)
    ra = r.to_numpy()
    n = prices.shape[1]
    w = np.full(n, 1.0 / n)
    out = [
        ('to_returns', lambda: f['to_returns'](prices), nsum),
        ('compute_ewm span=30', lambda: f['compute_ewm'](r, span=30), nsum),
        ('compute_ewm_vol', lambda: f['compute_ewm_vol'](r), nsum),
    ]
    if n <= TENSOR_MAX_N:
        out.append(('compute_ewm_covar_tensor', lambda: f['compute_ewm_covar_tensor'](ra, span=30), nsum))
    out += [
        ('compute_ra_perf_table', lambda: f['compute_ra_perf_table'](prices),
         lambda t: nsum(t[PERF_COLS].to_numpy(dtype=float))),
        ('backtest_model_portfolio QE', lambda: f['backtest_model_portfolio'](prices=prices, weights=w,
                                                                              rebalancing_freq='QE'),
         lambda p: nsum(p.nav)),
        ('estimate_rolling_ewma_covar ME', lambda: f['estimate_rolling_ewma_covar'](prices, rebalancing_freq='ME'),
         lambda d: sum(nsum(v) for v in d.values())),
        (f'bootstrap_price_data {N_BOOT} paths', lambda: f['bootstrap_price_data'](prices, bootstrapped_indices=idx),
         lambda lst: sum(nsum(v) for v in lst)),
    ]
    return out


def time_case(fn, min_reps, min_sec, max_reps):
    t0 = time.perf_counter()
    res = fn()
    first = time.perf_counter() - t0
    times = []
    start = time.perf_counter()
    while len(times) < max_reps and (len(times) < min_reps or time.perf_counter() - start < min_sec):
        t0 = time.perf_counter()
        res = fn()
        times.append(time.perf_counter() - t0)
    return first, statistics.median(times), len(times), res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sets', default='S,M,L')
    ap.add_argument('--min-sec', type=float, default=1.0)
    ap.add_argument('--min-reps', type=int, default=3)
    ap.add_argument('--max-reps', type=int, default=200)
    ap.add_argument('--impl', default='qis', choices=['qis', 'qis_fast'])
    a = ap.parse_args()
    make_data()
    f = implementation(a.impl)
    rows = []
    for key in a.sets.split(','):
        prices = load_prices(key)
        idx = load_indices(key)
        print(f'--- set {key}: {prices.shape[0]} x {prices.shape[1]}')
        for name, fn, chk in cases(prices, idx, f):
            first, med, nrep, res = time_case(fn, a.min_reps, a.min_sec, a.max_reps)
            c = chk(res)
            print(f'{name:36s} {1e3 * med:12.3f} ms  (first {1e3 * first:10.3f} ms, {nrep} reps)  checksum {c:.12g}')
            rows.append((key, prices.shape[0], prices.shape[1], name, 1e3 * med, 1e3 * first, nrep, c))
    out_name = 'python_times.csv' if a.impl == 'qis' else 'qis_fast_times.csv'
    with open(os.path.join(bdir, out_name), 'w') as fh:
        fh.write('set,t,n,case,median_ms,first_ms,reps,checksum\n')
        for r in rows:
            fh.write(f'{r[0]},{r[1]},{r[2]},{r[3]},{r[4]:.6g},{r[5]:.6g},{r[6]},{r[7]:.17g}\n')
    if a.impl != 'qis':
        return
    import numba
    with open(os.path.join(bdir, 'python_env.txt'), 'w') as fh:
        fh.write(f'Python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, '
                f'numba {numba.__version__}\n')


if __name__ == '__main__':
    main()
