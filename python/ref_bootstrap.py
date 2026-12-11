"""Reference outputs of qis.models.bootstrap.bootstrap_numba for test/test_bootstrap.f90.

numba's random stream cannot be reproduced in Fortran, so the draws the qis kernels consume
are recorded here by @njit replicas that seed numba's generator identically and make the same
calls in the same order. The replicas are checked against the qis indices before saving; the
Fortran index kernels fed with the recorded draws must return the qis indices exactly.
Matrices are written as text: a line 'nrows ncols' then the rows. 3-d draw sets
(index_length, ncols, num_samples) are written with the samples stacked along the rows.
Indices are written 1-based (Fortran convention)."""
import os, sys, warnings
import numpy as np, pandas as pd
from numba import njit
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.models.bootstrap.bootstrap_numba as bn
from qis.models.bootstrap.bootstrap_numba import BootstrapType
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')
out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)


def save_mat(a, name, fmt='%.17g'):
    a = np.asarray(a)
    if a.ndim == 1:
        a = a.reshape(-1, 1)
    with open(os.path.join(out, name), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        np.savetxt(f, a, fmt=fmt)


def save_list(arrays, name):
    save_mat(np.vstack([np.asarray(a, dtype=float) for a in arrays]), name)


@njit
def rec_iid(n, ns, il, seed):
    np.random.seed(seed)
    nb = (il + n - 1) // n
    draws = np.zeros(ns * nb * n, dtype=np.int64)
    pos = 0
    for idx in range(ns):
        previous_index, next_index = 0, 0
        while next_index < il:
            ran = np.random.randint(low=0, high=n, size=n)
            for k in range(n):
                draws[pos] = ran[k]
                pos += 1
            next_index = min(previous_index + n, il)
            previous_index = next_index
    return draws[:pos]


@njit
def rec_stationary(n, ns, nb, block_size, min_block_size, seed):
    np.random.seed(seed)
    starts = np.zeros(ns * nb, dtype=np.int64)
    blocks = np.zeros(ns * nb, dtype=np.int64)
    pos = 0
    for idx in range(ns):
        next_index = 0
        while next_index < nb:
            s = np.random.randint(low=0, high=n)
            b = np.random.geometric(1.0 / block_size)
            starts[pos] = s
            blocks[pos] = b
            pos += 1
            bb = b if b >= min_block_size else min_block_size
            next_index += min(bb, nb - next_index)
    return starts[:pos], blocks[:pos]


@njit
def rec_fixed(n, ns, nb, block_size, seed):
    np.random.seed(seed)
    starts = np.zeros(ns * nb, dtype=np.int64)
    pos = 0
    for idx in range(ns):
        next_index = 0
        while next_index < nb:
            starts[pos] = np.random.randint(low=0, high=n)
            pos += 1
            next_index += min(block_size, nb - next_index)
    return starts[:pos]


# ---- index kernels with recorded draws
n, ns, il, seed = 50, 3, 120, 11
ind = bn.generate_bootstrapped_indices(n, BootstrapType.IID, num_samples=ns, index_length=il, seed=seed)
d = rec_iid(n, ns, il, seed)
nbat = (il + n - 1) // n
assert np.array_equal(ind, np.column_stack([d[i * nbat * n:i * nbat * n + il] for i in range(ns)]))
save_mat(d + 1, 'bootstrap_iid_draws.txt', fmt='%d')
save_mat(ind + 1, 'bootstrap_iid_indices.txt', fmt='%d')

n, ns, il, bs, mbs, seed = 200, 3, 300, 20, 3, 5
ind = bn.generate_bootstrapped_indices(n, BootstrapType.STATIONARY, num_samples=ns, index_length=il,
                                       block_size=bs, min_block_size=mbs, seed=seed)
s, b = rec_stationary(n, ns, il, bs, mbs, seed)
def rebuild(n, ns, il, starts, blocks, mbs):
    out, pos = np.zeros((il, ns), dtype=int), 0
    for i in range(ns):
        nxt = 0
        while nxt < il:
            f = min(max(blocks[pos], mbs), il - nxt)
            out[nxt:nxt + f, i] = (starts[pos] + np.arange(f)) % n
            nxt += f; pos += 1
    return out
assert np.array_equal(ind, rebuild(n, ns, il, s, b, mbs))
save_mat(np.column_stack([s + 1, b]), 'bootstrap_stat_draws.txt', fmt='%d')
save_mat(ind + 1, 'bootstrap_stat_indices.txt', fmt='%d')

n, ns, il, bs, seed = 200, 2, 250, 30, 9
ind = bn.generate_bootstrapped_indices(n, BootstrapType.FIXED_BLOCK, num_samples=ns, index_length=il,
                                       block_size=bs, seed=seed)
s = rec_fixed(n, ns, il, bs, seed)
assert np.array_equal(ind, rebuild(n, ns, il, s, np.full(len(s), bs), 1))
save_mat(s + 1, 'bootstrap_fixed_draws.txt', fmt='%d')
save_mat(ind + 1, 'bootstrap_fixed_indices.txt', fmt='%d')

# ---- data mapping with supplied indices
nt = len(prices.index)
idx = bn.generate_bootstrapped_indices(nt - 1, BootstrapType.STATIONARY, num_samples=3, index_length=300,
                                       block_size=20, seed=3)
save_mat(idx + 1, 'bootstrap_price_indices.txt', fmt='%d')
save_list(bn.bootstrap_price_data(prices, bootstrapped_indices=idx), 'bootstrap_prices_end.txt')
save_list(bn.bootstrap_price_data(prices, bootstrapped_indices=idx, is_log_returns=True, init_to_end=False),
          'bootstrap_prices_log_start.txt')
save_list(bn.bootstrap_data(prices, bootstrapped_indices=idx), 'bootstrap_data.txt')

# ---- AR(1): residuals on gappy data, and paths with a positivity floor
res, icp, beta = bn.compute_ar_residuals(prices)
save_mat(res, 'bootstrap_ar_residuals.txt')
save_mat(np.vstack([icp, beta]), 'bootstrap_ar_coefs.txt')
rng = np.random.default_rng(17)
m = 400
z = rng.standard_normal((m, 2))
fund = np.zeros((m, 2))
fund[0] = [1.0, 2.0]
for t in range(1, m):
    fund[t] = [1.0, 2.0] + np.array([-0.7, 0.9]) * (fund[t - 1] - [1.0, 2.0]) + np.array([0.35, 0.2]) * z[t]
fund = np.abs(fund) + 0.01
fund_df = pd.DataFrame(fund, columns=['a', 'b'])
fund_df.iloc[50, 1] = np.nan
save_mat(fund_df.to_numpy(), 'bootstrap_fund.txt')
res, _, _ = bn.compute_ar_residuals(fund_df)
aidx = bn.generate_bootstrapped_indices(len(res), BootstrapType.IID, num_samples=4, index_length=200, seed=2)
save_mat(aidx + 1, 'bootstrap_ar_indices.txt', fmt='%d')
paths = bn.bootstrap_ar_process(fund_df, bootstrapped_indices=aidx)
floors = bn._get_positive_floor(fund_df, True)
nfloor = sum(int(np.sum(p[:, 0] == floors[0])) for p in paths)
assert nfloor > 0, 'positivity floor not exercised'
save_list(paths, 'bootstrap_ar_paths.txt')
save_list(bn.bootstrap_ar_process(fund_df, bootstrapped_indices=aidx, is_positive=False), 'bootstrap_ar_paths_free.txt')

# ---- joint prices and fundamentals: indices drawn inside qis from the seed
pf_prices = prices[['SPY', 'TLT']]  # complete rows: AR residuals cover every return row
fund_p = pf_prices / pf_prices.mean()
pidx = bn.generate_bootstrapped_indices(nt - 1, BootstrapType.STATIONARY, num_samples=2, index_length=250,
                                        block_size=30, seed=4)
bp, bf = bn.bootstrap_price_fundamental_data({'p': pf_prices}, {'f': fund_p}, num_samples=2, index_length=250,
                                             block_size=30, seed=4, is_price_weighted_fundamentals=True)
save_mat(pidx + 1, 'bootstrap_pf_indices.txt', fmt='%d')
save_list(bp['p'], 'bootstrap_pf_prices.txt')
save_list(bf['f'], 'bootstrap_pf_funds.txt')
print('done')
