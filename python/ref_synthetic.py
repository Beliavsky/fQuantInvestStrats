"""Reference outputs of qis.datasets.synthetic for test/test_synthetic.f90.

numpy's PCG64 Generator cannot be reproduced in Fortran, so the draws are replayed here from
the same seed in the same order as generate_synthetic_prices (market factor, group factors,
normal and Student-t idiosyncratic innovations, then one rng.random(num_dates) per GAPS /
STALE instrument) and saved; the Fortran generator fed with them must return the qis panel.
Matrices are written as text: a line 'nrows ncols' then the rows."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.datasets.synthetic as syn
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data')
out = os.path.join(data, 'ref')
start, end, seed = '2019-01-01', '2021-12-31', 123


def save_mat(a, name, fmt='%.17g'):
    a = np.asarray(a, dtype=float)
    if a.ndim == 1:
        a = a.reshape(-1, 1)
    with open(os.path.join(out, name), 'w') as f:
        f.write(f'{a.shape[0]} {a.shape[1]}\n')
        np.savetxt(f, a, fmt=fmt)


dates = pd.bdate_range(start=start, end=end)
nd, ni = len(dates), len(syn.SYNTHETIC_UNIVERSE)
ng = len(dict.fromkeys(i.group for i in syn.SYNTHETIC_UNIVERSE))
rng = np.random.default_rng(seed)
mf = rng.standard_normal(nd)
gf = rng.standard_normal((nd, ng))
ni_ = rng.standard_normal((nd, ni))
ti = rng.standard_t(df=syn.FAT_TAIL_DF, size=(nd, ni))
qu = [rng.random(nd) for i in syn.SYNTHETIC_UNIVERSE if i.quirk in (syn.DataQuirk.GAPS, syn.DataQuirk.STALE)]
save_mat(np.column_stack([mf, gf, ni_, ti] + qu), 'synthetic_draws.txt')
u = syn.generate_synthetic_universe(start=start, end=end, seed=seed)
save_mat(u.prices.to_numpy(), 'synthetic_prices.txt')
save_mat(u.benchmark_prices.to_numpy(), 'synthetic_benchmark.txt')
save_mat(syn.generate_synthetic_prices(start=start, end=end, seed=seed, apply_quirks=False).to_numpy(),
         'synthetic_prices_clean.txt')
print('done', nd)
