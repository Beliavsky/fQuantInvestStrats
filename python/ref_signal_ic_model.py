"""Reference outputs for qis.perfstats.signal_ic_model."""
import os, sys, warnings
import numpy as np
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.perfstats.signal_ic_model as m
here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'ref')
lines = []
for args in [(10, 0.3, 0.4, 0.05, 0.01, 0.2, 0.1), (1, 0.0, 0.0, 0.1, 0.0, 0.0, 0.0), (50, -0.01, 0.2, 0.03, -0.002, -0.5, 0.3)]:
    r = m.compute_signal_portfolio(args[0], args[1], args[2], args[3], args[4], signal_mean=args[5], return_mean=args[6])
    vals = []
    for leg in (r.portfolio, r.timing, r.selection, r.active):
        vals += [leg.mean, leg.variance, leg.sharpe(12.0)]
    vals += [r.effective_breadth, r.timing_correlation, r.selection_correlation]
    lines.append(' '.join(f'{v:.17g}' for v in vals))
lines.append(f'{m.compute_signal_sharpe_limit(0.3, 0.4, 0.05, 0.01, periods_per_year=12):.17g}')
lines.append(f'{m.compute_signal_effective_breadth(20, 0.12):.17g}')
lines.append(f'{m.compute_expected_dated_rank_ic(30, 0.2):.17g}')
lines.append(f'{m.compute_signal_pnl_autocorrelation(0.1, 0.8, 0.3, 3):.17g}')
lines.append(' '.join(f'{m.compute_signal_variance_ratio(0.1, phi, 0.3, h):.17g}' for phi, h in [(0.8, 12), (0.8, None), (0.9995, 2), (0.5, 1), (0.99, 24)]))
rng = np.random.default_rng(5)
n = 4
a = rng.normal(size=(2*n, 2*n)); joint = a @ a.T / 10
w = rng.normal(size=n); ms = rng.normal(size=n) * 0.1; mr = rng.normal(size=n) * 0.1
g = m.compute_gaussian_signal_moments(w, joint[:n, :n], joint[n:, n:], joint[:n, n:], signal_mean=ms, return_mean=mr)
lines.append(f'{g.mean:.17g} {g.variance:.17g}')
lines.append(' '.join(f'{v:.17g}' for v in np.concatenate([w, ms, mr, joint.ravel(order="F")])))
open(os.path.join(out, 'signal_ic_model.txt'), 'w').write('\n'.join(lines) + '\n')
print('done')
