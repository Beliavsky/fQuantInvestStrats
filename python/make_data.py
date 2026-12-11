"""Generate the synthetic price panels used by the Fortran tests (deterministic seed)."""
import numpy as np, pandas as pd, os
here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data')
rng = np.random.default_rng(42)
dates = pd.bdate_range('2015-01-02', '2024-12-31')
n = len(dates)
names = ['SPY', 'TLT', 'GLD', 'HYG', 'EEM']
vols = np.array([0.16, 0.12, 0.15, 0.08, 0.22]) / np.sqrt(252)
mus = np.array([0.08, 0.03, 0.05, 0.04, 0.06]) / 252
corr = np.array([[1, -0.3, 0.1, 0.6, 0.7], [-0.3, 1, 0.2, -0.1, -0.2], [0.1, 0.2, 1, 0.1, 0.2],
                 [0.6, -0.1, 0.1, 1, 0.5], [0.7, -0.2, 0.2, 0.5, 1]])
L = np.linalg.cholesky(corr)
z = rng.standard_t(df=5, size=(n, 5)) / np.sqrt(5/3)
r = mus + (z @ L.T) * vols
prices = pd.DataFrame(100*np.exp(np.cumsum(r, axis=0)), index=dates, columns=names)
prices.iloc[:300, 4] = np.nan          # late start for EEM
prices.iloc[-40:, 3] = np.nan          # HYG ends early
prices.iloc[[500, 501, 1200], 2] = np.nan   # interior gaps in GLD
prices.index.name = 'date'
prices.to_csv(os.path.join(out, 'prices.csv'), float_format='%.12f')
# risk-free rates (annualised, daily calendar)
rdates = pd.date_range('2014-12-01', '2025-01-31', freq='D')
rates = pd.Series(0.01 + 0.02*np.sin(np.arange(len(rdates))/600.0)**2, index=rdates, name='rate')
rates.index.name = 'date'
rates.to_frame().to_csv(os.path.join(out, 'rates.csv'), float_format='%.12f')
print(prices.shape)
