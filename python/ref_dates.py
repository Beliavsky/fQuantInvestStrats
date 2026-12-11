"""Reference values from pandas / qis for the Fortran date tests."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.utils.dates as da
from qis.utils.annualisation import get_annualization_factor
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'ref')
lines = []
cases = [('2015-01-02', '2024-12-31'), ('2020-02-15', '2021-03-10'), ('2019-12-31', '2020-12-31')]
freqs = ['ME', 'QE', 'YE', 'W-FRI', 'W-WED', 'BME', 'MS', 'B', '2W-FRI', 'M-FRI', 'Q-FRI', 'Q-3FRI', 'BQE', '6ME']
for s, e in cases:
    for f in freqs:
        for inc_s, inc_e in [(False, False), (True, True)]:
            tp = da.TimePeriod(s, e)
            d = da.generate_dates_schedule(tp, freq=f, include_start_date=inc_s, include_end_date=inc_e)
            lines.append(f"{s} {e} {f} {int(inc_s)} {int(inc_e)} {len(d)} " + ' '.join(x.strftime('%Y-%m-%d') for x in d))
open(os.path.join(out, 'schedules.txt'), 'w').write('\n'.join(lines) + '\n')
# inferred frequencies
inf = []
for f in ['B', 'D', 'W-FRI', 'ME', 'BME', 'QE', 'YE', 'MS', 'W-MON']:
    idx = pd.date_range('2015-01-01', '2020-12-31', freq=f)
    inf.append(f"{f} {pd.infer_freq(idx)} {get_annualization_factor(pd.infer_freq(idx))}")
open(os.path.join(out, 'infer_freq.txt'), 'w').write('\n'.join(inf) + '\n')
print('\n'.join(inf))
