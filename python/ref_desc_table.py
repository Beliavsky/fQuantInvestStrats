"""Reference outputs for qis.perfstats.desc_table (formatted with full precision)."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.perfstats.desc_table import compute_desc_table, DescTableType
import qis.perfstats.returns as ret
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
r = ret.to_returns(prices)
with open(os.path.join(out, 'desc_tables.txt'), 'w') as f:
    for t in DescTableType:
        if t == DescTableType.NONE:
            continue
        for ann, tst in [(False, False), (True, True)]:
            d = compute_desc_table(r, desc_table_type=t, var_format='{:.17g}', annualize_vol=ann,
                                   is_add_tstat=tst, norm_variable_display_type='{:.17g}')
            f.write(f'{t.value} {int(ann)} {int(tst)} {d.shape[1]}\n')
            for _, row in d.iterrows():
                vals = []
                for v in row.values:
                    v = v.strip()
                    if v.endswith('%'):
                        vals.append(str(float(v[:-1]) / 100))
                    else:
                        vals.append(v)
                f.write(' '.join(vals) + '\n')
print('done')
