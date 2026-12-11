"""Reference outputs for qis.utils.df_agg / df_groups / np_ops helpers."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.utils.df_agg as dfa
import qis.utils.df_groups as dfg
import qis.utils.np_ops as npo
import qis.perfstats.returns as ret
here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, '..', 'data'); out = os.path.join(data, 'ref')
prices = pd.read_csv(os.path.join(data, 'prices.csv'), index_col=0, parse_dates=True)
r = ret.to_returns(prices).iloc[:400]
cols = {}
for ax in (0, 1):
    for name in ['df_nansum', 'df_nanmean', 'df_nanmedian', 'df_nansum_positive', 'df_nansum_negative', 'df_nanmean_positive',
                 'df_nanmean_negative', 'df_abssum', 'df_abssum_positive', 'df_abssum_negative']:
        cols[f'{name}_{ax}'] = getattr(dfa, name)(r, axis=ax).to_numpy()
    cols[f'clip_sum_{ax}'] = dfa.df_nansum_clip(r, a_min=-0.01, a_max=0.01, axis=ax).to_numpy()
    cols[f'clip_mean_{ax}'] = dfa.df_nanmean_clip(r, a_min=-0.01, a_max=0.01, is_min_max_clip_fill=False, axis=ax).to_numpy()
w = pd.Series([0.1, 0.2, 0.3, 0.4, 0.5], index=r.columns)
cols['weighted_1'] = dfa.df_nanmean_weighted(r, w, axis=1).to_numpy()
m, mad, ratio = dfa.agg_median_mad(r, axis=1)
cols['median'] = m.to_numpy(); cols['mad'] = mad.to_numpy(); cols['ratio'] = ratio.to_numpy()
gd = pd.Series(['eq', 'bond', 'comm', 'bond', 'eq'], index=r.columns)
g = dfg.agg_df_by_groups(r, gd, agg_func=dfa.df_nanmean, group_order=['eq', 'bond', 'comm'])
for c in g.columns: cols[f'group_{c}'] = g[c].to_numpy()
f = dfg.fill_df_with_group_avg(r, gd, group_order=['eq', 'bond', 'comm'])
for c in f.columns: cols[f'fill_{c}'] = f[c].to_numpy()
rec = npo.to_finite_reciprocal(r.to_numpy(), fill_value=0.0, a_min=0.001, a_max=0.02)
for j in range(5): cols[f'rec_{j}'] = rec[:, j]
rat = npo.to_finite_ratio(r.to_numpy(), r.shift(1).to_numpy())
for j in range(5): cols[f'ratio_{j}'] = rat[:, j]
for k, ft in [(3, npo.RollFillType.NAN), (-2, npo.RollFillType.ROLLOVER), (4, npo.RollFillType.LAST_FILL)]:
    cols[f'shift_{k}'] = npo.np_shift(r.iloc[:, 0].fillna(0).to_numpy(), k, ft)
with open(os.path.join(out, 'df_agg.txt'), 'w') as fh:
    for k, v in cols.items():
        fh.write(k + ' ' + str(len(v)) + ' ' + ' '.join(f'{x:.17g}' for x in v) + '\n')
print(len(cols))
