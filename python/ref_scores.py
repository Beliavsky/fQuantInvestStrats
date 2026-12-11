"""Reference outputs of qis.utils.df_to_scores for test/test_scores.f90.
Matrices are written as text: a line 'nrows ncols' then the rows."""
import os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
import qis.perfstats.returns as ret
import qis.utils.df_to_scores as dfs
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


df = 100.0 * ret.to_returns(prices, freq='ME')  # percent returns: some beyond the +-5 clip
save_mat(df.to_numpy(), 'scores_df.txt')
save_mat(dfs.df_to_cross_sectional_score(df).to_numpy(), 'scores_cs.txt')
save_mat(dfs.df_to_cross_sectional_score(df, lower_clip=None, upper_clip=3.0).to_numpy(), 'scores_cs_clip.txt')
s = df['SPY']
save_mat(np.column_stack([dfs.df_to_cross_sectional_score(s).to_numpy(),
                          dfs.df_to_cross_sectional_score(s, is_sorted=True).to_numpy(),
                          dfs.df_to_max_score(s).to_numpy()]), 'scores_series.txt')
save_mat(dfs.df_to_max_score(prices.iloc[:300]).to_numpy(), 'scores_max.txt')
sub = df[['SPY', 'GLD', 'EEM']].iloc[:40]
scores = [sub[c] for c in sub.columns]
agg = [dfs.compute_aggregate_scores(scores).reindex(sub.index),
       dfs.compute_aggregate_scores(scores, normalize_to_unit_std=False).reindex(sub.index),
       dfs.compute_aggregate_scores(scores, penalise_nan_values=False, upper_clip=2.0).reindex(sub.index)]
save_mat(np.column_stack(agg), 'scores_agg.txt')
top = dfs.select_top_integrated_scores(df[['SPY', 'TLT', 'HYG']], top_quantile=0.6)
save_mat(df.index.isin(top.index).astype(float), 'scores_top.txt')
print('done')
