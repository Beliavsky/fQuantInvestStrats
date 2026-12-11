"""Check the files written by the Fortran storage test (test/test_storage.f90 leaves them in
storage_out/) with pandas / pyarrow / openpyxl / sqlite3 and the qis loaders, comparing exactly
with data/prices.csv: Excel, feather (uncompressed and zstd), parquet (uncompressed and zstd), raw
zstd frames (pyarrow's zstd codec, checksum verified), the SQL script and the SQLite database.
Run after the Fortran test:
    python python/build.py --run --only test_storage
    python python/check_storage.py [storage_out]
Exit status 0 when every check passes."""
import os, sys, sqlite3, warnings
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.feather as pf
import pyarrow.parquet as pq
import openpyxl

warnings.filterwarnings('ignore')
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, 'storage_out')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
try:
    import qis.file_utils as fu
except Exception:  # qis not importable: use the equivalent pandas calls
    fu = None

df = pd.read_csv(os.path.join(root, 'data', 'prices.csv'), index_col=0, parse_dates=True)
head = df.iloc[:100]
small = df.iloc[:5, :2].copy()
small.columns = ['A&B <x>', 'q"t']
small.iloc[1, 0] = np.nan
failures, checks = [], 0


def same(name, got, exp, index_name=None):
    """exact equality of values (NaN where NaN), column names and dates"""
    global checks
    checks += 1
    try:
        assert list(got.columns) == list(exp.columns), f'columns {list(got.columns)}'
        assert got.shape == exp.shape, f'shape {got.shape} vs {exp.shape}'
        gi = pd.DatetimeIndex(got.index).normalize()
        assert (gi == exp.index).all(), 'dates differ'
        if index_name is not None:
            assert got.index.name == index_name, f'index name {got.index.name}'
        g, e = got.to_numpy(dtype=float), exp.to_numpy(dtype=float)
        assert ((g == e) | (np.isnan(g) & np.isnan(e))).all(), 'values differ'
    except AssertionError as err:
        failures.append(f'{name}: {err}')


def check(name, cond):
    global checks
    checks += 1
    if not cond:
        failures.append(name)


# ---------------------------------------------------------------- Excel
p = os.path.join(out, 'px_f.xlsx')
if fu is not None:
    same('xlsx qis.load_df_from_excel', fu.load_df_from_excel(file_name='px_f', sheet_name='prices', local_path=out), df, 'date')
same('xlsx pd.read_excel', pd.read_excel(p, sheet_name='prices', index_col=0), df, 'date')
wb = openpyxl.load_workbook(p)
check('xlsx openpyxl sheet names', wb.sheetnames == ['prices'])
check('xlsx openpyxl date cell', wb['prices']['A2'].is_date and wb['prices']['A2'].value == pd.Timestamp('2015-01-02'))
d = pd.read_excel(os.path.join(out, 'px_fdict.xlsx'), sheet_name=None, index_col=0)
check('xlsx dict sheets', list(d) == ['prices', 'head', 'bad_name__'])
same('xlsx dict prices', d['prices'], df)
same('xlsx dict replaced head', d['head'], small)
same('xlsx dict sanitized sheet', d['bad_name__'], small)
check('xlsx default sheet names', pd.ExcelFile(os.path.join(out, 'px_fdef.xlsx')).sheet_names == ['Sheet 1', 'Sheet 2'])

# ---------------------------------------------------------------- feather
t = pf.read_table(os.path.join(out, 'px_f.feather'))
check('feather schema', str(t.schema.field('timestamp').type) == 'timestamp[us]' and t.schema.names[0] == 'timestamp'
      and all(str(t.schema.field(c).type) == 'double' for c in df.columns))
check('feather nulls', t.column('EEM').null_count == df['EEM'].isna().sum())
if fu is not None:
    same('feather qis.load_df_from_feather', fu.load_df_from_feather(file_name='px_f', local_path=out), df, 'timestamp')
    dd = fu.load_df_dict_from_feather(['prices', 'head'], file_name='px_fd', local_path=out)
    same('feather qis dict prices', dd['prices'], df)
    same('feather qis dict head', dd['head'], head)
same('feather pd.read_feather', pd.read_feather(os.path.join(out, 'px_f.feather')).set_index('timestamp'), df)
same('feather names and nulls', pd.read_feather(os.path.join(out, 'px_fsmall.feather')).set_index('timestamp'), small)
app = pd.read_feather(os.path.join(out, 'px_fapp.feather')).set_index('timestamp')
exp = head.copy()
exp.iloc[40:, :] = head.iloc[40:, :] + 1
same('feather append_df_to_feather keep=last', app, exp)

# feather with ZSTD buffer compression (raw / RLE zstd frames written by qis_zstd)
t = pf.read_table(os.path.join(out, 'px_fzstd.feather'))
same('feather zstd pd.read_feather', pd.read_feather(os.path.join(out, 'px_fzstd.feather')).set_index('timestamp'), df)
big = pd.read_feather(os.path.join(root, 'data', 'ref', 'storage', 'big.feather')).set_index('timestamp')
same('feather big zstd pd.read_feather', pd.read_feather(os.path.join(out, 'big_fzstd.feather')).set_index('timestamp'), big)

# ---------------------------------------------------------------- parquet
pf_ = pq.ParquetFile(os.path.join(out, 'px_f.parquet'))
check('parquet metadata', pf_.metadata.num_rows == len(df) and pf_.metadata.num_columns == 6)
check('parquet date type', str(pf_.schema_arrow.field('date').type) == 'timestamp[us]')
if fu is not None:
    same('parquet qis.load_df_from_parquet', fu.load_df_from_parquet(file_name='px_f', local_path=out), df, 'date')
    dd = fu.load_df_dict_from_parquet(['prices', 'head'], file_name='px_fd', local_path=out)
    same('parquet qis dict head', dd['head'], head)
same('parquet pd.read_parquet', pd.read_parquet(os.path.join(out, 'px_f.parquet')), df, 'date')
same('parquet names and nulls', pd.read_parquet(os.path.join(out, 'px_fsmall.parquet')), small)
check('parquet pyarrow nulls', pq.read_table(os.path.join(out, 'px_f.parquet')).column('EEM').null_count == 300)
pz = pq.ParquetFile(os.path.join(out, 'px_fzstd.parquet'))
check('parquet zstd codec', pz.metadata.row_group(0).column(0).compression == 'ZSTD')
same('parquet zstd pd.read_parquet', pd.read_parquet(os.path.join(out, 'px_fzstd.parquet')), df, 'date')
same('parquet big zstd pd.read_parquet', pd.read_parquet(os.path.join(out, 'big_fzstd.parquet')), big.rename_axis('date'))

# ---------------------------------------------------------------- raw zstd frames (with XXH64 content checksum)
ref = os.path.join(root, 'data', 'ref', 'storage')
codec = pa.Codec('zstd')
nframes = 0
for name in sorted(os.listdir(out)):
    if name.startswith('f_zstd_') and name.endswith('.bin.zst'):
        orig = open(os.path.join(ref, name[2:-4]), 'rb').read()
        frame = open(os.path.join(out, name), 'rb').read()
        try:
            got = codec.decompress(frame, decompressed_size=len(orig), asbytes=True)
            check(f'zstd frame {name}', got == orig and frame[4] & 4 == 4)
        except Exception as err:
            check(f'zstd frame {name}: {err}', False)
        nframes += 1
check('zstd frames written', nframes >= 7)

# ---------------------------------------------------------------- SQL script into SQLite
con = sqlite3.connect(':memory:')
con.executescript(open(os.path.join(out, 'px_f.sql')).read())


def read_sql(table):
    # load_df_dict_from_sql: read_sql_table(index_col='timestamp') then drop the 'index' column
    t = pd.read_sql_query(f'SELECT * FROM "{table}"', con, parse_dates=['timestamp'])
    return t.set_index('timestamp').drop('index', axis=1)


same('sql px_prices', read_sql('px_prices'), df, 'timestamp')
same('sql px_head (after truncate-append)', read_sql('px_head'), head.iloc[:5])
same('sql px_small', read_sql('px_small'), small)
types = {r[1]: r[2] for r in con.execute('PRAGMA table_info("px_prices")')}
check('sql column types', types['index'] == 'BIGINT' and types['timestamp'] == 'TIMESTAMP' and types['SPY'] == 'DOUBLE PRECISION')
con.close()

# ---------------------------------------------------------------- SQLite database written via the sqlite3 shell
# (the official shell, or python/sqlite3_cli.py when it is not installed)
db = os.path.join(out, 'px_db.sqlite')
check('sqlite database exists', os.path.exists(db))
if os.path.exists(db):
    con = sqlite3.connect(db)
    tables = sorted(r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'"))
    check('sqlite db tables', tables == ['px_head', 'px_prices', 'px_small'])

    def read_db(table):
        t = pd.read_sql(f'SELECT * FROM "{table}"', con, parse_dates=['timestamp'])
        return t.set_index('timestamp').drop('index', axis=1)

    same('sqlite db px_prices pd.read_sql', read_db('px_prices'), df, 'timestamp')
    same('sqlite db px_head (after replace)', read_db('px_head'), head)
    same('sqlite db px_small', read_db('px_small'), small)
    check('sqlite db row count', con.execute('SELECT COUNT(*) FROM px_prices').fetchone()[0] == len(df))
    types = {r[1]: r[2] for r in con.execute('PRAGMA table_info("px_prices")')}
    check('sqlite db column types', types['index'] == 'BIGINT' and types['SPY'] == 'DOUBLE PRECISION')
    con.close()

print(f'check_storage: {checks - len(failures)} of {checks} checks passed')
for f in failures:
    print('FAIL', f)
sys.exit(1 if failures else 0)
