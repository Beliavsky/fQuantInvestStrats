"""Reference files for the Fortran storage tests (test/test_storage.f90): pandas / pyarrow /
openpyxl / sqlite3 write data/prices.csv in the formats of qis.file_utils and qis.sql_engine,
into data/ref/storage/. The Fortran test reads them and compares with data/prices.csv exactly.
    python python/ref_storage.py
"""
import os, re, sqlite3, zipfile
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.feather as pf
import pyarrow.parquet as pq

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = os.path.join(root, 'data', 'ref', 'storage')
os.makedirs(out, exist_ok=True)
df = pd.read_csv(os.path.join(root, 'data', 'prices.csv'), index_col=0, parse_dates=True)
head = df.iloc[:100]
INDEX_COLUMN = 'timestamp'  # qis.file_utils.INDEX_COLUMN

# Excel: qis.save_df_dict_to_excel -> pd.ExcelWriter(engine='openpyxl'), DEFLATE-compressed zip
with pd.ExcelWriter(os.path.join(out, 'px.xlsx'), engine='openpyxl') as w:
    df.to_excel(w, sheet_name='prices')
    head.to_excel(w, sheet_name='head')

# variant with shared strings and ISO-text dates (as other spreadsheet programs write)
src = zipfile.ZipFile(os.path.join(out, 'px.xlsx'))
strings = []
def to_shared(m):
    text = m.group(2)
    if text not in strings:
        strings.append(text)
    return f'<c r="{m.group(1)}" t="s"><v>{strings.index(text)}</v></c>'
with zipfile.ZipFile(os.path.join(out, 'px_shared.xlsx'), 'w', zipfile.ZIP_DEFLATED) as dst:
    for item in src.infolist():
        data = src.read(item.filename)
        if item.filename == 'xl/worksheets/sheet1.xml':
            xml = data.decode()
            # date serials in column A -> ISO strings (inline), header strings -> shared strings
            def serial_to_iso(m):
                d = (pd.Timestamp('1899-12-30') + pd.Timedelta(days=float(m.group(2)))).strftime('%Y-%m-%d')
                return f'<c r="{m.group(1)}" t="inlineStr"><is><t>{d}</t></is></c>'
            xml = re.sub(r'<c r="(A\d+)" s="\d+" t="n"><v>([0-9.]+)</v></c>', serial_to_iso, xml)
            xml = re.sub(r'<c r="([A-Z]+1)" t="inlineStr"><is><t>([^<]*)</t></is></c>', to_shared, xml)
            data = xml.encode()
        if item.filename == '[Content_Types].xml':
            data = data.replace(b'</Types>', b'<Override PartName="/xl/sharedStrings.xml" ContentType='
                                b'"application/vnd.openxmlformats-officedocument.spreadsheetml.sharedStrings+xml"/></Types>')
        if item.filename == 'xl/_rels/workbook.xml.rels':
            data = data.replace(b'</Relationships>', b'<Relationship Id="rId99" Type="http://schemas.openxmlformats.org/'
                                b'officeDocument/2006/relationships/sharedStrings" Target="sharedStrings.xml"/></Relationships>')
        dst.writestr(item.filename, data)
    sst = ''.join(f'<si><t>{s}</t></si>' for s in strings)
    dst.writestr('xl/sharedStrings.xml', '<?xml version="1.0" encoding="UTF-8"?><sst xmlns="http://schemas.'
                 f'openxmlformats.org/spreadsheetml/2006/main" count="{len(strings)}" uniqueCount="{len(strings)}">{sst}</sst>')

# feather: qis.save_df_to_feather -> df.reset_index(names=INDEX_COLUMN).to_feather(...)
fdf = df.reset_index(names=INDEX_COLUMN)
fdf.to_feather(os.path.join(out, 'px.feather'), compression='uncompressed')
fdf.to_feather(os.path.join(out, 'px_lz4.feather'))                       # pandas default: lz4
pf.write_feather(fdf, os.path.join(out, 'px_lz4_chunks.feather'), chunksize=1000)  # 3 record batches
fdf_ns = fdf.copy()
fdf_ns[INDEX_COLUMN] = fdf_ns[INDEX_COLUMN].astype('datetime64[ns]')
fdf_ns.to_feather(os.path.join(out, 'px_ns.feather'), compression='uncompressed')

# parquet: qis.save_df_to_parquet -> df.to_parquet(...) (index stored as column 'date')
df.to_parquet(os.path.join(out, 'px.parquet'), compression=None)                     # RLE_DICTIONARY
df.to_parquet(os.path.join(out, 'px_plain.parquet'), compression=None, use_dictionary=False)
df.to_parquet(os.path.join(out, 'px_snappy.parquet'))                                # pandas default
df.to_parquet(os.path.join(out, 'px_gzip.parquet'), compression='gzip', row_group_size=1000)
df.to_parquet(os.path.join(out, 'px_v2.parquet'), compression=None, data_page_version='2.0')
df_ns = df.copy()
df_ns.index = df_ns.index.astype('datetime64[ns]')
df_ns.to_parquet(os.path.join(out, 'px_ns.parquet'), compression=None)

# ZSTD (compression='zstd') and parquet LZ4 (hadoop framing, codec id 5)
fdf.to_feather(os.path.join(out, 'px_zstd.feather'), compression='zstd')
df.to_parquet(os.path.join(out, 'px_zstd.parquet'), compression='zstd')
df.to_parquet(os.path.join(out, 'px_lz4.parquet'), compression='lz4')
# a larger synthetic panel (20000 rows: 160 KB per column, so multi-block zstd frames) with
# random-ish, repetitive and sparse columns; big.feather (uncompressed) is the reference
rng = np.random.default_rng(20261211)
n = 20000
walk = np.round(100 + np.cumsum(rng.normal(0, 1, n)), 2)
walk[rng.random(n) < 0.05] = np.nan
big = pd.DataFrame({
    'walk': walk,                                                    # rounded random walk + NaNs
    'noise': rng.normal(0, 1, n),                                    # incompressible
    'step': np.repeat(rng.normal(0, 1, n // 400), 400),              # long runs
    'cycle': np.tile(np.round(rng.normal(0, 1, 37), 4), n // 37 + 1)[:n],  # repeat offsets
    'ints': rng.integers(0, 10, n).astype(float),                    # small alphabet
    'sparse': np.where(rng.random(n) < 0.9, 0.0, np.round(rng.normal(0, 1, n), 3))},
    index=pd.date_range('1960-01-01', periods=n, freq='D', name='date'))
bdf = big.reset_index(names=INDEX_COLUMN)
bdf.to_feather(os.path.join(out, 'big.feather'), compression='uncompressed')
bdf.to_feather(os.path.join(out, 'big_zstd.feather'), compression='zstd')
pf.write_feather(bdf, os.path.join(out, 'big_zstd9.feather'), compression='zstd', compression_level=9)
pf.write_feather(bdf, os.path.join(out, 'big_zstd19.feather'), compression='zstd', compression_level=19,
                 chunksize=7000)                                     # 3 record batches
big.to_parquet(os.path.join(out, 'big_zstd.parquet'), compression='zstd')
big.to_parquet(os.path.join(out, 'big_zstd19.parquet'), compression='zstd', compression_level=19,
               use_dictionary=False)
big.to_parquet(os.path.join(out, 'big_zstd_v2.parquet'), compression='zstd', compression_level=-5,
               data_page_version='2.0', row_group_size=8000)
big.to_parquet(os.path.join(out, 'big_lz4.parquet'), compression='lz4', use_dictionary=False)
# raw zstd frames (pyarrow codec) of assorted byte strings at several levels, for a byte-exact
# decompression test; zstd_manifest.txt lists "frame original" file pairs
text = open(os.path.join(root, 'data', 'prices.csv'), 'rb').read()
samples = {
    'text': text,                                                    # ~ CSV text
    'random': rng.integers(0, 256, 200000, dtype=np.uint8).tobytes(),  # incompressible
    'zeros': bytes(300000),                                          # RLE
    'mixed': b''.join(text[i:i + 1000] + rng.integers(0, 256, 50, dtype=np.uint8).tobytes() + bytes(200)
                      for i in range(0, 150000, 997)),
    'small': b'hello zstd hello zstd hello zstd!',
    'empty': b'',
    'doubles': big.to_numpy().tobytes(),
    # small inputs: single-stream Huffman literals, directly stored Huffman weights
    # and RLE sequence tables (identical records: a constant literal + a fixed-distance match)
    'short': text[:700],
    'acgt': bytes(rng.choice(np.frombuffer(b'ACGT', dtype=np.uint8), 3000)),
    'records': b''.join(b'Z' + b'constant record body of 31 byte' for _ in range(300)),
    'records2': b''.join(bytes([65 + i % 7]) + b'constant record body of 31 byte' for i in range(300)),
    'zruns': b''.join(b'Z' * int(k) + b'constant record body of 31 byte' for k in rng.integers(1, 6, 300)),
    'low8': rng.integers(0, 8, 3000, dtype=np.uint8).tobytes(),
}
# RLE literals: a pool of random chunks in the first 128 KB block, then records 'Z' + pool chunk,
# whose only unmatched literals are the 'Z's
pool = [rng.integers(0, 256, 40, dtype=np.uint8).tobytes() for _ in range(50)]
first = b''.join(bytes([int(rng.integers(0, 90))]) + c for c in pool)
samples['zrecords'] = first + bytes(131072 - len(first)) + b''.join(b'Z' + pool[int(j)] for j in rng.integers(0, 50, 1000))

with open(os.path.join(out, 'zstd_manifest.txt'), 'w') as man:
    for name, data in samples.items():
        with open(os.path.join(out, f'zstd_{name}.bin'), 'wb') as f:
            f.write(data)
        for level in ([-5, 1, 3, 9, 19, 22] if len(data) > 100000 else [1, 3, 19]):
            frame = pa.Codec('zstd', compression_level=level).compress(data, asbytes=True)
            fn = f'zstd_{name}_{level}.zst'
            with open(os.path.join(out, fn), 'wb') as f:
                f.write(frame)
            man.write(f'{fn} zstd_{name}.bin\n')

# BROTLI (compression='brotli', parquet codec 4) at several levels, with small data pages
# (data_page_size) so that each column spans many pages; data page v2 and a plain encoding too
df.to_parquet(os.path.join(out, 'px_brotli.parquet'), compression='brotli')
big.to_parquet(os.path.join(out, 'big_brotli.parquet'), compression='brotli', data_page_size=16384)
big.to_parquet(os.path.join(out, 'big_brotli1.parquet'), compression='brotli', compression_level=1,
               use_dictionary=False, data_page_size=8192)
big.to_parquet(os.path.join(out, 'big_brotli11.parquet'), compression='brotli', compression_level=11,
               data_page_size=32768, row_group_size=7000)
big.to_parquet(os.path.join(out, 'big_brotli_v2.parquet'), compression='brotli', compression_level=5,
               data_page_version='2.0', use_dictionary=False, data_page_size=20000)
# raw brotli streams (python brotli module) for a byte-exact decompression test:
# brotli_manifest.txt lists "stream original" pairs. Text-like inputs exercise the static
# dictionary and its transforms: words of the RFC 7932 dictionary (data/brotli_dictionary.bin)
# capitalised, upper-cased, cut and wrapped in the affixes of the transforms, English-like
# sentences and HTML; the binary samples of the zstd test as well. Qualities 0 .. 11, the
# text / font / generic modes and small to large windows (lgwin 10 keeps the window below the
# input size, so dictionary references start beyond a short window).
import brotli
dict_bytes = open(os.path.join(root, 'data', 'brotli_dictionary.bin'), 'rb').read()
assert len(dict_bytes) == 122784
ndbits = [0, 0, 0, 0, 10, 10, 11, 11, 10, 10, 10, 10, 10, 9, 9, 8, 7, 7, 8, 7, 7, 6, 6, 5, 5]
doff = [0] * 26
for L in range(4, 25):
    doff[L + 1] = doff[L] + L * (1 << ndbits[L])
assert doff[25] == len(dict_bytes)
wrng = np.random.default_rng(7932)


def dict_word(lo=4, hi=25, ascii_only=False):
    while True:
        L = int(wrng.integers(lo, hi))
        i = int(wrng.integers(0, 1 << ndbits[L]))
        w = dict_bytes[doff[L] + i * L: doff[L] + (i + 1) * L]
        if not ascii_only or max(w) < 128:
            return w


affixes = [b' ', b', ', b' of the ', b' of ', b's ', b'.', b' and ', b' in ', b'"', b' to ', b'">', b'\n', b'. ',
           b']', b' for ', b' a ', b' that ', b"'", b' with ', b' from ', b' by ', b'(', b'. The ', b' on ', b' as ',
           b' is ', b'ing ', b'\n\t', b':', b'ed ', b'="', b' at ', b'ly ', b',', b"='", b'.com/', b'. This ',
           b' not ', b'er ', b'al ', b'ful ', b'ive ', b'less ', b'est ', b'ize ', b'\xc2\xa0', b'ous ', b' the ', b'e ']


def variant(w):
    k = int(wrng.integers(0, 10))
    if k == 1:
        w = w[:1].upper() + w[1:]
    elif k == 2:
        w = w.upper()
    elif k == 3:
        w = w[int(wrng.integers(1, min(4, len(w)))):]
    elif k == 4:
        w = w[:-int(wrng.integers(1, min(5, len(w))))]
    pre = affixes[int(wrng.integers(0, len(affixes)))] if wrng.random() < 0.5 else b''
    suf = affixes[int(wrng.integers(0, len(affixes)))] if wrng.random() < 0.8 else b' '
    return pre + w + suf


words = b''.join(variant(dict_word()) for _ in range(12000))
ascii_words = [dict_word(4, 9, ascii_only=True).lower() for _ in range(400)]
sentences = []
for _ in range(3000):
    n = int(wrng.integers(4, 14))
    ws = [ascii_words[int(j)] for j in wrng.integers(0, len(ascii_words), n)]
    ws[0] = ws[0][:1].upper() + ws[0][1:]
    sentences.append(b' '.join(ws) + [b'. ', b'? ', b'! ', b', and the ', b'.\n'][int(wrng.integers(0, 5))])
english = b''.join(sentences)
html = b''.join(b'<li><a href="http://www.' + ascii_words[int(j)] + b'.com/' + ascii_words[int(k)] +
                b'.html" title="' + ascii_words[int(k)].upper() + b'">' + ascii_words[int(j)][:1].upper() +
                ascii_words[int(j)][1:] + b'</a></li>\n' for j, k in wrng.integers(0, len(ascii_words), (2500, 2)))
utf8 = ('\u00dcn\u00efc\u00f6d\u00e9 fa\u00e7ade \u2014 na\u00efve caf\u00e9, \u0395\u03bb\u03bb\u03b7\u03bd\u03b9\u03ba\u03ac '
        '\u0440\u0443\u0441\u0441\u043a\u0438\u0439 \u0442\u0435\u043a\u0441\u0442, \u4e2d\u6587\u5b57\u7b26, '
        '\u65e5\u672c\u8a9e. ' * 400).encode()
brotli_samples = {'words': words, 'english': english, 'html': html, 'utf8': utf8,
                  'dictwords': b' '.join(dict_word() for _ in range(6000)),
                  'tiny': b'the', 'one': b'x'}
configs = [dict(quality=q) for q in (0, 1, 2, 4, 5, 6, 9, 10, 11)] + \
          [dict(quality=11, mode=brotli.MODE_TEXT), dict(quality=9, mode=brotli.MODE_FONT),
           dict(quality=11, lgwin=10), dict(quality=5, lgwin=10), dict(quality=11, lgwin=24, lgblock=16),
           dict(quality=7, lgwin=16, lgblock=24), dict(quality=3, lgwin=18)]
mode_names = {brotli.MODE_TEXT: 'text', brotli.MODE_FONT: 'font', brotli.MODE_GENERIC: 'generic'}
with open(os.path.join(out, 'brotli_manifest.txt'), 'w') as man:
    for name, data in list(brotli_samples.items()) + [(k, samples[k]) for k in
                                                       ('text', 'random', 'zeros', 'mixed', 'small', 'empty',
                                                        'doubles', 'short', 'records')]:
        bn = f'brotli_{name}.bin' if name in brotli_samples else f'zstd_{name}.bin'
        if name in brotli_samples:
            with open(os.path.join(out, bn), 'wb') as f:
                f.write(data)
        qs = {'random': (5,), 'doubles': (1, 11)}.get(name, (1, 5, 11))
        cfgs = configs if name in brotli_samples else [dict(quality=q) for q in qs]
        for cfg in cfgs:
            tag = '_'.join((f'm{mode_names[v]}' if k == 'mode' else f'{k[0] if k != "lgblock" else "b"}{v}')
                           for k, v in cfg.items())
            fn = f'brotli_{name}_{tag}.br'
            with open(os.path.join(out, fn), 'wb') as f:
                f.write(brotli.compress(data, **cfg))
            assert brotli.decompress(open(os.path.join(out, fn), 'rb').read()) == data
            man.write(f'{fn} {bn}\n')

# SQL: qis.save_df_dict_to_sql on an SQLite engine, then the database dumped as an SQL script
con = sqlite3.connect(':memory:')
for key, d in {'prices': df, 'head': head}.items():
    d.reset_index(names=INDEX_COLUMN).to_sql(f'px_{key}', con, if_exists='fail')
with open(os.path.join(out, 'px_sqlite.sql'), 'w') as f:
    for line in con.iterdump():
        f.write(line + '\n')
con.close()
print('reference storage files written to', out)
for name in sorted(os.listdir(out)):
    print(f'  {name:24s} {os.path.getsize(os.path.join(out, name)):>9d}')
