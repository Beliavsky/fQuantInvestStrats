"""Fortran vs Python (qis) speed comparison: join data/bench/python_times.csv (python/bench_qis.py),
data/bench/qis_fast_times.csv (python/bench_qis.py --impl qis_fast: Python calling the Fortran
translation) and data/bench/fortran_times.csv (bench/bench.f90) into BENCHMARKS.md.

usage:
  python python/bench_report.py --run [--sets S,M,L] [--min-sec 1.0] [--opt "-O3 -march=native"]
      build bench/bench.f90, run both benchmarks, then write the report
  python python/bench_report.py
      only write the report from the existing timing files
"""
import argparse, csv, os, platform, subprocess, sys

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.join(here, '..')
bdir = os.path.join(root, 'data', 'bench')


def read_times(name):
    with open(os.path.join(bdir, name)) as f:
        return {(r['set'], r['case']): r for r in csv.DictReader(f)}


def read_text(name):
    p = os.path.join(bdir, name)
    return open(p).read().strip() if os.path.exists(p) else '?'


def cpu_name():
    try:
        out = subprocess.run(['powershell', '-NoProfile', '-Command',
                              '(Get-CimInstance Win32_Processor).Name'], capture_output=True, text=True)
        if out.stdout.strip():
            return out.stdout.strip()
    except OSError:
        pass
    return platform.processor() or '?'


def fmt_ms(x):
    return f'{x:.3g}' if x < 100 else f'{x:.0f}'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', action='store_true')
    ap.add_argument('--sets', default='S,M,L')
    ap.add_argument('--min-sec', default='1.0')
    ap.add_argument('--opt', default='-O3 -march=native')
    a = ap.parse_args()
    if a.run:
        py = sys.executable
        # one thread for numpy's BLAS / LAPACK and numba, as in the (serial) Fortran code
        env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
                   NUMBA_NUM_THREADS='1')
        subprocess.run([py, os.path.join(here, 'bench_qis.py'), '--sets', a.sets, '--min-sec', a.min_sec],
                       check=True, cwd=root, env=env)
        subprocess.run([py, os.path.join(here, 'build.py'), '--builddir', 'build_bench', '--opt', a.opt,
                        '--only', 'bench'], check=True, cwd=root)
        subprocess.run([os.path.join(root, 'build_bench', 'bench.exe'), a.sets, a.min_sec], check=True, cwd=root)
        subprocess.run([py, os.path.join(here, 'build.py'), '--builddir', 'build_lib', f'--opt={a.opt}',
                        '--shared'], check=True, cwd=root)
        subprocess.run([py, os.path.join(here, 'bench_qis.py'), '--sets', a.sets, '--min-sec', a.min_sec,
                        '--impl', 'qis_fast'], check=True, cwd=root, env=env)

    pyt, fot = read_times('python_times.csv'), read_times('fortran_times.csv')
    has_fast = os.path.exists(os.path.join(bdir, 'qis_fast_times.csv'))
    qft = read_times('qis_fast_times.csv') if has_fast else {}
    fenv = read_text('fortran_env.txt').splitlines()
    lines = ['# Fortran vs Python speed comparison', '',
             'Median wall time of one call, measured by `python python/bench_report.py --run`: '
             '**Python** is qis (`python/bench_qis.py`), **qis_fast** is Python calling the Fortran '
             'translation through its C interface (`pyqis/qis_fast`, same calls and pandas inputs and '
             'outputs), **Fortran** is the Fortran code called from Fortran (`bench/bench.f90`). '
             'All read the same prices and bootstrap indices and time the computation only (no file '
             'I/O). Each case is called once to warm up (numba compilation, caches), then repeatedly '
             '(at least 3 calls and 1 s); the median is reported. "Python 1st call" is the '
             'warm-up call, which includes numba compilation for the numba-accelerated '
             'functions. "Check" compares checksums of the results with those of qis '
             '(relative difference below 1e-8).', '',
             'Data sets: **S** = `data/prices.csv` (2608 business days x 5 ETFs, with missing values); '
             '**M** = 5000 x 25 and **L** = 10000 x 100 synthetic random-walk prices. The (t, n, n) '
             'EWM covariance tensor is skipped for L (8 GB).', '',
             f'- CPU: {cpu_name()}, single thread everywhere',
             f'- Python: {read_text("python_env.txt")}',
             f'- Fortran: {fenv[0] if fenv else "?"}, flags `{a.opt}`', '',
             '| set | t x n | function | Python ms | qis_fast ms | Fortran ms | qis_fast speedup | '
             'Fortran speedup | Python 1st call ms | check |',
             '|---|---|---|---:|---:|---:|---:|---:|---:|:---:|']
    missing = []
    for key, p in pyt.items():
        f = fot.get(key)
        q = qft.get(key)
        if f is None:
            missing.append(key)
            continue
        pm, fm = float(p['median_ms']), float(f['median_ms'])
        pc = float(p['checksum'])
        oks = [abs(pc - float(r['checksum'])) <= 1e-8 * max(1.0, abs(pc)) for r in (f, q) if r is not None]
        qcol, qsp = ('-', '-') if q is None else (fmt_ms(float(q['median_ms'])),
                                                   f"{pm / float(q['median_ms']):.1f}x")
        lines.append(f"| {key[0]} | {p['t']} x {p['n']} | `{key[1]}` | {fmt_ms(pm)} | {qcol} | {fmt_ms(fm)} | "
                     f"{qsp} | {pm / fm:.1f}x | {fmt_ms(float(p['first_ms']))} | "
                     f"{'ok' if all(oks) else 'DIFF'} |")
    lines += ['', 'Notes:', '',
              '- `compute_ewm`, `compute_ewm_vol`, `compute_ewm_covar_tensor` and '
              '`bootstrap_price_data` call numba-compiled kernels in qis, so their Python times are '
              'compiled code plus pandas/numpy overhead; the other functions are pandas / numpy code.',
              '- Fortran has no warm-up cost; the first numba call in a Python session compiles the '
              'kernel (seconds, see "Python 1st call"), unless numba\'s on-disk cache already holds it.',
              '- Startup is not included: importing qis (pandas, scipy, matplotlib, numba) takes about '
              'a second or more, a Fortran executable starts in milliseconds.',
              '- qis_fast pays for the pandas / numpy conversions at the boundary (arrays copied to '
              'column-major order, result frames built), which is the gap between its column and the '
              'Fortran column; it has no numba warm-up.',
              '- The numbers depend on the machine; rerun the benchmark to reproduce them.', '']
    if missing:
        lines.append('Missing in the Fortran timings: ' + ', '.join(f'{k[0]} {k[1]}' for k in missing))
    out = os.path.join(root, 'BENCHMARKS.md')
    open(out, 'w', newline='\n').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
