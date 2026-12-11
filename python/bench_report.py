"""Fortran vs Python (qis) speed comparison: join data/bench/python_times.csv (python/bench_qis.py)
and data/bench/fortran_times.csv (bench/bench.f90) into BENCHMARKS.md.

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

    pyt, fot = read_times('python_times.csv'), read_times('fortran_times.csv')
    fenv = read_text('fortran_env.txt').splitlines()
    lines = ['# Fortran vs Python speed comparison', '',
             'Median wall time of one call, measured by `python python/bench_report.py --run` '
             '(Python: `python/bench_qis.py`, Fortran: `bench/bench.f90`). Both sides read the same '
             'prices and bootstrap indices and time the computation only (no file I/O). '
             'Each case is called once to warm up (numba compilation, caches), then repeatedly '
             '(at least 3 calls and 1 s); the median is reported. "Python 1st call" is the '
             'warm-up call, which includes numba compilation for the numba-accelerated '
             'functions. "Check" compares checksums of the two results '
             '(relative difference below 1e-8).', '',
             'Data sets: **S** = `data/prices.csv` (2608 business days x 5 ETFs, with missing values); '
             '**M** = 5000 x 25 and **L** = 10000 x 100 synthetic random-walk prices. The (t, n, n) '
             'EWM covariance tensor is skipped for L (8 GB).', '',
             f'- CPU: {cpu_name()}, single thread on both sides',
             f'- Python: {read_text("python_env.txt")}',
             f'- Fortran: {fenv[0] if fenv else "?"}, flags `{a.opt}`', '',
             '| set | t x n | function | Python ms | Fortran ms | speedup | Python 1st call ms | check |',
             '|---|---|---|---:|---:|---:|---:|:---:|']
    missing = []
    for key, p in pyt.items():
        f = fot.get(key)
        if f is None:
            missing.append(key)
            continue
        pm, fm = float(p['median_ms']), float(f['median_ms'])
        pc, fc = float(p['checksum']), float(f['checksum'])
        ok = abs(pc - fc) <= 1e-8 * max(1.0, abs(pc))
        lines.append(f"| {key[0]} | {p['t']} x {p['n']} | `{key[1]}` | {fmt_ms(pm)} | {fmt_ms(fm)} | "
                     f"{pm / fm:.1f}x | {fmt_ms(float(p['first_ms']))} | {'ok' if ok else 'DIFF'} |")
    lines += ['', 'Notes:', '',
              '- `compute_ewm`, `compute_ewm_vol`, `compute_ewm_covar_tensor` and '
              '`bootstrap_price_data` call numba-compiled kernels in qis, so their Python times are '
              'compiled code plus pandas/numpy overhead; the other functions are pandas / numpy code.',
              '- Fortran has no warm-up cost; the first numba call in a Python session compiles the '
              'kernel (seconds, see "Python 1st call"), unless numba\'s on-disk cache already holds it.',
              '- Startup is not included: importing qis (pandas, scipy, matplotlib, numba) takes about '
              'a second or more, a Fortran executable starts in milliseconds.',
              '- The numbers depend on the machine; rerun the benchmark to reproduce them.', '']
    if missing:
        lines.append('Missing in the Fortran timings: ' + ', '.join(f'{k[0]} {k[1]}' for k in missing))
    out = os.path.join(root, 'BENCHMARKS.md')
    open(out, 'w', newline='\n').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
