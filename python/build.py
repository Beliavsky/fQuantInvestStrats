"""Build the Fortran library and test programs with gfortran, ordering modules by their
`use` dependencies. Usage:
    python python/build.py [--builddir build] [--run] [--only test_name ...] [--debug]
                           [--opt "-O3 -march=native"]
Every src/*.f90 is compiled; each test/test_*.f90 (and example/*.f90) program is linked
against all objects. With --run the selected tests are executed from the project root.
bench/*.f90 programs are built only when named with --only (python/bench_report.py).
--opt replaces the default optimisation flag -O2.
--shared builds the qis_fast shared library (src/ plus the C interface capi/: qis_fast.dll on
Windows, libqis_fast.so elsewhere) with the gfortran runtime linked statically, and copies it
into the Python package pyqis/qis_fast/; no test or example program is built."""
import argparse, glob, os, re, subprocess, sys

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser()
ap.add_argument('--builddir', default='build')
ap.add_argument('--run', action='store_true')
ap.add_argument('--debug', action='store_true')
ap.add_argument('--only', nargs='*', default=None)
ap.add_argument('--fc', default='gfortran')
ap.add_argument('--opt', default='-O2')
ap.add_argument('--shared', action='store_true')
ap.add_argument('--cc', default='gcc')
args = ap.parse_args()
bdir = os.path.join(root, args.builddir)
os.makedirs(bdir, exist_ok=True)
flags = [*args.opt.split(), '-Wall', '-Wno-maybe-uninitialized', '-Wno-uninitialized', '-Wno-unused-dummy-argument',
         '-Wno-conversion', '-Wno-compare-reals', '-fimplicit-none', '-ffree-line-length-none']
if args.debug:
    flags = ['-O0', '-g', '-fcheck=all', '-fbacktrace', '-Wall', '-Wno-maybe-uninitialized',
             '-Wno-uninitialized', '-fimplicit-none',
             '-ffree-line-length-none']

def modules_in(path):
    txt = open(path, encoding='utf-8', errors='replace').read().lower()
    defs = set(re.findall(r'^\s*module\s+(?!procedure\b)(\w+)', txt, re.M))
    uses = set(re.findall(r'^\s*use\s*(?:,\s*\w+\s*)?(?:::)?\s*(\w+)', txt, re.M))
    return defs, uses - defs

srcs = sorted(glob.glob(os.path.join(root, 'src', '*.f90'))) + [os.path.join(root, 'test', 'test_utils.f90')]
if args.shared:
    srcs = sorted(glob.glob(os.path.join(root, 'src', '*.f90'))) + sorted(glob.glob(os.path.join(root, 'capi', '*.f90')))
    flags = flags + ['-fPIC'] if os.name != 'nt' else flags
info = {s: modules_in(s) for s in srcs}
provider = {m: s for s, (d, _) in info.items() for m in d}
order, seen = [], set()
def visit(s, stack=()):
    if s in seen:
        return
    if s in stack:
        sys.exit(f'circular module dependency at {s}')
    for m in info[s][1]:
        if m in provider:
            visit(provider[m], stack + (s,))
    seen.add(s); order.append(s)
progs = sorted(glob.glob(os.path.join(root, 'test', 'test_*.f90'))) + sorted(glob.glob(os.path.join(root, 'example', '*.f90')))
progs = [p for p in progs if os.path.basename(p) != 'test_utils.f90']
if args.only is not None:
    progs += sorted(glob.glob(os.path.join(root, 'bench', '*.f90')))
    progs = [p for p in progs if os.path.splitext(os.path.basename(p))[0] in args.only]
    # compile only the sources the selected programs need (lets work in progress elsewhere coexist)
    for p in progs:
        for m in modules_in(p)[1]:
            if m in provider:
                visit(provider[m])
else:
    for s in srcs:
        visit(s)

objs = []
for s in order:
    obj = os.path.join(bdir, os.path.splitext(os.path.basename(s))[0] + '.o')
    if not os.path.exists(obj) or os.path.getmtime(obj) < os.path.getmtime(s) or \
       any(os.path.getmtime(os.path.join(bdir, os.path.splitext(os.path.basename(provider[m]))[0] + '.o')) > os.path.getmtime(obj)
           for m in info[s][1] if m in provider and os.path.exists(os.path.join(bdir, os.path.splitext(os.path.basename(provider[m]))[0] + '.o'))):
        cmd = [args.fc, '-c', *flags, '-J', bdir, '-I', bdir, s, '-o', obj]
        r = subprocess.run(cmd)
        if r.returncode != 0:
            sys.exit(f'compile failed: {s}')
    objs.append(obj)

if args.shared:
    import shutil
    for c in sorted(glob.glob(os.path.join(root, 'capi', '*.c'))):
        obj = os.path.join(bdir, os.path.splitext(os.path.basename(c))[0] + '_c.o')
        cflags = [f for f in flags if f.startswith('-O') or f.startswith('-m') or f == '-fPIC']
        if subprocess.run([args.cc, '-c', *cflags, '-Wall', c, '-o', obj]).returncode != 0:
            sys.exit(f'compile failed: {c}')
        objs.append(obj)
    lib = 'qis_fast.dll' if os.name == 'nt' else 'libqis_fast.so'
    out = os.path.join(bdir, lib)
    link = [args.fc, '-shared', *[f for f in flags if f.startswith('-O') or f.startswith('-m')], *objs, '-o', out]
    link += ['-static'] if os.name == 'nt' else ['-static-libgfortran', '-static-libgcc']
    if subprocess.run(link).returncode != 0:
        sys.exit('link failed: ' + lib)
    dest = os.path.join(root, 'pyqis', 'qis_fast', lib)
    shutil.copy2(out, dest)
    print(f'built {out} and copied it to {dest}')
    sys.exit(0)

failed = []
for p in progs:
    exe = os.path.join(bdir, os.path.splitext(os.path.basename(p))[0] + '.exe')
    r = subprocess.run([args.fc, *flags, '-J', bdir, '-I', bdir, p, *objs, '-o', exe])
    if r.returncode != 0:
        failed.append(os.path.basename(p)); continue
    if args.run:
        print(f'--- {os.path.basename(p)}', flush=True)
        r = subprocess.run([exe], cwd=root)
        if r.returncode != 0:
            failed.append(os.path.basename(p))
if failed:
    sys.exit('FAILED: ' + ' '.join(failed))
print('build ok' + (' and tests passed' if args.run else ''))
