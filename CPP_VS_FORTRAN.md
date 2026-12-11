# Translating qis to C++ instead of Fortran: effort and speed

A retrospective on this Fortran translation of qis (QuantInvestStrats), asking whether a C++
translation would have been easier and how its speed would likely compare. The speed figures
come from [BENCHMARKS.md](BENCHMARKS.md).

**In short:** a C++ translation would probably have been easier overall, mainly because of
libraries and string/container handling. Run speed would be about the same, because the gains
came from algorithms and memory handling, which neither language gets for free.

## Where C++ would have been easier

**The non-numerical half of qis.** Much of this project wasn't numerics: dates and frequency
strings, dictionaries of DataFrames, enums, optional arguments, report layouts, labels and file
formats. C++ handles these better.

- **Strings:** Fortran's fixed-length character arrays caused a steady stream of trouble here.
  Mixed lengths in array constructors crashed at run time, deferred-length strings
  miscompiled, and gfortran mis-inferred the type of an `associate` that referred to a
  function defined later in the module. `std::string` and `std::vector<std::string>` avoid
  that whole class of problem.
- **Containers and Python idioms:** `std::map`/`unordered_map` stand in for Python dicts,
  `std::optional` for `None`, `enum class` for enums, and structs with default member values
  for dataclasses. In Fortran these became integer parameters, `present()` checks, NaN or
  negative sentinels, and hand-written lookups.
- **Generic code:** templates replace the per-rank duplicates Fortran needs, such as
  `nsum1`/`nsum2`/`nsum3`, `compute_ewm_1d`/`2d` and the generic interfaces.

**Libraries.** This is the biggest difference. Fortran has almost no ecosystem for this work,
so the translation includes from-scratch versions of Deflate, Snappy, LZ4, ZSTD, Brotli,
Parquet, Feather, xlsx, PDF, SVG plotting, and Cholesky/eigen solvers. That's a large share of
the roughly 53,000 lines and of the debugging. In C++ you'd link existing libraries:

- zlib, zstd, brotli and lz4 for compression
- Arrow/Parquet C++ for Feather and Parquet
- libxlsxwriter for Excel
- SQLite for databases
- Eigen for linear algebra
- C++20 `<chrono>` for dates

The trade-off is losing the current "no external dependencies" property. Recreating it in C++
would be about as much work as it was in Fortran.

**Compiler maturity.** The translation hit at least five gfortran 15 bugs: miscompiled
`intent(out)` arrays, an internal compiler error, heap corruption with derived-type copies,
and two array-constructor crashes. g++ and clang are far more battle-tested.

**0-based indexing.** It matches Python, so index arithmetic carries over unchanged.
Fortran's 1-based arrays forced an off-by-one adjustment in every translated index; for
example, the bootstrap indices are written +1 to their files.

## Where Fortran was easier

**Array code.** Much of qis's numpy code maps almost line for line onto Fortran:

- `x[:, j]` becomes `x(:, j)`, and `np.nansum(x)` becomes `sum(x, mask=...)`.
- Whole-array arithmetic, `where`, elemental functions and multidimensional arrays are built
  into the language.

In C++ you'd first pick a library (Eigen, xtensor or C++23 `mdspan`) and accept its idioms.
NaN-aware reductions and pandas-style alignment would be hand-written in either language.
Neither has a pandas, so both need a custom time-series type like `tseries`.

**Safety and tooling.** `-fcheck=all` found real bugs here: the mixed-length strings and a
Brotli decoder bug that relied on short-circuit evaluation, which Fortran doesn't guarantee.
The C++ equivalents are sanitizers, which also work, but an out-of-bounds slice in C++ is
silent undefined behaviour by default. fpm was also simpler than a CMake setup with several
third-party libraries on Windows.

**On balance:** C++ would be easier for roughly the I/O, report, string and container half of
the package, and about equal or a bit harder for the array half. With libraries allowed, a C++
translation would likely be noticeably less work. Without them, the difference narrows to the
string and container convenience plus a more reliable compiler.

## Speed

**About the same, for the same algorithms.** gfortran and g++ share GCC's optimiser and code
generator, and clang and flang share LLVM. A loop written the same way in both languages
compiles to essentially the same machine code. Remaining differences would be modest:

- **Aliasing:** Fortran may assume arguments don't overlap. C++ needs `__restrict` or careful
  code to vectorise as well. This is a small edge for Fortran in kernels.
- **Temporaries:** this is where the measured time actually went. Most of the optimisation
  round removed temporary arrays, copies and fresh large allocations, not slow arithmetic.
  Fortran's array expressions and function results create temporaries implicitly. C++ makes
  copies more visible and has move semantics and views, while Eigen's expression templates
  fuse expressions automatically. A C++ port might avoid some of those costs by default, but a
  careless one would have its own (copying vectors by value, allocating in loops).
- **Memory layout:** C++ is usually row-major, which matches numpy. That suits per-date loops
  over assets (the backtester, the covariance updates) and is worse for per-asset time series
  (EWM, returns, drawdowns). Fortran's column-major layout has the opposite trade-off. Either
  way, the fast choice is per kernel, not per language. In this project, transposing the
  backtester's arrays to make its inner loop contiguous made it slower, because the transposes
  cost more than the strided access.
- **Libraries:** Arrow's Parquet readers, and zstd/brotli at full compression levels, are more
  optimised than the Fortran decoders written here. File I/O would likely be faster in C++.
  For large matrices, both can call the same BLAS/LAPACK.
- **Math library:** `log` and `exp` come from the same runtime, so they cost the same.

So a C++ port would likely reach roughly the same 3–250× over Python measured in
[BENCHMARKS.md](BENCHMARKS.md), give or take about 20% per function. The decisive factors are
the ones that mattered here: avoiding temporaries, choosing a memory layout per kernel, and not
repeating work (the largest single speedup came from no longer re-parsing the frequency string
`'B'` for every date).

## Which to choose depends on the goal

- **A standalone, fast, dependency-free library:** Fortran works, as this project shows, at a
  real cost in string and container work and compiler workarounds.
- **Speeding up Python users of qis:** C++ is the stronger choice. pybind11 or nanobind make a
  C++ core callable from Python with little friction, and C++ is the usual systems language in
  quant finance. Fortran can be called from Python through `iso_c_binding` and f2py, but with
  more friction.
- **The most leverage for the least work:** port only the hot kernels (EWM, covariance,
  backtester, bootstrap, perf statistics) to either compiled language and keep pandas for
  orchestration and I/O. That captures most of the measured speedup for a small fraction of
  the 53,000 lines.
