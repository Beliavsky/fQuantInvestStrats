! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the numeric core of qis/perfstats/regime_classifier.py: classification of the
! periods of a benchmark into regimes (return quantiles - Bear / Normal / Bull by default -,
! return sign, volatility quantiles), regime-conditional means, per-annum contributions and
! Sharpe contributions, and the returns-level regime Sharpe decomposition.
!
! Representation: the regime column (an ordered pandas Categorical) is an integer array of
! 0-based category codes, -1 for an unclassified period, as in pandas; num_regimes is the
! number of categories and get_regime_ids gives the default labels. The classifier classes
! become the integer selector regime_classifier (RC_* below) with their constructor arguments
! (freq, return_type, q) passed to compute_regimes_pa_perf_table. Regime tables are
! (n_assets, num_regimes) arrays: rows = assets in price column order, columns = regimes in
! category order (the pandas tables are the same numbers with labelled columns). Colours,
! vol-bucket label strings and drop_benchmark (dropping a table row) are presentation and are
! not translated. PerfParams.sharpe_convention is the separate argument sharpe_convention
! (perf_params_t has no such field).
module qis_regime_classifier
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_dates, only: get_annualization_factor
use qis_np_ops, only: nanmean, nanstd
use qis_timeseries, only: tseries, ts_column
use qis_returns, only: RT_RELATIVE, RT_LOG, to_returns, compute_sampled_vols
use qis_perf_stats, only: perf_params_t, perf_table_t, compute_ra_perf_table_with_benchmark, &
   PS_PA_RETURN, PS_VOL
use qis_quantile_buckets, only: compute_bucket_codes, compute_quantile_edges, &
   assign_bucket_codes
implicit none
private
public :: SC_PA, SC_ARITHMETIC, SC_LOG, RD_REGIME_AVG, RD_REGIME_PA, RD_REGIME_SHARPE, &
   RC_RETURNS_QUANTILES, RC_POSITIVE_NEGATIVE, RC_VOLS_QUANTILES, DEFAULT_REGIME_Q, &
   compute_mean_freq_regimes, compute_regime_avg, &
   compute_regimes_pa_perf_table_from_sampled_returns, get_regime_ids, &
   returns_quantiles_sampled_returns_with_regime_id, &
   positive_negative_sampled_returns_with_regime_id, &
   vols_quantiles_sampled_returns_with_regime_id, compute_regimes_pa_perf_table, &
   compute_bnb_regimes_pa_perf_table, compute_regime_sharpe_decomposition

! qis.perfstats.config.SharpeConvention
integer, parameter :: SC_PA = 1, SC_ARITHMETIC = 2, SC_LOG = 3
! qis.perfstats.config.RegimeData (the three panels, in order)
integer, parameter :: RD_REGIME_AVG = 1, RD_REGIME_PA = 2, RD_REGIME_SHARPE = 3
! the classifier classes
integer, parameter :: RC_RETURNS_QUANTILES = 1   ! BenchmarkReturnsQuantilesRegime
integer, parameter :: RC_POSITIVE_NEGATIVE = 2   ! BenchmarkReturnsPositiveNegativeRegime
integer, parameter :: RC_VOLS_QUANTILES = 3      ! BenchmarkVolsQuantilesRegime
! the one-sigma default partition of BenchmarkReturnsQuantilesRegime
real(dp), parameter :: DEFAULT_REGIME_Q(4) = [0.0_dp, 0.16_dp, 0.84_dp, 1.0_dp]

contains

! ------------------------------------------------------------ helpers

elemental real(dp) function expm1(x)
! numpy.expm1
real(dp), intent(in) :: x
real(dp) :: u
if (is_nan(x)) then
   expm1 = x
   return
end if
u = exp(x)
if (u == 1.0_dp) then
   expm1 = x
else if (u - 1.0_dp == -1.0_dp) then
   expm1 = -1.0_dp
else
   expm1 = (u - 1.0_dp)*x/log(u)
end if
end function expm1

elemental real(dp) function log1p(x)
! numpy.log1p
real(dp), intent(in) :: x
real(dp) :: u
if (is_nan(x)) then
   log1p = x
   return
end if
u = 1.0_dp + x
if (u == 1.0_dp) then
   log1p = x
else
   log1p = log(u)*x/(u - 1.0_dp)
end if
end function log1p

integer function column_index(names, name) result(j)
character(len=*), intent(in) :: names(:), name
integer :: k
j = 0
do k = 1, size(names)
   if (trim(names(k)) == trim(name)) then
      j = k
      return
   end if
end do
call qis_error(trim(name)//' is not in prices')
end function column_index

function get_regime_ids(regime_classifier, num_regimes) result(ids)
! RegimeClassifier.get_regime_ids defaults: Bear / Normal / Bull for three return quantile
! buckets, Q1..Qn otherwise; Negative / Positive for the sign classifier; Q1..Qn for vols
! (Python labels the vol buckets by their edges)
integer, intent(in) :: regime_classifier, num_regimes
character(len=16), allocatable :: ids(:)
integer :: k
allocate (ids(num_regimes))
if (regime_classifier == RC_POSITIVE_NEGATIVE) then
   ids = [character(len=16) :: 'Negative', 'Positive']
else if (regime_classifier == RC_RETURNS_QUANTILES .and. num_regimes == 3) then
   ids = [character(len=16) :: 'Bear', 'Normal', 'Bull']
else
   do k = 1, num_regimes
      write (ids(k), "('Q',i0)") k
   end do
end if
end function get_regime_ids

! ------------------------------------------------------------ core computations

subroutine compute_mean_freq_regimes(sampled_returns, regime_id, num_regimes, regime_means, &
   norm_q)
! compute_mean_freq_regimes: per regime the NaN-skipping mean of each asset (NaN for an empty
! regime) and the share of classified dates in it (dates are counted, not asset observations)
real(dp), intent(in) :: sampled_returns(:, :)
integer, intent(in) :: regime_id(:), num_regimes
real(dp), allocatable, intent(out) :: regime_means(:, :)   ! (num_regimes, n)
real(dp), allocatable, intent(out) :: norm_q(:)            ! (num_regimes)
real(dp) :: dims(num_regimes), norm_sum
integer :: s, j
allocate (regime_means(num_regimes, size(sampled_returns, 2)), norm_q(num_regimes))
do s = 1, num_regimes
   dims(s) = count(regime_id == s - 1)
   do j = 1, size(sampled_returns, 2)
      regime_means(s, j) = nanmean(pack(sampled_returns(:, j), regime_id == s - 1))
   end do
end do
norm_sum = sum(dims)
if (abs(norm_sum) <= 1.0e-8_dp) then
   norm_q = dims
else
   norm_q = dims/norm_sum
end if
end subroutine compute_mean_freq_regimes

subroutine compute_regime_avg(sampled_returns, regime_id, num_regimes, freq, regime_means, &
   regime_pa, norm_q, is_report_pa_returns)
! compute_regime_avg: conditional means m_s (n, k) and the annualised contributions
! expm1(af p_s m_s) (is_report_pa_returns) or af p_s m_s; af from freq
real(dp), intent(in) :: sampled_returns(:, :)
integer, intent(in) :: regime_id(:), num_regimes
character(len=*), intent(in) :: freq
real(dp), allocatable, intent(out) :: regime_means(:, :), regime_pa(:, :), norm_q(:)
logical, intent(in), optional :: is_report_pa_returns
real(dp), allocatable :: means_t(:, :)
real(dp) :: af
integer :: s
logical :: pa
pa = .true.
if (present(is_report_pa_returns)) pa = is_report_pa_returns
call compute_mean_freq_regimes(sampled_returns, regime_id, num_regimes, means_t, norm_q)
af = get_annualization_factor(freq)
regime_means = transpose(means_t)
allocate (regime_pa(size(regime_means, 1), num_regimes))
do s = 1, num_regimes
   regime_pa(:, s) = regime_means(:, s)*(af*norm_q(s))
end do
if (pa) regime_pa = expm1(regime_pa)
end subroutine compute_regime_avg

subroutine compute_regimes_pa_perf_table_from_sampled_returns(sampled_returns, regime_id, &
   num_regimes, prices, benchmark, freq, regime_avg, regime_pa, regime_sharpe, ra_perf_table, &
   perf_params, is_use_benchmark_means, additive_pa_returns_to_pa_total, sampled_return_type, &
   sharpe_convention, is_report_pa_returns, norm_q)
! compute_regimes_pa_perf_table_from_sampled_returns: the three regime panels plus the
! benchmark risk-adjusted performance table.
! - regime_avg: conditional means m_s
! - regime_pa: p.a. contributions, shifted by (PA_RETURN - sum_s contribution) * p_s so that
!   they add up to the table's PA_RETURN when additive_pa_returns_to_pa_total
! - regime_sharpe: SC_PA (default) the patched p.a. contributions over VOL; SC_ARITHMETIC /
!   SC_LOG sqrt(af) p_s m_s / std on simple / log sampled returns (sampled_return_type tells
!   whether the sampled returns are already log returns)
real(dp), intent(in) :: sampled_returns(:, :)
integer, intent(in) :: regime_id(:), num_regimes
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark, freq
real(dp), allocatable, intent(out) :: regime_avg(:, :), regime_pa(:, :), regime_sharpe(:, :)
type(perf_table_t), intent(out) :: ra_perf_table
type(perf_params_t), intent(in), optional :: perf_params
logical, intent(in), optional :: is_use_benchmark_means, additive_pa_returns_to_pa_total, &
   is_report_pa_returns
integer, intent(in), optional :: sampled_return_type, sharpe_convention
real(dp), allocatable, intent(out), optional :: norm_q(:)
real(dp), allocatable :: pa0(:, :), q(:), pa_for_sharpe(:, :), conv(:, :), cmeans(:, :), &
   q2(:), an_vol(:)
real(dp) :: total_sum, diff, af
integer :: j, s, sc, srt, jb
logical :: additive, use_bm, is_log_input
additive = .true.; use_bm = .false.
if (present(additive_pa_returns_to_pa_total)) additive = additive_pa_returns_to_pa_total
if (present(is_use_benchmark_means)) use_bm = is_use_benchmark_means
sc = SC_PA
if (present(sharpe_convention)) sc = sharpe_convention
srt = RT_RELATIVE
if (present(sampled_return_type)) srt = sampled_return_type

call compute_regime_avg(sampled_returns, regime_id, num_regimes, freq, regime_avg, pa0, q, &
   is_report_pa_returns)
ra_perf_table = compute_ra_perf_table_with_benchmark(prices, benchmark, perf_params)

regime_pa = pa0
if (additive) then
   do j = 1, size(pa0, 1)
      total_sum = sum(pa0(j, :), mask=.not. is_nan(pa0(j, :)))
      diff = ra_perf_table%values(j, PS_PA_RETURN) - total_sum
      do s = 1, num_regimes
         regime_pa(j, s) = pa0(j, s) + diff*q(s)
      end do
   end do
end if
pa_for_sharpe = regime_pa
if (use_bm) then
   jb = column_index(prices%names, benchmark)
   regime_pa(jb, :) = regime_avg(jb, :)
end if

allocate (regime_sharpe(size(pa0, 1), num_regimes))
if (sc == SC_ARITHMETIC .or. sc == SC_LOG) then
   af = get_annualization_factor(freq)
   is_log_input = srt == RT_LOG
   if (sc == SC_LOG) then
      if (is_log_input) then
         conv = sampled_returns
      else
         conv = log1p(sampled_returns)
      end if
   else
      if (is_log_input) then
         conv = expm1(sampled_returns)
      else
         conv = sampled_returns
      end if
   end if
   call compute_mean_freq_regimes(conv, regime_id, num_regimes, cmeans, q2)
   allocate (an_vol(size(conv, 2)))
   do j = 1, size(conv, 2)
      an_vol(j) = sqrt(af)*nanstd(conv(:, j), 1)
   end do
   do s = 1, num_regimes
      regime_sharpe(:, s) = cmeans(s, :)*(af*q(s))/an_vol
   end do
else if (sc == SC_PA) then
   do s = 1, num_regimes
      regime_sharpe(:, s) = pa_for_sharpe(:, s)/ra_perf_table%values(:, PS_VOL)
   end do
else
   call qis_error('unknown sharpe_convention '//str(sc))
end if
if (present(norm_q)) norm_q = q
end subroutine compute_regimes_pa_perf_table_from_sampled_returns

! ------------------------------------------------------------ classifiers

subroutine returns_quantiles_sampled_returns_with_regime_id(prices, benchmark, sampled_returns, &
   regime_id, freq, return_type, q, q_int, include_start_date, include_end_date)
! BenchmarkReturnsQuantilesRegime.compute_sampled_returns_with_regime_id: returns at freq
! (default 'QE'), the benchmark's returns bucketed by qis.utils.quantile_buckets with q
! (probabilities, default [0, .16, .84, 1]) or q_int (number of equal buckets)
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark
type(tseries), intent(out) :: sampled_returns
integer, allocatable, intent(out) :: regime_id(:)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: return_type, q_int
real(dp), intent(in), optional :: q(:)
logical, intent(in), optional :: include_start_date, include_end_date
real(dp), allocatable :: x(:)
integer :: jb, ierr, nocc
logical :: isd, ied
isd = .true.; ied = .true.
if (present(include_start_date)) isd = include_start_date
if (present(include_end_date)) ied = include_end_date
if (present(freq)) then
   sampled_returns = to_returns(prices, return_type=return_type, freq=freq, &
      include_start_date=isd, include_end_date=ied)
else
   sampled_returns = to_returns(prices, return_type=return_type, freq='QE', &
      include_start_date=isd, include_end_date=ied)
end if
if (size(sampled_returns%dates) < 3) &
   call qis_error('Need at least 3 returns in time series: decrease regime frequency')
jb = column_index(sampled_returns%names, benchmark)
x = sampled_returns%x(:, jb)
if (.not. any(is_finite(x))) call qis_error('Regime benchmark '//trim(benchmark)// &
   ' is degenerate: no finite returns')
if (present(q_int)) then
   regime_id = compute_bucket_codes(x, q_int, num_occupied=nocc, ierr=ierr)
else if (present(q)) then
   regime_id = compute_bucket_codes(x, q, num_occupied=nocc, ierr=ierr)
else
   regime_id = compute_bucket_codes(x, DEFAULT_REGIME_Q, num_occupied=nocc, ierr=ierr)
end if
if (ierr /= 0) call qis_error('Regime benchmark '//trim(benchmark)//' is degenerate: only '// &
   str(nocc)//' quantile bands are non-empty. This usually means a constant or zero-return '// &
   'block from misaligned navs')
end subroutine returns_quantiles_sampled_returns_with_regime_id

subroutine positive_negative_sampled_returns_with_regime_id(prices, benchmark, &
   sampled_returns, regime_id, freq, return_type, include_start_date, include_end_date)
! BenchmarkReturnsPositiveNegativeRegime.compute_sampled_returns_with_regime_id: code 0
! (Negative) for a negative benchmark return, 1 (Positive) for zero or positive, -1 if missing
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark
type(tseries), intent(out) :: sampled_returns
integer, allocatable, intent(out) :: regime_id(:)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: return_type
logical, intent(in), optional :: include_start_date, include_end_date
integer :: jb, i
logical :: isd, ied
isd = .true.; ied = .true.
if (present(include_start_date)) isd = include_start_date
if (present(include_end_date)) ied = include_end_date
if (present(freq)) then
   sampled_returns = to_returns(prices, return_type=return_type, freq=freq, &
      include_start_date=isd, include_end_date=ied)
else
   sampled_returns = to_returns(prices, return_type=return_type, freq='QE', &
      include_start_date=isd, include_end_date=ied)
end if
if (size(sampled_returns%dates) < 2) &
   call qis_error('Need at least 2 returns in time series: decrease regime frequency')
jb = column_index(sampled_returns%names, benchmark)
allocate (regime_id(size(sampled_returns%dates)))
do i = 1, size(regime_id)
   if (is_nan(sampled_returns%x(i, jb))) then
      regime_id(i) = -1
   else if (sampled_returns%x(i, jb) < 0.0_dp) then
      regime_id(i) = 0
   else
      regime_id(i) = 1
   end if
end do
end subroutine positive_negative_sampled_returns_with_regime_id

subroutine vols_quantiles_sampled_returns_with_regime_id(prices, benchmark, sampled_returns, &
   regime_id, freq, return_type, q, include_start_date, include_end_date, edges)
! BenchmarkVolsQuantilesRegime.compute_sampled_returns_with_regime_id: the benchmark's realised
! vols per freq period (compute_sampled_vols), bucketed into q (default 4) quantile buckets
! (pd.cut on the interior edges with open outer ends, right-closed), aligned by date onto the
! freq returns; periods without a finite vol are unclassified (-1). edges returns the interior
! edges (Python formats them into the bucket labels)
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark
type(tseries), intent(out) :: sampled_returns
integer, allocatable, intent(out) :: regime_id(:)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: return_type, q
logical, intent(in), optional :: include_start_date, include_end_date
real(dp), allocatable, intent(out), optional :: edges(:)
type(tseries) :: vols
character(len=:), allocatable :: fq
real(dp), allocatable :: v(:), e(:)
integer, allocatable :: codes(:), tmp(:)
integer :: jb, nq, ierr, nocc, i, k
logical :: isd, ied
isd = .true.; ied = .true.
if (present(include_start_date)) isd = include_start_date
if (present(include_end_date)) ied = include_end_date
nq = 4
if (present(q)) nq = q
if (nq <= 0) call qis_error('q must be a positive integer, got '//str(nq))
fq = 'QE'
if (present(freq)) fq = freq
jb = column_index(prices%names, benchmark)
vols = compute_sampled_vols(ts_column(prices, jb), freq_vol=fq, include_start_date=isd, &
   include_end_date=ied)
v = vols%x(:, 1)
if (.not. any(is_finite(v))) call qis_error('Volatility regime benchmark '//trim(benchmark)// &
   ' has no finite volatility observations')
tmp = compute_bucket_codes(pack(v, is_finite(v)), nq, num_occupied=nocc, ierr=ierr)
if (ierr /= 0) call qis_error('Volatility regime benchmark '//trim(benchmark)// &
   ' is degenerate: only '//str(nocc)//' of '//str(nq)//' quantile bands are non-empty')
e = compute_quantile_edges(v, nq)
codes = assign_bucket_codes(v, e)
sampled_returns = to_returns(prices, return_type=return_type, freq=fq, &
   include_start_date=isd, include_end_date=ied)
allocate (regime_id(size(sampled_returns%dates)))
regime_id = -1
do i = 1, size(sampled_returns%dates)
   k = findloc(vols%dates, sampled_returns%dates(i), dim=1)
   if (k > 0) regime_id(i) = codes(k)
end do
if (present(edges)) edges = e
end subroutine vols_quantiles_sampled_returns_with_regime_id

subroutine compute_regimes_pa_perf_table(prices, benchmark, regime_avg, regime_pa, &
   regime_sharpe, ra_perf_table, regime_classifier, freq, return_type, q, q_int, perf_params, &
   additive_pa_returns_to_pa_total, sharpe_convention, sampled_returns, regime_id, norm_q)
! RegimeClassifier.compute_regimes_pa_perf_table as called through each concrete classifier:
! classify (with include_start_date = include_end_date = True), then the regime panels with
! is_report_pa_returns = True and is_use_benchmark_means = False. regime_classifier selects
! the class (default RC_RETURNS_QUANTILES); freq / return_type / q / q_int are its constructor
! arguments (q_int is the number of buckets: an integer q in Python, the RC_VOLS_QUANTILES q)
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark
real(dp), allocatable, intent(out) :: regime_avg(:, :), regime_pa(:, :), regime_sharpe(:, :)
type(perf_table_t), intent(out) :: ra_perf_table
integer, intent(in), optional :: regime_classifier, return_type, q_int, sharpe_convention
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: q(:)
type(perf_params_t), intent(in), optional :: perf_params
logical, intent(in), optional :: additive_pa_returns_to_pa_total
type(tseries), intent(out), optional :: sampled_returns
integer, allocatable, intent(out), optional :: regime_id(:)
real(dp), allocatable, intent(out), optional :: norm_q(:)
type(tseries) :: sr
integer, allocatable :: rid(:)
character(len=:), allocatable :: fq
integer :: rc, rt, nreg
rc = RC_RETURNS_QUANTILES
if (present(regime_classifier)) rc = regime_classifier
rt = RT_RELATIVE
if (present(return_type)) rt = return_type
fq = 'QE'
if (present(freq)) fq = freq
select case (rc)
case (RC_RETURNS_QUANTILES)
   call returns_quantiles_sampled_returns_with_regime_id(prices, benchmark, sr, rid, fq, rt, &
      q, q_int)
   if (present(q_int)) then
      nreg = q_int
   else if (present(q)) then
      nreg = size(q) - 1
   else
      nreg = size(DEFAULT_REGIME_Q) - 1
   end if
case (RC_POSITIVE_NEGATIVE)
   call positive_negative_sampled_returns_with_regime_id(prices, benchmark, sr, rid, fq, rt)
   nreg = 2
case (RC_VOLS_QUANTILES)
   nreg = 4
   if (present(q_int)) nreg = q_int
   call vols_quantiles_sampled_returns_with_regime_id(prices, benchmark, sr, rid, fq, rt, nreg)
case default
   call qis_error('unknown regime_classifier '//str(rc))
end select
call compute_regimes_pa_perf_table_from_sampled_returns(sr%x, rid, nreg, prices, benchmark, &
   fq, regime_avg, regime_pa, regime_sharpe, ra_perf_table, perf_params, &
   additive_pa_returns_to_pa_total=additive_pa_returns_to_pa_total, sampled_return_type=rt, &
   sharpe_convention=sharpe_convention, is_report_pa_returns=.true., norm_q=norm_q)
if (present(sampled_returns)) sampled_returns = sr
if (present(regime_id)) regime_id = rid
end subroutine compute_regimes_pa_perf_table

subroutine compute_bnb_regimes_pa_perf_table(prices, benchmark, regime_avg, regime_pa, &
   regime_sharpe, ra_perf_table, freq, return_type, q, q_int, perf_params, sharpe_convention)
! compute_bnb_regimes_pa_perf_table: the BenchmarkReturnsQuantilesRegime table in one call
! (benchmark must be a column of prices; the benchmark_price variant is pandas plumbing)
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark
real(dp), allocatable, intent(out) :: regime_avg(:, :), regime_pa(:, :), regime_sharpe(:, :)
type(perf_table_t), intent(out) :: ra_perf_table
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: return_type, q_int, sharpe_convention
real(dp), intent(in), optional :: q(:)
type(perf_params_t), intent(in), optional :: perf_params
call compute_regimes_pa_perf_table(prices, benchmark, regime_avg, regime_pa, regime_sharpe, &
   ra_perf_table, RC_RETURNS_QUANTILES, freq, return_type, q, q_int, perf_params, &
   sharpe_convention=sharpe_convention)
end subroutine compute_bnb_regimes_pa_perf_table

function compute_regime_sharpe_decomposition(returns, benchmark_returns, af, q, q_int, &
   sharpe_convention, ddof, is_add_total) result(table)
! compute_regime_sharpe_decomposition: sr_s = sqrt(af) p_s m_s / std per asset over the rows
! where the asset and the benchmark are observed; regimes by quantile buckets of the
! non-missing benchmark returns (default one-sigma q). Columns: the regimes in order, then
! the total sqrt(af) mean / std when is_add_total. An empty regime is NaN. SC_LOG applies
! log1p to the returns; SC_PA is rejected as in Python.
real(dp), intent(in) :: returns(:, :), benchmark_returns(:), af
real(dp), intent(in), optional :: q(:)
integer, intent(in), optional :: q_int, sharpe_convention, ddof
logical, intent(in), optional :: is_add_total
real(dp), allocatable :: table(:, :)
real(dp), allocatable :: r(:, :), x(:), rr(:)
integer, allocatable :: codes_valid(:), codes(:), cc(:)
logical :: valid(size(benchmark_returns)), rows(size(benchmark_returns)), add_total
integer :: sc, dd, nreg, j, s, n, cnt
real(dp) :: sigma
sc = SC_ARITHMETIC
if (present(sharpe_convention)) sc = sharpe_convention
if (sc == SC_PA) call qis_error('PA regime Sharpe requires the c-adjusted table path: use '// &
   'compute_regimes_pa_perf_table_from_sampled_returns')
dd = 1
if (present(ddof)) dd = ddof
add_total = .true.
if (present(is_add_total)) add_total = is_add_total
valid = .not. is_nan(benchmark_returns)
if (count(valid) < 3) call qis_error('need at least 3 benchmark returns to classify, got '// &
   str(count(valid)))
x = pack(benchmark_returns, valid)
if (present(q_int)) then
   nreg = q_int
   codes_valid = compute_bucket_codes(x, q_int)
else if (present(q)) then
   nreg = size(q) - 1
   codes_valid = compute_bucket_codes(x, q)
else
   nreg = size(DEFAULT_REGIME_Q) - 1
   codes_valid = compute_bucket_codes(x, DEFAULT_REGIME_Q)
end if
allocate (codes(size(benchmark_returns)))
codes = -1
codes = unpack(codes_valid, valid, codes)
r = returns
if (sc == SC_LOG) r = log1p(r)
if (add_total) then
   allocate (table(size(r, 2), nreg + 1))
else
   allocate (table(size(r, 2), nreg))
end if
do j = 1, size(r, 2)
   rows = valid .and. .not. is_nan(r(:, j))
   rr = pack(r(:, j), rows)
   cc = pack(codes, rows)
   n = size(rr)
   sigma = nanstd(rr, dd)
   do s = 1, nreg
      cnt = count(cc == s - 1)
      if (cnt > 0) then
         table(j, s) = sqrt(af)*(real(cnt, dp)/real(n, dp))*nanmean(pack(rr, cc == s - 1))/sigma
      else
         table(j, s) = nan()
      end if
   end do
   if (add_total) table(j, nreg + 1) = sqrt(af)*nanmean(rr)/sigma
end do
end function compute_regime_sharpe_decomposition

end module qis_regime_classifier
