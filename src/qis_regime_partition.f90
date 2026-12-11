! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/regimes/partition.py: the benchmark-return partition shared by every function
! of qis.regimes (probabilities q from 0 to 1, bucket s holding the periods whose benchmark
! return lies between the q(s) and q(s+1) sample quantiles; default the one-sigma cut
! [0, 0.16, 0.84, 1] with the ids Bear, Normal, Bull).
!
! Representation used by all qis_regime_* modules: the "sampled returns with regime id" frame
! is a returns panel x(t, n) (rows = periods, columns = assets, NaN = missing) plus an integer
! array regime_id(t) of 0-based bucket codes (the categorical codes, -1 = unclassified, as in
! qis_regime_classifier and qis_quantile_buckets) and num_regimes, the number of categories in
! bucket order (get_ordered_regimes of Python is thus the code order 0 .. num_regimes-1).
! benchmark is the column index of the benchmark in x (Python: its column name).
!
! The module also holds the small numeric helpers shared by the regime modules (np.polyfit of
! degree one, np.corrcoef of a pair with pandas' pairwise NaN handling, regime row selection).
module qis_regime_partition
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_quantile_buckets, only: get_quantile_probabilities, compute_bucket_codes
implicit none
private
public :: ONE_SIGMA_QUANTILES, REGIME_ID_LEN, get_partition_quantiles, get_regime_ids, &
   is_symmetric, get_regime_probabilities, create_sampled_returns_with_regime_id, &
   num_partition_regimes, polyfit1, pair_corrcoef, regime_rows, count_unique

! the one-sigma cut, default of BenchmarkReturnsQuantilesRegime
real(dp), parameter :: ONE_SIGMA_QUANTILES(4) = [0.0_dp, 0.16_dp, 0.84_dp, 1.0_dp]
integer, parameter :: REGIME_ID_LEN = 16

contains

function get_partition_quantiles(q) result(qq)
! get_partition_quantiles: validated partition probabilities, the one-sigma cut when absent
real(dp), intent(in), optional :: q(:)
real(dp), allocatable :: qq(:)
if (present(q)) then
   if (size(q) < 3) call qis_error('get_partition_quantiles: q needs at least two buckets')
   qq = get_quantile_probabilities(q)
else
   qq = ONE_SIGMA_QUANTILES
end if
end function get_partition_quantiles

integer function num_partition_regimes(q) result(n)
! number of buckets of the partition q (one-sigma cut when absent)
real(dp), intent(in), optional :: q(:)
real(dp), allocatable :: qq(:)
qq = get_partition_quantiles(q)
n = size(qq) - 1
end function num_partition_regimes

function get_regime_ids(q, regime_ids) result(ids)
! get_regime_ids: ordered regime ids of a partition; Bear, Normal, Bull for three buckets and
! Q1 .. Qn otherwise, or the explicit regime_ids (one per bucket)
real(dp), intent(in), optional :: q(:)
character(len=*), intent(in), optional :: regime_ids(:)
character(len=REGIME_ID_LEN), allocatable :: ids(:)
integer :: n, k
n = num_partition_regimes(q)
allocate (ids(n))
if (present(regime_ids)) then
   if (size(regime_ids) /= n) call qis_error(str(n)//' buckets need '//str(n)//' regime ids')
   ids = regime_ids
else if (n == 3) then
   ids = [character(len=REGIME_ID_LEN) :: 'Bear', 'Normal', 'Bull']
else
   do k = 1, n
      write (ids(k), "('Q',i0)") k
   end do
end if
end function get_regime_ids

logical function is_symmetric(q)
! _is_symmetric: q(i) + q(n+1-i) = 1 within an absolute 1e-12
real(dp), intent(in) :: q(:)
is_symmetric = all(abs(q + q(size(q):1:-1) - 1.0_dp) <= 1.0e-12_dp)
end function is_symmetric

function get_regime_probabilities(q) result(probs)
! get_regime_probabilities: population probability of each bucket, np.diff(q), with mirrored
! buckets of a symmetric partition made exactly equal
real(dp), intent(in), optional :: q(:)
real(dp), allocatable :: probs(:), qq(:)
integer :: n, i
qq = get_partition_quantiles(q)
probs = qq(2:) - qq(:size(qq) - 1)
if (is_symmetric(qq)) then
   n = size(probs)
   do i = 1, n/2
      probs(n + 1 - i) = probs(i)
   end do
end if
end function get_regime_probabilities

function create_sampled_returns_with_regime_id(returns, benchmark, q) result(regime_id)
! create_sampled_returns_with_regime_id: the regime codes of the benchmark column of a returns
! panel by qis.utils.quantile_buckets (no resampling); a period without a benchmark return gets
! -1. The returned codes together with returns form the sampled frame.
! Errors: fewer than 3 benchmark returns or an empty regime
real(dp), intent(in) :: returns(:, :)
integer, intent(in) :: benchmark
real(dp), intent(in), optional :: q(:)
integer :: regime_id(size(returns, 1))
real(dp), allocatable :: qq(:)
integer :: ierr, nocc
if (benchmark < 1 .or. benchmark > size(returns, 2)) &
   call qis_error('create_sampled_returns_with_regime_id: benchmark is not a column of returns')
qq = get_partition_quantiles(q)
if (count(.not. is_nan(returns(:, benchmark))) < 3) call qis_error( &
   'need at least 3 benchmark returns to classify, got '// &
   str(count(.not. is_nan(returns(:, benchmark)))))
regime_id = compute_bucket_codes(returns(:, benchmark), qq, num_occupied=nocc, ierr=ierr)
if (ierr /= 0) call qis_error('benchmark is degenerate: only '//str(nocc)//' of '// &
   str(size(qq) - 1)//' quantile buckets are non-empty')
end function create_sampled_returns_with_regime_id

! ------------------------------------------------------------ shared numeric helpers

function regime_rows(regime_id, regime) result(rows)
! row numbers (in order) of the periods in regime (0-based code)
integer, intent(in) :: regime_id(:), regime
integer, allocatable :: rows(:)
integer :: i
rows = pack([(i, i=1, size(regime_id))], regime_id == regime)
end function regime_rows

integer function count_unique(x) result(n)
! pandas nunique: number of distinct non-NaN values
real(dp), intent(in) :: x(:)
real(dp), allocatable :: v(:)
integer :: i, j
logical :: seen
v = pack(x, .not. is_nan(x))
n = 0
do i = 1, size(v)
   seen = .false.
   do j = 1, i - 1
      if (v(j) == v(i)) then
         seen = .true.
         exit
      end if
   end do
   if (.not. seen) n = n + 1
end do
end function count_unique

subroutine polyfit1(x, y, slope, intercept)
! np.polyfit(x, y, 1): least-squares line. A constant non-zero x has the minimum-norm solution
! of numpy's column-scaled lstsq, slope = mean(y)/(2x), intercept = mean(y)/2; fewer than one
! observation, or x identically zero, gives NaN (numpy raises)
real(dp), intent(in) :: x(:), y(:)
real(dp), intent(out) :: slope, intercept
real(dp) :: xm, ym, sxx, sxy
integer :: n
n = size(x)
if (n < 1) then
   slope = nan(); intercept = nan()
   return
end if
xm = sum(x)/n
ym = sum(y)/n
sxx = sum((x - xm)**2)
sxy = sum((x - xm)*(y - ym))
if (sxx > 0.0_dp) then
   slope = sxy/sxx
   intercept = ym - slope*xm
else if (x(1) /= 0.0_dp) then
   slope = ym/(2.0_dp*x(1))
   intercept = 0.5_dp*ym
else
   slope = nan(); intercept = nan()
end if
end subroutine polyfit1

real(dp) function pair_corrcoef(a, b) result(c)
! pandas Series.corr / DataFrame.corrwith (Pearson): np.corrcoef(a, b)[0, 1] over the rows
! where both are non-NaN, clipped to [-1, 1]; NaN with fewer than 2 such rows
real(dp), intent(in) :: a(:), b(:)
logical :: m(size(a))
real(dp), allocatable :: u(:), v(:)
real(dp) :: f, c00, c11, c01
integer :: n
m = .not. (is_nan(a) .or. is_nan(b))
n = count(m)
if (n < 2) then
   c = nan()
   return
end if
u = pack(a, m)
v = pack(b, m)
u = u - sum(u)/n
v = v - sum(v)/n
f = 1.0_dp/real(n - 1, dp)
c00 = sum(u*u)*f
c11 = sum(v*v)*f
c01 = sum(u*v)*f
c = c01/sqrt(c00)/sqrt(c11)
if (is_finite(c)) c = max(-1.0_dp, min(1.0_dp, c))
end function pair_corrcoef

end module qis_regime_partition
