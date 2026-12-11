! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/utils/quantile_buckets.py: the one rule by which qis assigns observations to
! quantile buckets (regime classifiers, regime Sharpe decomposition, quantile hue buckets).
!
! Rule (see the Python module docstring):
! - an integer k gives probabilities i/k, those not exact in binary rounded up to the next
!   double (as pd.qcut); an explicit vector must increase strictly from 0 to 1
! - interior edges are type-7 sample quantiles at h = (n-1) p of the finite observations, a
!   position within POSITION_TOLERANCE of a whole number being taken as that number
! - buckets are right-closed with open outer ends: the code of an observation is the number of
!   interior edges strictly below it; a tie with an edge falls in the lower bucket
! - NaN / infinite observations get code -1
! Bucket codes are 0-based exactly as in Python (0 = lowest bucket, -1 = missing), since they
! are data values (the categorical codes), not array positions.
! An empty bucket raises EmptyQuantileBucketError in Python; here the optional ierr argument
! returns 1 (with num_occupied), and without ierr the program stops via qis_error.
module qis_quantile_buckets
use qis_kinds, only: dp, nan, is_finite, qis_error, str
use qis_np_ops, only: sort
implicit none
private
public :: POSITION_TOLERANCE, get_quantile_probabilities, compute_quantile_edges, &
   compute_sample_quantiles, assign_bucket_codes, compute_bucket_codes, &
   classify_quantile_buckets, num_quantile_buckets

real(dp), parameter :: POSITION_TOLERANCE = 1.0e-9_dp

interface get_quantile_probabilities
   module procedure get_quantile_probabilities_k, get_quantile_probabilities_p
end interface get_quantile_probabilities
interface compute_quantile_edges
   module procedure compute_quantile_edges_k, compute_quantile_edges_p
end interface compute_quantile_edges
interface compute_bucket_codes
   module procedure compute_bucket_codes_k, compute_bucket_codes_p
end interface compute_bucket_codes
interface classify_quantile_buckets
   module procedure classify_quantile_buckets_k, classify_quantile_buckets_p
end interface classify_quantile_buckets
interface num_quantile_buckets
   module procedure num_quantile_buckets_k, num_quantile_buckets_p
end interface num_quantile_buckets

contains

function get_quantile_probabilities_k(q) result(probs)
! get_quantile_probabilities for an integer q: np.linspace(0, 1, q+1) with the fractions that
! are not exact in binary (q*p /= i) rounded up to the next double
integer, intent(in) :: q
real(dp), allocatable :: probs(:)
real(dp) :: step
integer :: i
if (q < 1) call qis_error('get_quantile_probabilities: q must be a positive integer, got '// &
   str(q))
allocate (probs(q + 1))
step = 1.0_dp/real(q, dp)
do i = 0, q - 1
   probs(i + 1) = real(i, dp)*step
end do
probs(q + 1) = 1.0_dp
do i = 0, q
   if (real(q, dp)*probs(i + 1) /= real(i, dp)) probs(i + 1) = nearest(probs(i + 1), 1.0_dp)
end do
end function get_quantile_probabilities_k

function get_quantile_probabilities_p(q) result(probs)
! get_quantile_probabilities for explicit probabilities: validated, increasing from 0 to 1
real(dp), intent(in) :: q(:)
real(dp), allocatable :: probs(:)
integer :: i
if (size(q) < 2) call qis_error('get_quantile_probabilities: q needs at least one bucket')
if (q(1) /= 0.0_dp .or. q(size(q)) /= 1.0_dp) &
   call qis_error('get_quantile_probabilities: q must increase strictly from 0.0 to 1.0')
do i = 2, size(q)
   if (.not. (q(i) - q(i - 1) > 0.0_dp)) &
      call qis_error('get_quantile_probabilities: q must increase strictly from 0.0 to 1.0')
end do
probs = q
end function get_quantile_probabilities_p

integer function num_quantile_buckets_k(q) result(k)
! number of buckets of an integer partition
integer, intent(in) :: q
k = q
end function num_quantile_buckets_k

integer function num_quantile_buckets_p(q) result(k)
! number of buckets of a probability vector
real(dp), intent(in) :: q(:)
k = size(q) - 1
end function num_quantile_buckets_p

function compute_sample_quantiles(x, probs) result(qv)
! compute_sample_quantiles: type-7 quantiles of the finite observations at h = (n-1) p, with
! numpy's floating-point steps evaluated from the nearer end, and a position within
! POSITION_TOLERANCE of a whole number snapped to it
real(dp), intent(in) :: x(:), probs(:)
real(dp) :: qv(size(probs))
real(dp), allocatable :: values(:)
real(dp) :: position, nearest_pos, weight, lower, upper, step
integer :: n, i, below, above
if (any(probs < 0.0_dp .or. probs > 1.0_dp)) &
   call qis_error('compute_sample_quantiles: probabilities must lie in [0, 1]')
values = sort(pack(x, is_finite(x)))
n = size(values)
if (n == 0) call qis_error('compute_sample_quantiles: need at least one finite observation '// &
   'to estimate quantile edges')
do i = 1, size(probs)
   position = real(n - 1, dp)*probs(i)
   nearest_pos = anint(position)
   if (abs(position - nearest_pos) <= POSITION_TOLERANCE*max(1.0_dp, nearest_pos)) &
      position = nearest_pos
   position = min(max(position, 0.0_dp), real(n - 1, dp))
   below = floor(position)
   above = min(below + 1, n - 1)
   weight = position - real(below, dp)
   lower = values(below + 1)
   upper = values(above + 1)
   step = upper - lower
   if (weight >= 0.5_dp) then
      qv(i) = upper - step*(1.0_dp - weight)
   else
      qv(i) = lower + step*weight
   end if
end do
end function compute_sample_quantiles

function compute_quantile_edges_k(x, q) result(edges)
! compute_quantile_edges: the q-1 interior edges of an integer q-bucket partition
real(dp), intent(in) :: x(:)
integer, intent(in) :: q
real(dp), allocatable :: edges(:), probs(:)
probs = get_quantile_probabilities_k(q)
edges = compute_sample_quantiles(x, probs(2:q))
end function compute_quantile_edges_k

function compute_quantile_edges_p(x, q) result(edges)
! compute_quantile_edges: interior edges for explicit probabilities q
real(dp), intent(in) :: x(:), q(:)
real(dp), allocatable :: edges(:), probs(:)
probs = get_quantile_probabilities_p(q)
edges = compute_sample_quantiles(x, probs(2:size(probs) - 1))
end function compute_quantile_edges_p

pure function assign_bucket_codes(x, edges) result(codes)
! assign_bucket_codes: code = number of edges strictly below the observation
! (np.searchsorted side='left'), -1 for a NaN or infinite observation
real(dp), intent(in) :: x(:), edges(:)
integer :: codes(size(x))
integer :: i
do i = 1, size(x)
   if (is_finite(x(i))) then
      codes(i) = count(edges < x(i))
   else
      codes(i) = -1
   end if
end do
end function assign_bucket_codes

function codes_with_occupancy(x, edges, is_require_occupied, num_occupied, ierr) result(codes)
! shared body of compute_bucket_codes: assignment plus the occupancy check
real(dp), intent(in) :: x(:), edges(:)
logical, intent(in), optional :: is_require_occupied
integer, intent(out), optional :: num_occupied, ierr
integer :: codes(size(x))
logical :: req
integer :: nb, nocc, b
codes = assign_bucket_codes(x, edges)
nb = size(edges) + 1
nocc = 0
do b = 0, nb - 1
   if (any(codes == b)) nocc = nocc + 1
end do
if (present(num_occupied)) num_occupied = nocc
if (present(ierr)) ierr = 0
req = .true.
if (present(is_require_occupied)) req = is_require_occupied
if (req .and. nocc < nb) then
   if (present(ierr)) then
      ierr = 1
   else
      call qis_error('only '//str(nocc)//' of '//str(nb)//' quantile buckets are non-empty')
   end if
end if
end function codes_with_occupancy

function compute_bucket_codes_k(x, q, is_require_occupied, num_occupied, ierr) result(codes)
! compute_bucket_codes with an integer partition q
real(dp), intent(in) :: x(:)
integer, intent(in) :: q
logical, intent(in), optional :: is_require_occupied
integer, intent(out), optional :: num_occupied, ierr
integer :: codes(size(x))
codes = codes_with_occupancy(x, compute_quantile_edges_k(x, q), is_require_occupied, &
   num_occupied, ierr)
end function compute_bucket_codes_k

function compute_bucket_codes_p(x, q, is_require_occupied, num_occupied, ierr) result(codes)
! compute_bucket_codes with explicit probabilities q
real(dp), intent(in) :: x(:), q(:)
logical, intent(in), optional :: is_require_occupied
integer, intent(out), optional :: num_occupied, ierr
integer :: codes(size(x))
codes = codes_with_occupancy(x, compute_quantile_edges_p(x, q), is_require_occupied, &
   num_occupied, ierr)
end function compute_bucket_codes_p

function classify_quantile_buckets_k(x, q, labels, is_require_occupied, num_occupied, ierr) &
   result(codes)
! classify_quantile_buckets: the categorical is represented by its codes (0-based, -1 missing);
! labels, if given, are only checked to hold one label per bucket (labels(code+1) is the label)
real(dp), intent(in) :: x(:)
integer, intent(in) :: q
character(len=*), intent(in), optional :: labels(:)
logical, intent(in), optional :: is_require_occupied
integer, intent(out), optional :: num_occupied, ierr
integer :: codes(size(x))
if (present(labels)) then
   if (size(labels) /= q) call qis_error(str(q)//' quantile buckets need '//str(q)//' labels')
end if
codes = compute_bucket_codes_k(x, q, is_require_occupied, num_occupied, ierr)
end function classify_quantile_buckets_k

function classify_quantile_buckets_p(x, q, labels, is_require_occupied, num_occupied, ierr) &
   result(codes)
! classify_quantile_buckets with explicit probabilities q
real(dp), intent(in) :: x(:), q(:)
character(len=*), intent(in), optional :: labels(:)
logical, intent(in), optional :: is_require_occupied
integer, intent(out), optional :: num_occupied, ierr
integer :: codes(size(x))
if (present(labels)) then
   if (size(labels) /= size(q) - 1) call qis_error(str(size(q) - 1)// &
      ' quantile buckets need as many labels')
end if
codes = compute_bucket_codes_p(x, q, is_require_occupied, num_occupied, ierr)
end function classify_quantile_buckets_p

end module qis_quantile_buckets
