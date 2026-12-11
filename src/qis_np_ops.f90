! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! NaN-aware array utilities: translates qis/utils/np_ops.py and the numpy/pandas reductions
! (nanmean, nanstd, ffill, shift, quantile, ...) the Python code relies on.
! 2-d arrays are stored as x(t, n): rows are dates, columns are assets, as in a DataFrame.
module qis_np_ops
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
implicit none
private
public :: nanmean, nansum, nanvar, nanstd, nanmin, nanmax, count_finite, ffill, bfill, &
   first_nonnan_index, last_nonnan_index, first_nonnan_values, last_nonnan_values, &
   shift, quantile, nanquantile, nanmedian, median, sort, argsort, rank_data, &
   covar_to_corr, nancumsum, to_finite, running_mean, compute_expanding_power, &
   np_nonan_weighted_avg, nanmean_cols, nanstd_cols, nansum_rows, tensor_mean, &
   set_nans_for_warmup_period, compute_paired_signs, find_nearest, a_rank, &
   ffill_between_nans, mean, std, var, cov, corr, cross_sectional_rank

interface ffill
   module procedure ffill_1d, ffill_2d
end interface ffill
interface bfill
   module procedure bfill_1d, bfill_2d
end interface bfill
interface shift
   module procedure shift_1d, shift_2d
end interface shift
interface to_finite
   module procedure to_finite_1d, to_finite_2d
end interface to_finite
interface ffill_between_nans
   module procedure ffill_between_nans_1d, ffill_between_nans_2d
end interface ffill_between_nans

contains

! ------------------------------------------------------------ reductions over 1-d data

! The NaN-skipping reductions below are explicit loops with an inline NaN test (v /= v):
! the same sequential summation order as the masked sum / count intrinsics they replace, so
! the same results, without the logical mask temporaries and per-element calls.

pure integer function count_finite(x)
real(dp), intent(in) :: x(:)
integer :: i
count_finite = 0
do i = 1, size(x)
   if (abs(x(i)) <= huge(x(i))) count_finite = count_finite + 1
end do
end function count_finite

pure real(dp) function nansum(x)
real(dp), intent(in) :: x(:)
integer :: i
nansum = 0.0_dp
do i = 1, size(x)
   if (x(i) == x(i)) nansum = nansum + x(i)
end do
end function nansum

pure real(dp) function nanmean(x)
! mean over non-NaN entries; NaN when there are none (numpy.nanmean)
real(dp), intent(in) :: x(:)
integer :: n, i
real(dp) :: sm
n = 0
sm = 0.0_dp
do i = 1, size(x)
   if (x(i) == x(i)) then
      n = n + 1
      sm = sm + x(i)
   end if
end do
if (n == 0) then
   nanmean = nan()
else
   nanmean = sm/n
end if
end function nanmean

pure real(dp) function nanvar(x, ddof)
! variance over non-NaN entries with delta degrees of freedom ddof (default 0, as numpy)
real(dp), intent(in) :: x(:)
integer, intent(in), optional :: ddof
integer :: n, dd, i
real(dp) :: m, sm
dd = 0
if (present(ddof)) dd = ddof
n = 0
sm = 0.0_dp
do i = 1, size(x)
   if (x(i) == x(i)) then
      n = n + 1
      sm = sm + x(i)
   end if
end do
if (n - dd <= 0) then
   nanvar = nan()
   return
end if
m = sm/n
sm = 0.0_dp
do i = 1, size(x)
   if (x(i) == x(i)) sm = sm + (x(i) - m)**2
end do
nanvar = sm/(n - dd)
end function nanvar

pure real(dp) function nanstd(x, ddof)
real(dp), intent(in) :: x(:)
integer, intent(in), optional :: ddof
nanstd = sqrt(nanvar(x, ddof))
end function nanstd

pure real(dp) function mean(x)
real(dp), intent(in) :: x(:)
if (size(x) == 0) then
   mean = nan()
else
   mean = sum(x)/size(x)
end if
end function mean

pure real(dp) function var(x, ddof)
real(dp), intent(in) :: x(:)
integer, intent(in), optional :: ddof
integer :: dd
dd = 0
if (present(ddof)) dd = ddof
if (size(x) - dd <= 0) then
   var = nan()
else
   var = sum((x - sum(x)/size(x))**2)/(size(x) - dd)
end if
end function var

pure real(dp) function std(x, ddof)
real(dp), intent(in) :: x(:)
integer, intent(in), optional :: ddof
std = sqrt(var(x, ddof))
end function std

pure real(dp) function cov(x, y, ddof)
! covariance over pairs where both x and y are not NaN (pandas pairwise convention)
real(dp), intent(in) :: x(:), y(:)
integer, intent(in), optional :: ddof
logical :: ok(size(x))
integer :: n, dd
real(dp) :: mx, my
dd = 1
if (present(ddof)) dd = ddof
ok = .not. (is_nan(x) .or. is_nan(y))
n = count(ok)
if (n - dd <= 0) then
   cov = nan()
   return
end if
mx = sum(x, mask=ok)/n
my = sum(y, mask=ok)/n
cov = sum((x - mx)*(y - my), mask=ok)/(n - dd)
end function cov

pure real(dp) function corr(x, y)
! Pearson correlation over pairs where both are not NaN
real(dp), intent(in) :: x(:), y(:)
logical :: ok(size(x))
integer :: n
real(dp) :: mx, my, sxy, sxx, syy
ok = .not. (is_nan(x) .or. is_nan(y))
n = count(ok)
if (n < 2) then
   corr = nan()
   return
end if
mx = sum(x, mask=ok)/n
my = sum(y, mask=ok)/n
sxy = sum((x - mx)*(y - my), mask=ok)
sxx = sum((x - mx)**2, mask=ok)
syy = sum((y - my)**2, mask=ok)
if (sxx > 0.0_dp .and. syy > 0.0_dp) then
   corr = sxy/sqrt(sxx*syy)
else
   corr = nan()
end if
end function corr

pure real(dp) function nanmin(x)
real(dp), intent(in) :: x(:)
integer :: i
logical :: any_ok
any_ok = .false.
nanmin = 0.0_dp
do i = 1, size(x)
   if (x(i) == x(i)) then
      if (.not. any_ok) then
         nanmin = x(i)
         any_ok = .true.
      else if (x(i) < nanmin) then
         nanmin = x(i)
      end if
   end if
end do
if (.not. any_ok) nanmin = nan()
end function nanmin

pure real(dp) function nanmax(x)
real(dp), intent(in) :: x(:)
integer :: i
logical :: any_ok
any_ok = .false.
nanmax = 0.0_dp
do i = 1, size(x)
   if (x(i) == x(i)) then
      if (.not. any_ok) then
         nanmax = x(i)
         any_ok = .true.
      else if (x(i) > nanmax) then
         nanmax = x(i)
      end if
   end if
end do
if (.not. any_ok) nanmax = nan()
end function nanmax

pure function nanmean_cols(x) result(m)
! column means of x(t, n) skipping NaN (DataFrame.mean())
real(dp), intent(in) :: x(:, :)
real(dp) :: m(size(x, 2))
integer :: j
do j = 1, size(x, 2)
   m(j) = nanmean(x(:, j))
end do
end function nanmean_cols

pure function nanstd_cols(x, ddof) result(s)
real(dp), intent(in) :: x(:, :)
integer, intent(in), optional :: ddof
real(dp) :: s(size(x, 2))
integer :: j
do j = 1, size(x, 2)
   s(j) = nanstd(x(:, j), ddof)
end do
end function nanstd_cols

pure function nansum_rows(x) result(s)
! row sums of x(t, n) skipping NaN; NaN when the whole row is NaN
real(dp), intent(in) :: x(:, :)
real(dp) :: s(size(x, 1))
integer :: i
do i = 1, size(x, 1)
   if (all(is_nan(x(i, :)))) then
      s(i) = nan()
   else
      s(i) = nansum(x(i, :))
   end if
end do
end function nansum_rows

pure real(dp) function np_nonan_weighted_avg(a, weights)
! weighted average over entries where a is finite (np_nonan_weighted_avg)
real(dp), intent(in) :: a(:), weights(:)
logical :: ok(size(a))
real(dp) :: w
ok = is_finite(a)
w = sum(weights, mask=ok)
if (w /= 0.0_dp) then
   np_nonan_weighted_avg = sum(a*weights, mask=ok)/w
else
   np_nonan_weighted_avg = nan()
end if
end function np_nonan_weighted_avg

pure function tensor_mean(a) result(m)
! mean over the first axis of a tensor a(t, n, n)
real(dp), intent(in) :: a(:, :, :)
real(dp) :: m(size(a, 2), size(a, 3))
integer :: i, j
do j = 1, size(a, 3)
   do i = 1, size(a, 2)
      m(i, j) = nanmean(a(:, i, j))
   end do
end do
end function tensor_mean

! ------------------------------------------------------------ first / last non-NaN

pure integer function first_nonnan_index(x) result(k)
! index of the first non-NaN entry, 0 if none
real(dp), intent(in) :: x(:)
integer :: i
k = 0
do i = 1, size(x)
   if (.not. is_nan(x(i))) then
      k = i
      return
   end if
end do
end function first_nonnan_index

pure integer function last_nonnan_index(x) result(k)
real(dp), intent(in) :: x(:)
integer :: i
k = 0
do i = size(x), 1, -1
   if (.not. is_nan(x(i))) then
      k = i
      return
   end if
end do
end function last_nonnan_index

pure function first_nonnan_values(x) result(v)
real(dp), intent(in) :: x(:, :)
real(dp) :: v(size(x, 2))
integer :: j, k
do j = 1, size(x, 2)
   k = first_nonnan_index(x(:, j))
   if (k > 0) then
      v(j) = x(k, j)
   else
      v(j) = nan()
   end if
end do
end function first_nonnan_values

pure function last_nonnan_values(x) result(v)
real(dp), intent(in) :: x(:, :)
real(dp) :: v(size(x, 2))
integer :: j, k
do j = 1, size(x, 2)
   k = last_nonnan_index(x(:, j))
   if (k > 0) then
      v(j) = x(k, j)
   else
      v(j) = nan()
   end if
end do
end function last_nonnan_values

! ------------------------------------------------------------ fills and shifts

pure function ffill_1d(x) result(y)
real(dp), intent(in) :: x(:)
real(dp) :: y(size(x))
integer :: i
! inline NaN test (v /= v is is_nan under IEEE arithmetic): this runs on whole panels
y = x
do i = 2, size(y)
   if (y(i) /= y(i)) y(i) = y(i - 1)
end do
end function ffill_1d

pure function ffill_2d(x) result(y)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(x, 1), size(x, 2))
real(dp) :: last
integer :: i, j
do j = 1, size(x, 2)
   if (size(x, 1) == 0) exit
   last = x(1, j)
   y(1, j) = last
   do i = 2, size(x, 1)
      if (x(i, j) == x(i, j)) last = x(i, j)
      y(i, j) = last
   end do
end do
end function ffill_2d

pure function bfill_1d(x) result(y)
real(dp), intent(in) :: x(:)
real(dp) :: y(size(x))
integer :: i
y = x
do i = size(y) - 1, 1, -1
   if (is_nan(y(i))) y(i) = y(i + 1)
end do
end function bfill_1d

pure function bfill_2d(x) result(y)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(x, 1), size(x, 2))
integer :: j
do j = 1, size(x, 2)
   y(:, j) = bfill_1d(x(:, j))
end do
end function bfill_2d

pure function ffill_between_nans_1d(x) result(y)
! forward fill only inside the span between the first and last non-NaN values
! (df_price_ffill_between_nans with method='ffill')
real(dp), intent(in) :: x(:)
real(dp) :: y(size(x))
integer :: i0, i1
y = x
i0 = first_nonnan_index(x)
i1 = last_nonnan_index(x)
if (i0 > 0) y(i0:i1) = ffill_1d(x(i0:i1))
end function ffill_between_nans_1d

pure function ffill_between_nans_2d(x) result(y)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(x, 1), size(x, 2))
integer :: j
do j = 1, size(x, 2)
   y(:, j) = ffill_between_nans_1d(x(:, j))
end do
end function ffill_between_nans_2d

pure function shift_1d(x, k, fill) result(y)
! pandas shift: y(i) = x(i-k), filled with fill (default NaN)
real(dp), intent(in) :: x(:)
integer, intent(in) :: k
real(dp), intent(in), optional :: fill
real(dp) :: y(size(x))
integer :: n
n = size(x)
if (present(fill)) then
   y = fill
else
   y = nan()
end if
if (abs(k) >= n) return
if (k >= 0) then
   y(k + 1:n) = x(1:n - k)
else
   y(1:n + k) = x(1 - k:n)
end if
end function shift_1d

pure function shift_2d(x, k, fill) result(y)
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: k
real(dp), intent(in), optional :: fill
real(dp) :: y(size(x, 1), size(x, 2))
integer :: j
do j = 1, size(x, 2)
   y(:, j) = shift_1d(x(:, j), k, fill)
end do
end function shift_2d

pure function to_finite_1d(x, fill_value) result(y)
real(dp), intent(in) :: x(:)
real(dp), intent(in), optional :: fill_value
real(dp) :: y(size(x))
real(dp) :: f
f = 0.0_dp
if (present(fill_value)) f = fill_value
y = merge(x, f, is_finite(x))
end function to_finite_1d

pure function to_finite_2d(x, fill_value) result(y)
real(dp), intent(in) :: x(:, :)
real(dp), intent(in), optional :: fill_value
real(dp) :: y(size(x, 1), size(x, 2))
real(dp) :: f
f = 0.0_dp
if (present(fill_value)) f = fill_value
y = merge(x, f, is_finite(x))
end function to_finite_2d

pure function nancumsum(x) result(y)
! cumulative sum treating NaN as zero but leaving NaN positions NaN (pandas cumsum(skipna))
real(dp), intent(in) :: x(:)
real(dp) :: y(size(x))
real(dp) :: s
integer :: i
s = 0.0_dp
do i = 1, size(x)
   if (is_nan(x(i))) then
      y(i) = nan()
   else
      s = s + x(i)
      y(i) = s
   end if
end do
end function nancumsum

pure function running_mean(x, n, fill_value) result(y)
! moving average of the last n values, first n-1 entries filled (np_ops.running_mean)
real(dp), intent(in) :: x(:)
integer, intent(in) :: n
real(dp), intent(in), optional :: fill_value
real(dp) :: y(size(x))
real(dp) :: c(0:size(x))
integer :: i
c(0) = 0.0_dp
do i = 1, size(x)
   c(i) = c(i - 1) + x(i)
end do
if (present(fill_value)) then
   y = fill_value
else
   y = nan()
end if
do i = n, size(x)
   y(i) = (c(i) - c(i - n))/n
end do
end function running_mean

pure function compute_expanding_power(n, power_lambda, reverse_columns) result(p)
! [1, lambda, lambda^2, ...] of length n, optionally reversed
integer, intent(in) :: n
real(dp), intent(in) :: power_lambda
logical, intent(in), optional :: reverse_columns
real(dp) :: p(n)
integer :: i
do i = 1, n
   p(i) = power_lambda**(i - 1)
end do
if (present(reverse_columns)) then
   if (reverse_columns) p = p(n:1:-1)
end if
end function compute_expanding_power

pure function set_nans_for_warmup_period(a, warmup_period) result(b)
! set_nans_for_warmup_period: per column, values before the (warmup_period+1)-th finite value
! are set to NaN (the whole column when there are not enough finite values)
real(dp), intent(in) :: a(:, :)
integer, intent(in) :: warmup_period
real(dp) :: b(size(a, 1), size(a, 2))
integer :: i, j, cnt
b = a
if (warmup_period <= 0) return
do j = 1, size(a, 2)
   cnt = 0
   do i = 1, size(a, 1)
      if (is_finite(a(i, j))) then
         if (cnt == warmup_period) exit
         cnt = cnt + 1
      end if
      b(i, j) = nan()
   end do
end do
end function set_nans_for_warmup_period

pure function compute_paired_signs(x, y) result(s)
! (positive x & positive y, negative & negative, positive/negative, negative/positive) counts
real(dp), intent(in) :: x(:), y(:)
integer :: s(4)
s(1) = count(x > 0 .and. y > 0)
s(2) = count(x < 0 .and. y < 0)
s(3) = count(x > 0 .and. y < 0)
s(4) = count(x < 0 .and. y > 0)
end function compute_paired_signs

pure integer function find_nearest(a, value) result(k)
! index of the element of a nearest to value
real(dp), intent(in) :: a(:), value
k = minloc(abs(a - value), dim=1)
end function find_nearest

! ------------------------------------------------------------ sorting, ranks, quantiles

pure function sort(x) result(y)
real(dp), intent(in) :: x(:)
real(dp) :: y(size(x))
y = x(argsort(x))
end function sort

pure function argsort(x) result(idx)
! stable merge sort permutation (numpy argsort kind='stable'); NaN placed last
real(dp), intent(in) :: x(:)
integer :: idx(size(x))
integer :: tmp(size(x))
integer :: n, width, lo, mid, hi, i, j, k
n = size(x)
idx = [(i, i=1, n)]
width = 1
do while (width < n)
   lo = 1
   do while (lo <= n)
      mid = min(lo + width - 1, n)
      hi = min(lo + 2*width - 1, n)
      i = lo; j = mid + 1; k = lo
      do while (i <= mid .and. j <= hi)
         if (le(x(idx(i)), x(idx(j)))) then
            tmp(k) = idx(i); i = i + 1
         else
            tmp(k) = idx(j); j = j + 1
         end if
         k = k + 1
      end do
      do while (i <= mid)
         tmp(k) = idx(i); i = i + 1; k = k + 1
      end do
      do while (j <= hi)
         tmp(k) = idx(j); j = j + 1; k = k + 1
      end do
      lo = lo + 2*width
   end do
   idx = tmp
   width = 2*width
end do
contains
pure logical function le(a, b)
   real(dp), intent(in) :: a, b
   if (is_nan(b)) then
      le = .true.
   else if (is_nan(a)) then
      le = .false.
   else
      le = a <= b
   end if
end function le
end function argsort

pure function rank_data(x) result(r)
! average ranks 1..n (scipy.stats.rankdata method='average'); NaN stays NaN
real(dp), intent(in) :: x(:)
real(dp) :: r(size(x))
integer :: idx(size(x)), i, j, k, n
n = count(.not. is_nan(x))
idx = argsort(x)
r = nan()
i = 1
do while (i <= n)
   j = i
   do while (j < n)
      if (x(idx(j + 1)) /= x(idx(i))) exit
      j = j + 1
   end do
   do k = i, j
      r(idx(k)) = 0.5_dp*(i + j)
   end do
   i = j + 1
end do
end function rank_data

pure function a_rank(a) result(r)
! rank along axis 1 (across columns in each row), 0-based like np.argsort(np.argsort(a))
real(dp), intent(in) :: a(:, :)
integer :: r(size(a, 1), size(a, 2))
integer :: i, p(size(a, 2)), k
do i = 1, size(a, 1)
   p = argsort(a(i, :))
   do k = 1, size(a, 2)
      r(i, p(k)) = k - 1
   end do
end do
end function a_rank

pure function cross_sectional_rank(a, pct) result(r)
! pandas DataFrame.rank(axis=1, pct=pct): average ranks per row over non-NaN entries
real(dp), intent(in) :: a(:, :)
logical, intent(in), optional :: pct
real(dp) :: r(size(a, 1), size(a, 2))
integer :: i, n
logical :: p
p = .false.
if (present(pct)) p = pct
do i = 1, size(a, 1)
   r(i, :) = rank_data(a(i, :))
   n = count(.not. is_nan(a(i, :)))
   if (p .and. n > 0) r(i, :) = r(i, :)/n
end do
end function cross_sectional_rank

pure real(dp) function quantile(x, q) result(v)
! numpy.quantile with the default 'linear' method, for data without NaN
real(dp), intent(in) :: x(:), q
real(dp) :: s(size(x)), h
integer :: n, lo
n = size(x)
if (n == 0) then
   v = nan()
   return
end if
s = sort(x)
h = (n - 1)*q + 1.0_dp
lo = max(1, min(n, floor(h)))
if (lo >= n) then
   v = s(n)
else
   v = s(lo) + (h - lo)*(s(lo + 1) - s(lo))
end if
end function quantile

pure real(dp) function nanquantile(x, q)
real(dp), intent(in) :: x(:), q
nanquantile = quantile(pack(x, .not. is_nan(x)), q)
end function nanquantile

pure real(dp) function median(x)
real(dp), intent(in) :: x(:)
median = quantile(x, 0.5_dp)
end function median

pure real(dp) function nanmedian(x)
real(dp), intent(in) :: x(:)
nanmedian = nanquantile(x, 0.5_dp)
end function nanmedian

! ------------------------------------------------------------ matrices

pure function covar_to_corr(covar) result(c)
! correlation matrix from a covariance matrix (np_ops._covar_to_corr_array): rows and
! columns whose variance is not materially positive are NaN
real(dp), intent(in) :: covar(:, :)
real(dp) :: c(size(covar, 1), size(covar, 2))
real(dp) :: vols(size(covar, 1)), scale, tol
logical :: valid(size(covar, 1))
integer :: i, j, n
n = size(covar, 1)
scale = 0.0_dp
do j = 1, n
   do i = 1, n
      if (is_finite(covar(i, j))) scale = max(scale, abs(covar(i, j)))
   end do
end do
tol = 100.0_dp*epsilon(1.0_dp)*scale
valid = .false.
vols = nan()
do i = 1, n
   if (is_finite(covar(i, i))) then
      if (covar(i, i) > tol) then
         vols(i) = sqrt(covar(i, i))
         valid(i) = .true.
      end if
   end if
end do
c = nan()
do i = 1, n
   if (valid(i)) then
      do j = 1, n
         if (valid(j) .and. is_finite(covar(i, j))) c(i, j) = covar(i, j)/(vols(i)*vols(j))
      end do
      c(i, i) = 1.0_dp
   end if
end do
end function covar_to_corr

end module qis_np_ops
