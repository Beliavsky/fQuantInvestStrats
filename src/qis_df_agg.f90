! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the numeric aggregations of qis/utils/df_agg.py, qis/utils/df_groups.py and the
! finite-value helpers of qis/utils/np_ops.py (to_finite_np with clipping, to_finite_reciprocal,
! to_finite_ratio, np_shift). Axis follows numpy: axis=0 reduces over rows (one value per
! column), axis=1 reduces over columns (one value per row). Groups are integer codes 1..ngroups.
module qis_df_agg
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_np_ops, only: nanmean, nanmedian, nansum, nanmin, nanmax, last_nonnan_values
implicit none
private
public :: AGG_NANSUM, AGG_NANMEAN, AGG_NANMEDIAN, AGG_NANSUM_POSITIVE, AGG_NANSUM_NEGATIVE, &
   AGG_NANMEAN_POSITIVE, AGG_NANMEAN_NEGATIVE, AGG_ABSSUM, AGG_ABSSUM_POSITIVE, &
   AGG_ABSSUM_NEGATIVE, df_agg, df_nansum_clip, df_nanmean_clip, df_nanmean_weighted, &
   series_nansum_weighted, df_last_row, agg_median_mad, median_abs_deviation, &
   to_finite_clip, to_finite_reciprocal, to_finite_ratio, np_shift, ROLL_NAN, ROLL_ROLLOVER, &
   ROLL_LAST_FILL, agg_df_by_groups, set_group_loadings, fill_df_with_group_avg, &
   compute_df_desc_data

integer, parameter :: AGG_NANSUM = 1, AGG_NANMEAN = 2, AGG_NANMEDIAN = 3, &
   AGG_NANSUM_POSITIVE = 4, AGG_NANSUM_NEGATIVE = 5, AGG_NANMEAN_POSITIVE = 6, &
   AGG_NANMEAN_NEGATIVE = 7, AGG_ABSSUM = 8, AGG_ABSSUM_POSITIVE = 9, AGG_ABSSUM_NEGATIVE = 10
! RollFillType
integer, parameter :: ROLL_NAN = 1, ROLL_ROLLOVER = 2, ROLL_LAST_FILL = 3

contains

pure real(dp) function reduce1(v, kind) result(r)
! one aggregation of a vector, numpy semantics (nansum of nothing = 0, nanmean of nothing = NaN)
real(dp), intent(in) :: v(:)
integer, intent(in) :: kind
real(dp) :: f(size(v))
f = merge(v, nan(), is_finite(v))
select case (kind)
case (AGG_NANSUM)
   r = nansum(f)
case (AGG_NANMEAN)
   r = nanmean(f)
case (AGG_NANMEDIAN)
   r = nanmedian(f)
case (AGG_NANSUM_POSITIVE)
   r = nansum(merge(f, nan(), f > 0.0_dp))
case (AGG_NANSUM_NEGATIVE)
   r = nansum(merge(f, nan(), f < 0.0_dp))
case (AGG_NANMEAN_POSITIVE)
   r = nanmean(merge(f, nan(), f > 0.0_dp))
case (AGG_NANMEAN_NEGATIVE)
   r = nanmean(merge(f, nan(), f < 0.0_dp))
case (AGG_ABSSUM)
   r = nansum(abs(f))
case (AGG_ABSSUM_POSITIVE)
   r = nansum(abs(merge(f, nan(), f > 0.0_dp)))
case (AGG_ABSSUM_NEGATIVE)
   r = nansum(abs(merge(f, nan(), f < 0.0_dp)))
case default
   r = nan()
end select
end function reduce1

pure function df_agg(x, kind, axis) result(r)
! df_nansum, df_nanmean, df_nanmedian, df_nansum_positive / _negative, df_nanmean_positive /
! _negative, df_abssum, df_abssum_positive / _negative (selected by kind; default axis=1)
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: kind
integer, intent(in), optional :: axis
real(dp), allocatable :: r(:)
integer :: ax, i
ax = 1
if (present(axis)) ax = axis
if (ax == 0) then
   allocate (r(size(x, 2)))
   do i = 1, size(x, 2)
      r(i) = reduce1(x(:, i), kind)
   end do
else
   allocate (r(size(x, 1)))
   do i = 1, size(x, 1)
      r(i) = reduce1(x(i, :), kind)
   end do
end if
end function df_agg

pure function to_finite_clip(x, fill_value, a_min, a_max, is_min_max_clip_fill) result(y)
! np_ops.to_finite_np: non-finite to fill_value, then clip to [a_min, a_max] or (when
! is_min_max_clip_fill is false) set values outside the band to NaN
real(dp), intent(in) :: x(:, :)
real(dp), intent(in), optional :: fill_value, a_min, a_max
logical, intent(in), optional :: is_min_max_clip_fill
real(dp) :: y(size(x, 1), size(x, 2))
real(dp) :: f
logical :: clip
f = 0.0_dp
if (present(fill_value)) f = fill_value
clip = .true.
if (present(is_min_max_clip_fill)) clip = is_min_max_clip_fill
y = merge(x, f, is_finite(x))
if (clip) then
   if (present(a_min)) where (y < a_min) y = a_min
   if (present(a_max)) where (y > a_max) y = a_max
else
   if (present(a_max)) where (y > a_max) y = nan()
   if (present(a_min)) where (y < a_min) y = nan()
end if
end function to_finite_clip

pure function df_nansum_clip(x, a_min, a_max, is_min_max_clip_fill, axis) result(r)
! df_nansum_clip
real(dp), intent(in) :: x(:, :)
real(dp), intent(in), optional :: a_min, a_max
logical, intent(in), optional :: is_min_max_clip_fill
integer, intent(in), optional :: axis
real(dp), allocatable :: r(:)
r = df_agg(to_finite_clip(x, nan(), a_min, a_max, is_min_max_clip_fill), AGG_NANSUM, axis)
end function df_nansum_clip

pure function df_nanmean_clip(x, a_min, a_max, is_min_max_clip_fill, axis) result(r)
! df_nanmean_clip
real(dp), intent(in) :: x(:, :)
real(dp), intent(in), optional :: a_min, a_max
logical, intent(in), optional :: is_min_max_clip_fill
integer, intent(in), optional :: axis
real(dp), allocatable :: r(:)
r = df_agg(to_finite_clip(x, nan(), a_min, a_max, is_min_max_clip_fill), AGG_NANMEAN, axis)
end function df_nanmean_clip

pure function df_nanmean_weighted(x, weights, axis) result(r)
! df_nanmean_weighted: weighted mean over finite entries; weights align with the reduced axis
real(dp), intent(in) :: x(:, :), weights(:)
integer, intent(in), optional :: axis
real(dp), allocatable :: r(:)
real(dp) :: w(size(weights)), ws, num
integer :: ax, i
ax = 1
if (present(axis)) ax = axis
w = merge(weights, 0.0_dp, is_finite(weights))
if (ax == 1) then
   allocate (r(size(x, 1)))
   do i = 1, size(x, 1)
      ws = sum(w, mask=is_finite(x(i, :)))
      num = sum(x(i, :)*w, mask=is_finite(x(i, :)))
      r(i) = merge(num/ws, nan(), ws > 0.0_dp)
   end do
else
   allocate (r(size(x, 2)))
   do i = 1, size(x, 2)
      ws = sum(w, mask=is_finite(x(:, i)))
      num = sum(x(:, i)*w, mask=is_finite(x(:, i)))
      r(i) = merge(num/ws, nan(), ws > 0.0_dp)
   end do
end if
end function df_nanmean_weighted

pure real(dp) function series_nansum_weighted(x, weights)
! series_nansum_weighted
real(dp), intent(in) :: x(:), weights(:)
series_nansum_weighted = nansum(x*weights)
end function series_nansum_weighted

pure function df_last_row(x, axis, is_nonan) result(r)
! df_last_row: last (non-NaN) row for axis=0, last column for axis=1
real(dp), intent(in) :: x(:, :)
integer, intent(in), optional :: axis
logical, intent(in), optional :: is_nonan
real(dp), allocatable :: r(:)
integer :: ax
logical :: nn
ax = 0
if (present(axis)) ax = axis
nn = .true.
if (present(is_nonan)) nn = is_nonan
if (ax == 0) then
   if (nn) then
      r = last_nonnan_values(x)
   else
      r = x(size(x, 1), :)
   end if
else
   r = x(:, size(x, 2))
end if
end function df_last_row

pure real(dp) function median_abs_deviation(v, scale) result(mad)
! scipy.stats.median_abs_deviation(nan_policy='omit') divided by scale
real(dp), intent(in) :: v(:)
real(dp), intent(in), optional :: scale
real(dp) :: med, s
s = 1.0_dp
if (present(scale)) s = scale
med = nanmedian(v)
mad = nanmedian(abs(v - med))/s
end function median_abs_deviation

subroutine agg_median_mad(x, median, mad, ratio, is_zeros_to_nan, scale, axis)
! agg_median_mad: median, scaled MAD and MAD / median along an axis (default axis=1)
real(dp), intent(in) :: x(:, :)
real(dp), allocatable, intent(out) :: median(:), mad(:), ratio(:)
logical, intent(in), optional :: is_zeros_to_nan
real(dp), intent(in), optional :: scale
integer, intent(in), optional :: axis
real(dp) :: y(size(x, 1), size(x, 2)), s
integer :: ax, i, n
logical :: z
z = .true.
if (present(is_zeros_to_nan)) z = is_zeros_to_nan
s = 0.67449_dp
if (present(scale)) s = scale
ax = 1
if (present(axis)) ax = axis
y = x
if (z) where (abs(y) <= 1.0e-8_dp) y = nan()
if (ax == 1) then
   n = size(x, 1)
else
   n = size(x, 2)
end if
allocate (median(n), mad(n), ratio(n))
do i = 1, n
   if (ax == 1) then
      median(i) = nanmedian(y(i, :))
      mad(i) = median_abs_deviation(y(i, :), s)
   else
      median(i) = nanmedian(y(:, i))
      mad(i) = median_abs_deviation(y(:, i), s)
   end if
   ratio(i) = merge(mad(i)/median(i), nan(), is_finite(median(i)))
end do
end subroutine agg_median_mad

pure function to_finite_reciprocal(x, fill_value, is_gt_zero, a_min, a_max) result(r)
! to_finite_reciprocal: 1/x for x > 0 (when is_gt_zero), bounded and with non-finite filled
real(dp), intent(in) :: x(:, :)
real(dp), intent(in), optional :: fill_value, a_min, a_max
logical, intent(in), optional :: is_gt_zero
real(dp) :: r(size(x, 1), size(x, 2))
real(dp) :: y(size(x, 1), size(x, 2)), f
logical :: gt
f = 0.0_dp
if (present(fill_value)) f = fill_value
gt = .true.
if (present(is_gt_zero)) gt = is_gt_zero
if (present(a_min) .and. present(a_max)) then
   y = to_finite_clip(x, f, a_min=1.0_dp/a_max, a_max=1.0_dp/a_min)
else if (present(a_min)) then
   y = to_finite_clip(x, f, a_max=1.0_dp/a_min)
else if (present(a_max)) then
   y = to_finite_clip(x, f, a_min=1.0_dp/a_max)
else
   y = to_finite_clip(x, f)
end if
if (gt) then
   r = merge(1.0_dp/merge(y, 1.0_dp, y > 0.0_dp), nan(), y > 0.0_dp)
else
   r = 1.0_dp/y
end if
r = merge(r, f, is_finite(r))
end function to_finite_reciprocal

pure function to_finite_ratio(x, y, fill_value) result(r)
! to_finite_ratio: x / y where y is not close to zero
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), intent(in), optional :: fill_value
real(dp) :: r(size(x, 1), size(x, 2))
real(dp) :: xf(size(x, 1), size(x, 2)), yf(size(x, 1), size(x, 2)), f
f = nan()
if (present(fill_value)) f = fill_value
xf = merge(x, f, is_finite(x))
yf = merge(y, f, is_finite(y))
r = nan()
where (.not. (abs(yf) <= 1.0e-8_dp) .and. .not. is_nan(yf)) r = xf/yf
end function to_finite_ratio

pure function np_shift(a, shift, roll_fill_type) result(r)
! np_shift with NaN, rollover or last-value fill
real(dp), intent(in) :: a(:)
integer, intent(in) :: shift
integer, intent(in), optional :: roll_fill_type
real(dp) :: r(size(a))
integer :: n, ft
n = size(a)
ft = ROLL_NAN
if (present(roll_fill_type)) ft = roll_fill_type
if (shift > 0) then
   r(shift + 1:) = a(:n - shift)
   select case (ft)
   case (ROLL_NAN)
      r(:shift) = nan()
   case (ROLL_ROLLOVER)
      r(:shift) = a(n - shift + 1:)
   case (ROLL_LAST_FILL)
      r(:shift) = a(1)
   end select
else if (shift < 0) then
   r(:n + shift) = a(1 - shift:)
   select case (ft)
   case (ROLL_NAN)
      r(n + shift + 1:) = nan()
   case (ROLL_ROLLOVER)
      r(n + shift + 1:) = a(:-shift)
   case (ROLL_LAST_FILL)
      r(n + shift + 1:) = a(n)
   end select
else
   r = a
end if
end function np_shift

pure function agg_df_by_groups(x, group_codes, ngroups, kind) result(g)
! agg_df_by_groups (axis=1): aggregate the columns of each group per row; result (t, ngroups),
! a group with no column is NaN
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: group_codes(:), ngroups
integer, intent(in), optional :: kind
real(dp) :: g(size(x, 1), ngroups)
integer :: k, i, kd
kd = AGG_NANSUM
if (present(kind)) kd = kind
g = nan()
do k = 1, ngroups
   if (count(group_codes == k) == 0) cycle
   do i = 1, size(x, 1)
      g(i, k) = reduce1(pack(x(i, :), group_codes == k), kd)
   end do
end do
end function agg_df_by_groups

pure function set_group_loadings(group_codes, ngroups) result(l)
! set_group_loadings: one-hot (n_assets, ngroups) loading matrix
integer, intent(in) :: group_codes(:), ngroups
real(dp) :: l(size(group_codes), ngroups)
integer :: k
do k = 1, ngroups
   l(:, k) = merge(1.0_dp, 0.0_dp, group_codes == k)
end do
end function set_group_loadings

pure function fill_df_with_group_avg(x, group_codes, ngroups, kind) result(y)
! fill_df_with_group_avg: each column replaced by its group's cross-sectional aggregate
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: group_codes(:), ngroups
integer, intent(in), optional :: kind
real(dp) :: y(size(x, 1), size(x, 2))
real(dp) :: g(size(x, 1), ngroups)
integer :: j, kd
kd = AGG_NANMEAN
if (present(kind)) kd = kind
g = agg_df_by_groups(x, group_codes, ngroups, kd)
do j = 1, size(x, 2)
   y(:, j) = g(:, group_codes(j))
end do
end function fill_df_with_group_avg

pure function compute_df_desc_data(x) result(d)
! compute_df_desc_data with the default functions (avg, min, max, last) along axis 0:
! result (4, n_columns)
real(dp), intent(in) :: x(:, :)
real(dp) :: d(4, size(x, 2))
integer :: j
do j = 1, size(x, 2)
   d(1, j) = nanmean(x(:, j))
   d(2, j) = nanmin(x(:, j))
   d(3, j) = nanmax(x(:, j))
end do
d(4, :) = last_nonnan_values(x)
end function compute_df_desc_data

end module qis_df_agg
