! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/utils/df_to_weights.py: weights from score panels (row normalisations, equal
! weighting, long-short indicators) and the static rebalancing weight schedule.
! Panels are x(t, n): rows are dates, columns are assets; NaN marks a missing value.
module qis_df_to_weights
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: generate_rebalancing_indicators
use qis_group_exposures, only: unique_labels
implicit none
private
public :: align_weights_to_columns, generate_static_weights_schedule, &
   df_to_equal_weight_allocation, df_to_weight_allocation_sum1, df_to_long_only_allocation_sum1, &
   df_nans_to_one_zero, mult_df_columns_with_vector, mult_df_columns_with_vector_group, &
   df_to_top_bottom_n_indicators

interface df_to_weight_allocation_sum1
   module procedure df_to_weight_allocation_sum1_2d, df_to_weight_allocation_sum1_1d
end interface df_to_weight_allocation_sum1
interface df_to_long_only_allocation_sum1
   module procedure df_to_long_only_allocation_sum1_2d, df_to_long_only_allocation_sum1_1d
end interface df_to_long_only_allocation_sum1

real(dp), parameter :: cancellation_atol = 100.0_dp*epsilon(1.0_dp)

contains

function align_weights_to_columns(names, values, columns) result(w)
! align_weights_to_columns for a Dict/Series specification: weights by name onto columns,
! NaN where the specification does not name a column (a positional List/np.ndarray needs no
! alignment in Fortran)
character(len=*), intent(in) :: names(:), columns(:)
real(dp), intent(in) :: values(:)
real(dp) :: w(size(columns))
integer :: i, k
if (size(names) /= size(values)) call qis_error('names and values must have equal size')
w = nan()
do i = 1, size(names)
   k = findloc(columns, names(i), dim=1)
   if (k == 0) call qis_error('weights columns must be aligned with price columns: '//trim(names(i)))
   w(k) = values(i)
end do
end function align_weights_to_columns

subroutine generate_static_weights_schedule(dates, prices, weights, rebalancing_dates, &
   live_weights, rebalancing_freq, is_rescale_to_live_universe, is_preserve_total_exposure, &
   include_start_date, num_warmup_periods)
! generate_static_weights_schedule: a fixed allocation turned into a rebalancing weight frame
! over the instruments priced on each rebalancing date
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :), weights(:)
integer, allocatable, intent(out) :: rebalancing_dates(:)
real(dp), allocatable, intent(out) :: live_weights(:, :)
character(len=*), intent(in), optional :: rebalancing_freq
logical, intent(in), optional :: is_rescale_to_live_universe, is_preserve_total_exposure, &
   include_start_date
integer, intent(in), optional :: num_warmup_periods
real(dp) :: static_weights(size(weights)), target_exposure, live_sum
logical, allocatable :: flags(:)
logical :: rescale, preserve, start
integer, allocatable :: rows(:)
integer :: i, k
character(len=:), allocatable :: freq
if (size(weights) /= size(prices, 2)) &
   call qis_error('number of weights must be aligned with number of price columns')
freq = 'QE'
if (present(rebalancing_freq)) freq = rebalancing_freq
rescale = .true.
if (present(is_rescale_to_live_universe)) rescale = is_rescale_to_live_universe
preserve = .true.
if (present(is_preserve_total_exposure)) preserve = is_preserve_total_exposure
start = .true.
if (present(include_start_date)) start = include_start_date
static_weights = merge(0.0_dp, weights, is_nan(weights))
flags = generate_rebalancing_indicators(dates, freq, include_start_date=start, &
   num_warmup_periods=num_warmup_periods)
rows = pack([(i, i=1, size(dates))], flags)
rebalancing_dates = dates(rows)
allocate (live_weights(size(rows), size(weights)))
do k = 1, size(rows)
   live_weights(k, :) = merge(static_weights, 0.0_dp, .not. is_nan(prices(rows(k), :)))
end do
if (rescale) then
   if (preserve) then
      target_exposure = sum(static_weights)
   else
      target_exposure = 1.0_dp
   end if
   if (abs(target_exposure) <= 1.0e-8_dp) &
      call qis_error('weights sum to zero so there is no total exposure to preserve')
   do k = 1, size(rows)
      live_sum = sum(live_weights(k, :))
      if (abs(live_sum) <= 1.0e-8_dp) then
         if (any(.not. is_nan(prices(rows(k), :)))) &
            call qis_error('live weights cancel while instruments are priced')
         live_weights(k, :) = 0.0_dp*live_weights(k, :)
      else
         live_weights(k, :) = live_weights(k, :)*(target_exposure/live_sum)
      end if
   end do
end if
end subroutine generate_static_weights_schedule

function df_to_equal_weight_allocation(df) result(w)
! df_to_equal_weight_allocation: equal weights over the assets observed on each date
! (the freq / index resampling of the Python version is left to the caller)
real(dp), intent(in) :: df(:, :)
real(dp) :: w(size(df, 1), size(df, 2))
w = df_to_weight_allocation_sum1_2d(df_nans_to_one_zero(df))
end function df_to_equal_weight_allocation

function df_to_weight_allocation_sum1_2d(df) result(w)
! df_to_weight_allocation_sum1: each row divided by its nansum (signs kept); NaN -> 0
real(dp), intent(in) :: df(:, :)
real(dp) :: w(size(df, 1), size(df, 2))
integer :: i
do i = 1, size(df, 1)
   w(i, :) = df_to_weight_allocation_sum1_1d(df(i, :))
end do
end function df_to_weight_allocation_sum1_2d

function df_to_weight_allocation_sum1_1d(x) result(w)
! df_to_weight_allocation_sum1 for a Series
real(dp), intent(in) :: x(:)
real(dp) :: w(size(x))
real(dp) :: net_sum, gross_sum, norm
net_sum = sum(x, mask=.not. is_nan(x))
gross_sum = sum(abs(x), mask=.not. is_nan(x))
if (gross_sum > 0.0_dp .and. is_finite(net_sum) .and. is_finite(gross_sum)) then
   if (abs(net_sum/gross_sum) <= cancellation_atol) call qis_error( &
      'signed values have positive gross exposure but a net sum close to zero; '// &
      'sum-to-one normalization is undefined')
end if
norm = 1.0_dp
if (gross_sum > 0.0_dp) norm = net_sum
w = x/norm
where (is_nan(w)) w = 0.0_dp
end function df_to_weight_allocation_sum1_1d

function df_to_long_only_allocation_sum1_2d(df) result(w)
! df_to_long_only_allocation_sum1: negatives and NaN set to zero, rows normalised to one
real(dp), intent(in) :: df(:, :)
real(dp) :: w(size(df, 1), size(df, 2))
integer :: i
do i = 1, size(df, 1)
   w(i, :) = df_to_long_only_allocation_sum1_1d(df(i, :))
end do
end function df_to_long_only_allocation_sum1_2d

function df_to_long_only_allocation_sum1_1d(x) result(w)
! df_to_long_only_allocation_sum1 for a Series (a row without positives gives zeros)
real(dp), intent(in) :: x(:)
real(dp) :: w(size(x)), s
w = 0.0_dp
where (x > 0.0_dp) w = x
s = sum(w)
if (s /= 0.0_dp) then
   w = w/s
else
   w = 0.0_dp
end if
end function df_to_long_only_allocation_sum1_1d

pure function df_nans_to_one_zero(df) result(r)
! df_nans_to_one_zero: 1 where the value is finite, 0 otherwise
real(dp), intent(in) :: df(:, :)
real(dp) :: r(size(df, 1), size(df, 2))
r = merge(1.0_dp, 0.0_dp, is_finite(df))
end function df_nans_to_one_zero

function mult_df_columns_with_vector(df, vector, is_norm, nan_fill_zero) result(conv)
! mult_df_columns_with_vector: columns multiplied by vector; is_norm divides each row by its
! nansum (NaN where the sum is close to zero or the row is all NaN)
real(dp), intent(in) :: df(:, :), vector(:)
logical, intent(in), optional :: is_norm, nan_fill_zero
real(dp) :: conv(size(df, 1), size(df, 2))
real(dp) :: s
integer :: i, j
logical :: norm, fill
norm = .false.
if (present(is_norm)) norm = is_norm
fill = .false.
if (present(nan_fill_zero)) fill = nan_fill_zero
do j = 1, size(df, 2)
   conv(:, j) = df(:, j)*vector(j)
end do
if (norm) then
   do i = 1, size(df, 1)
      if (all(is_nan(conv(i, :)))) then
         conv(i, :) = nan()
         cycle
      end if
      s = sum(conv(i, :), mask=.not. is_nan(conv(i, :)))
      if (abs(s) <= 1.0e-8_dp) then
         conv(i, :) = nan()
      else
         conv(i, :) = conv(i, :)/s
      end if
   end do
end if
if (fill) where (is_nan(conv)) conv = 0.0_dp
end function mult_df_columns_with_vector

function mult_df_columns_with_vector_group(df, vector, group_data, is_norm, nan_fill_zero) &
   result(conv)
! mult_df_columns_with_vector_group (return_df=True): mult_df_columns_with_vector applied
! within each group of columns, results in the original column order
real(dp), intent(in) :: df(:, :), vector(:)
character(len=*), intent(in) :: group_data(:)
logical, intent(in), optional :: is_norm, nan_fill_zero
real(dp) :: conv(size(df, 1), size(df, 2))
character(len=len(group_data)), allocatable :: groups(:)
integer, allocatable :: cols(:)
integer :: g, j
groups = unique_labels(group_data)
conv = nan()
do g = 1, size(groups)
   cols = pack([(j, j=1, size(df, 2))], group_data == groups(g))
   conv(:, cols) = mult_df_columns_with_vector(df(:, cols), vector(cols), is_norm, nan_fill_zero)
end do
end function mult_df_columns_with_vector_group

function df_to_top_bottom_n_indicators(df, num_top_assets, is_top_and_bottom) result(r)
! df_to_top_bottom_n_indicators: +1 for the num_top_assets largest values in each row, -1 for
! the smallest (when is_top_and_bottom) and 0 between; NaN stays NaN
real(dp), intent(in) :: df(:, :)
integer, intent(in), optional :: num_top_assets
logical, intent(in), optional :: is_top_and_bottom
real(dp) :: r(size(df, 1), size(df, 2))
integer :: k, i, j, m, pos, idx(size(df, 2)), tmp
logical :: tb
k = 15
if (present(num_top_assets)) k = num_top_assets
tb = .true.
if (present(is_top_and_bottom)) tb = is_top_and_bottom
if (size(df, 2) < 2*k) call qis_error('number of columns must exceed 2*num_top_assets')
r = nan()
do i = 1, size(df, 1)
   ! stable sort of the non-NaN columns by descending value
   m = 0
   do j = 1, size(df, 2)
      if (is_nan(df(i, j))) cycle
      m = m + 1
      idx(m) = j
      pos = m
      do while (pos > 1)
         if (df(i, idx(pos - 1)) >= df(i, idx(pos))) exit
         tmp = idx(pos); idx(pos) = idx(pos - 1); idx(pos - 1) = tmp
         pos = pos - 1
      end do
   end do
   do pos = 1, m
      if (tb) then
         if (pos > m - k) then
            r(i, idx(pos)) = -1.0_dp
         else if (pos <= k) then
            r(i, idx(pos)) = 1.0_dp
         else
            r(i, idx(pos)) = 0.0_dp
         end if
      else
         r(i, idx(pos)) = merge(1.0_dp, 0.0_dp, pos <= k)
      end if
   end do
end do
end function df_to_top_bottom_n_indicators

end module qis_df_to_weights
