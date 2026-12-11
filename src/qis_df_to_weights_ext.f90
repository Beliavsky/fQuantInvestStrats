! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the freq / index options of df_to_equal_weight_allocation in
! qis/utils/df_to_weights.py (the core weights are qis_df_to_weights.df_to_equal_weight_allocation).
module qis_df_to_weights_ext
use qis_kinds, only: dp, qis_error
use qis_dates, only: date_range
use qis_timeseries, only: reindex_ffill
use qis_df_to_weights, only: df_to_equal_weight_allocation
implicit none
private
public :: df_to_equal_weight_allocation_dated

contains

subroutine df_to_equal_weight_allocation_dated(dates, df, out_dates, weights, freq, index)
! df_to_equal_weight_allocation with freq / index: equal weights over the assets observed on
! each date, then asfreq(freq, method='ffill') on pandas.date_range(dates(1), dates(n), freq),
! or (freq absent or '') reindexed onto index with forward fill; neither keeps the input dates
integer, intent(in) :: dates(:)
real(dp), intent(in) :: df(:, :)
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: weights(:, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: index(:)
real(dp), allocatable :: w(:, :)
logical :: use_freq
if (size(dates) /= size(df, 1)) call qis_error('dates must index the rows of df')
w = df_to_equal_weight_allocation(df)
use_freq = .false.
if (present(freq)) use_freq = len_trim(freq) > 0
if (use_freq .and. size(dates) > 0) then
   out_dates = date_range(dates(1), dates(size(dates)), trim(freq))
   weights = reindex_ffill(dates, w, out_dates)
else if (present(index) .and. .not. use_freq) then
   out_dates = index
   weights = reindex_ffill(dates, w, out_dates)
else
   out_dates = dates
   weights = w
end if
end subroutine df_to_equal_weight_allocation_dated

end module qis_df_to_weights_ext
