! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/utils/df_to_scores.py: cross-sectional z-scores, max normalisation, aggregate
! scores and the top-quantile filter.
!
! A pandas Series is a 1-d array, a DataFrame x(t, n) is scored row by row (across columns).
! Python's lower_clip / upper_clip = None (no clipping) is passed here as NaN, which pandas'
! clip also treats as "no bound". Sorting of the pandas output (is_sorted, the descending sort
! of compute_aggregate_scores) is a presentation step: the values are returned in input order
! and sort_descending_index gives the permutation pandas would apply.
module qis_df_to_scores
use qis_kinds, only: dp, nan, is_nan, pos_inf, neg_inf
use qis_np_ops, only: nanmean, nanstd, nanmax, nanquantile, argsort
implicit none
private
public :: df_to_cross_sectional_score, df_to_max_score, compute_aggregate_scores, &
   select_top_integrated_scores, sort_descending_index, clip_values

interface df_to_cross_sectional_score
   module procedure cs_score_1d, cs_score_2d
end interface df_to_cross_sectional_score
interface df_to_max_score
   module procedure max_score_1d, max_score_2d
end interface df_to_max_score

contains

elemental real(dp) function clip_values(x, lower_clip, upper_clip) result(y)
! pandas clip(lower, upper): NaN stays NaN, a NaN bound is no bound
real(dp), intent(in) :: x, lower_clip, upper_clip
y = x
if (is_nan(x)) return
if (.not. is_nan(lower_clip)) y = max(y, lower_clip)
if (.not. is_nan(upper_clip)) y = min(y, upper_clip)
end function clip_values

pure function standardize(x) result(z)
! (x - nanmean(x)) / nanstd(x) with numpy's IEEE results for a zero std (NaN or +-inf)
real(dp), intent(in) :: x(:)
real(dp) :: z(size(x))
real(dp) :: m, s, d
integer :: i
m = nanmean(x)
s = nanstd(x)
do i = 1, size(x)
   d = x(i) - m
   if (is_nan(d) .or. is_nan(s)) then
      z(i) = nan()
   else if (s == 0.0_dp) then
      if (d == 0.0_dp) then
         z(i) = nan()
      else if (d > 0.0_dp) then
         z(i) = pos_inf()
      else
         z(i) = neg_inf()
      end if
   else
      z(i) = d/s
   end if
end do
end function standardize

function cs_score_1d(df, lower_clip, upper_clip, is_sorted) result(score)
! df_to_cross_sectional_score for a Series: clip, then z-score with nanmean / nanstd (ddof=0);
! is_sorted returns the scores in descending order (NaN last)
real(dp), intent(in) :: df(:)
real(dp), intent(in), optional :: lower_clip, upper_clip
logical, intent(in), optional :: is_sorted
real(dp) :: score(size(df))
real(dp) :: lo, hi
lo = -5.0_dp; hi = 5.0_dp
if (present(lower_clip)) lo = lower_clip
if (present(upper_clip)) hi = upper_clip
score = standardize(clip_values(df, lo, hi))
if (present(is_sorted)) then
   if (is_sorted) score = score(sort_descending_index(score))
end if
end function cs_score_1d

function cs_score_2d(df, lower_clip, upper_clip) result(score)
! df_to_cross_sectional_score for a DataFrame: clip, then z-score of each row (axis=1)
real(dp), intent(in) :: df(:, :)
real(dp), intent(in), optional :: lower_clip, upper_clip
real(dp) :: score(size(df, 1), size(df, 2))
real(dp) :: lo, hi
integer :: i
lo = -5.0_dp; hi = 5.0_dp
if (present(lower_clip)) lo = lower_clip
if (present(upper_clip)) hi = upper_clip
do i = 1, size(df, 1)
   score(i, :) = standardize(clip_values(df(i, :), lo, hi))
end do
end function cs_score_2d

pure function max_score_1d(df) result(score)
! df_to_max_score for a Series: divide by the nanmax of the series
real(dp), intent(in) :: df(:)
real(dp) :: score(size(df))
score = df/nanmax(df)
end function max_score_1d

pure function max_score_2d(df) result(score)
! df_to_max_score for a DataFrame: divide each row by its nanmax
real(dp), intent(in) :: df(:, :)
real(dp) :: score(size(df, 1), size(df, 2))
integer :: i
do i = 1, size(df, 1)
   score(i, :) = df(i, :)/nanmax(df(i, :))
end do
end function max_score_2d

function compute_aggregate_scores(scores, lower_clip, upper_clip, normalize_to_unit_std, &
   penalise_nan_values) result(joint_avg)
! compute_aggregate_scores: scores(entities, n_scores) aligned on the union index (missing =
! NaN). With penalise_nan_values the clipped scores are nan-summed and scaled by 1/sqrt(n)
! (normalize_to_unit_std) or 1/n; otherwise nan-averaged. Returned in input order: apply
! sort_descending_index for the order of the pandas output
real(dp), intent(in) :: scores(:, :)
real(dp), intent(in), optional :: lower_clip, upper_clip
logical, intent(in), optional :: normalize_to_unit_std, penalise_nan_values
real(dp) :: joint_avg(size(scores, 1))
real(dp) :: joint(size(scores, 1), size(scores, 2)), lo, hi, norm
logical :: unit_std, penalise
integer :: i, n
lo = -5.0_dp; hi = 5.0_dp
if (present(lower_clip)) lo = lower_clip
if (present(upper_clip)) hi = upper_clip
unit_std = .true.; penalise = .true.
if (present(normalize_to_unit_std)) unit_std = normalize_to_unit_std
if (present(penalise_nan_values)) penalise = penalise_nan_values
joint = clip_values(scores, lo, hi)
n = size(scores, 2)
if (penalise) then
   if (unit_std) then
      norm = 1.0_dp/sqrt(real(n, dp))
   else
      norm = 1.0_dp/real(n, dp)
   end if
   do i = 1, size(joint, 1)
      joint_avg(i) = norm*sum(joint(i, :), mask=.not. is_nan(joint(i, :)))
   end do
else
   do i = 1, size(joint, 1)
      joint_avg(i) = nanmean(joint(i, :))
   end do
end if
end function compute_aggregate_scores

function select_top_integrated_scores(scores, top_quantile) result(joint)
! select_top_integrated_scores: mask of the rows whose score exceeds the column's
! np.nanquantile(top_quantile) in every column (scores.loc[joint, :] in Python)
real(dp), intent(in) :: scores(:, :)
real(dp), intent(in), optional :: top_quantile
logical :: joint(size(scores, 1))
real(dp) :: tq, qv
integer :: i, j
tq = 0.75_dp
if (present(top_quantile)) tq = top_quantile
joint = .true.
do j = 1, size(scores, 2)
   qv = nanquantile(scores(:, j), tq)
   do i = 1, size(scores, 1)
      ! np.greater is False when either side is NaN (tested first: no signalling compare)
      if (is_nan(scores(i, j)) .or. is_nan(qv)) then
         joint(i) = .false.
      else if (.not. scores(i, j) > qv) then
         joint(i) = .false.
      end if
   end do
end do
end function select_top_integrated_scores

pure function sort_descending_index(x) result(idx)
! permutation of pandas sort_values(ascending=False): largest first, NaN last (stable)
real(dp), intent(in) :: x(:)
integer :: idx(size(x))
idx = argsort(-x)
end function sort_descending_index

end module qis_df_to_scores
