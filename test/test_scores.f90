! compares qis_df_to_scores with reference output of qis.utils.df_to_scores
! (python/ref_scores.py)
program test_scores
use qis_kinds, only: dp, nan
use qis_timeseries, only: tseries, read_csv
use qis_df_to_scores
use test_utils
implicit none
type(tseries) :: prices
real(dp), allocatable :: df(:, :), ref(:, :), sub(:, :), top(:, :)
integer, parameter :: cols3(3) = [1, 3, 5]

prices = read_csv('data/prices.csv')
call read_real('scores_df.txt', df)
call read_real('scores_cs.txt', ref)
call cmp_mat('cross-sectional score', df_to_cross_sectional_score(df), ref)
call read_real('scores_cs_clip.txt', ref)
call cmp_mat('cross-sectional score no lower clip', df_to_cross_sectional_score(df, &
   lower_clip=nan(), upper_clip=3.0_dp), ref)
call read_real('scores_series.txt', ref)
call check_close_arr('series score', df_to_cross_sectional_score(df(:, 1)), ref(:, 1))
call check_close_arr('series score sorted', df_to_cross_sectional_score(df(:, 1), &
   is_sorted=.true.), ref(:, 2))
call check_close_arr('series max score', df_to_max_score(df(:, 1)), ref(:, 3))
call read_real('scores_max.txt', ref)
call cmp_mat('max score', df_to_max_score(prices%x(1:300, :)), ref)
call read_real('scores_agg.txt', ref)
sub = df(1:40, cols3)
call check_close_arr('aggregate penalised', compute_aggregate_scores(sub), ref(:, 1))
call check_close_arr('aggregate 1/n', compute_aggregate_scores(sub, &
   normalize_to_unit_std=.false.), ref(:, 2))
call check_close_arr('aggregate mean', compute_aggregate_scores(sub, &
   penalise_nan_values=.false., upper_clip=2.0_dp), ref(:, 3))
call read_real('scores_top.txt', top)
call check_true('select top integrated scores', all(select_top_integrated_scores(df(:, [1, 2, 4]), &
   0.6_dp) .eqv. (top(:, 1) > 0.5_dp)))
call check_true('top scores non-empty', count(top(:, 1) > 0.5_dp) > 0)
call report('test_scores')

contains

subroutine cmp_mat(name, a, b)
character(len=*), intent(in) :: name
real(dp), intent(in) :: a(:, :), b(:, :)
if (size(a, 1) /= size(b, 1) .or. size(a, 2) /= size(b, 2)) then
   call check_true(name//' shape', .false.)
   return
end if
call check_close_arr(name, reshape(a, [size(a)]), reshape(b, [size(b)]))
end subroutine cmp_mat

subroutine read_real(name, a)
character(len=*), intent(in) :: name
real(dp), allocatable, intent(out) :: a(:, :)
integer :: iu, nr, nc, k
open (newunit=iu, file='data/ref/'//name, status='old', action='read')
read (iu, *) nr, nc
allocate (a(nr, nc))
do k = 1, nr
   read (iu, *) a(k, :)
end do
close (iu)
end subroutine read_real

end program test_scores
