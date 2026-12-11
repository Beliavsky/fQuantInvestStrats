! compares qis_df_agg with qis.utils.df_agg / df_groups / np_ops
program test_df_agg
use qis_kinds, only: dp, is_nan, nan
use qis_timeseries, only: tseries, read_csv
use qis_returns, only: to_returns
use qis_df_agg
use test_utils
implicit none
type(tseries) :: p, rr
real(dp), allocatable :: r(:, :), v(:), md(:), mad(:), rat(:), g(:, :), f(:, :), x(:, :)
character(len=40) :: key
character(len=300000) :: line
integer :: iu, ios, n, ax, kind, j
integer, parameter :: codes(5) = [1, 2, 3, 2, 1]
character(len=24), parameter :: names(10) = [character(len=24) :: 'df_nansum', 'df_nanmean', &
   'df_nanmedian', 'df_nansum_positive', 'df_nansum_negative', 'df_nanmean_positive', &
   'df_nanmean_negative', 'df_abssum', 'df_abssum_positive', 'df_abssum_negative']
p = read_csv('data/prices.csv')
rr = to_returns(p)
r = rr%x(1:400, :)
call agg_median_mad(r, md, mad, rat)
g = agg_df_by_groups(r, codes, 3, AGG_NANMEAN)
f = fill_df_with_group_avg(r, codes, 3)
open (newunit=iu, file='data/ref/df_agg.txt', status='old')
do
   read (iu, "(a)", iostat=ios) line
   if (ios /= 0) exit
   read (line, *) key, n
   if (allocated(v)) deallocate (v)
   allocate (v(n))
   read (line, *) key, n, v
   do ax = 0, 1
      do kind = 1, 10
         if (trim(key) == trim(names(kind))//'_'//achar(48 + ax)) &
            call check_close_arr(trim(key), df_agg(r, kind, ax), v, 1.0e-12_dp)
      end do
      if (trim(key) == 'clip_sum_'//achar(48 + ax)) call check_close_arr(trim(key), &
         df_nansum_clip(r, -0.01_dp, 0.01_dp, axis=ax), v, 1.0e-12_dp)
      if (trim(key) == 'clip_mean_'//achar(48 + ax)) call check_close_arr(trim(key), &
         df_nanmean_clip(r, -0.01_dp, 0.01_dp, .false., axis=ax), v, 1.0e-12_dp)
   end do
   select case (trim(key))
   case ('weighted_1')
      call check_close_arr(key, df_nanmean_weighted(r, [0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp, 0.5_dp]), v, 1.0e-12_dp)
   case ('median')
      call check_close_arr(key, md, v, 1.0e-12_dp)
   case ('mad')
      call check_close_arr(key, mad, v, 1.0e-12_dp)
   case ('ratio')
      call check_close_arr(key, rat, v, 1.0e-12_dp)
   case ('group_eq')
      call check_close_arr(key, g(:, 1), v, 1.0e-12_dp)
   case ('group_bond')
      call check_close_arr(key, g(:, 2), v, 1.0e-12_dp)
   case ('group_comm')
      call check_close_arr(key, g(:, 3), v, 1.0e-12_dp)
   case ('shift_3')
      call check_close_arr(key, np_shift(merge(r(:, 1), 0.0_dp, .not. is_nan(r(:, 1))), 3), v)
   case ('shift_-2')
      call check_close_arr(key, np_shift(merge(r(:, 1), 0.0_dp, .not. is_nan(r(:, 1))), -2, ROLL_ROLLOVER), v)
   case ('shift_4')
      call check_close_arr(key, np_shift(merge(r(:, 1), 0.0_dp, .not. is_nan(r(:, 1))), 4, ROLL_LAST_FILL), v)
   end select
   do j = 1, 5
      if (trim(key) == 'fill_'//trim(rr%names(j))) call check_close_arr(key, f(:, j), v, 1.0e-12_dp)
      if (trim(key) == 'rec_'//achar(47 + j)) then
         x = to_finite_reciprocal(r, 0.0_dp, a_min=0.001_dp, a_max=0.02_dp)
         call check_close_arr(key, x(:, j), v, 1.0e-12_dp)
      end if
      if (trim(key) == 'ratio_'//achar(47 + j)) then
         x = r
         x(1, :) = nan()
         x(2:, :) = r(1:399, :)
         x = to_finite_ratio(r, x)
         call check_close_arr(key, x(:, j), v, 1.0e-12_dp)
      end if
   end do
end do
close (iu)
call report('test_df_agg')
end program test_df_agg
