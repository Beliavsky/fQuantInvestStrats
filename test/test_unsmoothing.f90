! compares qis_ar_lag, qis_factor_lag, qis_joint_lag and qis_price_panel with the reference
! output of python/ref_unsmoothing.py
program test_unsmoothing
use qis_kinds, only: dp, nan, is_nan
use qis_timeseries, only: tseries, read_csv
use qis_ewm, only: MEAN_ADJ_EWMA, MEAN_ADJ_INSAMPLE, MEAN_ADJ_NONE
use qis_ar_lag
use qis_factor_lag
use qis_joint_lag
use qis_price_panel
use test_utils
implicit none
real(dp), parameter :: tol = 1.0e-9_dp
character(len=*), parameter :: f = 'data/ref/unsmooth_ref.txt'
type(tseries) :: rs, prices
real(dp), allocatable :: u(:, :), b(:, :), r2(:, :), y(:, :), fac(:), phi(:, :)
type(glm_unsmoothing_diagnostics), allocatable :: d(:)
integer :: nt, n, j

rs = read_csv('data/ref/unsmooth_returns.csv')
prices = read_csv('data/prices.csv')
nt = size(rs%x, 1); n = size(rs%x, 2)
allocate (u(nt, n), b(nt, n), r2(nt, n))

! ---------------------------------------------------------------- AR(q) engine
call adjust_returns_with_ar(rs%x, u, betas=b, r2=r2)
call cmp3('ar1_def')
call adjust_returns_with_ar(rs%x, u, ar_order=1, span=24, warmup_period=-1, &
   mean_adj_type=MEAN_ADJ_EWMA, apply_ewma_mean_smoother=.true., min_value_for_beta=nan(), &
   max_value_for_beta=0.9_dp, betas=b, r2=r2)
call cmp3('ar1_b')
call adjust_returns_with_ar(rs%x, u, ar_order=1, span=30, warmup_period=3, non_negative=.true., &
   betas=b, r2=r2)
call cmp3('ar1_nn')
call adjust_returns_with_ar(rs%x, u, ar_order=2, span=36, warmup_period=6, betas=b, r2=r2)
call cmp3('ar2_a')
call adjust_returns_with_ar(rs%x, u, ar_order=2, span=36, warmup_period=6, non_negative=.true., &
   non_negative_tol=0.05_dp, betas=b, r2=r2)
call cmp3('ar2_nn')
call adjust_returns_with_ar(rs%x, u, ar_order=3, span=48, min_value_for_beta=-0.5_dp, &
   warmup_period=-1, betas=b, r2=r2)
call cmp3('ar3_a')
call adjust_returns_with_ar(rs%x, u, ar_order=3, span=48, warmup_period=-1, non_negative=.true., &
   mean_adj_type=MEAN_ADJ_INSAMPLE, apply_ewma_mean_smoother=.true., betas=b, r2=r2)
call cmp3('ar3_nn')
call adjust_returns_with_ar(rs%x, u, ar_order=2, span=24, warmup_period=2, &
   mean_adj_type=MEAN_ADJ_INSAMPLE, max_value_for_beta=nan(), min_value_for_beta=nan(), &
   check_denominator=.false., betas=b, r2=r2)
call cmp3('ar2_ins')
block
   real(dp) :: us(5, n), bs(5, n), rss(5, n)
   call adjust_returns_with_ar(rs%x(1:5, :), us, betas=bs, r2=rss, &
      insufficient_data=INSUFFICIENT_DATA_PASSTHROUGH)
   call check_close_arr('ar_pass_u', flat(us), ref(f, 'ar_pass_u'), tol)
   call check_close_arr('ar_pass_b', flat(bs), ref(f, 'ar_pass_b'), tol)
   call check_close_arr('ar_pass_r2', flat(rss), ref(f, 'ar_pass_r2'), tol)
end block
call check_close('minobs_1_4_0', real(min_obs_for_ar_unsmoothing(1, 4, .false.), dp), ref1(f, 'minobs_1_4_0'))
call check_close('minobs_1_None_0', real(min_obs_for_ar_unsmoothing(1), dp), ref1(f, 'minobs_1_None_0'))
call check_close('minobs_3_None_0', real(min_obs_for_ar_unsmoothing(3), dp), ref1(f, 'minobs_3_None_0'))
call check_close('minobs_3_None_1', real(min_obs_for_ar_unsmoothing(3, non_negative=.true.), dp), &
   ref1(f, 'minobs_3_None_1'))
call check_close('minobs_2_5_0', real(min_obs_for_ar_unsmoothing(2, 5), dp), ref1(f, 'minobs_2_5_0'))

! ---------------------------------------------------------------- GLM
allocate (d(n))
do j = 2, 3
   block
      character(len=4) :: k
      real(dp), allocatable :: th(:, :), dg(:, :)
      integer :: c
      write (k, "('glm',i1)") j
      call unsmooth_returns_glm(rs%x, u, ar_order=j, diagnostics=d)
      call check_close_arr(k//'_u', flat(u), ref(f, k//'_u'), tol)
      allocate (th(j, n), dg(n, 3))
      do c = 1, n
         th(:, c) = d(c)%theta
         dg(c, :) = [d(c)%theta_sum, d(c)%vol_inflation_factor, merge(1.0_dp, 0.0_dp, d(c)%is_severe)]
      end do
      call check_close_arr(k//'_theta', flat(th), ref(f, k//'_theta'), tol)
      call check_close_arr(k//'_diag', flat(dg), ref(f, k//'_diag'), tol)
   end block
end do
call unsmooth_returns_glm(rs%x, u, theta=[0.3_dp, 0.2_dp])
call check_close_arr('glm_fixed_u', flat(u), ref(f, 'glm_fixed_u'), tol)

! ---------------------------------------------------------------- AR on prices
block
   type(tseries) :: navs, us, bs, rss
   character(len=2) :: fq(5) = ['ME', 'QE', 'ME', 'QE', 'ME']
   call compute_ar_unsmoothed_prices(prices, ['QE'], navs, us, bs, rss, ar_order=1, span=12, &
      warmup_period=2)
   call check_close_arr('arp_q_dates', real(navs%dates, dp), ref(f, 'arp_q_dates'))
   call check_close_arr('arp_q_nav', flat(navs%x), ref(f, 'arp_q_nav'), tol)
   call check_close_arr('arp_q_u', flat(us%x), ref(f, 'arp_q_u'), tol)
   call check_close_arr('arp_q_b', flat(bs%x), ref(f, 'arp_q_b'), tol)
   call check_close_arr('arp_q_r2', flat(rss%x), ref(f, 'arp_q_r2'), tol)
   call compute_ar_unsmoothed_prices(prices, fq, navs, us, bs, rss, ar_order=2, span=20, &
      warmup_period=3, is_log_returns=.false.)
   call check_close_arr('arp_m_dates', real(navs%dates, dp), ref(f, 'arp_m_dates'))
   call check_close_arr('arp_m_nav', flat(navs%x), ref(f, 'arp_m_nav'), tol)
   call check_close_arr('arp_m_u', flat(us%x), ref(f, 'arp_m_u'), tol)
   call check_close_arr('arp_m_b', flat(bs%x), ref(f, 'arp_m_b'), tol)
   call check_close_arr('arp_m_r2', flat(rss%x), ref(f, 'arp_m_r2'), tol)
end block

! ---------------------------------------------------------------- factor lag
fac = rs%x(:, 1)
y = rs%x(:, 2:)
deallocate (u, b, r2)
allocate (u(nt, n - 1), b(nt, n - 1), r2(nt, n - 1), phi(nt, n - 1))
call adjust_returns_with_factor_lag(y, fac, u, beta_d=b, r2=r2)
call cmp3('fl_def')
call adjust_returns_with_factor_lag(y, fac, u, factor_lag_order=2, mean_adj_type=MEAN_ADJ_NONE, &
   warmup_period=-1, max_value_for_beta=0.5_dp, min_value_for_beta=-0.2_dp, &
   sign_tie_to_contemporaneous=.false., apply_ewma_mean_smoother=.false., span=30, beta_d=b, r2=r2)
call cmp3('fl_b')
call adjust_returns_with_factor_lag(y, fac, u, factor_lag_order=2, span=30, warmup_period=8, &
   max_value_for_beta=0.1_dp, sign_tie_tol=0.0_dp, beta_d=b, r2=r2)
call cmp3('fl_c')

! ---------------------------------------------------------------- joint
call adjust_returns_with_joint_unsmoothing(y, fac, u, phi1=phi, beta1=b)
call cmpj('jl_def')
call adjust_returns_with_joint_unsmoothing(y, fac, u, span=24, mean_adj_type=MEAN_ADJ_EWMA, &
   apply_ewma_mean_smoother=.true., warmup_period=-1, min_ar_coeff=nan(), &
   max_factor_beta=nan(), phi1=phi, beta1=b)
call cmpj('jl_b')
call adjust_returns_with_joint_unsmoothing(y, fac, u, span=30, max_ar_coeff=0.3_dp, &
   min_factor_beta=0.1_dp, max_factor_beta=0.2_dp, warmup_period=2, phi1=phi, beta1=b)
call cmpj('jl_c')
call adjust_returns_with_joint_unsmoothing(y, fac, u, span=30, max_ar_coeff=0.2_dp, &
   min_ar_coeff=0.1_dp, min_factor_beta=-0.05_dp, max_factor_beta=0.05_dp, &
   mean_adj_type=MEAN_ADJ_EWMA, phi1=phi, beta1=b)
call cmpj('jl_d')

! ---------------------------------------------------------------- price panel
block
   real(dp), allocatable :: nav(:, :)
   type(price_panel_diagnostics) :: dg
   call compute_unsmoothed_price_panel(prices, ['ME'], UNSMOOTHING_METHOD_AR, ['ME'], [24], &
      is_log_returns=.true., nav=nav, warmup_period=[4], diagnostics=dg)
   call check_close_arr('pp_ar_nav', flat(nav), ref(f, 'pp_ar_nav'), tol)
   call cmpd('pp_ar', dg)
   call compute_unsmoothed_price_panel(prices, ['ME', 'ME', 'QE', 'ME', 'QE'], &
      UNSMOOTHING_METHOD_JOINT, ['ME', 'QE'], [24, 12], is_log_returns=.false., nav=nav, &
      factor_prices=prices%x(:, 1), mean_adj_type=MEAN_ADJ_EWMA, diagnostics=dg)
   call check_close_arr('pp_jl_nav', flat(nav), ref(f, 'pp_jl_nav'), tol)
   call cmpd('pp_jl', dg)
   call compute_unsmoothed_price_panel(prices, ['QE'], UNSMOOTHING_METHOD_AR, ['QE'], [12], &
      is_log_returns=.false., nav=nav, warmup_period=[2], ar_order=2, ar_non_negative=.true.)
   call check_close_arr('pp_ar2_nav', flat(nav), ref(f, 'pp_ar2_nav'), tol)
end block

call report('test_unsmoothing')

contains

subroutine cmp3(k)
character(len=*), intent(in) :: k
call check_close_arr(k//'_u', flat(u), ref(f, k//'_u'), tol)
call check_close_arr(k//'_b', flat(b), ref(f, k//'_b'), tol)
call check_close_arr(k//'_r2', flat(r2), ref(f, k//'_r2'), tol)
end subroutine cmp3

subroutine cmpj(k)
character(len=*), intent(in) :: k
call check_close_arr(k//'_u', flat(u), ref(f, k//'_u'), tol)
call check_close_arr(k//'_phi', flat(phi), ref(f, k//'_phi'), tol)
call check_close_arr(k//'_beta', flat(b), ref(f, k//'_beta'), tol)
end subroutine cmpj

subroutine cmpd(k, dg)
character(len=*), intent(in) :: k
type(price_panel_diagnostics), intent(in) :: dg
call check_close(k//'_n', real(size(dg%date), dp), ref1(f, k//'_n'))
if (size(dg%date) == 0) return
call check_close_arr(k//'_date', real(dg%date, dp), ref(f, k//'_date'))
call check_close_arr(k//'_ticker', real(dg%ticker, dp), ref(f, k//'_ticker'))
call check_close_arr(k//'_fitted_ar', dg%fitted_ar, ref(f, k//'_fitted_ar'), tol)
call check_close_arr(k//'_fitted_beta', dg%fitted_lagged_beta, ref(f, k//'_fitted_beta'), tol)
call check_close_arr(k//'_applied_ar', dg%applied_ar, ref(f, k//'_applied_ar'), tol)
call check_close_arr(k//'_applied_beta', dg%applied_lagged_beta, ref(f, k//'_applied_beta'), tol)
call check_close_arr(k//'_has', merge(1.0_dp, 0.0_dp, dg%has_adjusted_return), ref(f, k//'_has'))
end subroutine cmpd

function flat(a) result(v)
real(dp), intent(in) :: a(:, :)
real(dp), allocatable :: v(:)
v = reshape(a, [size(a)])
end function flat

real(dp) function ref1(file, k)
character(len=*), intent(in) :: file, k
real(dp), allocatable :: v(:)
v = ref(file, k)
ref1 = v(1)
end function ref1

function ref(file, k) result(v)
! values of the line 'k n v1 ... vn' of a reference file
character(len=*), intent(in) :: file, k
real(dp), allocatable :: v(:)
character(len=:), allocatable :: line
integer :: iu, ios, nv
open (newunit=iu, file=file, status='old', action='read')
do
   call read_long_line(iu, line, ios)
   if (ios /= 0) exit
   if (len(line) > len(k)) then
      if (line(1:len(k) + 1) == k//' ') then
         read (line(len(k) + 2:), *) nv
         allocate (v(nv))
         read (line(len(k) + 2:), *) nv, v
         close (iu)
         return
      end if
   end if
end do
close (iu)
print *, 'missing reference key ', k
allocate (v(0))
end function ref

subroutine read_long_line(iu, line, ios)
integer, intent(in) :: iu
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: ios
character(len=4096) :: buf
integer :: sz
line = ''
do
   read (iu, "(a)", advance='no', iostat=ios, size=sz) buf
   line = line//buf(1:sz)
   if (ios /= 0) exit
end do
if (is_iostat_eor(ios)) ios = 0
end subroutine read_long_line

end program test_unsmoothing
