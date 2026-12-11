! compares the qis_regime_* modules, qis_cond_regression and qis_df_cut with reference output
! of qis.regimes, estimate_cond_regression, estimate_classification_scatter and
! qis.utils.df_cut (python/ref_regimes_pkg.py). Bootstrap kernels are fed numpy's indices.
program test_regimes_pkg
use qis_kinds, only: dp, nan, is_nan
use qis_timeseries, only: tseries, read_csv
use qis_regime_partition
use qis_regime_nulls
use qis_regime_covariance
use qis_regime_betas
use qis_regime_premium
use qis_regime_ewma
use qis_cond_regression
use qis_df_cut
use test_utils
implicit none
type(tseries) :: prices
real(dp), allocatable :: rets(:, :), comp(:, :), ref(:, :), v(:), w(:), m1(:), s1(:), m2(:), &
   s2(:), cov(:, :), b(:, :), iv(:), xp(:), yp(:), df(:, :)
integer, allocatable :: iref(:, :), c3(:), c4(:), c5(:), cc3(:), codes(:), idx(:, :)
character(len=64), allocatable :: lref(:), labs(:), alllabs(:)
character(len=REGIME_ID_LEN), allocatable :: ids(:)
real(dp), parameter :: Q3(4) = [0.0_dp, 0.16_dp, 0.84_dp, 1.0_dp]
real(dp), parameter :: Q4(5) = [0.0_dp, 0.1_dp, 0.5_dp, 0.9_dp, 1.0_dp]
real(dp), parameter :: QA(4) = [0.0_dp, 0.2_dp, 0.7_dp, 1.0_dp]
real(dp), parameter :: Q5(6) = [0.0_dp, 0.2_dp, 0.4_dp, 0.6_dp, 0.8_dp, 1.0_dp]
real(dp), parameter :: abins(4) = [-1.0_dp, 0.0_dp, 1.0_dp, 2.0_dp]
type(overlay_blend_frontier_t) :: fr
type(regime_moments_t) :: mom
type(regime_betas_t) :: bt
type(regime_betas_boot_t) :: bb
type(regime_premium_table_t) :: pt
type(regime_premium_boot_t) :: pb
type(cond_regression_t) :: cr
real(dp) :: a(12), se, lo, hi
integer :: k, af_i, iq, inu, n
real(dp) :: afs(2) = [4.0_dp, 12.0_dp]
character(len=3), parameter :: assets(4) = ['TLT', 'GLD', 'HYG', 'EEM']

prices = read_csv('data/prices.csv')
call read_real('returns.txt', rets)
call read_real('returns_complete.txt', comp)

! ---- partition
call read_real('probs.txt', ref)
v = [get_regime_probabilities(), get_regime_probabilities(Q4), get_regime_probabilities(QA), &
   get_regime_probabilities(Q5)]
call check_close_arr('regime probabilities', v, ref(:, 1), 0.0_dp)
call read_labels('ids.txt', lref)
ids = [get_regime_ids(), get_regime_ids(Q4)]
call check_true('regime ids', all(ids == lref))
call read_int('codes.txt', iref)
c3 = create_sampled_returns_with_regime_id(rets, 1)
c4 = create_sampled_returns_with_regime_id(rets, 1, Q4)
c5 = create_sampled_returns_with_regime_id(rets, 1, Q5)
call check_true('regime codes q3', all(c3 == iref(:, 1)))
call check_true('regime codes q4', all(c4 == iref(:, 2)))
call check_true('regime codes q5', all(c5 == iref(:, 3)))

! ---- nulls
call read_real('loadings.txt', ref)
v = [real(dp) ::]
do af_i = 1, 2
   do iq = 1, 3
      do inu = 1, 3
         select case (inu)
         case (1)
            w = loadings_case(afs(af_i), iq)
         case (2)
            w = loadings_case(afs(af_i), iq, 5.0_dp)
         case (3)
            w = loadings_case(afs(af_i), iq, 26.0_dp)
         end select
         v = [v, w]
      end do
   end do
end do
call check_close_arr('null loadings', v, ref(:, 1))
call read_real('kappa.txt', ref)
v = [real(dp) ::]
do af_i = 1, 2
   do iq = 1, 3
      a(1:3) = [0.16_dp, 0.1_dp, 0.3_dp]
      a(1) = a(iq)
      v = [v, compute_regime_kappa(afs(af_i), a(1)), compute_regime_kappa(afs(af_i), a(1), 8.0_dp)]
   end do
end do
call check_close_arr('kappa', v, ref(:, 1))
call read_real('calibrate.txt', ref)
v = [calibrate_student_t_nu(0.1_dp), calibrate_student_t_nu(0.5_dp), &
   calibrate_student_t_nu(2.0_dp), calibrate_student_t_nu(10.0_dp), &
   calibrate_student_t_nu(2.0_dp, min_nu=6.0_dp)]
call check_close_arr('calibrate nu', v, ref(:, 1), 1.0e-14_dp)
call check_true('calibrate nu None', is_nan(calibrate_student_t_nu(-0.3_dp)))
call read_real('contrib.txt', ref)
v = [compute_null_regime_contributions(0.6_dp, 0.4_dp, 4.0_dp), &
   compute_null_regime_contributions(0.3_dp, -0.5_dp, 12.0_dp, q=Q4, nu=7.0_dp), &
   compute_null_regime_contributions(0.8_dp, 0.9_dp, 12.0_dp, q=QA)]
call check_close_arr('null contributions', v, ref(:, 1))
call read_real('cp.txt', ref)
v = [compute_convexity_premium(-0.2_dp, 0.5_dp, 0.3_dp, 4.0_dp), &
   compute_convexity_premium(0.1_dp, 0.4_dp, -0.6_dp, 12.0_dp, tail_prob=0.1_dp, nu=6.0_dp)]
call check_close_arr('convexity premium', v, ref(:, 1))
call read_real('bear_sharpe.txt', ref)
v = [compute_portfolio_bear_sharpe([1.0_dp, 0.3_dp, 0.2_dp], [0.15_dp, 0.1_dp, 0.2_dp], &
   [0.5_dp, 0.2_dp, -0.1_dp], [1.0_dp, -0.3_dp, 0.1_dp], [0.02_dp, 0.15_dp, 0.05_dp], &
   0.14_dp, 4.0_dp), &
   compute_portfolio_bear_sharpe([1.0_dp, 0.3_dp, 0.2_dp], [0.15_dp, 0.1_dp, 0.2_dp], &
   [0.5_dp, 0.2_dp, -0.1_dp], [1.0_dp, -0.3_dp, 0.1_dp], [0.02_dp, 0.15_dp, 0.05_dp], &
   0.14_dp, 12.0_dp, tail_prob=0.1_dp)]
call check_close_arr('portfolio bear sharpe', v, ref(:, 1))
call read_real('frontier.txt', ref)
fr = compute_overlay_blend_frontier(0.5_dp, 0.15_dp, 0.1_dp, 0.2_dp, -0.4_dp, 4.0_dp, &
   premium_a=0.2_dp)
n = size(fr%sharpe)
call check_true('frontier size', n == 21)
call cmp_mat('frontier default', reshape([fr%portfolio_vol, fr%sharpe, fr%benchmark_corr, &
   fr%bear_sharpe], [n, 4]), ref(1:21, :))
fr = compute_overlay_blend_frontier(0.5_dp, 0.15_dp, 0.1_dp, 0.2_dp, 0.3_dp, 12.0_dp, &
   overlay_weights=[0.0_dp, 0.1_dp, 0.5_dp, 0.9_dp], tail_prob=0.1_dp)
call cmp_mat('frontier weights', reshape([fr%portfolio_vol, fr%sharpe, fr%benchmark_corr, &
   fr%bear_sharpe], [4, 4]), ref(22:25, :))

! ---- covariance
call read_real('gauss_moments.txt', ref)
call compute_gaussian_regime_moments(0.04_dp, m1, s1)
call compute_gaussian_regime_moments(0.05_dp, m2, s2, benchmark_mean=0.006_dp, q=Q4)
call check_close_arr('gaussian regime moments', [m1, s1, m2, s2], ref(:, 1))
call read_real('sample_moments.txt', ref)
mom = compute_sample_regime_moments(rets, c3, 3, 1)
call cmp_mat('sample regime moments', reshape([mom%probability, mom%mean, mom%second_moment], &
   [3, 3]), ref)
cc3 = create_sampled_returns_with_regime_id(comp, 1)
call read_real('covar_from_sample.txt', ref)
cov = compute_regime_mixture_covar_from_sample(comp, cc3, 3, 1, 12.0_dp)
call cmp_mat('mixture covar from sample', cov, ref)
call read_real('frozen.txt', ref)
b = ref(:, 1:3)
iv = ref(:, 4)
call read_real('covar_frozen.txt', ref)
cov = compute_regime_mixture_covar_from_sample(comp, cc3, 3, 1, 12.0_dp, betas=b, idio_vol=iv)
call cmp_mat('mixture covar frozen betas', cov, ref)
call read_real('covar_direct.txt', ref)
b = reshape([1.0_dp, 0.5_dp, -0.3_dp, 1.0_dp, 0.2_dp, 0.1_dp, 1.0_dp, -0.1_dp, 0.4_dp], [3, 3])
cov = compute_regime_mixture_covar(b, [0.0_dp, 0.001_dp, 0.002_dp], m1, s1, 12.0_dp)
call cmp_mat('mixture covar default probs', cov, ref(1:3, :))
cov = compute_regime_mixture_covar(b, [0.0_dp, 0.001_dp, 0.002_dp], m1, s1, 4.0_dp, &
   regime_probs=[0.2_dp, 0.5_dp, 0.3_dp])
call cmp_mat('mixture covar given probs', cov, ref(4:6, :))

! ---- betas
call read_real('betas3.txt', ref)
bt = compute_regime_betas(rets, c3, 3, 1, 12.0_dp)
call cmp_betas('regime betas q3', bt, ref, 3)
call read_real('betas4.txt', ref)
bt = compute_regime_betas(rets, c4, 4, 1, 4.0_dp, min_periods=10)
call cmp_betas('regime betas q4', bt, ref, 4)
call read_int('betas_boot_idx.txt', idx)
call read_real('betas_boot.txt', ref)
bb = compute_regime_betas_bootstrap(comp, 1, 12.0_dp, block_size=12, &
   bootstrapped_indices=idx + 1)
call cmp_mat('bootstrap betas', bb%beta, ref(:, [1, 3, 5]))
call cmp_mat('bootstrap betas se', bb%beta_se, ref(:, [2, 4, 6]))
bb = compute_regime_betas_bootstrap(comp, 1, 12.0_dp, n_boot=30)
call check_true('bootstrap betas internal draws finite', all(bb%beta_se > 0.0_dp))

! ---- premium
call read_real('premium1.txt', ref)
pt = compute_regime_premium_table(rets, c3, 1, 12.0_dp)
call cmp_mat('premium table', premium_mat(pt), ref)
call read_real('premium2.txt', ref)
pt = compute_regime_premium_table(rets, c3, 1, 12.0_dp, nu=8.0_dp)
call cmp_mat('premium table t', premium_mat(pt), ref)
call read_real('premium3.txt', ref)
pt = compute_regime_premium_table(rets, c4, 1, 4.0_dp, q=Q4)
call cmp_mat('premium table q4', premium_mat(pt), ref)
call read_real('premium_boot.txt', ref)
pb = compute_regime_premium_bootstrap(rets, 1, 12.0_dp, block_size=8, n_boot=200, &
   get_indices=indices1)
call cmp_mat('premium bootstrap', reshape([pb%premium_se, pb%premium_ci_low, &
   pb%premium_ci_high], [4, 3]), ref)
call read_real('premium_boot2.txt', ref)
pb = compute_regime_premium_bootstrap(rets, 1, 12.0_dp, q=Q4, block_size=6, n_boot=100, &
   seed=3, ci=0.9_dp, get_indices=indices2)
call cmp_mat('premium bootstrap q4', reshape([pb%premium_se, pb%premium_ci_low, &
   pb%premium_ci_high], [4, 3]), ref)
call read_real('premium_boot.txt', ref)
call read_int('premium_boot1_idx_TLT.txt', idx)
call compute_regime_premium_bootstrap_pair(rets(2:, 2), rets(2:, 1), 12.0_dp, idx + 1, &
   premium_se=se, premium_ci_low=lo, premium_ci_high=hi)
call check_close_arr('premium bootstrap pair', [se, lo, hi], ref(1, :))
pb = compute_regime_premium_bootstrap(rets, 1, 12.0_dp, n_boot=50)
call check_true('premium bootstrap internal draws', all(pb%premium_se > 0.0_dp) .and. &
   all(pb%premium_ci_low < pb%premium_ci_high))

! ---- regime-time EWMA
call cmp_ewm('span 40', c3, 3, 40.0_dp, '40')
call cmp_ewm('span 10', c3, 3, 10.0_dp, '10')
call cmp_ewm('q4 span 20', c4, 4, 20.0_dp, 'q4')

! ---- conditional regression
call read_real('cond_reg1.txt', ref)
cr = estimate_cond_regression(prices, 'SPY')
call cmp_mat('cond regression QE', cond_mat(cr), ref)
call read_real('cond_reg2.txt', ref)
cr = estimate_cond_regression(prices, 'SPY', freq='ME', drop_benchmark=.false., &
   is_add_alpha=.true.)
call cmp_mat('cond regression ME alpha', cond_mat(cr), ref)
call read_real('cond_reg3.txt', ref)
cr = estimate_cond_regression(prices, 'SPY', freq='ME', q_int=4, min_period=110)
call cmp_mat('cond regression ME q4 min_period', cond_mat(cr), ref)

! ---- df_cut
a = [-2.0_dp, -1.0_dp, -0.5_dp, 0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.5_dp, nan(), &
   -1.0001_dp, 3.0_dp]
call read_int('cut_codes.txt', iref)
call read_labels('cut_labels.txt', lref)
allocate (alllabs(0))
call x_bins_cut(a, abins, codes, labs)
call check_true('x_bins_cut default', all(codes == iref(:, 1)))
alllabs = [character(len=len(alllabs)) :: alllabs, labs]
call x_bins_cut(a, abins, codes, labs, lower_infinite=.false.)
call check_true('x_bins_cut lower finite', all(codes == iref(:, 2)))
alllabs = [character(len=len(alllabs)) :: alllabs, labs]
call x_bins_cut(a, abins, codes, labs, upper_infinite=.false.)
call check_true('x_bins_cut upper finite', all(codes == iref(:, 3)))
alllabs = [character(len=len(alllabs)) :: alllabs, labs]
call x_bins_cut(a, abins, codes, labs, right=.false.)
call check_true('x_bins_cut right=False', all(codes == iref(:, 4)))
alllabs = [character(len=len(alllabs)) :: alllabs, labs]
call x_bins_cut(a, abins, codes, labs, include_lowest=.true., upper_infinite=.false.)
call check_true('x_bins_cut include_lowest', all(codes == iref(:, 5)))
alllabs = [character(len=len(alllabs)) :: alllabs, labs]
call x_bins_cut(a, abins, codes, labs, is_value_labels=.false., value_label='r', &
   bucket_prefix='p_')
call check_true('x_bins_cut index labels', all(codes == iref(:, 6)))
alllabs = [character(len=len(alllabs)) :: alllabs, labs]
call x_bins_cut(a, abins, codes, labs, xvar_decimals=1, lower_infinite=.false., &
   upper_infinite=.true., right=.false.)
call check_true('x_bins_cut 1 decimal', all(codes == iref(:, 7)))
alllabs = [character(len=len(alllabs)) :: alllabs, labs]
call check_true('x_bins_cut labels', size(alllabs) == size(lref))
if (size(alllabs) == size(lref)) then
   call check_true('x_bins_cut labels', all(alllabs == lref))
   do k = 1, size(lref)
      if (alllabs(k) /= lref(k)) print *, 'label ', k, ' got ', trim(alllabs(k)), &
         ' expected ', trim(lref(k))
   end do
end if
call x_bins_cut(a, abins, codes, lower_infinite=.false., upper_infinite=.false.)
call check_true('pd.cut pass-through', all(codes == iref(:, 8)))
call x_bins_cut(a, abins, codes, lower_infinite=.false., upper_infinite=.false., &
   include_lowest=.true.)
call check_true('pd.cut include_lowest', all(codes == iref(:, 9)))
call x_bins_cut(a, abins, codes, lower_infinite=.false., upper_infinite=.false., right=.false.)
call check_true('pd.cut right=False', all(codes == iref(:, 10)))

! quantile classification and classification scatter on 100 * (SPY, HYG) of the complete panel
df = 100.0_dp*comp(:, [1, 4])
do k = 1, 3
   select case (k)
   case (1)
      call add_quantile_classification(df(:, 1), codes, labs)
   case (2)
      call add_quantile_classification(df(:, 1), codes, labs, num_buckets=4)
   case (3)
      call add_quantile_classification(df(:, 1), codes, labs, &
         num_buckets_probs=[0.25_dp, 0.5_dp, 0.9_dp])
   end select
   call read_int('quantile_class'//char(48 + k)//'.txt', iref)
   call check_true('quantile classification '//char(48 + k), all(codes == iref(:, 1)))
   call read_labels('quantile_class'//char(48 + k)//'_labels.txt', lref)
   call check_true('quantile classification labels '//char(48 + k), all(labs == lref))
end do
call read_real('class_scatter1.txt', ref)
call estimate_classification_scatter(df(:, 1), df(:, 2), xp, yp)
call cmp_mat('classification scatter', reshape([xp, yp], [size(xp), 2]), ref)
call read_real('class_scatter2.txt', ref)
call estimate_classification_scatter(df(:, 1), df(:, 2), xp, yp, num_buckets=4)
call cmp_mat('classification scatter q4', reshape([xp, yp], [size(xp), 2]), ref)

call report('test_regimes_pkg')

contains

function loadings_case(af, iq, nu) result(l)
real(dp), intent(in) :: af
integer, intent(in) :: iq
real(dp), intent(in), optional :: nu
real(dp), allocatable :: l(:)
select case (iq)
case (1)
   l = compute_regime_null_loadings(af, nu=nu)
case (2)
   l = compute_regime_null_loadings(af, Q4, nu)
case default
   l = compute_regime_null_loadings(af, QA, nu)
end select
end function loadings_case

function indices1(asset, n) result(ix)
integer, intent(in) :: asset, n
integer, allocatable :: ix(:, :)
call read_int('premium_boot1_idx_'//assets(asset - 1)//'.txt', ix)
if (size(ix, 1) /= n) stop 'indices1: size mismatch'
ix = ix + 1
end function indices1

function indices2(asset, n) result(ix)
integer, intent(in) :: asset, n
integer, allocatable :: ix(:, :)
call read_int('premium_boot2_idx_'//assets(asset - 1)//'.txt', ix)
if (size(ix, 1) /= n) stop 'indices2: size mismatch'
ix = ix + 1
end function indices2

function premium_mat(t) result(mt)
type(regime_premium_table_t), intent(in) :: t
real(dp), allocatable :: mt(:, :)
integer :: nr, nc
nr = size(t%regime_sharpe, 2)
nc = 3 + nr + 4
if (t%has_t) nc = nc + 2
allocate (mt(size(t%sharpe), nc))
mt(:, 1) = t%sharpe
mt(:, 2) = t%rho
mt(:, 3) = t%ann_vol
mt(:, 4:3 + nr) = t%regime_sharpe
mt(:, 4 + nr) = t%null_tail_sharpe
mt(:, 5 + nr) = t%convexity_premium
mt(:, 6 + nr) = t%cp_star
mt(:, 7 + nr) = t%tail_return_pa
if (t%has_t) then
   mt(:, 8 + nr) = t%null_tail_sharpe_t
   mt(:, 9 + nr) = t%convexity_premium_t
end if
end function premium_mat

function cond_mat(c) result(mt)
type(cond_regression_t), intent(in) :: c
real(dp), allocatable :: mt(:, :)
integer :: k
k = size(c%params, 2)
allocate (mt(size(c%params, 1), k + 2))
mt(:, 1:k) = c%params
mt(:, k + 1) = c%resid_var
mt(:, k + 2) = c%r2
end function cond_mat

subroutine cmp_betas(name, r, refm, nr)
character(len=*), intent(in) :: name
type(regime_betas_t), intent(in) :: r
real(dp), intent(in) :: refm(:, :)
integer, intent(in) :: nr
integer :: s
do s = 1, nr
   call check_close_arr(name//' beta', r%beta(:, s), refm(:, 2*s - 1))
   call check_close_arr(name//' n', real(r%n(:, s), dp), refm(:, 2*s), 0.0_dp)
end do
call check_close_arr(name//' beta_total', r%beta_total, refm(:, 2*nr + 1))
call check_close_arr(name//' idio_vol', r%idio_vol, refm(:, 2*nr + 2))
end subroutine cmp_betas

subroutine cmp_ewm(name, codes_, nr, span, tag)
character(len=*), intent(in) :: name, tag
integer, intent(in) :: codes_(:), nr
real(dp), intent(in) :: span
real(dp), allocatable :: avg(:, :), bet(:, :), idv(:), r1(:, :)
avg = compute_regime_ewm_avg(rets, codes_, nr, span)
call read_real('ewm_avg_'//tag//'.txt', r1)
call cmp_mat('ewm avg '//name, avg, r1)
call compute_regime_ewm_betas(rets, codes_, nr, 1, bet, idv, span)
call read_real('ewm_betas_'//tag//'.txt', r1)
call cmp_mat('ewm betas '//name, bet, r1)
call read_real('ewm_idio_'//tag//'.txt', r1)
call check_close_arr('ewm idio vars '//name, idv, r1(:, 1))
end subroutine cmp_ewm

subroutine cmp_mat(name, x, y)
character(len=*), intent(in) :: name
real(dp), intent(in) :: x(:, :), y(:, :)
if (size(x, 1) /= size(y, 1) .or. size(x, 2) /= size(y, 2)) then
   write (*, "('shape ',4i6)") shape(x), shape(y)
   call check_true(name//' shape', .false.)
   return
end if
call check_close_arr(name, reshape(x, [size(x)]), reshape(y, [size(y)]))
end subroutine cmp_mat

subroutine read_real(name, x)
character(len=*), intent(in) :: name
real(dp), allocatable, intent(out) :: x(:, :)
integer :: iu, nr, nc, i
open (newunit=iu, file='data/ref/regpkg_'//name, status='old', action='read')
read (iu, *) nr, nc
allocate (x(nr, nc))
do i = 1, nr
   read (iu, *) x(i, :)
end do
close (iu)
end subroutine read_real

subroutine read_int(name, x)
character(len=*), intent(in) :: name
integer, allocatable, intent(out) :: x(:, :)
integer :: iu, nr, nc, i
open (newunit=iu, file='data/ref/regpkg_'//name, status='old', action='read')
read (iu, *) nr, nc
allocate (x(nr, nc))
do i = 1, nr
   read (iu, *) x(i, :)
end do
close (iu)
end subroutine read_int

subroutine read_labels(name, x)
character(len=*), intent(in) :: name
character(len=64), allocatable, intent(out) :: x(:)
integer :: iu, nr, i
open (newunit=iu, file='data/ref/regpkg_'//name, status='old', action='read')
read (iu, *) nr
allocate (x(nr))
do i = 1, nr
   read (iu, '(a)') x(i)
end do
close (iu)
end subroutine read_labels

end program test_regimes_pkg
