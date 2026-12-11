! compares qis_regime_classifier and qis_quantile_buckets with reference output of
! qis.perfstats.regime_classifier and qis.utils.quantile_buckets (python/ref_regimes.py)
program test_regimes
use qis_kinds, only: dp, nan, is_nan
use qis_timeseries, only: tseries, read_csv
use qis_returns, only: RT_LOG
use qis_perf_stats, only: perf_params, perf_table_t
use qis_quantile_buckets
use qis_regime_classifier
use test_utils
implicit none
type(tseries) :: prices
real(dp), allocatable :: ref(:, :), x(:, :), probs(:), r(:, :), dec(:, :)
integer, allocatable :: iref(:, :), codes(:)
integer :: ierr, nocc
real(dp), parameter :: q3(4) = [0.0_dp, 0.16_dp, 0.84_dp, 1.0_dp]

prices = read_csv('data/prices.csv')

! ---- quantile buckets
call read_real('qb_probs.txt', ref)
probs = [get_quantile_probabilities(3), get_quantile_probabilities(7), &
   get_quantile_probabilities(10)]
call check_close_arr('quantile probabilities', probs, ref(:, 1), 0.0_dp)
call read_real('qb_x.txt', x)
call read_real('qb_quantiles.txt', ref)
call check_close_arr('sample quantiles', compute_sample_quantiles(x(:, 1), [0.0_dp, 0.1_dp, &
   0.16_dp, 0.25_dp, 1.0_dp/3.0_dp, 0.5_dp, 0.84_dp, 0.9_dp, 1.0_dp]), ref(:, 1), 1.0e-14_dp)
call read_int('qb_codes.txt', iref)
call check_true('bucket codes q=3', all(compute_bucket_codes(x(:, 1), 3) == iref(:, 1)))
call check_true('bucket codes q=10', all(compute_bucket_codes(x(:, 1), 10) == iref(:, 2)))
call check_true('bucket codes one-sigma', all(compute_bucket_codes(x(:, 1), q3) == iref(:, 3)))
call check_true('bucket codes q=7', all(compute_bucket_codes(x(:, 1), 7) == iref(:, 4)))
call read_int('qb_assign.txt', iref)
codes = assign_bucket_codes([-0.05_dp, -0.01_dp, 0.0_dp, 0.002_dp, 0.01_dp, nan(), 0.05_dp], &
   compute_quantile_edges(x(:, 1), 4))
call check_true('assign bucket codes', all(codes == iref(:, 1)))
call read_int('qb_empty.txt', iref)
codes = compute_bucket_codes([1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 2.0_dp], 3, num_occupied=nocc, &
   ierr=ierr)
call check_true('empty bucket detected', ierr == 1 .and. nocc == iref(1, 1))

! ---- regime tables
call cmp_case('q_qe_pa', RC_RETURNS_QUANTILES, 'QE', 3)
call cmp_case('q_qe_arith', RC_RETURNS_QUANTILES, 'QE', 3, sc=SC_ARITHMETIC)
call cmp_case('q_qe_noadd', RC_RETURNS_QUANTILES, 'QE', 3, additive=.false.)
call cmp_case('q_me4_log', RC_RETURNS_QUANTILES, 'ME', 4, qi=4, rt=RT_LOG, sc=SC_LOG)
call cmp_case('q_me4_arith', RC_RETURNS_QUANTILES, 'ME', 4, qi=4, rt=RT_LOG, sc=SC_ARITHMETIC)
call cmp_case('pn_me', RC_POSITIVE_NEGATIVE, 'ME', 2)
call cmp_case('pn_me_log', RC_POSITIVE_NEGATIVE, 'ME', 2, sc=SC_LOG)
call cmp_case('vol_qe', RC_VOLS_QUANTILES, 'QE', 3, qi=3, sc=SC_ARITHMETIC)
call cmp_case('vol_me', RC_VOLS_QUANTILES, 'ME', 4, qi=4)

! ---- returns-level decomposition
call read_real('regime_dec_returns.txt', r)
call read_real('regime_dec.txt', ref)
dec = compute_regime_sharpe_decomposition(r, r(:, 1), 12.0_dp)
call cmp_mat('decomposition arith', dec, ref(:, 1:4))
dec = compute_regime_sharpe_decomposition(r, r(:, 1), 12.0_dp, q_int=5, &
   sharpe_convention=SC_LOG, is_add_total=.false.)
call cmp_mat('decomposition log q=5', dec, ref(:, 5:9))
dec = compute_regime_sharpe_decomposition(r, r(:, 1), 12.0_dp, &
   q=[0.0_dp, 0.25_dp, 0.75_dp, 1.0_dp], ddof=0)
call cmp_mat('decomposition quartiles ddof=0', dec, ref(:, 10:13))
! additivity: regime contributions add up to the total
call check_close_arr('decomposition additive', sum(dec(:, 1:3), dim=2), dec(:, 4), 1.0e-12_dp)

call report('test_regimes')

contains

subroutine cmp_case(name, cls, freq, k, qi, rt, sc, additive)
character(len=*), intent(in) :: name, freq
integer, intent(in) :: cls, k
integer, intent(in), optional :: qi, rt, sc
logical, intent(in), optional :: additive
real(dp), allocatable :: avg(:, :), pa(:, :), sh(:, :), ref_r(:, :), ref_t(:, :)
integer, allocatable :: rid(:), ref_c(:, :)
type(perf_table_t) :: ra
type(tseries) :: sr
call compute_regimes_pa_perf_table(prices, 'SPY', avg, pa, sh, ra, regime_classifier=cls, &
   freq=freq, return_type=rt, q_int=qi, perf_params=perf_params(), &
   additive_pa_returns_to_pa_total=additive, sharpe_convention=sc, sampled_returns=sr, &
   regime_id=rid)
call read_real('regime_'//name//'_returns.txt', ref_r)
call cmp_mat(name//' sampled returns', sr%x, ref_r)
call read_int('regime_'//name//'_codes.txt', ref_c)
call check_true(name//' regime codes', size(rid) == size(ref_c, 1))
if (size(rid) == size(ref_c, 1)) call check_true(name//' regime codes', all(rid == ref_c(:, 1)))
call read_real('regime_'//name//'_tables.txt', ref_t)
call cmp_mat(name//' regime avg', avg, ref_t(:, 1:k))
call cmp_mat(name//' regime pa', pa, ref_t(:, k + 1:2*k))
call cmp_mat(name//' regime sharpe', sh, ref_t(:, 2*k + 1:3*k))
end subroutine cmp_case

subroutine cmp_mat(name, a, b)
character(len=*), intent(in) :: name
real(dp), intent(in) :: a(:, :), b(:, :)
if (size(a, 1) /= size(b, 1) .or. size(a, 2) /= size(b, 2)) then
   write (*, "('shape ',4i6)") shape(a), shape(b)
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

subroutine read_int(name, a)
character(len=*), intent(in) :: name
integer, allocatable, intent(out) :: a(:, :)
integer :: iu, nr, nc, k
open (newunit=iu, file='data/ref/'//name, status='old', action='read')
read (iu, *) nr, nc
allocate (a(nr, nc))
do k = 1, nr
   read (iu, *) a(k, :)
end do
close (iu)
end subroutine read_int

end program test_regimes
