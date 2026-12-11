! compares qis_synthetic with reference output of qis.datasets.synthetic
! (python/ref_synthetic.py): the generator fed with the numpy draws replayed in Python must
! return the qis panel; the internal (qis_stats) draws are checked for their statistics
program test_synthetic
use qis_kinds, only: dp, nan, is_nan
use qis_timeseries, only: tseries
use qis_np_ops, only: std, corr
use qis_synthetic
use test_utils
implicit none
type(tseries) :: prices, bench
character(len=16), allocatable :: groups(:)
type(synthetic_instrument_t) :: u(10)
real(dp), allocatable :: d(:, :), ref(:, :), lr(:, :)
integer :: nd, j, k

call read_real('synthetic_draws.txt', d)
nd = size(d, 1)
call generate_synthetic_universe(prices, bench, groups, start='2019-01-01', end='2021-12-31', &
   market_factor=d(:, 1), group_factors=d(:, 2:5), normal_idiosyncratic=d(:, 6:15), &
   t_idiosyncratic=d(:, 16:25), quirk_uniforms=d(:, 26:27))
call check_true('synthetic dates', size(prices%dates) == nd)
call read_real('synthetic_prices.txt', ref)
call cmp_mat('synthetic prices', prices%x, ref)
call read_real('synthetic_benchmark.txt', ref)
call cmp_mat('synthetic benchmark', bench%x, ref)
call check_true('group data', groups(10) == 'Alternatives' .and. groups(4) == 'Bonds')
prices = generate_synthetic_prices(start='2019-01-01', end='2021-12-31', apply_quirks=.false., &
   market_factor=d(:, 1), group_factors=d(:, 2:5), normal_idiosyncratic=d(:, 6:15), &
   t_idiosyncratic=d(:, 16:25))
call read_real('synthetic_prices_clean.txt', ref)
call cmp_mat('synthetic clean prices', prices%x, ref)

! ---- statistics of the internally drawn panel (default 2005-2025 range and seed)
u = synthetic_universe()
prices = generate_synthetic_prices(apply_quirks=.false.)
nd = size(prices%dates)
lr = log(prices%x(2:, :)/prices%x(:nd - 1, :))
do j = 1, 10
   call check_close('vol '//trim(u(j)%ticker), std(lr(:, j), 1)*sqrt(TRADING_DAYS_PER_YEAR)/ &
      u(j)%vol, 1.0_dp, 0.05_dp)
end do
call check_close('corr SEQ_US SEQ_EU', corr(lr(:, 1), lr(:, 2)), 0.9_dp*0.78_dp + 0.2_dp*0.42_dp, &
   0.03_dp)
call check_close('corr SEQ_US SBD_TSY', corr(lr(:, 1), lr(:, 4)), -0.9_dp*0.25_dp + 0.0_dp, 0.04_dp)
call check_close('drift SEQ_US', sum(lr(:, 1))/(nd - 1)*TRADING_DAYS_PER_YEAR, &
   0.08_dp - 0.5_dp*0.17_dp**2, 0.08_dp)
prices = generate_synthetic_prices()
k = int(LATE_START_FRACTION*nd)
call check_true('late start', all(is_nan(prices%x(1:k, 3))) .and. .not. is_nan(prices%x(k + 1, 3)))
k = int(DELISTED_FRACTION*nd)
call check_true('delisted', all(is_nan(prices%x(k + 1:, 8))) .and. .not. is_nan(prices%x(k, 8)))
call check_close('gap share', real(count(is_nan(prices%x(:, 2))), dp)/nd, GAP_PROBABILITY, 0.004_dp)
call check_close('stale share', real(count(prices%x(2:, 7) == prices%x(:nd - 1, 7)), dp)/(nd - 1), &
   STALE_RUN_PROBABILITY, 0.015_dp)
call check_true('monthly reported', count(.not. is_nan(prices%x(:, 10))) >= 250 .and. &
   count(.not. is_nan(prices%x(:, 10))) <= 253)
! smoothing lowers the realised vol by sqrt((1 - phi) / (1 + phi))
prices = generate_synthetic_prices(start='2005-01-03', end='2025-12-31', seed=99)
lr = log(prices%x(2:, 9:9)/prices%x(:nd - 1, 9:9))
call check_close('smoothed vol', std(lr(:, 1), 1)*sqrt(TRADING_DAYS_PER_YEAR)/0.08_dp, &
   sqrt((1.0_dp - SMOOTHING_AR1)/(1.0_dp + SMOOTHING_AR1)), 0.05_dp)
call report('test_synthetic')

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

end program test_synthetic
