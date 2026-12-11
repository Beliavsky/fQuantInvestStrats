! compares qis_bootstrap with reference output of qis.models.bootstrap.bootstrap_numba
! (python/ref_bootstrap.py). Deterministic parts are matched exactly: the index kernels fed
! with the numba draws recorded in Python, and the data / AR / price mappings fed with the qis
! indices. The internal (qis_stats) random draws are checked for their statistical properties.
program test_bootstrap
use qis_kinds, only: dp, nan, is_nan
use qis_timeseries, only: tseries, read_csv
use qis_bootstrap
use test_utils
implicit none
type(tseries) :: prices
integer, allocatable :: draws(:, :), ref_idx(:, :), idx(:, :), pidx(:, :)
real(dp), allocatable :: ref(:, :), got(:, :, :), res(:, :), icp(:), beta(:), coefs(:, :), &
   fund(:, :), bp(:, :, :), bf(:, :, :), floors(:)
real(dp) :: mean_len, mean_idx
integer :: i, j, nblocks, nruns, n, s

prices = read_csv('data/prices.csv')

! ---- index kernels with recorded numba draws
call read_int('bootstrap_iid_draws.txt', draws)
call read_int('bootstrap_iid_indices.txt', ref_idx)
idx = bootstrap_indices_iid(50, 3, 120, draws=draws(:, 1))
call check_true('iid indices from draws', all(idx == ref_idx))
call read_int('bootstrap_stat_draws.txt', draws)
call read_int('bootstrap_stat_indices.txt', ref_idx)
idx = bootstrap_indices_stationary(200, 3, 300, 20, 3, start_draws=draws(:, 1), &
   block_draws=draws(:, 2))
call check_true('stationary indices from draws', all(idx == ref_idx))
call read_int('bootstrap_fixed_draws.txt', draws)
call read_int('bootstrap_fixed_indices.txt', ref_idx)
idx = bootstrap_indices_fixed_block(200, 2, 250, 30, start_draws=draws(:, 1))
call check_true('fixed block indices from draws', all(idx == ref_idx))

! ---- data mapping with the qis indices
call read_int('bootstrap_price_indices.txt', pidx)
call read_real('bootstrap_data.txt', ref)
got = bootstrap_data(prices%x, bootstrapped_indices=pidx)
call cmp3('bootstrap_data', got, ref)
call read_real('bootstrap_prices_end.txt', ref)
got = bootstrap_price_data(prices%x, bootstrapped_indices=pidx)
call cmp3('bootstrap_price_data init_to_end', got, ref)
call read_real('bootstrap_prices_log_start.txt', ref)
got = bootstrap_price_data(prices%x, bootstrapped_indices=pidx, is_log_returns=.true., &
   init_to_end=.false.)
call cmp3('bootstrap_price_data log first row', got, ref)

! ---- AR(1)
call compute_ar_residuals(prices%x, res, icp, beta)
call read_real('bootstrap_ar_residuals.txt', ref)
call check_true('ar residual rows', size(res, 1) == size(ref, 1))
call check_close_arr('ar residuals', reshape(res, [size(res)]), reshape(ref, [size(ref)]), 1.0e-8_dp)
call read_real('bootstrap_ar_coefs.txt', coefs)
call check_close_arr('ar intercept', icp, coefs(1, :), 1.0e-8_dp)
call check_close_arr('ar beta', beta, coefs(2, :), 1.0e-9_dp)
call read_real('bootstrap_fund.txt', fund)
call read_int('bootstrap_ar_indices.txt', idx)
call read_real('bootstrap_ar_paths.txt', ref)
got = bootstrap_ar_process(fund, bootstrapped_indices=idx)
call cmp3('bootstrap_ar_process floored', got, ref)
floors = get_positive_floor(fund, .true.)
call check_true('positivity floor used', count(got(:, 1, :) == floors(1)) > 0)
call read_real('bootstrap_ar_paths_free.txt', ref)
got = bootstrap_ar_process(fund, bootstrapped_indices=idx, is_positive=.false.)
call cmp3('bootstrap_ar_process unconstrained', got, ref)

! ---- joint prices and fundamentals
call read_int('bootstrap_pf_indices.txt', idx)
call bootstrap_price_fundamental_data(prices%x(:, 1:2), prices%x(:, 1:2)/spread_mean(prices%x(:, 1:2)), &
   bp, bf, is_price_weighted_fundamentals=.true., bootstrapped_indices=idx)
call read_real('bootstrap_pf_prices.txt', ref)
call cmp3('price_fundamental prices', bp, ref)
call read_real('bootstrap_pf_funds.txt', ref)
call cmp3('price_fundamental fundamentals', bf, ref)

! ---- statistical properties of the internal generators
n = 500
idx = generate_bootstrapped_indices(n, BT_IID, num_samples=20, index_length=5000, seed=7)
mean_idx = sum(real(idx, dp))/size(idx)
call check_true('iid index range', minval(idx) >= 1 .and. maxval(idx) <= n)
call check_close('iid index mean', mean_idx, 0.5_dp*(n + 1), 0.01_dp)
idx = generate_bootstrapped_indices(n, BT_STATIONARY, num_samples=20, index_length=5000, &
   block_size=25, seed=8)
call check_true('stationary index range', minval(idx) >= 1 .and. maxval(idx) <= n)
call check_close('stationary index mean', sum(real(idx, dp))/size(idx), 0.5_dp*(n + 1), 0.03_dp)
! mean length of runs of consecutive (circular) indices: geometric blocks of mean 25, adjacent
! blocks merging with probability 1/n
nruns = 0
do s = 1, size(idx, 2)
   nruns = nruns + 1
   do i = 2, size(idx, 1)
      if (idx(i, s) /= mod(idx(i - 1, s), n) + 1) nruns = nruns + 1
   end do
end do
mean_len = real(size(idx), dp)/nruns
call check_close('stationary mean block length', mean_len, 25.0_dp, 0.08_dp)
nblocks = 0
do i = 1, 200000
   nblocks = nblocks + rng_geometric(0.1_dp)
end do
call check_close('geometric mean', real(nblocks, dp)/200000, 10.0_dp, 0.01_dp)
idx = generate_bootstrapped_indices(n, BT_STATIONARY, num_samples=5, index_length=2000, &
   block_size=2, min_block_size=4, seed=9)
nruns = 0
do s = 1, size(idx, 2)
   j = 1
   do i = 2, size(idx, 1)
      if (idx(i, s) /= mod(idx(i - 1, s), n) + 1) then
         if (j < 4) nruns = nruns + 1
         j = 1
      else
         j = j + 1
      end if
   end do
end do
call check_true('min_block_size respected', nruns == 0)
idx = generate_bootstrapped_indices(n, BT_FIXED_BLOCK, num_samples=4, index_length=300, &
   block_size=30, seed=10)
nruns = 0
do s = 1, size(idx, 2)
   do i = 1, size(idx, 1)
      if (mod(i - 1, 30) /= 0) then
         if (idx(i, s) /= mod(idx(i - 1, s), n) + 1) nruns = nruns + 1
      end if
   end do
end do
call check_true('fixed blocks are contiguous', nruns == 0)
idx = generate_bootstrapped_indices(n, BT_STATIONARY, num_samples=3, index_length=100, seed=8)
ref_idx = generate_bootstrapped_indices(n, BT_STATIONARY, num_samples=3, index_length=100, seed=8)
call check_true('seed reproduces draws', all(idx == ref_idx))

call report('test_bootstrap')

contains

function spread_mean(x) result(m)
! column means broadcast to the shape of x (pandas prices / prices.mean())
real(dp), intent(in) :: x(:, :)
real(dp) :: m(size(x, 1), size(x, 2))
integer :: k
do k = 1, size(x, 2)
   m(:, k) = sum(x(:, k))/size(x, 1)
end do
end function spread_mean

subroutine cmp3(name, a, r)
! compare a 3-d draw set with its row-stacked reference
character(len=*), intent(in) :: name
real(dp), intent(in) :: a(:, :, :), r(:, :)
real(dp) :: flat(size(a, 1)*size(a, 3), size(a, 2))
integer :: k
if (size(flat, 1) /= size(r, 1) .or. size(flat, 2) /= size(r, 2)) then
   call check_true(name//' shape', .false.)
   return
end if
do k = 1, size(a, 3)
   flat((k - 1)*size(a, 1) + 1:k*size(a, 1), :) = a(:, :, k)
end do
call check_close_arr(name, reshape(flat, [size(flat)]), reshape(r, [size(r)]))
end subroutine cmp3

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

end program test_bootstrap
