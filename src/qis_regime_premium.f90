! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/regimes/premium.py: the regime premium table (Sharpe ratio, benchmark
! correlation, annualised volatility, additive regime contributions sr_s = sqrt(af) p_s m_s /
! sigma, the null of the lowest-bucket contribution, the convexity premium CP, the
! benchmark-adjusted CP* = CP - rho CP_B and the lowest-bucket return contribution) and the
! stationary block-bootstrap standard error / percentile interval of each asset's premium.
!
! Inputs follow qis_regime_partition (x(t, n), regime_id 0-based, benchmark column index).
! The table has one row per column of x, benchmark included, in panel order; the columns named
! <id>_sharpe in Python are regime_sharpe(:, s) in bucket order, the <tail> columns refer to
! the lowest bucket.
!
! Randomness: numpy's resampling stream cannot be reproduced. The deterministic kernel
! compute_regime_premium_bootstrap_pair takes the resampling indices of one asset (1-based
! rows of its common sample, samples in columns); fed with Python's indices (+1) it equals qis.
! compute_regime_premium_bootstrap runs the kernel for every asset with indices from
! qis_bootstrap's stationary generator, or with indices from a user procedure.
module qis_regime_premium
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_np_ops, only: nanmean, nanstd
use qis_bootstrap, only: BT_STATIONARY, generate_bootstrapped_indices
use qis_quantile_buckets, only: compute_bucket_codes, compute_sample_quantiles
use qis_regime_partition, only: get_partition_quantiles, get_regime_probabilities, &
   pair_corrcoef
use qis_regime_nulls, only: compute_regime_null_loadings
implicit none
private
public :: regime_premium_table_t, compute_regime_premium_table, regime_premium_boot_t, &
   compute_regime_premium_bootstrap_pair, compute_regime_premium_bootstrap

! compute_regime_premium_table output, one entry per column of the panel
type :: regime_premium_table_t
   real(dp), allocatable :: sharpe(:), rho(:), ann_vol(:)
   real(dp), allocatable :: regime_sharpe(:, :)      ! (n, num_regimes): <id>_sharpe
   real(dp), allocatable :: null_tail_sharpe(:)      ! null_<tail>_sharpe
   real(dp), allocatable :: convexity_premium(:), cp_star(:)
   real(dp), allocatable :: tail_return_pa(:)        ! <tail>_return_pa
   logical :: has_t = .false.                        ! nu was given
   real(dp), allocatable :: null_tail_sharpe_t(:)    ! null_<tail>_sharpe_t
   real(dp), allocatable :: convexity_premium_t(:)   ! convexity_premium_t
end type regime_premium_table_t

! compute_regime_premium_bootstrap output, one row per non-benchmark asset
type :: regime_premium_boot_t
   integer, allocatable :: asset_index(:)
   real(dp), allocatable :: premium_se(:), premium_ci_low(:), premium_ci_high(:)
end type regime_premium_boot_t

abstract interface
   function indices_provider(asset, n) result(idx)
   ! user procedure giving the 1-based resampling indices (n, n_boot) of column asset
      integer, intent(in) :: asset, n
      integer, allocatable :: idx(:, :)
   end function indices_provider
end interface
public :: indices_provider

contains

function compute_regime_premium_table(x, regime_id, benchmark, af, q, nu) result(t)
! compute_regime_premium_table: regime decomposition, null and convexity premium of every
! column over the classified periods (moments equal-weighted, NaN skipped, ddof=1); with nu
! also the Student-t null and premium
real(dp), intent(in) :: x(:, :), af
integer, intent(in) :: regime_id(:), benchmark
real(dp), intent(in), optional :: q(:), nu
type(regime_premium_table_t) :: t
real(dp), allocatable :: qq(:), d(:, :), loads(:)
integer, allocatable :: codes(:)
integer :: nr, n, j, s, nobs
real(dp) :: sigma, p_s, m_s, tail_prob, loading
if (benchmark < 1 .or. benchmark > size(x, 2)) &
   call qis_error('benchmark is not a column of the sampled returns')
qq = get_partition_quantiles(q)
nr = size(qq) - 1
if (any(regime_id >= nr)) call qis_error('regime labels are not the ids of q')
n = size(x, 2)
codes = pack(regime_id, regime_id >= 0)
nobs = size(codes)
allocate (d(nobs, n))
do j = 1, n
   d(:, j) = pack(x(:, j), regime_id >= 0)
end do
allocate (t%sharpe(n), t%rho(n), t%ann_vol(n), t%regime_sharpe(n, nr))
do j = 1, n
   sigma = nanstd(d(:, j), 1)
   t%sharpe(j) = sqrt(af)*nanmean(d(:, j))/sigma
   t%rho(j) = pair_corrcoef(d(:, j), d(:, benchmark))
   t%ann_vol(j) = sigma*sqrt(af)
   do s = 1, nr
      p_s = real(count(codes == s - 1), dp)/real(nobs, dp)
      m_s = nanmean(pack(d(:, j), codes == s - 1))
      t%regime_sharpe(j, s) = sqrt(af)*p_s*m_s/sigma
   end do
end do
loads = get_regime_probabilities(qq)
tail_prob = loads(1)
loads = compute_regime_null_loadings(af, qq)
loading = loads(1)
t%null_tail_sharpe = tail_prob*t%sharpe + loading*t%rho
t%convexity_premium = t%regime_sharpe(:, 1) - t%null_tail_sharpe
t%cp_star = t%convexity_premium - t%rho*t%convexity_premium(benchmark)
t%tail_return_pa = t%ann_vol*t%regime_sharpe(:, 1)
if (present(nu)) then
   t%has_t = .true.
   loads = compute_regime_null_loadings(af, qq, nu)
   t%null_tail_sharpe_t = tail_prob*t%sharpe + loads(1)*t%rho
   t%convexity_premium_t = t%regime_sharpe(:, 1) - t%null_tail_sharpe_t
end if
end function compute_regime_premium_table

subroutine compute_regime_premium_bootstrap_pair(r_a, r_b, af, bootstrapped_indices, q, ci, &
   premium_se, premium_ci_low, premium_ci_high, premia)
! the per-asset body of compute_regime_premium_bootstrap: r_a, r_b are the asset and benchmark
! returns over their common periods (no NaN); every resample reclassifies the benchmark with q
! (lowest bucket, no occupancy check) and gives the premium
! sr_tail - (tail_prob sr + loading rho); se = std(ddof=1), interval = np.quantile at
! (1 -+ ci)/2 (ci default 0.95). premia optionally returns the resampled premia
real(dp), intent(in) :: r_a(:), r_b(:), af
integer, intent(in) :: bootstrapped_indices(:, :)
real(dp), intent(in), optional :: q(:), ci
real(dp), intent(out) :: premium_se, premium_ci_low, premium_ci_high
real(dp), allocatable, intent(out), optional :: premia(:)
real(dp), allocatable :: qq(:), pr(:), a(:), b(:), w(:), qv(:)
logical, allocatable :: tail(:)
integer :: nb, k
real(dp) :: tail_prob, loading, sigma, sr, sr_tail, rho, c
c = 0.95_dp
if (present(ci)) c = ci
qq = get_partition_quantiles(q)
w = get_regime_probabilities(qq)
tail_prob = w(1)
w = compute_regime_null_loadings(af, qq)
loading = w(1)
nb = size(bootstrapped_indices, 2)
allocate (pr(nb))
do k = 1, nb
   a = r_a(bootstrapped_indices(:, k))
   b = r_b(bootstrapped_indices(:, k))
   tail = compute_bucket_codes(b, qq, is_require_occupied=.false.) == 0
   sigma = nanstd(a, 1)
   sr = sqrt(af)*(sum(a)/size(a))/sigma
   sr_tail = sqrt(af)*(real(count(tail), dp)/size(a))*(sum(a, mask=tail)/count(tail))/sigma
   rho = pair_corrcoef(a, b)
   pr(k) = sr_tail - (tail_prob*sr + loading*rho)
end do
premium_se = nanstd(pr, 1)
qv = compute_sample_quantiles(pr, [(1.0_dp - c)/2.0_dp, (1.0_dp + c)/2.0_dp])
premium_ci_low = qv(1)
premium_ci_high = qv(2)
if (present(premia)) premia = pr
end subroutine compute_regime_premium_bootstrap_pair

function compute_regime_premium_bootstrap(returns, benchmark, af, q, block_size, n_boot, seed, &
   ci, get_indices) result(r)
! compute_regime_premium_bootstrap: per non-benchmark asset, the asset and the benchmark over
! their common periods resampled jointly with the stationary block bootstrap (defaults
! block_size 8, n_boot 2000, seed 7 for every asset, ci 0.95). The indices come from
! get_indices(asset, n) when given, otherwise from qis_bootstrap's generator.
real(dp), intent(in) :: returns(:, :), af
integer, intent(in) :: benchmark
real(dp), intent(in), optional :: q(:), ci
integer, intent(in), optional :: block_size, n_boot, seed
procedure(indices_provider), optional :: get_indices
type(regime_premium_boot_t) :: r
integer :: bs, nb, sd, j, k, n
logical :: m(size(returns, 1))
integer, allocatable :: idx(:, :)
bs = 8; nb = 2000; sd = 7
if (present(block_size)) bs = block_size
if (present(n_boot)) nb = n_boot
if (present(seed)) sd = seed
r%asset_index = pack([(j, j=1, size(returns, 2))], [(j /= benchmark, j=1, size(returns, 2))])
allocate (r%premium_se(size(r%asset_index)), r%premium_ci_low(size(r%asset_index)), &
   r%premium_ci_high(size(r%asset_index)))
do k = 1, size(r%asset_index)
   j = r%asset_index(k)
   m = .not. (is_nan(returns(:, j)) .or. is_nan(returns(:, benchmark)))
   n = count(m)
   if (n < 5*bs) call qis_error('column '//str(j)//': need at least '//str(5*bs)// &
      ' common periods, got '//str(n))
   if (present(get_indices)) then
      idx = get_indices(j, n)
   else
      idx = generate_bootstrapped_indices(n, BT_STATIONARY, nb, n, bs, seed=sd)
   end if
   call compute_regime_premium_bootstrap_pair(pack(returns(:, j), m), &
      pack(returns(:, benchmark), m), af, idx, q, ci, r%premium_se(k), r%premium_ci_low(k), &
      r%premium_ci_high(k))
end do
end function compute_regime_premium_bootstrap

end module qis_regime_premium
