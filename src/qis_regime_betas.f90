! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/regimes/betas.py: regime-conditional OLS betas of assets on the benchmark
! (intercepts discarded, pooled piecewise residuals giving the idiosyncratic volatility) and
! their stationary block-bootstrap standard errors with reclassification inside each resample.
!
! Inputs follow qis_regime_partition: returns x(t, n), regime_id(t) 0-based codes (-1 =
! unclassified), num_regimes, benchmark = column index. Output rows are the non-benchmark
! columns in panel order (asset_index holds their column numbers).
!
! Randomness: numpy's resampling stream cannot be reproduced; compute_regime_betas_bootstrap
! takes the resampling indices as the optional argument bootstrapped_indices (1-based rows,
! samples in columns, the transpose-free layout of generate_bootstrapped_indices). Fed with
! Python's indices (+1) the result equals qis; without them the indices come from
! qis_bootstrap's stationary generator seeded by seed.
module qis_regime_betas
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_np_ops, only: nanstd
use qis_bootstrap, only: BT_STATIONARY, generate_bootstrapped_indices
use qis_regime_partition, only: get_partition_quantiles, create_sampled_returns_with_regime_id, &
   polyfit1
implicit none
private
public :: regime_betas_t, compute_regime_betas, regime_betas_boot_t, &
   compute_regime_betas_bootstrap

! compute_regime_betas output: one row per non-benchmark asset
type :: regime_betas_t
   integer, allocatable :: asset_index(:)      ! column of each row in the panel
   real(dp), allocatable :: beta(:, :)         ! (n_assets, num_regimes): beta_<id>
   integer, allocatable :: n(:, :)             ! (n_assets, num_regimes): n_<id>
   real(dp), allocatable :: beta_total(:)      ! beta_total
   real(dp), allocatable :: idio_vol(:)        ! idio_vol, annualised, ddof=1
end type regime_betas_t

! compute_regime_betas_bootstrap output
type :: regime_betas_boot_t
   integer, allocatable :: asset_index(:)
   real(dp), allocatable :: beta(:, :)         ! beta_<id> on the original panel
   real(dp), allocatable :: beta_se(:, :)      ! beta_<id>_se, std of the resampled betas
end type regime_betas_boot_t

contains

function compute_regime_betas(x, regime_id, num_regimes, benchmark, af, min_periods) result(r)
! compute_regime_betas: per-regime np.polyfit(x, y, 1) slopes of every asset on the benchmark
! over the classified periods where both have a return, n per regime, beta_total and
! idio_vol = std(pooled residuals, ddof=1) * sqrt(af). min_periods default 24 (error when an
! asset has fewer common periods). A regime without observations gives NaN (numpy raises)
real(dp), intent(in) :: x(:, :), af
integer, intent(in) :: regime_id(:), num_regimes, benchmark
integer, intent(in), optional :: min_periods
type(regime_betas_t) :: r
integer :: mp, j, k, s, i, nres
logical :: joint(size(x, 1)), m(size(x, 1))
real(dp), allocatable :: xs(:), ys(:)
real(dp) :: resid(size(x, 1)), slope, intercept
mp = 24
if (present(min_periods)) mp = min_periods
r%asset_index = pack([(j, j=1, size(x, 2))], [(j /= benchmark, j=1, size(x, 2))])
allocate (r%beta(size(r%asset_index), num_regimes), r%n(size(r%asset_index), num_regimes), &
   r%beta_total(size(r%asset_index)), r%idio_vol(size(r%asset_index)))
do k = 1, size(r%asset_index)
   j = r%asset_index(k)
   joint = regime_id >= 0 .and. .not. is_nan(x(:, j)) .and. .not. is_nan(x(:, benchmark))
   if (count(joint) < mp) call qis_error('compute_regime_betas: column '//str(j)// &
      ': need at least '//str(mp)//' common periods, got '//str(count(joint)))
   nres = 0
   do s = 0, num_regimes - 1
      m = joint .and. regime_id == s
      xs = pack(x(:, benchmark), m)
      ys = pack(x(:, j), m)
      call polyfit1(xs, ys, slope, intercept)
      r%beta(k, s + 1) = slope
      r%n(k, s + 1) = size(xs)
      do i = 1, size(xs)
         nres = nres + 1
         resid(nres) = ys(i) - (intercept + slope*xs(i))
      end do
   end do
   call polyfit1(pack(x(:, benchmark), joint), pack(x(:, j), joint), slope, intercept)
   r%beta_total(k) = slope
   r%idio_vol(k) = nanstd(resid(1:nres), 1)*sqrt(af)
end do
end function compute_regime_betas

function compute_regime_betas_bootstrap(returns, benchmark, af, q, block_size, n_boot, seed, &
   bootstrapped_indices) result(r)
! compute_regime_betas_bootstrap: regime betas of a complete panel and the standard deviation
! (ddof=1, NaN draws skipped as pandas) of the betas re-estimated on stationary block
! resamples of whole rows, the regimes reclassified inside each resample with q.
! Defaults block_size 12, n_boot 2000, seed 7. bootstrapped_indices(n, n_boot), if present,
! supplies the 1-based resampled rows (then n_boot = its column count).
real(dp), intent(in) :: returns(:, :), af
integer, intent(in) :: benchmark
real(dp), intent(in), optional :: q(:)
integer, intent(in), optional :: block_size, n_boot, seed
integer, intent(in), optional :: bootstrapped_indices(:, :)
type(regime_betas_boot_t) :: r
real(dp), allocatable :: qq(:), draws(:, :, :), panel(:, :)
integer, allocatable :: indices(:, :), codes(:)
type(regime_betas_t) :: est
integer :: bs, nb, sd, n, b, k, s
bs = 12; nb = 2000; sd = 7
if (present(block_size)) bs = block_size
if (present(n_boot)) nb = n_boot
if (present(seed)) sd = seed
if (any(is_nan(returns))) &
   call qis_error('returns must have no missing values; align the panel first')
n = size(returns, 1)
if (n < 5*bs) call qis_error('need at least '//str(5*bs)//' periods at block_size='//str(bs)// &
   ', got '//str(n))
qq = get_partition_quantiles(q)
if (present(bootstrapped_indices)) then
   if (size(bootstrapped_indices, 1) /= n) call qis_error('bootstrapped_indices must have '// &
      str(n)//' rows')
   indices = bootstrapped_indices
else
   indices = generate_bootstrapped_indices(n, BT_STATIONARY, nb, n, bs, seed=sd)
end if
nb = size(indices, 2)
codes = create_sampled_returns_with_regime_id(returns, benchmark, qq)
est = compute_regime_betas(returns, codes, size(qq) - 1, benchmark, af, min_periods=0)
r%asset_index = est%asset_index
r%beta = est%beta
allocate (draws(size(est%asset_index), size(qq) - 1, nb))
do b = 1, nb
   panel = returns(indices(:, b), :)
   codes = create_sampled_returns_with_regime_id(panel, benchmark, qq)
   est = compute_regime_betas(panel, codes, size(qq) - 1, benchmark, af, min_periods=0)
   draws(:, :, b) = est%beta
end do
allocate (r%beta_se(size(r%asset_index), size(qq) - 1))
do s = 1, size(qq) - 1
   do k = 1, size(r%asset_index)
      r%beta_se(k, s) = nanstd(draws(k, s, :), 1)
   end do
end do
end function compute_regime_betas_bootstrap

end module qis_regime_betas
