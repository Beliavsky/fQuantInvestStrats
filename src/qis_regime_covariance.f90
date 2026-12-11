! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/regimes/covariance.py: the regime-mixture covariance by the law of total
! covariance,
!    Sigma = af [ sum_s p_s beta_s beta_s' S_s - (sum_s p_s beta_s m_s)(sum_s p_s beta_s m_s)' ]
!            + diag(af idio_var),
! the Gaussian-implied regime moments of a benchmark, the empirical regime moments and the
! one-call covariance of a classified panel.
!
! Labelled pandas inputs become arrays in bucket order: betas(n_assets, num_regimes),
! idio_vars(n_assets), benchmark regime means / second moments / probabilities(num_regimes).
! (Label matching and dtype checks of Python have no counterpart; the numeric validations are
! kept and stop via qis_error.) Panels follow qis_regime_partition (x(t, n), regime_id 0-based,
! benchmark column index).
module qis_regime_covariance
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_stats, only: norm_ppf
use qis_regime_partition, only: get_partition_quantiles, get_regime_probabilities, &
   count_unique
use qis_regime_nulls, only: edge_densities
use qis_regime_betas, only: regime_betas_t, compute_regime_betas
implicit none
private
public :: compute_regime_mixture_covar, compute_gaussian_regime_moments, regime_moments_t, &
   compute_sample_regime_moments, compute_regime_mixture_covar_from_sample

! compute_sample_regime_moments output, per regime in bucket order
type :: regime_moments_t
   real(dp), allocatable :: probability(:), mean(:), second_moment(:)
end type regime_moments_t

contains

function compute_regime_mixture_covar(betas, idio_vars, benchmark_regime_means, &
   benchmark_regime_second_moments, af, regime_probs) result(covariance)
! compute_regime_mixture_covar: annualised regime-mixture covariance (n_assets, n_assets).
! regime_probs default: get_regime_probabilities() of the one-sigma cut (three regimes)
real(dp), intent(in) :: betas(:, :), idio_vars(:), benchmark_regime_means(:), &
   benchmark_regime_second_moments(:), af
real(dp), intent(in), optional :: regime_probs(:)
real(dp), allocatable :: covariance(:, :)
real(dp), allocatable :: probs(:), second(:, :), mean_vec(:), bound(:), means(:)
real(dp) :: tol
integer :: na, nr, g, i, j
na = size(betas, 1); nr = size(betas, 2)
if (.not. (is_finite(af) .and. af > 0.0_dp)) call qis_error('af must be finite and positive')
if (nr == 0) call qis_error('betas must have unique assets and nonempty unique regimes')
if (present(regime_probs)) then
   probs = regime_probs
else
   probs = get_regime_probabilities()
end if
if (size(idio_vars) /= na) call qis_error('idio_vars must have unique labels matching betas exactly')
if (size(benchmark_regime_means) /= nr) &
   call qis_error('benchmark_regime_means must have unique labels matching betas exactly')
if (size(benchmark_regime_second_moments) /= nr) &
   call qis_error('benchmark_regime_second_moments must have unique labels matching betas exactly')
if (size(probs) /= nr) call qis_error('regime_probs must have unique labels matching betas exactly')
if (.not. all(is_finite(betas))) call qis_error('betas must contain finite real numeric values')
if (.not. all(is_finite(idio_vars))) &
   call qis_error('idio_vars must contain finite real numeric values')
if (.not. all(is_finite(benchmark_regime_means))) &
   call qis_error('benchmark_regime_means must contain finite real numeric values')
if (.not. all(is_finite(benchmark_regime_second_moments))) &
   call qis_error('benchmark_regime_second_moments must contain finite real numeric values')
if (.not. all(is_finite(probs))) call qis_error('regime_probs must contain finite real numeric values')
if (any(idio_vars < 0.0_dp)) call qis_error('idio_vars must be nonnegative')
tol = 8.0_dp*epsilon(1.0_dp)
if (any(probs < 0.0_dp) .or. any(probs > 1.0_dp) .or. abs(sum(probs) - 1.0_dp) > tol) &
   call qis_error('regime_probs must be in [0, 1] and sum to one')
if (any(benchmark_regime_second_moments < 0.0_dp)) &
   call qis_error('benchmark_regime_second_moments must be nonnegative')
bound = sqrt(benchmark_regime_second_moments)
means = abs(benchmark_regime_means)
if (any(means > bound .and. abs(means - bound) > tol*abs(bound))) &
   call qis_error('benchmark_regime_second_moments are incompatible with the means')
allocate (second(na, na), mean_vec(na))
second = 0.0_dp
mean_vec = 0.0_dp
do g = 1, nr
   do j = 1, na
      do i = 1, na
         second(i, j) = second(i, j) + probs(g)*(betas(i, g)*betas(j, g)) &
            *benchmark_regime_second_moments(g)
      end do
   end do
   mean_vec = mean_vec + probs(g)*betas(:, g)*benchmark_regime_means(g)
end do
allocate (covariance(na, na))
do j = 1, na
   do i = 1, na
      covariance(i, j) = (second(i, j) - mean_vec(i)*mean_vec(j))*af
   end do
   covariance(j, j) = covariance(j, j) + idio_vars(j)*af
end do
if (.not. all(is_finite(covariance))) &
   call qis_error('covariance arithmetic must produce finite values')
end function compute_regime_mixture_covar

subroutine compute_gaussian_regime_moments(benchmark_vol, means, second_moments, &
   benchmark_mean, q)
! compute_gaussian_regime_moments: regime means and second moments of a Gaussian benchmark
! with periodic volatility benchmark_vol and mean benchmark_mean (default 0)
real(dp), intent(in) :: benchmark_vol
real(dp), allocatable, intent(out) :: means(:), second_moments(:)
real(dp), intent(in), optional :: benchmark_mean, q(:)
real(dp), allocatable :: qq(:), probs(:), phi(:), z(:), mean_z(:), second_z(:), variances(:)
real(dp) :: bm
integer :: i, n
bm = 0.0_dp
if (present(benchmark_mean)) bm = benchmark_mean
qq = get_partition_quantiles(q)
n = size(qq)
probs = get_regime_probabilities(qq)
phi = edge_densities(qq)
allocate (z(n))
z = 0.0_dp
do i = 2, n - 1
   if (qq(i) >= 0.5_dp) then
      z(i) = norm_ppf(qq(i))
   else
      z(i) = -norm_ppf(1.0_dp - qq(i))
   end if
end do
mean_z = (phi(1:n - 1) - phi(2:n))/probs
second_z = 1.0_dp + (z(1:n - 1)*phi(1:n - 1) - z(2:n)*phi(2:n))/probs
means = mean_z*benchmark_vol + bm
variances = (second_z - mean_z**2)*benchmark_vol**2
second_moments = variances + means**2
end subroutine compute_gaussian_regime_moments

function compute_sample_regime_moments(x, regime_id, num_regimes, benchmark) result(m)
! compute_sample_regime_moments: empirical frequency, mean and second moment (ddof=0) of the
! benchmark per regime over the classified periods. Errors: no classified period, a
! non-finite classified benchmark return or an empty regime
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: regime_id(:), num_regimes, benchmark
type(regime_moments_t) :: m
real(dp), allocatable :: xb(:), v(:)
integer, allocatable :: codes(:)
integer :: s, nobs
if (benchmark < 1 .or. benchmark > size(x, 2)) &
   call qis_error('sample must contain distinct benchmark and regime columns')
codes = pack(regime_id, regime_id >= 0)
xb = pack(x(:, benchmark), regime_id >= 0)
nobs = size(codes)
if (nobs == 0) call qis_error('sample has no classified observations')
if (.not. all(is_finite(xb))) call qis_error('classified benchmark returns must be finite')
allocate (m%probability(num_regimes), m%mean(num_regimes), m%second_moment(num_regimes))
do s = 1, num_regimes
   v = pack(xb, codes == s - 1)
   if (size(v) == 0) call qis_error('sample contains an empty regime')
   m%probability(s) = real(size(v), dp)/real(nobs, dp)
   m%mean(s) = sum(v)/size(v)
   m%second_moment(s) = sum(v**2)/size(v)
end do
end function compute_sample_regime_moments

function compute_regime_mixture_covar_from_sample(x, regime_id, num_regimes, benchmark, af, &
   betas, idio_vol) result(covariance)
! compute_regime_mixture_covar_from_sample: annualised mixture covariance of one complete
! classified panel; the order is the benchmark first, then the other columns in panel order.
! Without frozen betas the regime betas come from compute_regime_betas (24 periods and two
! distinct benchmark returns per regime needed); frozen betas(n_assets, num_regimes) and the
! annualised idio_vol(n_assets) are given for the non-benchmark columns in panel order
real(dp), intent(in) :: x(:, :), af
integer, intent(in) :: regime_id(:), num_regimes, benchmark
real(dp), intent(in), optional :: betas(:, :), idio_vol(:)
real(dp), allocatable :: covariance(:, :)
type(regime_moments_t) :: mom
type(regime_betas_t) :: est
real(dp), allocatable :: loadings(:, :), iv(:), bf(:, :)
integer, allocatable :: assets(:)
integer :: j, s, na
if (.not. (is_finite(af) .and. af > 0.0_dp)) call qis_error('af must be finite and positive')
mom = compute_sample_regime_moments(x, regime_id, num_regimes, benchmark)
assets = pack([(j, j=1, size(x, 2))], [(j /= benchmark, j=1, size(x, 2))])
na = size(assets)
do j = 1, na
   if (.not. all(is_finite(pack(x(:, assets(j)), regime_id >= 0)))) &
      call qis_error('classified asset returns must form a complete finite sample')
end do
if (present(betas) .neqv. present(idio_vol)) &
   call qis_error('frozen betas need both betas and idio_vol')
if (present(betas)) then
   if (size(betas, 1) /= na .or. size(idio_vol) /= na .or. size(betas, 2) /= num_regimes) &
      call qis_error('betas must have unique labels and exactly the non-benchmark assets')
   bf = betas
   iv = idio_vol
else if (na > 0) then
   do s = 0, num_regimes - 1
      if (count_unique(pack(x(:, benchmark), regime_id == s)) < 2) &
         call qis_error('regime '//str(s)//': need two distinct benchmark returns')
   end do
   est = compute_regime_betas(x, regime_id, num_regimes, benchmark, af)
   bf = est%beta
   iv = est%idio_vol
else
   allocate (bf(0, num_regimes), iv(0))
end if
if (.not. (all(is_finite(bf)) .and. all(is_finite(iv)))) &
   call qis_error('betas must be finite and annual idio_vol nonnegative')
if (any(iv < 0.0_dp)) call qis_error('betas must be finite and annual idio_vol nonnegative')
allocate (loadings(na + 1, num_regimes))
loadings(1, :) = 1.0_dp
loadings(2:, :) = bf
iv = [0.0_dp, iv**2/af]
covariance = compute_regime_mixture_covar(loadings, iv, mom%mean, mom%second_moment, af, &
   mom%probability)
end function compute_regime_mixture_covar_from_sample

end module qis_regime_covariance
