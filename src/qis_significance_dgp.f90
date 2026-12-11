! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/datasets/significance.py: known-target calibration samples for the
! significance tests. Residuals follow e_t = phi e_{t-1} + u_t with innovation covariance
! Q = sigma^2 ((1 - rho) I + rho 11'); independent zero-mean IID factors give responses with a
! population intercept of zero.
!
! Randomness: numpy's SeedSequence / default_rng (PCG64) streams cannot be reproduced. The
! generator therefore accepts the raw draws: independent(nobs + burn_in, num_series + 1) =
! rng.standard_normal or rng.standard_t(tail_df) of the residual stream and
! factor_draws(nobs, factor_count) = standard_normal of the factor stream. Fed with the draws
! recorded from Python it reproduces the qis sample exactly; without them it draws from the
! seedable generator of qis_stats (normal; Student t as normal / sqrt(chi2 / df), the chi2
! from a Marsaglia-Tsang gamma draw).
module qis_significance_dgp
use qis_kinds, only: dp, is_finite, qis_error
use qis_stats, only: rng_seed, rng_normal, rng_uniform
use qis_dates, only: ymd_to_date, days_in_month
implicit none
private
public :: significance_dgp, significance_sample, validate_significance_dgp, &
   innovation_covariance, stationary_covariance, long_run_covariance, &
   generate_significance_sample, SIGNIFICANCE_BURN_IN

integer, parameter :: SIGNIFICANCE_BURN_IN = 1000

! SignificanceDgp; tail_df <= 0 means None (Gaussian)
type :: significance_dgp
   integer :: nobs = 24
   integer :: num_series = 12
   real(dp) :: correlation = 0.0_dp
   real(dp) :: ar_coefficient = 0.0_dp
   real(dp) :: innovation_std = 0.02_dp
   integer :: factor_count = 3
   real(dp) :: tail_df = 0.0_dp
end type significance_dgp

! SignificanceSample; dates are month ends from 1900-01-31 (serial days of qis_dates)
type :: significance_sample
   real(dp), allocatable :: mean_returns(:, :), alpha_returns(:, :), factors(:, :)
   real(dp), allocatable :: loadings(:, :), innovations(:, :)
   integer, allocatable :: dates(:)
   integer :: burn_in = SIGNIFICANCE_BURN_IN
end type significance_sample

contains

subroutine validate_significance_dgp(dgp)
! SignificanceDgp.__post_init__
type(significance_dgp), intent(in) :: dgp
if (dgp%nobs < 24) call qis_error('nobs must be an integer >= 24')
if (dgp%num_series < 1) call qis_error('num_series must be an integer >= 1')
if (dgp%factor_count < 1) call qis_error('factor_count must be an integer >= 1')
if (dgp%factor_count > 6) call qis_error('factor_count must be <= 6')
if (.not. (is_finite(dgp%correlation) .and. is_finite(dgp%ar_coefficient) .and. &
   is_finite(dgp%innovation_std) .and. is_finite(dgp%tail_df))) &
   call qis_error('parameters must be finite and real')
if (.not. (dgp%correlation >= 0.0_dp .and. dgp%correlation < 1.0_dp) .or. &
   abs(dgp%ar_coefficient) > 0.9_dp) &
   call qis_error('require correlation in [0, 1) and |ar_coefficient| <= 0.9')
if (dgp%innovation_std <= 0.0_dp) call qis_error('innovation_std must be positive')
if (dgp%tail_df > 0.0_dp .and. dgp%tail_df <= 4.0_dp) call qis_error('tail_df must exceed four')
end subroutine validate_significance_dgp

function innovation_covariance(dgp) result(q)
! SignificanceDgp.innovation_covariance: sigma^2 ((1 - rho) I + rho)
type(significance_dgp), intent(in) :: dgp
real(dp) :: q(dgp%num_series, dgp%num_series)
integer :: i
q = dgp%correlation
do i = 1, dgp%num_series
   q(i, i) = (1.0_dp - dgp%correlation) + dgp%correlation
end do
q = dgp%innovation_std**2*q
end function innovation_covariance

function stationary_covariance(dgp) result(q)
! SignificanceDgp.stationary_covariance: Q / (1 - phi^2)
type(significance_dgp), intent(in) :: dgp
real(dp) :: q(dgp%num_series, dgp%num_series)
q = innovation_covariance(dgp)/(1.0_dp - dgp%ar_coefficient**2)
end function stationary_covariance

function long_run_covariance(dgp) result(q)
! SignificanceDgp.long_run_covariance: Q / (1 - phi)^2
type(significance_dgp), intent(in) :: dgp
real(dp) :: q(dgp%num_series, dgp%num_series)
q = innovation_covariance(dgp)/(1.0_dp - dgp%ar_coefficient)**2
end function long_run_covariance

real(dp) function rng_gamma(shape) result(g)
! Marsaglia-Tsang gamma(shape, 1) deviate for shape >= 1
real(dp), intent(in) :: shape
real(dp) :: d, c, z, v, u
d = shape - 1.0_dp/3.0_dp
c = 1.0_dp/sqrt(9.0_dp*d)
do
   z = rng_normal()
   v = (1.0_dp + c*z)**3
   if (v <= 0.0_dp) cycle
   u = rng_uniform()
   if (log(u) < 0.5_dp*z*z + d - d*v + d*log(v)) exit
end do
g = d*v
end function rng_gamma

function generate_significance_sample(dgp, seed, independent, factor_draws) result(s)
! generate_significance_sample: zero-mean / zero-intercept calibration sample. independent and
! factor_draws are the raw standard draws of the two Python streams (see the module header)
type(significance_dgp), intent(in) :: dgp
integer, intent(in) :: seed
real(dp), intent(in), optional :: independent(:, :), factor_draws(:, :)
type(significance_sample) :: s
real(dp), allocatable :: ind(:, :), resid(:, :), fd(:, :)
integer :: nt, i, j, y, m
call validate_significance_dgp(dgp)
if (seed < 0) call qis_error('seed must be a nonnegative integer')
nt = dgp%nobs + SIGNIFICANCE_BURN_IN
if (present(independent)) then
   if (size(independent, 1) /= nt .or. size(independent, 2) /= dgp%num_series + 1) &
      call qis_error('independent must have shape (nobs + 1000, num_series + 1)')
   ind = independent
else
   call rng_seed(seed)
   allocate (ind(nt, dgp%num_series + 1))
   do j = 1, size(ind, 2)
      do i = 1, nt
         ind(i, j) = rng_normal()
         if (dgp%tail_df > 0.0_dp) ind(i, j) = ind(i, j)/ &
            sqrt(2.0_dp*rng_gamma(0.5_dp*dgp%tail_df)/dgp%tail_df)
      end do
   end do
end if
if (dgp%tail_df > 0.0_dp) ind = ind*sqrt((dgp%tail_df - 2.0_dp)/dgp%tail_df)
allocate (s%innovations(nt, dgp%num_series))
do j = 1, dgp%num_series
   s%innovations(:, j) = dgp%innovation_std*(sqrt(dgp%correlation)*ind(:, 1) + &
      sqrt(1.0_dp - dgp%correlation)*ind(:, j + 1))
end do
! scipy lfilter([1], [1, -phi]) from a zero state
allocate (resid(nt, dgp%num_series))
resid(1, :) = s%innovations(1, :)
do i = 2, nt
   resid(i, :) = s%innovations(i, :) + dgp%ar_coefficient*resid(i - 1, :)
end do
if (present(factor_draws)) then
   if (size(factor_draws, 1) /= dgp%nobs .or. size(factor_draws, 2) /= dgp%factor_count) &
      call qis_error('factor_draws must have shape (nobs, factor_count)')
   fd = factor_draws
else
   call rng_seed(seed + 7919)
   allocate (fd(dgp%nobs, dgp%factor_count))
   do j = 1, dgp%factor_count
      do i = 1, dgp%nobs
         fd(i, j) = rng_normal()
      end do
   end do
end if
s%factors = fd*0.015_dp
allocate (s%loadings(dgp%factor_count, dgp%num_series))
do j = 1, dgp%num_series
   do i = 1, dgp%factor_count
      s%loadings(i, j) = 0.2_dp + 0.1_dp*real(mod((i - 1) + (j - 1), 7), dp)
   end do
end do
s%mean_returns = resid(SIGNIFICANCE_BURN_IN + 1:, :)
s%alpha_returns = s%mean_returns + matmul(s%factors, s%loadings)
allocate (s%dates(dgp%nobs))
y = 1900; m = 1
do i = 1, dgp%nobs
   s%dates(i) = ymd_to_date(y, m, days_in_month(y, m))
   m = m + 1
   if (m > 12) then
      m = 1; y = y + 1
   end if
end do
s%burn_in = SIGNIFICANCE_BURN_IN
end function generate_significance_sample

end module qis_significance_dgp
