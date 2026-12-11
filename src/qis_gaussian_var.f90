! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/gaussian_var.py: zero-drift linear Gaussian Monte Carlo VaR of a
! portfolio and its benchmark from a supplied covariance, with ex-ante beta and tracking error.
!
! numpy's default_rng cannot be reproduced, so the antithetic draws come either from the qis_stats
! generator (seeded with random_seed) or are supplied by the caller (e.g. exported from Python).
module qis_gaussian_var
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_stats, only: norm_ppf, rng_seed, rng_normal
use qis_np_ops, only: quantile
use qis_linalg, only: sym_eig
use qis_risk_contributions, only: fill_unavailable_unheld, bilinear_form
use qis_risk_model, only: risk_model_t, risk_model_new, compute_tre_at_date, &
   compute_benchmark_beta_at_date
implicit none
private
public :: gaussian_var_spec_t, gaussian_var_spec_new, gaussian_monte_carlo_t, &
   gaussian_monte_carlo_new, gaussian_monte_carlo_var, gaussian_portfolio_risk_t, &
   compute_gaussian_portfolio_risk

type :: gaussian_var_spec_t
   ! GaussianVarSpec
   real(dp) :: confidence = 0.99_dp
   real(dp) :: horizon_years = 1.0_dp
   integer :: simulations = 500000
   integer :: random_seed = 0
end type gaussian_var_spec_t

type :: gaussian_monte_carlo_t
   ! GaussianMonteCarlo: antithetic draws (simulations, 2) and the benchmark loss quantile
   type(gaussian_var_spec_t) :: spec
   real(dp), allocatable :: draws(:, :)
   real(dp) :: benchmark_quantile = 0.0_dp
end type gaussian_monte_carlo_t

type :: gaussian_portfolio_risk_t
   ! dictionary returned by compute_gaussian_portfolio_risk
   real(dp) :: portfolio_var, benchmark_var, var_ratio, ex_ante_beta, tracking_error, &
      portfolio_volatility, benchmark_volatility, analytical_var, mc_relative_error
end type gaussian_portfolio_risk_t

contains

function gaussian_var_spec_new(confidence, horizon_years, simulations, random_seed) result(spec)
! GaussianVarSpec.__post_init__ validation
real(dp), intent(in), optional :: confidence, horizon_years
integer, intent(in), optional :: simulations, random_seed
type(gaussian_var_spec_t) :: spec
if (present(confidence)) spec%confidence = confidence
if (present(horizon_years)) spec%horizon_years = horizon_years
if (present(simulations)) spec%simulations = simulations
if (present(random_seed)) spec%random_seed = random_seed
if (.not. (spec%confidence > 0.5_dp .and. spec%confidence < 1.0_dp)) &
   call qis_error('confidence must lie strictly between 0.5 and 1')
if (.not. is_finite(spec%horizon_years) .or. spec%horizon_years <= 0.0_dp) &
   call qis_error('horizon_years must be finite and positive')
if (spec%simulations < 1000 .or. mod(spec%simulations, 2) /= 0) &
   call qis_error('simulations must be an even integer of at least 1000')
end function gaussian_var_spec_new

function gaussian_monte_carlo_new(spec, draws) result(mc)
! GaussianMonteCarlo.__init__: draws(simulations/2, 2) standard normals, completed by their
! negatives; generated from spec%random_seed when not supplied
type(gaussian_var_spec_t), intent(in) :: spec
real(dp), intent(in), optional :: draws(:, :)
type(gaussian_monte_carlo_t) :: mc
integer :: h, i, j
h = spec%simulations/2
mc%spec = spec
allocate (mc%draws(2*h, 2))
if (present(draws)) then
   if (size(draws, 1) /= h .or. size(draws, 2) /= 2) call qis_error('draws must have shape (simulations/2, 2)')
   mc%draws(1:h, :) = draws
else
   call rng_seed(spec%random_seed)
   do i = 1, h
      do j = 1, 2
         mc%draws(i, j) = rng_normal()
      end do
   end do
end if
mc%draws(h + 1:, :) = -mc%draws(1:h, :)
mc%benchmark_quantile = quantile(-mc%draws(:, 1), spec%confidence)
end function gaussian_monte_carlo_new

subroutine gaussian_monte_carlo_var(mc, portfolio_variance, benchmark_variance, cross_covariance, &
   portfolio_var, benchmark_var)
! GaussianMonteCarlo.var: loss-positive portfolio and benchmark VaR over the horizon
type(gaussian_monte_carlo_t), intent(in) :: mc
real(dp), intent(in) :: portfolio_variance, benchmark_variance, cross_covariance
real(dp), intent(out) :: portfolio_var, benchmark_var
real(dp) :: moments(2, 2), ev(2), evec(2, 2), scale, pvar, bvar, root_h, bvol, loading, resid
real(dp), allocatable :: losses(:)
moments = reshape([portfolio_variance, cross_covariance, cross_covariance, benchmark_variance], [2, 2])
if (.not. all(is_finite(moments))) call qis_error('Monte Carlo requires finite portfolio/benchmark covariance')
scale = max(maxval(abs(moments)), tiny(1.0_dp))
call sym_eig(moments, ev, evec, ascending=.true.)
if (ev(1) < -1.0e-10_dp*scale) call qis_error('portfolio/benchmark covariance is not positive semidefinite')
pvar = max(portfolio_variance, 0.0_dp)
bvar = max(benchmark_variance, 0.0_dp)
root_h = sqrt(mc%spec%horizon_years)
bvol = sqrt(bvar)
if (bvar > 0.0_dp) then
   loading = cross_covariance/bvol
   resid = pvar - loading*loading
   if (resid < -1.0e-10_dp*scale) call qis_error('negative conditional portfolio variance')
   if (abs(resid) <= 1.0e-12_dp*scale) resid = 0.0_dp
   losses = -(loading*mc%draws(:, 1) + sqrt(max(resid, 0.0_dp))*mc%draws(:, 2))
else
   losses = -sqrt(pvar)*mc%draws(:, 2)
end if
portfolio_var = quantile(losses, mc%spec%confidence)*root_h
benchmark_var = mc%benchmark_quantile*bvol*root_h
end subroutine gaussian_monte_carlo_var

function compute_gaussian_portfolio_risk(covariance, portfolio_weights, benchmark_weights, &
   simulation, date) result(r)
! compute_gaussian_portfolio_risk: Monte Carlo VaRs, ex-ante beta, tracking error, volatilities
! and the closed-form VaR from an aligned covariance
real(dp), intent(in) :: covariance(:, :), portfolio_weights(:), benchmark_weights(:)
type(gaussian_monte_carlo_t), intent(in) :: simulation
integer, intent(in), optional :: date
type(gaussian_portfolio_risk_t) :: r
type(risk_model_t) :: rm
real(dp) :: c(size(covariance, 1), size(covariance, 2)), zero(size(portfolio_weights)), cross
real(dp) :: c3(size(covariance, 1), size(covariance, 2), 1)
integer :: d
if (.not. all(is_finite(portfolio_weights)) .or. .not. all(is_finite(benchmark_weights))) &
   call qis_error('weights must be finite')
d = 0
if (present(date)) d = date
c = fill_unavailable_unheld(covariance, portfolio_weights, benchmark_weights)
c3(:, :, 1) = c
rm = risk_model_new([d], c3)
zero = 0.0_dp
r%portfolio_volatility = compute_tre_at_date(rm, zero, portfolio_weights, d)
r%benchmark_volatility = compute_tre_at_date(rm, zero, benchmark_weights, d)
cross = bilinear_form(portfolio_weights, c, benchmark_weights)
call gaussian_monte_carlo_var(simulation, r%portfolio_volatility**2, r%benchmark_volatility**2, &
   cross, r%portfolio_var, r%benchmark_var)
r%analytical_var = norm_ppf(simulation%spec%confidence)*r%portfolio_volatility* &
   sqrt(simulation%spec%horizon_years)
if (r%benchmark_var > 0.0_dp) then
   r%var_ratio = r%portfolio_var/r%benchmark_var
else
   r%var_ratio = nan()
end if
if (r%benchmark_volatility > 0.0_dp) then
   r%ex_ante_beta = compute_benchmark_beta_at_date(rm, benchmark_weights, portfolio_weights, d)
else
   r%ex_ante_beta = nan()
end if
r%tracking_error = compute_tre_at_date(rm, benchmark_weights, portfolio_weights, d)
if (r%analytical_var > 0.0_dp) then
   r%mc_relative_error = r%portfolio_var/r%analytical_var - 1.0_dp
else
   r%mc_relative_error = 0.0_dp
end if
end function compute_gaussian_portfolio_risk

end module qis_gaussian_var
