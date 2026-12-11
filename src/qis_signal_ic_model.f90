! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/signal_ic_model.py: Gaussian moments of a portfolio with positions
! proportional to formation signals (equal-correlation model with timing / selection legs,
! general covariance model, large-universe Sharpe limit, expected rank IC, serial AR(1) model).
module qis_signal_ic_model
use qis_kinds, only: dp, nan, pi, is_finite, qis_error, pos_inf, neg_inf
use qis_linalg, only: sym_eig
implicit none
private
public :: signal_moments_t, signal_portfolio_model_t, moments_sharpe, &
   compute_signal_effective_breadth, compute_signal_portfolio, compute_signal_sharpe_limit, &
   compute_gaussian_signal_moments, compute_expected_dated_rank_ic, &
   compute_signal_pnl_autocorrelation, compute_signal_variance_ratio

type :: signal_moments_t
   ! SignalPortfolioMoments: population mean and variance of the signal portfolio return
   real(dp) :: mean = 0.0_dp, variance = 0.0_dp
end type signal_moments_t

type :: signal_portfolio_model_t
   ! SignalPortfolioModel
   type(signal_moments_t) :: portfolio, timing, selection, active
   real(dp) :: effective_breadth = 0.0_dp, timing_correlation = 0.0_dp, &
      selection_correlation = 0.0_dp
end type signal_portfolio_model_t

contains

real(dp) function moments_sharpe(m, periods_per_year, variance_ratio) result(sr)
! SignalPortfolioMoments.sharpe
type(signal_moments_t), intent(in) :: m
real(dp), intent(in), optional :: periods_per_year, variance_ratio
real(dp) :: ppy, vr
ppy = 1.0_dp; vr = 1.0_dp
if (present(periods_per_year)) ppy = periods_per_year
if (present(variance_ratio)) vr = variance_ratio
if (.not. is_finite(ppy) .or. ppy <= 0.0_dp) call qis_error('periods_per_year must be finite and positive')
if (.not. is_finite(vr) .or. vr <= 0.0_dp) call qis_error('variance_ratio must be finite and positive')
if (m%variance == 0.0_dp) then
   sr = nan()
else
   sr = m%mean/sqrt(m%variance)*sqrt(ppy/vr)
end if
end function moments_sharpe

subroutine check_correlations(values)
real(dp), intent(in) :: values(:)
if (any(.not. (values >= -1.0_dp .and. values <= 1.0_dp))) &
   call qis_error('correlations must be finite and in [-1, 1]')
end subroutine check_correlations

real(dp) function mode_correlation(cov, var_s, var_r) result(c)
! _mode_correlation
real(dp), intent(in) :: cov, var_s, var_r
real(dp) :: bound
bound = sqrt(var_s)*sqrt(var_r)
if (abs(cov) > bound*(1.0_dp + 8.0_dp*epsilon(1.0_dp))) &
   call qis_error('signal and return correlations give an inadmissible covariance block')
if (bound /= 0.0_dp) then
   c = max(-1.0_dp, min(1.0_dp, cov/bound))
else
   c = nan()
end if
end function mode_correlation

real(dp) function common_eigenvalue(others, rho) result(e)
! _common_eigenvalue: 1 + (N-1) rho, stable near its lower bound
integer, intent(in) :: others
real(dp), intent(in) :: rho
real(dp) :: lower
if (others /= 0 .and. rho < 0.0_dp) then
   lower = -1.0_dp/others
   if (rho < lower) call qis_error('pairwise correlation below the equal-correlation lower bound')
   e = others*(rho - lower)
else
   e = 1.0_dp + others*rho
end if
end function common_eigenvalue

real(dp) function compute_signal_effective_breadth(n_assets, mean_correlation_product) result(b)
! compute_signal_effective_breadth: N / (1 + (N-1) mean_correlation_product)
integer, intent(in) :: n_assets
real(dp), intent(in) :: mean_correlation_product
real(dp) :: d
if (n_assets < 1) call qis_error('n_assets must be an integer >= 1')
call check_correlations([mean_correlation_product])
d = common_eigenvalue(n_assets - 1, mean_correlation_product)
if (d > 0.0_dp) then
   b = n_assets/d
else
   b = nan()
end if
end function compute_signal_effective_breadth

function compute_signal_portfolio(n_assets, rho_s, rho_r, ic, cross_ic, signal_mean, &
   return_mean) result(model)
! compute_signal_portfolio: equal-correlation Gaussian portfolio and its legs
integer, intent(in) :: n_assets
real(dp), intent(in) :: rho_s, rho_r, ic
real(dp), intent(in), optional :: cross_ic, signal_mean, return_mean
type(signal_portfolio_model_t) :: model
real(dp) :: cic, ms, mr, vs, vr, cov, rounding, spread, fraction, timing_var, linear_var, &
   static_mean
integer :: others
cic = 0.0_dp; ms = 0.0_dp; mr = 0.0_dp
if (present(cross_ic)) cic = cross_ic
if (present(signal_mean)) ms = signal_mean
if (present(return_mean)) mr = return_mean
if (n_assets < 1) call qis_error('n_assets must be an integer >= 1')
call check_correlations([rho_s, rho_r, ic, cic])
if (.not. (is_finite(ms) .and. is_finite(mr))) call qis_error('signal_mean and return_mean must be finite')
others = n_assets - 1
vs = common_eigenvalue(others, rho_s)/n_assets
vr = common_eigenvalue(others, rho_r)/n_assets
cov = (ic + others*cic)/n_assets
if (vs == 0.0_dp .or. vr == 0.0_dp) then
   rounding = epsilon(1.0_dp)*(abs(ic) + abs(others*cic))/n_assets
   if (abs(cov) <= rounding) cov = 0.0_dp
end if
model%timing_correlation = mode_correlation(cov, vs, vr)
spread = ic - cic
if (others > 0) then
   model%selection_correlation = mode_correlation(spread, 1.0_dp - rho_s, 1.0_dp - rho_r)
else
   model%selection_correlation = nan()
end if
fraction = real(others, dp)/n_assets
model%selection = signal_moments_t(fraction*spread, fraction/n_assets* &
   ((1.0_dp - rho_s)*(1.0_dp - rho_r) + spread**2))
timing_var = vs*vr + cov**2
model%active = signal_moments_t(ic, timing_var + model%selection%variance + mr**2*vs)
linear_var = ms**2*vr + mr**2*vs + 2.0_dp*ms*mr*cov
static_mean = ms*mr
model%timing = signal_moments_t(cov + static_mean, timing_var + max(0.0_dp, linear_var))
model%portfolio = signal_moments_t(ic + static_mean, model%timing%variance + &
   model%selection%variance)
model%effective_breadth = compute_signal_effective_breadth(n_assets, rho_s*rho_r)
end function compute_signal_portfolio

real(dp) function compute_signal_sharpe_limit(rho_s, rho_r, ic, cross_ic, periods_per_year) &
   result(sr)
! compute_signal_sharpe_limit: large-universe Sharpe of the centred signal portfolio
real(dp), intent(in) :: rho_s, rho_r, ic
real(dp), intent(in), optional :: cross_ic, periods_per_year
real(dp) :: cic, ppy, floor, c
cic = 0.0_dp; ppy = 1.0_dp
if (present(cross_ic)) cic = cross_ic
if (present(periods_per_year)) ppy = periods_per_year
call check_correlations([rho_s, rho_r, ic, cic])
if (min(rho_s, rho_r) < 0.0_dp) call qis_error('large-universe pairwise correlations must be nonnegative')
c = mode_correlation(cic, rho_s, rho_r)
c = mode_correlation(ic - cic, 1.0_dp - rho_s, 1.0_dp - rho_r)
floor = rho_s*rho_r + cic**2
if (.not. is_finite(ppy) .or. ppy <= 0.0_dp) call qis_error('periods_per_year must be finite and positive')
if (floor == 0.0_dp) then
   if (ic > 0.0_dp) then
      sr = pos_inf()
   else if (ic < 0.0_dp) then
      sr = neg_inf()
   else
      sr = 0.0_dp
   end if
else
   sr = sqrt(ppy)*ic/sqrt(floor)
end if
end function compute_signal_sharpe_limit

function compute_gaussian_signal_moments(weights, signal_cov, return_cov, signal_return_cov, &
   signal_mean, return_mean) result(m)
! compute_gaussian_signal_moments: moments of sum_i w_i s_i r_i for jointly Gaussian (s, r)
real(dp), intent(in) :: weights(:), signal_cov(:, :), return_cov(:, :), signal_return_cov(:, :)
real(dp), intent(in), optional :: signal_mean(:), return_mean(:)
type(signal_moments_t) :: m
real(dp) :: ms(size(weights)), mr(size(weights)), joint(2*size(weights), 2*size(weights)), &
   d(2*size(weights)), sc(2*size(weights)), corr(2*size(weights), 2*size(weights)), &
   w2(2*size(weights)), ev(2*size(weights), 2*size(weights)), pc(size(weights), size(weights)), &
   lw(2*size(weights)), variance
integer :: n, i
n = size(weights)
if (n == 0) call qis_error('weights must be nonempty')
ms = 0.0_dp; mr = 0.0_dp
if (present(signal_mean)) ms = signal_mean
if (present(return_mean)) mr = return_mean
if (any(abs(signal_cov - transpose(signal_cov)) > 1.0e-12_dp*abs(transpose(signal_cov))) .or. &
    any(abs(return_cov - transpose(return_cov)) > 1.0e-12_dp*abs(transpose(return_cov)))) &
   call qis_error('signal_cov and return_cov must be symmetric')
joint(1:n, 1:n) = signal_cov
joint(1:n, n + 1:) = signal_return_cov
joint(n + 1:, 1:n) = transpose(signal_return_cov)
joint(n + 1:, n + 1:) = return_cov
do i = 1, 2*n
   d(i) = joint(i, i)
end do
if (any(d < 0.0_dp)) call qis_error('variances must be nonnegative and zero-variance rows must be zero')
do i = 1, 2*n
   if (d(i) == 0.0_dp .and. any(joint(i, :) /= 0.0_dp)) &
      call qis_error('variances must be nonnegative and zero-variance rows must be zero')
end do
sc = sqrt(merge(d, 1.0_dp, d > 0.0_dp))
do i = 1, 2*n
   corr(:, i) = joint(:, i)/sc/sc(i)
end do
call sym_eig(corr, w2, ev, ascending=.true.)
if (w2(1) < -64.0_dp*n*epsilon(1.0_dp)) call qis_error('joint covariance must be positive semidefinite')
pc = signal_cov*return_cov + signal_return_cov*transpose(signal_return_cov)
lw(1:n) = weights*mr
lw(n + 1:) = weights*ms
variance = dot_product(weights, matmul(pc, weights)) + dot_product(lw, matmul(joint, lw))
m%mean = 0.0_dp
do i = 1, n
   m%mean = m%mean + weights(i)*(signal_return_cov(i, i) + ms(i)*mr(i))
end do
m%variance = max(0.0_dp, variance)
end function compute_gaussian_signal_moments

real(dp) function compute_expected_dated_rank_ic(n_assets, selection_correlation) result(e)
! compute_expected_dated_rank_ic: expected Spearman IC of the Gaussian model
integer, intent(in) :: n_assets
real(dp), intent(in) :: selection_correlation
if (n_assets < 2) call qis_error('n_assets must be an integer >= 2')
call check_correlations([selection_correlation])
e = 6.0_dp/(pi*(n_assets + 1))*(asin(selection_correlation) + &
   (n_assets - 2)*asin(selection_correlation/2.0_dp))
end function compute_expected_dated_rank_ic

real(dp) function compute_signal_pnl_autocorrelation(ic, phi, theta, lag) result(rho)
! compute_signal_pnl_autocorrelation: AR(1) signal model
real(dp), intent(in) :: ic, phi, theta
integer, intent(in) :: lag
real(dp) :: innovation, first
if (lag < 0) call qis_error('lag must be an integer >= 0')
call check_correlations([ic, theta])
if (.not. (phi >= 0.0_dp .and. phi < 1.0_dp)) call qis_error('phi must lie in [0, 1)')
if (lag == 0) then
   rho = 1.0_dp
   return
end if
innovation = sqrt((1.0_dp - phi)*(1.0_dp + phi)*(1.0_dp - ic)*(1.0_dp + ic))
first = 2.0_dp*ic*phi*(ic*phi + theta*innovation)/(1.0_dp + ic**2)
rho = first*phi**(2*(lag - 1))
end function compute_signal_pnl_autocorrelation

real(dp) function compute_signal_variance_ratio(ic, phi, theta, horizon) result(vr)
! compute_signal_variance_ratio: horizon variance ratio (long run when horizon is absent)
real(dp), intent(in) :: ic, phi, theta
integer, intent(in), optional :: horizon
real(dp) :: first, gap, a, b, c, lag_sum
integer :: h
first = compute_signal_pnl_autocorrelation(ic, phi, theta, 1)
gap = (1.0_dp - phi)*(1.0_dp + phi)
if (.not. present(horizon)) then
   vr = 1.0_dp + 2.0_dp*first/gap
   return
end if
if (horizon < 1) call qis_error('horizon must be an integer >= 1')
h = horizon
if (h == 1 .or. first == 0.0_dp) then
   vr = 1.0_dp
   return
end if
if (h*gap < 0.001_dp) then
   a = (h - 2)*gap; b = (h - 3)*gap; c = (h - 4)*gap
   lag_sum = (h - 1)/2.0_dp*(1.0_dp - a/3.0_dp*(1.0_dp - b/4.0_dp*(1.0_dp - c/5.0_dp)))
else
   lag_sum = (1.0_dp + expm1(2.0_dp*h*log(phi))/(h*gap))/gap
end if
vr = 1.0_dp + 2.0_dp*first*lag_sum
contains
pure real(dp) function expm1(x)
   ! accurate exp(x) - 1 (Kahan's trick)
   real(dp), intent(in) :: x
   real(dp) :: u
   u = exp(x)
   if (u == 1.0_dp) then
      expm1 = x
   else if (u - 1.0_dp == -1.0_dp) then
      expm1 = -1.0_dp
   else
      expm1 = (u - 1.0_dp)*x/log(u)
   end if
end function expm1
end function compute_signal_variance_ratio

end module qis_signal_ic_model
