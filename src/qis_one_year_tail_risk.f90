! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/one_year_tail_risk.py: one-year 99% VaR and expected shortfall
! of a strategy and its benchmark from an annual covariance (Gaussian analytic and Monte Carlo)
! and from a block bootstrap of the latest consecutive matched monthly returns.
!
! Assets are aligned across the covariance (n, n), the weights (n) and the monthly simple
! returns (t_m, n). numpy's random streams cannot be reproduced: the Monte Carlo draws and the
! bootstrap block starts can be supplied (mc_draws, bootstrap_start_draws), otherwise they come
! from the qis_stats generator seeded with seed.
module qis_one_year_tail_risk
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_stats, only: norm_ppf, norm_pdf
use qis_dates, only: date_to_ymd
use qis_np_ops, only: quantile
use qis_tail_risk, only: compute_cvar
use qis_bootstrap, only: bootstrap_indices_fixed_block
use qis_gaussian_var, only: gaussian_var_spec_t, gaussian_var_spec_new, gaussian_monte_carlo_t, &
   gaussian_monte_carlo_new, gaussian_portfolio_risk_t, compute_gaussian_portfolio_risk
implicit none
private

type, public :: one_year_tail_risk_t
   ! the table of compute_one_year_tail_risk: rows Gaussian analytic, Gaussian Monte Carlo,
   ! Historical bootstrap; columns strategy_var, strategy_es, benchmark_var, benchmark_es
   real(dp) :: table(3, 4)
   character(len=16) :: currency = ''
   integer :: as_of = 0
   real(dp) :: confidence = 0.99_dp
   integer :: horizon_months = 12
   integer :: block_months = 3              ! bootstrap row only
   integer :: covariance_date(3) = 0        ! 0 = NaT
   logical :: has_covariance_date(3) = .false.
   character(len=96) :: coverage(3) = ''
   integer :: paths(3) = -1                 ! -1 = None
   integer :: seed(3) = -1                  ! -1 = None
   integer :: matched_months = 0
   integer :: sample_start = 0, sample_end = 0   ! 0 = NaT
end type one_year_tail_risk_t

public :: matched_returns, annual_bootstrap_returns, compute_one_year_tail_risk

contains

subroutine matched_returns(dates, returns, weights, as_of, portfolios, sample_dates, reason)
! _matched_returns: portfolio returns (t, 2) of the latest consecutive months on or before
! as_of with all held assets observed; reason is '' when the sample is usable
integer, intent(in) :: dates(:)
real(dp), intent(in) :: returns(:, :), weights(:, :)
integer, intent(in) :: as_of
real(dp), allocatable, intent(out) :: portfolios(:, :)
integer, allocatable, intent(out) :: sample_dates(:)
character(len=*), intent(out) :: reason
integer, allocatable :: rows(:), held(:), periods(:)
logical, allocatable :: ok(:)
integer :: i, j, y, m, d, start
reason = ''
rows = pack([(i, i=1, size(dates))], dates <= as_of)
do i = 2, size(rows)
   if (dates(rows(i)) <= dates(rows(i - 1))) call qis_error('Supply one row per month and unique asset columns')
end do
held = pack([(j, j=1, size(weights, 1))], [(any(weights(j, :) /= 0.0_dp), j=1, size(weights, 1))])
do i = 1, size(rows)
   if (any(.not. is_finite(returns(rows(i), held)) .and. .not. is_nan(returns(rows(i), held)))) &
      call qis_error('Monthly simple returns must be finite or missing')
end do
ok = [(all(.not. is_nan(returns(rows(i), held))), i=1, size(rows))]
rows = pack(rows, ok)
allocate (periods(size(rows)))
do i = 1, size(rows)
   call date_to_ymd(dates(rows(i)), y, m, d)
   periods(i) = 12*y + m
end do
do i = 1, size(rows) - 1
   if (periods(i + 1) == periods(i)) call qis_error('Supply one row per month and unique asset columns')
end do
start = 1
do i = 1, size(rows) - 1
   if (periods(i + 1) - periods(i) /= 1) start = i + 1
end do
rows = rows(start:)
sample_dates = dates(rows)
allocate (portfolios(size(rows), 2))
do i = 1, size(rows)
   portfolios(i, :) = matmul(returns(rows(i), held), weights(held, :))
end do
if (size(rows) < 12) then
   reason = 'Fewer than 12 consecutive matched months.'
else if (any(portfolios < -1.0_dp)) then
   reason = 'A monthly portfolio loss exceeds capital in the supplied history.'
end if
end subroutine matched_returns

function annual_bootstrap_returns(monthly, indices) result(centered)
! _annual_bootstrap_returns: compounded annual returns of the bootstrapped months, centred on
! their mean; indices(12, num_samples) are 1-based rows of monthly
real(dp), intent(in) :: monthly(:, :)
integer, intent(in) :: indices(:, :)
real(dp) :: centered(size(indices, 2), size(monthly, 2))
integer :: s, p
do p = 1, size(monthly, 2)
   do s = 1, size(indices, 2)
      centered(s, p) = product(1.0_dp + monthly(indices(:, s), p)) - 1.0_dp
   end do
   centered(:, p) = centered(:, p) - sum(centered(:, p))/size(indices, 2)
end do
end function annual_bootstrap_returns

function compute_one_year_tail_risk(portfolio_weights, benchmark_weights, as_of, currency, &
   covariance, monthly_dates, monthly_returns, covariance_date, block_months, simulations, seed, &
   mc_draws, bootstrap_start_draws) result(res)
! compute_one_year_tail_risk: Gaussian analytic and Monte Carlo VaR / ES from the annual
! covariance (absent = None) and the historical block-bootstrap VaR / ES of the matched monthly
! returns (absent = None) at confidence 0.99 over 12 months
real(dp), intent(in) :: portfolio_weights(:), benchmark_weights(:)
integer, intent(in) :: as_of
character(len=*), intent(in) :: currency
real(dp), intent(in), optional :: covariance(:, :), monthly_returns(:, :), mc_draws(:, :)
integer, intent(in), optional :: monthly_dates(:), covariance_date, block_months, simulations, &
   seed, bootstrap_start_draws(:)
type(one_year_tail_risk_t) :: res
type(gaussian_var_spec_t) :: spec
type(gaussian_monte_carlo_t) :: mc
type(gaussian_portfolio_risk_t) :: risk
real(dp), allocatable :: weights(:, :), monthly(:, :), centered(:, :)
integer, allocatable :: sdates(:), indices(:, :)
character(len=96) :: reason, gcov
real(dp) :: z, es_mult, var_(2), es(2)
integer :: bm, sims, sd, vintage, j
bm = 3
if (present(block_months)) bm = block_months
sims = 100000
if (present(simulations)) sims = simulations
sd = 0
if (present(seed)) sd = seed
if (len_trim(currency) == 0) call qis_error('Specify the reference currency of the covariance and returns')
if (bm < 1 .or. mod(12, max(bm, 1)) /= 0) call qis_error('block_months must be a positive divisor of 12')
if (sd < 0) call qis_error('seed must be an integer between 0 and 2**32 - 1')
spec = gaussian_var_spec_new(simulations=sims, random_seed=sd)
if (.not. all(is_finite(portfolio_weights)) .or. .not. all(is_finite(benchmark_weights))) &
   call qis_error('Target weights must be finite and uniquely labelled')
allocate (weights(size(portfolio_weights), 2))
weights(:, 1) = portfolio_weights
weights(:, 2) = benchmark_weights
res%table = nan()
res%as_of = as_of
res%currency = adjustl(currency)
call upper(res%currency)
res%confidence = spec%confidence
res%horizon_months = 12
res%block_months = bm
vintage = as_of
if (present(covariance_date)) vintage = covariance_date
if (present(covariance) .and. vintage > as_of) call qis_error('Covariance must be dated on or before as_of')
if (present(covariance)) then
   res%covariance_date(1:2) = vintage
   res%has_covariance_date(1:2) = .true.
end if
gcov = 'No annual covariance available at the as-of date.'
if (present(covariance)) then
   mc = gaussian_monte_carlo_new(spec, mc_draws)
   risk = compute_gaussian_portfolio_risk(covariance, portfolio_weights, benchmark_weights, mc, vintage)
   z = norm_ppf(spec%confidence)
   es_mult = norm_pdf(z)/(1.0_dp - spec%confidence)
   res%table(1, :) = [risk%analytical_var, es_mult*risk%portfolio_volatility, &
      z*risk%benchmark_volatility, es_mult*risk%benchmark_volatility]
   res%table(2, [1, 3]) = [risk%portfolio_var, risk%benchmark_var]
   gcov = 'Annual covariance, zero-drift linear loss.'
end if
if (present(monthly_returns)) then
   call matched_returns(monthly_dates, monthly_returns, weights, as_of, monthly, sdates, reason)
else
   allocate (monthly(0, 2), sdates(0))
   reason = 'Monthly simple asset returns were not supplied.'
end if
res%coverage = [character(len=96) :: gcov, gcov, reason]
if (len_trim(reason) == 0) res%coverage(3) = 'Latest consecutive matched monthly returns.'
res%paths = [-1, merge(sims, 0, present(covariance)), merge(sims, 0, len_trim(reason) == 0)]
res%seed = [-1, merge(sd, -1, present(covariance)), merge(sd, -1, len_trim(reason) == 0)]
res%matched_months = size(monthly, 1)
if (size(sdates) > 0) then
   res%sample_start = minval(sdates)
   res%sample_end = maxval(sdates)
end if
if (len_trim(reason) == 0) then
   indices = bootstrap_indices_fixed_block(size(monthly, 1), num_samples=sims, &
      num_bootstrap_index=12, block_size=bm, seed=sd, start_draws=bootstrap_start_draws)
   centered = annual_bootstrap_returns(monthly, indices)
   do j = 1, 2
      var_(j) = quantile(-centered(:, j), spec%confidence)
   end do
   es = compute_cvar(centered, confidence_level=spec%confidence)
   res%table(3, :) = [var_(1), es(1), var_(2), es(2)]
end if
contains
   subroutine upper(s)
   character(len=*), intent(inout) :: s
   integer :: i
   do i = 1, len(s)
      if (s(i:i) >= 'a' .and. s(i:i) <= 'z') s(i:i) = achar(iachar(s(i:i)) - 32)
   end do
   end subroutine upper
end function compute_one_year_tail_risk

end module qis_one_year_tail_risk
