! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/contributions.py (Euler risk decompositions on a covariance
! matrix) and the covariance-implied risk methods of qis/portfolio/portfolio_data.py
! (compute_ex_anti_portfolio_vol_implied_by_covar, compute_risk_contributions_implied_by_covar,
! on the covariance date grid, freq=None).
!
! Weights and covariances are aligned arrays: w(n), covar(n, n); dated covariances are stacked as
! covar(n, n, n_dates). An asset with a NaN variance is unavailable on that date.
module qis_risk_contributions
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_timeseries, only: reindex_ffill
use qis_group_exposures, only: group_len, resolve_group_partition, group_partition_sum, &
   aggregate_grouped_data
use qis_df_to_weights, only: df_to_weight_allocation_sum1
implicit none
private
public :: fill_unavailable_unheld, compute_portfolio_risk_contributions, &
   compute_portfolio_risk_contribution_ratios, compute_group_portfolio_risk_contribution_ratios, &
   compute_benchmark_portfolio_risk_contributions, calculate_marginal_active_risk, &
   calculate_active_risk_squared, compute_ex_anti_portfolio_vol_implied_by_covar, &
   compute_risk_contributions_implied_by_covar, quad_form, bilinear_form

contains

function fill_unavailable_unheld(covar, w1, w2) result(c)
! fill_unavailable_unheld: zero the rows and columns of assets with a non-finite variance and a
! zero (or NaN) weight in every supplied weight vector
real(dp), intent(in) :: covar(:, :)
real(dp), intent(in), optional :: w1(:), w2(:)
real(dp) :: c(size(covar, 1), size(covar, 2))
logical :: held(size(covar, 1))
integer :: i
c = covar
held = .false.
if (present(w1)) held = held .or. (merge(0.0_dp, w1, is_nan(w1)) /= 0.0_dp)
if (present(w2)) held = held .or. (merge(0.0_dp, w2, is_nan(w2)) /= 0.0_dp)
do i = 1, size(covar, 1)
   if (.not. is_finite(covar(i, i)) .and. .not. held(i)) then
      c(i, :) = 0.0_dp
      c(:, i) = 0.0_dp
   end if
end do
end function fill_unavailable_unheld

pure real(dp) function quad_form(w, covar)
! w' covar w
real(dp), intent(in) :: w(:), covar(:, :)
quad_form = dot_product(matmul(w, covar), w)
end function quad_form

pure real(dp) function bilinear_form(x, covar, y)
! x' covar y
real(dp), intent(in) :: x(:), covar(:, :), y(:)
bilinear_form = dot_product(matmul(x, covar), y)
end function bilinear_form

function compute_portfolio_risk_contributions(w, covar) result(rc)
! compute_portfolio_risk_contributions: rc_i = w_i (covar w)_i / sqrt(w' covar w); zeros for a
! non-positive variance, NaN when a held asset has no covariance
real(dp), intent(in) :: w(:), covar(:, :)
real(dp) :: rc(size(w))
real(dp) :: c(size(w), size(w)), pvar
if (size(covar, 1) /= size(w) .or. size(covar, 2) /= size(w)) call qis_error('covar and w dimensions differ')
c = fill_unavailable_unheld(covar, w)
pvar = quad_form(w, c)
if (pvar <= 0.0_dp) then
   rc = 0.0_dp
   return
end if
rc = matmul(c, w)*w/sqrt(pvar)
end function compute_portfolio_risk_contributions

function compute_portfolio_risk_contribution_ratios(weights, covar) result(r)
! compute_portfolio_risk_contribution_ratios: Euler contributions divided by portfolio vol
real(dp), intent(in) :: weights(:), covar(:, :)
real(dp) :: r(size(weights))
real(dp) :: c(size(weights), size(weights)), pvar
c = fill_unavailable_unheld(covar, weights)
pvar = quad_form(weights, c)
if (pvar <= 0.0_dp) then
   r = 0.0_dp
   return
end if
r = compute_portfolio_risk_contributions(weights, c)/sqrt(pvar)
end function compute_portfolio_risk_contribution_ratios

function compute_group_portfolio_risk_contribution_ratios(weights, covar, group_data, &
   group_names, lookthrough_matrix, lookthrough_groups) result(r)
! compute_group_portfolio_risk_contribution_ratios: normalised contributions summed over a
! complete partition (labels, optionally overridden by look-through fractions)
real(dp), intent(in) :: weights(:), covar(:, :)
character(len=*), intent(in), optional :: group_data(:)
character(len=group_len), allocatable, intent(out) :: group_names(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
real(dp), allocatable :: r(:)
real(dp), allocatable :: partition(:, :)
real(dp) :: contributions(size(weights))
call resolve_group_partition(group_data, partition, group_names, lookthrough_matrix, lookthrough_groups)
contributions = compute_portfolio_risk_contribution_ratios(weights, covar)
! categorical groups sum with min_count=1, look-through fractions with skipna=False
r = group_partition_sum(contributions, partition, skipna=.not. present(lookthrough_matrix))
end function compute_group_portfolio_risk_contribution_ratios

function compute_benchmark_portfolio_risk_contributions(w_portfolio, w_benchmark, covar, &
   is_independent_risk) result(rc)
! compute_benchmark_portfolio_risk_contributions: Euler contributions of the active weights
! to tracking error, or standalone |d_i| sigma_i with is_independent_risk
real(dp), intent(in) :: w_portfolio(:), w_benchmark(:), covar(:, :)
logical, intent(in), optional :: is_independent_risk
real(dp) :: rc(size(w_portfolio))
real(dp) :: d(size(w_portfolio)), c(size(w_portfolio), size(w_portfolio))
integer :: i
logical :: ind
if (size(w_benchmark) /= size(w_portfolio) .or. size(covar, 1) /= size(w_portfolio)) &
   call qis_error('weights and covar dimensions differ')
ind = .false.
if (present(is_independent_risk)) ind = is_independent_risk
d = w_portfolio - w_benchmark
c = fill_unavailable_unheld(covar, d)
if (ind) then
   do i = 1, size(d)
      rc(i) = abs(d(i))*sqrt(c(i, i))
   end do
else
   rc = compute_portfolio_risk_contributions(d, c)
end if
end function compute_benchmark_portfolio_risk_contributions

subroutine calculate_marginal_active_risk(portfolio_weights, benchmark_weights, asset_betas, &
   factor_covar, idiosyncratic_var, marginal_risk, systematic_marginal, idiosyncratic_marginal)
! calculate_marginal_active_risk: gradient of active variance m = 2 B' F e + 2 Psi d, with
! asset_betas(K, N) one row per factor
real(dp), intent(in) :: portfolio_weights(:), benchmark_weights(:), asset_betas(:, :), &
   factor_covar(:, :), idiosyncratic_var(:)
real(dp), intent(out) :: marginal_risk(:), systematic_marginal(:), idiosyncratic_marginal(:)
real(dp) :: active_exposures(size(asset_betas, 1)), fe(size(asset_betas, 1)), &
   d(size(portfolio_weights))
integer :: i
active_exposures = matmul(asset_betas, portfolio_weights) - matmul(asset_betas, benchmark_weights)
d = portfolio_weights - benchmark_weights
fe = matmul(factor_covar, active_exposures)
do i = 1, size(d)
   systematic_marginal(i) = 2.0_dp*dot_product(asset_betas(:, i), fe)
   idiosyncratic_marginal(i) = 2.0_dp*idiosyncratic_var(i)*d(i)
   marginal_risk(i) = systematic_marginal(i) + idiosyncratic_marginal(i)
end do
end subroutine calculate_marginal_active_risk

real(dp) function calculate_active_risk_squared(portfolio_weights, benchmark_weights, &
   asset_betas, factor_covar, idiosyncratic_var) result(te2)
! calculate_active_risk_squared: TE^2 = e' F e + d' Psi d with e = B d
real(dp), intent(in) :: portfolio_weights(:), benchmark_weights(:), asset_betas(:, :), &
   factor_covar(:, :), idiosyncratic_var(:)
real(dp) :: e(size(asset_betas, 1)), d(size(portfolio_weights))
e = matmul(asset_betas, portfolio_weights) - matmul(asset_betas, benchmark_weights)
d = portfolio_weights - benchmark_weights
te2 = quad_form(e, factor_covar) + sum(d*idiosyncratic_var*d)
end function calculate_active_risk_squared

function weights_asof(weight_dates, weights, covar_dates) result(w)
! weights selected as of each covariance date (ffill), zero before the first and for NaN
integer, intent(in) :: weight_dates(:), covar_dates(:)
real(dp), intent(in) :: weights(:, :)
real(dp), allocatable :: w(:, :)
w = reindex_ffill(weight_dates, weights, covar_dates)
where (is_nan(w)) w = 0.0_dp
end function weights_asof

function compute_ex_anti_portfolio_vol_implied_by_covar(weight_dates, weights, covar_dates, &
   covar) result(vol)
! PortfolioData.compute_ex_anti_portfolio_vol_implied_by_covar (freq=None): sqrt(w' covar w)
! on each covariance date with the weights as of that date
integer, intent(in) :: weight_dates(:), covar_dates(:)
real(dp), intent(in) :: weights(:, :), covar(:, :, :)
real(dp) :: vol(size(covar_dates))
real(dp), allocatable :: w(:, :)
integer :: k
w = weights_asof(weight_dates, weights, covar_dates)
do k = 1, size(covar_dates)
   vol(k) = sqrt(quad_form(w(k, :), fill_unavailable_unheld(covar(:, :, k), w(k, :))))
end do
end function compute_ex_anti_portfolio_vol_implied_by_covar

function compute_risk_contributions_implied_by_covar(weight_dates, weights, covar_dates, covar, &
   partition, normalise) result(rc)
! PortfolioData.compute_risk_contributions_implied_by_covar (freq=None): Euler contributions on
! each covariance date, optionally summed by a group partition and normalised to shares;
! unknown risk stays NaN
integer, intent(in) :: weight_dates(:), covar_dates(:)
real(dp), intent(in) :: weights(:, :), covar(:, :, :)
real(dp), intent(in), optional :: partition(:, :)
logical, intent(in), optional :: normalise
real(dp), allocatable :: rc(:, :)
real(dp), allocatable :: w(:, :), r(:, :)
logical :: unknown(size(covar_dates)), norm
integer :: k
norm = .false.
if (present(normalise)) norm = normalise
w = weights_asof(weight_dates, weights, covar_dates)
allocate (r(size(covar_dates), size(weights, 2)))
do k = 1, size(covar_dates)
   r(k, :) = compute_portfolio_risk_contributions(w(k, :), covar(:, :, k))
   unknown(k) = all(is_nan(r(k, :)))
   if (unknown(k) .and. (present(partition) .or. norm)) r(k, :) = 0.0_dp
end do
if (present(partition)) then
   rc = aggregate_grouped_data(r, partition)
else
   rc = r
end if
if (norm) rc = df_to_weight_allocation_sum1(rc)
if (present(partition) .or. norm) then
   do k = 1, size(covar_dates)
      if (unknown(k)) rc(k, :) = nan()
   end do
end if
end function compute_risk_contributions_implied_by_covar

end module qis_risk_contributions
