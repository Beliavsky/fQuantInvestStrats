! compares qis_risk_contributions, qis_risk_model, qis_gaussian_var and qis_stress_testing with
! qis.portfolio.risk (contributions, risk_model, gaussian_var, stress_testing, factor_groups) and the
! covariance-implied risk methods of PortfolioData (python/ref_portfolio.py)
program test_risk
use qis_kinds, only: dp, nan, is_nan
use qis_timeseries, only: tseries, read_csv
use qis_group_exposures, only: group_len, resolve_group_partition, sorted_labels
use qis_risk_contributions
use qis_risk_model
use qis_gaussian_var
use qis_stress_testing
use test_utils
implicit none
character(len=*), parameter :: ref = 'data/ref/portfolio_risk.txt'
character(len=16), parameter :: groups(5) = [character(len=16) :: 'Equity', 'Bonds', 'Commodities', &
   'Credit', 'Equity']
character(len=16), parameter :: risk_groups(5) = [character(len=16) :: 'Equity', 'Bonds', '', 'Credit', 'Equity']
character(len=8), parameter :: lt_names(2) = [character(len=8) :: 'Credit', 'Bonds']
real(dp), allocatable :: covar(:, :, :), fm_cov(:, :, :), fm_load(:, :, :), fm_fcov(:, :, :), fm_res(:, :)
real(dp), allocatable :: wp(:), wb(:), wp0(:), lt(:, :), part(:, :), m(:), ms(:), mi(:), b(:, :)
integer, allocatable :: cdates(:)
character(len=group_len), allocatable :: gn(:)
type(tseries) :: dw, pwh
type(risk_model_t) :: rm, rmf
type(factor_group_spec_t) :: fg(1)
type(gaussian_monte_carlo_t) :: mc
type(gaussian_portfolio_risk_t) :: gr
type(factor_scenario_projection_t) :: proj
type(conditional_scenario_band_t) :: band
type(factor_sensitivity_result_t) :: sens
real(dp) :: zero(5), amounts(5), fcov(3, 3), betas(5, 3), resv(5)
integer :: k

cdates = nint(kv('covar_dates'))
allocate (covar(5, 5, 4), fm_cov(5, 5, 4), fm_load(5, 2, 4), fm_fcov(2, 2, 4), fm_res(5, 4))
do k = 1, 4
   covar(:, :, k) = mat('covar_'//achar(47 + k), 5, 5)
   fm_cov(:, :, k) = mat('fm_cov_'//achar(47 + k), 5, 5)
   fm_load(:, :, k) = mat('fm_load_'//achar(47 + k), 5, 2)
   fm_fcov(:, :, k) = mat('fm_fcov_'//achar(47 + k), 2, 2)
   fm_res(:, k) = kv('fm_res_'//achar(47 + k))
end do
wp = kv('wp'); wb = kv('wb'); wp0 = kv('wp0')
zero = 0.0_dp
allocate (lt(5, 2))
lt = nan()
lt(4, :) = [0.6_dp, 0.4_dp]

! ---------------------------------------------------------------- contributions
call cmpm('fill_unavailable_unheld', fill_unavailable_unheld(covar(:, :, 1), wp0), 'fill_unavail')
call cmp('rc_0', compute_portfolio_risk_contributions(wp0, covar(:, :, 1)), 'rc_0')
call cmp('rc_0_held', compute_portfolio_risk_contributions(wp, covar(:, :, 1)), 'rc_0_held')
call cmp('rc_1', compute_portfolio_risk_contributions(wp, covar(:, :, 2)), 'rc_1')
call cmp('rcr_1', compute_portfolio_risk_contribution_ratios(wp, covar(:, :, 2)), 'rcr_1')
call cmp('rcr_zero', compute_portfolio_risk_contribution_ratios(0.0_dp*wp, covar(:, :, 2)), 'rcr_zero')
call cmp('rcg_1', compute_group_portfolio_risk_contribution_ratios(wp, covar(:, :, 2), groups, gn), 'rcg_1')
call cmp('rcg_lt_1', compute_group_portfolio_risk_contribution_ratios(wp, covar(:, :, 2), groups, gn, &
   lt, lt_names), 'rcg_lt_1')
call check_true('rcg_lt groups', gn(1) == 'Credit' .and. gn(3) == 'Equity' .and. gn(4) == 'Commodities')
call cmp('brc_1', compute_benchmark_portfolio_risk_contributions(wp, wb, covar(:, :, 2)), 'brc_1')
call cmp('brc_ind_1', compute_benchmark_portfolio_risk_contributions(wp, wb, covar(:, :, 2), &
   is_independent_risk=.true.), 'brc_ind_1')
call cmp('brc_0', compute_benchmark_portfolio_risk_contributions(wp0, 0.5_dp*wp0, covar(:, :, 1)), 'brc_0')
allocate (m(5), ms(5), mi(5))
b = transpose(fm_load(:, :, 2))
call calculate_marginal_active_risk(wp, wb, b, fm_fcov(:, :, 2), fm_res(:, 2), m, ms, mi)
call cmp('mar', m, 'mar'); call cmp('mar_sys', ms, 'mar_sys'); call cmp('mar_idio', mi, 'mar_idio')
call cmp('ars', [calculate_active_risk_squared(wp, wb, b, fm_fcov(:, :, 2), fm_res(:, 2))], 'ars')
dw = read_csv('data/ref/portfolio_in_dated_weights.csv')
call cmp('pd ex-ante vol', compute_ex_anti_portfolio_vol_implied_by_covar(dw%dates, dw%x, cdates, covar), &
   'pd_exante_vol')
call cmpm('pd rc', compute_risk_contributions_implied_by_covar(dw%dates, dw%x, cdates, covar), 'pd_rc')
call resolve_group_partition(groups, part, gn, group_order=sorted_labels(groups))
call cmpm('pd rc grouped normalised', compute_risk_contributions_implied_by_covar(dw%dates, dw%x, cdates, &
   covar, partition=part, normalise=.true.), 'pd_rc_grouped_norm')
call resolve_group_partition(groups, part, gn, lt, lt_names)
call cmpm('partition', part, 'partition')

! ---------------------------------------------------------------- risk model
rm = risk_model_new(cdates, covar)
call cmp('tre_0', [compute_tre_at_date(rm, zero, wp0, cdates(1))], 'tre_0')
call cmp('tre_1', [compute_tre_at_date(rm, wb, wp, cdates(2))], 'tre_1')
call cmp('tre_g_1', compute_tre_by_group_at_date(rm, wb, wp, cdates(2), risk_groups, gn), 'tre_g_1')
call check_true('tre_g groups', gn(3) == 'Unassigned' .and. gn(4) == 'Credit')
call cmp('tre_lt_1', compute_tre_by_group_at_date(rm, wb, wp, cdates(2), groups, gn, lt, lt_names), 'tre_lt_1')
call cmp('tre_gl_1', compute_tre_by_group_loadings_at_date(rm, wb, wp, cdates(2), mat('in_group_loadings', 5, 2)), &
   'tre_gl_1')
pwh = read_csv('data/ref/portfolio_in_pw_hist.csv')
call cmp('tre_hist', compute_tre_history(rm, reshape(wb, [1, 5]), pwh%x, portfolio_dates=pwh%dates), 'tre_hist')
call cmpm('tre_hist_g', compute_tre_by_group_history(rm, reshape(wb, [1, 5]), pwh%x, risk_groups, gn, &
   portfolio_dates=pwh%dates), 'tre_hist_g')
call cmp('beta_1', [compute_benchmark_beta_at_date(rm, wb, wp, cdates(2))], 'beta_1')
call cmp('beta_hist', compute_benchmark_beta_history(rm, reshape(wb, [1, 5]), pwh%x, portfolio_dates=pwh%dates), &
   'beta_hist')
call cmp('beta_load_0', compute_benchmark_beta_loadings_at_date(rm, wp0, cdates(1)), 'beta_load_0')
call cmpm('mcte_1', compute_marginal_tre_at_date(rm, wb, wp, cdates(2)), 'mcte_1')
call cmpm('mcte_g_1', compute_marginal_tre_by_group_at_date(rm, wb, wp, cdates(2), risk_groups, gn), 'mcte_g_1')
call cmpm('mcte_lt_1', compute_marginal_tre_by_group_at_date(rm, wb, wp, cdates(2), groups, gn, lt, lt_names), &
   'mcte_lt_1')
call cmpm('mcte_0_unknown', compute_marginal_tre_at_date(rm, zero, wp, cdates(1)), 'mcte_0_unknown')
fg(1) = factor_group_spec_new('FAM', [1, 2], [0.7_dp, 0.3_dp])
rmf = risk_model_new(cdates, fm_cov, fm_load, fm_fcov, fm_res, fg)
call cmp('fm_expo_2', compute_exposures_at_date(rmf, wp, cdates(3)), 'fm_expo_2')
call cmpm('fm_expo_hist', compute_exposures_history(rmf, pwh%x, pwh%dates), 'fm_expo_hist')
call cmp('fm_dec_2', compute_tre_decomposition_at_date(rmf, wb, wp, cdates(3)), 'fm_dec_2')
call cmpm('fm_dec_hist', compute_tre_decomposition_history(rmf, reshape(wb, [1, 5]), pwh%x, &
   portfolio_dates=pwh%dates), 'fm_dec_hist')
call cmpm('fm_mcte_2', compute_marginal_tre_at_date(rmf, wb, wp, cdates(3)), 'fm_mcte_2')
call cmpm('fm_mcte_g_2', compute_marginal_tre_by_group_at_date(rmf, wb, wp, cdates(3), risk_groups, gn), &
   'fm_mcte_g_2')
call cmpm('fm_fgexpo_2', compute_factor_group_exposures_at_date(rmf, wp, cdates(3)), 'fm_fgexpo_2')
call cmp('fm_tre_2', [compute_tre_at_date(rmf, wb, wp, cdates(3))], 'fm_tre_2')

! ---------------------------------------------------------------- gaussian VaR
mc = gaussian_monte_carlo_new(gaussian_var_spec_new(confidence=0.99_dp, horizon_years=0.5_dp, &
   simulations=2000, random_seed=3), mat('mc_draws', 1000, 2))
call cmp('mc benchmark quantile', [mc%benchmark_quantile], 'mc_bq')
gr = compute_gaussian_portfolio_risk(covar(:, :, 2), wp, wb, mc)
call cmp('gaussian risk', gvec(gr), 'gvar')
gr = compute_gaussian_portfolio_risk(covar(:, :, 1), wp0, zero, mc)
call cmp('gaussian risk zero benchmark', gvec(gr), 'gvar_zero_bench')
mc = gaussian_monte_carlo_new(gaussian_var_spec_new(simulations=20000, random_seed=1))
gr = compute_gaussian_portfolio_risk(covar(:, :, 2), wp, wb, mc)
call check_true('own draws mc error < 3%', abs(gr%mc_relative_error) < 0.03_dp)

! ---------------------------------------------------------------- stress testing
fcov = mat('st_fcov', 3, 3); betas = mat('st_betas', 5, 3); resv = kv('st_resv'); amounts = kv('st_amounts')
call cmp('price shock', [price_target_log_shock(100.0_dp, 85.0_dp)], 'st_price_shock')
call cmp('return shock', [return_log_shock(-0.2_dp, 0.8_dp)], 'st_return_shock')
call cmp('duration shock', [duration_log_shock(0.005_dp, 7.0_dp)], 'st_duration_shock')
call cmp('conditional shock', conditional_factor_shock(fcov, [1, 3], [-0.1_dp, 0.02_dp]), 'st_cond_shock')
call cmpm('conditional covariance', conditional_factor_covariance(fcov, [1]), 'st_cond_cov')
proj = project_factor_scenarios(betas, amounts, mat('st_shocks', 2, 3), mat('st_adj', 2, 5))
call cmpm('projection pnl', proj%asset_pnl, 'st_proj_pnl')
call cmpm('projection attribution', proj%factor_attribution, 'st_proj_attr')
call cmpm('projection logs', proj%asset_log_returns, 'st_proj_logs')
band = compute_conditional_scenario_band(fcov, betas, resv, amounts/1000.0_dp, [1, 2], &
   [-0.05_dp, 0.0_dp, 0.04_dp], 0.25_dp, 0.9_dp)
call cmpm('band summary', band%summary, 'st_band_summary')
call cmp('band vols', [band%annual_idio_vol, band%annual_factor_vol, band%annual_total_vol], 'st_band_vols')
call cmpm('band conditional covariance', band%conditional_factor_covariance, 'st_band_ccov')
sens = compute_factor_sensitivity(fcov, betas, resv, amounts, 1000.0_dp, [1], [-0.2_dp, -0.1_dp, 0.1_dp], &
   1.0_dp, 0.95_dp)
call cmpm('sensitivity shocks', sens%factor_log_shocks, 'st_sens_shocks')
call cmpm('sensitivity pnl', sens%projection%asset_pnl, 'st_sens_pnl')
call cmpm('sensitivity attribution', sens%projection%factor_attribution, 'st_sens_attr')
call cmpm('sensitivity summary', sens%band%summary, 'st_sens_summary')
call report('test_risk')

contains

function gvec(r) result(v)
type(gaussian_portfolio_risk_t), intent(in) :: r
real(dp) :: v(9)
v = [r%portfolio_var, r%benchmark_var, r%var_ratio, r%ex_ante_beta, r%tracking_error, &
   r%portfolio_volatility, r%benchmark_volatility, r%analytical_var, r%mc_relative_error]
end function gvec

subroutine cmp(name, got, key)
character(len=*), intent(in) :: name, key
real(dp), intent(in) :: got(:)
call check_close_arr(name, got, kv(key))
end subroutine cmp

subroutine cmpm(name, got, key)
! compare a matrix with a row-major flattened reference
character(len=*), intent(in) :: name, key
real(dp), intent(in) :: got(:, :)
call check_close_arr(name, reshape(transpose(got), [size(got)]), kv(key))
end subroutine cmpm

function mat(key, nr, nc) result(a)
character(len=*), intent(in) :: key
integer, intent(in) :: nr, nc
real(dp) :: a(nr, nc)
a = transpose(reshape(kv(key), [nc, nr]))
end function mat

function kv(key) result(v)
! read the record 'key n v1 ... vn' of the reference text file
character(len=*), intent(in) :: key
real(dp), allocatable :: v(:)
character(len=64) :: k
integer :: u, n, ios
open (newunit=u, file=ref, status='old', action='read')
do
   read (u, *, iostat=ios) k, n
   if (ios /= 0) then
      close (u)
      allocate (v(0))
      call check_true('missing reference record '//key, .false.)
      return
   end if
   if (trim(k) == key) exit
end do
backspace (u)
allocate (v(n))
read (u, *) k, n, v
close (u)
end function kv

end program test_risk
