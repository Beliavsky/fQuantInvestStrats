! compares qis_ex_post_tracking_error, qis_ewm_covar_risk, qis_factor_model and
! qis_covariance_forecast with reference output of the Python qis package written by
! python/ref_factor_risk.py (data/ref/risk_*.txt)
program test_factor_risk
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: ymd_to_date
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_ewm, only: compute_ewm_covar_tensor, compute_ewm_vol, NAN_DEFLATED_FFILL, INIT_X0, &
   INIT_MEAN, MEAN_ADJ_EWMA, MEAN_ADJ_EXPANDING, MEAN_ADJ_NONE
use qis_corr_cov_matrix, only: estimate_rolling_ewma_covar
use qis_risk_model, only: risk_model_t, risk_model_new
use qis_ex_post_tracking_error
use qis_ewm_covar_risk
use qis_factor_model
use qis_covariance_forecast
use qis_one_year_tail_risk
use qis_returns, only: to_returns
use test_utils
implicit none
type(tseries) :: px, ip, bp
type(tseries), allocatable :: panels(:)
type(linear_model_t) :: m, m2, em
type(risk_model_t) :: model
type(covariance_forecast_comparison_t) :: cmpres
real(dp), allocatable :: r(:, :), w(:, :), w3(:, :), w3b(:, :), wm(:, :), diffs(:, :), te(:), &
   ir(:), tt(:, :), it(:, :), pv(:, :), av(:, :), fa(:, :), er(:, :), c(:, :), ca(:), &
   xt(:, :, :), res0(:, :), fr(:, :), fri(:, :), frc(:, :), fpv(:, :), betas(:, :), &
   o1(:, :), o2(:, :), o3(:, :), o4(:, :), o5(:, :), o6(:, :), cv(:, :, :), covar(:, :, :), &
   h(:, :, :), real_r(:, :), fcast(:, :, :), pnav(:)
integer, allocatable :: dts(:), wm_dates(:), rows(:), cdates(:), hd(:), ends(:), origins(:)
character(len=group_name_len), allocatable :: names(:)
character(len=2), parameter :: gd(5) = ['Eq', 'Bd', 'Cm', 'Bd', 'Eq']
integer :: nt, n, i, j, k

px = read_csv('data/prices.csv')
nt = size(px%x, 1)
n = size(px%x, 2)
allocate (r(nt, n), w(nt, n), w3b(nt, 3))
r(1, :) = nan()
r(2:, :) = log(px%x(2:, :)) - log(px%x(1:nt - 1, :))
do j = 1, n
   do i = 1, nt
      w(i, j) = 0.2_dp + 0.1_dp*sin((i - 1)/50.0_dp + (j - 1))
   end do
end do
do j = 1, 3
   do i = 1, nt
      w3b(i, j) = 0.3_dp + 0.05_dp*cos((i - 1)/30.0_dp + (j - 1))
   end do
end do
w3 = w(:, 3:5)
wm = w3(1::21, :)
wm_dates = px%dates(1::21)

! ================================================================ ex_post_tracking_error
pnav = 0.6_dp*px%x(:, 1) + 0.4_dp*px%x(:, 2)
call compute_ewma_realised_tracking_error(px%dates, pnav, px%x(:, 1), dts, te)
call cmp_dates('te_me_dates', dts)
call cmp1('te_me', te)
call compute_ewma_realised_tracking_error(px%dates, pnav, px%x(:, 3), dts, te, ewma_span=26, &
   freq='W-FRI', is_log_returns=.true.)
call cmp_dates('te_w_dates', dts)
call cmp1('te_w', te)
call compute_ewma_realised_tracking_error(px%dates, pnav, px%x(:, 1), dts, te, ewma_span=12, &
   freq='QE')
call cmp_dates('te_q_dates', dts)
call cmp1('te_q', te)
allocate (diffs(nt, n))
do j = 1, n
   diffs(:, j) = r(:, j) - r(:, 1)
end do
deallocate (te)
allocate (te(n), ir(n))
call compute_te_ir_errors(px%dates, diffs, te, ir)
call cmp1('teir_te', te)
call cmp1('teir_ir', ir)
allocate (panels(2))
panels(1) = ts_new(px%dates, diffs(:, 2:3))
panels(2) = ts_new(px%dates(1001:), diffs(1001:, 2:3))
call compute_info_ratio_table(panels, tt, it)
call cmp('irtab_te', tt)
call cmp('irtab_ir', it)

! ================================================================ ewm_covar_risk
call cmp1('limit', limit_weights_to_max_var_limit([0.5_dp, -0.8_dp, 0.02_dp, -0.01_dp, 0.0_dp], &
   [0.2_dp, 0.15_dp, 0.3_dp, 0.1_dp, 0.25_dp]))
call cmp1('limit2', limit_weights_to_max_var_limit([0.5_dp, -0.8_dp, 0.02_dp, -0.01_dp, 0.0_dp], &
   [0.2_dp, 0.15_dp, 0.3_dp, 0.1_dp, 0.25_dp], max_var_limit_bp=[100.0_dp, 300.0_dp, 5.0_dp, &
   5.0_dp, 5.0_dp], annualization_factor=52.0_dp))
call cmp1('pvol_def', compute_portfolio_vol(r, w), 7)
call cmp1('pvol_opt', compute_portfolio_vol(r, w, span=30.0_dp, mean_adj_type=MEAN_ADJ_EWMA, &
   annualize=.true., is_return_vol=.false., weight_lag=0, dates=px%dates), 7)
call cmp1('pvol_opt2', compute_portfolio_vol(r, w, ewm_lambda=0.97_dp, &
   mean_adj_type=MEAN_ADJ_EXPANDING, init_type=INIT_X0, nan_backfill=NAN_DEFLATED_FFILL, &
   annualize=.true., annualization_factor=12.0_dp, weight_lag=3), 7)
block
   real(dp) :: eye(n, n)
   eye = 0.0_dp
   do k = 1, n
      eye(k, k) = 1.0e-4_dp
   end do
   call cmp1('pvar_np', compute_portfolio_var_np(r, w, span=20.0_dp, covar0=eye), 7)
end block
call cmp('evar_np', compute_ewm_var_np(merge(0.0_dp, r, is_nan(r)), 0.9_dp), 7)
call compute_portfolio_correlated_var_by_groups(px, px%dates, w, dts, pv, names, group_data=gd)
call cmp('cvar_g', pv, 7)
call compute_portfolio_correlated_var_by_groups(px, px%dates, w, dts, pv, names, group_data=gd, &
   group_order=['Eq', 'Cm'], total_column='', freq='W-WED', vol_span=10.0_dp, &
   mean_adj_type=MEAN_ADJ_EWMA, start_date=ymd_to_date(2018, 1, 1), end_date=ymd_to_date(2023, 6, 30))
call cmp_dates('cvar_w_dates', dts)
call cmp('cvar_w', pv)
call compute_portfolio_correlated_var_by_groups(px, px%dates, w, dts, pv, names)
call cmp('cvar_nog', pv, 7)
call compute_portfolio_independent_var_by_ac(px, px%dates, w, dts, pv, av, names, group_data=gd)
call cmp('ivar_i', pv, 7)
call cmp('ivar_a', av, 7)
call compute_portfolio_independent_var_by_ac(px, px%dates, w, dts, pv, av, names, group_data=gd, &
   group_order=['Cm'], total_column='All', freq='W-WED', vol_span=8.0_dp, &
   mean_adj_type=MEAN_ADJ_EWMA, start_date=ymd_to_date(2018, 1, 1), end_date=ymd_to_date(2023, 6, 30))
call cmp_dates('ivar_w_dates', dts)
call cmp('ivar_w_i', pv)
call cmp('ivar_w_a', av)
call compute_portfolio_independent_var_by_ac(px, px%dates, w, dts, pv, av, names, vol_span=0.0_dp)
call cmp('ivar_n_i', pv, 7)
call cmp('ivar_n_a', av, 7)

! ================================================================ factor model
m = linear_model_new(px%dates, r(:, 1:2), r(:, 3:5))
call ewm_linear_model_fit(m)
call cmp('fit_def', flat(m%loadings), 7)
m2 = linear_model_new(px%dates, r(:, 1:2), r(:, 3:5))
call ewm_linear_model_fit(m2, span=-1.0_dp, ewm_lambda=0.97_dp, is_x_correlated=.false., &
   mean_adj_type=MEAN_ADJ_EWMA, init_type=INIT_MEAN, warmup_period=10)
call cmp('fit_opt', flat(m2%loadings), 7)
call cmp('load_at', get_loadings_at_date(m, ymd_to_date(2020, 6, 15)))
call cmp('agg_exp', compute_agg_factor_exposures(m, wm_dates, wm), 7)
call cmp('asset_betas', get_asset_factor_betas(m, asset=2), 7)
call cmp('asset_attr', get_asset_factor_attribution(m, asset=3), 7)
call get_factor_alpha(m, fa, er)
call cmp('alpha1', fa, 7)
call cmp('explained1', er, 7)
call get_factor_alpha(m, fa, er, lag=0, span=20.0_dp)
call cmp('alpha0', fa, 7)
call cmp('explained0', er, 7)
call cmp('ewm_r2', get_model_ewm_r2(m), 7)
call cmp('ewm_r2_b', get_model_ewm_r2(m, span=26.0_dp, lag=1), 7)
allocate (c(3, 3), ca(3))
call get_model_residuals_corrs(m, c, ca)
call cmp('res_corr', c)
call cmp1('res_avg', ca)
xt = 252.0_dp*compute_ewm_covar_tensor(r(:, 1:2), span=63.0_dp)
rows = [(i, i=101, nt, 63)]
m%x_covar_dates = px%dates(rows)
m%x_covars = xt(rows, :, :)
call get_factor_alpha(m, res0, er, lag=0)
m%residual_vars = compute_ewm_vol(res0, span=63.0_dp, apply_sqrt=.false.)
m%residual_dates = px%dates
call compute_factor_risk_contribution(m, wm_dates, wm, fr, fri, frc, pv)
call cmp('frc_ratios', fr)
call cmp('frc_idio', fri)
call cmp('frc', frc)
call cmp('frc_pv', pv)
call compute_active_factor_risk(m, wm_dates, wm, w3b(1::21, :), dts, o1, o2, o3, o4, o5, o6)
call cmp_dates('afr_dates', dts)
call cmp('afr_portfolio_exposures', o1)
call cmp('afr_benchmark_exposures', o2)
call cmp('afr_active_exposures', o3)
call cmp('afr_factor_marginal_risks', o4)
call cmp('afr_factor_risk_contributions', o5)
call cmp('afr_factor_risk_contributions_rc', o6)
betas = m%loadings(:, :, 1)
call cmp('bap', compute_benchmarks_beta_attribution_from_prices(px%x(:, 3), px%x(:, 1:2), betas), 7)
call cmp('bar', compute_benchmarks_beta_attribution_from_returns(r(:, 3), r(:, 1:2), betas, &
   add_total=.true.), 7)
call cmp('bar_nt', compute_benchmarks_beta_attribution_from_returns(r(:, 3), r(:, 1:2), betas), 7)
ip = ts_new(px%dates, px%x(:, 3:5))
bp = ts_new(px%dates, px%x(:, 1:2))
call compute_portfolio_ewm_benchmark_betas(ip, wm_dates, wm, bp, dts, pv)
call cmp('pbb_def', pv, 7)
call compute_portfolio_ewm_benchmark_betas(ip, wm_dates, wm, bp, dts, pv, freq_beta='W-WED', &
   factor_beta_span=26, mean_adj_type=MEAN_ADJ_NONE, start_date=ymd_to_date(2017, 1, 1), &
   end_date=ymd_to_date(2023, 12, 31))
call cmp_dates('pbb_w_dates', dts)
call cmp('pbb_w', pv)
call compute_portfolio_benchmark_ewm_beta_alpha_attribution(ip, wm_dates, wm, bp, px%x(:, 3), &
   dts, pv)
call cmp('pba', pv, 7)
em = estimate_ewm_factor_model(ip, bp)
call cmp_dates('eefm_dates', em%dates)
call cmp('eefm', flat(em%loadings))
em = estimate_ewm_factor_model(ip, bp, freq='ME', span=12.0_dp, mean_adj_type=MEAN_ADJ_EWMA)
call cmp('eefm_me', flat(em%loadings))

! ================================================================ covariance_forecast
call estimate_rolling_ewma_covar(px, cdates, cv, rebalancing_freq='ME')
allocate (covar(n, n, size(cdates)))
do k = 1, size(cdates)
   covar(:, :, k) = cv(k, :, :)
end do
model = risk_model_new(cdates, covar)
hd = px%dates(1::21)
allocate (h(size(hd), n, 2))
h(:, :, 1) = w(1::21, :)
h(:, 1:2, 2) = 0.0_dp
h(:, 3:5, 2) = w3b(1::21, :)
ends = hd(26:)
origins = hd(25:size(hd) - 1)
fpv = forecast_portfolio_variances(model, hd, h, ends, origins, variance_scale=1.0_dp/12.0_dp)
call cmp_dates('fpv_ends', ends)
call cmp('fpv', fpv)
fpv = load('fpv')
allocate (real_r(size(fpv, 1), 2), fcast(size(fpv, 1), 2, 3))
do j = 1, 2
   do i = 1, size(fpv, 1)
      real_r(i, j) = sqrt(fpv(i, j))*1.3_dp*sin(1.7_dp*(i - 1) + (j - 1))
      fcast(i, j, 2) = fpv(i, j)*(1.0_dp + 0.3_dp*cos(real(i - 1 + j - 1, dp)))
   end do
end do
real_r(4, 1) = nan()
fcast(:, :, 1) = fpv
fcast(:, :, 3) = fpv
fcast(6, 2, 3) = nan()
cmpres = compare_covariance_forecasts(real_r, fcast, reference_model=1, hac_lags=2)
call cmp1('cmp_obs_standardised_return', obs_order(cmpres%standardised_return))
call cmp1('cmp_obs_q', obs_order(cmpres%q))
call cmp1('cmp_obs_qlike', obs_order(cmpres%qlike))
call cmp1('cmp_obs_delta_qlike', obs_order(cmpres%delta_qlike))
call cmp('cmp_by_portfolio', group_rows(cmpres%by_portfolio))
call cmp('cmp_by_date', group_rows(cmpres%by_date))
call cmp('cmp_summary', cmpres%summary)

! ================================================================ one_year_tail_risk
call one_year_case('a', ymd_to_date(2024, 6, 30), .true., .true., 3, 1000, 7)
call one_year_case('b', ymd_to_date(2016, 12, 31), .false., .true., 4, 1000, 3)
call one_year_case('c', ymd_to_date(2022, 3, 31), .true., .false., 6, 2000, 11)

call report('test_factor_risk')

contains

subroutine one_year_case(tag, as_of, use_cov, use_ret, bm, sims, seed)
character(len=*), intent(in) :: tag
integer, intent(in) :: as_of, bm, sims, seed
logical, intent(in) :: use_cov, use_ret
type(tseries) :: monthly
type(one_year_tail_risk_t) :: res
real(dp), allocatable :: draws(:, :), starts(:, :), meta(:)
real(dp) :: pw(5), bw(5)
real(dp), allocatable :: cq(:, :, :)
integer, allocatable :: cqd(:)
integer :: kc
pw = [0.4_dp, 0.2_dp, 0.1_dp, 0.1_dp, 0.2_dp]
bw = [0.6_dp, 0.4_dp, 0.0_dp, 0.0_dp, 0.0_dp]
monthly = to_returns(px, freq='ME', drop_first=.true.)
call cmp('oytr_monthly', monthly%x)
call cmp_dates('oytr_monthly_dates', monthly%dates)
call estimate_rolling_ewma_covar(px, cqd, cq)
kc = count(cqd <= as_of)
if (use_cov) draws = load('oytr_'//tag//'_draws')
if (use_cov .and. use_ret) then
   starts = load('oytr_'//tag//'_starts')
   res = compute_one_year_tail_risk(pw, bw, as_of, 'usd', covariance=cq(kc, :, :), &
      monthly_dates=monthly%dates, monthly_returns=monthly%x, covariance_date=cqd(kc), &
      block_months=bm, simulations=sims, seed=seed, mc_draws=draws, &
      bootstrap_start_draws=nint(starts(:, 1)))
else if (use_ret) then
   res = compute_one_year_tail_risk(pw, bw, as_of, 'usd', monthly_dates=monthly%dates, &
      monthly_returns=monthly%x, block_months=bm, simulations=sims, seed=seed)
else
   res = compute_one_year_tail_risk(pw, bw, as_of, 'usd', covariance=cq(kc, :, :), &
      covariance_date=cqd(kc), block_months=bm, simulations=sims, seed=seed, mc_draws=draws)
end if
call cmp('oytr_'//tag//'_table', res%table)
meta = [real(res%matched_months, dp), real(res%sample_start, dp), real(res%sample_end, dp), &
   merge(real(res%covariance_date(1), dp), 0.0_dp, res%has_covariance_date(1)), &
   merge(real(res%paths, dp), nan(), res%paths >= 0)]
call cmp1('oytr_'//tag//'_meta', meta)
call check_true('oytr currency', res%currency == 'USD')
end subroutine one_year_case

function obs_order(a) result(v)
! detail rows ordered by model, date, portfolio
real(dp), intent(in) :: a(:, :, :)
real(dp) :: v(size(a))
integer :: kk, ii, pp, q
q = 0
do kk = 1, size(a, 3)
   do ii = 1, size(a, 1)
      do pp = 1, size(a, 2)
         q = q + 1
         v(q) = a(ii, pp, kk)
      end do
   end do
end do
end function obs_order

function group_rows(a) result(g)
! (model, key, column) -> rows ordered by model then key
real(dp), intent(in) :: a(:, :, :)
real(dp) :: g(size(a, 1)*size(a, 2), size(a, 3))
integer :: kk, ii
do kk = 1, size(a, 1)
   do ii = 1, size(a, 2)
      g((kk - 1)*size(a, 2) + ii, :) = a(kk, ii, :)
   end do
end do
end function group_rows

function flat(a) result(g)
! tensor (t, m1, m2) flattened in C order per row
real(dp), intent(in) :: a(:, :, :)
real(dp) :: g(size(a, 1), size(a, 2)*size(a, 3))
integer :: tt_, ii, jj
do tt_ = 1, size(a, 1)
   do ii = 1, size(a, 2)
      do jj = 1, size(a, 3)
         g(tt_, (ii - 1)*size(a, 3) + jj) = a(tt_, ii, jj)
      end do
   end do
end do
end function flat

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: buf
write (buf, "(i0)") i
s = trim(buf)
end function itoa

function load(name) result(a)
character(len=*), intent(in) :: name
real(dp), allocatable :: a(:, :)
integer :: iu, nr, nc, i, ios
open (newunit=iu, file='data/ref/risk_'//name//'.txt', status='old', action='read', iostat=ios)
if (ios /= 0) then
   print *, 'missing reference ', name
   error stop 1
end if
read (iu, *) nr, nc
allocate (a(nr, nc))
do i = 1, nr
   read (iu, *) a(i, :)
end do
close (iu)
end function load

subroutine cmp(name, got, step)
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:, :)
integer, intent(in), optional :: step
real(dp), allocatable :: e(:, :), g(:, :)
integer :: j, st
st = 1
if (present(step)) st = step
g = got(1::st, :)
e = load(name)
if (size(e, 1) /= size(g, 1) .or. size(e, 2) /= size(g, 2)) then
   call check_true(name//' shape', .false.)
   print *, name, ' got ', shape(g), ' expected ', shape(e)
   return
end if
do j = 1, size(g, 2)
   call check_close_arr(name//'[:,'//itoa(j)//']', g(:, j), e(:, j))
end do
end subroutine cmp

subroutine cmp1(name, got, step)
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:)
integer, intent(in), optional :: step
call cmp(name, reshape(got, [size(got), 1]), step)
end subroutine cmp1

subroutine cmp_dates(name, d)
character(len=*), intent(in) :: name
integer, intent(in) :: d(:)
call cmp1(name, real(d, dp))
end subroutine cmp_dates

end program test_factor_risk
