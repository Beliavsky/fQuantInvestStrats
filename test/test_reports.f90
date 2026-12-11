! compares qis_holdings_alpha / qis_performance_inference / qis_portfolio_analytics with the
! factsheet report numerics of qis (python/ref_reports.py)
program test_reports
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_backtester, only: portfolio_data_t, backtest_model_portfolio
use qis_significance, only: INTERCEPT_INFERENCE_PREWHITENED_AR1
use qis_holdings_alpha
use qis_performance_inference
use qis_portfolio_analytics
use test_utils
implicit none
character(len=*), parameter :: finf = 'data/ref/reports_inference.txt'
character(len=*), parameter :: fmul = 'data/ref/reports_multi.txt'
character(len=*), parameter :: fan = 'data/ref/reports_analytics.txt'
type(tseries) :: prices, rates, spy
type(portfolio_data_t) :: pda, pdb, pdc, pds(3)
type(performance_inference_t) :: r
type(multi_performance_inference_t) :: mr
type(holdings_alpha_coverage_t) :: policy
integer :: t0, t1, t2, ip
character(len=1) :: key
type(tseries) :: per, bench2
type(tracking_error_table_t) :: tet
integer, allocatable :: d1(:), d2(:), d3(:), cdates(:)
real(dp), allocatable :: x1(:, :), x2(:), x3(:), x4(:), cov(:, :, :), idx(:), tt(:, :)

prices = read_csv('data/prices.csv')
rates = read_csv('data/rates.csv')
spy = ts_new(prices%dates, prices%x(:, 1:1), prices%names(1:1))
pda = backtest_model_portfolio(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], &
   rebalancing_freq='QE', ticker='A')
pdb = backtest_model_portfolio(prices%dates, prices%x, [0.5_dp, 0.3_dp, 0.2_dp, 0.0_dp, 0.0_dp], &
   rebalancing_freq='ME', ticker='B')
pdc = backtest_model_portfolio(prices%dates, prices%x, [0.2_dp, 0.2_dp, 0.2_dp, 0.2_dp, 0.2_dp], &
   rebalancing_freq='W-FRI', ticker='C')
t0 = parse_date('2016-01-01'); t1 = parse_date('2024-12-31')

! case 1: monthly Sharpe with cash, weekly holdings alpha
call compute_performance_inference(pda%dates, pda%nav, spy, t0, t1, 'ME', r, rate_dates=rates%dates, &
   rates=rates%x(:, 1), instrument_prices=ts_new(pda%dates, pda%prices), weight_dates=pda%dates, &
   weights=pda%weights, freq_beta='W-WED', factor_beta_span=52)
call check_inference('c1', r, finf)
call check_diag('c1', r%holdings(1), finf)
call check_close_arr('c1 estimation start', [real(r%holdings(1)%estimation_start, dp)], kv(finf, 'c1_est_start'))

! case 2: weekly Sharpe, daily alpha, prewhitened primary, proxy and dust coverage
policy = holdings_alpha_coverage_new(5, weight_tolerance=0.15_dp, total_weight_tolerance=0.25_dp, &
   proxy_map=[0, 0, 0, 2, 0], proxy_prices=ts_new(prices%dates, prices%x(:, 1:2)))
call compute_performance_inference(pda%dates, pda%nav, spy, t0, t1, 'W-WED', r, &
   instrument_prices=ts_new(pda%dates, pda%prices), weight_dates=pda%dates, weights=pda%weights, &
   freq_beta='B', factor_beta_span=63, alpha_inference=INTERCEPT_INFERENCE_PREWHITENED_AR1, &
   alpha_coverage=policy)
call check_inference('c2', r, finf)
call check_diag('c2', r%holdings(1), finf)
call check_close_arr('c2 estimation start', [real(r%holdings(1)%estimation_start, dp)], kv(finf, 'c2_est_start'))

! case 3: quarterly Sharpe, monthly alpha
call compute_performance_inference(pdc%dates, pdc%nav, spy, t0, t1, 'QE', r, rate_dates=rates%dates, &
   rates=rates%x(:, 1), instrument_prices=ts_new(pdc%dates, pdc%prices), weight_dates=pdc%dates, &
   weights=pdc%weights, freq_beta='ME', factor_beta_span=12)
call check_inference('c3', r, finf)
call check_diag('c3', r%holdings(1), finf)

! case 4: paired strategy vs comparison
call compute_paired_performance_inference(pda, pdb, spy, t0, t1, 'ME', r, rate_dates=rates%dates, &
   rates=rates%x(:, 1), freq_beta='W-WED', factor_beta_span=52)
call check_inference('c4', r, finf)
call check_diag('c4_Strategy', r%holdings(1), finf)
call check_diag('c4_Comparison', r%holdings(2), finf)
call check_close_arr('c4 strict alpha', r%strict_alpha, kv(finf, 'c4_strict_alpha'))

! case 5 / 6: multi-strategy summaries and the Holm family
pds = [pda, pdb, pdc]
call compute_multi_performance_inference(pds, spy, mr, base_portfolio_id=2, start_date=t0, end_date=t1, &
   freq='ME', rate_dates=rates%dates, rates=rates%x(:, 1), freq_beta='W-WED', factor_beta_span=52, &
   include_paths=.false.)
call check_multi('c5', mr, finf)
call compute_multi_performance_inference(pds, spy, mr, base_portfolio_id=1, start_date=parse_date('2017-06-30'), &
   end_date=parse_date('2024-10-31'), freq='ME', freq_beta='W-WED', factor_beta_span=52)
call check_multi('c6', mr, fmul)
call check_inference('c6p2', mr%pairs(2), fmul)

! PortfolioData / MultiPortfolioData analytics
t2 = parse_date('2024-06-30')
bench2 = ts_new(prices%dates, prices%x(:, 1:2), prices%names(1:2))
do ip = 1, 2
   if (ip == 1) then
      key = 'a'; pds(1) = pda
   else
      key = 'b'; pds(1) = pdb
   end if
   call pd_compute_portfolio_benchmark_betas(pds(1), bench2, d1, x1, start_date=t0, end_date=t2)
   call cmp_dated(key//'_betas', d1, x1)
   call pd_compute_portfolio_benchmark_attribution(pds(1), bench2, d1, x1, freq_beta='W-WED', &
      factor_beta_span=26, start_date=t0, end_date=t2)
   call cmp_dated(key//'_attrib', d1, x1)
   call pd_get_instruments_returns(pds(1), d1, x1, t0, t2)
   call check_close_arr(key//' inst_ret', rowmajor(x1), kv(fan, key//'_inst_ret'))
   per = pd_get_instruments_periodic_returns(pds(1), 'ME', t0, t2)
   call cmp_dated(key//'_per_ret', per%dates, per%x)
   call check_close_arr(key//' perf_attrib', pd_get_instruments_performance_attribution(pds(1), t0, t2), &
      kv(fan, key//'_perf_attrib'))
   call check_close_arr(key//' risk_attrib', pd_get_instruments_pnl_risk_attribution(pds(1), t0, t2), &
      kv(fan, key//'_risk_attrib'))
   call check_close_arr(key//' risk_attrib_sa', pd_get_instruments_pnl_risk_attribution(pds(1), t0, t2, &
      is_standalone=.true.), kv(fan, key//'_risk_attrib_sa'))
   call check_close_arr(key//' num_inv', rowmajor(pd_get_num_investable_instruments(pds(1), t0, t2)), &
      kv(fan, key//'_num_inv'))
   call pd_get_attribution_table_by_instrument(pds(1), d1, x1, 'ME', t0, t2)
   call cmp_dated(key//'_attr_table', d1, x1)
   call pd_compute_portfolio_vol(pds(1), d1, x1, start_date=t0, end_date=t2)
   call cmp_dated(key//'_vol', d1, x1)
end do
pds(1) = pda
call mpd_compute_rolling_benchmark_alpha(pds(1:2), spy, d1, x1, freq_beta='B', factor_beta_span=130, &
   start_date=t0, end_date=t2)
call cmp_dated('rolling_alpha', d1, x1)
call mpd_compute_rolling_benchmark_alpha(pds(1:2), spy, d1, x1, freq_beta='W-WED', factor_beta_span=26)
call cmp_dated('rolling_alpha_w', d1, x1)
call mpd_compute_tracking_error_table(pda, pdb, tet, start_date=t0, end_date=t2)
idx = kv(fan, 'te_table_index')
allocate (tt(size(idx), 8))
do ip = 1, size(idx)
   tt(ip, :) = [tet%total_diff(nint(idx(ip))), tet%ir(nint(idx(ip))), tet%strategy_perf(nint(idx(ip))), &
      tet%benchmark_perf(nint(idx(ip))), tet%strategy_turnover(nint(idx(ip))), &
      tet%benchmark_turnover(nint(idx(ip))), tet%strategy_cost(nint(idx(ip))), tet%benchmark_cost(nint(idx(ip)))]
end do
call check_close_arr('te_table', rowmajor(tt), kv(fan, 'te_table'))
call compute_ex_post_benchmark_series(pda%dates, pda%nav, pdb%nav, d1, x2, d2, x3, x4)
call check_close_arr('xp_tre_dates', real(d1, dp), kv(fan, 'xp_tre_dates'))
call check_close_arr('xp_tre', x2, kv(fan, 'xp_tre'))
call check_close_arr('xp_beta_dates', real(d2, dp), kv(fan, 'xp_beta_dates'))
call check_close_arr('xp_beta', x3, kv(fan, 'xp_beta'))
call check_close_arr('xp_alpha', x4, kv(fan, 'xp_alpha'))
cdates = nint(kv(fan, 'cov_dates'))
cov = reshape(kv(fan, 'cov'), [5, 5, size(cdates)])
x2 = compute_ex_ante_benchmark_beta(cdates, cov, pdb%dates, pdb%weights, pda%dates, pda%weights, t0, t2, d3)
call check_close_arr('xa_beta_dates', real(d3, dp), kv(fan, 'xa_beta_dates'))
call check_close_arr('xa_beta', x2, kv(fan, 'xa_beta'))
call check_close_arr('xa_tre', mpd_compute_tracking_error_implied_by_covar(cdates, cov, pda%dates, pda%weights, &
   pdb%dates, pdb%weights), kv(fan, 'xa_tre'))

call report('test_reports')

contains

function kv(file, key) result(v)
! read the record 'key n v1 ... vn' of a reference text file
character(len=*), intent(in) :: file, key
real(dp), allocatable :: v(:)
character(len=64) :: k
integer :: u, n, ios
open (newunit=u, file=file, status='old', action='read')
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

function rowmajor(x) result(v)
real(dp), intent(in) :: x(:, :)
real(dp) :: v(size(x))
v = reshape(transpose(x), [size(x)])
end function rowmajor

subroutine cmp_dated(key, dates, x)
character(len=*), intent(in) :: key
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
call check_close_arr(key//' dates', real(dates, dp), kv(fan, key//'_dates'))
call check_close_arr(key, rowmajor(x), kv(fan, key))
end subroutine cmp_dated

real(dp) function dd(d)
! serial date or NaN for NaT
integer, intent(in) :: d
if (d == NAT_DATE) then
   dd = nan()
else
   dd = real(d, dp)
end if
end function dd

subroutine check_windows(key, v, file)
character(len=*), intent(in) :: key, file
type(inference_views_t), intent(in) :: v
type(inference_window_t) :: w
integer :: j
character(len=1) :: c
do j = 1, 3
   w = v%windows(j)
   write (c, '(i1)') j
   call check_close_arr(key//'_w'//c, [dd(w%start_date), dd(w%end_date), real(w%n_obs, dp), &
      real(w%n_periods, dp), w%years, w%hac_lower, w%hac_upper, w%hac_se, w%hac_lags, w%estimate, &
      w%pvalue, w%iid_lower, w%iid_upper, w%rho, w%comparison_estimate, w%comparison_se, &
      w%comparison_lower, w%comparison_upper, w%comparison_pvalue, w%comparison_rho], &
      kv(file, key//'_w'//c), 1.0e-8_dp)
end do
end subroutine check_windows

subroutine check_path(key, p, file, alpha)
character(len=*), intent(in) :: key, file
type(inference_path_t), intent(in) :: p
logical, intent(in) :: alpha
real(dp), allocatable :: n(:)
n = kv(file, key//'_n')
call check_close_arr(key//' size', [real(size(p%dates), dp)], n)
if (size(p%dates) == 0 .or. size(p%dates) /= nint(n(1))) return
call check_close_arr(key//' dates', real(p%dates, dp), kv(file, key//'_dates'))
call check_close_arr(key//' est', p%estimate, kv(file, key//'_est'), 1.0e-8_dp)
call check_close_arr(key//' lo', p%ci_lower, kv(file, key//'_lo'), 1.0e-8_dp)
call check_close_arr(key//' hi', p%ci_upper, kv(file, key//'_hi'), 1.0e-8_dp)
if (alpha) then
   call check_close_arr(key//' cest', p%comparison_estimate, kv(file, key//'_cest'), 1.0e-8_dp)
   call check_close_arr(key//' clo', p%comparison_lower, kv(file, key//'_clo'), 1.0e-8_dp)
   call check_close_arr(key//' chi', p%comparison_upper, kv(file, key//'_chi'), 1.0e-8_dp)
end if
end subroutine check_path

subroutine check_meta(key, v, file, alpha_single)
character(len=*), intent(in) :: key, file
type(inference_views_t), intent(in) :: v
logical, intent(in) :: alpha_single
real(dp), allocatable :: e(:), g(:)
integer :: k
call check_close_arr(key//' meta', [v%af, real(v%minimum_observations, dp), real(v%rolling_years, dp), &
   real(v%expanding_warmup, dp)], kv(file, key//'_meta'))
if (.not. alpha_single) return
call check_close_arr(key//' sample', [merge(1.0_dp, 0.0_dp, v%sample_fallback), real(v%report_n_periods, dp), &
   real(v%available_n_obs, dp), real(v%unavailable_n_obs, dp), real(v%discarded_valid_n_obs, dp)], &
   kv(file, key//'_sample'))
allocate (g(0))
do k = 1, size(v%excluded_start)
   g = [g, real(v%excluded_start(k), dp), real(v%excluded_end(k), dp), real(v%excluded_n(k), dp)]
end do
if (size(g) == 0) g = [-1.0_dp]
call check_close_arr(key//' excluded', g, kv(file, key//'_excluded'))
deallocate (g); allocate (g(0))
do k = 1, size(v%unavailable_start)
   g = [g, real(v%unavailable_start(k), dp), real(v%unavailable_end(k), dp), real(v%unavailable_n(k), dp)]
end do
if (size(g) == 0) g = [-1.0_dp]
e = kv(file, key//'_unavailable')
call check_close_arr(key//' unavailable', g, e)
end subroutine check_meta

subroutine check_inference(key, r, file)
character(len=*), intent(in) :: key, file
type(performance_inference_t), intent(in) :: r
call check_close_arr(key//' ret dates', real(r%return_dates, dp), kv(file, key//'_ret_dates'))
call check_close_arr(key//' returns', reshape(transpose(r%returns), [size(r%returns)]), &
   kv(file, key//'_returns'))
call check_close_arr(key//' alpha dates', real(r%alpha_dates, dp), kv(file, key//'_alpha_dates'))
call check_close_arr(key//' alpha', r%alpha_returns, kv(file, key//'_alpha'))
call check_windows(key//'_sh', r%sharpe, file)
call check_windows(key//'_al', r%alpha, file)
call check_path(key//'_sh_exp', r%sharpe%expanding, file, .false.)
call check_path(key//'_sh_rol', r%sharpe%rolling, file, .false.)
call check_path(key//'_al_exp', r%alpha%expanding, file, .true.)
call check_path(key//'_al_rol', r%alpha%rolling, file, .true.)
call check_meta(key//'_sh', r%sharpe, file, .false.)
call check_meta(key//'_al', r%alpha, file, .not. r%paired)
end subroutine check_inference

subroutine check_diag(key, h, file)
character(len=*), intent(in) :: key, file
type(holdings_alpha_t), intent(in) :: h
call check_close_arr(key//' lagged_beta', h%lagged_beta, kv(file, key//'_lagged_beta'))
call check_close_arr(key//' complete', lg(h%complete_coverage), kv(file, key//'_complete_coverage'))
call check_close_arr(key//' strict_beta', h%strict_beta, kv(file, key//'_strict_beta'))
call check_close_arr(key//' strict_complete', lg(h%strict_complete_coverage), &
   kv(file, key//'_strict_complete_coverage'))
call check_close_arr(key//' strict_alpha', h%strict_alpha, kv(file, key//'_strict_alpha'))
call check_close_arr(key//' unknown_weights', lg(h%unknown_weights), kv(file, key//'_unknown_weights'))
call check_close_arr(key//' total_gross', h%total_gross, kv(file, key//'_total_gross'))
call check_close_arr(key//' direct_gross', h%direct_gross, kv(file, key//'_direct_gross'))
call check_close_arr(key//' proxy_gross', h%proxy_gross, kv(file, key//'_proxy_gross'))
call check_close_arr(key//' omitted_gross', h%omitted_gross, kv(file, key//'_omitted_gross'))
call check_close_arr(key//' uncovered_gross', h%uncovered_gross, kv(file, key//'_uncovered_gross'))
end subroutine check_diag

function lg(x) result(y)
logical, intent(in) :: x(:)
real(dp) :: y(size(x))
y = merge(1.0_dp, 0.0_dp, x)
end function lg

subroutine check_multi(key, m, file)
character(len=*), intent(in) :: key, file
type(multi_performance_inference_t), intent(in) :: m
real(dp), allocatable :: st(:), en(:)
integer :: i
call check_close_arr(key//' estimate', m%estimate, kv(file, key//'_estimate'), 1.0e-8_dp)
call check_close_arr(key//' ci_lower', m%ci_lower, kv(file, key//'_ci_lower'), 1.0e-8_dp)
call check_close_arr(key//' ci_upper', m%ci_upper, kv(file, key//'_ci_upper'), 1.0e-8_dp)
call check_close_arr(key//' se', m%se, kv(file, key//'_se'), 1.0e-8_dp)
call check_close_arr(key//' pvalue', m%pvalue, kv(file, key//'_pvalue'), 1.0e-8_dp)
call check_close_arr(key//' n_obs', real(m%n_obs, dp), kv(file, key//'_n_obs'))
call check_close_arr(key//' hac_lags', m%hac_lags, kv(file, key//'_hac_lags'))
call check_close_arr(key//' comparison_lower', m%comparison_lower, kv(file, key//'_comparison_lower'), 1.0e-8_dp)
call check_close_arr(key//' comparison_upper', m%comparison_upper, kv(file, key//'_comparison_upper'), 1.0e-8_dp)
call check_close_arr(key//' comparison_se', m%comparison_se, kv(file, key//'_comparison_se'), 1.0e-8_dp)
call check_close_arr(key//' comparison_pvalue', m%comparison_pvalue, kv(file, key//'_comparison_pvalue'), 1.0e-8_dp)
call check_close_arr(key//' pvalue_holm', m%pvalue_holm, kv(file, key//'_pvalue_holm'), 1.0e-8_dp)
allocate (st(size(m%start_date)), en(size(m%end_date)))
do i = 1, size(st)
   st(i) = dd(m%start_date(i)); en(i) = dd(m%end_date(i))
end do
call check_close_arr(key//' start', st, kv(file, key//'_start'))
call check_close_arr(key//' end', en, kv(file, key//'_end'))
call check_close_arr(key//' status', [real(m%adjustment_status, dp)], kv(file, key//'_status'))
end subroutine check_multi

end program test_reports
