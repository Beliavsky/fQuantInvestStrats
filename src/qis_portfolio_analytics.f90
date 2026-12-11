! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates numeric PortfolioData / MultiPortfolioData methods not covered by qis_backtester:
!   qis/portfolio/portfolio_data.py: compute_portfolio_benchmark_betas,
!      compute_portfolio_benchmark_attribution, get_instruments_returns,
!      get_instruments_periodic_returns, get_instruments_performance_attribution,
!      get_instruments_pnl_risk_attribution, get_num_investable_instruments,
!      get_attribution_table_by_instrument, compute_portfolio_vol;
!   qis/portfolio/multi_portfolio_data.py: compute_rolling_benchmark_alpha,
!      compute_tracking_error_table, compute_tracking_error_implied_by_covar (ungrouped);
!   qis/portfolio/reports/strategy_benchmark_tre_factsheet.py: _compute_ex_post_benchmark_series,
!      _compute_ex_ante_benchmark_beta.
! The covariance-implied ex-ante volatility / risk contributions of PortfolioData are in
! qis_risk_contributions. A portfolio_data_t carries prices, weights and pnl on its own dates.
module qis_portfolio_analytics
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: date_range, get_annualization_factor, infer_annualisation_factor, &
   searchsorted_right
use qis_np_ops, only: nanmean, nanstd, shift
use qis_timeseries, only: tseries, ts_new, reindex_ffill, df_asfreq
use qis_returns, only: to_returns, to_returns_arr, returns_to_nav, RT_RELATIVE
use qis_ewm, only: compute_ewm, compute_ewm_vol, compute_ewm_beta_alpha_forecast, INIT_X0
use qis_ewm_covar_risk, only: compute_portfolio_vol
use qis_factor_model, only: compute_portfolio_ewm_benchmark_betas, &
   compute_portfolio_benchmark_ewm_beta_alpha_attribution
use qis_ex_post_tracking_error, only: compute_ewma_realised_tracking_error
use qis_risk_model, only: risk_model_t, risk_model_new, compute_benchmark_beta_history, &
   compute_tre_history
use qis_backtester, only: portfolio_data_t, get_instruments_pnl, get_turnover, get_costs
use qis_holdings_alpha, only: locate_rows, reindex_exact_rows
implicit none
private
public :: pd_compute_portfolio_benchmark_betas, pd_compute_portfolio_benchmark_attribution, &
   pd_get_instruments_returns, pd_get_instruments_periodic_returns, &
   pd_get_instruments_performance_attribution, pd_get_instruments_pnl_risk_attribution, &
   pd_get_num_investable_instruments, pd_get_attribution_table_by_instrument, &
   pd_compute_portfolio_vol, mpd_compute_rolling_benchmark_alpha, tracking_error_table_t, &
   mpd_compute_tracking_error_table, mpd_compute_tracking_error_implied_by_covar, &
   compute_ex_post_benchmark_series, compute_ex_ante_benchmark_beta

type :: tracking_error_table_t
   ! MultiPortfolioData.compute_tracking_error_table: one entry per instrument
   real(dp), allocatable :: total_diff(:), ir(:), strategy_perf(:), benchmark_perf(:)
   real(dp), allocatable :: strategy_turnover(:), benchmark_turnover(:)
   real(dp), allocatable :: strategy_cost(:), benchmark_cost(:)
end type tracking_error_table_t

contains

function benchmark_on_grid(pd, benchmark_prices) result(b)
! benchmark_prices.reindex(index=instrument_prices.index, method='ffill')
type(portfolio_data_t), intent(in) :: pd
type(tseries), intent(in) :: benchmark_prices
type(tseries) :: b
b = ts_new(pd%dates, reindex_ffill(benchmark_prices%dates, benchmark_prices%x, pd%dates), &
   benchmark_prices%names)
end function benchmark_on_grid

subroutine pd_compute_portfolio_benchmark_betas(pd, benchmark_prices, beta_dates, betas, &
   freq_beta, factor_beta_span, start_date, end_date)
! PortfolioData.compute_portfolio_benchmark_betas: holdings-based EWM betas (freq_beta default
! 'B', span default 63) of the portfolio to each benchmark
type(portfolio_data_t), intent(in) :: pd
type(tseries), intent(in) :: benchmark_prices
integer, allocatable, intent(out) :: beta_dates(:)
real(dp), allocatable, intent(out) :: betas(:, :)
character(len=*), intent(in), optional :: freq_beta
integer, intent(in), optional :: factor_beta_span, start_date, end_date
character(len=:), allocatable :: fb
integer :: span
fb = 'B'; if (present(freq_beta)) fb = freq_beta
span = 63; if (present(factor_beta_span)) span = factor_beta_span
call compute_portfolio_ewm_benchmark_betas(ts_new(pd%dates, pd%prices), pd%dates, pd%weights, &
   benchmark_on_grid(pd, benchmark_prices), beta_dates, betas, freq_beta=fb, &
   factor_beta_span=span, start_date=start_date, end_date=end_date)
end subroutine pd_compute_portfolio_benchmark_betas

subroutine pd_compute_portfolio_benchmark_attribution(pd, benchmark_prices, attrib_dates, &
   joint_attrib, freq_beta, factor_beta_span, start_date, end_date)
! PortfolioData.compute_portfolio_benchmark_attribution: beta_{t-1} x_t per benchmark and the
! residual (alpha, last column) of the simple nav return on the beta grid
type(portfolio_data_t), intent(in) :: pd
type(tseries), intent(in) :: benchmark_prices
integer, allocatable, intent(out) :: attrib_dates(:)
real(dp), allocatable, intent(out) :: joint_attrib(:, :)
character(len=*), intent(in), optional :: freq_beta
integer, intent(in), optional :: factor_beta_span, start_date, end_date
character(len=:), allocatable :: fb
integer :: span
fb = 'B'; if (present(freq_beta)) fb = freq_beta
span = 63; if (present(factor_beta_span)) span = factor_beta_span
call compute_portfolio_benchmark_ewm_beta_alpha_attribution(ts_new(pd%dates, pd%prices), &
   pd%dates, pd%weights, benchmark_on_grid(pd, benchmark_prices), pd%nav, attrib_dates, &
   joint_attrib, freq_beta=fb, factor_beta_span=span, start_date=start_date, end_date=end_date)
end subroutine pd_compute_portfolio_benchmark_attribution

subroutine pd_get_instruments_returns(pd, dates, returns, start_date, end_date)
! PortfolioData.get_instruments_returns: prices.pct_change(fill_method=None), located
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: returns(:, :)
integer, intent(in), optional :: start_date, end_date
integer, allocatable :: rows(:)
real(dp), allocatable :: r(:, :)
r = to_returns_arr(pd%prices, return_type=RT_RELATIVE)
rows = locate_rows(pd%dates, start_date, end_date)
dates = pd%dates(rows)
returns = r(rows, :)
end subroutine pd_get_instruments_returns

function pd_get_instruments_periodic_returns(pd, freq, start_date, end_date) result(out)
! PortfolioData.get_instruments_periodic_returns: returns compounded to navs from the located
! opening price (init_period=0) and resampled to freq (default 'ME'; '' = native grid)
type(portfolio_data_t), intent(in) :: pd
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: start_date, end_date
type(tseries) :: out
integer, allocatable :: d(:)
real(dp), allocatable :: r(:, :), navs(:, :)
character(len=:), allocatable :: fr
fr = 'ME'; if (present(freq)) fr = freq
call pd_get_instruments_returns(pd, d, r, start_date, end_date)
if (size(d) > 1) then
   navs = returns_to_nav(r, init_period=0)
else
   navs = returns_to_nav(r)
end if
out = to_returns(ts_new(d, navs), freq=fr)
end function pd_get_instruments_periodic_returns

function pd_get_instruments_performance_attribution(pd, start_date, end_date) result(perf)
! PortfolioData.get_instruments_performance_attribution: instrument contributions accrued on
! the preceding compounded portfolio wealth after the located baseline (NaN pnl = 0)
type(portfolio_data_t), intent(in) :: pd
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: perf(:)
real(dp), allocatable :: pnl(:, :)
integer, allocatable :: rows(:)
real(dp) :: wealth
integer :: i
pnl = get_instruments_pnl(pd)
rows = locate_rows(pd%dates, start_date, end_date)
pnl = pnl(rows, :)
where (is_nan(pnl)) pnl = 0.0_dp
allocate (perf(size(pnl, 2)))
if (size(pnl, 1) < 2) then
   perf = nan()
   return
end if
perf = 0.0_dp
wealth = 1.0_dp
do i = 2, size(pnl, 1)
   perf = perf + pnl(i, :)*wealth
   wealth = wealth*(1.0_dp + sum(pnl(i, :)))
end do
end function pd_get_instruments_performance_attribution

function pd_get_instruments_pnl_risk_attribution(pd, start_date, end_date, is_standalone) result(r)
! PortfolioData.get_instruments_pnl_risk_attribution: Euler shares Cov(x_i, x_p) / Var(x_p) of the
! instrument pnl (NaN = 0), or standalone vol shares (std over nonzero pnl) with is_standalone
type(portfolio_data_t), intent(in) :: pd
integer, intent(in), optional :: start_date, end_date
logical, intent(in), optional :: is_standalone
real(dp), allocatable :: r(:)
real(dp), allocatable :: pnl(:, :), dev(:), risk(:), v(:)
integer, allocatable :: rows(:)
real(dp) :: ss
integer :: j, nt
logical :: alone
alone = .false.; if (present(is_standalone)) alone = is_standalone
pnl = get_instruments_pnl(pd)
rows = locate_rows(pd%dates, start_date, end_date)
pnl = pnl(rows, :)
nt = size(pnl, 1)
allocate (r(size(pnl, 2)))
if (alone) then
   allocate (risk(size(pnl, 2)))
   do j = 1, size(pnl, 2)
      v = pack(pnl(:, j), .not. is_nan(pnl(:, j)) .and. pnl(:, j) /= 0.0_dp)
      if (size(v) == 0) then
         risk(j) = nan()
      else
         risk(j) = sqrt(sum((v - sum(v)/size(v))**2)/size(v))
      end if
   end do
   r = risk/sum(risk, mask=.not. is_nan(risk))
else
   where (.not. is_finite(pnl)) pnl = 0.0_dp
   ss = 0.0_dp
   if (nt > 1) then
      dev = sum(pnl, dim=2)
      dev = dev - sum(dev)/nt
      ss = dot_product(dev, dev)
   end if
   if (ss > 0.0_dp) then
      do j = 1, size(pnl, 2)
         r(j) = dot_product(pnl(:, j) - sum(pnl(:, j))/nt, dev)/ss
      end do
   else
      r = nan()
   end if
end if
end function pd_get_instruments_pnl_risk_attribution

function pd_get_num_investable_instruments(pd, start_date, end_date) result(counts)
! PortfolioData.get_num_investable_instruments: columns (Investable = finite prices,
! Invested = weights not close to zero) per located date
type(portfolio_data_t), intent(in) :: pd
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: counts(:, :)
integer, allocatable :: rows(:)
integer :: i, k
rows = locate_rows(pd%dates, start_date, end_date)
allocate (counts(size(rows), 2))
do k = 1, size(rows)
   i = rows(k)
   counts(k, 1) = count(is_finite(pd%prices(i, :)))
   ! np.isclose(w, 0) uses atol = 1e-8 (rtol is irrelevant against zero)
   counts(k, 2) = count(is_finite(pd%weights(i, :)) .and. .not. (abs(pd%weights(i, :)) <= 1.0e-8_dp))
end do
end function pd_get_num_investable_instruments

subroutine pd_get_attribution_table_by_instrument(pd, dates, attribution, freq, start_date, end_date)
! PortfolioData.get_attribution_table_by_instrument (realised weights): periodic instrument
! returns times the weights of the previous period end, first row dropped
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: attribution(:, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: start_date, end_date
type(tseries) :: rf
real(dp), allocatable :: w(:, :), a(:, :)
rf = pd_get_instruments_periodic_returns(pd, freq, start_date, end_date)
w = reindex_ffill(pd%dates, pd%weights, rf%dates)
a = rf%x*shift(w, 1)
if (size(rf%dates) <= 1) then
   allocate (dates(0), attribution(0, size(pd%weights, 2)))
   return
end if
dates = rf%dates(2:)
attribution = a(2:, :)
end subroutine pd_get_attribution_table_by_instrument

subroutine pd_compute_portfolio_vol(pd, dates, vols, freq, span, start_date, end_date)
! PortfolioData.compute_portfolio_vol: annualised EWM vol (freq default 'W-WED', span 13) of
! the lagged realised weights on the instrument covariance (column 1) and of the simple nav
! returns (column 2)
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: vols(:, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: span, start_date, end_date
type(tseries) :: rf, nav
character(len=:), allocatable :: fr
real(dp), allocatable :: w(:, :), pv(:), sv(:), nr(:, :), sva(:)
integer, allocatable :: rows(:), all_(:)
integer :: sp, i, n, k
fr = 'W-WED'; if (present(freq)) fr = freq
sp = 13; if (present(span)) sp = span
rf = pd_get_instruments_periodic_returns(pd, fr)
w = reindex_ffill(pd%dates, pd%weights, rf%dates)
pv = compute_portfolio_vol(rf%x, w, span=real(sp, dp), annualize=.true., dates=rf%dates)
nav = df_asfreq(ts_new(pd%dates, reshape(pd%nav, [size(pd%nav), 1])), fr)
nr = to_returns_arr(nav%x, return_type=RT_RELATIVE)
sv = compute_ewm_vol(nr(:, 1), span=real(sp, dp), annualize=.true., dates=nav%dates)
! outer join of the two indices
all_ = [rf%dates, nav%dates]
do i = 2, size(all_)
   k = all_(i); n = i - 1
   do while (n >= 1)
      if (all_(n) <= k) exit
      all_(n + 1) = all_(n); n = n - 1
   end do
   all_(n + 1) = k
end do
n = 0
do i = 1, size(all_)
   if (n > 0) then
      if (all_(i) == all_(n)) cycle
   end if
   n = n + 1; all_(n) = all_(i)
end do
dates = all_(1:n)
allocate (vols(n, 2))
vols(:, 1:1) = reindex_exact_rows(rf%dates, reshape(pv, [size(pv), 1]), dates)
sva = sv
vols(:, 2:2) = reindex_exact_rows(nav%dates, reshape(sva, [size(sva), 1]), dates)
rows = locate_rows(dates, start_date, end_date)
dates = dates(rows)
vols = vols(rows, :)
end subroutine pd_compute_portfolio_vol

! ---------------------------------------------------------------- MultiPortfolioData

subroutine mpd_compute_rolling_benchmark_alpha(portfolios, benchmark_price, dates, alphas, &
   freq_beta, factor_beta_span, start_date, end_date)
! MultiPortfolioData.compute_rolling_benchmark_alpha: annualised EWM (span factor_beta_span,
! default 260) of the realised log-return alpha r_p - beta_{t-1} r_b with the displayed holdings
! beta, after the performance start (start_date, else the latest NAV start); one column per
! portfolio on the union of the return grids and the start date
type(portfolio_data_t), intent(in) :: portfolios(:)
type(tseries), intent(in) :: benchmark_price
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: alphas(:, :)
character(len=*), intent(in), optional :: freq_beta
integer, intent(in), optional :: factor_beta_span, start_date, end_date
character(len=:), allocatable :: fb
type(tseries) :: br, sr
integer, allocatable :: bd(:), all_(:), rows(:)
real(dp), allocatable :: betas(:, :), lb(:, :), bx(:, :), ra(:), obs(:), ew(:)
integer :: span, perf_start, p, i, k, first
real(dp) :: af
fb = 'B'; if (present(freq_beta)) fb = freq_beta
span = 260; if (present(factor_beta_span)) span = factor_beta_span
br = to_returns(ts_new(benchmark_price%dates, benchmark_price%x(:, 1:1)), freq=fb, is_log_returns=.true.)
if (present(start_date)) then
   perf_start = start_date
else
   perf_start = -huge(1)
   do p = 1, size(portfolios)
      k = 0
      do i = 1, size(portfolios(p)%nav)
         if (is_finite(portfolios(p)%nav(i))) then
            k = i; exit
         end if
      end do
      if (k == 0) call qis_error('portfolio NAVs must contain finite observations')
      perf_start = max(perf_start, portfolios(p)%dates(k))
   end do
end if
af = get_annualization_factor(fb)
! union of all portfolio return grids and the performance start
all_ = [perf_start]
do p = 1, size(portfolios)
   sr = to_returns(ts_new(portfolios(p)%dates, reshape(portfolios(p)%nav, [size(portfolios(p)%nav), 1])), &
      freq=fb, is_log_returns=.true.)
   all_ = [all_, sr%dates]
end do
call unique_sorted(all_)
dates = all_
allocate (alphas(size(dates), size(portfolios)))
alphas = nan()
do p = 1, size(portfolios)
   call pd_compute_portfolio_benchmark_betas(portfolios(p), ts_new(benchmark_price%dates, &
      benchmark_price%x(:, 1:1)), bd, betas, freq_beta=fb, factor_beta_span=span)
   sr = to_returns(ts_new(portfolios(p)%dates, reshape(portfolios(p)%nav, [size(portfolios(p)%nav), 1])), &
      freq=fb, is_log_returns=.true.)
   lb = reindex_exact_rows(bd, shift(betas(:, 1:1), 1), sr%dates)
   bx = reindex_exact_rows(br%dates, br%x, sr%dates)
   ra = sr%x(:, 1) - lb(:, 1)*bx(:, 1)
   obs = reshape(reindex_exact_rows(sr%dates, reshape(ra, [size(ra), 1]), dates), [size(dates)])
   where (dates <= perf_start) obs = nan()
   first = 0
   do i = 1, size(obs)
      if (.not. is_nan(obs(i))) then
         first = i; exit
      end if
   end do
   alphas(:, p) = obs
   if (first > 0) then
      ew = compute_ewm(obs(first:), span=real(span, dp))
      where (is_nan(obs(first:))) ew = nan()
      alphas(first:, p) = ew*af
   end if
end do
rows = locate_rows(dates, start_date, end_date)
dates = dates(rows)
alphas = alphas(rows, :)
end subroutine mpd_compute_rolling_benchmark_alpha

subroutine unique_sorted(a)
integer, allocatable, intent(inout) :: a(:)
integer :: i, j, t, n
do i = 2, size(a)
   t = a(i); j = i - 1
   do while (j >= 1)
      if (a(j) <= t) exit
      a(j + 1) = a(j); j = j - 1
   end do
   a(j + 1) = t
end do
n = 0
do i = 1, size(a)
   if (n > 0) then
      if (a(i) == a(n)) cycle
   end if
   n = n + 1; a(n) = a(i)
end do
a = a(1:n)
end subroutine unique_sorted

function resample_b_sum(dates, x) result(y)
! DataFrame.resample('B').sum() on the business-day bins [d, next business day)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
real(dp), allocatable :: y(:, :)
integer, allocatable :: bd(:)
integer :: i, k, j
if (size(dates) == 0) then
   allocate (y(0, size(x, 2)))
   return
end if
bd = date_range(dates(1) - 3, dates(size(dates)), 'B')
bd = pack(bd, bd >= searchsorted_floor(bd, dates(1)))
allocate (y(size(bd), size(x, 2)))
y = 0.0_dp
do i = 1, size(dates)
   k = searchsorted_right(bd, dates(i))
   if (k < 1) cycle
   do j = 1, size(x, 2)
      if (.not. is_nan(x(i, j))) y(k, j) = y(k, j) + x(i, j)
   end do
end do
contains
   integer function searchsorted_floor(a, d)
   ! the bin label of the first observation: last business day <= d
   integer, intent(in) :: a(:), d
   integer :: kk
   kk = searchsorted_right(a, d)
   searchsorted_floor = a(max(kk, 1))
   end function searchsorted_floor
end function resample_b_sum

subroutine mpd_compute_tracking_error_table(strategy, benchmark, table, freq, start_date, end_date, &
   annualization_factor)
! MultiPortfolioData.compute_tracking_error_table: per instrument, total attribution of the
! strategy minus benchmark, information ratio mean/std (ddof 0) of the attribution differences,
! both totals, annualised mean turnover (executed notional over nav) and costs (freq default 'B')
type(portfolio_data_t), intent(in) :: strategy, benchmark
type(tracking_error_table_t), intent(out) :: table
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: start_date, end_date
real(dp), intent(in), optional :: annualization_factor
character(len=:), allocatable :: fr
integer, allocatable :: sd(:), bd(:), rows(:)
real(dp), allocatable :: sp(:, :), bp(:, :), diff(:, :), t(:, :)
real(dp) :: an
integer :: j, n
fr = 'B'; if (present(freq)) fr = freq
an = 260.0_dp; if (present(annualization_factor)) an = annualization_factor
call pd_get_attribution_table_by_instrument(strategy, sd, sp, fr, start_date, end_date)
call pd_get_attribution_table_by_instrument(benchmark, bd, bp, fr, start_date, end_date)
bp = reindex_exact_rows(bd, bp, sd)
diff = sp - bp
n = size(sp, 2)
allocate (table%total_diff(n), table%ir(n), table%strategy_perf(n), table%benchmark_perf(n), &
   table%strategy_turnover(n), table%benchmark_turnover(n), table%strategy_cost(n), &
   table%benchmark_cost(n))
do j = 1, n
   table%strategy_perf(j) = last_cumsum(sp(:, j))
   table%benchmark_perf(j) = last_cumsum(bp(:, j))
   table%ir(j) = nanmean(diff(:, j))/nanstd(diff(:, j))
end do
table%total_diff = table%strategy_perf - table%benchmark_perf
t = get_turnover(strategy, add_total=.false., roll_period=0)
rows = locate_rows(strategy%dates, start_date, end_date)
do j = 1, n
   table%strategy_turnover(j) = an*nanmean(t(rows, j))
end do
t = get_turnover(benchmark, add_total=.false., roll_period=0)
rows = locate_rows(benchmark%dates, start_date, end_date)
do j = 1, n
   table%benchmark_turnover(j) = an*nanmean(t(rows, j))
end do
call costs_mean(strategy, table%strategy_cost)
call costs_mean(benchmark, table%benchmark_cost)
contains
   real(dp) function last_cumsum(x)
   ! x.cumsum().iloc[-1]: NaN when the last value is NaN, else the NaN-skipping sum
   real(dp), intent(in) :: x(:)
   if (size(x) == 0) then
      last_cumsum = nan()
   else if (is_nan(x(size(x)))) then
      last_cumsum = nan()
   else
      last_cumsum = sum(x, mask=.not. is_nan(x))
   end if
   end function last_cumsum
   subroutine costs_mean(p, m)
   type(portfolio_data_t), intent(in) :: p
   real(dp), intent(out) :: m(:)
   real(dp), allocatable :: cc(:, :), rs(:, :)
   integer, allocatable :: bdates(:), rr(:)
   integer :: jj
   cc = get_costs(p, add_total=.false., roll_period=0)
   if (fr == 'B') then
      rs = resample_b_sum(p%dates, cc)
      bdates = date_range(p%dates(1) - 3, p%dates(size(p%dates)), 'B')
      bdates = bdates(size(bdates) - size(rs, 1) + 1:)
   else
      call qis_error('compute_tracking_error_table: only freq B is supported for costs')
   end if
   rr = locate_rows(bdates, start_date, end_date)
   do jj = 1, size(m)
      m(jj) = an*nanmean(rs(rr, jj))
   end do
   end subroutine costs_mean
end subroutine mpd_compute_tracking_error_table

function mpd_compute_tracking_error_implied_by_covar(covar_dates, covar, strategy_weight_dates, &
   strategy_weights, benchmark_weight_dates, benchmark_weights) result(te)
! MultiPortfolioData.compute_tracking_error_implied_by_covar (is_grouped=False): ex-ante
! tracking error of the dated input weights on each covariance date (RiskModel.compute_tre_history)
integer, intent(in) :: covar_dates(:), strategy_weight_dates(:), benchmark_weight_dates(:)
real(dp), intent(in) :: covar(:, :, :), strategy_weights(:, :), benchmark_weights(:, :)
real(dp), allocatable :: te(:)
type(risk_model_t) :: rm
rm = risk_model_new(covar_dates, covar)
te = compute_tre_history(rm, benchmark_weights, strategy_weights, benchmark_weight_dates, &
   strategy_weight_dates)
end function mpd_compute_tracking_error_implied_by_covar

! ---------------------------------------------------------------- tre factsheet helpers

subroutine compute_ex_post_benchmark_series(dates, strategy_nav, benchmark_nav, te_dates, &
   realised_tre, beta_dates, ex_post_beta, ex_post_alpha)
! _compute_ex_post_benchmark_series: 36-month EWMA realised tracking error, and the EWMA (span 36,
! X0 seed, beta prior 1) beta and annualised alpha of monthly strategy on benchmark returns;
! both navs are on dates (NaN = missing)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: strategy_nav(:), benchmark_nav(:)
integer, allocatable, intent(out) :: te_dates(:), beta_dates(:)
real(dp), allocatable, intent(out) :: realised_tre(:), ex_post_beta(:), ex_post_alpha(:)
real(dp), allocatable :: navs(:, :), b(:, :), a(:, :), yp(:, :), xv(:, :), rv(:, :), r2(:, :)
logical, allocatable :: keep(:)
type(tseries) :: mr
integer :: i, n
call compute_ewma_realised_tracking_error(dates, strategy_nav, benchmark_nav, te_dates, realised_tre)
keep = .not. (is_nan(strategy_nav) .and. is_nan(benchmark_nav))
n = count(keep)
allocate (navs(n, 2))
navs(:, 1) = pack(strategy_nav, keep)
navs(:, 2) = pack(benchmark_nav, keep)
do i = 2, n
   where (is_nan(navs(i, :))) navs(i, :) = navs(i - 1, :)
end do
mr = to_returns(ts_new(pack(dates, keep), navs), freq='ME', drop_first=.true.)
n = size(mr%dates)
allocate (b(n, 1), a(n, 1), yp(n, 1), xv(n, 1), rv(n, 1), r2(n, 1))
call compute_ewm_beta_alpha_forecast(mr%x(:, 2), mr%x(:, 1:1), b, a, yp, xv, rv, r2, &
   span=36.0_dp, init_type=INIT_X0, beta_init_value=[1.0_dp])
beta_dates = mr%dates
ex_post_beta = b(:, 1)
ex_post_alpha = a(:, 1)*get_annualization_factor('ME')
end subroutine compute_ex_post_benchmark_series

function compute_ex_ante_benchmark_beta(covar_dates, covar, benchmark_weight_dates, &
   benchmark_weights, portfolio_weight_dates, portfolio_weights, start_date, end_date, &
   beta_dates) result(beta)
! _compute_ex_ante_benchmark_beta: RiskModel.compute_benchmark_beta_history on the covariance
! dates inside the report period
integer, intent(in) :: covar_dates(:), benchmark_weight_dates(:), portfolio_weight_dates(:)
real(dp), intent(in) :: covar(:, :, :), benchmark_weights(:, :), portfolio_weights(:, :)
integer, intent(in), optional :: start_date, end_date
integer, allocatable, intent(out) :: beta_dates(:)
real(dp), allocatable :: beta(:)
type(risk_model_t) :: rm
integer, allocatable :: rows(:)
rows = locate_rows(covar_dates, start_date, end_date)
beta_dates = covar_dates(rows)
if (size(rows) == 0) then
   allocate (beta(0))
   return
end if
rm = risk_model_new(covar_dates(rows), covar(:, :, rows))
beta = compute_benchmark_beta_history(rm, benchmark_weights, portfolio_weights, &
   benchmark_weight_dates, portfolio_weight_dates)
end function compute_ex_ante_benchmark_beta

end module qis_portfolio_analytics
