! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/perf_stats.py and the PerfParams / PerfStat parts of
! qis/perfstats/config.py: performance, risk and risk-adjusted performance tables, drawdowns,
! time under water, drawdown episode tables and benchmark alpha / beta statistics.
module qis_perf_stats
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_dates, only: infer_freq, infer_annualisation_factor, get_annualization_factor, &
   date_range, roll_forward, parse_freq, searchsorted_right
use qis_np_ops, only: nanmean, nanstd, nanmin, nanmax, ffill, nanquantile, nanmedian, &
   first_nonnan_index, last_nonnan_index
use qis_stats, only: skew, kurtosis, t_pvalue_two_sided
use qis_timeseries, only: tseries, df_asfreq
use qis_returns, only: RT_RELATIVE, RT_LOG, returns_dict_t, compute_returns_dict, &
   prices_at_freq, to_returns_arr, compute_excess_returns, returns_col
implicit none
private
public :: perf_params_t, perf_params, perf_table_t, compute_performance_table, &
   compute_risk_table, compute_ra_perf_table, compute_ra_perf_table_with_benchmark, &
   compute_rolling_drawdowns, compute_rolling_drawdown_time_under_water, &
   compute_max_current_drawdown, compute_avg_max_dd, dd_episode_t, &
   compute_drawdowns_stats_table, compute_sharpe_arithmetic, compute_desc_freq_table, &
   prices_at_freq_with_terminal_support, estimate_ols_alpha_beta_simple, perf_stat_names, &
   N_PERF_STATS, get_stat

! column positions of perf_table_t%values, named after qis PerfStat members
integer, parameter :: PS_TOTAL_RETURN = 1, PS_PA_RETURN = 2, PS_PA_EXCESS_RETURN = 3, &
   PS_AN_LOG_RETURN = 4, PS_AN_LOG_EXCESS_RETURN = 5, PS_NAV1 = 6, PS_NUM_YEARS = 7, &
   PS_START_PRICE = 8, PS_END_PRICE = 9, PS_SHARPE_RF0 = 10, PS_SHARPE_EXCESS = 11, &
   PS_SHARPE_LOG_AN = 12, PS_SHARPE_LOG_EXCESS = 13, PS_SORTINO_RATIO = 14, &
   PS_CALMAR_RATIO = 15, PS_VOL = 16, PS_DOWNSIDE_VOL = 17, PS_AVG_LOG_RETURN = 18, &
   PS_AVG_ARITH_RETURN = 19, PS_AN_ARITH_RETURN = 20, PS_AVG_ARITH_EXCESS_RETURN = 21, &
   PS_AN_ARITH_EXCESS_RETURN = 22, PS_SHARPE_ARITH = 23, PS_SHARPE_ARITH_EXCESS = 24, &
   PS_NUM_OBS = 25, PS_MAX_DD = 26, PS_CURRENT_DD = 27, PS_MAX_DD_VOL = 28, PS_WORST = 29, &
   PS_BEST = 30, PS_SKEWNESS = 31, PS_KURTOSIS = 32, PS_EX_POST_TRE = 33, PS_ALPHA = 34, &
   PS_ALPHA_AN = 35, PS_BETA = 36, PS_R2 = 37, PS_ALPHA_PVALUE = 38
integer, parameter :: N_PERF_STATS = 38
public :: PS_TOTAL_RETURN, PS_PA_RETURN, PS_PA_EXCESS_RETURN, PS_AN_LOG_RETURN, &
   PS_AN_LOG_EXCESS_RETURN, PS_NAV1, PS_NUM_YEARS, PS_START_PRICE, PS_END_PRICE, &
   PS_SHARPE_RF0, PS_SHARPE_EXCESS, PS_SHARPE_LOG_AN, PS_SHARPE_LOG_EXCESS, &
   PS_SORTINO_RATIO, PS_CALMAR_RATIO, PS_VOL, PS_DOWNSIDE_VOL, PS_AVG_LOG_RETURN, &
   PS_AVG_ARITH_RETURN, PS_AN_ARITH_RETURN, PS_AVG_ARITH_EXCESS_RETURN, &
   PS_AN_ARITH_EXCESS_RETURN, PS_SHARPE_ARITH, PS_SHARPE_ARITH_EXCESS, PS_NUM_OBS, &
   PS_MAX_DD, PS_CURRENT_DD, PS_MAX_DD_VOL, PS_WORST, PS_BEST, PS_SKEWNESS, PS_KURTOSIS, &
   PS_EX_POST_TRE, PS_ALPHA, PS_ALPHA_AN, PS_BETA, PS_R2, PS_ALPHA_PVALUE

! the qis PerfStat display names, in the column order above
character(len=24), parameter :: perf_stat_names(N_PERF_STATS) = [character(len=24) :: &
   'Total', 'P.a. return', 'P.a. excess return', 'An. log return', 'An. log return ex', &
   '1$ Invested', 'Num Years', 'Start', 'End', 'Sharpe (rf=0)', 'Ex Sharpe', 'Log Sharpe', &
   'Log Ex Sharpe', 'Sortino', 'Calmar', 'Vol', 'DownVol', 'AvgLogReturn', 'Avg Arith Return', &
   'An. arith return', 'Avg Arith Ex return', 'An. arith excess return', 'Sharpe Arith', &
   'Ex Sharpe Arith', 'Num Obs', 'Max DD', 'Current DD', 'Max DD/Vol', 'Worst', 'Best', &
   'Skewness', 'Kurtosis', 'Ex-post TRE', 'Alpha', 'An Alpha', 'Beta', 'R2', 'p-Alpha']

type :: perf_params_t
   ! qis.perfstats.config.PerfParams: sampling frequencies and conventions
   character(len=16) :: freq = 'ME'
   character(len=16) :: freq_vol = 'ME'
   character(len=16) :: freq_skewness = 'ME'
   character(len=16) :: freq_drawdown = 'D'
   character(len=16) :: freq_reg = 'QE'
   character(len=16) :: freq_excess_return = 'ME'
   integer :: return_type = RT_LOG
   logical :: has_rates = .false.
   integer, allocatable :: rate_dates(:)
   real(dp), allocatable :: rates(:)
end type perf_params_t

type :: perf_table_t
   ! risk-adjusted performance table: one row per asset, columns perf_stat_names
   character(len=64), allocatable :: assets(:)
   real(dp), allocatable :: values(:, :)       ! (n_assets, N_PERF_STATS)
   integer, allocatable :: start_date(:), end_date(:)
end type perf_table_t

type :: dd_episode_t
   ! one row of compute_drawdowns_stats_table
   integer :: start = 0, trough = 0, end = 0
   real(dp) :: max_dd = 0.0_dp, days_dd = 0.0_dp, days_to_trough = 0.0_dp, &
      days_recovery = 0.0_dp, peak = 0.0_dp, bottom = 0.0_dp, recovery = 0.0_dp
   logical :: is_recovered = .false.
end type dd_episode_t

contains

function perf_params(freq, freq_vol, freq_skewness, freq_drawdown, freq_reg, return_type, &
   rate_dates, rates) result(p)
! PerfParams(...) with its __post_init__: freq, when given, sets freq_vol, freq_reg and
! freq_excess_return
character(len=*), intent(in), optional :: freq, freq_vol, freq_skewness, freq_drawdown, freq_reg
integer, intent(in), optional :: return_type, rate_dates(:)
real(dp), intent(in), optional :: rates(:)
type(perf_params_t) :: p
if (present(freq_vol)) p%freq_vol = freq_vol
if (present(freq_skewness)) p%freq_skewness = freq_skewness
if (present(freq_drawdown)) p%freq_drawdown = freq_drawdown
if (present(freq_reg)) p%freq_reg = freq_reg
if (present(return_type)) p%return_type = return_type
if (present(freq)) then
   if (len_trim(freq) > 0) then
      p%freq = freq
      p%freq_vol = freq
      p%freq_excess_return = freq
      p%freq_reg = freq
   end if
end if
if (present(rates) .and. present(rate_dates)) then
   p%has_rates = .true.
   p%rate_dates = rate_dates
   p%rates = rates
end if
end function perf_params

real(dp) function get_stat(table, asset, stat) result(v)
! value of statistic stat (a PS_* constant) for the asset with the given name
type(perf_table_t), intent(in) :: table
character(len=*), intent(in) :: asset
integer, intent(in) :: stat
integer :: i
v = nan()
do i = 1, size(table%assets)
   if (trim(table%assets(i)) == trim(asset)) v = table%values(i, stat)
end do
end function get_stat

! ------------------------------------------------------------ sampling helpers

function prices_at_freq_with_terminal_support(prices, freq) result(s)
! _prices_at_freq_with_terminal_support: sampled prices that stop at each column's last
! observation
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: freq
type(tseries) :: s
integer :: j, k
s = prices_at_freq(prices, freq)
do j = 1, size(prices%x, 2)
   k = last_nonnan_index(prices%x(:, j))
   if (k == 0) then
      s%x(:, j) = nan()
   else
      where (s%dates > prices%dates(k)) s%x(:, j) = nan()
   end if
end do
end function prices_at_freq_with_terminal_support

subroutine drawdown_path(prices, sampled, j, dates, path)
! _drawdown_paths_with_terminal_observation for column j
type(tseries), intent(in) :: prices, sampled
integer, intent(in) :: j
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: path(:)
integer :: i0, i1, k
i0 = first_nonnan_index(sampled%x(:, j))
i1 = last_nonnan_index(sampled%x(:, j))
if (i0 == 0) then
   allocate (dates(0), path(0))
else
   dates = sampled%dates(i0:i1)
   path = sampled%x(i0:i1, j)
end if
k = last_nonnan_index(prices%x(:, j))
if (k > 0) then
   if (size(dates) == 0) then
      dates = [prices%dates(k)]
      path = [prices%x(k, j)]
   else if (prices%dates(k) > dates(size(dates))) then
      dates = [dates, prices%dates(k)]
      path = [path, prices%x(k, j)]
   end if
end if
end subroutine drawdown_path

! ------------------------------------------------------------ drawdowns

pure function compute_rolling_drawdowns(prices) result(dd)
! compute_rolling_drawdowns: price / expanding max - 1, forward filled
real(dp), intent(in) :: prices(:)
real(dp) :: dd(size(prices))
real(dp) :: peak
logical :: have_peak
integer :: i
have_peak = .false.
peak = nan()
do i = 1, size(prices)
   if (.not. is_nan(prices(i))) then
      if (.not. have_peak) then
         peak = prices(i)
         have_peak = .true.
      else
         peak = max(peak, prices(i))
      end if
      dd(i) = prices(i)/peak - 1.0_dp
   else if (i > 1) then
      dd(i) = dd(i - 1)
   else
      dd(i) = nan()
   end if
end do
end function compute_rolling_drawdowns

pure subroutine compute_max_current_drawdown(prices, max_dd, current_dd)
! compute_max_current_drawdown
real(dp), intent(in) :: prices(:)
real(dp), intent(out) :: max_dd, current_dd
real(dp) :: dd(size(prices))
dd = compute_rolling_drawdowns(prices)
max_dd = nanmin(dd)
if (size(dd) > 0) then
   current_dd = dd(size(dd))
else
   current_dd = nan()
end if
end subroutine compute_max_current_drawdown

subroutine compute_rolling_drawdown_time_under_water(dates, prices, sampling_freq, &
   out_dates, drawdown, time_under_water)
! compute_rolling_drawdown_time_under_water: on the sampling_freq grid ('D' or 'B') the
! drawdown and the number of consecutive grid points below the running peak
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:)
character(len=*), intent(in), optional :: sampling_freq
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: drawdown(:), time_under_water(:)
real(dp), allocatable :: p(:)
character(len=:), allocatable :: sf
real(dp) :: peak, run
integer :: i, k
logical :: have_peak
sf = 'D'
if (present(sampling_freq)) sf = sampling_freq
! asfreq(freq, method='ffill') over [first, last] and then ffill
out_dates = date_range(dates(1), dates(size(dates)), sf)
allocate (p(size(out_dates)))
do i = 1, size(out_dates)
   k = searchsorted_right(dates, out_dates(i))
   if (k >= 1) then
      p(i) = prices(k)
   else
      p(i) = nan()
   end if
end do
p = ffill(p)
drawdown = compute_rolling_drawdowns(p)
allocate (time_under_water(size(p)))
have_peak = .false.
peak = nan()
run = 0.0_dp
do i = 1, size(p)
   if (.not. is_nan(p(i))) then
      if (.not. have_peak) then
         peak = p(i); have_peak = .true.
      else
         peak = max(peak, p(i))
      end if
   end if
   if (have_peak .and. .not. is_nan(p(i)) .and. p(i) < peak) then
      run = run + 1.0_dp
   else
      run = 0.0_dp
   end if
   time_under_water(i) = run
end do
end subroutine compute_rolling_drawdown_time_under_water

subroutine compute_avg_max_dd(ds, avg, quant, extreme, last, is_max, q)
! compute_avg_max_dd: (avg, quantile, extreme, last) of a drawdown / time-under-water series
real(dp), intent(in) :: ds(:)
real(dp), intent(out) :: avg, quant, extreme, last
logical, intent(in), optional :: is_max
real(dp), intent(in), optional :: q
real(dp) :: x(size(ds)), qq
logical :: mx
mx = .true.
if (present(is_max)) mx = is_max
qq = 0.1_dp
if (present(q)) qq = q
if (mx) then
   x = merge(ds, nan(), ds >= 0.0_dp)
   quant = nanquantile(x, 1.0_dp - qq)
   extreme = nanmax(x)
else
   x = merge(ds, nan(), ds <= 0.0_dp)
   quant = nanquantile(x, qq)
   extreme = nanmin(x)
end if
avg = nanmean(x)
last = ds(size(ds))
end subroutine compute_avg_max_dd

function compute_drawdowns_stats_table(dates, price, max_num, freq) result(episodes)
! compute_drawdowns_stats_table: drawdown episodes sorted by depth then start date.
! freq = '' keeps the original grid and measures durations in observations.
integer, intent(in) :: dates(:)
real(dp), intent(in) :: price(:)
integer, intent(in), optional :: max_num
character(len=*), intent(in), optional :: freq
type(dd_episode_t), allocatable :: episodes(:)
type(dd_episode_t), allocatable :: tmp(:)
integer, allocatable :: d(:), idx(:)
real(dp), allocatable :: p(:), dd(:)
character(len=:), allocatable :: f
integer :: i, k, n, ne, first_uw, last_uw, peak_pos, rec_pos, end_pos, trough_pos, j
logical :: recovered
f = 'D'
if (present(freq)) f = freq
if (len_trim(f) > 0) then
   d = date_range(dates(1), dates(size(dates)), f)
   allocate (p(size(d)))
   do i = 1, size(d)
      k = searchsorted_right(dates, d(i))
      p(i) = price(k)
   end do
else
   d = dates
   p = price
end if
p = ffill(p)
dd = compute_rolling_drawdowns(p)
n = size(p)
allocate (tmp(n))
ne = 0
i = 1
do while (i <= n)
   if (.not. (dd(i) < 0.0_dp)) then
      i = i + 1
      cycle
   end if
   first_uw = i
   do while (i <= n)
      if (.not. (dd(i) < 0.0_dp)) exit
      i = i + 1
   end do
   last_uw = i - 1
   peak_pos = 0
   do k = first_uw - 1, 1, -1
      if (dd(k) == 0.0_dp) then
         peak_pos = k
         exit
      end if
   end do
   if (peak_pos == 0) cycle
   do while (peak_pos > 1)
      if (.not. (p(peak_pos - 1) == p(peak_pos) .and. dd(peak_pos - 1) == 0.0_dp)) exit
      peak_pos = peak_pos - 1
   end do
   rec_pos = last_uw + 1
   recovered = .false.
   if (rec_pos <= n) recovered = dd(rec_pos) >= 0.0_dp
   if (recovered) then
      end_pos = rec_pos
   else
      end_pos = last_uw
   end if
   trough_pos = first_uw - 1 + minloc(dd(first_uw:last_uw), dim=1)
   ne = ne + 1
   tmp(ne)%start = d(peak_pos)
   tmp(ne)%trough = d(trough_pos)
   tmp(ne)%end = d(end_pos)
   tmp(ne)%max_dd = dd(trough_pos)
   tmp(ne)%days_dd = duration(peak_pos, end_pos)
   tmp(ne)%days_to_trough = duration(peak_pos, trough_pos)
   tmp(ne)%days_recovery = duration(trough_pos, end_pos)
   tmp(ne)%peak = p(peak_pos)
   tmp(ne)%bottom = p(trough_pos)
   tmp(ne)%recovery = p(end_pos)
   tmp(ne)%is_recovered = recovered
end do
! stable sort by (max_dd, start)
allocate (idx(ne))
idx = [(i, i=1, ne)]
do i = 2, ne
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (.not. greater(tmp(idx(j)), tmp(k))) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
episodes = tmp(idx)
if (present(max_num)) episodes = episodes(1:min(max_num, ne))
contains
real(dp) function duration(a, b)
   integer, intent(in) :: a, b
   if (len_trim(f) == 0) then
      duration = real(b - a, dp)
   else
      duration = real(d(b) - d(a), dp)
   end if
end function duration
logical function greater(e1, e2)
   type(dd_episode_t), intent(in) :: e1, e2
   greater = e1%max_dd > e2%max_dd .or. (e1%max_dd == e2%max_dd .and. e1%start > e2%start)
end function greater
end function compute_drawdowns_stats_table

! ------------------------------------------------------------ tables

function compute_performance_table(prices, params) result(t)
! compute_performance_table: compute_returns_dict per asset on its own non-missing history
type(tseries), intent(in) :: prices
type(perf_params_t), intent(in) :: params
type(perf_table_t) :: t
type(returns_dict_t) :: d
logical, allocatable :: ok(:)
integer :: j, n
n = size(prices%x, 2)
allocate (t%assets(n), t%values(n, N_PERF_STATS), t%start_date(n), t%end_date(n))
t%assets = prices%names
t%values = nan()
t%start_date = 0; t%end_date = 0
do j = 1, n
   ok = .not. is_nan(prices%x(:, j))
   if (params%has_rates) then
      d = compute_returns_dict(pack(prices%dates, ok), pack(prices%x(:, j), ok), &
         params%rate_dates, params%rates)
   else
      d = compute_returns_dict(pack(prices%dates, ok), pack(prices%x(:, j), ok))
   end if
   t%values(j, PS_TOTAL_RETURN) = d%total_return
   t%values(j, PS_PA_RETURN) = d%pa_return
   t%values(j, PS_PA_EXCESS_RETURN) = d%pa_excess_return
   t%values(j, PS_AN_LOG_RETURN) = d%an_log_return
   t%values(j, PS_AN_LOG_EXCESS_RETURN) = d%an_log_excess_return
   t%values(j, PS_NAV1) = d%nav1
   t%values(j, PS_NUM_YEARS) = d%num_years
   t%values(j, PS_START_PRICE) = d%start_price
   t%values(j, PS_END_PRICE) = d%end_price
   t%start_date(j) = d%start_date
   t%end_date(j) = d%end_date
end do
end function compute_performance_table

function compute_risk_table(prices, params) result(t)
! compute_risk_table: volatility, downside vol, arithmetic Sharpe family, drawdowns,
! best / worst returns, skewness and kurtosis per asset.
! The return panels keep their (NaN) first row instead of dropping it (every statistic below
! ignores missing values, so the results are those of the dropped panels), and a panel or
! sampled series equal to another one is shared through a pointer rather than recomputed or
! copied: large temporaries dominate the cost on long daily panels.
type(tseries), intent(in) :: prices
type(perf_params_t), intent(in) :: params
type(perf_table_t) :: t
type(tseries), target :: s_vol, s_dd_own, s_skew_own
type(tseries), pointer :: s_dd, s_skew
real(dp), allocatable, target :: r_vol(:, :), r_skew_own(:, :), r_arith_own(:, :), r_ex_own(:, :)
real(dp), pointer :: r_skew(:, :), r_arith(:, :), r_ex(:, :)
real(dp), allocatable :: path(:), pr(:), neg(:), col(:)
integer, allocatable :: pdates(:)
real(dp) :: af, vol_dt, vol, mdd, cdd, m_arith, m_ex
integer :: j, n, n_obs, i
n = size(prices%x, 2)
allocate (t%assets(n), t%values(n, N_PERF_STATS), t%start_date(n), t%end_date(n))
t%assets = prices%names
t%values = nan()
t%start_date = 0; t%end_date = 0
s_vol = prices_at_freq_with_terminal_support(prices, params%freq_vol)
if (params%freq_drawdown == params%freq_vol) then
   s_dd => s_vol
else
   s_dd_own = prices_at_freq_with_terminal_support(prices, params%freq_drawdown)
   s_dd => s_dd_own
end if
if (params%freq_skewness == params%freq_vol) then
   s_skew => s_vol
else
   s_skew_own = prices_at_freq_with_terminal_support(prices, params%freq_skewness)
   s_skew => s_skew_own
end if
af = infer_annualisation_factor(s_vol%dates)
vol_dt = sqrt(af)
call returns_nan_first(s_vol%x, params%return_type, r_vol)
if (params%freq_skewness == params%freq_vol) then
   r_skew => r_vol
else
   call returns_nan_first(s_skew%x, params%return_type, r_skew_own)
   r_skew => r_skew_own
end if
if (params%return_type == RT_RELATIVE) then
   r_arith => r_vol
else
   call returns_nan_first(s_vol%x, RT_RELATIVE, r_arith_own)
   r_arith => r_arith_own
end if
if (params%has_rates) then
   call returns_nan_first(s_vol%x, RT_RELATIVE, r_ex_own)
   r_ex_own = compute_excess_returns(s_vol%dates, r_ex_own, params%rate_dates, params%rates)
   r_ex_own(1, :) = nan()
   r_ex => r_ex_own
else
   r_ex => r_arith
end if
do j = 1, n
   n_obs = count(.not. is_nan(s_vol%x(:, j)))
   n_obs = max(n_obs - 1, 0)
   t%values(j, PS_NUM_OBS) = n_obs
   if (n_obs == 0) cycle
   i = first_nonnan_index(s_vol%x(:, j))
   t%start_date(j) = s_vol%dates(i)
   t%end_date(j) = s_vol%dates(last_nonnan_index(s_vol%x(:, j)))
   vol = nanstd(r_vol(:, j), 1)*vol_dt
   t%values(j, PS_VOL) = vol
   col = pack(r_vol(:, j), .not. is_nan(r_vol(:, j)))
   neg = pack(col, col < 0.0_dp)
   if (size(neg) >= 2) t%values(j, PS_DOWNSIDE_VOL) = vol_dt*sqrt(sum((neg - sum(neg)/size(neg))**2) &
      /(size(neg) - 1))
   t%values(j, PS_AVG_LOG_RETURN) = nanmean(r_vol(:, j))
   m_arith = nanmean(r_arith(:, j))
   t%values(j, PS_AVG_ARITH_RETURN) = m_arith
   t%values(j, PS_AN_ARITH_RETURN) = af*m_arith
   t%values(j, PS_SHARPE_ARITH) = vol_dt*m_arith/nanstd(r_arith(:, j), 1)
   m_ex = nanmean(r_ex(:, j))
   t%values(j, PS_AVG_ARITH_EXCESS_RETURN) = m_ex
   t%values(j, PS_AN_ARITH_EXCESS_RETURN) = af*m_ex
   t%values(j, PS_SHARPE_ARITH_EXCESS) = vol_dt*m_ex/nanstd(r_ex(:, j), 1)
   call drawdown_path(prices, s_dd, j, pdates, path)
   if (size(path) > 0) then
      call compute_max_current_drawdown(path, mdd, cdd)
      t%values(j, PS_MAX_DD) = mdd
      t%values(j, PS_CURRENT_DD) = cdd
      if (size(path) > 1) then
         pr = path(2:)/path(:size(path) - 1) - 1.0_dp
         t%values(j, PS_WORST) = nanmin(pr)
         t%values(j, PS_BEST) = nanmax(pr)
      end if
   end if
   if (vol > 0.0_dp) t%values(j, PS_MAX_DD_VOL) = t%values(j, PS_MAX_DD)/vol
   col = pack(r_skew(:, j), .not. is_nan(r_skew(:, j)))
   if (size(col) > 2) t%values(j, PS_SKEWNESS) = skew(col, bias=.false.)
   if (size(col) > 3) t%values(j, PS_KURTOSIS) = kurtosis(col, bias=.false.)
end do
contains
subroutine returns_nan_first(px, rt, r)
   ! returns of px at type rt with the first row missing (the dropped row of qis)
   real(dp), intent(in) :: px(:, :)
   integer, intent(in) :: rt
   real(dp), allocatable, intent(inout) :: r(:, :)
   integer :: k
   if (allocated(r)) deallocate (r)
   allocate (r(size(px, 1), size(px, 2)))
   do k = 1, size(px, 2)
      call returns_col(px(:, k), r(:, k), rt, .false.)
   end do
   if (size(r, 1) > 0) r(1, :) = nan()
end subroutine returns_nan_first
end function compute_risk_table

function compute_ra_perf_table(prices, params) result(t)
! compute_ra_perf_table: performance table + risk table + Sharpe / Sortino / Calmar ratios.
! Without params the frequency is inferred from the index as PerfParams(freq=infer_freq).
type(tseries), intent(in) :: prices
type(perf_params_t), intent(in), optional :: params
type(perf_table_t) :: t, risk, ratio
type(perf_params_t) :: p
integer, parameter :: risk_cols(*) = [PS_VOL, PS_DOWNSIDE_VOL, PS_AVG_LOG_RETURN, &
   PS_AVG_ARITH_RETURN, PS_AN_ARITH_RETURN, PS_AVG_ARITH_EXCESS_RETURN, &
   PS_AN_ARITH_EXCESS_RETURN, PS_SHARPE_ARITH, PS_SHARPE_ARITH_EXCESS, PS_NUM_OBS, PS_MAX_DD, &
   PS_CURRENT_DD, PS_MAX_DD_VOL, PS_WORST, PS_BEST, PS_SKEWNESS, PS_KURTOSIS]
real(dp), allocatable :: vol(:), dvol(:), mdd(:)
integer :: j
if (present(params)) then
   p = params
else
   p = perf_params(freq=infer_freq(prices%dates))
end if
t = compute_performance_table(prices, p)
risk = compute_risk_table(prices, p)
ratio = compute_performance_table(prices_at_freq_with_terminal_support(prices, p%freq_vol), p)
vol = risk%values(:, PS_VOL)
dvol = risk%values(:, PS_DOWNSIDE_VOL)
mdd = risk%values(:, PS_MAX_DD)
t%values(:, PS_SHARPE_RF0) = ratio%values(:, PS_PA_RETURN)/vol
t%values(:, PS_SHARPE_EXCESS) = ratio%values(:, PS_PA_EXCESS_RETURN)/vol
t%values(:, PS_SHARPE_LOG_AN) = ratio%values(:, PS_AN_LOG_RETURN)/vol
t%values(:, PS_SHARPE_LOG_EXCESS) = ratio%values(:, PS_AN_LOG_EXCESS_RETURN)/vol
do j = 1, size(vol)
   if (dvol(j) > 0.0_dp) then
      t%values(j, PS_SORTINO_RATIO) = ratio%values(j, PS_PA_EXCESS_RETURN)/dvol(j)
   else
      t%values(j, PS_SORTINO_RATIO) = nan()
   end if
   if (mdd(j) < 0.0_dp) then
      t%values(j, PS_CALMAR_RATIO) = t%values(j, PS_PA_EXCESS_RETURN)/(-mdd(j))
   else
      t%values(j, PS_CALMAR_RATIO) = nan()
   end if
end do
t%values(:, risk_cols) = risk%values(:, risk_cols)
end function compute_ra_perf_table

function compute_ra_perf_table_with_benchmark(prices, benchmark, params, is_log_returns) &
   result(t)
! compute_ra_perf_table_with_benchmark: adds ex-post tracking error and the OLS alpha, beta,
! R2 and alpha p-value of each asset's returns at freq_reg on the benchmark column
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: benchmark
type(perf_params_t), intent(in), optional :: params
logical, intent(in), optional :: is_log_returns
type(perf_table_t) :: t
type(perf_params_t) :: p
type(tseries) :: s
real(dp), allocatable :: r(:, :), active(:)
real(dp) :: alpha, beta, r2, pval, af
integer :: jb, j
logical, allocatable :: ok(:)
logical :: log_r
if (present(params)) then
   p = params
else
   p = perf_params(freq=infer_freq(prices%dates))
end if
log_r = .false.
if (present(is_log_returns)) log_r = is_log_returns
jb = 0
do j = 1, size(prices%names)
   if (trim(prices%names(j)) == trim(benchmark)) jb = j
end do
if (jb == 0) call qis_error(trim(benchmark)//' is not in prices')
t = compute_ra_perf_table(prices, p)
s = prices_at_freq_with_terminal_support(prices, p%freq_reg)
r = to_returns_arr(s%x, is_log_returns=log_r)
if (p%has_rates) r = compute_excess_returns(s%dates, r, p%rate_dates, p%rates)
af = get_annualization_factor(p%freq_reg)
do j = 1, size(r, 2)
   ok = .not. (is_nan(r(:, jb)) .or. is_nan(r(:, j)))
   if (count(ok) < 2) then
      alpha = nan(); beta = nan(); r2 = nan(); pval = nan()
   else
      call estimate_ols_alpha_beta_simple(pack(r(:, jb), ok), pack(r(:, j), ok), alpha, &
         beta, r2, pval)
   end if
   t%values(j, PS_ALPHA) = alpha
   t%values(j, PS_ALPHA_AN) = af*alpha
   t%values(j, PS_BETA) = beta
   t%values(j, PS_R2) = r2
   t%values(j, PS_ALPHA_PVALUE) = pval
   active = merge(r(:, j) - r(:, jb), nan(), is_finite(r(:, j)) .and. is_finite(r(:, jb)))
   if (count(.not. is_nan(active)) >= 2) then
      t%values(j, PS_EX_POST_TRE) = sqrt(af)*nanstd(active, 1)
   else
      t%values(j, PS_EX_POST_TRE) = nan()
   end if
end do
if (is_finite(t%values(jb, PS_BETA))) t%values(jb, PS_ALPHA_PVALUE) = 1.0_dp
end function compute_ra_perf_table_with_benchmark

subroutine estimate_ols_alpha_beta_simple(x, y, alpha, beta, r2, alpha_pvalue)
! qis.utils.regression.estimate_ols_alpha_beta for order=1 with intercept:
! y = alpha + beta x + e, with the conventional OLS p-value of alpha
real(dp), intent(in) :: x(:), y(:)
real(dp), intent(out) :: alpha, beta, r2, alpha_pvalue
real(dp) :: mx, my, sxx, sxy, ssr, tss, s2, se_alpha
integer :: n
n = size(x)
mx = sum(x)/n
my = sum(y)/n
sxx = sum((x - mx)**2)
if (n < 2 .or. sxx <= 0.0_dp .or. all(x == x(1))) then
   alpha = nan(); beta = nan(); r2 = nan(); alpha_pvalue = nan()
   return
end if
sxy = sum((x - mx)*(y - my))
beta = sxy/sxx
alpha = my - beta*mx
ssr = sum((y - alpha - beta*x)**2)
tss = sum((y - my)**2)
if (tss > 0.0_dp) then
   r2 = 1.0_dp - ssr/tss
else
   r2 = nan()
end if
if (n > 2) then
   s2 = ssr/(n - 2)
   se_alpha = sqrt(s2*(1.0_dp/n + mx*mx/sxx))
   if (se_alpha > 0.0_dp) then
      alpha_pvalue = t_pvalue_two_sided(alpha/se_alpha, real(n - 2, dp))
   else
      alpha_pvalue = nan()
   end if
else
   alpha_pvalue = nan()
end if
end subroutine estimate_ols_alpha_beta_simple

real(dp) function compute_sharpe_arithmetic(returns, af, ddof) result(sr)
! compute_sharpe_arithmetic: sqrt(af) * mean / std of periodic returns
real(dp), intent(in) :: returns(:)
real(dp), intent(in) :: af
integer, intent(in), optional :: ddof
integer :: dd
dd = 1
if (present(ddof)) dd = ddof
sr = sqrt(af)*nanmean(returns)/nanstd(returns, dd)
end function compute_sharpe_arithmetic

subroutine compute_desc_freq_table(dates, x, freq, table, period_dates, period_sums)
! compute_desc_freq_table with agg_func = sum: per-period sums at freq (e.g. 'YE'), then
! columns (Avg, Std, -1std quantile 0.16, Median, +1std quantile 0.84) per input column
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in), optional :: freq
real(dp), allocatable, intent(out) :: table(:, :)
integer, allocatable, intent(out), optional :: period_dates(:)
real(dp), allocatable, intent(out), optional :: period_sums(:, :)
character(len=:), allocatable :: f
integer, allocatable :: bins(:)
real(dp), allocatable :: agg(:, :)
integer :: i, k, j
f = 'YE'
if (present(freq)) f = freq
bins = date_range(roll_forward(dates(1), parse_freq(f)), roll_forward(dates(size(dates)), &
   parse_freq(f)), f)
allocate (agg(size(bins), size(x, 2)))
agg = 0.0_dp
do i = 1, size(dates)
   k = searchsorted_right(bins, dates(i) - 1) + 1  ! first bin end >= date
   do j = 1, size(x, 2)
      if (.not. is_nan(x(i, j))) agg(k, j) = agg(k, j) + x(i, j)
   end do
end do
allocate (table(size(x, 2), 5))
do j = 1, size(x, 2)
   table(j, 1) = nanmean(agg(:, j))
   table(j, 2) = nanstd(agg(:, j), 1)
   table(j, 3) = nanquantile(agg(:, j), 0.16_dp)
   table(j, 4) = nanmedian(agg(:, j))
   table(j, 5) = nanquantile(agg(:, j), 0.84_dp)
end do
if (present(period_dates)) period_dates = bins
if (present(period_sums)) period_sums = agg
end subroutine compute_desc_freq_table

end module qis_perf_stats
