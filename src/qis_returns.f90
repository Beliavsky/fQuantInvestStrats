! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/returns.py: the return conventions of the stack - prices to
! returns, returns to nav and back, total / per-annum returns, excess returns over a cash
! rate, sampled volatilities, fees, leverage and portfolio aggregation.
!
! Panels are x(t, n) with rows = dates (serial days, see qis_dates) and columns = assets;
! NaN marks a missing value. Functions taking a tseries mirror the pandas-level API, the
! array versions are the numerical kernels.
module qis_returns
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_dates, only: generate_dates_schedule, infer_annualisation_factor, searchsorted_right, &
   searchsorted_left, CALENDAR_DAYS_PER_YEAR_SHARPE, month_end, date_to_ymd, &
   generate_sample_dates
use qis_np_ops, only: ffill, first_nonnan_index, last_nonnan_index, first_nonnan_values, &
   last_nonnan_values, ffill_between_nans, nanmean, nansum, cov, var
use qis_timeseries, only: tseries, df_asfreq, reindex_ffill, ts_new
implicit none
private
public :: RT_RELATIVE, RT_LOG, RT_DIFFERENCE, RT_LEVEL, RT_LEVEL0, returns_dict_t, returns_col, &
   compute_num_days, compute_num_years, prices_at_freq, to_returns, to_returns_arr, &
   to_zero_first_nonnan_returns, returns_to_nav, returns_to_nav_ts, log_returns_to_nav, &
   compute_total_return, compute_pa_return, compute_returns_dict, multiply_df_by_dt, &
   compute_excess_returns, compute_excess_return_navs, compute_pa_excess_compounded_returns, &
   estimate_vol, compute_sampled_vols, adjust_component_navs_to_portfolio, &
   compute_net_return_ex_perf_man_fees, compute_net_navs_ex_perf_man_fees, &
   long_short_to_relative_nav, to_portfolio_returns, portfolio_returns_to_nav, &
   get_excess_returns_nav, lever_returns, delever_returns, implied_leverage, &
   to_quarterly_returns, prices_to_scaled_nav, to_total_returns, to_factor_returns, &
   periodic_financing_rate

! qis.perfstats.config.ReturnTypes
integer, parameter :: RT_RELATIVE = 1, RT_LOG = 2, RT_DIFFERENCE = 3, RT_LEVEL = 4, RT_LEVEL0 = 5

type :: returns_dict_t
   ! output of compute_returns_dict for one price series
   real(dp) :: total_return = 0.0_dp, pa_return = 0.0_dp, pa_excess_return = 0.0_dp
   real(dp) :: an_log_return = 0.0_dp, an_log_excess_return = 0.0_dp, nav1 = 0.0_dp
   real(dp) :: num_years = 0.0_dp, start_price = 0.0_dp, end_price = 0.0_dp
   integer :: start_date = 0, end_date = 0
end type returns_dict_t

contains

! ------------------------------------------------------------ calendar helpers

pure integer function compute_num_days(dates)
! compute_num_days: calendar days between first and last date, at least 1
integer, intent(in) :: dates(:)
compute_num_days = max(dates(size(dates)) - dates(1), 1)
end function compute_num_days

pure real(dp) function compute_num_years(dates, days_per_year)
! compute_num_years: calendar days / 365.25
integer, intent(in) :: dates(:)
real(dp), intent(in), optional :: days_per_year
real(dp) :: dpy
dpy = CALENDAR_DAYS_PER_YEAR_SHARPE
if (present(days_per_year)) dpy = days_per_year
compute_num_years = compute_num_days(dates)/dpy
end function compute_num_years

! ------------------------------------------------------------ prices to returns

function prices_at_freq(prices, freq, include_start_date, include_end_date, ffill_nans) &
   result(out)
! prices_at_freq: resample prices to freq ('' keeps the grid and only forward fills)
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: freq
logical, intent(in), optional :: include_start_date, include_end_date, ffill_nans
type(tseries) :: out
logical :: do_fill
do_fill = .true.
if (present(ffill_nans)) do_fill = ffill_nans
if (present(freq)) then
   if (len_trim(freq) > 0) then
      out = df_asfreq(prices, freq, include_start_date, include_end_date, do_fill)
      return
   end if
end if
out = prices
if (do_fill) out%x = ffill(out%x)
end function prices_at_freq

function to_returns_arr(prices, return_type, is_log_returns, is_first_zero) result(r)
! numerical kernel of to_returns on a fixed grid: invalid endpoints give NaN
real(dp), intent(in) :: prices(:, :)
integer, intent(in), optional :: return_type
logical, intent(in), optional :: is_log_returns, is_first_zero
real(dp) :: r(size(prices, 1), size(prices, 2))
integer :: j
do j = 1, size(prices, 2)
   call returns_col(prices(:, j), r(:, j), resolve_return_type(return_type, is_log_returns), .false.)
end do
if (present(is_first_zero)) then
   if (is_first_zero) r = to_zero_first_nonnan_returns(r, 0)
end if
end function to_returns_arr

integer function resolve_return_type(return_type, is_log_returns) result(rt)
integer, intent(in), optional :: return_type
logical, intent(in), optional :: is_log_returns
rt = RT_RELATIVE
if (present(return_type)) rt = return_type
if (present(is_log_returns)) then
   if (is_log_returns) rt = RT_LOG
end if
if (all(rt /= [RT_LOG, RT_RELATIVE, RT_DIFFERENCE, RT_LEVEL, RT_LEVEL0])) &
   call qis_error("to_returns: unknown return_type")
end function resolve_return_type

subroutine returns_col(x, r, rt, fill)
! returns of one price column (to_returns_arr), optionally of its forward-filled values
! (fill = ffill applied first, done on the fly); finiteness is tested inline (abs(v) <= huge
! is false for NaN and infinities) and the return type is selected outside the loops
real(dp), intent(in) :: x(:)
real(dp), intent(out) :: r(:)
integer, intent(in) :: rt
logical, intent(in) :: fill
real(dp) :: p0, p1, qnan, l0, l1
logical :: have_l0, ok
integer :: i, nt
nt = size(x)
qnan = nan()
if (nt == 0) return
p0 = x(1)
select case (rt)
case (RT_LEVEL)
   r(1) = merge(p0, qnan, abs(p0) <= huge(p0))
case default
   r(1) = qnan
end select
if (rt == RT_LOG) then
   ! log(p1) is carried over as the next log(p0): one log per observation (the same values as
   ! log(p1) - log(p0), which is the costly part of log returns)
   have_l0 = .false.
   do i = 2, nt
      p1 = x(i)
      if (fill .and. p1 /= p1) p1 = p0
      r(i) = qnan
      ok = .false.
      if (abs(p0) <= huge(p0) .and. abs(p1) <= huge(p1)) ok = p1 > 0.0_dp .and. p0 > 0.0_dp
      if (ok) then
         if (.not. have_l0) l0 = log(p0)
         l1 = log(p1)
         r(i) = l1 - l0
         l0 = l1
      end if
      have_l0 = ok
      p0 = p1
   end do
   return
end if
do i = 2, nt
   p1 = x(i)
   if (fill .and. p1 /= p1) p1 = p0
   select case (rt)
   case (RT_RELATIVE)
      r(i) = qnan
      if (abs(p0) <= huge(p0) .and. abs(p1) <= huge(p1)) then
         if (p1 > 0.0_dp .and. p0 > 0.0_dp) r(i) = p1/p0 - 1.0_dp
      end if
   case (RT_DIFFERENCE)
      r(i) = qnan
      if (abs(p0) <= huge(p0) .and. abs(p1) <= huge(p1)) r(i) = p1 - p0
   case (RT_LEVEL)
      r(i) = merge(p1, qnan, abs(p1) <= huge(p1))
   case (RT_LEVEL0)
      r(i) = merge(p0, qnan, abs(p0) <= huge(p0))
   end select
   p0 = p1
end do
end subroutine returns_col

function to_returns(prices, return_type, is_log_returns, freq, include_start_date, &
   include_end_date, ffill_nans, drop_first, is_first_zero) result(out)
! to_returns: convert prices to returns with resampling at freq
type(tseries), intent(in) :: prices
integer, intent(in), optional :: return_type
logical, intent(in), optional :: is_log_returns, include_start_date, include_end_date, &
   ffill_nans, drop_first, is_first_zero
character(len=*), intent(in), optional :: freq
type(tseries) :: out, p
logical :: zero_first, drop, resample, do_fill
integer :: rt, j
resample = .false.
if (present(freq)) resample = len_trim(freq) > 0
if (resample) then
   p = prices_at_freq(prices, freq, include_start_date, include_end_date, ffill_nans)
   out%names = p%names
   out%dates = p%dates
   out%x = to_returns_arr(p%x, return_type, is_log_returns)
else
   ! no resampling: forward fill (prices_at_freq) and returns in one pass per column, written
   ! directly into the result
   do_fill = .true.
   if (present(ffill_nans)) do_fill = ffill_nans
   rt = resolve_return_type(return_type, is_log_returns)
   out%names = prices%names
   out%dates = prices%dates
   allocate (out%x(size(prices%x, 1), size(prices%x, 2)))
   do j = 1, size(prices%x, 2)
      call returns_col(prices%x(:, j), out%x(:, j), rt, do_fill)
   end do
end if
zero_first = .false.; drop = .false.
if (present(is_first_zero)) zero_first = is_first_zero
if (present(drop_first)) drop = drop_first
if (zero_first) then
   out%x = to_zero_first_nonnan_returns(out%x, 0)
else if (drop .and. size(out%dates) > 0) then
   out%dates = out%dates(2:)
   out%x = out%x(2:, :)
end if
end function to_returns

function to_factor_returns(prices, return_types) result(out)
! to_factor_returns: per-column LOG or DIFFERENCE changes
type(tseries), intent(in) :: prices
integer, intent(in), optional :: return_types(:)
type(tseries) :: out
integer :: j
out = prices
out%x = ffill(prices%x)
do j = 1, size(prices%x, 2)
   if (present(return_types)) then
      if (return_types(j) /= RT_LOG .and. return_types(j) /= RT_DIFFERENCE) &
         call qis_error('to_factor_returns: factor changes support RT_LOG and RT_DIFFERENCE')
      out%x(:, j:j) = to_returns_arr(out%x(:, j:j), return_types(j))
   else
      out%x(:, j:j) = to_returns_arr(out%x(:, j:j), RT_LOG)
   end if
end do
end function to_factor_returns

pure function to_zero_first_nonnan_returns(r, init_period) result(z)
! to_zero_first_nonnan_returns: init_period 0 zeroes the NaN row before each column's first
! observation, 1 zeroes the first observation itself
real(dp), intent(in) :: r(:, :)
integer, intent(in) :: init_period
real(dp) :: z(size(r, 1), size(r, 2))
integer :: j, k
z = r
do j = 1, size(r, 2)
   k = first_nonnan_index(r(:, j))
   if (k == 0) cycle
   if (init_period == 0) then
      if (k > 1) z(k - 1, j) = 0.0_dp
   else if (init_period == 1) then
      z(k, j) = 0.0_dp
   end if
end do
end function to_zero_first_nonnan_returns

! ------------------------------------------------------------ returns to nav

function returns_to_nav(returns, init_period, terminal_value, init_value, &
   constant_trade_level, ffill_between_nan, is_log_returns, dates, first_date) result(nav)
! returns_to_nav (pandas path): compounding of simple returns, NaN returns stay NaN and are
! then forward filled between each column's first and last observation
real(dp), intent(in) :: returns(:, :)
integer, intent(in), optional :: init_period
real(dp), intent(in), optional :: terminal_value(:), init_value(:)
logical, intent(in), optional :: constant_trade_level, ffill_between_nan, is_log_returns
integer, intent(in), optional :: dates(:), first_date
real(dp) :: nav(size(returns, 1), size(returns, 2))
real(dp) :: r(size(returns, 1), size(returns, 2)), acc, v(size(returns, 2))
integer :: i, j, ip
logical :: ctl, fbn
r = returns
if (present(first_date)) then
   if (.not. present(dates)) call qis_error('returns_to_nav: first_date needs dates')
   do i = 1, size(r, 1)
      if (dates(i) <= first_date) where (.not. is_nan(r(i, :))) r(i, :) = 0.0_dp
   end do
else
   ip = 0
   if (present(init_period)) ip = init_period
   if (ip >= 0) r = to_zero_first_nonnan_returns(r, ip)
end if
if (present(is_log_returns)) then
   if (is_log_returns) r = exp(r) - 1.0_dp
end if
ctl = .false.
if (present(constant_trade_level)) ctl = constant_trade_level
do j = 1, size(r, 2)
   if (ctl) then
      acc = 0.0_dp
   else
      acc = 1.0_dp
   end if
   do i = 1, size(r, 1)
      if (is_nan(r(i, j))) then
         nav(i, j) = nan()
      else
         if (ctl) then
            acc = acc + r(i, j)
            nav(i, j) = acc + 1.0_dp
         else
            acc = acc*(1.0_dp + r(i, j))
            nav(i, j) = acc
         end if
      end if
   end do
end do
if (present(terminal_value)) then
   v = last_nonnan_values(nav)
   do j = 1, size(nav, 2)
      nav(:, j) = nav(:, j)*terminal_value(min(j, size(terminal_value)))/v(j)
   end do
else if (present(init_value)) then
   v = first_nonnan_values(nav)
   do j = 1, size(nav, 2)
      nav(:, j) = nav(:, j)*init_value(min(j, size(init_value)))/v(j)
   end do
end if
fbn = .true.
if (present(ffill_between_nan)) fbn = ffill_between_nan
if (fbn) nav = ffill_between_nans(nav)
end function returns_to_nav

function returns_to_nav_ts(returns, init_period, freq, first_date, init_value, terminal_value, &
   constant_trade_level, is_log_returns) result(nav)
! returns_to_nav on a tseries, with optional resampling of the nav at freq
type(tseries), intent(in) :: returns
integer, intent(in), optional :: init_period, first_date
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: init_value(:), terminal_value(:)
logical, intent(in), optional :: constant_trade_level, is_log_returns
type(tseries) :: nav
nav = returns
nav%x = returns_to_nav(returns%x, init_period=init_period, init_value=init_value, &
   terminal_value=terminal_value, constant_trade_level=constant_trade_level, &
   is_log_returns=is_log_returns, dates=returns%dates, first_date=first_date)
if (present(freq)) then
   if (len_trim(freq) > 0) then
      nav = df_asfreq(nav, freq)
      nav%x = ffill_between_nans(nav%x)
   end if
end if
end function returns_to_nav_ts

function log_returns_to_nav(log_returns, init_period, terminal_value, init_value) result(nav)
! log_returns_to_nav: exp(cumsum(log returns)) with NaN skipped in the cumulative sum
real(dp), intent(in) :: log_returns(:, :)
integer, intent(in), optional :: init_period
real(dp), intent(in), optional :: terminal_value(:), init_value(:)
real(dp) :: nav(size(log_returns, 1), size(log_returns, 2)), r(size(log_returns, 1), &
   size(log_returns, 2)), s, v(size(log_returns, 2))
integer :: i, j
r = log_returns
if (present(init_period)) r = to_zero_first_nonnan_returns(r, init_period)
do j = 1, size(r, 2)
   s = 0.0_dp
   do i = 1, size(r, 1)
      if (is_nan(r(i, j))) then
         nav(i, j) = nan()
      else
         s = s + r(i, j)
         nav(i, j) = exp(s)
      end if
   end do
end do
if (present(terminal_value)) then
   v = last_nonnan_values(nav)
   do j = 1, size(nav, 2)
      nav(:, j) = nav(:, j)*terminal_value(min(j, size(terminal_value)))/v(j)
   end do
else if (present(init_value)) then
   v = first_nonnan_values(nav)
   do j = 1, size(nav, 2)
      nav(:, j) = nav(:, j)/(v(j)/init_value(min(j, size(init_value))))
   end do
end if
end function log_returns_to_nav

function prices_to_scaled_nav(prices, scale) result(nav)
! prices_to_scaled_nav: nav of returns scaled by a constant factor
real(dp), intent(in) :: prices(:, :)
real(dp), intent(in), optional :: scale
real(dp) :: nav(size(prices, 1), size(prices, 2)), s
s = 0.5_dp
if (present(scale)) s = scale
nav = returns_to_nav(s*to_returns_arr(prices, RT_RELATIVE, is_first_zero=.true.))
end function prices_to_scaled_nav

! ------------------------------------------------------------ total and per-annum returns

function compute_total_return(dates, prices) result(tr)
! compute_total_return: last / first finite price - 1 per column
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :)
real(dp) :: tr(size(prices, 2))
real(dp) :: p0(size(prices, 2)), p1(size(prices, 2))
if (size(dates) <= 1) then
   tr = nan()
   return
end if
p0 = prices(1, :)
if (any(is_nan(p0))) p0 = first_nonnan_values(prices)
p1 = prices(size(dates), :)
if (any(is_nan(p1))) p1 = last_nonnan_values(prices)
if (compute_num_years(dates) > 0.0_dp) then
   tr = p1/p0 - 1.0_dp
else
   tr = nan()
end if
end function compute_total_return

function to_total_returns(dates, prices) result(tr)
! to_total_returns: alias returning compute_total_return per column
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :)
real(dp) :: tr(size(prices, 2))
tr = compute_total_return(dates, prices)
end function to_total_returns

function compute_pa_return(dates, prices, annualize_less_1y) result(pa)
! compute_pa_return: geometric per-annum return over calendar years (days / 365.25)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: annualize_less_1y
real(dp) :: pa(size(prices, 2))
real(dp) :: tr(size(prices, 2)), ratio(size(prices, 2)), ny
logical :: ann
ann = .false.
if (present(annualize_less_1y)) ann = annualize_less_1y
tr = compute_total_return(dates, prices)
ny = compute_num_years(dates)
if (ny > 0.0_dp) then
   ratio = merge(tr + 1.0_dp, nan(), tr + 1.0_dp > 0.0_dp)
   if (ny > 1.0_dp) then
      pa = merge(ratio**(1.0_dp/ny) - 1.0_dp, nan(), is_finite(ratio))
   else if (ann) then
      pa = tr/ny
   else
      pa = ratio - 1.0_dp
   end if
else
   pa = 0.0_dp
end if
end function compute_pa_return

function compute_returns_dict(dates, prices, rate_dates, rates, annualize_less_1y) result(d)
! compute_returns_dict for one price series (already stripped of NaN by the caller)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:)
integer, intent(in), optional :: rate_dates(:)
real(dp), intent(in), optional :: rates(:)
logical, intent(in), optional :: annualize_less_1y
type(returns_dict_t) :: d
real(dp) :: p(size(prices), 1), tmp(1)
if (size(dates) == 0) then
   d%total_return = nan(); d%pa_return = nan(); d%an_log_return = nan()
   d%an_log_excess_return = nan(); d%num_years = nan(); d%pa_excess_return = nan()
   d%nav1 = nan(); d%start_price = nan(); d%end_price = nan()
   return
end if
p(:, 1) = prices
tmp = compute_pa_return(dates, p, annualize_less_1y)
d%pa_return = tmp(1)
tmp = compute_total_return(dates, p)
d%total_return = tmp(1)
d%num_years = compute_num_years(dates)
if (present(rates) .and. present(rate_dates)) then
   tmp = compute_pa_excess_compounded_returns(dates, to_returns_arr(p, RT_RELATIVE, &
      is_first_zero=.true.), rate_dates, rates, first_date=dates(1), &
      annualize_less_1y=annualize_less_1y)
   d%pa_excess_return = tmp(1)
else
   d%pa_excess_return = d%pa_return
end if
d%an_log_return = safe_log1p(d%pa_return)
d%an_log_excess_return = safe_log1p(d%pa_excess_return)
d%nav1 = 1.0_dp + d%total_return
d%start_date = dates(1)
d%end_date = dates(size(dates))
d%start_price = prices(1)
d%end_price = prices(size(prices))
contains
pure real(dp) function safe_log1p(x)
   real(dp), intent(in) :: x
   if (x > -1.0_dp) then
      safe_log1p = log(1.0_dp + x)
   else
      safe_log1p = nan()
   end if
end function safe_log1p
end function compute_returns_dict

! ------------------------------------------------------------ excess returns

function multiply_df_by_dt(rate_dates, rates, dates, lag, is_actual_calendar_dt, &
   annualization_factor) result(acc)
! qis.utils.df_ops.multiply_df_by_dt: annual rates to per-period accruals on a date grid;
! the rate is aligned as of each grid date and then lagged by lag grid periods
integer, intent(in) :: rate_dates(:), dates(:)
real(dp), intent(in) :: rates(:)
integer, intent(in), optional :: lag
logical, intent(in), optional :: is_actual_calendar_dt
real(dp), intent(in), optional :: annualization_factor
real(dp) :: acc(size(dates))
real(dp) :: aligned(size(dates)), af
integer :: i, k, l
logical :: actual
l = 0
if (present(lag)) l = lag
actual = .true.
if (present(is_actual_calendar_dt)) actual = is_actual_calendar_dt
af = 365.0_dp
if (present(annualization_factor)) af = annualization_factor
do i = 1, size(dates)
   k = searchsorted_right(rate_dates, dates(i))
   if (k >= 1) then
      aligned(i) = rates(k)
   else
      aligned(i) = nan()
   end if
end do
if (l > 0) then
   acc = nan()
   if (size(dates) > l) acc(l + 1:) = aligned(1:size(dates) - l)
else
   acc = aligned
end if
if (actual) then
   do i = 2, size(dates)
      acc(i) = acc(i)*(dates(i) - dates(i - 1))/af
   end do
   if (size(dates) > 0) acc(1) = 0.0_dp
else
   acc = acc/af
end if
end function multiply_df_by_dt

function compute_excess_returns(dates, returns, rate_dates, rates) result(er)
! compute_excess_returns: subtract the cash accrued at the rate known at t-1 times ACT/365
integer, intent(in) :: dates(:), rate_dates(:)
real(dp), intent(in) :: returns(:, :), rates(:)
real(dp) :: er(size(returns, 1), size(returns, 2))
real(dp) :: dt(size(dates))
integer :: j
dt = multiply_df_by_dt(rate_dates, rates, dates, lag=1)
do j = 1, size(returns, 2)
   er(:, j) = returns(:, j) - dt
end do
end function compute_excess_returns

function compute_excess_return_navs(dates, prices, rate_dates, rates, first_date) result(nav)
! compute_excess_return_navs
integer, intent(in) :: dates(:), rate_dates(:)
real(dp), intent(in) :: prices(:, :), rates(:)
integer, intent(in), optional :: first_date
real(dp) :: nav(size(prices, 1), size(prices, 2))
real(dp) :: r(size(prices, 1), size(prices, 2))
r = to_returns_arr(prices, RT_RELATIVE, is_first_zero=.true.)
r = compute_excess_returns(dates, r, rate_dates, rates)
if (present(first_date)) then
   nav = returns_to_nav(r, dates=dates, first_date=first_date)
else
   nav = returns_to_nav(r)
end if
end function compute_excess_return_navs

function compute_pa_excess_compounded_returns(dates, returns, rate_dates, rates, first_date, &
   annualize_less_1y) result(pa)
! compute_pa_excess_compounded_returns: per-annum return of the excess-return nav, anchored
! at the date opening the first period with a known excess return
integer, intent(in) :: dates(:), rate_dates(:)
real(dp), intent(in) :: returns(:, :), rates(:)
integer, intent(in), optional :: first_date
logical, intent(in), optional :: annualize_less_1y
real(dp) :: pa(size(returns, 2))
real(dp) :: er(size(returns, 1), size(returns, 2))
real(dp), allocatable :: w(:, :), nav(:, :), tmp(:)
integer :: j, anchor, i, n
er = compute_excess_returns(dates, returns, rate_dates, rates)
n = size(dates)
do j = 1, size(returns, 2)
   anchor = 0
   do i = 2, n
      if (.not. is_nan(er(i, j))) then
         anchor = i - 1
         exit
      end if
   end do
   if (anchor == 0) then
      pa(j) = nan()
      cycle
   end if
   if (anchor > 1) then
      if (any(.not. is_nan(returns(2:anchor, j)))) call qis_warn( &
         'rates_data has no quote known at the start of the return periods')
   end if
   w = er(anchor:n, j:j)
   w(1, 1) = 0.0_dp
   if (present(first_date)) then
      nav = returns_to_nav(w, dates=dates(anchor:n), first_date=first_date)
   else
      nav = returns_to_nav(w)
   end if
   tmp = compute_pa_return(dates(anchor:n), nav, annualize_less_1y)
   pa(j) = tmp(1)
end do
end function compute_pa_excess_compounded_returns

! ------------------------------------------------------------ volatility

pure real(dp) function estimate_vol(sampled_returns) result(v)
! estimate_vol: std (ddof=1) for 20+ finite returns, otherwise root mean square
real(dp), intent(in) :: sampled_returns(:)
real(dp), allocatable :: f(:)
integer :: n
f = pack(sampled_returns, is_finite(sampled_returns))
n = size(f)
if (n >= 20) then
   v = sqrt(sum((f - sum(f)/n)**2)/(n - 1))
else if (n >= 1) then
   v = sqrt(sum(f**2)/n)
else
   v = nan()
end if
end function estimate_vol

function compute_sampled_vols(prices, freq_vol, freq_return, include_start_date, &
   include_end_date) result(vols)
! compute_sampled_vols: annualised vol of freq_return returns in windows (start, end] of freq_vol
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: freq_vol, freq_return
logical, intent(in), optional :: include_start_date, include_end_date
type(tseries) :: vols, r
integer, allocatable :: starts(:), ends(:)
character(len=:), allocatable :: fv
real(dp) :: af
integer :: k, j, i0, i1
fv = 'ME'
if (present(freq_vol)) fv = freq_vol
r = to_returns(prices, freq=freq_return, include_start_date=include_start_date, &
   include_end_date=include_end_date)
call generate_sample_dates(r%dates(1), r%dates(size(r%dates)), fv, starts, ends, &
   include_start_date, include_end_date)
vols%names = prices%names
vols%dates = ends
allocate (vols%x(size(ends), size(prices%x, 2)))
af = infer_annualisation_factor(r%dates)
do k = 1, size(ends)
   i0 = searchsorted_right(r%dates, starts(k)) + 1   ! first date > start
   i1 = searchsorted_right(r%dates, ends(k))         ! last date <= end
   do j = 1, size(prices%x, 2)
      if (i1 >= i0) then
         vols%x(k, j) = estimate_vol(r%x(i0:i1, j))*sqrt(af)
      else
         vols%x(k, j) = nan()
      end if
   end do
end do
end function compute_sampled_vols

! ------------------------------------------------------------ portfolio decompositions

function adjust_component_navs_to_portfolio(dates, portfolio_nav, component_navs) result(adj)
! adjust_component_navs_to_portfolio: rescale component navs so their pa returns add up to
! the portfolio pa return
integer, intent(in) :: dates(:)
real(dp), intent(in) :: portfolio_nav(:), component_navs(:, :)
real(dp) :: adj(size(component_navs, 1), size(component_navs, 2))
real(dp) :: ppa(1), cpa(size(component_navs, 2)), t(size(dates)), c_m(size(dates))
integer :: n, j
n = size(component_navs, 2)
ppa = compute_pa_return(dates, reshape(portfolio_nav, [size(portfolio_nav), 1]))
cpa = compute_pa_return(dates, component_navs)
t = (dates - dates(1))/CALENDAR_DAYS_PER_YEAR_SHARPE
c_m = ((ppa(1)/n + 1.0_dp)/(nanmean(cpa) + 1.0_dp))**t
do j = 1, n
   adj(:, j) = component_navs(:, j)*c_m
end do
end function adjust_component_navs_to_portfolio

function compute_net_returns_kernel(gross_returns, dates, first_valid, man_fee, perf_fee, &
   perf_fee_frequency) result(net)
! _compute_net_returns_ex_perf_man_fees: fee accounts with high-water mark per column
real(dp), intent(in) :: gross_returns(:, :)
integer, intent(in) :: dates(:), first_valid(:)
real(dp), intent(in) :: man_fee, perf_fee
character(len=*), intent(in) :: perf_fee_frequency
real(dp) :: net(size(gross_returns, 1), size(gross_returns, 2))
real(dp) :: gav(size(gross_returns, 2)), hwm(size(gross_returns, 2)), &
   prev(size(gross_returns, 2)), accrued, nav, man_fee_dt
logical :: cryst(size(gross_returns, 1), size(gross_returns, 2))
integer, allocatable :: sched(:)
integer :: np, na, j, k, pos, ip
np = size(gross_returns, 1)
na = size(gross_returns, 2)
net = nan()
cryst = .false.
gav = nan(); hwm = nan(); prev = nan()
do j = 1, na
   if (first_valid(j) < 1) cycle
   net(first_valid(j), j) = 0.0_dp
   gav(j) = 100.0_dp; hwm(j) = 100.0_dp; prev(j) = 100.0_dp
   sched = generate_dates_schedule(dates(first_valid(j)), dates(np), perf_fee_frequency)
   do k = 1, size(sched)
      ip = searchsorted_right(dates, sched(k))
      if (ip >= first_valid(j)) cryst(ip, j) = .true.
   end do
end do
do pos = 2, np
   man_fee_dt = man_fee*(dates(pos) - dates(pos - 1))/365.0_dp
   do j = 1, na
      if (first_valid(j) < 1 .or. first_valid(j) >= pos) cycle
      gav(j) = (1.0_dp + gross_returns(pos, j) - man_fee_dt)*gav(j)
      accrued = perf_fee*max(gav(j) - hwm(j), 0.0_dp)
      nav = gav(j) - accrued
      if (cryst(pos, j)) then
         hwm(j) = max(nav, hwm(j))
         gav(j) = gav(j) - accrued
      end if
      net(pos, j) = nav/prev(j) - 1.0_dp
      prev(j) = nav
   end do
end do
end function compute_net_returns_kernel

function compute_net_return_ex_perf_man_fees(dates, gross_return, man_fee, perf_fee, &
   perf_fee_frequency) result(net)
! compute_net_return_ex_perf_man_fees for one gross return series
integer, intent(in) :: dates(:)
real(dp), intent(in) :: gross_return(:)
real(dp), intent(in), optional :: man_fee, perf_fee
character(len=*), intent(in), optional :: perf_fee_frequency
real(dp) :: net(size(gross_return))
real(dp) :: tmp(size(gross_return), 1), mf, pf
character(len=:), allocatable :: ff
mf = 0.01_dp; pf = 0.2_dp; ff = 'YE'
if (present(man_fee)) mf = man_fee
if (present(perf_fee)) pf = perf_fee
if (present(perf_fee_frequency)) ff = perf_fee_frequency
tmp = compute_net_returns_kernel(reshape(gross_return, [size(gross_return), 1]), dates, [1], &
   mf, pf, ff)
net = tmp(:, 1)
end function compute_net_return_ex_perf_man_fees

function compute_net_navs_ex_perf_man_fees(dates, navs, man_fee, perf_fee, &
   perf_fee_frequency) result(net_nav)
! compute_net_navs_ex_perf_man_fees: net navs after management and performance fees
integer, intent(in) :: dates(:)
real(dp), intent(in) :: navs(:, :)
real(dp), intent(in), optional :: man_fee, perf_fee
character(len=*), intent(in), optional :: perf_fee_frequency
real(dp) :: net_nav(size(navs, 1), size(navs, 2))
real(dp) :: gross(size(navs, 1), size(navs, 2)), f(size(navs, 1), size(navs, 2)), mf, pf
integer :: fv(size(navs, 2)), j, i
character(len=:), allocatable :: ff
mf = 0.01_dp; pf = 0.2_dp; ff = 'YE'
if (present(man_fee)) mf = man_fee
if (present(perf_fee)) pf = perf_fee
if (present(perf_fee_frequency)) ff = perf_fee_frequency
do j = 1, size(navs, 2)
   fv(j) = first_nonnan_index(navs(:, j))
   if (fv(j) == 0) fv(j) = -1
end do
f = ffill(navs)
gross = nan()
do j = 1, size(navs, 2)
   do i = 2, size(navs, 1)
      if (.not. is_nan(f(i, j)) .and. .not. is_nan(f(i - 1, j))) &
         gross(i, j) = f(i, j)/f(i - 1, j) - 1.0_dp
   end do
end do
net_nav = returns_to_nav(compute_net_returns_kernel(gross, dates, fv, mf, pf, ff), &
   init_period=-1)
end function compute_net_navs_ex_perf_man_fees

function long_short_to_relative_nav(long_price, short_price) result(nav)
! long_short_to_relative_nav: nav of the long return minus the short return
real(dp), intent(in) :: long_price(:), short_price(:)
real(dp) :: nav(size(long_price))
real(dp) :: p(size(long_price), 2), r(size(long_price), 2), rel(size(long_price), 1)
p(:, 1) = long_price
p(:, 2) = short_price
p = ffill(p)
r = to_returns_arr(p, RT_RELATIVE, is_first_zero=.true.)
rel(:, 1) = r(:, 1) - r(:, 2)
rel = returns_to_nav(rel, init_period=1)
nav = rel(:, 1)
end function long_short_to_relative_nav

function to_portfolio_returns(weights, returns) result(pr)
! to_portfolio_returns: sum of returns times one-period lagged weights; NaN contributions
! count as zero, a date with all contributions NaN is NaN
real(dp), intent(in) :: weights(:, :), returns(:, :)
real(dp) :: pr(size(returns, 1))
real(dp) :: c(size(returns, 2))
integer :: i
pr(1) = nan()
do i = 2, size(returns, 1)
   c = returns(i, :)*weights(i - 1, :)
   if (all(is_nan(c))) then
      pr(i) = nan()
   else
      pr(i) = nansum(c)
   end if
end do
end function to_portfolio_returns

function portfolio_returns_to_nav(returns, init_period, init_value) result(nav)
! portfolio_returns_to_nav: nav of the cross-sectional sum of return contributions
real(dp), intent(in) :: returns(:, :)
integer, intent(in), optional :: init_period
real(dp), intent(in), optional :: init_value
real(dp) :: nav(size(returns, 1))
real(dp) :: agg(size(returns, 1), 1), tmp(size(returns, 1), 1)
integer :: i, ip
do i = 1, size(returns, 1)
   if (all(is_nan(returns(i, :)))) then
      agg(i, 1) = nan()
   else
      agg(i, 1) = nansum(returns(i, :))
   end if
end do
ip = 1
if (present(init_period)) ip = init_period
if (ip == 1) then
   if (size(agg, 1) > 0) agg(1, 1) = 0.0_dp
   ip = -1
end if
if (present(init_value)) then
   tmp = returns_to_nav(agg, init_period=ip, init_value=[init_value])
else
   tmp = returns_to_nav(agg, init_period=ip)
end if
nav = tmp(:, 1)
end function portfolio_returns_to_nav

function get_excess_returns_nav(prices, funding_dates, funding_rate, freq) result(nav)
! get_excess_returns_nav: nav of returns at freq minus funding, rescaled to the last price
type(tseries), intent(in) :: prices
integer, intent(in) :: funding_dates(:)
real(dp), intent(in) :: funding_rate(:)
character(len=*), intent(in), optional :: freq
type(tseries) :: nav, r
real(dp), allocatable :: dt(:), er(:, :)
integer :: j
if (present(freq)) then
   r = to_returns(prices, freq=freq)
else
   r = to_returns(prices, freq='B')
end if
dt = multiply_df_by_dt(funding_dates, funding_rate, r%dates, lag=1)
er = r%x
do j = 1, size(er, 2)
   er(:, j) = er(:, j) - dt
end do
nav = r
nav%x = returns_to_nav(er, terminal_value=last_nonnan_values(prices%x), init_period=0)
end function get_excess_returns_nav

! ------------------------------------------------------------ leverage

function periodic_financing_rate(dates, periods_per_year, financing_rate, rate_dates, rates) &
   result(rf)
! _get_periodic_financing_rate: constant rate, or the rate known at the previous return date
integer, intent(in) :: dates(:), periods_per_year
real(dp), intent(in), optional :: financing_rate
integer, intent(in), optional :: rate_dates(:)
real(dp), intent(in), optional :: rates(:)
real(dp) :: rf(size(dates))
integer :: i, k
if (present(rates) .and. present(rate_dates)) then
   do i = 2, size(dates)
      k = searchsorted_right(rate_dates, dates(i - 1))
      if (k >= 1) then
         rf(i) = rates(k)
      else
         rf(i) = nan()
      end if
   end do
   if (size(dates) > 0) then
      k = searchsorted_left(rate_dates, dates(1)) - 1   ! last quote strictly before
      if (k >= 1) then
         rf(1) = rates(k)
      else
         rf(1) = nan()
      end if
   end if
   rf = rf/periods_per_year
else
   rf = 0.0_dp
   if (present(financing_rate)) rf = financing_rate/periods_per_year
end if
end function periodic_financing_rate

function lever_returns(dates, returns, leverage, financing_rate, periods_per_year, rate_dates, &
   rates) result(lr)
! lever_returns: r_p = (1 + L) r - L rf
integer, intent(in) :: dates(:)
real(dp), intent(in) :: returns(:, :), leverage
real(dp), intent(in), optional :: financing_rate
integer, intent(in), optional :: periods_per_year, rate_dates(:)
real(dp), intent(in), optional :: rates(:)
real(dp) :: lr(size(returns, 1), size(returns, 2))
real(dp) :: rf(size(dates))
integer :: ppy, j
if (leverage < 0.0_dp .or. .not. is_finite(leverage)) &
   call qis_error('leverage must be a finite non-negative real number')
if (leverage == 0.0_dp) then
   lr = returns
   return
end if
if (present(periods_per_year)) then
   ppy = periods_per_year
else
   ppy = nint(infer_annualisation_factor(dates))
end if
rf = periodic_financing_rate(dates, ppy, financing_rate, rate_dates, rates)
do j = 1, size(returns, 2)
   lr(:, j) = (1.0_dp + leverage)*returns(:, j) - leverage*rf
end do
end function lever_returns

function delever_returns(dates, returns, leverage, financing_rate, periods_per_year, &
   rate_dates, rates) result(ur)
! delever_returns: r = (r_p + L rf) / (1 + L)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: returns(:, :), leverage
real(dp), intent(in), optional :: financing_rate
integer, intent(in), optional :: periods_per_year, rate_dates(:)
real(dp), intent(in), optional :: rates(:)
real(dp) :: ur(size(returns, 1), size(returns, 2))
real(dp) :: rf(size(dates))
integer :: ppy, j
if (leverage < 0.0_dp .or. .not. is_finite(leverage)) &
   call qis_error('leverage must be a finite non-negative real number')
if (leverage == 0.0_dp) then
   ur = returns
   return
end if
if (present(periods_per_year)) then
   ppy = periods_per_year
else
   ppy = nint(infer_annualisation_factor(dates))
end if
rf = periodic_financing_rate(dates, ppy, financing_rate, rate_dates, rates)
do j = 1, size(returns, 2)
   ur(:, j) = (returns(:, j) + leverage*rf)/(1.0_dp + leverage)
end do
end function delever_returns

real(dp) function implied_leverage(levered_returns, unlevered_returns) result(l)
! implied_leverage: OLS slope of levered on unlevered returns minus one
real(dp), intent(in) :: levered_returns(:), unlevered_returns(:)
logical :: ok(size(levered_returns))
ok = .not. (is_nan(levered_returns) .or. is_nan(unlevered_returns))
if (count(ok) < 10) then
   l = nan()
   return
end if
l = cov(pack(unlevered_returns, ok), pack(levered_returns, ok))/ &
    var(pack(unlevered_returns, ok), 1) - 1.0_dp
end function implied_leverage

function to_quarterly_returns(returns) result(q)
! to_quarterly_returns: compound returns to quarter ends, masking an incomplete last quarter
type(tseries), intent(in) :: returns
type(tseries) :: q, nav
integer :: j, k, y, m, d, last_me
nav = returns
nav%x = returns_to_nav(returns%x)
q = to_returns(nav, freq='QE')
do j = 1, size(returns%x, 2)
   k = last_nonnan_index(returns%x(:, j))
   if (k == 0) then
      q%x(:, j) = nan()
   else
      call date_to_ymd(returns%dates(k), y, m, d)
      last_me = month_end(y, m)
      where (q%dates > last_me) q%x(:, j) = nan()
   end if
end do
end function to_quarterly_returns

end module qis_returns
