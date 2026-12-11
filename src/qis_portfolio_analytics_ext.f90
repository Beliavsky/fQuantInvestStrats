! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates PortfolioData / MultiPortfolioData variants that qis_backtester,
! qis_portfolio_analytics and qis_risk_contributions leave out:
!   qis/portfolio/portfolio_data.py: get_weights(freq) (resample last + ffill), get_turnover
!      with is_vol_adjusted / freq, compute_ex_anti_portfolio_vol_implied_by_covar and
!      compute_risk_contributions_implied_by_covar on a freq grid (and with time_period),
!      compute_portfolio_vars, get_attribution_table_by_instrument with is_input_weights,
!      compute_distribution_yield;
!   qis/portfolio/multi_portfolio_data.py: compute_tracking_error_table with a cost freq other
!      than 'B', compute_tracking_error_implied_by_covar with is_grouped / lookthrough_matrix.
! Grouped variants take an asset-by-group partition (qis_group_exposures.resolve_group_partition)
! or, where the Python method resolves groups itself, the labels and an aligned look-through
! matrix (all-NaN row = no override). Calendar resampling follows pandas resample(freq):
! period-end labels (closed right) for anchored offsets, left labels for 'B' and 'D'.
module qis_portfolio_analytics_ext
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: freq_t, parse_freq, roll_forward, date_range, weekday, searchsorted_left, &
   searchsorted_right
use qis_np_ops, only: nanmean, nanstd, shift
use qis_timeseries, only: tseries, ts_new, reindex_ffill
use qis_returns, only: to_returns, to_returns_arr, RT_RELATIVE
use qis_ewm, only: compute_ewm_vol
use qis_turnover, only: TURNOVER_EXECUTED_NOTIONAL_NAV, TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS, &
   TURNOVER_TARGET_WEIGHTS
use qis_backtester, only: portfolio_data_t, get_turnover, get_costs, rolling_sum, get_weights
use qis_group_exposures, only: group_len, aggregate_grouped_data, resolve_group_partition
use qis_risk_contributions, only: fill_unavailable_unheld, quad_form, &
   compute_portfolio_risk_contributions, compute_ex_anti_portfolio_vol_implied_by_covar, &
   compute_risk_contributions_implied_by_covar
use qis_df_to_weights, only: df_to_weight_allocation_sum1
use qis_ewm_covar_risk, only: compute_portfolio_correlated_var_by_groups, &
   compute_portfolio_independent_var_by_ac, get_group_dict, group_name_len
use qis_portfolio_analytics, only: pd_get_attribution_table_by_instrument, tracking_error_table_t, &
   mpd_compute_tracking_error_table
use qis_risk_model, only: risk_model_t, risk_model_new, compute_tre_by_group_history
use qis_holdings_alpha, only: locate_rows, reindex_exact_rows
implicit none
private
public :: resample_bins, resample_last_ffill, resample_sum, pd_get_weights_freq, &
   pd_get_turnover_ext, pd_compute_ex_anti_portfolio_vol_implied_by_covar_ext, &
   pd_compute_risk_contributions_implied_by_covar_ext, pd_compute_portfolio_vars, &
   pd_get_attribution_table_by_instrument_ext, pd_compute_distribution_yield, &
   mpd_compute_tracking_error_table_ext, mpd_compute_tracking_error_implied_by_covar_grouped

contains

! ---------------------------------------------------------------- resampling

subroutine resample_bins(dates, freq, labels, bin)
! pandas resample(freq) bins of sorted dates: labels from the bin of the first date to that of
! the last; bin(i) is the label index of dates(i). Anchored offsets (ME, QE, YE, W-xxx, ...)
! label by the period end at or after the date; 'B' by the business day at or before it,
! 'D' by the day itself
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: labels(:), bin(:)
type(freq_t) :: f
integer, allocatable :: lab(:)
integer :: i, n
n = size(dates)
allocate (bin(n), lab(n))
if (n == 0) then
   allocate (labels(0))
   return
end if
f = parse_freq(freq)
if (f%mult /= 1) call qis_error('resample_bins: unit-multiplier frequencies only, got '//trim(freq))
select case (trim(f%base))
case ('D')
   lab = dates
   labels = [(i, i=dates(1), dates(n))]
case ('B')
   do i = 1, n
      lab(i) = dates(i) - max(0, weekday(dates(i)) - 4)
   end do
   labels = date_range(lab(1), lab(n), 'B')
case default
   do i = 1, n
      lab(i) = roll_forward(dates(i), f)
   end do
   labels = date_range(lab(1), lab(n), freq)
end select
do i = 1, n
   bin(i) = searchsorted_left(labels, lab(i))
end do
end subroutine resample_bins

subroutine resample_last_ffill(dates, x, freq, out_dates, out)
! df.resample(freq).last().ffill(): the last non-NaN value of each column in each bin, then
! forward filled
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: out(:, :)
integer, allocatable :: bin(:)
integer :: i
call resample_bins(dates, freq, out_dates, bin)
allocate (out(size(out_dates), size(x, 2)))
out = nan()
do i = 1, size(dates)
   where (.not. is_nan(x(i, :))) out(bin(i), :) = x(i, :)
end do
do i = 2, size(out_dates)
   where (is_nan(out(i, :))) out(i, :) = out(i - 1, :)
end do
end subroutine resample_last_ffill

subroutine resample_sum(dates, x, freq, out_dates, out, min_count)
! df.resample(freq).sum(min_count): NaN-skipping bin sums; a bin with fewer than min_count
! (default 0) observations is NaN
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: out(:, :)
integer, intent(in), optional :: min_count
integer, allocatable :: bin(:), cnt(:, :)
integer :: i, mc
mc = 0
if (present(min_count)) mc = min_count
call resample_bins(dates, freq, out_dates, bin)
allocate (out(size(out_dates), size(x, 2)), cnt(size(out_dates), size(x, 2)))
out = 0.0_dp
cnt = 0
do i = 1, size(dates)
   where (.not. is_nan(x(i, :)))
      out(bin(i), :) = out(bin(i), :) + x(i, :)
      cnt(bin(i), :) = cnt(bin(i), :) + 1
   end where
end do
where (cnt < mc) out = nan()
end subroutine resample_sum

subroutine pd_get_weights_freq(pd, freq, dates, weights, is_input_weights, partition, add_total, &
   start_date, end_date)
! PortfolioData.get_weights with freq (default 'W-WED'; '' = None): the realised (or dated
! input) weights resampled by last value and forward filled, optionally aggregated by a group
! partition (leading total when add_total), then located in [start_date, end_date]
type(portfolio_data_t), intent(in) :: pd
character(len=*), intent(in), optional :: freq
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: weights(:, :)
logical, intent(in), optional :: is_input_weights, add_total
real(dp), intent(in), optional :: partition(:, :)
integer, intent(in), optional :: start_date, end_date
character(len=:), allocatable :: fr
integer, allocatable :: wd(:), rows(:)
real(dp), allocatable :: w(:, :)
logical :: inp
fr = 'W-WED'
if (present(freq)) fr = trim(freq)
inp = .false.
if (present(is_input_weights)) inp = is_input_weights
w = get_weights(pd, is_input_weights=inp)
if (inp .and. pd%has_dated_input_weights) then
   wd = pd%input_weight_dates
else
   wd = pd%dates
end if
if (len(fr) > 0) then
   call resample_last_ffill(wd, w, fr, dates, weights)
else
   dates = wd
   weights = w
end if
if (present(partition)) weights = aggregate_grouped_data(weights, partition, add_total=add_total)
rows = locate_rows(dates, start_date, end_date)
dates = dates(rows)
weights = weights(rows, :)
end subroutine pd_get_weights_freq

! ---------------------------------------------------------------- turnover

subroutine pd_get_turnover_ext(pd, dates, turnover, is_agg, add_total, roll_period, &
   computation_type, vols, partition, is_vol_adjusted, vol_span, freq, start_date, end_date)
! PortfolioData.get_turnover with is_vol_adjusted and freq: the instrument turnover (default
! executed notional over nav) times, with is_vol_adjusted, the annualised EWM vol (span
! vol_span, default 33) of the instrument log returns; then the total (sum, min_count=1),
! partition groups (rows with no turnover stay NaN) or a leading total column; a freq bin sum
! (min_count=1, freq absent or '' = None), the trailing rolling sum (roll_period <= 0 = None,
! default 260) and the located dates
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: turnover(:, :)
logical, intent(in), optional :: is_agg, add_total, is_vol_adjusted
integer, intent(in), optional :: roll_period, computation_type, start_date, end_date
real(dp), intent(in), optional :: vols(:, :), partition(:, :), vol_span
character(len=*), intent(in), optional :: freq
real(dp), allocatable :: t(:, :), iv(:, :), out(:, :)
integer, allocatable :: rows(:), od(:)
type(tseries) :: rets
logical, allocatable :: all_missing(:)
logical :: agg, tot, va
integer :: i, roll, ct
real(dp) :: vs
agg = .false.; if (present(is_agg)) agg = is_agg
tot = .true.; if (present(add_total)) tot = add_total
va = .false.; if (present(is_vol_adjusted)) va = is_vol_adjusted
roll = 260; if (present(roll_period)) roll = roll_period
ct = TURNOVER_EXECUTED_NOTIONAL_NAV; if (present(computation_type)) ct = computation_type
vs = 33.0_dp; if (present(vol_span)) vs = vol_span
if (va .and. ct == TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS) &
   call qis_error('is_vol_adjusted cannot be combined with VOLATILITY_NORMALIZED_WEIGHTS')
t = get_turnover(pd, add_total=.false., roll_period=0, computation_type=ct, vols=vols)
dates = pd%dates
if ((ct == TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS .or. ct == TURNOVER_TARGET_WEIGHTS) .and. &
   pd%has_dated_input_weights) dates = pd%input_weight_dates
if (va) then
   rets = to_returns(ts_new(pd%dates, pd%prices), is_log_returns=.true.)
   iv = compute_ewm_vol(rets%x, span=vs, annualize=.true., dates=pd%dates)
   ! turnover.multiply(instrument_vols): aligned on the union of the dates
   od = union_sorted(dates, pd%dates)
   t = reindex_exact_rows(dates, t, od)*reindex_exact_rows(pd%dates, iv, od)
   dates = od
end if
allocate (all_missing(size(t, 1)))
do i = 1, size(t, 1)
   all_missing(i) = all(is_nan(t(i, :)))
end do
if (agg) then
   allocate (turnover(size(t, 1), 1))
   do i = 1, size(t, 1)
      turnover(i, 1) = sum_min_count1(t(i, :))
   end do
else if (present(partition)) then
   turnover = aggregate_grouped_data(t, partition, add_total=tot)
   do i = 1, size(t, 1)
      if (all_missing(i)) turnover(i, :) = nan()
   end do
else if (tot) then
   allocate (turnover(size(t, 1), size(t, 2) + 1))
   turnover(:, 2:) = t
   do i = 1, size(t, 1)
      turnover(i, 1) = sum_min_count1(t(i, :))
   end do
else
   turnover = t
end if
if (size(turnover) == 0) return
if (present(freq)) then
   if (len_trim(freq) > 0) then
      call resample_sum(dates, turnover, trim(freq), od, out, min_count=1)
      dates = od
      turnover = out
   end if
end if
if (roll > 0) turnover = rolling_sum(turnover, roll)
rows = locate_rows(dates, start_date, end_date)
dates = dates(rows)
turnover = turnover(rows, :)
end subroutine pd_get_turnover_ext

pure real(dp) function sum_min_count1(x)
real(dp), intent(in) :: x(:)
if (all(is_nan(x))) then
   sum_min_count1 = nan()
else
   sum_min_count1 = sum(x, mask=.not. is_nan(x))
end if
end function sum_min_count1

! ---------------------------------------------------------------- covariance-implied risk

subroutine pd_compute_ex_anti_portfolio_vol_implied_by_covar_ext(pd, covar_dates, covar, &
   dates, vol, freq)
! PortfolioData.compute_ex_anti_portfolio_vol_implied_by_covar: freq absent or '' evaluates
! on the covariance dates with the input weights as of each date; with freq, on each date of
! the realised weights resampled to freq (last, ffill) that has a covariance at or before it,
! sqrt(w' C w) with the latest such covariance (unheld unavailable assets ignored)
type(portfolio_data_t), intent(in) :: pd
integer, intent(in) :: covar_dates(:)
real(dp), intent(in) :: covar(:, :, :)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: vol(:)
character(len=*), intent(in), optional :: freq
integer, allocatable :: wd(:)
real(dp), allocatable :: w(:, :), v(:)
logical, allocatable :: keep(:)
integer :: i, k
if (.not. has_freq(freq)) then
   w = get_weights(pd, is_input_weights=.true.)
   if (pd%has_dated_input_weights) then
      wd = pd%input_weight_dates
   else
      wd = pd%dates
   end if
   dates = covar_dates
   vol = compute_ex_anti_portfolio_vol_implied_by_covar(wd, w, covar_dates, covar)
   return
end if
call pd_get_weights_freq(pd, freq, wd, w)
allocate (v(size(wd)), keep(size(wd)))
do i = 1, size(wd)
   k = searchsorted_right(covar_dates, wd(i))
   keep(i) = k >= 1
   if (.not. keep(i)) cycle
   where (is_nan(w(i, :))) w(i, :) = 0.0_dp
   v(i) = sqrt(quad_form(w(i, :), fill_unavailable_unheld(covar(:, :, k), w(i, :))))
end do
dates = pack(wd, keep)
vol = pack(v, keep)
end subroutine pd_compute_ex_anti_portfolio_vol_implied_by_covar_ext

logical function has_freq(freq)
character(len=*), intent(in), optional :: freq
has_freq = .false.
if (present(freq)) has_freq = len_trim(freq) > 0
end function has_freq

subroutine pd_compute_risk_contributions_implied_by_covar_ext(pd, covar_dates, covar, dates, rc, &
   freq, partition, normalise, start_date, end_date)
! PortfolioData.compute_risk_contributions_implied_by_covar with freq and time_period: the
! weights (input weights for freq absent or '', else the realised weights resampled to freq)
! are located in [start_date, end_date]; freq = None evaluates on the covariance dates as of
! each date, otherwise on each weight date after the first covariance date with the latest
! covariance. Contributions are summed by partition (group_data and / or a look-through
! matrix resolved by resolve_group_partition) and normalised; unknown risk stays NaN
type(portfolio_data_t), intent(in) :: pd
integer, intent(in) :: covar_dates(:)
real(dp), intent(in) :: covar(:, :, :)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: rc(:, :)
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: partition(:, :)
logical, intent(in), optional :: normalise
integer, intent(in), optional :: start_date, end_date
integer, allocatable :: wd(:), rows(:)
real(dp), allocatable :: w(:, :), r(:, :)
logical, allocatable :: keep(:), unknown(:)
logical :: norm
integer :: i, k
norm = .false.
if (present(normalise)) norm = normalise
if (.not. has_freq(freq)) then
   call pd_get_weights_freq(pd, '', wd, w, is_input_weights=.true., start_date=start_date, &
      end_date=end_date)
   dates = covar_dates
   rc = compute_risk_contributions_implied_by_covar(wd, w, covar_dates, covar, partition, normalise)
   return
end if
call pd_get_weights_freq(pd, freq, wd, w, start_date=start_date, end_date=end_date)
allocate (keep(size(wd)), r(size(wd), size(w, 2)))
do i = 1, size(wd)
   keep(i) = .false.
   if (size(covar_dates) == 0) cycle
   if (wd(i) <= covar_dates(1)) cycle
   k = searchsorted_right(covar_dates, wd(i))
   if (k < 1) cycle
   keep(i) = .true.
   where (is_nan(w(i, :))) w(i, :) = 0.0_dp
   r(i, :) = compute_portfolio_risk_contributions(w(i, :), covar(:, :, k))
end do
rows = pack([(i, i=1, size(wd))], keep)
dates = wd(rows)
r = r(rows, :)
allocate (unknown(size(dates)))
do i = 1, size(dates)
   unknown(i) = all(is_nan(r(i, :)))
   if (unknown(i) .and. (present(partition) .or. norm)) r(i, :) = 0.0_dp
end do
if (present(partition)) then
   rc = aggregate_grouped_data(r, partition)
else
   rc = r
end if
if (norm) rc = df_to_weight_allocation_sum1(rc)
if (present(partition) .or. norm) then
   do i = 1, size(dates)
      if (unknown(i)) rc(i, :) = nan()
   end do
end if
end subroutine pd_compute_risk_contributions_implied_by_covar_ext

! ---------------------------------------------------------------- VaR

subroutine pd_compute_portfolio_vars(pd, var_dates, portfolio_vars, var_names, instrument_vars, &
   is_correlated, freq, total_column, vol_span, group_data, group_order, lookthrough_matrix, &
   lookthrough_groups, start_date, end_date)
! PortfolioData.compute_portfolio_vars: the realised weights resampled to freq (default 'B';
! last, ffill) passed to compute_portfolio_correlated_var_by_groups (is_correlated, default)
! or compute_portfolio_independent_var_by_ac (instrument_vars then allocated) with the group
! labels (PortfolioData.group_data in Python), group_order and the look-through partition
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: var_dates(:)
real(dp), allocatable, intent(out) :: portfolio_vars(:, :), instrument_vars(:, :)
character(len=group_name_len), allocatable, intent(out) :: var_names(:)
logical, intent(in), optional :: is_correlated
character(len=*), intent(in), optional :: freq, total_column, group_data(:), group_order(:), &
   lookthrough_groups(:)
real(dp), intent(in), optional :: vol_span, lookthrough_matrix(:, :)
integer, intent(in), optional :: start_date, end_date
character(len=:), allocatable :: fr
integer, allocatable :: wd(:)
real(dp), allocatable :: w(:, :)
logical :: corr
fr = 'B'
if (present(freq)) fr = trim(freq)
corr = .true.
if (present(is_correlated)) corr = is_correlated
call pd_get_weights_freq(pd, fr, wd, w)
if (corr) then
   call compute_portfolio_correlated_var_by_groups(ts_new(pd%dates, pd%prices), wd, w, var_dates, &
      portfolio_vars, var_names, group_data=group_data, group_order=group_order, &
      total_column=total_column, freq=fr, vol_span=vol_span, start_date=start_date, &
      end_date=end_date, lookthrough_matrix=lookthrough_matrix, lookthrough_groups=lookthrough_groups)
else
   call compute_portfolio_independent_var_by_ac(ts_new(pd%dates, pd%prices), wd, w, var_dates, &
      instrument_vars, portfolio_vars, var_names, group_data=group_data, group_order=group_order, &
      total_column=total_column, freq=fr, vol_span=vol_span, start_date=start_date, &
      end_date=end_date, lookthrough_matrix=lookthrough_matrix, lookthrough_groups=lookthrough_groups)
end if
end subroutine pd_compute_portfolio_vars

! ---------------------------------------------------------------- attribution and yield

subroutine pd_get_attribution_table_by_instrument_ext(pd, dates, attribution, freq, start_date, &
   end_date, is_input_weights)
! PortfolioData.get_attribution_table_by_instrument; with is_input_weights the dated input
! weights (required) on their own dates: prices as of each weight date (no fill of missing
! quotes), their pct_change times the previous weights, first row dropped (time_period is
! not applied, as in Python)
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: attribution(:, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: start_date, end_date
logical, intent(in), optional :: is_input_weights
real(dp), allocatable :: pw(:, :), r(:, :)
integer :: n
logical :: inp
inp = .false.
if (present(is_input_weights)) inp = is_input_weights
if (.not. inp) then
   call pd_get_attribution_table_by_instrument(pd, dates, attribution, freq, start_date, end_date)
   return
end if
if (.not. pd%has_dated_input_weights) &
   call qis_error('input weights must be pd.Dataframe for is_input_weights=True')
pw = reindex_ffill(pd%dates, pd%prices, pd%input_weight_dates)
r = to_returns_arr(pw, return_type=RT_RELATIVE)*shift(pd%input_weights, 1)
n = size(pd%input_weight_dates)
if (n <= 1) then
   allocate (dates(0), attribution(0, size(pd%input_weights, 2)))
   return
end if
dates = pd%input_weight_dates(2:)
attribution = r(2:, :)
end subroutine pd_get_attribution_table_by_instrument_ext

subroutine pd_compute_distribution_yield(pd, div_dates, paid_dividends, dates, &
   inst_yield_rolling, distribution_yield, distribution_yield_rolling, div_rolling_freq, &
   div_rolling_period, start_date, end_date)
! PortfolioData.compute_distribution_yield: dividends per unit (dated rows) times the units
! held, aligned on the union of the dates (NaN where either is missing), over the nav as of
! each date; bin sums at div_rolling_freq (default 'ME'), their trailing sum over
! div_rolling_period (default 12) bins after zero-filling, and the cross-instrument sums of
! both (NaN skipped); outputs on the located bin labels
type(portfolio_data_t), intent(in) :: pd
integer, intent(in) :: div_dates(:)
real(dp), intent(in) :: paid_dividends(:, :)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: inst_yield_rolling(:, :), distribution_yield(:), &
   distribution_yield_rolling(:)
character(len=*), intent(in), optional :: div_rolling_freq
integer, intent(in), optional :: div_rolling_period, start_date, end_date
character(len=:), allocatable :: fr
integer, allocatable :: u(:), rows(:)
real(dp), allocatable :: d(:, :), un(:, :), nav(:, :), y(:, :), yf(:, :), roll(:, :)
integer :: i, rp
fr = 'ME'
if (present(div_rolling_freq)) fr = trim(div_rolling_freq)
rp = 12
if (present(div_rolling_period)) rp = div_rolling_period
if (size(paid_dividends, 1) /= size(div_dates) .or. size(paid_dividends, 2) /= size(pd%units, 2)) &
   call qis_error('paid_dividends must be dated rows aligned with the portfolio instruments')
u = union_sorted(pd%dates, div_dates)
d = reindex_exact_rows(div_dates, paid_dividends, u)
un = reindex_exact_rows(pd%dates, pd%units, u)
nav = reindex_ffill(pd%dates, reshape(pd%nav, [size(pd%nav), 1]), u)
y = d*un
do i = 1, size(u)
   y(i, :) = y(i, :)/nav(i, 1)
end do
call resample_sum(u, y, fr, dates, yf)
roll = rolling_sum(merge(0.0_dp, yf, is_nan(yf)), rp)
allocate (distribution_yield(size(dates)), distribution_yield_rolling(size(dates)))
do i = 1, size(dates)
   distribution_yield(i) = sum(yf(i, :), mask=.not. is_nan(yf(i, :)))
   distribution_yield_rolling(i) = sum(roll(i, :), mask=.not. is_nan(roll(i, :)))
end do
rows = locate_rows(dates, start_date, end_date)
dates = dates(rows)
inst_yield_rolling = roll(rows, :)
distribution_yield = distribution_yield(rows)
distribution_yield_rolling = distribution_yield_rolling(rows)
end subroutine pd_compute_distribution_yield

function union_sorted(a, b) result(u)
! sorted union of two sorted date vectors
integer, intent(in) :: a(:), b(:)
integer, allocatable :: u(:)
integer :: i, j, k
allocate (u(size(a) + size(b)))
i = 1; j = 1; k = 0
do while (i <= size(a) .or. j <= size(b))
   k = k + 1
   if (j > size(b)) then
      u(k) = a(i); i = i + 1
   else if (i > size(a)) then
      u(k) = b(j); j = j + 1
   else if (a(i) < b(j)) then
      u(k) = a(i); i = i + 1
   else if (b(j) < a(i)) then
      u(k) = b(j); j = j + 1
   else
      u(k) = a(i); i = i + 1; j = j + 1
   end if
end do
u = u(1:k)
end function union_sorted

! ---------------------------------------------------------------- MultiPortfolioData

subroutine mpd_compute_tracking_error_table_ext(strategy, benchmark, table, freq, start_date, &
   end_date, annualization_factor)
! MultiPortfolioData.compute_tracking_error_table for any freq: as
! qis_portfolio_analytics.mpd_compute_tracking_error_table (freq 'B' is delegated to it), with
! the cost columns the annualised mean of the costs over nav summed in freq bins
! (resample(freq).sum()) and located in [start_date, end_date]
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
fr = 'B'; if (present(freq)) fr = trim(freq)
an = 260.0_dp; if (present(annualization_factor)) an = annualization_factor
if (fr == 'B') then
   call mpd_compute_tracking_error_table(strategy, benchmark, table, fr, start_date, end_date, an)
   return
end if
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
   integer, allocatable :: ldates(:), rr(:)
   integer :: jj
   cc = get_costs(p, add_total=.false., roll_period=0)
   call resample_sum(p%dates, cc, fr, ldates, rs)
   rr = locate_rows(ldates, start_date, end_date)
   do jj = 1, size(m)
      m(jj) = an*nanmean(rs(rr, jj))
   end do
   end subroutine costs_mean
end subroutine mpd_compute_tracking_error_table_ext

subroutine mpd_compute_tracking_error_implied_by_covar_grouped(covar_dates, covar, &
   strategy_weight_dates, strategy_weights, benchmark_weight_dates, benchmark_weights, &
   group_data, te, te_names, group_order, total_column, lookthrough_matrix, lookthrough_groups)
! MultiPortfolioData.compute_tracking_error_implied_by_covar with is_grouped=True: the
! RiskModel.compute_tre_history total and standalone group tracking errors of the dated input
! weights (group labels from resolve_reporting_inputs, aligned to the covariance assets),
! reindexed to the columns of get_group_dict(group_data, group_order, total_column) or, with
! lookthrough_matrix, to [total_column] + the resolve_group_partition(group_data, assets,
! lookthrough_matrix, group_order) groups; absent groups are zero. total_column default
! 'Total' ('' = None: the total is dropped)
integer, intent(in) :: covar_dates(:), strategy_weight_dates(:), benchmark_weight_dates(:)
real(dp), intent(in) :: covar(:, :, :), strategy_weights(:, :), benchmark_weights(:, :)
character(len=*), intent(in) :: group_data(:)
real(dp), allocatable, intent(out) :: te(:, :)
character(len=group_name_len), allocatable, intent(out) :: te_names(:)
character(len=*), intent(in), optional :: group_order(:), total_column, lookthrough_groups(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
type(risk_model_t) :: rm
character(len=:), allocatable :: tc
character(len=group_len), allocatable :: rm_names(:), lt_names(:), go(:)
logical, allocatable :: members(:, :)
real(dp), allocatable :: raw(:, :), partition(:, :)
integer :: g, k
tc = 'Total'
if (present(total_column)) tc = trim(total_column)
rm = risk_model_new(covar_dates, covar)
raw = compute_tre_by_group_history(rm, benchmark_weights, strategy_weights, group_data, rm_names, &
   benchmark_weight_dates, strategy_weight_dates, lookthrough_matrix, lookthrough_groups)
if (present(lookthrough_matrix)) then
   if (present(group_order)) go = group_order  ! resolve_group_partition needs group_len labels
   call resolve_group_partition(group_data, partition, lt_names, lookthrough_matrix, &
      lookthrough_groups, go)
   if (len(tc) > 0) then
      te_names = [character(len=group_name_len) :: tc, lt_names]
   else
      te_names = [character(len=group_name_len) :: lt_names]
   end if
else
   call get_group_dict(group_data, members, te_names, group_order, tc)
end if
allocate (te(size(covar_dates), size(te_names)))
do g = 1, size(te_names)
   if (len(tc) > 0 .and. te_names(g) == tc) then
      te(:, g) = raw(:, 1)
      cycle
   end if
   k = findloc(rm_names, te_names(g), dim=1)
   if (k > 0) then
      te(:, g) = raw(:, k + 1)
   else
      te(:, g) = 0.0_dp
   end if
end do
end subroutine mpd_compute_tracking_error_implied_by_covar_grouped

end module qis_portfolio_analytics_ext
