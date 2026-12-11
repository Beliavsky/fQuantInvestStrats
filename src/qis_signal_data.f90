! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the numeric parts of qis/portfolio/signal_data.py: StrategySignalData panels, their
! differences on a block or calendar grid (asdiff) and the no-intercept OLS attribution of the
! weight changes to carry, momentum, target-vol and leverage changes (joint, by group and per
! ticker), plus the current signal by groups.
!
! Data mapping: all panels share dates(t) and the ticker columns 1..n; ra_carry is optional
! (unallocated = None). Tickers and groups are column numbers and integer codes. locate_period
! takes the start / end dates of the TimePeriod. Skipped: rename_data (a pandas label
! operation), the TimePeriod objects (returned as start / end dates) and the statsmodels result
! objects (the OLS fit is qis_regression's ols_result). The current-signal and weight-change
! sheets of the strategy factsheet that use these are in qis_factsheets.
module qis_signal_data
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_dates, only: date_range, parse_freq, freq_t, roll_forward, searchsorted_left
use qis_regression, only: ols_result, ols
use qis_signal_diagnostics, only: np_sum
implicit none
private
public :: strategy_signal_data_t, signal_change_prediction_t, current_signal_by_groups_t, &
   asdiff, estimate_signal_changes_joint, estimate_signal_changes_individual, &
   estimate_signal_changes_by_groups, get_current_signal_by_groups, resample_at_int_index, &
   resample_at_freq_nanmean, locate_period

type :: strategy_signal_data_t
   ! StrategySignalData (log_returns only defines the default tickers)
   integer, allocatable :: dates(:)
   real(dp), allocatable :: log_returns(:, :), ra_carry(:, :), momentum(:, :), signal(:, :), &
      instrument_vols(:, :), instrument_target_vols(:, :), &
      instrument_target_signal_vol_weights(:, :), instrument_portfolio_leverages(:, :), &
      weights(:, :)
end type strategy_signal_data_t

type :: signal_change_prediction_t
   ! predictions table: per ticker the contribution of each x (carry_change if ra_carry,
   ! momentum_change, target_vol_change, port_leverage_change), predicted, actual, residual,
   ! residual % and r2; the fitted OLS; the prediction period (two last diff dates)
   integer, allocatable :: tickers(:)
   real(dp), allocatable :: contributions(:, :)
   real(dp), allocatable :: predicted(:), actual(:), residual(:), residual_pct(:), r2(:)
   type(ols_result), allocatable :: fits(:)    ! one (joint) or one per ticker (individual)
   integer :: period_start = 0, period_end = 0
end type signal_change_prediction_t

type :: current_signal_by_groups_t
   ! get_current_signal_by_groups: dates of the two snapshots, per group nan-means, and the
   ! per-ticker snapshots
   integer :: last_date = 0, current_date = 0
   integer, allocatable :: group_ids(:)
   real(dp), allocatable :: last_mean(:), current_mean(:), last_signals(:), current_signals(:)
end type current_signal_by_groups_t

contains

subroutine resample_at_int_index(dates, x, sample_size, out_dates, out)
! df_resample_at_int_index(func=None): blocks of sample_size rows counted back from the last
! row (an incomplete first block kept), last non-NaN value per column, labelled by the last date
integer, intent(in) :: dates(:), sample_size
real(dp), intent(in) :: x(:, :)
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: out(:, :)
integer :: nb, b, n, lo, hi, j, i
if (sample_size <= 0) call qis_error('sample_size must be a positive integer')
n = size(dates)
if (sample_size == 1) then
   out_dates = dates; out = x
   return
end if
nb = (n + sample_size - 1)/sample_size
allocate (out_dates(nb), out(nb, size(x, 2)))
out = nan()
do b = 1, nb
   hi = n - (nb - b)*sample_size
   lo = max(1, hi - sample_size + 1)
   out_dates(b) = dates(hi)
   do j = 1, size(x, 2)
      do i = hi, lo, -1
         if (.not. is_nan(x(i, j))) then
            out(b, j) = x(i, j)
            exit
         end if
      end do
   end do
end do
end subroutine resample_at_int_index

subroutine resample_at_freq_nanmean(dates, x, freq, out_dates, out)
! df_resample_at_freq(agg_func=np.nanmean, include_end_date=True, fill_na_method='ffill'):
! period nan-means up to the last in-sample period end, the nan-mean of the remaining tail
! appended at the last date, then forward filled
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: out(:, :)
integer, allocatable :: ins(:), labels(:), lab(:)
type(freq_t) :: f
integer :: n, t, k, j, last_in, np
n = size(dates)
if (n == 0) then
   out_dates = dates; out = x
   return
end if
ins = date_range(dates(1), dates(n), freq)
if (size(ins) == 0) then
   call qis_warn('df_resample_at_freq: no periods for freq='//trim(freq))
   out_dates = dates; out = x
   return
end if
f = parse_freq(freq)
last_in = count(dates <= ins(size(ins)))
labels = date_range(roll_forward(dates(1), f), roll_forward(dates(last_in), f), freq)
np = size(labels)
allocate (lab(n))
do t = 1, last_in
   lab(t) = searchsorted_left(labels, roll_forward(dates(t), f))
end do
if (labels(np) < dates(n)) then
   out_dates = [labels, dates(n)]
else
   out_dates = labels
end if
allocate (out(size(out_dates), size(x, 2)))
do j = 1, size(x, 2)
   do k = 1, np
      out(k, j) = nanmean_np(x(pack([(t, t=1, last_in)], lab(1:last_in) == k), j))
   end do
   if (size(out_dates) > np) out(np + 1, j) = nanmean_np(x(pack([(t, t=1, n)], &
      dates > labels(np)), j))
end do
! ffill
do k = 2, size(out_dates)
   where (is_nan(out(k, :))) out(k, :) = out(k - 1, :)
end do
contains
real(dp) function nanmean_np(v)
   real(dp), intent(in) :: v(:)
   integer :: c
   c = count(.not. is_nan(v))
   if (c == 0) then
      nanmean_np = nan()
   else
      nanmean_np = np_sum(merge(v, 0.0_dp, .not. is_nan(v)))/c
   end if
end function nanmean_np
end subroutine resample_at_freq_nanmean

function locate_period(ssd, start_date, end_date) result(out)
! StrategySignalData.locate_period: every panel restricted to the rows with dates in
! [start_date, end_date] (TimePeriod.locate; an omitted bound is open)
type(strategy_signal_data_t), intent(in) :: ssd
integer, intent(in), optional :: start_date, end_date
type(strategy_signal_data_t) :: out
logical, allocatable :: m(:)
integer, allocatable :: rows(:)
integer :: i
m = [(.true., i = 1, size(ssd%dates))]
if (present(start_date)) m = m .and. ssd%dates >= start_date
if (present(end_date)) m = m .and. ssd%dates <= end_date
rows = pack([(i, i = 1, size(ssd%dates))], m)
out%dates = ssd%dates(rows)
if (allocated(ssd%log_returns)) out%log_returns = ssd%log_returns(rows, :)
if (allocated(ssd%ra_carry)) out%ra_carry = ssd%ra_carry(rows, :)
if (allocated(ssd%momentum)) out%momentum = ssd%momentum(rows, :)
if (allocated(ssd%signal)) out%signal = ssd%signal(rows, :)
if (allocated(ssd%instrument_vols)) out%instrument_vols = ssd%instrument_vols(rows, :)
if (allocated(ssd%instrument_target_vols)) out%instrument_target_vols = ssd%instrument_target_vols(rows, :)
if (allocated(ssd%instrument_target_signal_vol_weights)) out%instrument_target_signal_vol_weights = &
   ssd%instrument_target_signal_vol_weights(rows, :)
if (allocated(ssd%instrument_portfolio_leverages)) out%instrument_portfolio_leverages = &
   ssd%instrument_portfolio_leverages(rows, :)
if (allocated(ssd%weights)) out%weights = ssd%weights(rows, :)
end function locate_period

function diff_rows(x) result(d)
real(dp), intent(in) :: x(:, :)
real(dp) :: d(size(x, 1), size(x, 2))
d = nan()
if (size(x, 1) > 1) d(2:, :) = x(2:, :) - x(:size(x, 1) - 1, :)
end function diff_rows

function asdiff(ssd, tickers, freq, sample_size) result(out)
! StrategySignalData.asdiff: every panel restricted to tickers, resampled (blocks of
! sample_size rows, default 21, or calendar nan-means when sample_size <= 0 and freq given)
! and differenced
type(strategy_signal_data_t), intent(in) :: ssd
integer, intent(in), optional :: tickers(:), sample_size
character(len=*), intent(in), optional :: freq
type(strategy_signal_data_t) :: out
integer, allocatable :: tk(:)
integer :: ss, i
ss = 21
if (present(sample_size)) ss = sample_size
if (present(tickers)) then
   tk = tickers
else
   tk = [(i, i=1, size(ssd%log_returns, 2))]
end if
call one(ssd%log_returns, out%log_returns)
call one(ssd%ra_carry, out%ra_carry)
call one(ssd%momentum, out%momentum)
call one(ssd%signal, out%signal)
call one(ssd%instrument_vols, out%instrument_vols)
call one(ssd%instrument_target_vols, out%instrument_target_vols)
call one(ssd%instrument_target_signal_vol_weights, out%instrument_target_signal_vol_weights)
call one(ssd%instrument_portfolio_leverages, out%instrument_portfolio_leverages)
call one(ssd%weights, out%weights)
contains
subroutine one(x, y)
   real(dp), allocatable, intent(in) :: x(:, :)
   real(dp), allocatable, intent(out) :: y(:, :)
   integer, allocatable :: od(:)
   real(dp), allocatable :: r(:, :)
   if (.not. allocated(x)) return
   if (ss > 0) then
      call resample_at_int_index(ssd%dates, x(:, tk), ss, od, r)
   else
      if (.not. present(freq)) call qis_error('asdiff requires freq when sample_size is None')
      call resample_at_freq_nanmean(ssd%dates, x(:, tk), freq, od, r)
   end if
   y = diff_rows(r)
   out%dates = od
end subroutine one
end function asdiff

subroutine melt_labels(x, labels, values)
! melt_df_by_columns(df.iloc[:-1]): all-NaN columns dropped, columns stacked, NaN values
! dropped; labels are the melt row positions (0-based) of the retained values
real(dp), intent(in) :: x(:, :)
integer, allocatable, intent(out) :: labels(:)
real(dp), allocatable, intent(out) :: values(:)
integer :: j, t, kept, nr
nr = size(x, 1)
allocate (labels(0), values(0))
kept = 0
do j = 1, size(x, 2)
   if (all(is_nan(x(:, j)))) cycle
   do t = 1, nr
      if (.not. is_nan(x(t, j))) then
         labels = [labels, kept*nr + t - 1]
         values = [values, x(t, j)]
      end if
   end do
   kept = kept + 1
end do
end subroutine melt_labels

function x_panels(d) result(nx)
type(strategy_signal_data_t), intent(in) :: d
integer :: nx
nx = 3
if (allocated(d%ra_carry)) nx = 4
end function x_panels

function x_panel(d, k) result(p)
! the k-th explanatory diff panel: carry (if present), momentum, target vol, leverage
type(strategy_signal_data_t), intent(in) :: d
integer, intent(in) :: k
real(dp), allocatable :: p(:, :)
integer :: kk
kk = k
if (.not. allocated(d%ra_carry)) kk = k + 1
select case (kk)
case (1)
   p = d%ra_carry
case (2)
   p = d%momentum
case (3)
   p = d%instrument_target_vols
case default
   p = d%instrument_portfolio_leverages
end select
end function x_panel

function estimate_signal_changes_joint(ssd, tickers, freq, sample_size) result(pred)
! StrategySignalData.estimate_signal_changes_joint: pooled no-intercept OLS of the stacked
! weight changes on the stacked x changes (last observation held back), and its prediction of
! the last change of each ticker
type(strategy_signal_data_t), intent(in) :: ssd
integer, intent(in), optional :: tickers(:), sample_size
character(len=*), intent(in), optional :: freq
type(signal_change_prediction_t) :: pred
type(strategy_signal_data_t) :: d
integer :: nx, k, nt, i, j, maxlab
integer, allocatable :: tk(:), ylab(:), xlab(:), rows(:)
real(dp), allocatable :: yv(:), xv(:), ydense(:), xdense(:, :), p(:, :), xs(:, :), ys(:)
logical, allocatable :: ok(:)
if (present(tickers)) then
   tk = tickers
else
   tk = [(i, i=1, size(ssd%log_returns, 2))]
end if
d = asdiff(ssd, tk, freq, sample_size)
nt = size(d%dates)
nx = x_panels(d)
maxlab = nt*size(tk)
allocate (ydense(0:maxlab), xdense(0:maxlab, nx))
ydense = nan(); xdense = nan()
call melt_labels(d%weights(:nt - 1, :), ylab, yv)
ydense(ylab) = yv
do k = 1, nx
   p = x_panel(d, k)
   call melt_labels(p(:nt - 1, :), xlab, xv)
   xdense(xlab, k) = xv
end do
allocate (ok(0:maxlab))
do i = 0, maxlab
   ok(i) = all(.not. is_nan(xdense(i, :)))
end do
rows = pack([(i, i=0, maxlab)], ok)
xs = xdense(rows, :)
ys = ydense(rows)
call fit_no_intercept(xs, ys, pred)
allocate (pred%contributions(size(tk), nx), pred%predicted(size(tk)), pred%actual(size(tk)), &
   pred%residual(size(tk)), pred%residual_pct(size(tk)), pred%r2(size(tk)))
pred%tickers = tk
do j = 1, size(tk)
   do k = 1, nx
      p = x_panel(d, k)
      pred%contributions(j, k) = pred%fits(1)%params(k)*p(nt, j)
   end do
   call finish(pred, j, d%weights(nt, j), 1)
end do
pred%period_start = d%dates(nt - 1)
pred%period_end = d%dates(nt)
end function estimate_signal_changes_joint

subroutine fit_no_intercept(x, y, pred)
! fit_ols(x, y, order=1, fit_intercept=False): rows with any non-finite value dropped
real(dp), intent(in) :: x(:, :), y(:)
type(signal_change_prediction_t), intent(inout) :: pred
logical :: cond(size(y))
integer :: i, k
real(dp), allocatable :: xs(:, :)
cond = is_finite(y)
do i = 1, size(y)
   cond(i) = cond(i) .and. all(is_finite(x(i, :)))
end do
allocate (xs(count(cond), size(x, 2)))
do k = 1, size(x, 2)
   xs(:, k) = pack(x(:, k), cond)
end do
if (.not. allocated(pred%fits)) allocate (pred%fits(0))
pred%fits = [pred%fits, ols(pack(y, cond), xs)]
end subroutine fit_no_intercept

subroutine finish(pred, j, actual, ifit)
type(signal_change_prediction_t), intent(inout) :: pred
integer, intent(in) :: j, ifit
real(dp), intent(in) :: actual
pred%predicted(j) = sum(pred%contributions(j, :))
pred%actual(j) = actual
pred%residual(j) = actual - pred%predicted(j)
pred%residual_pct(j) = pred%predicted(j)/actual
pred%r2(j) = pred%fits(ifit)%rsquared
end subroutine finish

function estimate_signal_changes_individual(ssd, tickers, freq, sample_size) result(pred)
! StrategySignalData.estimate_signal_changes_individual: per-ticker no-intercept OLS of the
! weight changes on the x changes (last observation held back) and the prediction of the last
type(strategy_signal_data_t), intent(in) :: ssd
integer, intent(in), optional :: tickers(:), sample_size
character(len=*), intent(in), optional :: freq
type(signal_change_prediction_t) :: pred
type(strategy_signal_data_t) :: d
integer :: nx, k, nt, i, j
integer, allocatable :: tk(:)
real(dp), allocatable :: x(:, :), p(:, :)
if (present(tickers)) then
   tk = tickers
else
   tk = [(i, i=1, size(ssd%log_returns, 2))]
end if
d = asdiff(ssd, tk, freq, sample_size)
nt = size(d%dates)
nx = x_panels(d)
allocate (pred%contributions(size(tk), nx), pred%predicted(size(tk)), pred%actual(size(tk)), &
   pred%residual(size(tk)), pred%residual_pct(size(tk)), pred%r2(size(tk)), x(nt, nx))
pred%tickers = tk
do j = 1, size(tk)
   do k = 1, nx
      p = x_panel(d, k)
      x(:, k) = p(:, j)
   end do
   call fit_no_intercept(x(:nt - 1, :), d%weights(:nt - 1, j), pred)
   pred%contributions(j, :) = pred%fits(j)%params*x(nt, :)
   call finish(pred, j, d%weights(nt, j), j)
end do
pred%period_start = d%dates(nt - 1)
pred%period_end = d%dates(nt)
end function estimate_signal_changes_individual

function estimate_signal_changes_by_groups(ssd, group_data, group_order, freq, sample_size) &
   result(preds)
! StrategySignalData.estimate_signal_changes_by_groups: the joint estimate for the tickers of
! each group (groups in group_order, default sorted labels as get_group_dict)
type(strategy_signal_data_t), intent(in) :: ssd
integer, intent(in) :: group_data(:)
integer, intent(in), optional :: group_order(:), sample_size
character(len=*), intent(in), optional :: freq
type(signal_change_prediction_t), allocatable :: preds(:)
integer, allocatable :: order(:)
integer :: g, j
order = group_list(group_data, group_order)
allocate (preds(size(order)))
do g = 1, size(order)
   preds(g) = estimate_signal_changes_joint(ssd, pack([(j, j=1, size(group_data))], &
      group_data == order(g)), freq, sample_size)
end do
end function estimate_signal_changes_by_groups

function group_list(group_data, group_order) result(order)
! group order of get_group_dict: the sorted distinct labels, or group_order (labels present in
! group_data) followed by the remaining sorted labels (merge_lists_unique)
integer, intent(in) :: group_data(:)
integer, intent(in), optional :: group_order(:)
integer, allocatable :: order(:), data_groups(:)
integer :: j, k, tmp
allocate (data_groups(0))
do j = 1, size(group_data)
   if (.not. any(data_groups == group_data(j))) data_groups = [data_groups, group_data(j)]
end do
do j = 2, size(data_groups)
   tmp = data_groups(j)
   k = j - 1
   do while (k >= 1)
      if (data_groups(k) <= tmp) exit
      data_groups(k + 1) = data_groups(k)
      k = k - 1
   end do
   data_groups(k + 1) = tmp
end do
if (.not. present(group_order)) then
   order = data_groups
   return
end if
allocate (order(0))
do j = 1, size(group_order)
   if (any(data_groups == group_order(j)) .and. .not. any(order == group_order(j))) &
      order = [order, group_order(j)]
end do
do j = 1, size(data_groups)
   if (.not. any(order == data_groups(j))) order = [order, data_groups(j)]
end do
end function group_list

function get_current_signal_by_groups(ssd, group_data, group_order) result(res)
! StrategySignalData.get_current_signal_by_groups: signals 21 rows before the end and at the
! end, with their nan-means by group
type(strategy_signal_data_t), intent(in) :: ssd
integer, intent(in) :: group_data(:)
integer, intent(in), optional :: group_order(:)
type(current_signal_by_groups_t) :: res
integer :: nt, g
logical, allocatable :: m(:)
nt = size(ssd%dates)
if (nt < 21) call qis_error('get_current_signal_by_groups needs at least 21 signal rows')
res%last_date = ssd%dates(nt - 20)
res%current_date = ssd%dates(nt)
res%last_signals = ssd%signal(nt - 20, :)
res%current_signals = ssd%signal(nt, :)
res%group_ids = group_list(group_data, group_order)
allocate (res%last_mean(size(res%group_ids)), res%current_mean(size(res%group_ids)))
do g = 1, size(res%group_ids)
   m = group_data == res%group_ids(g)
   res%last_mean(g) = nanmean_of(pack(res%last_signals, m))
   res%current_mean(g) = nanmean_of(pack(res%current_signals, m))
end do
contains
real(dp) function nanmean_of(v)
   real(dp), intent(in) :: v(:)
   integer :: c
   c = count(.not. is_nan(v))
   if (c == 0) then
      nanmean_of = nan()
   else
      nanmean_of = np_sum(merge(v, 0.0_dp, .not. is_nan(v)))/c
   end if
end function nanmean_of
end function get_current_signal_by_groups

end module qis_signal_data
