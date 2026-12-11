! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/rolling_signal_monitor.py: dated per-asset rolling signal
! diagnostics (historical uncentred EW cross-moment or point-in-time EW Pearson IC) on
! overlapping windows of daily log returns, daily cross-sectional medians per group and the
! box statistics of those medians.
!
! Data mapping: returns(t, n) on sorted dates; signals(ts, n) on their own sorted dates with the
! same asset columns; groups(n) positive integer codes (the Total population is group id 0);
! eligibility(te, n) holds 1 (True), 0 (False) or NaN (missing). lags are the input row counts
! (the display labels are descriptive and omitted). start / as_of are dates (optional).
module qis_rolling_signal_monitor
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: searchsorted_right, searchsorted_left
use qis_np_ops, only: nanmedian, quantile
use qis_ewm, only: compute_ewm, compute_ewm_vol
use qis_signal_diagnostics, only: rolling_sum, np_sum
implicit none
private
public :: rolling_signal_monitor_t, date_box_t, compute_rolling_signal_monitor, ewm_corr, &
   MODE_HISTORICAL, MODE_PEARSON, HISTORICAL_LAGS

! RollingMonitorMode
integer, parameter :: MODE_HISTORICAL = 1, MODE_PEARSON = 2
! HISTORICAL_LAGS row counts (W, 2W, 3W, 1M, 2M, Q, 2Q, 3Q, A)
integer, parameter :: HISTORICAL_LAGS(9) = [7, 14, 21, 30, 60, 91, 182, 273, 365]

type :: date_box_t
   ! _date_box of the dated medians
   integer :: n_dates = 0
   real(dp) :: q1 = 0, median = 0, q3 = 0, whisker_low = 0, whisker_high = 0
end type date_box_t

type :: rolling_signal_monitor_t
   ! RollingSignalMonitor: assets(date, asset, lag) histories from start; for each date, group
   ! (group_ids(1) = 0 is Total, then the groups in first-appearance order) and lag the valid
   ! asset count and the cross-sectional median; boxes(group, lag)
   integer :: mode = MODE_HISTORICAL
   integer, allocatable :: dates(:), lag_rows(:), group_ids(:)
   real(dp), allocatable :: assets(:, :, :), median(:, :, :)
   integer, allocatable :: n_assets(:, :, :)
   type(date_box_t), allocatable :: boxes(:, :)
end type rolling_signal_monitor_t

contains

function ewm_cov(x, y, span, minp) result(out)
! pandas window_aggregations.ewmcov with adjust=True, ignore_na=False, bias=True
real(dp), intent(in) :: x(:), y(:), span
integer, intent(in) :: minp
real(dp) :: out(size(x))
real(dp) :: alpha, owf, new_wt, mean_x, mean_y, cov, sum_wt, sum_wt2, old_wt, cx, cy, omx, omy
integer :: i, nobs
logical :: is_obs
if (size(x) == 0) return
alpha = 1.0_dp/(1.0_dp + (span - 1.0_dp)/2.0_dp)
owf = 1.0_dp - alpha
new_wt = 1.0_dp
mean_x = x(1); mean_y = y(1)
is_obs = .not. (is_nan(mean_x) .or. is_nan(mean_y))
nobs = merge(1, 0, is_obs)
if (.not. is_obs) then
   mean_x = nan(); mean_y = nan()
end if
out(1) = nan()
if (nobs >= minp) out(1) = 0.0_dp
cov = 0.0_dp; sum_wt = 1.0_dp; sum_wt2 = 1.0_dp; old_wt = 1.0_dp
do i = 2, size(x)
   cx = x(i); cy = y(i)
   is_obs = .not. (is_nan(cx) .or. is_nan(cy))
   if (is_obs) nobs = nobs + 1
   if (.not. is_nan(mean_x)) then
      sum_wt = sum_wt*owf
      sum_wt2 = sum_wt2*(owf*owf)
      old_wt = old_wt*owf
      if (is_obs) then
         omx = mean_x; omy = mean_y
         if (mean_x /= cx) mean_x = ((old_wt*omx) + (new_wt*cx))/(old_wt + new_wt)
         if (mean_y /= cy) mean_y = ((old_wt*omy) + (new_wt*cy))/(old_wt + new_wt)
         cov = ((old_wt*(cov + ((omx - mean_x)*(omy - mean_y)))) + &
            (new_wt*((cx - mean_x)*(cy - mean_y))))/(old_wt + new_wt)
         sum_wt = sum_wt + new_wt
         sum_wt2 = sum_wt2 + new_wt*new_wt
         old_wt = old_wt + new_wt
      end if
   else if (is_obs) then
      mean_x = cx; mean_y = cy
   end if
   if (nobs >= minp) then
      out(i) = cov
   else
      out(i) = nan()
   end if
end do
end function ewm_cov

function ewm_corr(x, y, span, min_periods) result(c)
! pandas Series.ewm(span, min_periods, adjust=True, ignore_na=False).corr(other)
real(dp), intent(in) :: x(:), y(:), span
integer, intent(in) :: min_periods
real(dp) :: c(size(x))
real(dp) :: vx(size(x)), vy(size(x)), cv(size(x)), p(size(x))
integer :: mp
mp = max(min_periods, 1)
cv = ewm_cov(x, y, span, mp)
vx = ewm_cov(x, x, span, mp)
vy = ewm_cov(y, y, span, mp)
p = vx*vy
where (p < 0.0_dp) p = 0.0_dp
c = cv/sqrt(p)
end function ewm_corr

function masked_ratio(a, v) result(r)
! a / v.mask(np.isclose(v, 0)): NaN where |v| <= 1e-8
real(dp), intent(in) :: a(:, :), v(:, :)
real(dp) :: r(size(a, 1), size(a, 2))
r = a/v
where (abs(v) <= 1.0e-8_dp) r = nan()
end function masked_ratio

function shift_rows(x, k) result(y)
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: k
real(dp) :: y(size(x, 1), size(x, 2))
integer :: t
y = nan()
do t = 1, size(x, 1)
   if (t - k >= 1 .and. t - k <= size(x, 1)) y(t, :) = x(t - k, :)
end do
end function shift_rows

function historical_estimate(x, y, span) result(e)
! _historical_estimate: uncentred EW cross-moment over the EW root mean squares, seeded with
! the sample mean squares (cross moment seeded at zero), from the first complete pair
real(dp), intent(in) :: x(:, :), y(:, :), span
real(dp) :: e(size(x, 1), size(x, 2))
real(dp) :: vx(size(x, 1), size(x, 2)), vy(size(x, 1), size(x, 2)), cr(size(x, 1), size(x, 2)), &
   sc(size(x, 1), size(x, 2))
integer :: j, t
logical :: started
vx = moment(x**2, seeds(x**2))
vy = moment(y**2, seeds(y**2))
cr = moment(x*y, [(0.0_dp, j=1, size(x, 2))])
sc = sqrt(vx*vy)
e = masked_ratio(cr, sc)
do j = 1, size(x, 2)
   started = .false.
   do t = 1, size(x, 1)
      if (.not. (is_nan(x(t, j)) .or. is_nan(y(t, j)))) started = .true.
      if (.not. started) e(t, j) = nan()
   end do
end do
contains
function seeds(v) result(s)
   real(dp), intent(in) :: v(:, :)
   real(dp) :: s(size(v, 2))
   integer :: jj, nn
   do jj = 1, size(v, 2)
      nn = count(.not. is_nan(v(:, jj)))
      if (nn > 0) then
         s(jj) = np_sum(merge(v(:, jj), 0.0_dp, .not. is_nan(v(:, jj))))/nn
      else
         s(jj) = 0.0_dp
      end if
   end do
end function seeds
function moment(v, seed) result(m)
   ! _historical_moment: the seed replaces row zero, then compute_ewm from that seed
   real(dp), intent(in) :: v(:, :), seed(:)
   real(dp) :: m(size(v, 1), size(v, 2))
   real(dp) :: w(size(v, 1), size(v, 2))
   w = v
   if (size(w, 1) > 0) w(1, :) = seed
   m = compute_ewm(w, span=span, init_value=seed)
end function moment
end function historical_estimate

function date_box(values) result(b)
! _date_box
real(dp), intent(in) :: values(:)
type(date_box_t) :: b
real(dp), allocatable :: v(:)
real(dp) :: width
v = pack(values, .not. is_nan(values))
b%n_dates = size(v)
b%q1 = nan(); b%median = nan(); b%q3 = nan(); b%whisker_low = nan(); b%whisker_high = nan()
if (size(v) == 0) return
b%q1 = quantile(v, 0.25_dp); b%median = quantile(v, 0.5_dp); b%q3 = quantile(v, 0.75_dp)
width = 1.5_dp*(b%q3 - b%q1)
b%whisker_low = min(b%q1, minval(v, mask=v >= b%q1 - width))
b%whisker_high = max(b%q3, maxval(v, mask=v <= b%q3 + width))
end function date_box

function compute_rolling_signal_monitor(dates, returns, signal_dates, signals, groups, mode, &
   eligibility_dates, eligibility, lags, start, as_of) result(res)
! compute_rolling_signal_monitor: per-lag rolling estimates per asset, daily valid counts and
! medians per group (Total first) and box statistics of the medians
integer, intent(in) :: dates(:), signal_dates(:), groups(:), mode
real(dp), intent(in) :: returns(:, :), signals(:, :)
integer, intent(in), optional :: eligibility_dates(:), lags(:), start, as_of
real(dp), intent(in), optional :: eligibility(:, :)
type(rolling_signal_monitor_t) :: res
integer, allocatable :: lg(:), dsel(:), ssel(:), out_rows(:), members(:)
real(dp), allocatable :: daily(:, :), scores(:, :), sraw(:, :), vol(:, :), scaled(:, :), &
   x(:, :), y(:, :), est(:, :)
integer :: n, nt, t, k, il, h, j, g, ng, ig
logical :: historical
logical, allocatable :: paired(:)
if (present(lags)) then
   lg = lags
else
   lg = HISTORICAL_LAGS
end if
if (size(lg) == 0 .or. any(lg < 2)) &
   call qis_error('supply unique lag labels and integer spans of at least two rows')
if (mode /= MODE_HISTORICAL .and. mode /= MODE_PEARSON) call qis_error('unknown monitor mode')
call check_dates(dates); call check_dates(signal_dates)
if (present(eligibility_dates) .and. mode == MODE_PEARSON) call check_dates(eligibility_dates)
n = size(returns, 2)
if (size(signals, 2) /= n .or. size(groups) /= n) &
   call qis_error('supply a named group distinct from Total for each common asset')
if (any(groups <= 0)) call qis_error('supply a named group distinct from Total for each '// &
   'common asset')
historical = mode == MODE_HISTORICAL
res%mode = mode
if (present(as_of)) then
   dsel = pack([(t, t=1, size(dates))], dates <= as_of)
   ssel = pack([(t, t=1, size(signal_dates))], signal_dates <= as_of)
else
   dsel = [(t, t=1, size(dates))]
   ssel = [(t, t=1, size(signal_dates))]
end if
daily = returns(dsel, :)
where (.not. is_finite(daily)) daily = nan()
nt = size(dsel)
if (present(start)) then
   out_rows = pack([(t, t=1, nt)], dates(dsel) >= start)
else
   out_rows = [(t, t=1, nt)]
end if
if (size(out_rows) == 0 .or. n == 0) &
   call qis_error('no common assets or return rows in the requested period')
sraw = signals(ssel, :)
where (.not. is_finite(sraw)) sraw = nan()
allocate (scores(nt, n))
scores = nan()
if (historical) then
   where (is_nan(daily)) daily = 0.0_dp
   where (is_nan(sraw)) sraw = 0.0_dp
   do t = 1, nt
      k = searchsorted_right(signal_dates(ssel), dates(dsel(t)))
      if (k >= 1) scores(t, :) = sraw(k, :)
   end do
else
   do t = 1, nt
      k = searchsorted_left(signal_dates(ssel), dates(dsel(t)))
      if (k <= size(ssel)) then
         if (signal_dates(ssel(k)) == dates(dsel(t))) scores(t, :) = sraw(k, :)
      end if
   end do
   if (present(eligibility)) then
      if (.not. all(is_nan(eligibility) .or. eligibility == 0.0_dp .or. eligibility == 1.0_dp)) &
         call qis_error('supply boolean membership for each common asset')
      do t = 1, nt
         k = searchsorted_right(eligibility_dates, dates(dsel(t)))
         if (k >= 1) then
            where (eligibility(k, :) /= 1.0_dp .or. is_nan(eligibility(k, :))) scores(t, :) = nan()
         else
            scores(t, :) = nan()
         end if
      end do
   end if
   vol = shift_rows(compute_ewm_vol(daily, ewm_lambda=0.94_dp), 1)
   scaled = masked_ratio(daily, vol)
end if
! groups: Total, then first appearance
res%group_ids = [0]
do j = 1, n
   if (.not. any(res%group_ids(2:) == groups(j))) res%group_ids = [res%group_ids, groups(j)]
end do
ng = size(res%group_ids)
res%dates = dates(dsel(out_rows))
res%lag_rows = lg
allocate (res%assets(size(out_rows), n, size(lg)), res%median(size(out_rows), ng, size(lg)), &
   res%n_assets(size(out_rows), ng, size(lg)), res%boxes(ng, size(lg)))
allocate (y(nt, n), paired(nt))
do il = 1, size(lg)
   h = lg(il)
   if (historical) then
      vol = compute_ewm_vol(daily, span=real(h, dp))
      scaled = masked_ratio(daily, vol)
   end if
   x = shift_rows(scores, h)
   do j = 1, n
      y(:, j) = rolling_sum(scaled(:, j), h)
   end do
   if (historical) then
      est = historical_estimate(x, y, real(h, dp))
   else
      allocate (est(nt, n))
      do j = 1, n
         paired = .not. (is_nan(x(:, j)) .or. is_nan(y(:, j)))
         est(:, j) = ewm_corr(merge(x(:, j), nan(), paired), merge(y(:, j), nan(), paired), &
            real(h, dp), h)
         where (.not. paired) est(:, j) = nan()
      end do
   end if
   est = est(out_rows, :)
   where (.not. is_finite(est)) est = nan()
   res%assets(:, :, il) = est
   do ig = 1, ng
      g = res%group_ids(ig)
      if (g == 0) then
         members = [(j, j=1, n)]
      else
         members = pack([(j, j=1, n)], groups == g)
      end if
      do t = 1, size(out_rows)
         res%n_assets(t, ig, il) = count(.not. is_nan(est(t, members)))
         res%median(t, ig, il) = nanmedian(est(t, members))
      end do
      res%boxes(ig, il) = date_box(res%median(:, ig, il))
   end do
   deallocate (est)
end do
contains
subroutine check_dates(d)
   integer, intent(in) :: d(:)
   if (size(d) > 1) then
      if (any(d(2:) <= d(:size(d) - 1))) &
         call qis_error('supply sorted unique dates and unique asset columns')
   end if
end subroutine check_dates
end function compute_rolling_signal_monitor

end module qis_rolling_signal_monitor
