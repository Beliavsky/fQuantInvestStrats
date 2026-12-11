! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/stats/rolling_stats.py: rolling total and per-annum returns, rolling
! and EWMA volatilities, rolling Sharpe ratios and skewness.
!
! pandas rolling(window).apply(...) needs window non-missing values: a window with any NaN gives
! NaN. Panels are x(t, n): rows = dates, columns = assets.
module qis_rolling_stats
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: infer_annualisation_factor, date_range
use qis_timeseries, only: tseries, reindex_ffill
use qis_returns, only: to_returns, compute_pa_return
use qis_ewm, only: compute_ewm_vol
implicit none
private

! RollingPerfStat
integer, parameter, public :: RPS_TOTAL_RETURNS = 1, RPS_PA_RETURNS = 2, RPS_VOL = 3, &
   RPS_SHARPE = 4, RPS_SKEW = 5, RPS_EWMA_VOL = 6

public :: compute_rolling_perf_stat, compute_rolling_returns, compute_rolling_pa_returns, &
   compute_rolling_vols, compute_ewma_vols, compute_rolling_sharpes, compute_sharpe, &
   compute_sharpe_from_array, compute_rolling_skew, compute_skew, scipy_skew

contains

function compute_rolling_perf_stat(prices, rolling_perf_stat, roll_freq, roll_periods) &
   result(perf_stat)
! compute_rolling_perf_stat: dispatch on RollingPerfStat (default TOTAL_RETURNS, roll_freq 'B',
! roll_periods 260; roll_freq '' means None)
type(tseries), intent(in) :: prices
integer, intent(in), optional :: rolling_perf_stat, roll_periods
character(len=*), intent(in), optional :: roll_freq
type(tseries) :: perf_stat
integer :: rps, rp
character(len=:), allocatable :: fr
rps = RPS_TOTAL_RETURNS
if (present(rolling_perf_stat)) rps = rolling_perf_stat
rp = 260
if (present(roll_periods)) rp = roll_periods
fr = 'B'
if (present(roll_freq)) fr = roll_freq
select case (rps)
case (RPS_TOTAL_RETURNS)
   perf_stat = compute_rolling_returns(prices, fr, rp)
case (RPS_PA_RETURNS)
   perf_stat = compute_rolling_pa_returns(prices, rp)
case (RPS_VOL)
   perf_stat = compute_rolling_vols(prices, fr, rp)
case (RPS_SHARPE)
   perf_stat = compute_rolling_sharpes(prices, fr, rp)
case (RPS_SKEW)
   perf_stat = compute_rolling_skew(prices, fr, rp)
case (RPS_EWMA_VOL)
   perf_stat = compute_ewma_vols(prices, fr, rp)
case default
   call qis_error("rolling_perf_stats not implemented")
end select
end function compute_rolling_perf_stat

function compute_rolling_returns(prices, roll_freq, roll_periods) result(returns)
! compute_rolling_returns: p_t / p_{t-roll_periods} - 1 after prices.asfreq(roll_freq,
! method='ffill') (roll_freq absent or '' = None)
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: roll_freq
integer, intent(in), optional :: roll_periods
type(tseries) :: returns
integer :: rp, t
rp = 260
if (present(roll_periods)) rp = roll_periods
returns%names = prices%names
returns%dates = prices%dates
returns%x = prices%x
if (present(roll_freq)) then
   if (len_trim(roll_freq) > 0) then
      returns%dates = date_range(prices%dates(1), prices%dates(size(prices%dates)), roll_freq)
      returns%x = reindex_ffill(prices%dates, prices%x, returns%dates)
   end if
end if
t = size(returns%x, 1)
if (rp < t) then
   returns%x(rp + 1:, :) = returns%x(rp + 1:, :)/returns%x(1:t - rp, :) - 1.0_dp
end if
returns%x(1:min(rp, t), :) = nan()
end function compute_rolling_returns

function compute_rolling_pa_returns(prices, roll_periods) result(pa)
! compute_rolling_pa_returns: per-annum return (compute_pa_return) over each complete window of
! roll_periods prices
type(tseries), intent(in) :: prices
integer, intent(in), optional :: roll_periods
type(tseries) :: pa
real(dp) :: v(1)
integer :: rp, i, j
rp = 260
if (present(roll_periods)) rp = roll_periods
pa%names = prices%names
pa%dates = prices%dates
allocate (pa%x(size(prices%x, 1), size(prices%x, 2)))
pa%x = nan()
do j = 1, size(prices%x, 2)
   do i = rp, size(prices%x, 1)
      if (any(is_nan(prices%x(i - rp + 1:i, j)))) cycle
      v = compute_pa_return(prices%dates(i - rp + 1:i), prices%x(i - rp + 1:i, j:j))
      pa%x(i, j) = v(1)
   end do
end do
end function compute_rolling_pa_returns

function log_returns_at(prices, roll_freq) result(lr)
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: roll_freq
type(tseries) :: lr
lr = to_returns(prices, freq=roll_freq, is_log_returns=.true., drop_first=.false.)
end function log_returns_at

function compute_rolling_vols(prices, roll_freq, roll_periods) result(vols)
! compute_rolling_vols: annualised rolling std (ddof=1) of log returns at roll_freq
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: roll_freq
integer, intent(in), optional :: roll_periods
type(tseries) :: vols
real(dp) :: saf, m
integer :: rp
rp = 260
if (present(roll_periods)) rp = roll_periods
vols = log_returns_at(prices, roll_freq)
saf = sqrt(infer_annualisation_factor(vols%dates))
call rolling_apply(vols%x, rp, std1)
contains
   real(dp) function std1(x)
   real(dp), intent(in) :: x(:)
   m = sum(x)/size(x)
   std1 = saf*sqrt(sum((x - m)**2)/(size(x) - 1))
   end function std1
end function compute_rolling_vols

subroutine rolling_apply(x, window, func)
! x <- rolling(window).apply(func): NaN unless the window has no missing value
real(dp), intent(inout) :: x(:, :)
integer, intent(in) :: window
interface
   real(dp) function func(v)
   import :: dp
   real(dp), intent(in) :: v(:)
   end function func
end interface
real(dp) :: y(size(x, 1), size(x, 2))
integer :: i, j
y = nan()
do j = 1, size(x, 2)
   do i = window, size(x, 1)
      if (any(is_nan(x(i - window + 1:i, j)))) cycle
      y(i, j) = func(x(i - window + 1:i, j))
   end do
end do
x = y
end subroutine rolling_apply

function compute_ewma_vols(prices, roll_freq, roll_periods) result(vols)
! compute_ewma_vols: annualised EWM vol of log returns with span roll_periods
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: roll_freq
integer, intent(in), optional :: roll_periods
type(tseries) :: vols
integer :: rp
rp = 260
if (present(roll_periods)) rp = roll_periods
vols = log_returns_at(prices, roll_freq)
vols%x = compute_ewm_vol(vols%x, span=real(rp, dp), annualize=.true., dates=vols%dates)
end function compute_ewma_vols

function compute_rolling_sharpes(prices, roll_freq, roll_periods) result(sharpes)
! compute_rolling_sharpes: rolling saf expm1(mean) / std (ddof=1) of log returns
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: roll_freq
integer, intent(in), optional :: roll_periods
type(tseries) :: sharpes
real(dp) :: saf
integer :: rp
rp = 260
if (present(roll_periods)) rp = roll_periods
sharpes = log_returns_at(prices, roll_freq)
saf = sqrt(infer_annualisation_factor(sharpes%dates))
call rolling_apply(sharpes%x, rp, sh)
contains
   real(dp) function sh(x)
   real(dp), intent(in) :: x(:)
   sh = compute_sharpe_from_array(x, saf)
   end function sh
end function compute_rolling_sharpes

real(dp) function compute_sharpe_from_array(log_returns, saf) result(sharpe)
! _compute_sharpe_from_array: saf expm1(nanmean) / nanstd (ddof=1) over all entries
real(dp), intent(in) :: log_returns(:)
real(dp), intent(in) :: saf
real(dp) :: m, vol
integer :: k
k = count(.not. is_nan(log_returns))
m = sum(log_returns, mask=.not. is_nan(log_returns))/k
m = merge(m, nan(), k > 0)
if (k > 1) then
   vol = sqrt(sum((log_returns - sum(log_returns, mask=.not. is_nan(log_returns))/k)**2, &
      mask=.not. is_nan(log_returns))/(k - 1))
else
   vol = nan()
end if
if (vol > 0.0_dp) then
   sharpe = saf*expm1_(m)/vol
else
   sharpe = nan()
end if
end function compute_sharpe_from_array

real(dp) function compute_sharpe(log_returns, saf, dates) result(sharpe)
! compute_sharpe: the Sharpe ratio over all entries of the panel; saf absent is inferred
! from dates
real(dp), intent(in) :: log_returns(:, :)
real(dp), intent(in), optional :: saf
integer, intent(in), optional :: dates(:)
real(dp) :: s
if (present(saf)) then
   s = saf
else
   if (.not. present(dates)) call qis_error("compute_sharpe: saf or dates required")
   s = sqrt(infer_annualisation_factor(dates))
end if
sharpe = compute_sharpe_from_array(reshape(log_returns, [size(log_returns)]), s)
end function compute_sharpe

elemental real(dp) function expm1_(x)
real(dp), intent(in) :: x
real(dp) :: u
u = exp(x)
if (u == 1.0_dp) then
   expm1_ = x
else if (.not. is_finite(x) .or. u - 1.0_dp == -1.0_dp) then
   expm1_ = u - 1.0_dp
else
   expm1_ = (u - 1.0_dp)*x/log(u)
end if
end function expm1_

real(dp) function scipy_skew(x) result(s)
! scipy.stats.skew(x, bias=True, nan_policy='omit'): m3 / m2^1.5, NaN for a constant sample
real(dp), intent(in) :: x(:)
real(dp), allocatable :: v(:)
real(dp) :: m, m2, m3
v = pack(x, .not. is_nan(x))
if (size(v) == 0) then
   s = nan()
   return
end if
m = sum(v)/size(v)
m2 = sum((v - m)**2)/size(v)
m3 = sum((v - m)**3)/size(v)
if (m2 <= (1.0e-15_dp*m)**2) then  ! np.finfo(float).resolution * mean
   s = nan()
else
   s = m3/m2**1.5_dp
end if
end function scipy_skew

function compute_rolling_skew(prices, roll_freq, roll_periods) result(skw)
! compute_rolling_skew: rolling skewness (default window 120) of log returns
type(tseries), intent(in) :: prices
character(len=*), intent(in), optional :: roll_freq
integer, intent(in), optional :: roll_periods
type(tseries) :: skw
integer :: rp
rp = 120
if (present(roll_periods)) rp = roll_periods
skw = log_returns_at(prices, roll_freq)
call rolling_apply(skw%x, rp, scipy_skew)
end function compute_rolling_skew

function compute_skew(log_returns) result(skw)
! compute_skew: skewness of each column, NaN omitted
real(dp), intent(in) :: log_returns(:, :)
real(dp) :: skw(size(log_returns, 2))
integer :: j
do j = 1, size(log_returns, 2)
   skw(j) = scipy_skew(log_returns(:, j))
end do
end function compute_skew

end module qis_rolling_stats
