! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/linear/ewm_convolution.py: EWM convolution of returns with their own
! lag or with a signal, at a horizon set by an annualisation frequency.
! Data are x(t, n): rows are dates, columns are assets.
module qis_ewm_convolution
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: get_annualization_factor
use qis_ewm, only: compute_ewm, compute_ewm_vol, compute_ewm_cross_xy, MEAN_ADJ_NONE, &
   INIT_ZERO, CROSS_XY_CORR, CROSS_XY_BETA
implicit none
private

! ConvolutionType
integer, parameter, public :: CONV_AUTO_CORR = 1, CONV_SIGNAL_CORR = 2, CONV_SIGNAL_BETA = 3
! SignalAggType
integer, parameter, public :: SIGNAL_AGG_LAST_VALUE = 1, SIGNAL_AGG_MEAN = 2

public :: ewm_xy_convolution, rolling_sum, rolling_mean, shift_rows

contains

function rolling_sum(x, window) result(r)
! pandas DataFrame.rolling(window).sum(): nan unless all window values are finite
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: window
real(dp) :: r(size(x, 1), size(x, 2))
integer :: i, j
r = nan()
do j = 1, size(x, 2)
   do i = window, size(x, 1)
      if (all(is_finite(x(i - window + 1:i, j)))) r(i, j) = sum(x(i - window + 1:i, j))
   end do
end do
end function rolling_sum

function rolling_mean(x, window) result(r)
! pandas DataFrame.rolling(window).mean()
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: window
real(dp) :: r(size(x, 1), size(x, 2))
r = rolling_sum(x, window)/window
end function rolling_mean

function shift_rows(x, k) result(r)
! pandas DataFrame.shift(k) for k >= 0: rows move down by k, the first k rows are nan
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: k
real(dp) :: r(size(x, 1), size(x, 2))
integer :: t
t = size(x, 1)
r = nan()
if (k < t) r(k + 1:t, :) = x(1:t - k, :)
end function shift_rows

function ewm_xy_convolution(returns, freq, signals, convolution_type, signal_agg_type, &
   is_ra_returns, estimates_smoothing_lambda, mean_adj_type, var_init_type) result(corr)
! ewm_xy_convolution: EWM correlation or beta of rolling h-row returns with their own lag
! (CONV_AUTO_CORR, default) or with a signal lagged by h rows (CONV_SIGNAL_CORR/BETA), where
! h = get_annualization_factor(freq) rows. signals must be aligned to returns (same rows).
! estimates_smoothing_lambda absent means None; var_init_type default INIT_ZERO
real(dp), intent(in) :: returns(:, :)
character(len=*), intent(in) :: freq
real(dp), intent(in), optional :: signals(:, :), estimates_smoothing_lambda
integer, intent(in), optional :: convolution_type, signal_agg_type, mean_adj_type, var_init_type
logical, intent(in), optional :: is_ra_returns
real(dp) :: corr(size(returns, 1), size(returns, 2))
real(dp), dimension(size(returns, 1), size(returns, 2)) :: r, vol, rolling_returns, x_data, &
   agg_signal
real(dp) :: signal_span, ewm_lambda
integer :: horizon, ct, sat, mat, vit, cxt
logical :: ra
ct = CONV_AUTO_CORR
if (present(convolution_type)) ct = convolution_type
sat = SIGNAL_AGG_LAST_VALUE
if (present(signal_agg_type)) sat = signal_agg_type
mat = MEAN_ADJ_NONE
if (present(mean_adj_type)) mat = mean_adj_type
vit = INIT_ZERO
if (present(var_init_type)) vit = var_init_type
ra = .false.
if (present(is_ra_returns)) ra = is_ra_returns

signal_span = get_annualization_factor(freq)
horizon = nint(signal_span)
if (horizon < 1 .or. abs(signal_span - horizon) > 1.0e-8_dp + 1.0e-5_dp*horizon) &
   call qis_error("ewm_xy_convolution: freq="//trim(freq)//" does not give a whole number "// &
   "of rows of at least one")
if (horizon > 1) then
   ewm_lambda = 1.0_dp - 2.0_dp/(horizon + 1.0_dp)
else
   ewm_lambda = 0.5_dp/2.5_dp
end if

r = returns
if (ra) then
   vol = shift_rows(compute_ewm_vol(returns, ewm_lambda=0.94_dp, annualize=.false.), 1)
   where (.not. (abs(vol) <= 1.0e-8_dp))
      r = returns/vol
   elsewhere
      r = nan()
   end where
end if

if (horizon > 1) then
   rolling_returns = rolling_sum(r, horizon)
else
   rolling_returns = r
end if

if (present(signals)) then
   if (any(shape(signals) /= shape(returns))) &
      call qis_error("ewm_xy_convolution: signals must be aligned to returns")
   select case (sat)
   case (SIGNAL_AGG_LAST_VALUE)
      agg_signal = signals
   case (SIGNAL_AGG_MEAN)
      agg_signal = rolling_mean(signals, horizon)
   case default
      call qis_error("ewm_xy_convolution: unknown signal_agg_type")
   end select
   agg_signal = shift_rows(agg_signal, horizon)
end if

select case (ct)
case (CONV_AUTO_CORR)
   x_data = shift_rows(rolling_returns, horizon)
   cxt = CROSS_XY_CORR
case (CONV_SIGNAL_CORR, CONV_SIGNAL_BETA)
   if (.not. present(signals)) call qis_error("ewm_xy_convolution: signals are required")
   x_data = agg_signal
   cxt = CROSS_XY_CORR
   if (ct == CONV_SIGNAL_BETA) cxt = CROSS_XY_BETA
case default
   call qis_error("ewm_xy_convolution: convolution_type is not implemented")
end select

corr = compute_ewm_cross_xy(x_data, rolling_returns, ewm_lambda=ewm_lambda, &
   cross_xy_type=cxt, mean_adj_type=mat, var_init_type=vit)
if (present(estimates_smoothing_lambda)) &
   corr = compute_ewm(corr, ewm_lambda=estimates_smoothing_lambda)
end function ewm_xy_convolution

end module qis_ewm_convolution
