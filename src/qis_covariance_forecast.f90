! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/covariance_forecast.py: out-of-sample portfolio variance
! forecasts from a RiskModel and their comparison by the Q and QLIKE losses of standardised
! realised returns, with a HAC confidence interval of the mean QLIKE difference to a reference.
!
! Portfolios are columns; forecasts of model k are forecast_variances(t, p, k) aligned with the
! realised returns (t, p) (NaN where missing).
module qis_covariance_forecast
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: searchsorted_right
use qis_regression, only: estimate_hac_mean, hac_mean_result
use qis_risk_model, only: risk_model_t, compute_tre_at_date
implicit none
private

type, public :: covariance_forecast_comparison_t
   ! CovarianceForecastComparison; observation arrays are (t, p, m)
   real(dp), allocatable :: standardised_return(:, :, :), q(:, :, :), qlike(:, :, :), &
      delta_qlike(:, :, :)
   logical, allocatable :: available(:, :, :), matched(:, :)
   ! by_portfolio(m, p, 6): n_available, n_matched, bias, mean_q, mean_qlike, delta_qlike
   real(dp), allocatable :: by_portfolio(:, :, :)
   ! by_date(m, t, 4): n_matched, mean_q, mean_qlike, delta_qlike
   real(dp), allocatable :: by_date(:, :, :)
   ! summary(m, 10): n_dates, n_matched, mean_q, mean_qlike, delta_qlike, n_available,
   ! mean_bias, hac_se, ci_lower, ci_upper
   real(dp), allocatable :: summary(:, :)
end type covariance_forecast_comparison_t

public :: forecast_portfolio_variances, compare_covariance_forecasts

contains

function forecast_portfolio_variances(model, weight_dates, weights, realisation_dates, &
   forecast_origins, variance_scale) result(res)
! forecast_portfolio_variances: variance_scale x (ex-ante vol)^2 of each portfolio's weights at
! its formation date, from the model covariance on or before that date; weights(t_w, n, p)
! share weight_dates; res(t, p) is indexed by the realisation dates. A formation date absent
! from weight_dates, before the model, or with non-finite weights gives NaN
type(risk_model_t), intent(in) :: model
integer, intent(in) :: weight_dates(:), realisation_dates(:), forecast_origins(:)
real(dp), intent(in) :: weights(:, :, :)
real(dp), intent(in), optional :: variance_scale
real(dp) :: res(size(realisation_dates), size(weights, 3))
real(dp) :: vs, vol, zero(size(weights, 2))
integer :: i, p, pos, kw
vs = 1.0_dp
if (present(variance_scale)) vs = variance_scale
if (any(forecast_origins >= realisation_dates)) &
   call qis_error('each formation date must precede its realisation date')
if (.not. is_finite(vs) .or. vs <= 0.0_dp) call qis_error('variance_scale must be finite and positive')
if (size(weights, 3) == 0) call qis_error('supply at least one portfolio')
if (size(weights, 2) == 0) call qis_error('weights must specify at least one asset')
zero = 0.0_dp
res = nan()
do p = 1, size(weights, 3)
   do i = 1, size(realisation_dates)
      pos = searchsorted_right(model%dates, forecast_origins(i))
      kw = searchsorted_right(weight_dates, forecast_origins(i))
      if (pos < 1 .or. kw < 1) cycle
      if (weight_dates(kw) /= forecast_origins(i)) cycle
      if (.not. all(is_finite(weights(kw, :, p)))) cycle
      vol = compute_tre_at_date(model, zero, weights(kw, :, p), model%dates(pos))
      res(i, p) = vs*vol**2
   end do
end do
end function forecast_portfolio_variances

function compare_covariance_forecasts(realised_returns, forecast_variances, reference_model, &
   hac_lags, confidence_level) result(c)
! compare_covariance_forecasts: on the observations where every model has a positive finite
! forecast and the return is finite, b = y / sqrt(h), u = b^2, Q = u - log u, QLIKE = log h + u
! and the QLIKE difference to the reference model; aggregated by portfolio, by date and overall
type(covariance_forecast_comparison_t) :: c
real(dp), intent(in) :: realised_returns(:, :), forecast_variances(:, :, :)
integer, intent(in) :: reference_model
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_level
real(dp) :: h, ref, u, ref_u, cl
real(dp), allocatable :: diffs(:)
type(hac_mean_result) :: fit
integer :: t, np, nm, i, p, k, lags, nd
t = size(realised_returns, 1)
np = size(realised_returns, 2)
nm = size(forecast_variances, 3)
lags = 3
if (present(hac_lags)) lags = hac_lags
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
if (t == 0 .or. reference_model < 1 .or. reference_model > nm) &
   call qis_error('supply a nonempty return panel and a forecast for the reference_model')
if (lags < 0 .or. .not. (cl > 0.0_dp .and. cl < 1.0_dp)) &
   call qis_error('require nonnegative integer hac_lags and confidence_level in (0, 1)')
allocate (c%standardised_return(t, np, nm), c%q(t, np, nm), c%qlike(t, np, nm), &
   c%delta_qlike(t, np, nm), c%available(t, np, nm), c%matched(t, np))
c%matched = is_finite(realised_returns)
do k = 1, nm
   c%available(:, :, k) = is_finite(realised_returns) .and. is_finite(forecast_variances(:, :, k))
   where (c%available(:, :, k)) c%available(:, :, k) = forecast_variances(:, :, k) > 0.0_dp
   c%matched = c%matched .and. is_finite(forecast_variances(:, :, k))
   where (c%matched) c%matched = forecast_variances(:, :, k) > 0.0_dp
end do
c%standardised_return = nan()
c%q = nan()
c%qlike = nan()
c%delta_qlike = nan()
do k = 1, nm
   do p = 1, np
      do i = 1, t
         if (.not. c%matched(i, p)) cycle
         h = forecast_variances(i, p, k)
         ref = forecast_variances(i, p, reference_model)
         c%standardised_return(i, p, k) = realised_returns(i, p)/sqrt(h)
         u = c%standardised_return(i, p, k)**2
         ref_u = (realised_returns(i, p)/sqrt(ref))**2
         c%q(i, p, k) = u - log(u)
         c%qlike(i, p, k) = log(h) + u
         c%delta_qlike(i, p, k) = (log(h) - log(ref)) + (u - ref_u)
      end do
   end do
end do
allocate (c%by_portfolio(nm, np, 6), c%by_date(nm, t, 4), c%summary(nm, 10))
do k = 1, nm
   do p = 1, np
      c%by_portfolio(k, p, 1) = count(c%available(:, p, k))
      c%by_portfolio(k, p, 2) = count(c%matched(:, p))
      c%by_portfolio(k, p, 3) = nanstd1(c%standardised_return(:, p, k))
      c%by_portfolio(k, p, 4) = nanmean(c%q(:, p, k))
      c%by_portfolio(k, p, 5) = nanmean(c%qlike(:, p, k))
      c%by_portfolio(k, p, 6) = nanmean(c%delta_qlike(:, p, k))
   end do
   do i = 1, t
      c%by_date(k, i, 1) = count(c%matched(i, :))
      c%by_date(k, i, 2) = nanmean(c%q(i, :, k))
      c%by_date(k, i, 3) = nanmean(c%qlike(i, :, k))
      c%by_date(k, i, 4) = nanmean(c%delta_qlike(i, :, k))
   end do
   c%summary(k, 1) = count(.not. is_nan(c%by_date(k, :, 3)))
   c%summary(k, 2) = sum(c%by_date(k, :, 1))
   c%summary(k, 3) = nanmean(c%by_date(k, :, 2))
   c%summary(k, 4) = nanmean(c%by_date(k, :, 3))
   c%summary(k, 5) = nanmean(c%by_date(k, :, 4))
   c%summary(k, 6) = sum(c%by_portfolio(k, :, 1))
   c%summary(k, 7) = nanmean(c%by_portfolio(k, :, 3))
   c%summary(k, 8:10) = nan()
   diffs = pack(c%by_date(k, :, 4), .not. is_nan(c%by_date(k, :, 4)))
   nd = size(diffs)
   if (nd < 2) cycle
   if (maxval(diffs) == minval(diffs)) then
      c%summary(k, 8:10) = [0.0_dp, diffs(1), diffs(1)]
   else
      fit = estimate_hac_mean(diffs, hac_lags=lags, confidence_level=cl)
      c%summary(k, 8:10) = [fit%hac_se, fit%confidence_interval(1), fit%confidence_interval(2)]
   end if
end do
contains
   real(dp) function nanmean(x)
   real(dp), intent(in) :: x(:)
   integer :: n
   n = count(.not. is_nan(x))
   if (n == 0) then
      nanmean = nan()
   else
      nanmean = sum(x, mask=.not. is_nan(x))/n
   end if
   end function nanmean
   real(dp) function nanstd1(x)
   real(dp), intent(in) :: x(:)
   integer :: n
   real(dp) :: m
   n = count(.not. is_nan(x))
   if (n < 2) then
      nanstd1 = nan()
   else
      m = sum(x, mask=.not. is_nan(x))/n
      nanstd1 = sqrt(sum((x - m)**2, mask=.not. is_nan(x))/(n - 1))
   end if
   end function nanstd1
end function compare_covariance_forecasts

end module qis_covariance_forecast
