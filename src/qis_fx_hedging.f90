! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/fx/fx_hedging.py: the two-leg (local, FX) return decomposition, the principal
! hedge kernel
!     R_hedged = R_local (1 + R_fx) + (1 - h) R_fx - h f / (1 + f)
! with h and f entering lagged one period, the EWMA FX volatility / beta and the mean-variance
! optimal hedge ratio, plus spot alignment and futures / cash FX-adjusted returns.
module qis_fx_hedging
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, neg_inf
use qis_dates, only: date_range, get_annualization_factor
use qis_np_ops, only: ffill, bfill, shift
use qis_timeseries, only: tseries, ts_new
use qis_returns, only: to_returns, returns_to_nav
use qis_ewm, only: compute_ewm_vol, compute_ewm_cross_xy, CROSS_XY_BETA, MEAN_ADJ_EWMA, INIT_X0
use qis_fx_rates_data, only: fx_log1p, fx_expm1, ccy_index, argsort_int, union_dates, &
   reindex_exact, reindex_asof, offset_add
implicit none
private
public :: compute_local_and_fx_return, compute_forward_hedge_cost, hedged_simple_return, &
   compute_performance_of_local_ccy_asset_in_reference_ccy, compute_fx_vol_beta, &
   compute_fx_optimal_hedge, get_aligned_fx_spots, compute_futures_fx_adjusted_returns, &
   compute_cash_fx_adjusted_returns

contains

subroutine compute_local_and_fx_return(asset_dates, asset_price_local_ccy, fx_dates, &
   local_to_reference_fx_rate, dates, local_return, fx_return, freq, is_log_returns)
! compute_local_and_fx_return: outer-join the asset price and the reference-per-local FX rate,
! forward fill, and take returns of both at freq
integer, intent(in) :: asset_dates(:), fx_dates(:)
real(dp), intent(in) :: asset_price_local_ccy(:), local_to_reference_fx_rate(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: local_return(:), fx_return(:)
character(len=*), intent(in), optional :: freq
logical, intent(in), optional :: is_log_returns
integer, allocatable :: u(:)
real(dp), allocatable :: x(:, :)
type(tseries) :: p, r
logical :: lg
lg = .false.
if (present(is_log_returns)) lg = is_log_returns
u = union_dates(asset_dates, fx_dates)
allocate (x(size(u), 2))
x(:, 1) = reindex_exact(asset_dates, asset_price_local_ccy, u)
x(:, 2) = reindex_exact(fx_dates, local_to_reference_fx_rate, u)
p = ts_new(u, ffill(x), ['asset', 'fx   '])
if (present(freq)) then
   r = to_returns(p, is_log_returns=lg, freq=freq)
else
   r = to_returns(p, is_log_returns=lg, freq='ME')
end if
dates = r%dates
local_return = r%x(:, 1)
fx_return = r%x(:, 2)
end subroutine compute_local_and_fx_return

function compute_forward_hedge_cost(forward_premium, is_log_returns) result(cost)
! _compute_forward_hedge_cost: short-forward simple cost f / (1 + f) of the inverse-quote premium
real(dp), intent(in) :: forward_premium(:)
logical, intent(in), optional :: is_log_returns
real(dp) :: cost(size(forward_premium))
if (present(is_log_returns)) then
   if (is_log_returns) then
      cost = -fx_expm1(-forward_premium)
      return
   end if
end if
if (any(forward_premium <= -1.0_dp)) call qis_error('Forward gross factors must be strictly positive')
cost = forward_premium/(1.0_dp + forward_premium)
end function compute_forward_hedge_cost

function hedged_simple_return(local_return, fx_return, opening_hedge, opening_premium, &
   is_log_premium) result(r)
! _hedged_simple_return: principal-hedge kernel on interval-end aligned inputs
real(dp), intent(in) :: local_return(:), fx_return(:), opening_hedge(:), opening_premium(:)
logical, intent(in), optional :: is_log_premium
real(dp) :: r(size(local_return))
real(dp) :: cost(size(local_return))
cost = compute_forward_hedge_cost(opening_premium, is_log_premium)
r = local_return*(1.0_dp + fx_return) + (1.0_dp - opening_hedge)*fx_return - opening_hedge*cost
end function hedged_simple_return

subroutine compute_performance_of_local_ccy_asset_in_reference_ccy(asset_dates, &
   asset_price_local_ccy, fx_dates, local_to_reference_fx_rate, forward_dates, &
   forward_rate_for_local_ccy, dates, hedged_nav, hedged_return, hedge_ratio, hedge_dates, &
   hedge_ratios, freq, is_log_returns)
! compute_performance_of_local_ccy_asset_in_reference_ccy: reference-currency NAV and returns
! at a scalar hedge_ratio or a dated series (hedge_dates, hedge_ratios); hedge and premium
! enter lagged one period and the first return is zero
integer, intent(in) :: asset_dates(:), fx_dates(:), forward_dates(:)
real(dp), intent(in) :: asset_price_local_ccy(:), local_to_reference_fx_rate(:), &
   forward_rate_for_local_ccy(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: hedged_nav(:), hedged_return(:)
real(dp), intent(in), optional :: hedge_ratio
integer, intent(in), optional :: hedge_dates(:)
real(dp), intent(in), optional :: hedge_ratios(:)
character(len=*), intent(in), optional :: freq
logical, intent(in), optional :: is_log_returns
real(dp), allocatable :: lr(:), fr(:), h(:), fwd(:), nav(:, :)
logical :: lg
lg = .false.
if (present(is_log_returns)) lg = is_log_returns
call compute_local_and_fx_return(asset_dates, asset_price_local_ccy, fx_dates, &
   local_to_reference_fx_rate, dates, lr, fr, freq, .false.)
if (present(hedge_dates) .and. present(hedge_ratios)) then
   h = shift(reindex_asof(hedge_dates, ffill(hedge_ratios), dates), 1)
else if (present(hedge_ratio)) then
   h = shift(reindex_asof(asset_dates, spread(hedge_ratio, 1, size(asset_dates)), &
      dates), 1)
else
   call qis_error('hedge_ratio must be a number or a dated series')
end if
fwd = reindex_asof(forward_dates, ffill(forward_rate_for_local_ccy), dates)
if (.not. lg .and. any(fwd <= -1.0_dp)) call qis_error('Forward gross factors must be strictly positive')
hedged_return = hedged_simple_return(lr, fr, h, shift(fwd, 1), is_log_premium=lg)
if (size(hedged_return) > 0) hedged_return(1) = 0.0_dp
if (lg) then
   if (any(hedged_return <= -1.0_dp)) call qis_error('Log returns require strictly positive terminal wealth')
   hedged_return = fx_log1p(hedged_return)
end if
nav = returns_to_nav(reshape(hedged_return, [size(hedged_return), 1]), is_log_returns=lg)
hedged_nav = nav(:, 1)
end subroutine compute_performance_of_local_ccy_asset_in_reference_ccy

subroutine compute_fx_vol_beta(asset_dates, asset_price_local_ccy, fx_dates, &
   local_to_reference_fx_rate, dates, fx_vol, fx_beta, freq, span)
! compute_fx_vol_beta: annualised EWMA FX volatility (seeded at 8% p.a.) and the EWMA beta of
! the local log return on the FX log return
integer, intent(in) :: asset_dates(:), fx_dates(:)
real(dp), intent(in) :: asset_price_local_ccy(:), local_to_reference_fx_rate(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: fx_vol(:), fx_beta(:)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: span
real(dp), allocatable :: lr(:), fr(:)
character(len=:), allocatable :: f
real(dp) :: sp, af
f = 'ME'
if (present(freq)) f = trim(freq)
sp = 36.0_dp
if (present(span)) sp = real(span, dp)
call compute_local_and_fx_return(asset_dates, asset_price_local_ccy, fx_dates, &
   local_to_reference_fx_rate, dates, lr, fr, f, .true.)
af = get_annualization_factor(f)
allocate (fx_beta(size(dates)), fx_vol(size(dates)))
fx_beta = compute_ewm_cross_xy(fr, lr, span=sp, cross_xy_type=CROSS_XY_BETA, &
   mean_adj_type=MEAN_ADJ_EWMA, var_init_type=INIT_X0)
fx_vol = compute_ewm_vol(fr, span=sp, mean_adj_type=MEAN_ADJ_EWMA, init_value=0.08_dp**2/af, &
   annualize=.true., annualization_factor=af)
end subroutine compute_fx_vol_beta

subroutine compute_fx_optimal_hedge(asset_dates, asset_price_local_ccy, fx_dates, &
   local_to_reference_fx_rate, forward_dates, forward_rate_for_local_ccy, dates, &
   optimal_hedge, max_carry, beta_hedged, freq, span, risk_aversion_lambda, min_max_hedge, &
   apply_min_max_hedge)
! compute_fx_optimal_hedge: Optimal = 1 - carry_ratio + beta, Max Carry = 1 - carry_ratio,
! Beta Hedge = 1 + beta, with carry_ratio = (annualised f/(1+f) / var_fx) / (2 lambda);
! clipped to min_max_hedge (default (0, 1)) unless apply_min_max_hedge = .false. (None)
integer, intent(in) :: asset_dates(:), fx_dates(:), forward_dates(:)
real(dp), intent(in) :: asset_price_local_ccy(:), local_to_reference_fx_rate(:), &
   forward_rate_for_local_ccy(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: optimal_hedge(:), max_carry(:), beta_hedged(:)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: span
real(dp), intent(in), optional :: risk_aversion_lambda, min_max_hedge(2)
logical, intent(in), optional :: apply_min_max_hedge
integer, allocatable :: vd(:), u(:)
real(dp), allocatable :: vol(:), beta(:), x(:, :), dt(:), fwd(:), fx_var(:), carry(:)
character(len=:), allocatable :: f
real(dp) :: lam, mm(2)
integer :: i
logical :: clip
f = 'ME'
if (present(freq)) f = trim(freq)
lam = 4.0_dp/3.0_dp
if (present(risk_aversion_lambda)) lam = risk_aversion_lambda
mm = [0.0_dp, 1.0_dp]
if (present(min_max_hedge)) mm = min_max_hedge
clip = .true.
if (present(apply_min_max_hedge)) clip = apply_min_max_hedge
call compute_fx_vol_beta(asset_dates, asset_price_local_ccy, fx_dates, &
   local_to_reference_fx_rate, vd, vol, beta, f, span)
u = union_dates(vd, forward_dates)
allocate (x(size(u), 3))
x(:, 1) = reindex_exact(vd, vol, u)
x(:, 2) = reindex_exact(vd, beta, u)
x(:, 3) = reindex_exact(forward_dates, forward_rate_for_local_ccy, u)
x = ffill(x)
dates = date_range(u(1), u(size(u)), f)
allocate (dt(size(dates)))
fx_var = reindex_exact(u, x(:, 1), dates)**2
beta = reindex_exact(u, x(:, 2), dates)
fwd = reindex_exact(u, x(:, 3), dates)
do i = 1, size(dates)
   dt(i) = real(offset_add(dates(i), f) - dates(i), dp)/365.0_dp
end do
carry = (compute_forward_hedge_cost(fwd)/dt/fx_var)/(2.0_dp*lam)
beta_hedged = 1.0_dp + beta
max_carry = 1.0_dp - carry
optimal_hedge = 1.0_dp - carry + beta
if (clip) then
   optimal_hedge = nan_clip(optimal_hedge)
   max_carry = nan_clip(max_carry)
   beta_hedged = nan_clip(beta_hedged)
end if
contains
pure function nan_clip(a) result(b)
   real(dp), intent(in) :: a(:)
   real(dp) :: b(size(a))
   b = a
   where (.not. is_nan(a)) b = min(max(a, mm(1)), mm(2))
end function nan_clip
end subroutine compute_fx_optimal_hedge

function get_aligned_fx_spots(price_dates, prices, asset_ccys, fx_dates, fx_prices, fx_ccys, &
   quote_currency, bfill_fx) result(spots)
! get_aligned_fx_spots: the as-of spot of each instrument's currency on the price dates (in
! the caller's row order), the quote currency set to one, masked where the price is missing;
! bfill_fx = .true. fills leading gaps from later quotes (look-ahead)
integer, intent(in) :: price_dates(:), fx_dates(:)
real(dp), intent(in) :: prices(:, :), fx_prices(:, :)
character(len=*), intent(in) :: asset_ccys(:), fx_ccys(:)
character(len=*), intent(in), optional :: quote_currency
logical, intent(in), optional :: bfill_fx
real(dp) :: spots(size(prices, 1), size(prices, 2))
integer, allocatable :: fo(:), po(:)
real(dp), allocatable :: fx(:, :), aligned(:, :)
character(len=:), allocatable :: quote
integer :: j, k
quote = 'USD'
if (present(quote_currency)) quote = trim(quote_currency)
fo = argsort_int(fx_dates)
fx = ffill(fx_prices(fo, :))
po = argsort_int(price_dates)
allocate (aligned(size(price_dates), size(fx_ccys)))
do j = 1, size(fx_ccys)
   aligned(:, j) = reindex_asof(fx_dates(fo), fx(:, j), price_dates(po))
end do
if (present(bfill_fx)) then
   if (bfill_fx) aligned = bfill(aligned)
end if
do j = 1, size(asset_ccys)
   k = ccy_index(fx_ccys, asset_ccys(j))
   if (trim(asset_ccys(j)) == quote) then
      spots(po, j) = 1.0_dp
   else if (k == 0) then
      call qis_error('get_aligned_fx_spots: no spot for currency '//trim(asset_ccys(j)))
   else
      spots(po, j) = aligned(:, k)
   end if
   where (is_nan(prices(:, j))) spots(:, j) = nan()
end do
end function get_aligned_fx_spots

function compute_futures_fx_adjusted_returns(prices, fx_spots, periods, is_log_returns) result(r)
! compute_futures_fx_adjusted_returns: r = r_local (1 + r_fx), the FX move applies to the pnl
real(dp), intent(in) :: prices(:, :), fx_spots(:, :)
integer, intent(in), optional :: periods
logical, intent(in), optional :: is_log_returns
real(dp) :: r(size(prices, 1), size(prices, 2))
integer :: p
p = 1
if (present(periods)) p = periods
r = (prices/shift(prices, p) - 1.0_dp)*(1.0_dp + (fx_spots/shift(fx_spots, p) - 1.0_dp))
if (present(is_log_returns)) then
   if (is_log_returns) r = np_log(1.0_dp + r)
end if
end function compute_futures_fx_adjusted_returns

function compute_cash_fx_adjusted_returns(prices, fx_spots, periods, is_log_returns) result(r)
! compute_cash_fx_adjusted_returns: r = r_fx + r_local + r_local r_fx, the notional is exposed
real(dp), intent(in) :: prices(:, :), fx_spots(:, :)
integer, intent(in), optional :: periods
logical, intent(in), optional :: is_log_returns
real(dp) :: r(size(prices, 1), size(prices, 2))
real(dp) :: pr(size(prices, 1), size(prices, 2)), fr(size(prices, 1), size(prices, 2))
integer :: p
logical :: lg
p = 1
if (present(periods)) p = periods
lg = .false.
if (present(is_log_returns)) lg = is_log_returns
pr = prices/shift(prices, p) - 1.0_dp
fr = fx_spots/shift(fx_spots, p) - 1.0_dp
r = np_log(1.0_dp + fr + pr + pr*fr)
if (.not. lg) r = fx_expm1(r)
end function compute_cash_fx_adjusted_returns

elemental real(dp) function np_log(x) result(y)
! numpy.log: -inf at zero, NaN below zero
real(dp), intent(in) :: x
if (is_nan(x)) then
   y = x
else if (x > 0.0_dp) then
   y = log(x)
else if (x == 0.0_dp) then
   y = neg_inf()
else
   y = nan()
end if
end function np_log

end module qis_fx_hedging
