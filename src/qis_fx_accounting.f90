! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/fx_accounting.py (FxAccountSpec, FxAccountData, backtest_fx_account):
! an explicit self-financed reference-currency cash ledger for signed funded equities with
! local or reference financing, local principal settlements, and cash-settled FX forwards
! (flat simple CIP marks before fixing, reference discounting of the fixed payoff to payment).
!
! The Python Literal policies are integer parameters; the forward schedule DataFrame is the
! derived type fx_forward_schedule_t; textual provenance fields are not reproduced.
module qis_fx_accounting
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: searchsorted_right
use qis_np_ops, only: ffill
use qis_timeseries, only: tseries, ts_new
use qis_returns, only: multiply_df_by_dt
use qis_fx_rates_data, only: ccy_len, fx_rates_data_t, ccy_index, unique_ccys, reindex_exact, &
   reindex_asof
use qis_fx_returns, only: fx_cash_policy_t, CASH_PERIOD_OPENING
implicit none
private
public :: FIN_LOCAL, FIN_REFERENCE, RULE_FIXED, RULE_CURRENT_NAV, CASH_RATE_REFERENCE, &
   CASH_RATE_ZERO, QUOTES_RAISE, QUOTES_CARRY_VALUATION, BASIS_CAPITAL, &
   BASIS_ASSET_CURRENCY_VALUE, id_len, fx_account_spec_t, fx_account_spec, &
   validate_account_spec, fx_forward_schedule_t, fx_account_data_t, backtest_fx_account, &
   fx_discount

! FxAccountSpec literals
integer, parameter :: FIN_LOCAL = 1, FIN_REFERENCE = 2                 ! financing
integer, parameter :: RULE_FIXED = 1, RULE_CURRENT_NAV = 2             ! notional_rule
integer, parameter :: CASH_RATE_REFERENCE = 1, CASH_RATE_ZERO = 2      ! cash_rate_policy
integer, parameter :: QUOTES_RAISE = 1, QUOTES_CARRY_VALUATION = 2     ! missing_quotes
! forward notional_basis
integer, parameter :: BASIS_CAPITAL = 1, BASIS_ASSET_CURRENCY_VALUE = 2
integer, parameter :: id_len = 32

type :: fx_account_spec_t
   ! FxAccountSpec
   character(len=ccy_len) :: reference_ccy = ''
   real(dp) :: initial_capital = 0.0_dp
   integer :: financing = FIN_LOCAL
   integer :: notional_rule = RULE_FIXED
   integer :: cash_rate_policy = CASH_RATE_REFERENCE
   integer :: missing_quotes = QUOTES_RAISE
   type(fx_cash_policy_t) :: cash_policy
end type fx_account_spec_t

type :: fx_forward_schedule_t
   ! forwards DataFrame: one row per contract ID, in the supplied order
   character(len=id_len), allocatable :: ids(:)
   integer, allocatable :: trade_date(:), fixing_date(:), settlement_date(:)
   character(len=ccy_len), allocatable :: currency(:)
   real(dp), allocatable :: notional_weight(:)
   integer, allocatable :: notional_basis(:)
end type fx_forward_schedule_t

type :: fx_account_data_t
   ! FxAccountData: owned account histories and event receipts
   type(fx_account_spec_t) :: spec
   integer, allocatable :: dates(:)
   real(dp), allocatable :: nav(:)
   type(tseries) :: accounts        ! cash, asset_value, local_financing_value, forward_value, nav
   type(tseries) :: pnl             ! asset_price_fx, financing_interest, financing_fx, forward,
                                    ! cash_interest
   type(tseries) :: cash_flows      ! cash_interest, local_settlement, equity_trades,
                                    ! forward_settlement
   type(tseries) :: asset_units, local_balances
   type(tseries) :: contract_values ! reference marks, one column per scheduled contract
   type(tseries) :: diagnostics     ! reconciliation_error, stale_price_marks, stale_fx_marks
   ! executed contract receipts, in execution order
   character(len=id_len), allocatable :: contract_ids(:)
   integer, allocatable :: contract_trade_date(:), contract_fixing_date(:), &
      contract_settlement_date(:)
   character(len=ccy_len), allocatable :: contract_currency(:)
   real(dp), allocatable :: reference_notional(:), local_quantity(:), strike(:), fixed_payoff(:)
   logical, allocatable :: paid(:)
   ! provenance
   character(len=ccy_len), allocatable :: local_ccys(:)
   integer, allocatable :: local_settlement_dates(:), target_dates(:)
   type(fx_forward_schedule_t) :: forward_schedule
end type fx_account_data_t

contains

subroutine validate_account_spec(spec)
! FxAccountSpec.__post_init__
type(fx_account_spec_t), intent(in) :: spec
if (len_trim(spec%reference_ccy) == 0) call qis_error('reference_ccy must be a currency ID')
if (.not. is_finite(spec%initial_capital) .or. spec%initial_capital <= 0.0_dp) &
   call qis_error('Positive initial capital is required, even at zero net exposure')
if (spec%financing /= FIN_LOCAL .and. spec%financing /= FIN_REFERENCE) &
   call qis_error('Unknown financing')
if (spec%notional_rule /= RULE_FIXED .and. spec%notional_rule /= RULE_CURRENT_NAV) &
   call qis_error('Unknown notional_rule')
if (spec%cash_rate_policy /= CASH_RATE_REFERENCE .and. spec%cash_rate_policy /= CASH_RATE_ZERO) &
   call qis_error('Unknown cash_rate_policy')
if (spec%missing_quotes /= QUOTES_RAISE .and. spec%missing_quotes /= QUOTES_CARRY_VALUATION) &
   call qis_error('Unknown missing_quotes')
if (spec%cash_policy%quote_lag /= 1 .or. spec%cash_policy%accrual /= CASH_PERIOD_OPENING) &
   call qis_error('Account cash requires PERIOD_OPENING, opening quotes and ACT/365F')
end subroutine validate_account_spec

function fx_account_spec(reference_ccy, initial_capital, financing, notional_rule, &
   cash_rate_policy, missing_quotes, cash_policy) result(spec)
! FxAccountSpec(...) with validation
character(len=*), intent(in) :: reference_ccy
real(dp), intent(in) :: initial_capital
integer, intent(in) :: financing, notional_rule, cash_rate_policy
integer, intent(in), optional :: missing_quotes
type(fx_cash_policy_t), intent(in), optional :: cash_policy
type(fx_account_spec_t) :: spec
spec%reference_ccy = reference_ccy
spec%initial_capital = initial_capital
spec%financing = financing
spec%notional_rule = notional_rule
spec%cash_rate_policy = cash_rate_policy
if (present(missing_quotes)) spec%missing_quotes = missing_quotes
if (present(cash_policy)) spec%cash_policy = cash_policy
call validate_account_spec(spec)
end function fx_account_spec

real(dp) function fx_discount(rate, date, end) result(df)
! _discount: flat simple ACT/365F discount factor from date to end
real(dp), intent(in) :: rate
integer, intent(in) :: date, end
real(dp) :: gross
gross = 1.0_dp + rate*real(end - date, dp)/365.0_dp
if (.not. is_finite(gross) .or. gross <= 0.0_dp) &
   call qis_error('Cash/forward discount gross must be positive')
df = 1.0_dp/gross
end function fx_discount

subroutine check_dates(dates, name)
! _dates: unique ordered daily dates
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: name
integer :: i
do i = 2, size(dates)
   if (dates(i) <= dates(i - 1)) call qis_error(name//' needs unique ordered timezone-naive daily dates')
end do
end subroutine check_dates

subroutine validate_schedule(fw, dates, currencies, reference)
! _schedule: explicit signed contract schedules, including dates beyond the sample end
type(fx_forward_schedule_t), intent(in) :: fw
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: currencies(:), reference
integer :: i, k, ev(3)
do i = 1, size(fw%ids)
   if (len_trim(fw%ids(i)) == 0) call qis_error('Forward contract IDs must be unique and nonmissing')
   if (count(fw%ids == fw%ids(i)) > 1) call qis_error('Forward contract IDs must be unique and nonmissing')
   ev = [fw%trade_date(i), fw%fixing_date(i), fw%settlement_date(i)]
   do k = 1, 3
      if (ev(k) < dates(1) .or. (ev(k) <= dates(size(dates)) .and. .not. any(dates == ev(k)))) &
         call qis_error('Every in-sample forward event must occur on the valuation grid')
   end do
   if (fw%fixing_date(i) <= fw%trade_date(i) .or. fw%settlement_date(i) < fw%fixing_date(i)) &
      call qis_error('Require trade < fixing <= settlement')
   if (ccy_index(currencies, fw%currency(i)) == 0 .or. trim(fw%currency(i)) == trim(reference) &
      .or. (fw%notional_basis(i) /= BASIS_CAPITAL .and. &
      fw%notional_basis(i) /= BASIS_ASSET_CURRENCY_VALUE) .or. .not. is_finite(fw%notional_weight(i))) &
      call qis_error('Invalid forward currency, notional basis or signed weight')
end do
end subroutine validate_schedule

function backtest_fx_account(local_prices, local_ccys, target_weights, fx_data, spec, &
   local_settlement_dates, spot_is_observed, observed_ccys, forwards) result(acc)
! backtest_fx_account: self-financed ledger. Event order on each date: accrual, marking /
! fixing / payment, local settlement, equity trade, new forward.
!   local_prices: funded local total-return levels on the valuation grid (may have 0 columns)
!   local_ccys: static asset currency map; target_weights: signed notionals / capital base on
!   valuation dates (first row on the opening date); spot_is_observed(t, k): quote availability
!   on the valuation grid for currency observed_ccys(k)
type(tseries), intent(in) :: local_prices, target_weights
character(len=*), intent(in) :: local_ccys(:)
type(fx_rates_data_t), intent(in) :: fx_data
type(fx_account_spec_t), intent(in) :: spec
integer, intent(in) :: local_settlement_dates(:)
logical, intent(in) :: spot_is_observed(:, :)
character(len=*), intent(in) :: observed_ccys(:)
type(fx_forward_schedule_t), intent(in), optional :: forwards
type(fx_account_data_t) :: acc
type(fx_forward_schedule_t) :: fw
character(len=ccy_len), allocatable :: currencies(:)
character(len=ccy_len) :: reference
integer, allocatable :: dates(:), mapped(:), order(:)
real(dp), allocatable :: prices(:, :), spots(:, :), rates(:, :), accruals(:, :), q(:, :)
real(dp), allocatable :: units(:), loans(:), p(:), s(:), asset_spot(:), old_p(:), old_s(:), &
   interest(:), weights(:), desired(:), changes(:), marks(:), quantity(:), strike(:), &
   fixed_payoff(:)
logical, allocatable :: price_missing(:, :), spot_missing(:, :), observed(:, :), affected(:), &
   executed(:), paid(:), selected(:)
real(dp) :: cash, prior_nav, prior_fwd, fwd_value, nav_before, base, asset_value, &
   financing_value, nav, error, scale, amount, fair_forward
real(dp) :: flows(4), pnl(5)
integer :: t, na, nc, ncon, step, i, j, k, kc, kr, kref, nexec, kw

call validate_account_spec(spec)
acc%spec = spec
reference = spec%reference_ccy
dates = local_prices%dates
t = size(dates)
na = size(local_prices%x, 2)
if (t == 0) call qis_error('local_prices must be a nonempty DataFrame')
call check_dates(dates, 'local_prices')
call check_dates(target_weights%dates, 'target_weights')
if (t < 2) call qis_error('Supply at least two valuation dates')
if (size(local_ccys) /= na) call qis_error('local_ccys must be an exact static labelled currency map')
if (any(len_trim(local_ccys) == 0)) call qis_error('local_ccys must be an exact static labelled currency map')
if (size(target_weights%dates) == 0) call qis_error('target_weights must be a nonempty DataFrame')
if (size(target_weights%x, 2) /= na .or. target_weights%dates(1) /= dates(1)) &
   call qis_error('Targets require exact assets, opening date and finite on-grid weights')
do i = 1, size(target_weights%dates)
   if (.not. any(dates == target_weights%dates(i))) &
      call qis_error('Targets require exact assets, opening date and finite on-grid weights')
end do
if (any(.not. is_finite(target_weights%x))) &
   call qis_error('Targets require exact assets, opening date and finite on-grid weights')
call check_dates(local_settlement_dates, 'local_settlement_dates')
do i = 1, size(local_settlement_dates)
   if (.not. any(dates == local_settlement_dates(i))) &
      call qis_error('Local settlements must occur on the valuation grid')
end do
if (spec%financing == FIN_REFERENCE .and. size(local_settlement_dates) > 0) &
   call qis_error('Reference financing has no local principal settlements')
currencies = unique_ccys([character(len=ccy_len) :: reference, local_ccys])
if (present(forwards)) then
   fw = forwards
   currencies = unique_ccys([currencies, fw%currency])
else
   allocate (fw%ids(0), fw%trade_date(0), fw%fixing_date(0), fw%settlement_date(0), &
      fw%currency(0), fw%notional_weight(0), fw%notional_basis(0))
end if
nc = size(currencies)
do k = 1, nc
   if (ccy_index(fx_data%spot_ccys, currencies(k)) == 0 .or. &
      ccy_index(fx_data%rate_ccys, currencies(k)) == 0) call qis_error('Missing spot or rate currency')
end do
call validate_schedule(fw, dates, currencies, reference)
ncon = size(fw%ids)
if (size(spot_is_observed, 1) /= t) &
   call qis_error('Supply exact-grid boolean spot_is_observed for all used currencies')
allocate (observed(t, nc), q(t, nc), rates(t, nc), accruals(t, nc))
do k = 1, nc
   kc = ccy_index(observed_ccys, currencies(k))
   if (kc == 0) call qis_error('Supply exact-grid boolean spot_is_observed for all used currencies')
   observed(:, k) = spot_is_observed(:, kc)
   q(:, k) = reindex_exact(fx_data%dates, fx_data%fx_spots(:, ccy_index(fx_data%spot_ccys, &
      currencies(k))), dates)
   where (.not. observed(:, k)) q(:, k) = nan()
   kr = ccy_index(fx_data%rate_ccys, currencies(k))
   rates(:, k) = reindex_asof(fx_data%dates, fx_data%domestic_rates(:, kr), dates)
   accruals(:, k) = multiply_df_by_dt(fx_data%dates, fx_data%domestic_rates(:, kr), dates, &
      lag=1, is_actual_calendar_dt=.true., annualization_factor=365.0_dp)
end do
if (any(q <= 0.0_dp) .or. any(local_prices%x <= 0.0_dp)) &
   call qis_error('Price and spot marks must be positive when observed')
price_missing = is_nan(local_prices%x)
spot_missing = is_nan(q)
if (spec%missing_quotes == QUOTES_RAISE .and. (any(price_missing) .or. any(spot_missing))) &
   call qis_error('Missing valuation quote')
prices = ffill(local_prices%x)
spots = ffill(q)
if (any(is_nan(prices)) .or. any(is_nan(spots))) &
   call qis_error('Missing opening valuation quote; no future backfill')
kref = ccy_index(currencies, reference)
do k = 1, nc
   if (k /= kref) spots(:, k) = spots(:, k)/spots(:, kref)
end do
spots(:, kref) = spots(:, kref)/spots(:, kref)
if (any(is_nan(rates))) call qis_error('Missing as-of rate quote; no future backfill')
if (any(.not. is_finite(accruals)) .or. any(accruals <= -1.0_dp)) &
   call qis_error('Invalid opening cash accrual')
allocate (mapped(na))
do j = 1, na
   mapped(j) = ccy_index(currencies, local_ccys(j))
end do

! outputs
acc%dates = dates
allocate (acc%nav(t))
acc%accounts = ts_new(dates, zeros(t, 5), [character(len=24) :: 'cash', 'asset_value', &
   'local_financing_value', 'forward_value', 'nav'])
acc%pnl = ts_new(dates, zeros(t, 5), [character(len=24) :: 'asset_price_fx', &
   'financing_interest', 'financing_fx', 'forward', 'cash_interest'])
acc%cash_flows = ts_new(dates, zeros(t, 4), [character(len=24) :: 'cash_interest', &
   'local_settlement', 'equity_trades', 'forward_settlement'])
acc%asset_units = ts_new(dates, zeros(t, na), local_prices%names)
acc%local_balances = ts_new(dates, zeros(t, na), local_prices%names)
acc%contract_values = ts_new(dates, zeros(t, ncon), fw%ids)
acc%diagnostics = ts_new(dates, zeros(t, 3), [character(len=24) :: 'reconciliation_error', &
   'stale_price_marks', 'stale_fx_marks'])

allocate (units(na), loans(na), marks(ncon), quantity(ncon), strike(ncon), fixed_payoff(ncon), &
   executed(ncon), paid(ncon), order(ncon), selected(na))
units = 0.0_dp; loans = 0.0_dp
executed = .false.; paid = .false.
fixed_payoff = nan(); quantity = 0.0_dp; strike = 0.0_dp
nexec = 0
cash = spec%initial_capital
prior_nav = cash
prior_fwd = 0.0_dp
do step = 1, t
   p = prices(step, :)
   s = spots(step, :)
   asset_spot = s(mapped)
   flows = 0.0_dp
   pnl = 0.0_dp
   if (step > 1) then
      old_p = prices(step - 1, :)
      old_s = spots(step - 1, mapped)
      pnl(1) = sum(units*(p*asset_spot - old_p*old_s))
      pnl(3) = sum(loans*(asset_spot - old_s))
      interest = loans*accruals(step, mapped)
      pnl(2) = sum(interest*asset_spot)
      loans = loans + interest
      if (spec%cash_rate_policy == CASH_RATE_REFERENCE) then
         flows(1) = cash*accruals(step, kref)
         cash = cash + flows(1)
         pnl(5) = flows(1)
      end if
   end if
   ! marking, fixing and payment of the executed contracts, in execution order
   marks = 0.0_dp
   do i = 1, nexec
      k = order(i)
      kc = ccy_index(currencies, fw%currency(k))
      if (dates(step) == fw%fixing_date(k)) then
         if (spot_missing(step, kc) .or. spot_missing(step, kref)) &
            call qis_error('Missing FX fixing quote for '//trim(fw%ids(k)))
         fixed_payoff(k) = quantity(k)*(s(kc) - strike(k))
      end if
      if (dates(step) >= fw%settlement_date(k)) then
         if (.not. paid(k)) then
            amount = fixed_payoff(k)
            cash = cash + amount
            flows(4) = flows(4) + amount
            paid(k) = .true.
         end if
      else if (dates(step) >= fw%fixing_date(k)) then
         marks(k) = fixed_payoff(k)*fx_discount(rates(step, kref), dates(step), &
            fw%settlement_date(k))
      else
         fair_forward = s(kc)*fx_discount(rates(step, kc), dates(step), fw%fixing_date(k)) &
            /fx_discount(rates(step, kref), dates(step), fw%fixing_date(k))
         marks(k) = quantity(k)*(fair_forward - strike(k))*fx_discount(rates(step, kref), &
            dates(step), fw%settlement_date(k))
      end if
   end do
   fwd_value = 0.0_dp
   do k = 1, ncon
      fwd_value = fwd_value + marks(k)
   end do
   pnl(4) = fwd_value + flows(4) - prior_fwd
   nav_before = cash + sum(units*p*asset_spot + loans*asset_spot) + fwd_value
   ! local principal settlement
   if (any(local_settlement_dates == dates(step))) then
      affected = (units /= 0.0_dp) .or. (loans /= 0.0_dp)
      if (any(price_missing(step, :) .and. affected) .or. &
         any(spot_missing(step, mapped) .and. affected) .or. spot_missing(step, kref)) &
         call qis_error('Cannot settle local financing using stale price/FX marks')
      flows(2) = sum((units*p + loans)*asset_spot)
      cash = cash + flows(2)
      loans = -units*p
   end if
   ! equity trades
   kw = searchsorted_right(target_weights%dates, dates(step))
   if (kw >= 1) then
      if (target_weights%dates(kw) /= dates(step)) kw = 0
   end if
   if (kw >= 1) then
      weights = target_weights%x(kw, :)
      if (spec%notional_rule == RULE_FIXED) then
         base = spec%initial_capital
      else
         base = nav_before
         if (base <= 0.0_dp) call qis_error('Cannot size an equity reset from nonpositive capital')
      end if
      desired = base*weights/(p*asset_spot)
      changes = desired - units
      affected = changes /= 0.0_dp
      if (any(price_missing(step, :) .and. affected) .or. &
         any(spot_missing(step, mapped) .and. affected) .or. spot_missing(step, kref)) &
         call qis_error('Cannot trade equities using stale price/FX marks')
      if (spec%financing == FIN_LOCAL) then
         loans = loans - changes*p
      else
         flows(3) = -sum(changes*p*asset_spot)
         cash = cash + flows(3)
      end if
      units = desired
   end if
   ! new forwards, in schedule order
   do k = 1, ncon
      if (fw%trade_date(k) /= dates(step)) cycle
      kc = ccy_index(currencies, fw%currency(k))
      if (spot_missing(step, kc) .or. spot_missing(step, kref)) &
         call qis_error('Cannot open a forward using stale FX marks')
      if (fw%notional_basis(k) == BASIS_CAPITAL) then
         if (spec%notional_rule == RULE_FIXED) then
            base = spec%initial_capital
         else
            base = nav_before
            if (base <= 0.0_dp) call qis_error('Cannot size a forward reset from nonpositive capital')
         end if
      else
         selected = mapped == kc
         if (any(price_missing(step, :) .and. selected .and. units /= 0.0_dp)) &
            call qis_error('Cannot size a principal hedge on stale equity marks')
         base = sum(pack(units*p*asset_spot, selected))
      end if
      quantity(k) = fw%notional_weight(k)*base/s(kc)
      strike(k) = s(kc)*fx_discount(rates(step, kc), dates(step), fw%fixing_date(k)) &
         /(fx_discount(rates(step, kref), dates(step), fw%fixing_date(k)))
      fixed_payoff(k) = nan()
      paid(k) = .false.
      executed(k) = .true.
      nexec = nexec + 1
      order(nexec) = k
   end do
   asset_value = sum(units*p*asset_spot)
   financing_value = sum(loans*asset_spot)
   nav = cash + asset_value + financing_value + fwd_value
   error = nav - prior_nav - (pnl(1) + pnl(2) + pnl(3) + pnl(4) + pnl(5))
   scale = max(1.0_dp, abs(nav), abs(cash), abs(asset_value), abs(financing_value))
   if (abs(error) > 1.0e-10_dp*scale .or. abs(nav - nav_before) > 1.0e-10_dp*scale) &
      call qis_error('Self-financing identity failed')
   acc%accounts%x(step, :) = [cash, asset_value, financing_value, fwd_value, nav]
   acc%pnl%x(step, :) = pnl
   acc%cash_flows%x(step, :) = flows
   acc%diagnostics%x(step, :) = [error, real(count(price_missing(step, :)), dp), &
      real(count(spot_missing(step, :)), dp)]
   acc%asset_units%x(step, :) = units
   acc%local_balances%x(step, :) = loans
   acc%contract_values%x(step, :) = marks
   prior_nav = nav
   prior_fwd = fwd_value
end do
acc%nav = acc%accounts%x(:, 5)
! executed receipts
allocate (acc%contract_ids(nexec), acc%contract_trade_date(nexec), &
   acc%contract_fixing_date(nexec), acc%contract_settlement_date(nexec), &
   acc%contract_currency(nexec), acc%reference_notional(nexec), acc%local_quantity(nexec), &
   acc%strike(nexec), acc%fixed_payoff(nexec), acc%paid(nexec))
do i = 1, nexec
   k = order(i)
   acc%contract_ids(i) = fw%ids(k)
   acc%contract_trade_date(i) = fw%trade_date(k)
   acc%contract_fixing_date(i) = fw%fixing_date(k)
   acc%contract_settlement_date(i) = fw%settlement_date(k)
   acc%contract_currency(i) = fw%currency(k)
   acc%reference_notional(i) = quantity(k)*spots(searchsorted_right(dates, fw%trade_date(k)), &
      ccy_index(currencies, fw%currency(k)))
   acc%local_quantity(i) = quantity(k)
   acc%strike(i) = strike(k)
   acc%fixed_payoff(i) = fixed_payoff(k)
   acc%paid(i) = paid(k)
end do
acc%local_ccys = local_ccys
acc%local_settlement_dates = local_settlement_dates
acc%target_dates = target_weights%dates
acc%forward_schedule = fw

contains

pure function zeros(m, nn) result(z)
   integer, intent(in) :: m, nn
   real(dp) :: z(m, nn)
   z = 0.0_dp
end function zeros

end function backtest_fx_account

end module qis_fx_accounting
