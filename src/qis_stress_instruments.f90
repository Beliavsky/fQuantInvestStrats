! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/stress/instruments.py (InstrumentType, ResponseBasis, KinkPolicy,
! Underlying, InstrumentLeg, PayoffContext, HoldingPayoff) and qis/portfolio/stress/_valuation.py
! (validate_shocks, build_context).
!
! Labels are replaced by indices:
!   * factors follow the columns of the RiskModel loadings betas(n_responses, n_factors);
!   * a quote's response_id is a row of betas (0 = None, an explicitly deterministic quote);
!   * currencies are 0 = the portfolio reference currency, j > 0 = the j-th FX quote of the
!     portfolio (fx_rates(j)); currency arrays of a context have column c + 1 for currency c;
!   * a leg's underlying_id is an index into the portfolio underlyings.
! HoldingPayoff (a Python protocol) is the abstract type holding_payoff_t; a composite payoff
! extends it and implements evaluate / response_jacobian (and optionally
! scenario_response_jacobian with has_scenario_jacobian = .true.).
module qis_stress_instruments
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
implicit none
private
public :: INSTRUMENT_DELTA_1, INSTRUMENT_CALL, INSTRUMENT_PUT, INSTRUMENT_FUTURE, &
   RESPONSE_REFERENCE, RESPONSE_LOCAL, KINK_LEFT, KINK_RIGHT, KINK_MIDPOINT, &
   underlying_t, underlying_new, instrument_leg_t, instrument_leg_new, leg_get_payoff, &
   leg_get_quote_delta, payoff_context_t, holding_payoff_t, validate_shocks, build_context

! InstrumentType
integer, parameter :: INSTRUMENT_DELTA_1 = 1, INSTRUMENT_CALL = 2, INSTRUMENT_PUT = 3, &
   INSTRUMENT_FUTURE = 4
! ResponseBasis
integer, parameter :: RESPONSE_REFERENCE = 1, RESPONSE_LOCAL = 2
! KinkPolicy
integer, parameter :: KINK_LEFT = 1, KINK_RIGHT = 2, KINK_MIDPOINT = 3

type :: underlying_t
   ! Underlying: an actual quote with a possibly shared fitted response
   real(dp) :: spot0 = 1.0_dp
   integer :: currency = 0                     ! 0 = reference currency, j = fx_rates(j)
   integer :: response_id = 0                  ! row of the loadings, 0 = None
   integer :: response_basis = RESPONSE_REFERENCE
end type underlying_t

type :: instrument_leg_t
   ! InstrumentLeg: signed primitive valued in its underlying's quote currency
   integer :: instrument_type = INSTRUMENT_DELTA_1
   integer :: underlying_id = 0
   real(dp) :: quantity = 0.0_dp
   real(dp) :: multiplier = 1.0_dp
   real(dp) :: strike = 0.0_dp                 ! NaN (None) for DELTA_1 and FUTURE
end type instrument_leg_t

type :: payoff_context_t
   ! PayoffContext: market view of a scenario batch (s scenarios, q quotes, c = 1 + n_fx
   ! currencies, r responses, k factors)
   real(dp), allocatable :: quotes(:, :)                   ! s x q local scenario quotes
   real(dp), allocatable :: baseline_quotes(:)             ! q
   real(dp), allocatable :: fx_rates(:, :)                 ! s x c reference per local
   real(dp), allocatable :: baseline_fx_rates(:)           ! c
   real(dp), allocatable :: factor_log_shocks(:, :)        ! s x k
   real(dp), allocatable :: quote_response_jacobian(:, :)  ! q x r
   real(dp), allocatable :: fx_response_jacobian(:, :)     ! c x r
   integer, allocatable :: quote_currencies(:)             ! q, 0 = reference currency
   real(dp), allocatable :: response_log_shocks(:, :)      ! s x r
end type payoff_context_t

type, abstract :: holding_payoff_t
   ! HoldingPayoff: public extension for a composite valued in reference currency
   logical :: has_scenario_jacobian = .false.
contains
   procedure(payoff_evaluate), deferred :: evaluate
   procedure(payoff_jacobian), deferred :: response_jacobian
   procedure :: scenario_response_jacobian => default_scenario_response_jacobian
end type holding_payoff_t

abstract interface
   function payoff_evaluate(self, context) result(values)
      ! scenario model payoff values in reference currency (one per scenario)
      import :: dp, holding_payoff_t, payoff_context_t
      class(holding_payoff_t), intent(in) :: self
      type(payoff_context_t), intent(in) :: context
      real(dp), allocatable :: values(:)
   end function payoff_evaluate
   function payoff_jacobian(self, context) result(values)
      ! current dollar sensitivities by shared response
      import :: dp, holding_payoff_t, payoff_context_t
      class(holding_payoff_t), intent(in) :: self
      type(payoff_context_t), intent(in) :: context
      real(dp), allocatable :: values(:)
   end function payoff_jacobian
end interface

contains

function default_scenario_response_jacobian(self, context) result(values)
! optional HoldingPayoff.scenario_response_jacobian; absent by default
class(holding_payoff_t), intent(in) :: self
type(payoff_context_t), intent(in) :: context
real(dp), allocatable :: values(:)
allocate (values(0))
call qis_error('Composite must implement scenario_response_jacobian for stressed local risk; '// &
   'disable ordinary_asset_bands to retain valuation only.')
end function default_scenario_response_jacobian

function underlying_new(spot0, currency, response_id, response_basis) result(u)
! Underlying.__post_init__: positive finite baseline quote and a declared response basis
real(dp), intent(in) :: spot0
integer, intent(in) :: currency, response_id, response_basis
type(underlying_t) :: u
if (currency < 0) call qis_error('quote_id and currency must be nonempty')
if (.not. is_finite(spot0) .or. spot0 <= 0.0_dp) &
   call qis_error('spot0 must be positive for multiplicative quote shocks')
if (response_id < 0) call qis_error('response_id must be nonempty or explicitly None')
if (response_basis /= RESPONSE_REFERENCE .and. response_basis /= RESPONSE_LOCAL) &
   call qis_error('response_basis must be a ResponseBasis')
u%spot0 = spot0
u%currency = currency
u%response_id = response_id
u%response_basis = response_basis
end function underlying_new

function instrument_leg_new(instrument_type, underlying_id, quantity, multiplier, strike) result(leg)
! InstrumentLeg.__post_init__: validate contract terms (strike only for calls and puts)
integer, intent(in) :: instrument_type, underlying_id
real(dp), intent(in) :: quantity
real(dp), intent(in), optional :: multiplier, strike
type(instrument_leg_t) :: leg
logical :: option
if (instrument_type < INSTRUMENT_DELTA_1 .or. instrument_type > INSTRUMENT_FUTURE) &
   call qis_error('instrument_type must be an InstrumentType')
if (underlying_id < 1 .or. .not. is_finite(quantity)) &
   call qis_error('underlying_id and finite signed quantity are required')
leg%instrument_type = instrument_type
leg%underlying_id = underlying_id
leg%quantity = quantity
leg%multiplier = 1.0_dp
if (present(multiplier)) leg%multiplier = multiplier
if (.not. is_finite(leg%multiplier) .or. leg%multiplier <= 0.0_dp) &
   call qis_error('multiplier must be positive and finite')
option = instrument_type == INSTRUMENT_CALL .or. instrument_type == INSTRUMENT_PUT
leg%strike = nan()
if (option) then
   if (.not. present(strike)) call qis_error('options require a nonnegative finite strike')
   if (.not. is_finite(strike) .or. strike < 0.0_dp) call qis_error('options require a nonnegative finite strike')
   leg%strike = strike
else if (present(strike)) then
   if (.not. is_nan(strike)) call qis_error('strike is only valid for calls and puts')
end if
end function instrument_leg_new

function leg_get_payoff(leg, quotes, spot0) result(value)
! InstrumentLeg.get_payoff: signed local-currency model value before currency conversion
type(instrument_leg_t), intent(in) :: leg
real(dp), intent(in) :: quotes(:), spot0
real(dp) :: value(size(quotes))
if (.not. all(is_finite(quotes)) .or. any(quotes <= 0.0_dp)) &
   call qis_error('scenario quotes must be positive and finite')
select case (leg%instrument_type)
case (INSTRUMENT_CALL)
   value = max(quotes - leg%strike, 0.0_dp)
case (INSTRUMENT_PUT)
   value = max(leg%strike - quotes, 0.0_dp)
case (INSTRUMENT_FUTURE)
   value = quotes - spot0
case default
   value = quotes
end select
value = leg%quantity*leg%multiplier*value
end function leg_get_payoff

real(dp) function leg_get_quote_delta(leg, spot0, kink_policy) result(delta)
! InstrumentLeg.get_quote_delta: local derivative by the actual quote; the kink policy applies
! only when spot0 equals the strike exactly
type(instrument_leg_t), intent(in) :: leg
real(dp), intent(in) :: spot0
integer, intent(in) :: kink_policy
real(dp) :: slope, call_slope
if (kink_policy < KINK_LEFT .or. kink_policy > KINK_MIDPOINT) call qis_error('kink_policy must be a KinkPolicy')
slope = 1.0_dp
if (leg%instrument_type == INSTRUMENT_CALL .or. leg%instrument_type == INSTRUMENT_PUT) then
   call_slope = merge(1.0_dp, 0.0_dp, spot0 > leg%strike)
   if (spot0 == leg%strike) then
      select case (kink_policy)
      case (KINK_LEFT)
         call_slope = 0.0_dp
      case (KINK_RIGHT)
         call_slope = 1.0_dp
      case default
         call_slope = 0.5_dp
      end select
   end if
   if (leg%instrument_type == INSTRUMENT_CALL) then
      slope = call_slope
   else
      slope = call_slope - 1.0_dp
   end if
end if
delta = leg%quantity*leg%multiplier*slope
end function leg_get_quote_delta

subroutine validate_shocks(shocks, n_factors)
! validate_shocks: a nonempty, finite scenario-by-factor batch in the model factor order
real(dp), intent(in) :: shocks(:, :)
integer, intent(in) :: n_factors
if (size(shocks, 1) == 0 .or. size(shocks, 2) == 0) call qis_error('factor_log_shocks must be a nonempty DataFrame')
if (size(shocks, 2) /= n_factors) call qis_error('factor_log_shocks must contain exactly the model factors')
if (.not. all(is_finite(shocks))) call qis_error('factor_log_shocks must be finite')
end subroutine validate_shocks

function build_context(underlyings, fx_rates, betas, shocks) result(ctx)
! build_context: actual quotes, currency conversion and shared response mappings of a batch;
! betas(r, k) are the response loadings at the portfolio risk date
type(underlying_t), intent(in) :: underlyings(:), fx_rates(:)
real(dp), intent(in) :: betas(:, :), shocks(:, :)
type(payoff_context_t) :: ctx
integer :: nq, nc, nr, ns, j, c
nq = size(underlyings); nc = size(fx_rates) + 1; nr = size(betas, 1); ns = size(shocks, 1)
call validate_shocks(shocks, size(betas, 2))
allocate (ctx%fx_response_jacobian(nc, nr), ctx%baseline_fx_rates(nc))
ctx%fx_response_jacobian = 0.0_dp
ctx%baseline_fx_rates = 1.0_dp
do c = 1, size(fx_rates)
   ctx%baseline_fx_rates(c + 1) = fx_rates(c)%spot0
   if (fx_rates(c)%response_id > 0) ctx%fx_response_jacobian(c + 1, fx_rates(c)%response_id) = 1.0_dp
end do
allocate (ctx%baseline_quotes(nq), ctx%quote_response_jacobian(nq, nr), ctx%quote_currencies(nq))
ctx%quote_response_jacobian = 0.0_dp
do j = 1, nq
   ctx%baseline_quotes(j) = underlyings(j)%spot0
   ctx%quote_currencies(j) = underlyings(j)%currency
   if (underlyings(j)%response_id > 0) ctx%quote_response_jacobian(j, underlyings(j)%response_id) = 1.0_dp
   if (underlyings(j)%response_basis == RESPONSE_REFERENCE) ctx%quote_response_jacobian(j, :) = &
      ctx%quote_response_jacobian(j, :) - ctx%fx_response_jacobian(underlyings(j)%currency + 1, :)
end do
ctx%factor_log_shocks = shocks
ctx%response_log_shocks = matmul(shocks, transpose(betas))
allocate (ctx%quotes(ns, nq), ctx%fx_rates(ns, nc))
ctx%quotes = exp(matmul(ctx%response_log_shocks, transpose(ctx%quote_response_jacobian)))
do j = 1, nq
   ctx%quotes(:, j) = ctx%quotes(:, j)*ctx%baseline_quotes(j)
end do
ctx%fx_rates = exp(matmul(ctx%response_log_shocks, transpose(ctx%fx_response_jacobian)))
do c = 1, nc
   ctx%fx_rates(:, c) = ctx%fx_rates(:, c)*ctx%baseline_fx_rates(c)
end do
if (.not. all(is_finite(ctx%quotes)) .or. .not. all(is_finite(ctx%fx_rates)) .or. &
    any(ctx%quotes <= 0.0_dp) .or. any(ctx%fx_rates <= 0.0_dp)) &
   call qis_error('scenario produces nonfinite or nonpositive quote/FX levels')
end function build_context

end module qis_stress_instruments
