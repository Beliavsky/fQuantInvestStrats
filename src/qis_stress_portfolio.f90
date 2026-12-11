! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/stress/portfolio.py: PortfolioHolding (anchored payoff valuation and
! response Jacobian), PortfolioValuationResult and InstrumentPortfolio (validation, batch
! evaluation, single-vector valuation and the holding-by-response Jacobian).
!
! Holdings are kept in input order; their string IDs are replaced by the holding index. Each
! holding may name its accounting-ledger row (position, 0 = none). Factors, responses,
! quotes and currencies follow the index conventions of qis_stress_instruments. Dates are
! integer day numbers of qis_dates. Skipped: names, string metadata and the audit text columns
! (implementation, coverage, boundary policy) of the valuation audit.
module qis_stress_portfolio
use qis_kinds, only: dp, is_finite, qis_error
use qis_stress_instruments, only: INSTRUMENT_DELTA_1, KINK_LEFT, KINK_MIDPOINT, &
   RESPONSE_REFERENCE, underlying_t, instrument_leg_t, payoff_context_t, holding_payoff_t, &
   build_context, leg_get_payoff, leg_get_quote_delta
use qis_stress_testing, only: expm1
use qis_risk_model, only: risk_model_t, risk_model_date_index
use qis_stress_accounting, only: portfolio_accounting_t, reconcile_holdings, accounting_denominator
implicit none
private
public :: portfolio_holding_t, portfolio_holding_new, holding_is_delta_one, &
   holding_model_payoff, holding_get_pnl, holding_get_mtm, holding_response_jacobian, &
   portfolio_valuation_result_t, valuation_portfolio_mtm, valuation_portfolio_pnl, &
   instrument_portfolio_t, instrument_portfolio_new, portfolio_betas, portfolio_build_context, &
   portfolio_baseline_context, portfolio_evaluate, portfolio_get_mtm, portfolio_get_pnl, &
   portfolio_response_jacobian

type :: portfolio_holding_t
   ! PortfolioHolding: original position with an observed reference-currency mark
   real(dp) :: observed_mtm = 0.0_dp
   type(instrument_leg_t), allocatable :: legs(:)
   class(holding_payoff_t), allocatable :: payoff
   integer :: kink_policy = KINK_MIDPOINT
   integer :: position = 0                     ! accounting-ledger row, 0 = none
end type portfolio_holding_t

type :: portfolio_valuation_result_t
   ! PortfolioValuationResult (numeric audit: observed_mtm, model_baseline, basis_offset)
   real(dp), allocatable :: factor_log_shocks(:, :)  ! scenarios x factors
   real(dp), allocatable :: mtm(:, :)                ! scenarios x holdings
   real(dp), allocatable :: pnl(:, :)                ! scenarios x holdings
   real(dp), allocatable :: observed_mtm(:), model_baseline(:), basis_offset(:)
end type portfolio_valuation_result_t

type :: instrument_portfolio_t
   ! InstrumentPortfolio: absolute-position snapshot referencing the canonical RiskModel
   type(portfolio_holding_t), allocatable :: holdings(:)
   type(underlying_t), allocatable :: underlyings(:)
   type(underlying_t), allocatable :: fx_rates(:)
   type(risk_model_t) :: risk_model
   integer :: risk_date = 0, valuation_date = 0, date_index = 0
   real(dp) :: reporting_denominator = 1.0_dp
   logical :: has_accounting = .false.
   type(portfolio_accounting_t) :: accounting
end type instrument_portfolio_t

contains

function portfolio_holding_new(observed_mtm, legs, payoff, kink_policy, position) result(h)
! PortfolioHolding.__post_init__: either nonempty legs or a composite payoff; a funded holding
! has one nonzero DELTA_1 leg with the sign of its mark
real(dp), intent(in) :: observed_mtm
type(instrument_leg_t), intent(in), optional :: legs(:)
class(holding_payoff_t), intent(in), optional :: payoff
integer, intent(in), optional :: kink_policy, position
type(portfolio_holding_t) :: h
integer :: nlegs, i
logical :: funded
if (.not. is_finite(observed_mtm)) call qis_error('holding_id, name and finite observed_mtm are required')
h%observed_mtm = observed_mtm
if (present(kink_policy)) h%kink_policy = kink_policy
if (h%kink_policy < KINK_LEFT .or. h%kink_policy > KINK_MIDPOINT) call qis_error('kink_policy must be a KinkPolicy')
if (present(position)) h%position = position
nlegs = 0
if (present(legs)) nlegs = size(legs)
if ((nlegs > 0) .eqv. present(payoff)) call qis_error('supply either nonempty legs or a composite payoff')
if (present(legs)) then
   h%legs = legs
else
   allocate (h%legs(0))
end if
if (present(payoff)) allocate (h%payoff, source=payoff)
funded = .false.
do i = 1, nlegs
   if (legs(i)%instrument_type == INSTRUMENT_DELTA_1) funded = .true.
end do
if (funded) then
   if (nlegs /= 1) call qis_error('a funded holding requires one nonzero DELTA_1 leg')
   if (legs(1)%quantity == 0.0_dp) call qis_error('a funded holding requires one nonzero DELTA_1 leg')
   if (observed_mtm*legs(1)%quantity < 0.0_dp) &
      call qis_error('funded quantity and observed_mtm must have the same sign')
end if
end function portfolio_holding_new

logical function holding_is_delta_one(h) result(r)
! PortfolioHolding.is_delta_one: a single funded holding
type(portfolio_holding_t), intent(in) :: h
r = .false.
if (allocated(h%legs)) then
   if (size(h%legs) > 0) r = h%legs(1)%instrument_type == INSTRUMENT_DELTA_1
end if
end function holding_is_delta_one

function holding_model_payoff(h, ctx) result(value)
! PortfolioHolding.model_payoff: scenario model values in reference currency, before the mark
! offset of a derivative
type(portfolio_holding_t), intent(in) :: h
type(payoff_context_t), intent(in) :: ctx
real(dp), allocatable :: value(:)
integer :: key, cur, i
if (allocated(h%payoff)) then
   value = h%payoff%evaluate(ctx)
else if (holding_is_delta_one(h)) then
   key = h%legs(1)%underlying_id
   cur = ctx%quote_currencies(key) + 1
   value = h%observed_mtm*(ctx%quotes(:, key)/ctx%baseline_quotes(key))* &
      (ctx%fx_rates(:, cur)/ctx%baseline_fx_rates(cur))
else
   allocate (value(size(ctx%quotes, 1)))
   value = 0.0_dp
   do i = 1, size(h%legs)
      key = h%legs(i)%underlying_id
      value = value + leg_get_payoff(h%legs(i), ctx%quotes(:, key), ctx%baseline_quotes(key))* &
         ctx%fx_rates(:, ctx%quote_currencies(key) + 1)
   end do
end if
if (size(value) /= size(ctx%quotes, 1) .or. .not. all(is_finite(value))) &
   call qis_error('invalid payoff values for holding')
end function holding_model_payoff

function holding_get_pnl(h, ctx, baseline_ctx) result(pnl)
! PortfolioHolding.get_pnl: change in modeled value from the zero-shock anchor (exact
! exponential response for a funded holding)
type(portfolio_holding_t), intent(in) :: h
type(payoff_context_t), intent(in) :: ctx, baseline_ctx
real(dp), allocatable :: pnl(:)
real(dp), allocatable :: direction(:), base(:)
integer :: key
if (holding_is_delta_one(h)) then
   key = h%legs(1)%underlying_id
   direction = ctx%quote_response_jacobian(key, :) + &
      ctx%fx_response_jacobian(ctx%quote_currencies(key) + 1, :)
   pnl = h%observed_mtm*expm1(matmul(ctx%response_log_shocks, direction))
else
   base = holding_model_payoff(h, baseline_ctx)
   pnl = holding_model_payoff(h, ctx) - base(1)
end if
end function holding_get_pnl

function holding_get_mtm(h, ctx, baseline_ctx) result(mtm)
! PortfolioHolding.get_mtm: observed mark plus modeled payoff change
type(portfolio_holding_t), intent(in) :: h
type(payoff_context_t), intent(in) :: ctx, baseline_ctx
real(dp), allocatable :: mtm(:)
mtm = h%observed_mtm + holding_get_pnl(h, ctx, baseline_ctx)
end function holding_get_mtm

function holding_response_jacobian(h, ctx) result(res)
! PortfolioHolding.response_jacobian: local dollar derivative by shared response at the single
! scenario of the context
type(portfolio_holding_t), intent(in) :: h
type(payoff_context_t), intent(in) :: ctx
real(dp), allocatable :: res(:)
real(dp) :: value, spot, local(1), dollar_delta, fx
integer :: key, cur, i, nr
nr = size(ctx%quote_response_jacobian, 2)
if (size(ctx%quotes, 1) /= 1) call qis_error('response Jacobian requires exactly one scenario')
if (allocated(h%payoff)) then
   if (any(ctx%response_log_shocks /= 0.0_dp)) then
      if (.not. h%payoff%has_scenario_jacobian) call qis_error( &
         'Composite must implement scenario_response_jacobian for stressed local risk; '// &
         'disable ordinary_asset_bands to retain valuation only.')
      res = h%payoff%scenario_response_jacobian(ctx)
   else
      res = h%payoff%response_jacobian(ctx)
   end if
else if (holding_is_delta_one(h)) then
   key = h%legs(1)%underlying_id
   cur = ctx%quote_currencies(key) + 1
   value = h%observed_mtm*(ctx%quotes(1, key)/ctx%baseline_quotes(key))* &
      (ctx%fx_rates(1, cur)/ctx%baseline_fx_rates(cur))
   res = value*(ctx%quote_response_jacobian(key, :) + ctx%fx_response_jacobian(cur, :))
else
   allocate (res(nr))
   res = 0.0_dp
   do i = 1, size(h%legs)
      key = h%legs(i)%underlying_id
      cur = ctx%quote_currencies(key) + 1
      spot = ctx%quotes(1, key)
      fx = ctx%fx_rates(1, cur)
      local = leg_get_payoff(h%legs(i), [spot], ctx%baseline_quotes(key))
      dollar_delta = leg_get_quote_delta(h%legs(i), spot, h%kink_policy)*spot
      res = res + fx*(dollar_delta*ctx%quote_response_jacobian(key, :) + &
         local(1)*ctx%fx_response_jacobian(cur, :))
   end do
end if
if (size(res) /= nr .or. .not. all(is_finite(res))) call qis_error('invalid response Jacobian for holding')
end function holding_response_jacobian

function valuation_portfolio_mtm(v) result(r)
! PortfolioValuationResult.portfolio_mtm: total stressed value per scenario
type(portfolio_valuation_result_t), intent(in) :: v
real(dp) :: r(size(v%mtm, 1))
r = sum(v%mtm, dim=2)
end function valuation_portfolio_mtm

function valuation_portfolio_pnl(v) result(r)
! PortfolioValuationResult.portfolio_pnl: total P&L per scenario
type(portfolio_valuation_result_t), intent(in) :: v
real(dp) :: r(size(v%pnl, 1))
r = sum(v%pnl, dim=2)
end function valuation_portfolio_pnl

function instrument_portfolio_new(holdings, underlyings, risk_model, risk_date, valuation_date, &
   reporting_denominator, fx_rates, accounting) result(p)
! InstrumentPortfolio.__post_init__: validate dates, currencies, responses and the factor block
type(portfolio_holding_t), intent(in) :: holdings(:)
type(underlying_t), intent(in) :: underlyings(:)
type(risk_model_t), intent(in) :: risk_model
integer, intent(in) :: risk_date, valuation_date
real(dp), intent(in) :: reporting_denominator
type(underlying_t), intent(in), optional :: fx_rates(:)
type(portfolio_accounting_t), intent(in), optional :: accounting
type(instrument_portfolio_t) :: p
integer :: h, j, i, nr, nfx
if (size(holdings) == 0) call qis_error('holdings must be nonempty with unique holding_id values')
if (risk_date > valuation_date .or. .not. any(risk_model%dates == risk_date)) &
   call qis_error('risk_date must be exact and no later than valuation_date')
if (.not. is_finite(reporting_denominator) .or. reporting_denominator <= 0.0_dp) &
   call qis_error('positive reporting_denominator and currency/denominator labels required')
if (.not. risk_model%has_factor_block) &
   call qis_error('factor stress requires the complete RiskModel factor/residual block')
p%date_index = risk_model_date_index(risk_model, risk_date)
nr = size(risk_model%factor_loadings, 1)
if (nr == 0 .or. size(risk_model%factor_loadings, 2) == 0) &
   call qis_error('factor stress requires nonempty responses and factors')
if (present(accounting)) then
   call reconcile_holdings(accounting, [(holdings(h)%position, h=1, size(holdings))], &
      [(holdings(h)%observed_mtm, h=1, size(holdings))])
   if (abs(reporting_denominator - accounting_denominator(accounting)) > accounting%tolerance) &
      call qis_error('reporting denominator differs from the declared accounting basis')
   p%accounting = accounting
   p%has_accounting = .true.
end if
if (any(risk_model%residual_vars(:, p%date_index) < 0.0_dp)) call qis_error('residual variances must be nonnegative')
if (size(underlyings) == 0) call qis_error('underlyings must be nonempty')
nfx = 0
if (present(fx_rates)) then
   nfx = size(fx_rates)
   do j = 1, nfx
      if (fx_rates(j)%currency /= 0 .or. fx_rates(j)%response_basis /= RESPONSE_REFERENCE) &
         call qis_error('FX quotes must be reference currency per local currency')
   end do
   p%fx_rates = fx_rates
else
   allocate (p%fx_rates(0))
end if
do j = 1, size(underlyings)
   if (underlyings(j)%currency < 0 .or. underlyings(j)%currency > nfx) &
      call qis_error('missing reference-per-local FX quote')
   if (underlyings(j)%response_id > nr) call qis_error('missing fitted response')
end do
do j = 1, nfx
   if (p%fx_rates(j)%response_id > nr) call qis_error('missing fitted response')
end do
do h = 1, size(holdings)
   do i = 1, size(holdings(h)%legs)
      if (holdings(h)%legs(i)%underlying_id < 1 .or. holdings(h)%legs(i)%underlying_id > size(underlyings)) &
         call qis_error('unknown actual quote')
   end do
end do
p%holdings = holdings
p%underlyings = underlyings
p%risk_model = risk_model
p%risk_date = risk_date
p%valuation_date = valuation_date
p%reporting_denominator = reporting_denominator
end function instrument_portfolio_new

function portfolio_betas(p) result(b)
! risk_model.factor_loadings[risk_date]: responses x factors
type(instrument_portfolio_t), intent(in) :: p
real(dp), allocatable :: b(:, :)
b = p%risk_model%factor_loadings(:, :, p%date_index)
end function portfolio_betas

function portfolio_build_context(p, shocks) result(ctx)
! build_context(portfolio, shocks)
type(instrument_portfolio_t), intent(in) :: p
real(dp), intent(in) :: shocks(:, :)
type(payoff_context_t) :: ctx
ctx = build_context(p%underlyings, p%fx_rates, p%risk_model%factor_loadings(:, :, p%date_index), shocks)
end function portfolio_build_context

function portfolio_baseline_context(p) result(ctx)
! InstrumentPortfolio._baseline_context: single zero-shock view
type(instrument_portfolio_t), intent(in) :: p
type(payoff_context_t) :: ctx
real(dp), allocatable :: zero(:, :)
allocate (zero(1, size(p%risk_model%factor_loadings, 2)))
zero = 0.0_dp
ctx = portfolio_build_context(p, zero)
end function portfolio_baseline_context

function portfolio_evaluate(p, factor_log_shocks) result(v)
! InstrumentPortfolio.evaluate: holding and aggregate values / P&L of a batch plus the audit
type(instrument_portfolio_t), intent(in) :: p
real(dp), intent(in) :: factor_log_shocks(:, :)
type(portfolio_valuation_result_t) :: v
type(payoff_context_t) :: ctx, base
real(dp), allocatable :: b(:)
integer :: h, nh, ns
ctx = portfolio_build_context(p, factor_log_shocks)
base = portfolio_baseline_context(p)
nh = size(p%holdings); ns = size(factor_log_shocks, 1)
allocate (v%pnl(ns, nh), v%mtm(ns, nh), v%observed_mtm(nh), v%model_baseline(nh))
do h = 1, nh
   b = holding_model_payoff(p%holdings(h), base)
   v%model_baseline(h) = b(1)
   v%observed_mtm(h) = p%holdings(h)%observed_mtm
   v%pnl(:, h) = holding_get_pnl(p%holdings(h), ctx, base)
   v%mtm(:, h) = v%pnl(:, h) + v%observed_mtm(h)
end do
v%basis_offset = v%observed_mtm - v%model_baseline
if (.not. all(is_finite(v%mtm))) call qis_error('nonfinite portfolio values')
v%factor_log_shocks = ctx%factor_log_shocks
end function portfolio_evaluate

function portfolio_get_mtm(p, delta_f) result(r)
! InstrumentPortfolio.get_mtm: holding values for one factor vector
type(instrument_portfolio_t), intent(in) :: p
real(dp), intent(in) :: delta_f(:)
real(dp), allocatable :: r(:)
type(portfolio_valuation_result_t) :: v
v = portfolio_evaluate(p, reshape(delta_f, [1, size(delta_f)]))
r = v%mtm(1, :)
end function portfolio_get_mtm

function portfolio_get_pnl(p, delta_f) result(r)
! InstrumentPortfolio.get_pnl: holding P&L for one factor vector
type(instrument_portfolio_t), intent(in) :: p
real(dp), intent(in) :: delta_f(:)
real(dp), allocatable :: r(:)
type(portfolio_valuation_result_t) :: v
v = portfolio_evaluate(p, reshape(delta_f, [1, size(delta_f)]))
r = v%pnl(1, :)
end function portfolio_get_pnl

function portfolio_response_jacobian(p, delta_f) result(jac)
! InstrumentPortfolio.response_jacobian: holdings x responses local dollar sensitivities at the
! baseline (delta_f absent) or at the supplied factor log-shock vector
type(instrument_portfolio_t), intent(in) :: p
real(dp), intent(in), optional :: delta_f(:)
real(dp), allocatable :: jac(:, :)
type(payoff_context_t) :: ctx
integer :: h
if (present(delta_f)) then
   ctx = portfolio_build_context(p, reshape(delta_f, [1, size(delta_f)]))
else
   ctx = portfolio_baseline_context(p)
end if
allocate (jac(size(p%holdings), size(ctx%quote_response_jacobian, 2)))
do h = 1, size(p%holdings)
   jac(h, :) = holding_response_jacobian(p%holdings(h), ctx)
end do
end function portfolio_response_jacobian

end module qis_stress_portfolio
