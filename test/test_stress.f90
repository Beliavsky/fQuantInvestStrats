! Tests of the instrument-aware stress translation (qis/portfolio/stress) against references
! written by python/ref_stress.py to data/ref/stress_ref.txt.
module test_stress_basket
! composite payoff of the reference script: the sum of the local quotes (HoldingPayoff protocol)
use qis_kinds, only: dp
use qis_stress_instruments, only: holding_payoff_t, payoff_context_t
implicit none
private
public :: basket_t

type, extends(holding_payoff_t) :: basket_t
contains
   procedure :: evaluate => basket_evaluate
   procedure :: response_jacobian => basket_jacobian
   procedure :: scenario_response_jacobian => basket_scenario_jacobian
end type basket_t

contains

function basket_evaluate(self, context) result(values)
class(basket_t), intent(in) :: self
type(payoff_context_t), intent(in) :: context
real(dp), allocatable :: values(:)
values = sum(context%quotes, dim=2)
end function basket_evaluate

function basket_jacobian(self, context) result(values)
class(basket_t), intent(in) :: self
type(payoff_context_t), intent(in) :: context
real(dp), allocatable :: values(:)
values = matmul(context%baseline_quotes, context%quote_response_jacobian)
end function basket_jacobian

function basket_scenario_jacobian(self, context) result(values)
class(basket_t), intent(in) :: self
type(payoff_context_t), intent(in) :: context
real(dp), allocatable :: values(:)
values = matmul(context%quotes(1, :), context%quote_response_jacobian)
end function basket_scenario_jacobian

end module test_stress_basket

program test_stress
use qis_kinds, only: dp, nan, pos_inf
use qis_dates, only: ymd_to_date
use test_utils, only: check_close_arr, check_true, report
use test_stress_basket, only: basket_t
use qis_risk_model, only: risk_model_t, risk_model_new, factor_group_spec_t, factor_group_spec_new
use qis_stress_instruments
use qis_stress_accounting
use qis_stress_portfolio
use qis_stress_scenarios
use qis_stress_analytics
implicit none

type :: ref_entry
   character(len=64) :: key = ''
   real(dp), allocatable :: v(:)
end type ref_entry
type(ref_entry), allocatable :: refs(:)

integer, parameter :: nf = 4, nr = 3, nh = 9
integer :: date, i, j, g, s, k
real(dp) :: betas(nr, nf), cov(nf, nf), resid(nr), acov(nr, nr), spots(3)
type(risk_model_t) :: rm
type(factor_group_spec_t) :: groups(1)
type(underlying_t) :: und(4), fx(1)
type(portfolio_holding_t) :: holdings(nh)
type(basket_t) :: basket
type(portfolio_accounting_t) :: acc
type(instrument_portfolio_t) :: pa, pb
type(instrument_leg_t) :: legs(4)
type(payoff_context_t) :: ctx
type(portfolio_valuation_result_t) :: val
type(stress_scenarios_t) :: scen, scen_log, grids(3)
type(historical_selection_t) :: sel, sel_d
type(stress_test_config_t) :: cfg
type(portfolio_stress_result_t) :: ra, rb
type(cluster_contributions_t) :: cl
type(beta_interval_table_t) :: bt
real(dp), allocatable :: hist(:, :), alloc(:, :), tables(:, :, :), win(:, :), x(:), x2(:), &
   deltas(:), fb(:)
integer, allocatable :: hist_dates(:), cols(:), rows(:), months(:)
logical :: native
character(len=8) :: kl(4) = ['-10%    ', '+10%    ', '-1sigma ', '+1sigma ']

call load_refs('data/ref/stress_ref.txt')

! ------------------------------------------------------------ market (conftest)
date = ymd_to_date(2026, 8, 31)
betas = reshape([1.0_dp, 0.0_dp, 2.0_dp, 0.4_dp, 1.0_dp, 0.0_dp, 0.2_dp, 0.0_dp, 1.0_dp, &
   0.0_dp, 0.0_dp, 1.0_dp], [nr, nf])
cov = reshape([0.04_dp, 0.003_dp, 0.006_dp, 0.002_dp, 0.003_dp, 0.01_dp, 0.0_dp, 0.0_dp, &
   0.006_dp, 0.0_dp, 0.01_dp, 0.004_dp, 0.002_dp, 0.0_dp, 0.004_dp, 0.01_dp], [nf, nf])
resid = [0.01_dp, 0.0_dp, 0.0225_dp]
acov = matmul(betas, matmul(cov, transpose(betas)))
do i = 1, nr
   acov(i, i) = acov(i, i) + resid(i)
end do
groups(1) = factor_group_spec_new('credit_family', [3, 4], [0.6_dp, 0.4_dp])
rm = risk_model_new([date], reshape(acov, [nr, nr, 1]), reshape(betas, [nr, nf, 1]), &
   reshape(cov, [nf, nf, 1]), reshape(resid, [nr, 1]), groups)

und(1) = underlying_new(100.0_dp, 1, 1, RESPONSE_REFERENCE)   ! actual (EUR, stock)
und(2) = underlying_new(80.0_dp, 0, 3, RESPONSE_REFERENCE)    ! proxy_quote (USD, proxy)
und(3) = underlying_new(1.0_dp, 0, 0, RESPONSE_LOCAL)         ! cash_quote (deterministic)
und(4) = underlying_new(50.0_dp, 1, 1, RESPONSE_LOCAL)        ! local_quote (EUR, stock)
fx(1) = underlying_new(1.2_dp, 0, 2, RESPONSE_REFERENCE)      ! EURUSD (eur)

holdings(1) = portfolio_holding_new(120.0_dp, [instrument_leg_new(INSTRUMENT_DELTA_1, 1, 1.0_dp)], position=1)
holdings(2) = portfolio_holding_new(100.0_dp, [instrument_leg_new(INSTRUMENT_DELTA_1, 2, 1.0_dp)], position=2)
holdings(3) = portfolio_holding_new(15.0_dp, [instrument_leg_new(INSTRUMENT_CALL, 1, 2.0_dp, strike=100.0_dp)], &
   position=3)
holdings(4) = portfolio_holding_new(-40.0_dp, [instrument_leg_new(INSTRUMENT_PUT, 2, -3.0_dp, 2.0_dp, 90.0_dp)], &
   kink_policy=KINK_LEFT, position=4)
holdings(5) = portfolio_holding_new(0.0_dp, [instrument_leg_new(INSTRUMENT_FUTURE, 1, -2.0_dp, 5.0_dp)], position=5)
holdings(6) = portfolio_holding_new(8.0_dp, [instrument_leg_new(INSTRUMENT_CALL, 1, 1.0_dp, strike=95.0_dp), &
   instrument_leg_new(INSTRUMENT_CALL, 1, -1.0_dp, strike=110.0_dp)], kink_policy=KINK_RIGHT, position=6)
holdings(7) = portfolio_holding_new(10.0_dp, [instrument_leg_new(INSTRUMENT_DELTA_1, 3, 10.0_dp)], position=7)
holdings(8) = portfolio_holding_new(30.0_dp, [instrument_leg_new(INSTRUMENT_DELTA_1, 4, 1.0_dp)], position=8)
basket%has_scenario_jacobian = .true.
holdings(9) = portfolio_holding_new(3.0_dp, payoff=basket, position=9)

! ------------------------------------------------------------ accounting
! currencies: CHF = 1, EUR = 2, GBP = 3, USD = 4 (sorted names)
acc = portfolio_accounting_new([120.0_dp, 100.0_dp, 15.0_dp, -40.0_dp, 0.0_dp, 8.0_dp, 10.0_dp, &
   30.0_dp, 3.0_dp, -50.0_dp, 25.0_dp], [ROLE_ASSET, ROLE_ASSET, ROLE_DERIVATIVE, ROLE_DERIVATIVE, &
   ROLE_DERIVATIVE, ROLE_DERIVATIVE, ROLE_CASH, ROLE_ASSET, ROLE_OTHER, ROLE_FINANCING, ROLE_ASSET], &
   221.0_dp, BASIS_GROSS_ASSETS, asset_class=[CLASS_EQUITY, CLASS_ALTERNATIVES, CLASS_EQUITY, &
   CLASS_EQUITY, CLASS_EQUITY, CLASS_EQUITY, CLASS_LIQUIDITY, CLASS_EQUITY, CLASS_ALTERNATIVES, &
   CLASS_LIQUIDITY, CLASS_FIXED_INCOME], currency=[2, 4, 2, 4, 2, 2, 4, 2, 4, 1, 3])
call chk('acc_summary', accounting_summary(acc))
call gross_asset_allocation(acc, alloc, cols)
call chk('acc_gross', [alloc])
call check_true('acc_gross columns', all(cols == [2, 3, 4]))
call allocation_with_borrowing(acc, alloc, cols)
call chk('acc_borrow', [alloc])
call check_true('acc_borrow columns', all(cols == [2, 3, 4, 1]))

pa = instrument_portfolio_new(holdings, und, rm, date, date, accounting_denominator(acc), fx, acc)

! ------------------------------------------------------------ primitives
spots = [90.0_dp, 100.0_dp, 120.0_dp]
legs(1) = instrument_leg_new(INSTRUMENT_CALL, 1, 2.0_dp, 3.0_dp, 100.0_dp)
legs(2) = instrument_leg_new(INSTRUMENT_PUT, 1, -1.5_dp, 1.0_dp, 100.0_dp)
legs(3) = instrument_leg_new(INSTRUMENT_FUTURE, 1, 2.0_dp, 5.0_dp)
legs(4) = instrument_leg_new(INSTRUMENT_DELTA_1, 1, 3.0_dp)
do i = 1, 4
   call chk('leg'//achar(48 + i)//'_payoff', leg_get_payoff(legs(i), spots, 95.0_dp))
   allocate (deltas(0))
   do j = 1, 3
      do k = KINK_LEFT, KINK_MIDPOINT
         deltas = [deltas, leg_get_quote_delta(legs(i), spots(j), k)]
      end do
   end do
   call chk('leg'//achar(48 + i)//'_delta', deltas)
   deallocate (deltas)
end do

x = [0.12_dp, -0.08_dp, 0.03_dp, -0.02_dp]
x2 = [-0.25_dp, 0.1_dp, -0.05_dp, 0.04_dp]
ctx = portfolio_build_context(pa, transpose(reshape([x, x2], [nf, 2])))
call chk('ctx_quotes', [ctx%quotes])
call chk('ctx_fx', [ctx%fx_rates])
call chk('ctx_qmap', [ctx%quote_response_jacobian])
call chk('ctx_fxmap', [ctx%fx_response_jacobian])
call chk('ctx_resp', [ctx%response_log_shocks])
val = portfolio_evaluate(pa, transpose(reshape([x, x2], [nf, 2])))
call chk('val_mtm', [val%mtm])
call chk('val_pnl', [val%pnl])
call chk('val_audit', [val%observed_mtm, val%model_baseline, val%basis_offset])
call chk('val_port_mtm', valuation_portfolio_mtm(val))
call chk('get_mtm_x', portfolio_get_mtm(pa, x))
call chk('get_pnl_x2', portfolio_get_pnl(pa, x2))
call chk('jac0', [portfolio_response_jacobian(pa)])
call chk('jac_x', [portfolio_response_jacobian(pa, x)])
call chk('jac_x2', [portfolio_response_jacobian(pa, x2)])

! ------------------------------------------------------------ scenarios
scen = stress_scenarios_new(reshape([-0.2_dp, nan(), -0.1_dp, 0.1_dp, nan(), nan(), 0.05_dp, -0.05_dp, &
   nan(), -0.1_dp, -0.05_dp, 0.08_dp], [4, 3]), [1, 2, -1], MODE_CONDITIONAL, CONVENTION_SIMPLE, &
   scenario_modes=[0, 0, MODE_INDEPENDENT, 0])
call chk('scen_expanded', [expanded_anchors(scen, rm, date)])
call chk('scen_requested', [resolve_scenarios(scen, rm, date)])
call chk('scen_independent', [resolve_scenarios(scen, rm, date, MODE_INDEPENDENT)])
scen_log = stress_scenarios_new(reshape([-0.1_dp, 0.2_dp, nan(), nan()], [2, 2]), [-1, 4], &
   MODE_CONDITIONAL, CONVENTION_LOG)
call chk('scen_log', [resolve_scenarios(scen_log, rm, date)])

grids(1) = stress_scenarios_new(reshape([-0.3_dp, -0.15_dp, 0.0_dp, 0.15_dp, 0.3_dp], [5, 1]), [1], &
   MODE_CONDITIONAL, CONVENTION_SIMPLE, axis=[-0.3_dp, -0.15_dp, 0.0_dp, 0.15_dp, 0.3_dp])
grids(2) = stress_scenarios_new(reshape([-0.1_dp, 0.0_dp, 0.1_dp], [3, 1]), [-1], &
   MODE_CONDITIONAL, CONVENTION_SIMPLE, axis=[-0.1_dp, 0.0_dp, 0.1_dp])
grids(3) = stress_scenarios_new(reshape([-0.1_dp, 0.1_dp], [2, 1]), [2], MODE_INDEPENDENT, &
   CONVENTION_LOG, axis=[-0.1_dp, 0.1_dp])

! ------------------------------------------------------------ history
hist_dates = nint(ref('hist_dates'))
hist = reshape(ref('hist_values'), [size(hist_dates), nf])
sel = historical_selection_new(1, ymd_to_date(2006, 1, 1), count=3)
rows = historical_select(sel, hist_dates, hist, date)
call chk('sel_rows', real(rows, dp))
sel_d = historical_selection_new(3, ymd_to_date(2010, 3, 15), count=4, end_date=ymd_to_date(2025, 5, 20), &
   ascending=.false.)
call historical_window(sel_d, hist_dates, hist, date, months, win)
call chk('seld_months', real(months, dp))
call chk('seld_rows', real(historical_select(sel_d, hist_dates, hist, date), dp))

! ------------------------------------------------------------ run A
cfg = stress_test_config_new(confidence=0.9_dp, historical_selection=sel)
ra = run_portfolio_stress_test(pa, scen, hist_dates, hist, grids, cfg)
call dump_result('a', ra, 3)
call chk('a_acc', ra%accounting_summary)
call chk('a_covered', merge(1.0_dp, 0.0_dp, ra%valuation_covered))
call chk('a_eqstress', [equity_after_stress(acc, ra%requested%summary(:, 2), ra%reporting_denominator)])
call check_true('a grid status', ra%grids(1)%band_status == BAND_COMPUTED .and. &
   ra%grids(2)%band_status == BAND_COMPUTED .and. ra%grids(3)%band_status == BAND_UNAVAILABLE)

! ------------------------------------------------------------ run B
holdings%position = 0
pb = instrument_portfolio_new(holdings, und, rm, date, date, 1000.0_dp, fx)
cfg = stress_test_config_new(historical_count=4, horizon_years=0.25_dp, include_conditional_comparison=.false.)
rb = run_portfolio_stress_test(pb, scen, hist_dates, hist, grids(1:1), cfg)
call dump_result('b', rb, 1)
call check_true('b no conditional', .not. rb%has_conditional .and. .not. rb%has_accounting)

! ------------------------------------------------------------ clusters
cl = compute_cluster_contributions(ra, [1, 1, 2], max_groups=3)
call dump_clusters('cl1', cl)
cl = compute_cluster_contributions(rb, [1, 0, 0], max_groups=8)
call dump_clusters('cl2', cl)

! ------------------------------------------------------------ native conditional shock tables
call conditional_shock_tables(cov, tables, native, [FACTOR_RETURN_LOG, FACTOR_RETURN_DIFFERENCE, &
   FACTOR_RETURN_LOG, FACTOR_RETURN_LOG])
call check_true('native tables', native .and. size(tables, 3) == 2)
call chk('native_m', [tables(:, :, 1)])
call chk('native_p', [tables(:, :, 2)])

! ------------------------------------------------------------ beta intervals
fb = ra%factor_betas
bt = portfolio_beta_interval_table(ra, [fb(1) + 0.01_dp, nan(), fb(3) - 0.02_dp, fb(4)], &
   [fb(1) - 0.1_dp, nan(), fb(3) - 0.2_dp, -pos_inf()], [fb(1) + 0.1_dp, nan(), fb(3) + 0.1_dp, &
   fb(4) + 0.3_dp], 0.9_dp, INTERVAL_BENCHMARK)
call chk('int_b', [bt%production_beta, bt%estimate, bt%lower, bt%upper, bt%dollar])
call chk('int_b_status', real(bt%status, dp))
bt = portfolio_beta_interval_table(ra, [fb(1), fb(2), nan(), fb(4)], [fb(1) - 0.1_dp, fb(2) + 0.01_dp, &
   nan(), fb(4) - 0.05_dp], [fb(1) + 0.2_dp, fb(2) + 0.05_dp, nan(), pos_inf()], 0.8_dp, &
   INTERVAL_PRODUCTION, status=[0, 4, 0, 0])
call chk('int_p', [bt%production_beta, bt%estimate, bt%lower, bt%upper, bt%dollar])
call chk('int_p_status', real(bt%status, dp))

call report('test_stress')

contains

subroutine dump_result(tag, r, ngrid)
character(len=*), intent(in) :: tag
type(portfolio_stress_result_t), intent(in) :: r
integer, intent(in) :: ngrid
character(len=2) :: gs
call batch(tag//'_requested', r%requested)
call batch(tag//'_independent', r%independent)
if (r%has_conditional) call batch(tag//'_conditional', r%conditional)
do g = 1, ngrid
   gs = 'd'//achar(48 + g)
   associate (gr => r%grids(g))
      call chk(tag//'_gri'//gs//'_pnl', [gr%valuation%pnl])
      call chk(tag//'_gri'//gs//'_summary', [gr%summary])
      if (gr%band_status == BAND_COMPUTED) then
         call chk(tag//'_gri'//gs//'_bands', [gr%bands])
         call chk(tag//'_gri'//gs//'_feuler', [gr%factor_euler])
         call chk(tag//'_gri'//gs//'_fameuler', [gr%family_euler])
         call chk(tag//'_gri'//gs//'_expo', [gr%exposures])
      end if
      call check_true(tag//' grid regression', gr%has_regression)
      call chk(tag//'_gri'//gs//'_reg', gr%regression)
      call chk(tag//'_gri'//gs//'_regbands', [gr%regression_bands])
   end associate
end do
call chk(tag//'_hist_pnl', [r%historical%pnl])
call chk(tag//'_hist_dates', real(r%historical_dates, dp))
call chk(tag//'_rank_dates', real(r%historical_dates(r%ranking_rows), dp))
call chk(tag//'_ranking', [r%ranking])
call chk(tag//'_cov_status', real(r%coverage_status, dp))
call chk(tag//'_cov_dates', real(r%coverage_dates, dp))
call chk(tag//'_jac', [r%response_jacobian])
call chk(tag//'_rexpo', r%response_exposures)
call chk(tag//'_fexpo', r%factor_exposures)
call chk(tag//'_fbeta', r%factor_betas)
call chk(tag//'_hfexpo', [r%holding_factor_exposures])
call chk(tag//'_fgexpo', [r%factor_group_exposures])
call chk(tag//'_risk', r%risk)
call chk(tag//'_rrc', [r%response_risk_contributions])
call chk(tag//'_hrisk', [r%holding_risk])
call chk(tag//'_positions', [r%positions])
call chk(tag//'_legs', [r%leg_terms%spot0, r%leg_terms%quantity, r%leg_terms%multiplier, &
   r%leg_terms%strike])
call chk(tag//'_d_risk', [r%diagnostics%risk_table])
call chk(tag//'_d_feuler', r%diagnostics%factor_euler)
call chk(tag//'_d_fameuler', r%diagnostics%family_euler)
call chk(tag//'_d_repbeta', r%diagnostics%reported_factor_beta)
call chk(tag//'_d_hrep', [r%diagnostics%holding_reported_euler])
call chk(tag//'_d_hfeuler', [r%diagnostics%holding_factor_euler])
call chk(tag//'_d_unit', [r%diagnostics%unit_response_risk])
call chk(tag//'_d_agg', [r%diagnostics%loading_aggregates])
do s = 1, 4
   call chk(tag//'_d_cs'//trim(kl(s)), [r%diagnostics%conditional_shocks(:, :, s)])
end do
call chk(tag//'_meta', [real(r%historical_count, dp), merge(1.0_dp, 0.0_dp, r%all_funded)])
end subroutine dump_result

subroutine batch(tag, b)
character(len=*), intent(in) :: tag
type(stress_batch_t), intent(in) :: b
call chk(tag//'_pnl', [b%valuation%pnl])
call chk(tag//'_summary', [b%summary])
call chk(tag//'_attr', [b%attribution])
end subroutine batch

subroutine dump_clusters(tag, c)
character(len=*), intent(in) :: tag
type(cluster_contributions_t), intent(in) :: c
integer :: b, ns
call chk(tag//'_hcl', real(c%holding_cluster, dp))
call chk(tag//'_order', real(c%order, dp))
call chk(tag//'_summary', [c%summary])
call chk(tag//'_fexpo', [c%factor_exposures])
call chk(tag//'_risk', [c%risk])
call chk(tag//'_frisk', [c%factor_risk])
call chk(tag//'_display', real(c%display_groups, dp))
do b = 1, size(c%batch_scenarios)
   ns = c%batch_scenarios(b)
   call chk(tag//'_pnl'//achar(48 + b), [c%scenario_pnl(:, 1:ns, b)])
end do
end subroutine dump_clusters

subroutine load_refs(path)
character(len=*), intent(in) :: path
integer :: u, ios, n, cnt
character(len=64) :: key
type(ref_entry), allocatable :: tmp(:)
allocate (refs(0))
open (newunit=u, file=path, status='old', action='read')
cnt = 0
do
   read (u, *, iostat=ios) key, n
   if (ios /= 0) exit
   cnt = cnt + 1
   allocate (tmp(cnt))
   tmp(1:cnt - 1) = refs
   tmp(cnt)%key = key
   allocate (tmp(cnt)%v(n))
   read (u, *) tmp(cnt)%v
   call move_alloc(tmp, refs)
end do
close (u)
end subroutine load_refs

function ref(key) result(v)
character(len=*), intent(in) :: key
real(dp), allocatable :: v(:)
integer :: i
do i = 1, size(refs)
   if (refs(i)%key == key) then
      v = refs(i)%v
      return
   end if
end do
allocate (v(0))
call check_true('missing reference '//key, .false.)
end function ref

subroutine chk(key, got)
character(len=*), intent(in) :: key
real(dp), intent(in) :: got(:)
call check_close_arr(key, got, ref(key), 1.0e-9_dp)
end subroutine chk

end program test_stress
