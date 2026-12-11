! compares qis_fx_rates_data, qis_fx_hedging, qis_fx_returns, qis_fx_accounting and
! qis_fx_liquidity with reference output of qis.fx / qis.portfolio (python/ref_fx.py)
program test_fx
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_fx_rates_data
use qis_fx_hedging
use qis_fx_returns
use qis_fx_accounting
use qis_fx_liquidity
use, intrinsic :: iso_fortran_env, only: int64
use test_utils
implicit none
type(tseries) :: s, r, prices, t, hser, hpanel, pdts
type(fx_rates_data_t) :: fx
character(len=ccy_len) :: lccys(4)
integer, allocatable :: d(:)
real(dp), allocatable :: a(:), b(:), c(:), x(:, :), cross(:), fwd(:), fwdl(:)
type(tseries) :: fwd_ts, fwdl_ts
type(fx_asset_returns_request_t) :: req, req0
type(fx_currency_returns_request_t) :: creq, creq0
type(fx_returns_data_t), allocatable :: res(:)
type(fx_index_normalization_t) :: norm_c, norm_f
type(fx_cash_policy_t) :: pol

lccys = [character(len=ccy_len) :: 'EUR', 'GBP', 'USD', 'JPY']
s = read_csv('data/ref/fx_in_spots.csv')
r = read_csv('data/ref/fx_in_rates.csv')
prices = read_csv('data/ref/fx_in_prices.csv')
fx = fx_rates_data_new(s%dates, s%names, s%x, r%dates, r%names, r%x)

! ---------------------------------------------------------------- FxRatesData
call cmp('FxRatesData spots', ts_new(fx%dates, fx%fx_spots, fx%spot_ccys), 'data_spots')
call cmp('FxRatesData rates', ts_new(fx%dates, fx%domestic_rates, fx%rate_ccys), 'data_rates')
call cmp('cross EUR-CHF', col(fx%dates, get_local_to_reference_fx_rate(fx, 'EUR', 'CHF')), &
   'cross_eur_chf')
call cmp('get_local_rate ME ann', get_local_rate(fx, 'ME', 'EUR', annualise=.true.), &
   'local_rate_me_ann')
call cmp('get_local_rate ME', get_local_rate(fx, 'ME', 'GBP'), 'local_rate_me')
call cmp('get_local_rate W-FRI JPY', get_local_rate(fx, 'W-FRI', 'JPY'), 'local_rate_wfri_jpy')
call cmp('forward EUR-USD ME', get_forward_rate_for_local_ccy(fx, 'EUR', 'USD', 'ME'), &
   'fwd_eur_usd_me')
call cmp('forward GBP-CHF QE log', get_forward_rate_for_local_ccy(fx, 'GBP', 'CHF', 'QE', &
   is_log_returns=.true.), 'fwd_gbp_chf_qe_log')
pdts = read_csv('data/ref/fx_in_period_dates.csv')
call cmp('forward JPY-USD custom', get_forward_rate_for_local_ccy(fx, 'JPY', 'USD', &
   period_dates=pdts%dates), 'fwd_jpy_usd_custom')
d = [parse_date('2020-01-02'), parse_date('2020-01-31'), parse_date('2020-02-20'), &
   parse_date('2020-03-31'), parse_date('2020-04-02'), parse_date('2020-07-04'), &
   parse_date('2020-12-31'), parse_date('2021-06-30'), parse_date('2021-12-31')]
allocate (x(size(d), 4))
x(:, 1) = get_period_cash_returns(fx, d, 'JPY', quote_lag=0)
x(:, 2) = get_period_cash_returns(fx, d, 'JPY', quote_lag=1)
x(:, 3) = get_period_cash_returns(fx, d, 'JPY', quote_lag=2)
x(:, 4) = get_period_cash_returns(fx, d, 'EUR', quote_lag=1, is_log_returns=.true.)
call cmp('get_period_cash_returns', ts_new(d, x), 'period_cash')
call cmp('build_local_cash_nav EUR B', build_local_cash_nav(fx, 'EUR', 'B'), 'cash_nav_eur_b')
call cmp('build_local_cash_nav JPY W-FRI', build_local_cash_nav(fx, 'JPY', 'W-FRI'), &
   'cash_nav_jpy_wfri')
call cmp('build_cross_fx_cash_nav EUR USD', build_cross_fx_cash_nav(fx, 'EUR', 'USD'), &
   'cross_cash_nav_eur_usd')
call cmp('build_cross_fx_cash_nav GBP CHF QE', build_cross_fx_cash_nav(fx, 'GBP', 'CHF', 'B', &
   'QE'), 'cross_cash_nav_gbp_chf_qe')
t = build_cross_fx_cash_nav(fx, 'EUR', 'EUR')
call check_true('build_cross_fx_cash_nav native is empty', size(t%dates) == 0)
call cmp('fetch_local_rates', fetch_local_rates(fx, lccys, prices%names, 'ME'), 'fetch_local_rates')
call cmp('fetch_local_rates ann', fetch_local_rates(fx, lccys, prices%names, 'QE', .true.), &
   'fetch_local_rates_ann')
d = fx%dates(1:size(fx%dates):7)
deallocate (x)
allocate (x(size(d), 3))
x(:, 1) = compute_monthly_cash_index(fx, 'USD', d)
x(:, 2) = compute_monthly_cash_index(fx, 'JPY', d)
x(:, 3) = compute_monthly_cash_index(fx, 'GBP', d)
call cmp('compute_monthly_cash_index', ts_new(d, x), 'monthly_cash_index')
call load_fx_rates_data('data/ref', s, r, 'fx_load')
call cmp('load_fx_rates_data GBp', s, 'load_spots_out')

! ---------------------------------------------------------------- fx_hedging
cross = get_local_to_reference_fx_rate(fx, 'EUR', 'USD')
call compute_local_and_fx_return(prices%dates, prices%x(:, 1), fx%dates, cross, d, a, b, 'ME')
call cmp('local_and_fx ME', ts_new(d, reshape([a, b], [size(d), 2])), 'local_and_fx_me')
call compute_local_and_fx_return(prices%dates, prices%x(:, 1), fx%dates, cross, d, a, b, &
   'W-FRI', .true.)
call cmp('local_and_fx W-FRI log', ts_new(d, reshape([a, b], [size(d), 2])), &
   'local_and_fx_wfri_log')
fwd_ts = get_forward_rate_for_local_ccy(fx, 'EUR', 'USD', 'ME')
fwdl_ts = get_forward_rate_for_local_ccy(fx, 'EUR', 'USD', 'ME', is_log_returns=.true.)
fwd = fwd_ts%x(:, 1)
fwdl = fwdl_ts%x(:, 1)
call compute_performance_of_local_ccy_asset_in_reference_ccy(prices%dates, prices%x(:, 1), &
   fx%dates, cross, fwd_ts%dates, fwd, d, a, b, hedge_ratio=0.5_dp, freq='ME')
call cmp('performance h=0.5', ts_new(d, reshape([a, b], [size(d), 2])), 'perf_h05')
hser = read_csv('data/ref/fx_in_hedge_series.csv')
call compute_performance_of_local_ccy_asset_in_reference_ccy(prices%dates, prices%x(:, 1), &
   fx%dates, cross, fwdl_ts%dates, fwdl, d, a, b, hedge_dates=hser%dates, &
   hedge_ratios=hser%x(:, 1), freq='ME', is_log_returns=.true.)
call cmp('performance hedge series log', ts_new(d, reshape([a, b], [size(d), 2])), &
   'perf_hser_log')
call compute_fx_vol_beta(prices%dates, prices%x(:, 1), fx%dates, cross, d, a, b, 'ME', 12)
call cmp('compute_fx_vol_beta', ts_new(d, reshape([a, b], [size(d), 2])), 'vol_beta')
call compute_fx_optimal_hedge(prices%dates, prices%x(:, 1), fx%dates, cross, fwd_ts%dates, &
   fwd, d, a, b, c, 'ME', 12)
call cmp('compute_fx_optimal_hedge', ts_new(d, reshape([a, b, c], [size(d), 3])), &
   'optimal_hedge')
call compute_fx_optimal_hedge(prices%dates, prices%x(:, 1), fx%dates, cross, fwd_ts%dates, &
   fwd, d, a, b, c, 'ME', 6, risk_aversion_lambda=2.0_dp, apply_min_max_hedge=.false.)
call cmp('compute_fx_optimal_hedge no clip', ts_new(d, reshape([a, b, c], [size(d), 3])), &
   'optimal_hedge_noclip')
s = read_csv('data/ref/fx_in_spots.csv')
x = get_aligned_fx_spots(prices%dates, prices%x, lccys, s%dates, s%x, s%names, 'USD')
call cmp('get_aligned_fx_spots', ts_new(prices%dates, x), 'aligned_spots')
block
   integer, allocatable :: ord(:)
   ord = argsort_int(s%dates)
   t = ts_new(s%dates(ord(9:)), s%x(ord(9:), :), s%names)
end block
call cmp('get_aligned_fx_spots bfill', ts_new(prices%dates(1:30), get_aligned_fx_spots( &
   prices%dates(1:30), prices%x(1:30, :), lccys, t%dates, t%x, t%names, 'USD', .true.)), &
   'aligned_spots_bfill')
call cmp('futures fx adjusted', ts_new(prices%dates, &
   compute_futures_fx_adjusted_returns(prices%x, x)), 'futures_adj')
call cmp('futures fx adjusted log 5', ts_new(prices%dates, &
   compute_futures_fx_adjusted_returns(prices%x, x, 5, .true.)), 'futures_adj_log5')
call cmp('cash fx adjusted', ts_new(prices%dates, &
   compute_cash_fx_adjusted_returns(prices%x, x)), 'cash_adj')
call cmp('cash fx adjusted log 3', ts_new(prices%dates, &
   compute_cash_fx_adjusted_returns(prices%x, x, 3, .true.)), 'cash_adj_log3')

! ---------------------------------------------------------------- compute_fx_returns
hpanel = read_csv('data/ref/fx_in_hedge_panel.csv')
req0%prices = prices
req0%local_ccys = lccys
norm_c = fx_index_normalization_compounded('ME', initial_value=100.0_dp)
norm_f = fx_index_normalization_t(initial_value=50.0_dp, notional_to_capital=2.0_dp, &
   notional_rule=NOTIONAL_FIXED, settlement_frequency='ME', reinvestment=REINVEST_NONE, &
   missing_returns=MISSING_STOP)

req = req0; req%return_type = FX_LOCAL_TOTAL; req%coordinate = COORD_SIMPLE
call run_case('lt_simple', req)
req = req0; req%return_type = FX_LOCAL_TOTAL; req%coordinate = COORD_LOG; req%frequency = 'QE'
call run_case('lt_log_qe', req)
req = req0; req%return_type = FX_LOCAL_EXCESS; req%coordinate = COORD_SIMPLE
call run_case('le_simple', req)
req = req0; req%return_type = FX_LOCAL_EXCESS; req%coordinate = COORD_CASH_RELATIVE_SIMPLE
call run_case('le_crs', req)
req = req0; req%return_type = FX_LOCAL_EXCESS; req%coordinate = COORD_LOG
req%cash_policy%quote_lag = 0
call run_case('le_log_lag0', req)
req = req0; req%return_type = FX_LOCAL_EXCESS; req%coordinate = COORD_SIMPLE
req%frequency = 'W-FRI'; req%cash_policy%accrual = CASH_MONTHLY_INDEX
call run_case('le_monthly_wfri', req)
req = req0; req%return_type = FX_REFERENCE_TOTAL; req%coordinate = COORD_SIMPLE
req%reference_ccy = 'USD'
call run_case('rt_h0', req)
req%coordinate = COORD_LOG; req%hedge_ratio = 0.5_dp
call run_case('rt_h05_log', req)
req = req0; req%return_type = FX_REFERENCE_TOTAL; req%coordinate = COORD_SIMPLE
req%reference_ccy = 'CHF'; req%asset_hedge_ratios = [0.7_dp, 1.0_dp, 0.5_dp, 0.3_dp]
req%diagnostics = .true.
call run_case('rt_hassets_chf', req)
req = req0; req%return_type = FX_REFERENCE_EXCESS; req%coordinate = COORD_SIMPLE
req%reference_ccy = 'USD'; req%hedge_panel = hpanel; req%diagnostics = .true.
call run_case('re_hpanel', req)
req = req0; req%return_type = FX_REFERENCE_EXCESS; req%coordinate = COORD_CASH_RELATIVE_SIMPLE
req%reference_ccy = 'EUR'; req%hedge_ratio = 1.0_dp; req%frequency = 'QE'
call run_case('re_crs_eur', req)
req = req0; req%return_type = FX_REFERENCE_EXCESS; req%coordinate = COORD_LOG
req%reference_ccy = 'GBP'; req%hedge_ratio = 0.25_dp; req%diagnostics = .true.
req%cash_policy%accrual = CASH_MONTHLY_INDEX
call run_case('re_log_monthly', req)
req = req0; req%return_type = FX_LOCAL_EXCESS_TRANSLATED; req%coordinate = COORD_SIMPLE
req%reference_ccy = 'USD'; req%zero_return_to_nan = .true.
call run_case('let_usd', req)
req = req0; req%return_type = FX_REFERENCE_TOTAL; req%coordinate = COORD_SIMPLE
req%reference_ccy = 'USD'; req%hedge_ratio = 0.5_dp
req%asset_frequencies = [character(len=16) :: 'ME', 'QE', 'ME', 'W-FRI']
call run_case('rt_freqs', req)
req = req0; req%return_type = FX_REFERENCE_TOTAL; req%coordinate = COORD_LOG
req%reference_ccy = 'USD'; req%hedge_ratio = 0.5_dp
req%has_normalization = .true.; req%normalization = norm_c
call run_case('rt_norm', req)
req = req0; req%return_type = FX_LOCAL_EXCESS; req%coordinate = COORD_SIMPLE
req%has_normalization = .true.; req%normalization = norm_f
call run_case('le_norm_fixed', req)
req = req0; req%return_type = FX_REFERENCE_TOTAL; req%coordinate = COORD_SIMPLE
req%reference_ccy = 'USD'
res = compute_fx_returns(fx, req)
norm_f%missing_returns = MISSING_SKIP
call cmp('to_index fixed skip', fx_to_index(res(1), norm_f), 'ret_to_index_fixed_skip')
call check_true('payoff_basis', index(fx_payoff_basis(res(1)), 'funded asset total return') > 0)

creq0%currencies = [character(len=ccy_len) :: 'EUR', 'GBP', 'JPY']
creq0%reference_ccy = 'CHF'
creq = creq0; creq%return_type = FX_SPOT; creq%diagnostics = .true.
call run_ccase('spot_simple', creq)
creq = creq0; creq%return_type = FX_SPOT; creq%coordinate = COORD_LOG; creq%frequency = 'QE'
call run_ccase('spot_log_qe', creq)
creq = creq0; creq%return_type = FX_FORWARD; creq%diagnostics = .true.
call run_ccase('fwd_me', creq)
creq = creq0; creq%return_type = FX_FORWARD; creq%frequency = 'W-FRI'
creq%has_normalization = .true.
creq%normalization = fx_index_normalization_compounded('W-FRI', missing_returns=MISSING_STOP)
call run_ccase('fwd_wfri_norm', creq)
pol = fx_cash_policy_t()
call check_true('cash policy default lag', pol%quote_lag == 1)

call accounting_and_liquidity_tests()

call report('test_fx')

contains

subroutine accounting_and_liquidity_tests()
! backtest_fx_account and compute_fx_liquidity against fx_acc_* / fx_liq_* references
type(tseries) :: ap, ap2, tw, obs2, empty_w, ep
type(fx_forward_schedule_t) :: fw, fw4, fw1
type(fx_account_data_t) :: lb, rb, acc1, acc2
type(fx_rates_data_t) :: fx_small
type(fx_liquidity_flows_t) :: fl
type(fx_collateral_t) :: co
logical, allocatable :: observed(:, :), observed2(:, :), obs_small(:, :)
integer, allocatable :: ad(:), settle(:), ld(:)
integer(int64), parameter :: hr = 3600000000000_int64
real(dp) :: coll
real(dp), allocatable :: sp(:, :)
integer :: i, iu
character(len=10) :: c1, c2, c3
character(len=32) :: cid, cbasis
character(len=ccy_len) :: cc
real(dp) :: w
ap = read_csv('data/ref/fx_acc_in_prices.csv')
ap2 = read_csv('data/ref/fx_acc_in_prices2.csv')
tw = read_csv('data/ref/fx_acc_in_weights.csv')
obs2 = read_csv('data/ref/fx_acc_in_observed2.csv')
ad = ap%dates
allocate (observed(size(ad), size(fx%spot_ccys)))
do i = 1, size(fx%spot_ccys)
   observed(:, i) = .not. is_nan(reindex_exact(fx%dates, fx%fx_spots(:, i), ad))
end do
observed2 = obs2%x /= 0.0_dp
settle = ad([11, 31, 51])
allocate (fw%ids(5), fw%trade_date(5), fw%fixing_date(5), fw%settlement_date(5), &
   fw%currency(5), fw%notional_weight(5), fw%notional_basis(5))
open (newunit=iu, file='data/ref/fx_acc_in_forwards.txt', status='old')
do i = 1, 5
   read (iu, *) cid, c1, c2, c3, cc, w, cbasis
   fw%ids(i) = cid
   fw%trade_date(i) = parse_date(c1)
   fw%fixing_date(i) = parse_date(c2)
   fw%settlement_date(i) = parse_date(c3)
   fw%currency(i) = cc
   fw%notional_weight(i) = w
   if (trim(cbasis) == 'capital') then
      fw%notional_basis(i) = BASIS_CAPITAL
   else
      fw%notional_basis(i) = BASIS_ASSET_CURRENCY_VALUE
   end if
end do
close (iu)
fw4%ids = fw%ids(1:4); fw4%trade_date = fw%trade_date(1:4); fw4%fixing_date = fw%fixing_date(1:4)
fw4%settlement_date = fw%settlement_date(1:4); fw4%currency = fw%currency(1:4)
fw4%notional_weight = fw%notional_weight(1:4); fw4%notional_basis = fw%notional_basis(1:4)

lb = backtest_fx_account(ap, lccys(1:3), tw, fx, fx_account_spec('USD', 1000.0_dp, FIN_LOCAL, &
   RULE_FIXED, CASH_RATE_REFERENCE), settle, observed, fx%spot_ccys, fw)
call cmp_account('local_fixed', lb, .true.)
call cmp_account('local_nav_chf', backtest_fx_account(ap, lccys(1:3), tw, fx, &
   fx_account_spec('CHF', 500.0_dp, FIN_LOCAL, RULE_CURRENT_NAV, CASH_RATE_REFERENCE), &
   ad(1:0), observed, fx%spot_ccys, fw4), .true.)
rb = backtest_fx_account(ap, lccys(1:3), tw, fx, fx_account_spec('USD', 1000.0_dp, &
   FIN_REFERENCE, RULE_CURRENT_NAV, CASH_RATE_ZERO), ad(1:0), observed, fx%spot_ccys, fw)
call cmp_account('ref_nav_zero', rb, .true.)
call cmp_account('ref_fixed_nofwd', backtest_fx_account(ap, lccys(1:3), tw, fx, &
   fx_account_spec('EUR', 2000.0_dp, FIN_REFERENCE, RULE_FIXED, CASH_RATE_REFERENCE), &
   ad(1:0), observed, fx%spot_ccys), .false.)
call cmp_account('carry', backtest_fx_account(ap2, lccys(1:3), tw, fx, fx_account_spec('USD', &
   1000.0_dp, FIN_LOCAL, RULE_FIXED, CASH_RATE_REFERENCE, QUOTES_CARRY_VALUATION), settle, &
   observed2, obs2%names, fw), .true.)

! liquidity cases 1 and 2: examples/fx/fx_collateral_liquidity.py
ld = [(parse_date('2025-02-03') + i, i=0, 4)]
allocate (sp(5, 2), obs_small(5, 2))
sp(:, 1) = 1.0_dp; sp(:, 2) = 1.0_dp
obs_small = .true.
fx_small = fx_rates_data_new(ld, [character(len=ccy_len) :: 'EUR', 'USD'], sp, ld, &
   [character(len=ccy_len) :: 'EUR', 'USD'], 0.0_dp*sp)
allocate (fw1%ids(1), fw1%trade_date(1), fw1%fixing_date(1), fw1%settlement_date(1), &
   fw1%currency(1), fw1%notional_weight(1), fw1%notional_basis(1))
fw1%ids(1) = 'EUR_hedge'; fw1%trade_date(1) = ld(1); fw1%fixing_date(1) = ld(3)
fw1%settlement_date(1) = ld(5); fw1%currency(1) = 'EUR'; fw1%notional_weight(1) = -1.0_dp
fw1%notional_basis(1) = BASIS_CAPITAL
ep = ts_new(ld, reshape([real(dp) ::], [5, 0]))
empty_w = ts_new(ld(1:1), reshape([real(dp) ::], [1, 0]))
acc1 = backtest_fx_account(ep, lccys(1:0), empty_w, fx_small, fx_account_spec('USD', &
   50000.0_dp, FIN_REFERENCE, RULE_FIXED, CASH_RATE_ZERO), ld(1:0), obs_small, &
   [character(len=ccy_len) :: 'EUR', 'USD'], fw1)
coll = 0.05_dp*abs(acc1%reference_notional(1))
call set_flows(fl, 2)
fl%at = [int(ld(2), int64)*NS_PER_DAY + 10*hr, int(ld(5), int64)*NS_PER_DAY + 16*hr]
fl%currency = 'USD'; fl%agreement = 'Treasury'; fl%kind = KIND_INITIAL_MARGIN
fl%amount = [coll, -coll]
call cmp_liquidity('margin', compute_fx_liquidity(acc1, fl))

sp(:, 1) = [1.0_dp, 1.15_dp, 1.15_dp, 1.15_dp, 1.15_dp]
fx_small = fx_rates_data_new(ld, [character(len=ccy_len) :: 'EUR', 'USD'], sp, ld, &
   [character(len=ccy_len) :: 'EUR', 'USD'], 0.0_dp*sp)
fw1%notional_basis(1) = BASIS_ASSET_CURRENCY_VALUE
ep = ts_new(ld, reshape([(100.0_dp, i=1, 5)], [5, 1]), ['EUR_equity'])
empty_w = ts_new(ld(1:2), reshape([8000000.0_dp/8750000.0_dp, 8000000.0_dp/8750000.0_dp], &
   [2, 1]), ['EUR_equity'])
acc2 = backtest_fx_account(ep, [character(len=ccy_len) :: 'EUR'], empty_w, fx_small, &
   fx_account_spec('USD', 8750000.0_dp, FIN_REFERENCE, RULE_FIXED, CASH_RATE_ZERO), ld(1:0), &
   obs_small, [character(len=ccy_len) :: 'EUR', 'USD'], fw1)
call set_flows(fl, 1)
fl%at = [int(ld(2), int64)*NS_PER_DAY + 10*hr]
fl%currency = 'USD'; fl%agreement = 'Treasury'; fl%kind = KIND_SETTLED_VM
fl%amount = [-1200000.0_dp]; fl%contract_id = 'EUR_hedge'
call cmp_liquidity('hedge', compute_fx_liquidity(acc2, fl, ledger_flow_dates=ld(1:2), &
   ledger_flow_times=reshape([NAT_NS, NAT_NS, NAT_NS, NAT_NS, &
   int(ld(1), int64)*NS_PER_DAY + 15*hr, int(ld(4), int64)*NS_PER_DAY + 15*hr], [2, 3])))

! case 3: multi-agreement book on the local_fixed account
call set_flows(fl, 9)
fl%at = [tm(ad, 2, 9), tm(ad, 3, 11), tm(ad, 6, 0), tm(ad, 8, 12), tm(ad, 12, 13), tm(ad, 18, 13), tm(ad, 25, 8), &
   tm(ad, 26, 14), tm(ad, 40, 9)]
fl%currency = [character(len=ccy_len) :: 'USD', 'USD', 'EUR', 'USD', 'USD', 'USD', 'USD', &
   'USD', 'USD']
fl%agreement = [character(len=agr_len) :: 'Treasury', 'CSA1', 'Treasury', 'CSA1', 'CSA1', &
   'CSA1', 'CSA1', 'Treasury', 'CSA1']
fl%kind = [KIND_INITIAL_MARGIN, KIND_COLLATERALISED_VM, KIND_CASH_FLOW, KIND_FUNDING, &
   KIND_RECEIVED_VM, KIND_SETTLED_VM, KIND_COLLATERALISED_VM, KIND_INITIAL_MARGIN, &
   KIND_RECEIVED_VM]
fl%amount = [60.0_dp, 80.0_dp, -20.0_dp, 150.0_dp, 25.0_dp, -30.0_dp, -50.0_dp, -60.0_dp, &
   -25.0_dp]
fl%contract_id = ''
fl%contract_id(6) = 'f2'
co%at = [tm(ad, 3, 0), tm(ad, 3, 0), tm(ad, 10, 10), tm(ad, 2, 8)]
co%currency = [character(len=ccy_len) :: 'USD', 'USD', 'USD', 'USD']
co%agreement = [character(len=agr_len) :: 'CSA1', 'CSA1', 'CSA1', 'Treasury']
co%value = [40.0_dp, 100.0_dp, 20.0_dp, 100.0_dp]
co%haircut = [0.1_dp, 0.5_dp, 0.0_dp, 0.2_dp]
co%eligible = [.true., .false., .true., .true.]
call cmp_liquidity('multi', compute_fx_liquidity(lb, fl, co, &
   opening_currency=[character(len=ccy_len) :: 'USD', 'USD', 'EUR'], &
   opening_agreement=[character(len=agr_len) :: 'Treasury', 'CSA1', 'Treasury'], &
   opening_amount=[700.0_dp, 300.0_dp, 50.0_dp], &
   terms_ids=[character(len=id_len) :: 'f1', 'f2', 'f3', 'f4', 'f5'], &
   terms_agreement=[character(len=agr_len) :: 'Treasury', 'CSA1', 'CSA1', 'Treasury', &
   'Treasury'], terms_settlement_at=[NAT_NS, tm(ad, 30, 14), NAT_NS, NAT_NS, tm(ad, 75, 7)], &
   payment_cutoffs=[tm(ad, 5, 12), tm(ad, 33, 6)]))
! case 4: reference-financed book with deferred equity-trade cash
call cmp_liquidity('deferred', compute_fx_liquidity(rb, ledger_agreement='Ops', &
   ledger_flow_dates=tw%dates, ledger_flow_times=reshape([(NAT_NS, i=1, 8), tm(ad, 0, 15), &
   tm(ad, 17, 10), NAT_NS, int(ad(size(ad)), int64)*NS_PER_DAY + 48*hr], [4, 3])))

end subroutine accounting_and_liquidity_tests

integer(int64) function tm(ad, i0, hours)
! adates[i0] + hours (0-based index as in the Python script)
integer, intent(in) :: ad(:), i0, hours
tm = int(ad(i0 + 1), int64)*NS_PER_DAY + int(hours, int64)*3600000000000_int64
end function tm

subroutine set_flows(fl, n)
type(fx_liquidity_flows_t), intent(inout) :: fl
integer, intent(in) :: n
if (allocated(fl%at)) deallocate (fl%at, fl%currency, fl%agreement, fl%kind, fl%amount, &
   fl%contract_id)
allocate (fl%at(n), fl%currency(n), fl%agreement(n), fl%kind(n), fl%amount(n), fl%contract_id(n))
fl%contract_id = ''
end subroutine set_flows

subroutine cmp_account(name, acc, has_marks)
character(len=*), intent(in) :: name
type(fx_account_data_t), intent(in) :: acc
logical, intent(in) :: has_marks
integer :: iu, n, i, ipaid
character(len=32) :: cid
real(dp) :: v(4)
call cmp('acc '//name//' accounts', acc%accounts, 'acc_'//name//'_accounts')
call cmp('acc '//name//' pnl', acc%pnl, 'acc_'//name//'_pnl')
call cmp('acc '//name//' flows', acc%cash_flows, 'acc_'//name//'_flows')
call cmp('acc '//name//' units', acc%asset_units, 'acc_'//name//'_units')
call cmp('acc '//name//' loans', acc%local_balances, 'acc_'//name//'_loans')
call cmp_diag('acc '//name//' diagnostics', acc%diagnostics, 'acc_'//name//'_diag')
if (has_marks) call cmp('acc '//name//' marks', acc%contract_values, 'acc_'//name//'_marks')
open (newunit=iu, file='data/ref/fx_acc_'//name//'_contracts.txt', status='old')
read (iu, *) n
call check_true('acc '//name//' contracts', n == size(acc%contract_ids))
do i = 1, min(n, size(acc%contract_ids))
   read (iu, *) cid, v, ipaid
   call check_true('acc '//name//' contract id '//trim(cid), trim(cid) == trim(acc%contract_ids(i)))
   call check_close_arr('acc '//name//' contract '//trim(cid), [acc%reference_notional(i), &
      acc%local_quantity(i), acc%strike(i), acc%fixed_payoff(i)], v)
   call check_true('acc '//name//' paid '//trim(cid), acc%paid(i) .eqv. (ipaid == 1))
end do
close (iu)
end subroutine cmp_account

subroutine cmp_diag(name, got, file)
! the reconciliation error is a rounding residual: compare it with an absolute tolerance
character(len=*), intent(in) :: name, file
type(tseries), intent(in) :: got
type(tseries) :: e
e = read_csv('data/ref/fx_'//file//'.csv')
call check_true(name//' rows', size(e%dates) == size(got%dates))
call check_true(name//' error', all(abs(got%x(:, 1) - e%x(:, 1)) < 1.0e-9_dp))
call check_close_arr(name//' stale', [got%x(:, 2), got%x(:, 3)], [e%x(:, 2), e%x(:, 3)])
end subroutine cmp_diag

subroutine cmp_liquidity(name, lr)
character(len=*), intent(in) :: name
type(fx_liquidity_result_t), intent(in) :: lr
integer :: iu, n, nc, i, k
integer(int64) :: at
character(len=ccy_len) :: c
character(len=agr_len) :: a
character(len=24) :: cols(LIQ_NCOLS)
real(dp) :: row(LIQ_NCOLS), v2(2)
logical :: ok_keys
real(dp), allocatable :: e(:, :)
open (newunit=iu, file='data/ref/fx_liq_'//name//'.txt', status='old')
read (iu, *) n, nc
read (iu, *) cols
call check_true('liq '//name//' columns', nc == LIQ_NCOLS .and. all(cols == liquidity_columns))
call check_true('liq '//name//' rows', n == size(lr%at))
if (n /= size(lr%at)) then
   print *, name, ' rows ', size(lr%at), ' expected ', n
   close (iu)
   return
end if
allocate (e(n, LIQ_NCOLS))
ok_keys = .true.
do i = 1, n
   read (iu, *) at, c, a, row
   e(i, :) = row
   if (at /= lr%at(i) .or. c /= lr%currency(i) .or. a /= lr%agreement(i)) ok_keys = .false.
end do
call check_true('liq '//name//' keys', ok_keys)
do k = 1, LIQ_NCOLS
   call check_close_arr('liq '//name//' '//trim(liquidity_columns(k)), lr%reconciliation(:, k), &
      e(:, k))
end do
read (iu, *) n
call check_true('liq '//name//' summary rows', n == size(lr%summary_currency))
do i = 1, min(n, size(lr%summary_currency))
   read (iu, *) c, a, v2, at
   call check_true('liq '//name//' summary key', c == lr%summary_currency(i) .and. &
      a == lr%summary_agreement(i))
   call check_close_arr('liq '//name//' summary', lr%summary(i, :), v2)
   call check_true('liq '//name//' binding', at == lr%summary_binding_cutoff(i))
end do
read (iu, *) n
call check_true('liq '//name//' currency summary rows', n == size(lr%currency_summary_currency))
do i = 1, min(n, size(lr%currency_summary_currency))
   read (iu, *) c, v2, at
   call check_true('liq '//name//' currency summary key', c == lr%currency_summary_currency(i))
   call check_close_arr('liq '//name//' currency summary', lr%currency_summary(i, :), v2)
   call check_true('liq '//name//' currency binding', at == lr%currency_summary_binding_cutoff(i))
end do
close (iu)
end subroutine cmp_liquidity

function col(dates, v) result(ts)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: v(:)
type(tseries) :: ts
ts = ts_new(dates, reshape(v, [size(v), 1]))
end function col

subroutine run_case(name, request)
character(len=*), intent(in) :: name
type(fx_asset_returns_request_t), intent(in) :: request
type(fx_returns_data_t), allocatable :: rr(:)
integer :: k
character(len=:), allocatable :: tag
rr = compute_fx_returns(fx, request)
if (name == 'rt_freqs') then
   call check_true(name//' groups', size(rr) == 3)
else
   call check_true(name//' groups', size(rr) == 1)
end if
do k = 1, size(rr)
   tag = 'ret_'//name//'_'//trim(rr(k)%frequency)
   call cmp(tag//' values', rr(k)%values, tag//'_values')
   call cmp(tag//' hedges', rr(k)%opening_hedge_ratios, tag//'_hedges')
   if (rr(k)%has_diagnostics) then
      call cmp(tag//' diag cash', rr(k)%diag_cash, tag//'_diag_cash')
      if (len_trim(rr(k)%reference_ccy) > 0) then
         call cmp(tag//' diag spot', rr(k)%diag_spot, tag//'_diag_spot')
         call cmp(tag//' diag hedge_cost', rr(k)%diag_hedge_cost, tag//'_diag_hedge_cost')
      end if
   end if
   if (rr(k)%has_synthetic_index) call cmp(tag//' index', rr(k)%synthetic_index, tag//'_index')
end do
end subroutine run_case

subroutine run_ccase(name, request)
character(len=*), intent(in) :: name
type(fx_currency_returns_request_t), intent(in) :: request
type(fx_returns_data_t) :: rr
character(len=:), allocatable :: tag
rr = compute_fx_returns(fx, request)
tag = 'cret_'//name
call cmp(tag//' values', rr%values, tag//'_values')
if (rr%has_diagnostics) then
   call cmp(tag//' diag spot', rr%diag_spot, tag//'_diag_spot')
   if (rr%return_type == FX_FORWARD) then
      call cmp(tag//' diag cash', rr%diag_cash, tag//'_diag_cash')
      call cmp(tag//' diag premium', rr%diag_forward_premium, tag//'_diag_forward_premium')
      call cmp(tag//' diag hedge_cost', rr%diag_hedge_cost, tag//'_diag_hedge_cost')
      call cmp(tag//' diag forward_to_spot', rr%diag_forward_to_spot, tag//'_diag_forward_to_spot')
   end if
end if
if (rr%has_synthetic_index) call cmp(tag//' index', rr%synthetic_index, tag//'_index')
end subroutine run_ccase

subroutine cmp(name, got, file)
character(len=*), intent(in) :: name, file
type(tseries), intent(in) :: got
type(tseries) :: e
integer :: jj
e = read_csv('data/ref/fx_'//file//'.csv')
call check_true(name//' dates', size(e%dates) == size(got%dates))
if (size(e%dates) /= size(got%dates)) then
   print *, name, ' rows ', size(got%dates), ' expected ', size(e%dates)
   return
end if
call check_true(name//' date values', all(e%dates == got%dates))
call check_true(name//' columns', size(e%x, 2) == size(got%x, 2))
if (size(e%x, 2) /= size(got%x, 2)) return
do jj = 1, size(e%x, 2)
   call check_close_arr(name//' '//trim(e%names(jj)), got%x(:, jj), e%x(:, jj), 1.0e-9_dp)
end do
end subroutine cmp

end program test_fx
