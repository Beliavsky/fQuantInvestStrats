! compares the *_ext modules (qis_group_exposures_ext, look-through options of
! qis_ewm_covar_risk, qis_portfolio_analytics_ext, qis_df_to_weights_ext, qis_fx_returns_ext)
! with python/ref_gaps.py
program test_gaps
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_backtester, only: portfolio_data_t, backtest_model_portfolio, backtest_model_portfolio_dated, &
   get_weights
use qis_group_exposures, only: group_len, resolve_group_partition, sorted_labels
use qis_group_exposures_ext
use qis_ewm_covar_risk, only: compute_portfolio_correlated_var_by_groups, &
   compute_portfolio_independent_var_by_ac, group_name_len
use qis_portfolio_analytics, only: tracking_error_table_t
use qis_portfolio_analytics_ext
use qis_df_to_weights_ext
use qis_turnover, only: TURNOVER_EXECUTED_NOTIONAL_NAV
use qis_fx_rates_data, only: ccy_len, fx_rates_data_t, fx_rates_data_new
use qis_fx_returns, only: fx_asset_returns_request_t, FX_REFERENCE_TOTAL, FX_LOCAL_TOTAL, &
   FX_LOCAL_EXCESS, FX_REFERENCE_EXCESS, FX_LOCAL_EXCESS_TRANSLATED, COORD_SIMPLE, COORD_LOG, &
   fx_index_normalization_compounded
use qis_fx_returns_ext
use test_utils
implicit none
character(len=*), parameter :: kvf = 'data/ref/gaps_kv.txt'
character(len=8), parameter :: tickers(5) = ['SPY', 'TLT', 'GLD', 'HYG', 'EEM']
character(len=16), parameter :: groups(5) = [character(len=16) :: 'Equity', 'Bonds', 'Commodities', &
   'Credit', 'Equity']
character(len=16), parameter :: gorder(4) = [character(len=16) :: 'Bonds', 'Equity', 'Credit', &
   'Commodities']
character(len=8), parameter :: ltg(3) = [character(len=8) :: 'Credit', 'Bonds', 'EM']
type(tseries) :: prices, dw, carry, e
type(portfolio_data_t) :: pc, pa
real(dp) :: lt(5, 3)
real(dp), allocatable :: x(:, :), y(:, :), part(:, :), covar(:, :, :), v(:), w(:, :), wb(:, :)
integer, allocatable :: d(:), d2(:), covar_dates(:), wd(:), bd(:)
character(len=group_len), allocatable :: names(:), labels(:), assets(:)
character(len=group_name_len), allocatable :: vnames(:)
type(split_group_t), allocatable :: sg(:)
type(tracking_error_table_t) :: tet
integer :: k, tp0, tp1

prices = read_csv('data/prices.csv')
dw = read_csv('data/ref/portfolio_in_dated_weights.csv')
carry = read_csv('data/ref/portfolio_in_carry.csv')
lt = nan()
lt(4, :) = [0.6_dp, 0.4_dp, 0.0_dp]
lt(5, :) = [0.0_dp, 0.3_dp, 0.7_dp]
tp0 = parse_date('2017-01-01')
tp1 = parse_date('2022-12-31')
pc = backtest_model_portfolio_dated(prices%dates, prices%x, dw%dates, dw%x, weight_implementation_lag=1, &
   rebalancing_costs_by_asset=[0.0002_dp, 0.0004_dp, 0.0006_dp, 0.0008_dp, 0.001_dp], &
   instruments_carry_dates=carry%dates, instruments_carry=carry%x, constant_trade_level=100.0_dp, &
   ticker='port_c')
pa = backtest_model_portfolio(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], &
   rebalancing_freq='QE', rebalancing_costs=0.0005_dp, ticker='port_a')

! ---------------------------------------------------------------- group_exposures
call split_grouped_data(dw%x, sg, groups, total_column='Total', lookthrough_matrix=lt, lookthrough_groups=ltg)
call cmp_split('split lt', sg, 'split_lt', .true.)
call split_grouped_data(dw%x, sg, groups, group_order=[character(len=8) :: 'Credit', 'Equity'], &
   lookthrough_matrix=lt, lookthrough_groups=ltg)
call cmp_split('split lt2', sg, 'split_lt2', .false.)
call split_grouped_data(dw%x, sg, groups, group_order=[character(len=8) :: 'Credit'], total_column='All')
call cmp_split('split categorical', sg, 'split_cat', .true.)
block
   character(len=12) :: pa_names(7), pa_labels(7)
   character(len=8) :: lta(3)
   real(dp) :: ltm(3, 3)
   pa_names = [character(len=8) :: 'SPY', 'TLT', 'HYG', 'TLT', 'GLD', 'EEM', 'HYG']
   pa_labels = [character(len=12) :: 'Equity', 'Bonds', 'Credit', 'Bonds', 'Commodities', 'Equity', 'HighYield']
   lta = [character(len=8) :: 'HYG', 'EEM', 'XYZ']
   ltm(1, :) = [0.6_dp, 0.4_dp, 0.0_dp]
   ltm(2, :) = [0.0_dp, 0.3_dp, 0.7_dp]
   ltm(3, :) = [0.5_dp, 0.5_dp, 0.0_dp]
   call resolve_reporting_inputs(pa_names, pa_labels, [3, 4], assets, labels, part, names, &
      lookthrough_assets=lta, lookthrough_matrix=ltm, lookthrough_groups=ltg)
   call cmp_names('resolve_reporting_inputs assets', assets, 'rri_assets')
   call cmp_names('resolve_reporting_inputs groups', names, 'rri_groups')
   call check_close_arr('resolve_reporting_inputs partition', [transpose(part)], kv(kvf, 'rri_partition'))
   call resolve_reporting_inputs(pa_names, pa_labels, [3, 4], assets, labels, part, names, &
      group_data_assets=tickers, group_data=[character(len=8) :: 'E', 'B', 'C', 'X', 'Y'], &
      lookthrough_assets=lta(1:2), lookthrough_matrix=ltm(1:2, :), lookthrough_groups=ltg)
   call cmp_names('resolve_reporting_inputs group_data groups', names, 'rri2_groups')
   call check_close_arr('resolve_reporting_inputs group_data partition', [transpose(part)], &
      kv(kvf, 'rri2_partition'))
end block

! ---------------------------------------------------------------- ewm_covar_risk look-through
call compute_portfolio_correlated_var_by_groups(prices, pc%dates, pc%weights, d, x, vnames, &
   group_data=groups, lookthrough_matrix=lt, lookthrough_groups=ltg)
call cmp_names('correlated var lt names', vnames, 'cvar_lt_names')
call cmp('correlated var lt', d, x, 'cvar_lt')
call compute_portfolio_correlated_var_by_groups(prices, pc%dates, pc%weights, d, x, vnames, &
   group_data=groups, group_order=[character(len=8) :: 'EM', 'Equity'], total_column='', vol_span=20.0_dp, &
   start_date=tp0, end_date=tp1, lookthrough_matrix=lt, lookthrough_groups=ltg)
call cmp_names('correlated var lt2 names', vnames, 'cvar_lt2_names')
call cmp('correlated var lt2', d, x, 'cvar_lt2')
call compute_portfolio_independent_var_by_ac(prices, pc%dates, pc%weights, d, y, x, vnames, &
   group_data=groups, lookthrough_matrix=lt, lookthrough_groups=ltg)
call cmp_names('independent var lt names', vnames, 'ivar_lt_names')
call cmp('independent var lt instruments', d, y, 'ivar_lt_inst')
call cmp('independent var lt', d, x, 'ivar_lt')
call compute_portfolio_independent_var_by_ac(prices, pc%dates, pc%weights, d, y, x, vnames, &
   group_data=groups, group_order=[character(len=8) :: 'Equity'], total_column='', freq='W-WED', &
   vol_span=13.0_dp, lookthrough_matrix=lt, lookthrough_groups=ltg)
call cmp_names('independent var lt2 names', vnames, 'ivar_lt2_names')
call cmp('independent var lt2', d, x, 'ivar_lt2')

! ---------------------------------------------------------------- turnover
call pd_get_turnover_ext(pc, d, x, is_vol_adjusted=.true., roll_period=0)
call cmp('turnover vol adjusted', d, x, 'to_va')
call pd_get_turnover_ext(pa, d, x, is_vol_adjusted=.true., is_agg=.true., roll_period=260, vol_span=20.0_dp)
call cmp('turnover vol adjusted agg', d, x, 'to_va_agg')
call resolve_group_partition(groups, part, names, lt, ltg)
call pd_get_turnover_ext(pc, d, x, is_vol_adjusted=.true., roll_period=0, partition=part)
call cmp('turnover vol adjusted lt', d, x, 'to_va_lt')
call pd_get_turnover_ext(pc, d, x, freq='ME', roll_period=0)
call cmp('turnover ME', d, x, 'to_me')
call pd_get_turnover_ext(pc, d, x, is_vol_adjusted=.true., freq='W-WED', roll_period=4, start_date=tp0, &
   end_date=tp1, add_total=.false.)
call cmp('turnover vol adjusted W-WED', d, x, 'to_va_w')

! ---------------------------------------------------------------- covariance-implied risk
covar_dates = [parse_date('2015-12-31'), parse_date('2017-06-30'), parse_date('2019-12-31'), &
   parse_date('2022-06-30')]
allocate (covar(5, 5, 4))
do k = 1, 4
   covar(:, :, k) = transpose(reshape(kv(kvf, 'covar_'//achar(iachar('0') + k - 1)), [5, 5]))
end do
call pd_compute_ex_anti_portfolio_vol_implied_by_covar_ext(pc, covar_dates, covar, d, v, freq='ME')
call cmp('ex-ante vol ME', d, reshape(v, [size(v), 1]), 'exante_me')
call pd_compute_ex_anti_portfolio_vol_implied_by_covar_ext(pa, covar_dates, covar, d, v, freq='W-WED')
call cmp('ex-ante vol W-WED', d, reshape(v, [size(v), 1]), 'exante_w')
call pd_compute_risk_contributions_implied_by_covar_ext(pc, covar_dates, covar, d, x, freq='ME')
call cmp('risk contributions ME', d, x, 'rc_me')
call pd_compute_risk_contributions_implied_by_covar_ext(pc, covar_dates, covar, d, x, freq='QE', &
   partition=part, normalise=.true.)
call cmp('risk contributions QE lt norm', d, x, 'rc_qe_lt')
call pd_compute_risk_contributions_implied_by_covar_ext(pc, covar_dates, covar, d, x, partition=part)
call cmp('risk contributions lt', d, x, 'rc_lt')
block
   real(dp), allocatable :: pcat(:, :)
   character(len=group_len), allocatable :: cn(:)
   character(len=group_len) :: glab(5)
   glab = groups
   call resolve_group_partition(glab, pcat, cn, group_order=sorted_labels(glab))
   call pd_compute_risk_contributions_implied_by_covar_ext(pc, covar_dates, covar, d, x, partition=pcat, &
      start_date=tp0, end_date=parse_date('2020-12-31'))
   call cmp('risk contributions grouped tp', d, x, 'rc_grouped_tp')
   call pd_compute_risk_contributions_implied_by_covar_ext(pa, covar_dates, covar, d, x, freq='ME', &
      partition=pcat, start_date=tp0, end_date=tp1)
   call cmp('risk contributions ME grouped tp', d, x, 'rc_me_grouped_tp')
end block

! ---------------------------------------------------------------- compute_portfolio_vars
call pd_compute_portfolio_vars(pc, d, x, vnames, y, group_data=groups, group_order=gorder)
call cmp_names('portfolio vars names', vnames, 'pvars_names')
call cmp('portfolio vars', d, x, 'pvars')
call pd_compute_portfolio_vars(pc, d, x, vnames, y, group_data=groups, vol_span=20.0_dp, &
   lookthrough_matrix=lt, lookthrough_groups=ltg)
call cmp_names('portfolio vars lt names', vnames, 'pvars_lt_names')
call cmp('portfolio vars lt', d, x, 'pvars_lt')
call pd_compute_portfolio_vars(pa, d, x, vnames, y, is_correlated=.false., freq='W-WED', group_data=groups, &
   group_order=gorder, start_date=tp0, end_date=tp1)
call cmp_names('portfolio vars independent names', vnames, 'pvars_ind_names')
call cmp('portfolio vars independent', d, x, 'pvars_ind')
call cmp('portfolio vars independent instruments', d, y, 'pvars_ind_inst')

! ---------------------------------------------------------------- attribution, tracking error
call pd_get_attribution_table_by_instrument_ext(pc, d, x, is_input_weights=.true.)
call cmp('attribution input weights', d, x, 'attr_input')
call mpd_compute_tracking_error_table_ext(pc, pa, tet, freq='ME')
call cmp_te('tracking error table ME', tet, 'te_me')
call mpd_compute_tracking_error_table_ext(pc, pa, tet, freq='QE', start_date=tp0, end_date=tp1, &
   annualization_factor=4.0_dp)
call cmp_te('tracking error table QE tp', tet, 'te_qe_tp')
call mpd_compute_tracking_error_table_ext(pc, pa, tet, freq='W-WED', annualization_factor=52.0_dp)
call cmp_te('tracking error table W-WED', tet, 'te_wwed')
w = get_weights(pc, is_input_weights=.true.)
wd = pc%input_weight_dates
wb = get_weights(pa, is_input_weights=.true.)
bd = pa%dates
call mpd_compute_tracking_error_implied_by_covar_grouped(covar_dates, covar, wd, w, bd, wb, groups, x, &
   vnames, group_order=gorder)
call cmp_names('tracking error grouped names', vnames, 'tre_g_names')
call cmp('tracking error grouped', covar_dates, x, 'tre_g')
call mpd_compute_tracking_error_implied_by_covar_grouped(covar_dates, covar, wd, w, bd, wb, groups, x, &
   vnames, group_order=[character(len=8) :: 'Credit', 'Bonds'], total_column='')
call cmp_names('tracking error grouped 2 names', vnames, 'tre_g2_names')
call cmp('tracking error grouped 2', covar_dates, x, 'tre_g2')
call mpd_compute_tracking_error_implied_by_covar_grouped(covar_dates, covar, wd, w, bd, wb, groups, x, &
   vnames, lookthrough_matrix=lt, lookthrough_groups=ltg)
call cmp_names('tracking error lt names', vnames, 'tre_lt_names')
call cmp('tracking error lt', covar_dates, x, 'tre_lt')

! ---------------------------------------------------------------- compute_distribution_yield
block
   type(tseries) :: divs
   real(dp), allocatable :: dy(:), dyr(:)
   divs = read_csv('data/ref/gaps_in_divs.csv')
   call pd_compute_distribution_yield(pc, divs%dates, divs%x, d, x, dy, dyr)
   call cmp('distribution yield instruments', d, x, 'dy_inst')
   call cmp('distribution yield total', d, reshape([dy, dyr], [size(dy), 2]), 'dy_total')
   call pd_compute_distribution_yield(pa, divs%dates, divs%x, d, x, dy, dyr, div_rolling_freq='QE', &
      div_rolling_period=4, start_date=tp0, end_date=tp1)
   call cmp('distribution yield QE instruments', d, x, 'dy2_inst')
   call cmp('distribution yield QE total', d, reshape([dy, dyr], [size(dy), 2]), 'dy2_total')
end block

! ---------------------------------------------------------------- df_to_equal_weight_allocation
e = read_csv('data/ref/gaps_in_panel.csv')
call df_to_equal_weight_allocation_dated(e%dates, e%x, d, x, freq='W-FRI')
call cmp('equal weight W-FRI', d, x, 'ew_wfri')
call df_to_equal_weight_allocation_dated(e%dates, e%x, d, x, freq='ME')
call cmp('equal weight ME', d, x, 'ew_me')
d2 = [parse_date('2019-12-25'), parse_date('2020-01-04'), parse_date('2020-02-15'), parse_date('2020-03-31'), &
   parse_date('2020-06-30')]
call df_to_equal_weight_allocation_dated(e%dates, e%x, d, x, index=d2)
call cmp('equal weight index', d, x, 'ew_index')

! ---------------------------------------------------------------- fx dated currency spells
call test_fx_spells()

call report('test_gaps')

contains

subroutine test_fx_spells()
type(tseries) :: s, r, fxp, hpanel
type(fx_rates_data_t) :: fx
type(fx_asset_returns_request_t) :: req, req0
type(fx_dated_returns_data_t), allocatable :: res(:)
integer :: sd(4), sd2(2)
character(len=ccy_len) :: sp(4, 4), sp2(2, 4)
s = read_csv('data/ref/fx_in_spots.csv')
r = read_csv('data/ref/fx_in_rates.csv')
fxp = read_csv('data/ref/fx_in_prices.csv')
hpanel = read_csv('data/ref/fx_in_hedge_panel.csv')
fx = fx_rates_data_new(s%dates, s%names, s%x, r%dates, r%names, r%x)
sd = [parse_date('2020-01-02'), parse_date('2020-06-13'), parse_date('2020-09-30'), parse_date('2021-03-17')]
sp(:, 1) = [character(len=ccy_len) :: 'EUR', 'GBP', '', 'EUR']
sp(:, 2) = [character(len=ccy_len) :: 'GBP', '', 'USD', '']
sp(:, 3) = [character(len=ccy_len) :: 'USD', 'USD', 'USD', 'USD']
sp(:, 4) = [character(len=ccy_len) :: 'JPY', '', 'CHF', 'JPY']
sd2 = [parse_date('2020-01-03'), parse_date('2020-11-21')]
sp2(:, 1) = [character(len=ccy_len) :: 'EUR', 'EUR']
sp2(:, 2) = [character(len=ccy_len) :: 'GBP', '']
sp2(:, 3) = [character(len=ccy_len) :: 'USD', 'USD']
sp2(:, 4) = [character(len=ccy_len) :: 'JPY', 'JPY']
req0%prices = fxp
req0%local_ccys = [character(len=ccy_len) :: 'EUR', 'GBP', 'USD', 'JPY']

req = req0
req%return_type = FX_REFERENCE_TOTAL; req%coordinate = COORD_SIMPLE; req%reference_ccy = 'USD'
req%hedge_ratio = 0.5_dp
res = compute_fx_returns_dated_ccys(fx, req, sd, sp, CURRENCY_CHANGES_MASK_BOUNDARY)
call cmp_fx('rt', res)

req = req0
req%return_type = FX_LOCAL_TOTAL; req%coordinate = COORD_LOG; req%frequency = 'W-FRI'
res = compute_fx_returns_dated_ccys(fx, req, sd, sp, CURRENCY_CHANGES_MASK_BOUNDARY)
call cmp_fx('lt_log_w', res)

req = req0
req%return_type = FX_LOCAL_EXCESS; req%coordinate = COORD_SIMPLE; req%diagnostics = .true.
req%zero_return_to_nan = .true.
res = compute_fx_returns_dated_ccys(fx, req, sd, sp, CURRENCY_CHANGES_MASK_BOUNDARY)
call cmp_fx('le_diag', res)

req = req0
req%return_type = FX_REFERENCE_EXCESS; req%coordinate = COORD_SIMPLE; req%reference_ccy = 'CHF'
req%hedge_panel = hpanel; req%diagnostics = .true.
req%has_normalization = .true.
req%normalization = fx_index_normalization_compounded('ME', initial_value=100.0_dp)
res = compute_fx_returns_dated_ccys(fx, req, sd, sp, CURRENCY_CHANGES_MASK_BOUNDARY)
call cmp_fx('re_hp', res)

req = req0
req%return_type = FX_LOCAL_EXCESS_TRANSLATED; req%coordinate = COORD_SIMPLE; req%reference_ccy = 'USD'
res = compute_fx_returns_dated_ccys(fx, req, sd, sp, CURRENCY_CHANGES_MASK_BOUNDARY)
call cmp_fx('let', res)

req = req0
req%return_type = FX_REFERENCE_TOTAL; req%coordinate = COORD_SIMPLE; req%reference_ccy = 'USD'
req%asset_hedge_ratios = [0.7_dp, 1.0_dp, 0.5_dp, 0.3_dp]
req%asset_frequencies = [character(len=16) :: 'ME', 'QE', 'ME', 'QE']
res = compute_fx_returns_dated_ccys(fx, req, sd, sp, CURRENCY_CHANGES_MASK_BOUNDARY)
call cmp_fx('freqs', res)

req = req0
req%return_type = FX_REFERENCE_TOTAL; req%coordinate = COORD_SIMPLE; req%reference_ccy = 'EUR'
req%hedge_ratio = 0.25_dp
res = compute_fx_returns_dated_ccys(fx, req, sd2, sp2)
call cmp_fx('reject_static', res)
call check_true('fx reject policy raises in Python', all(kv(kvf, 'reject_raises') == 1.0_dp))
end subroutine test_fx_spells

subroutine cmp_fx(name, res)
character(len=*), intent(in) :: name
type(fx_dated_returns_data_t), intent(in) :: res(:)
character(len=32) :: key
character(len=16) :: freqs(8)
integer :: u, n, i
open (newunit=u, file='data/ref/gaps_fx_cases.txt', status='old', action='read')
do
   read (u, *) key, n
   if (trim(key) == name) exit
end do
backspace (u)
read (u, *) key, n, freqs(1:n)
close (u)
call check_true('fx '//name//' cadences', n == size(res))
if (n /= size(res)) return
do i = 1, n
   call check_true('fx '//name//' cadence '//trim(freqs(i)), res(i)%data%frequency == freqs(i))
   call cmp('fx '//name//' values '//trim(freqs(i)), res(i)%data%values%dates, res(i)%data%values%x, &
      'fx_'//name//'_'//trim(freqs(i))//'_values')
   call cmp('fx '//name//' hedges '//trim(freqs(i)), res(i)%data%opening_hedge_ratios%dates, &
      res(i)%data%opening_hedge_ratios%x, 'fx_'//name//'_'//trim(freqs(i))//'_hedges')
   call cmp_ccys('fx '//name//' local_ccys '//trim(freqs(i)), res(i), &
      'data/ref/gaps_fx_'//name//'_'//trim(freqs(i))//'_ccys.txt')
   if (res(i)%data%has_diagnostics) then
      call cmp('fx '//name//' diag cash', res(i)%data%diag_cash%dates, res(i)%data%diag_cash%x, &
         'fx_'//name//'_'//trim(freqs(i))//'_diag_cash')
      if (allocated(res(i)%data%diag_spot%x)) then
         call cmp('fx '//name//' diag spot', res(i)%data%diag_spot%dates, res(i)%data%diag_spot%x, &
            'fx_'//name//'_'//trim(freqs(i))//'_diag_spot')
         call cmp('fx '//name//' diag hedge cost', res(i)%data%diag_hedge_cost%dates, &
            res(i)%data%diag_hedge_cost%x, 'fx_'//name//'_'//trim(freqs(i))//'_diag_hedge_cost')
      end if
   end if
   if (res(i)%data%has_synthetic_index) call cmp('fx '//name//' index', res(i)%data%synthetic_index%dates, &
      res(i)%data%synthetic_index%x, 'fx_'//name//'_'//trim(freqs(i))//'_index')
end do
end subroutine cmp_fx

subroutine cmp_ccys(name, res, file)
character(len=*), intent(in) :: name, file
type(fx_dated_returns_data_t), intent(in) :: res
character(len=10) :: ds
character(len=ccy_len), allocatable :: c(:)
integer :: u, t, na, ios
logical :: ok
na = size(res%local_ccys, 2)
allocate (c(na))
ok = .true.
open (newunit=u, file=file, status='old', action='read')
t = 0
do
   read (u, *, iostat=ios) ds, c
   if (ios /= 0) exit
   t = t + 1
   if (t > size(res%local_ccys, 1)) then
      ok = .false.; exit
   end if
   where (c == '-') c = ''
   if (parse_date(ds) /= res%data%values%dates(t) .or. any(c /= res%local_ccys(t, :))) ok = .false.
end do
close (u)
call check_true(name, ok .and. t == size(res%local_ccys, 1))
end subroutine cmp_ccys

subroutine cmp_split(name, sg, prefix, check_cols)
character(len=*), intent(in) :: name, prefix
type(split_group_t), intent(in) :: sg(:)
logical, intent(in) :: check_cols
character(len=group_len), allocatable :: gn(:), cn(:)
integer :: g, j
allocate (gn(size(sg)))
do g = 1, size(sg)
   gn(g) = sg(g)%name
end do
call cmp_names(name//' names', gn, prefix//'_names')
if (size(gn) /= size(names_of(prefix//'_names'))) return
do g = 1, size(sg)
   if (check_cols) then
      if (allocated(cn)) deallocate (cn)
      allocate (cn(size(sg(g)%cols)))
      do j = 1, size(cn)
         cn(j) = tickers(sg(g)%cols(j))
      end do
      call cmp_names(name//' cols '//trim(sg(g)%name), cn, prefix//'_cols_'//achar(iachar('0') + g - 1))
   end if
   call cmp(name//' '//trim(sg(g)%name), dw%dates, sg(g)%x, prefix//'_'//achar(iachar('0') + g - 1))
end do
end subroutine cmp_split

subroutine cmp(name, dates, got, file)
! compare a dated panel with data/ref/gaps_<file>.csv (dates and values)
character(len=*), intent(in) :: name, file
integer, intent(in) :: dates(:)
real(dp), intent(in) :: got(:, :)
type(tseries) :: ex
integer :: j
ex = read_csv('data/ref/gaps_'//file//'.csv')
if (size(ex%x, 2) /= size(got, 2) .or. size(ex%x, 1) /= size(got, 1)) then
   call check_true(name//' shape', .false.)
   write (*, *) 'shape got ', shape(got), ' expected ', shape(ex%x)
   return
end if
call check_true(name//' dates', all(dates == ex%dates))
do j = 1, size(ex%x, 2)
   call check_close_arr(name//' '//trim(ex%names(j)), got(:, j), ex%x(:, j))
end do
end subroutine cmp

subroutine cmp_te(name, t, key)
character(len=*), intent(in) :: name, key
type(tracking_error_table_t), intent(in) :: t
real(dp), allocatable :: ex(:), m(:, :)
ex = kv(kvf, key)
m = transpose(reshape(ex, [8, size(ex)/8]))
call check_close_arr(name//' total diff', t%total_diff, m(:, 1))
call check_close_arr(name//' IR', t%ir, m(:, 2))
call check_close_arr(name//' strategy perf', t%strategy_perf, m(:, 3))
call check_close_arr(name//' benchmark perf', t%benchmark_perf, m(:, 4))
call check_close_arr(name//' strategy turnover', t%strategy_turnover, m(:, 5))
call check_close_arr(name//' benchmark turnover', t%benchmark_turnover, m(:, 6))
call check_close_arr(name//' strategy cost', t%strategy_cost, m(:, 7))
call check_close_arr(name//' benchmark cost', t%benchmark_cost, m(:, 8))
end subroutine cmp_te

subroutine cmp_names(name, got, key)
character(len=*), intent(in) :: name, got(:), key
character(len=group_len), allocatable :: ex(:)
ex = names_of(key)
call check_true(name, size(ex) == size(got))
if (size(ex) /= size(got)) then
   write (*, *) 'got ', (trim(got(k))//' ', k=1, size(got))
   return
end if
call check_true(name//' order', all(ex == got))
if (.not. all(ex == got)) write (*, *) 'got ', (trim(got(k))//' ', k=1, size(got))
end subroutine cmp_names

function names_of(key) result(nm)
! read the record 'key n name1 ... namen' of the reference text file
character(len=*), intent(in) :: key
character(len=group_len), allocatable :: nm(:)
character(len=64) :: k2
integer :: u, n, ios
open (newunit=u, file=kvf, status='old', action='read')
do
   read (u, *, iostat=ios) k2, n
   if (ios /= 0) then
      close (u)
      allocate (nm(0))
      call check_true('missing reference record '//key, .false.)
      return
   end if
   if (trim(k2) == key) exit
end do
backspace (u)
allocate (nm(n))
read (u, *) k2, n, nm
close (u)
end function names_of

function kv(file, key) result(vals)
! read the record 'key n v1 ... vn' of a reference text file
character(len=*), intent(in) :: file, key
real(dp), allocatable :: vals(:)
character(len=64) :: k2
integer :: u, n, ios
open (newunit=u, file=file, status='old', action='read')
do
   read (u, *, iostat=ios) k2, n
   if (ios /= 0) then
      close (u)
      allocate (vals(0))
      call check_true('missing reference record '//key, .false.)
      return
   end if
   if (trim(k2) == key) exit
end do
backspace (u)
allocate (vals(n))
read (u, *) k2, n, vals
close (u)
end function kv

end program test_gaps
