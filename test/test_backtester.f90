! compares qis_backtester / qis_df_to_weights / qis_group_exposures with qis.backtest_model_portfolio,
! PortfolioData numerics, qis.utils.df_to_weights and group_exposures (python/ref_portfolio.py)
program test_backtester
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv
use qis_backtester
use qis_df_to_weights
use qis_group_exposures, only: group_len, resolve_group_partition, compute_lookthrough_exposures
use test_utils
implicit none
type(tseries) :: prices, rates, dw, cost_sched, carry, scores
type(portfolio_data_t) :: pd
real(dp), allocatable :: part(:, :), lt(:, :), avg(:, :), rp(:, :), mtm(:, :), tot(:, :), tr(:, :), &
   lw(:, :), w(:, :)
character(len=group_len), allocatable :: gnames(:)
character(len=8), parameter :: tickers(5) = ['SPY', 'TLT', 'GLD', 'HYG', 'EEM']
character(len=16), parameter :: groups(5) = [character(len=16) :: 'Equity', 'Bonds', 'Commodities', &
   'Credit', 'Equity']
integer, allocatable :: rdates(:)
character(len=1) :: key
integer :: icase
prices = read_csv('data/prices.csv')
rates = read_csv('data/rates.csv')
dw = read_csv('data/ref/portfolio_in_dated_weights.csv')
cost_sched = read_csv('data/ref/portfolio_in_cost_schedule.csv')
carry = read_csv('data/ref/portfolio_in_carry.csv')
allocate (lt(5, 2))
lt = nan()
lt(4, :) = [0.6_dp, 0.4_dp]
call resolve_group_partition(groups, part, gnames)
call check_true('partition groups', size(gnames) == 4 .and. gnames(1) == 'Equity' .and. gnames(4) == 'Credit')

do icase = 1, 4
   key = achar(iachar('a') + icase - 1)
   select case (key)
   case ('a')
      pd = backtest_model_portfolio(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], &
         rebalancing_freq='QE', ticker='port_a')
   case ('b')
      pd = backtest_model_portfolio(prices%dates, prices%x, [0.5_dp, 0.3_dp, 0.2_dp, nan(), nan()], &
         rebalancing_freq='ME', rebalancing_costs=0.001_dp, management_fee=0.01_dp, &
         funding_rate_dates=rates%dates, funding_rate=rates%x(:, 1), is_rebalanced_at_first_date=.true.)
   case ('c')
      pd = backtest_model_portfolio_dated(prices%dates, prices%x, dw%dates, dw%x, weight_implementation_lag=1, &
         rebalancing_costs_by_asset=[0.0002_dp, 0.0004_dp, 0.0006_dp, 0.0008_dp, 0.001_dp], &
         instruments_carry_dates=carry%dates, instruments_carry=carry%x, constant_trade_level=100.0_dp)
   case ('d')
      pd = backtest_model_portfolio(prices%dates, prices%x, [0.4_dp, 0.4_dp, 0.3_dp, 0.2_dp, 0.2_dp], &
         rebalancing_freq='W-FRI', rebalancing_costs_dates=cost_sched%dates, &
         rebalancing_costs_panel=cost_sched%x, initial_nav=1000.0_dp, funding_rate_dates=rates%dates, &
         funding_rate=rates%x(:, 1), management_fee=0.02_dp, is_rebalanced_at_first_date=.true.)
   end select
   call cmp('nav '//key, reshape(pd%nav, [size(pd%nav), 1]), 'bt_'//key//'_nav')
   call cmp('units '//key, pd%units, 'bt_'//key//'_units')
   call cmp('weights '//key, pd%weights, 'bt_'//key//'_weights')
   call cmp('pnl '//key, pd%instrument_pnl, 'bt_'//key//'_pnl')
   call cmp('costs '//key, pd%realized_costs, 'bt_'//key//'_costs')
   call cmp('is_rebalancing '//key, reshape(merge(1.0_dp, 0.0_dp, pd%is_rebalancing), &
      [size(pd%nav), 1]), 'bt_'//key//'_isreb')
   call cmp('net pnl '//key, get_instruments_pnl(pd, add_total=.true., is_net=.true.), 'pd_'//key//'_net_pnl')
   call cmp('net pnl ccy '//key, get_instruments_pnl(pd, is_net=.true., is_unit_based_traded_volume=.false., &
      is_compounded=.true.), 'pd_'//key//'_net_pnl_ccy')
   call check_close_arr('attribution '//key, get_performance_attribution(pd, add_total=.true.), &
      kv('data/ref/portfolio_bt.txt', 'attrib_'//key))
   call cmp('instrument navs '//key, get_instruments_navs(pd), 'pd_'//key//'_inst_navs')
   call cmp('costs table '//key, get_costs(pd, add_total=.true., roll_period=0), 'pd_'//key//'_costs')
   call cmp('costs agg roll '//key, get_costs(pd, is_agg=.true., roll_period=260), 'pd_'//key//'_costs_agg_roll')
   call cmp('costs grouped '//key, get_costs(pd, add_total=.true., roll_period=0, partition=part), &
      'pd_'//key//'_costs_grouped')
   call cmp('turnover '//key, get_turnover(pd, add_total=.true., roll_period=0), 'pd_'//key//'_turnover')
   call cmp('turnover agg roll '//key, get_turnover(pd, is_agg=.true., roll_period=260), &
      'pd_'//key//'_turnover_agg_roll')
   block
      real(dp), allocatable :: plt(:, :)
      character(len=group_len), allocatable :: ltn(:)
      call resolve_group_partition(groups, plt, ltn, lt, [character(len=8) :: 'Credit', 'Bonds'])
      call cmp('turnover lookthrough '//key, get_turnover(pd, add_total=.true., roll_period=0, partition=plt), &
         'pd_'//key//'_turnover_lt')
      call cmp('weights lookthrough '//key, get_weights(pd, partition=plt), 'pd_'//key//'_wlt')
   end block
   call cmp('weights grouped '//key, get_weights(pd, partition=part, add_total=.true.), 'pd_'//key//'_wgrouped')
   call cmp('cumulative attribution '//key, compute_cumulative_attribution(pd), 'pd_'//key//'_cumattr')
   call compute_portfolio_realized_pnl(pd, avg, rp, mtm, tot, tr)
   call cmp('realized pnl avg '//key, avg, 'pd_'//key//'_rp_avg')
   call cmp('realized pnl real '//key, rp, 'pd_'//key//'_rp_real')
   call cmp('realized pnl mtm '//key, mtm, 'pd_'//key//'_rp_mtm')
   call cmp('realized pnl total '//key, tot, 'pd_'//key//'_rp_total')
   call cmp('realized pnl trades '//key, tr, 'pd_'//key//'_rp_trades')
end do

! ---------------------------------------------------------------- df_to_weights
scores = read_csv('data/ref/portfolio_in_scores.csv')
call cmp('sum1 abs', df_to_weight_allocation_sum1(abs(scores%x)), 'w_sum1_abs')
call cmp('sum1 signed', df_to_weight_allocation_sum1(scores%x + 0.3_dp), 'w_sum1_signed')
call cmp('long only', df_to_long_only_allocation_sum1(scores%x), 'w_long_only')
call cmp('nans to one zero', df_nans_to_one_zero(scores%x), 'w_nans01')
call cmp('equal weight', df_to_equal_weight_allocation(scores%x), 'w_equal')
call cmp('mult vector', mult_df_columns_with_vector(scores%x, [1.0_dp, 2.0_dp, -0.5_dp, 0.7_dp, 1.5_dp]), 'w_mult')
call cmp('mult vector norm', mult_df_columns_with_vector(scores%x, [1.0_dp, 2.0_dp, -0.5_dp, 0.7_dp, 1.5_dp], &
   is_norm=.true.), 'w_mult_norm')
call cmp('mult vector norm fill', mult_df_columns_with_vector(scores%x, [1.0_dp, 2.0_dp, -0.5_dp, 0.7_dp, &
   1.5_dp], is_norm=.true., nan_fill_zero=.true.), 'w_mult_norm_fill')
call cmp('mult vector group', mult_df_columns_with_vector_group(scores%x, [1.0_dp, 2.0_dp, -0.5_dp, 0.7_dp, &
   1.5_dp], groups, is_norm=.true.), 'w_mult_group')
call cmp('top bottom', df_to_top_bottom_n_indicators(scores%x, num_top_assets=2), 'w_topbottom')
call cmp('top', df_to_top_bottom_n_indicators(scores%x, num_top_assets=2, is_top_and_bottom=.false.), 'w_top')
w = reshape(align_weights_to_columns([character(len=8) :: 'SPY', 'TLT', 'HYG', 'EEM'], &
   [0.3_dp, 0.2_dp, 0.2_dp, 0.2_dp], tickers), [1, 5])
call check_true('align weights', is_nan(w(1, 3)) .and. w(1, 4) == 0.2_dp)
call generate_static_weights_schedule(prices%dates, prices%x, w(1, :), rdates, lw, rebalancing_freq='QE')
call cmp_dated('static schedule', rdates, lw, 'w_static_sched')
call generate_static_weights_schedule(prices%dates, prices%x, [0.3_dp, 0.2_dp, 0.1_dp, 0.2_dp, 0.2_dp], rdates, &
   lw, rebalancing_freq='YE', is_preserve_total_exposure=.false., include_start_date=.false.)
call cmp_dated('static schedule 2', rdates, lw, 'w_static_sched2')
call generate_static_weights_schedule(prices%dates, prices%x, [0.3_dp, 0.2_dp, 0.1_dp, 0.2_dp, 0.2_dp], rdates, &
   lw, rebalancing_freq='YE', is_rescale_to_live_universe=.false.)
call cmp_dated('static schedule 3', rdates, lw, 'w_static_sched3')
block
   real(dp), allocatable :: plt(:, :)
   character(len=group_len), allocatable :: ltn(:)
   call resolve_group_partition(groups, plt, ltn, lt, [character(len=8) :: 'Credit', 'Bonds'])
   call cmp('lookthrough exposures', compute_lookthrough_exposures(dw%x, plt), 'lt_exposures')
end block
call report('test_backtester')

contains

subroutine cmp(name, got, file)
character(len=*), intent(in) :: name, file
real(dp), intent(in) :: got(:, :)
type(tseries) :: e
integer :: j
e = read_csv('data/ref/portfolio_'//file//'.csv')
if (size(e%x, 2) /= size(got, 2) .or. size(e%x, 1) /= size(got, 1)) then
   call check_true(name//' shape', .false.)
   write (*, *) 'shape got ', shape(got), ' expected ', shape(e%x)
   return
end if
do j = 1, size(e%x, 2)
   call check_close_arr(name//' '//trim(e%names(j)), got(:, j), e%x(:, j))
end do
end subroutine cmp

subroutine cmp_dated(name, dates, got, file)
character(len=*), intent(in) :: name, file
integer, intent(in) :: dates(:)
real(dp), intent(in) :: got(:, :)
type(tseries) :: e
e = read_csv('data/ref/portfolio_'//file//'.csv')
call check_true(name//' dates', size(dates) == size(e%dates))
if (size(dates) /= size(e%dates)) return
call check_true(name//' dates equal', all(dates == e%dates))
call cmp(name, got, file)
end subroutine cmp_dated

function kv(file, key) result(v)
! read the record 'key n v1 ... vn' of a reference text file
character(len=*), intent(in) :: file, key
real(dp), allocatable :: v(:)
character(len=64) :: k
integer :: u, n, ios
open (newunit=u, file=file, status='old', action='read')
do
   read (u, *, iostat=ios) k, n
   if (ios /= 0) then
      close (u)
      allocate (v(0))
      call check_true('missing reference record '//key, .false.)
      return
   end if
   if (trim(k) == key) exit
end do
backspace (u)
allocate (v(n))
read (u, *) k, n, v
close (u)
end function kv

end program test_backtester
