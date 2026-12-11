! compares qis_returns with reference output of qis.perfstats.returns (python/ref_returns.py)
program test_returns
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv
use qis_returns
use test_utils
implicit none
type(tseries) :: prices, rates, r, t, w
real(dp), allocatable :: v(:), x(:, :)
real(dp) :: row(7), pr(5)
type(returns_dict_t) :: d
integer :: iu, j, n
logical, allocatable :: ok(:)
prices = read_csv('data/prices.csv')
rates = read_csv('data/rates.csv')
n = size(prices%dates)

r = to_returns(prices, return_type=RT_RELATIVE)
call cmp('to_returns relative', r, 'ret_rel.csv')
call cmp('to_returns log', to_returns(prices, is_log_returns=.true.), 'ret_log.csv')
call cmp('to_returns diff no fill', to_returns(prices, return_type=RT_DIFFERENCE, &
   ffill_nans=.false.), 'ret_diff_nofill.csv')
call cmp('to_returns ME', to_returns(prices, freq='ME'), 'ret_me.csv')
call cmp('to_returns W-FRI log', to_returns(prices, freq='W-FRI', is_log_returns=.true., &
   drop_first=.true.), 'ret_wfri_log.csv')
call cmp('to_returns QE end', to_returns(prices, freq='QE', include_end_date=.true., &
   is_first_zero=.true.), 'ret_qe_end.csv')
t = r; t%x = returns_to_nav(r%x)
call cmp('returns_to_nav', t, 'nav0.csv')
t%x = returns_to_nav(r%x, init_period=1, constant_trade_level=.true.)
call cmp('returns_to_nav ctl', t, 'nav1_ctl.csv')
t%x = returns_to_nav(log(1.0_dp + r%x), is_log_returns=.true., init_value=[100.0_dp])
call cmp('returns_to_nav log init', t, 'nav_log_init.csv')
call cmp('returns_to_nav ME', returns_to_nav_ts(r, freq='ME'), 'nav_me.csv')

open (newunit=iu, file='data/ref/returns_scalars.txt', status='old')
read (iu, *) pr
call check_close_arr('total_return', compute_total_return(prices%dates, prices%x), pr)
read (iu, *) pr
call check_close_arr('pa_return', compute_pa_return(prices%dates, prices%x), pr)
read (iu, *) pr
call check_close_arr('pa_return <1y', compute_pa_return(prices%dates(1:200), &
   prices%x(1:200, :), annualize_less_1y=.true.), pr)
do j = 1, 5
   read (iu, *) row
   ok = .not. is_nan(prices%x(:, j))
   d = compute_returns_dict(pack(prices%dates, ok), pack(prices%x(:, j), ok), &
      rates%dates, rates%x(:, 1))
   call check_close_arr('returns_dict '//trim(prices%names(j)), [d%total_return, d%pa_return, &
      d%pa_excess_return, d%an_log_return, d%an_log_excess_return, d%nav1, d%num_years], row)
end do
read (iu, *) pr
do j = 1, 5
   v = r%x(1:30, j)
   call check_close('estimate_vol 30', estimate_vol(v), pr(j))
end do
read (iu, *) pr
do j = 1, 5
   call check_close('estimate_vol 15', estimate_vol(r%x(1:15, j)), pr(j))
end do
read (iu, *) row(1)
call check_close('implied_leverage', implied_leverage(2*r%x(:, 1) - 0.0001_dp, r%x(:, 1)), &
   row(1), 1.0e-8_dp)
close (iu)

t = r; t%x = compute_excess_returns(r%dates, r%x, rates%dates, rates%x(:, 1))
call cmp('excess returns', t, 'excess.csv')
call cmp('sampled vols ME', compute_sampled_vols(prices, freq_vol='ME'), 'svol_me.csv')
call cmp('sampled vols QE W-FRI', compute_sampled_vols(prices, freq_vol='QE', &
   freq_return='W-FRI'), 'svol_qe_wfri.csv')
t = prices; t%x = compute_net_navs_ex_perf_man_fees(prices%dates, prices%x, man_fee=0.02_dp, &
   perf_fee=0.2_dp, perf_fee_frequency='QE')
call cmp('net navs fees', t, 'net_navs.csv')
t = r; t%x = lever_returns(r%dates, r%x, 1.5_dp, periods_per_year=252, rate_dates=rates%dates, &
   rates=rates%x(:, 1))
call cmp('lever_returns', t, 'lever.csv')
t = r; t%x = delever_returns(r%dates, r%x, 0.5_dp, financing_rate=0.03_dp, periods_per_year=252)
call cmp('delever_returns', t, 'delever.csv')
w = r
do j = 1, n
   w%x(j, :) = [0.3_dp, 0.2_dp, 0.2_dp, 0.2_dp, 0.1_dp]
   if (mod(j - 1, 7) == 0) w%x(j, :) = w%x(j, :)*1.1_dp
end do
t = r; t%x = reshape(to_portfolio_returns(w%x, r%x), [n, 1]); t%names = ['portfolios']
call cmp('to_portfolio_returns', t, 'port_ret.csv')
x = r%x
x(2:, :) = r%x(2:, :)*w%x(1:n - 1, :)
x(1, :) = nan()
t%x = reshape(portfolio_returns_to_nav(x), [n, 1])
call cmp('portfolio_returns_to_nav', t, 'port_nav.csv')
call cmp('to_quarterly_returns', to_quarterly_returns(r), 'quarterly.csv')
x = r%x
where (is_nan(x)) x = 0.0_dp
v = to_portfolio_returns(w%x, x)
x = returns_to_nav(reshape(v, [n, 1]))
t = prices; t%x = adjust_component_navs_to_portfolio(prices%dates, x(:, 1), prices%x(:, 1:2))
t%names = prices%names(1:2); t%x = t%x(:, 1:2)
call cmp('adjust_component_navs', t, 'adj_components.csv')
t%x = reshape(long_short_to_relative_nav(prices%x(:, 1), prices%x(:, 2)), [n, 1])
call cmp('long_short_to_relative_nav', t, 'long_short.csv')
call cmp('get_excess_returns_nav', get_excess_returns_nav(prices, rates%dates, rates%x(:, 1), &
   freq='B'), 'excess_nav.csv')
call report('test_returns')

contains

subroutine cmp(name, got, file)
character(len=*), intent(in) :: name, file
type(tseries), intent(in) :: got
type(tseries) :: e
integer :: jj
e = read_csv('data/ref/'//file)
call check_true(name//' dates', size(e%dates) == size(got%dates))
if (size(e%dates) /= size(got%dates)) then
   print *, name, ' rows ', size(got%dates), ' expected ', size(e%dates)
   return
end if
call check_true(name//' date values', all(e%dates == got%dates))
do jj = 1, size(e%x, 2)
   call check_close_arr(name//' '//trim(e%names(jj)), got%x(:, jj), e%x(:, jj), 1.0e-10_dp)
end do
end subroutine cmp

end program test_returns
