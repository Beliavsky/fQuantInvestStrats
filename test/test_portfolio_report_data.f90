! compares qis_portfolio_report_data with the PortfolioData / MultiPortfolioData methods behind the
! optional strategy / strategy-vs-benchmark factsheet pages (python/ref_portfolio_report_data.py)
program test_portfolio_report_data
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv
use qis_backtester, only: portfolio_data_t, backtest_model_portfolio, backtest_model_portfolio_dated
use qis_df_to_weights, only: generate_static_weights_schedule
use qis_group_exposures, only: group_len, resolve_group_partition, sorted_labels
use qis_ewm_covar_risk, only: group_name_len
use qis_brinson, only: brinson_t
use qis_regime_classifier, only: RC_RETURNS_QUANTILES, RC_VOLS_QUANTILES
use qis_portfolio_report_data
use test_utils
implicit none
real(dp), parameter :: tol = 1.0e-10_dp
integer, parameter :: maxrec = 4000
character(len=64) :: rkeys(maxrec)
integer :: roff(maxrec), rlen(maxrec), nrec = 0
real(dp), allocatable :: pool(:)
character(len=64) :: skeys(maxrec)
character(len=:), allocatable :: slines(:)
integer :: nsrec = 0

type(tseries) :: prices
type(portfolio_data_t) :: P, B, G, C
real(dp), allocatable :: part(:, :), part1(:, :), psub(:, :), lw(:, :)
character(len=group_len), allocatable :: gn(:), gn1(:), gsub(:)
character(len=16), parameter :: labels(5) = [character(len=16) :: 'Equities', 'Bonds', 'Commodities', &
   'Bonds', 'Equities']
character(len=16), parameter :: sublabels(5) = [character(len=16) :: 'US equities', 'Treasuries', 'Gold', &
   'Credit', 'EM equities']
character(len=8), parameter :: tickers(5) = ['SPY', 'TLT', 'GLD', 'HYG', 'EEM']
integer, allocatable :: rdates(:)
integer :: y0, y1
character(len=1) :: pt
integer :: ip

call load_refs()
prices = read_csv('data/prices.csv')
P = backtest_model_portfolio(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], &
   rebalancing_freq='QE', ticker='Portfolio')
B = backtest_model_portfolio(prices%dates, prices%x, [0.5_dp, 0.3_dp, 0.2_dp, 0.0_dp, 0.0_dp], &
   rebalancing_freq='ME', ticker='Benchmark60/40')
call generate_static_weights_schedule(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], &
   rdates, lw, rebalancing_freq='QE')
G = backtest_model_portfolio_dated(prices%dates, prices%x, rdates, lw, ticker='Portfolio')
C = backtest_model_portfolio(prices%dates, prices%x, [0.3_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.1_dp], &
   rebalancing_freq='ME', rebalancing_costs=0.001_dp, ticker='PortfolioC')
! groups as the factsheets see them (group_data passed as a keyword): sorted labels
call resolve_group_partition(labels, part, gn, group_order=sorted_labels(labels))
call resolve_group_partition(sublabels, psub, gsub, group_order=sorted_labels(sublabels))
! groups set on the portfolios: first-seen order
call resolve_group_partition(labels, part1, gn1)
y0 = parse_date('2023-12-31')
y1 = parse_date('2024-12-31')

call test_group_navs()
call test_long_short()
call test_cum_pnls()
call test_var()
call test_tails()
call test_attribution()
call test_vols_regimes()
call test_multi()
call test_brinson()
call cross_check_factsheet()
call report('test_portfolio_report_data')

contains

! ---------------------------------------------------------------- reference access

subroutine load_refs()
character(len=64) :: k
integer :: u, n, ios, total
real(dp), allocatable :: v(:)
character(len=40000) :: line
integer :: i
allocate (pool(0))
total = 0
open (newunit=u, file='data/ref/portfolio_report_data.txt', status='old', action='read')
do
   read (u, *, iostat=ios) k, n
   if (ios /= 0) exit
   backspace (u)
   allocate (v(n))
   read (u, *) k, n, v
   nrec = nrec + 1
   rkeys(nrec) = k
   roff(nrec) = total
   rlen(nrec) = n
   pool = [pool, v]
   total = total + n
   deallocate (v)
end do
close (u)
allocate (character(len=40000) :: slines(maxrec))
open (newunit=u, file='data/ref/portfolio_report_data_str.txt', status='old', action='read')
do
   read (u, '(a)', iostat=ios) line
   if (ios /= 0) exit
   i = index(line, achar(9))
   nsrec = nsrec + 1
   skeys(nsrec) = line(1:i - 1)
   slines(nsrec) = line(i + 1:)
end do
close (u)
end subroutine load_refs

function kv(key) result(v)
character(len=*), intent(in) :: key
real(dp), allocatable :: v(:)
integer :: i
do i = 1, nrec
   if (rkeys(i) == key) then
      v = pool(roff(i) + 1:roff(i) + rlen(i))
      return
   end if
end do
allocate (v(0))
call check_true('missing reference record '//key, .false.)
end function kv

function ks(key) result(names)
! the tab-separated names of a string record ('\n' restored to a line break)
character(len=*), intent(in) :: key
character(len=prd_name_len), allocatable :: names(:)
character(len=prd_name_len), allocatable :: tmp(:)
character(len=:), allocatable :: s
integer :: i, j, k
allocate (names(0))
do i = 1, nsrec
   if (skeys(i) == key) then
      s = trim(slines(i))//achar(9)
      do
         j = index(s, achar(9))
         if (j == 0) exit
         allocate (tmp(size(names) + 1))
         tmp(1:size(names)) = names
         tmp(size(tmp)) = s(1:j - 1)
         call move_alloc(tmp, names)
         s = s(j + 1:)
         if (len(s) == 0) exit
      end do
      do j = 1, size(names)
         k = index(names(j), '\n')
         if (k > 0) names(j) = names(j)(1:k - 1)//new_line('a')//names(j)(k + 2:)
      end do
      return
   end if
end do
call check_true('missing string record '//key, .false.)
end function ks

subroutine cmp_frame(name, key, dates, x, names)
character(len=*), intent(in) :: name, key
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in), optional :: names(:)
real(dp), allocatable :: d(:), sh(:)
sh = kv(key//'_shape')
d = kv(key//'_d')
if (size(sh) /= 2) return
if (nint(sh(1)) /= size(x, 1) .or. nint(sh(2)) /= size(x, 2)) then
   call check_true(name//' shape', .false.)
   write (*, *) name, ' shape got ', shape(x), ' expected ', nint(sh)
   return
end if
call check_true(name//' dates', all(nint(d) == dates))
call check_rel(name, reshape(x, [size(x)]), kv(key), tol)
if (present(names)) call cmp_names(name//' names', names, key)
end subroutine cmp_frame

subroutine cmp_names(name, names, key)
character(len=*), intent(in) :: name, names(:), key
character(len=prd_name_len), allocatable :: e(:)
integer :: i
logical :: ok
e = ks(key)
ok = size(e) == size(names)
if (ok) then
   do i = 1, size(e)
      if (trim(e(i)) /= trim(names(i))) ok = .false.
   end do
end if
call check_true(name, ok)
if (.not. ok) then
   write (*, *) '  got:      ', (trim(names(i))//' | ', i=1, size(names))
   write (*, *) '  expected: ', (trim(e(i))//' | ', i=1, size(e))
end if
end subroutine cmp_names

subroutine check_rel(name, got, expected, rtol)
! relative check |got - expected| <= rtol |expected| + 1e-15 (NaN must match)
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:), expected(:), rtol
integer :: i, nbad
ncheck = ncheck + 1
if (size(got) /= size(expected)) then
   nfail = nfail + 1
   write (*, "('FAIL ',a,': size ',i0,' expected ',i0)") name, size(got), size(expected)
   return
end if
nbad = 0
do i = 1, size(got)
   if (is_nan(got(i)) .and. is_nan(expected(i))) cycle
   if ((is_nan(got(i)) .neqv. is_nan(expected(i))) .or. &
       abs(got(i) - expected(i)) > rtol*abs(expected(i)) + 1.0e-15_dp) then
      nbad = nbad + 1
      if (nbad <= 3) write (*, "('FAIL ',a,'(',i0,'): got ',es24.16,' expected ',es24.16)") &
         name, i, got(i), expected(i)
   end if
end do
if (nbad > 0) nfail = nfail + 1
end subroutine check_rel

integer function sdate(p)
character(len=1), intent(in) :: p
sdate = -1000000
if (p == 'y') sdate = y0
end function sdate

integer function edate(p)
character(len=1), intent(in) :: p
edate = 1000000
if (p == 'y') edate = y1
end function edate

function inst_names(idx) result(n)
integer, intent(in) :: idx(:)
character(len=8) :: n(size(idx))
integer :: i
do i = 1, size(idx)
   n(i) = tickers(idx(i))
end do
end function inst_names

! ---------------------------------------------------------------- 1. group navs

subroutine test_group_navs()
integer, allocatable :: d(:)
real(dp), allocatable :: x(:, :)
character(len=group_len), allocatable :: nm(:)
call prd_get_group_navs(P, part, gn, d, x, nm)
call cmp_frame('group navs Pf', 'gnav_Pf', d, x, nm)
do ip = 1, 2
   pt = merge('f', 'y', ip == 1)
   call prd_get_group_navs(P, part, gn, d, x, nm, start_date=sdate(pt), end_date=edate(pt))
   call cmp_frame('group navs P'//pt, 'gnav_P'//pt, d, x, nm)
   call prd_get_group_navs(P, part, gn, d, x, nm, is_add_group_total=.true., start_date=sdate(pt), &
      end_date=edate(pt))
   call cmp_frame('group navs total P'//pt, 'gnavt_P'//pt, d, x, nm)
   call prd_get_total_nav_with_group_navs(P, part, gn, d, x, nm, start_date=sdate(pt), end_date=edate(pt))
   call cmp_frame('total nav with group navs P'//pt, 'tgnav_P'//pt, d, x, nm)
end do
call prd_get_group_navs(G, psub, gsub, d, x, nm, constant_trade_level=.true., is_add_group_total=.true., &
   start_date=y0, end_date=y1)
call cmp_frame('group navs ctl G', 'gnavc_Gy', d, x, nm)
end subroutine test_group_navs

! ---------------------------------------------------------------- 2. / 3.

subroutine cmp_grouped(name, key, d, agg, by_inst, members, nm)
character(len=*), intent(in) :: name, key
integer, intent(in) :: d(:)
real(dp), intent(in) :: agg(:, :, :), by_inst(:, :, :)
logical, intent(in) :: members(:, :)
character(len=*), intent(in) :: nm(:)
integer :: g
character(len=8) :: gs
integer, allocatable :: cols(:)
call cmp_names(name//' groups', nm, key//'_groups')
do g = 1, size(nm)
   write (gs, "(i0)") g
   call cmp_frame(name//' agg '//trim(nm(g)), key//'_agg'//trim(gs), d, agg(:, :, g), LS_COLUMNS)
   cols = pack([1, 2, 3, 4, 5], members(:, g))
   call cmp_frame(name//' inst '//trim(nm(g)), key//'_inst'//trim(gs), d, by_inst(:, cols, g), &
      inst_names(cols))
end do
end subroutine cmp_grouped

subroutine test_long_short()
integer, allocatable :: d(:)
real(dp), allocatable :: agg(:, :, :), bi(:, :, :)
logical, allocatable :: mem(:, :)
character(len=group_len), allocatable :: nm(:)
call prd_get_grouped_long_short_weights(G, part, gn, d, agg, bi, mem, nm)
call cmp_grouped('ls weights Gf', 'lsw_Gf', d, agg, bi, mem, nm)
call prd_get_grouped_long_short_weights(G, part, gn, d, agg, bi, mem, nm, weights_freq='', &
   total_column='Total', start_date=y0, end_date=y1)
call cmp_grouped('ls weights Gy', 'lsw_Gy', d, agg, bi, mem, nm)
call prd_get_grouped_long_short_weights(P, part, gn, d, agg, bi, mem, nm, weights_freq='W-WED', &
   total_column='Total')
call cmp_grouped('ls weights Pf', 'lsw_Pf', d, agg, bi, mem, nm)
! compact_groups: unchanged up to 10 groups, collapsed to the Total group beyond
call prd_compact_groups(agg, bi, mem, nm)
call check_true('compact groups unchanged', size(nm) == 4)
call prd_compact_groups(agg, bi, mem, nm, max_groups=2)
call check_true('compact groups collapsed', size(nm) == 1 .and. nm(1) == 'All instruments (3 groups)' &
   .and. all(mem(:, 1)))
call cmp_frame('compact groups total', 'lsw_Pf_agg1', d, agg(:, :, 1))
end subroutine test_long_short

subroutine test_cum_pnls()
integer, allocatable :: d(:)
real(dp), allocatable :: agg(:, :, :), bi(:, :, :)
logical, allocatable :: mem(:, :)
character(len=group_len), allocatable :: nm(:)
call prd_get_grouped_cum_pnls(P, part, gn, d, agg, bi, mem, nm)
call cmp_grouped('cum pnls Pf', 'cpnl_Pf', d, agg, bi, mem, nm)
call prd_get_grouped_cum_pnls(G, part, gn, d, agg, bi, mem, nm, start_date=y0, end_date=y1)
call cmp_grouped('cum pnls Gy', 'cpnl_Gy', d, agg, bi, mem, nm)
end subroutine test_cum_pnls

! ---------------------------------------------------------------- 4. VaR

subroutine test_var()
integer, allocatable :: d(:)
real(dp), allocatable :: pv(:, :), iv(:, :)
character(len=group_name_len), allocatable :: vn(:)
integer :: k
character(len=1) :: name
do k = 1, 2
   name = merge('G', 'P', k == 1)
   do ip = 1, 2
      pt = merge('f', 'y', ip == 1)
      if (k == 1) then
         call var_case(G, name, .false.)
         call var_case(G, name, .true.)
      else
         call var_case(P, name, .false.)
         call var_case(P, name, .true.)
      end if
   end do
end do
call prd_compute_portfolio_vars(G, psub, gsub, d, pv, vn, iv, is_correlated=.false., vol_span=20.0_dp)
call cmp_frame('var sub indep', 'var_Gsub_i', d, pv, vn)
call prd_compute_portfolio_vars(G, psub, gsub, d, pv, vn, iv, is_correlated=.true., vol_span=20.0_dp)
call cmp_frame('var sub corr', 'var_Gsub_c', d, pv, vn)
end subroutine test_var

   subroutine var_case(pp, name, is_corr)
   type(portfolio_data_t), intent(in) :: pp
   character(len=*), intent(in) :: name
   logical, intent(in) :: is_corr
   character(len=:), allocatable :: key
   integer, allocatable :: d(:)
   real(dp), allocatable :: pv(:, :), iv(:, :), vals(:)
   character(len=group_name_len), allocatable :: vn(:)
   integer :: per(2)
   character(len=1) :: ck
   integer, allocatable :: sd(:)
   real(dp), allocatable :: sh(:, :)
   character(len=group_name_len), allocatable :: sn(:)
   ck = merge('c', 'i', is_corr)
   key = name//pt//'_'//ck
   call prd_compute_portfolio_vars(pp, part, gn, d, pv, vn, iv, is_correlated=is_corr, &
      start_date=sdate(pt), end_date=edate(pt))
   call cmp_frame('var '//key, 'var_'//key, d, pv, vn)
   if (.not. is_corr) call cmp_frame('instrument var '//key, 'ivar_'//key, d, iv)
   call prd_current_var(pp, part, gn, vals, vn, per, snapshot_period=SNAPSHOT_LAST, is_grouped=.true., &
      is_correlated=is_corr, start_date=sdate(pt), end_date=edate(pt))
   call check_rel('current var last '//key, vals, kv('cvar_'//key//'_last'), tol)
   call cmp_names('current var names '//key, vn, 'cvar_'//key//'_last')
   call check_true('current var date '//key, per(2) == d(size(d)) .and. per(1) == d(1))
   call prd_current_var(pp, part, gn, vals, vn, per, snapshot_period=SNAPSHOT_MAX, is_grouped=.true., &
      is_correlated=is_corr, start_date=sdate(pt), end_date=edate(pt))
   call check_rel('current var max '//key, vals, kv('cvar_'//key//'_max'), tol)
   call prd_current_var(pp, part, gn, vals, vn, per, snapshot_period=SNAPSHOT_AVG, is_grouped=.true., &
      is_correlated=is_corr, start_date=sdate(pt), end_date=edate(pt))
   call check_rel('current var avg '//key, vals, kv('cvar_'//key//'_avg'), tol)
   if (.not. is_corr) then
      call prd_current_var(pp, part, gn, vals, vn, per, snapshot_period=SNAPSHOT_LAST, &
         is_correlated=.false., start_date=sdate(pt), end_date=edate(pt))
      call check_rel('instrument current var last '//key, vals, kv('cvar_'//name//pt//'_inst_last'), tol)
      call prd_current_var(pp, part, gn, vals, vn, per, snapshot_period=SNAPSHOT_MAX, &
         is_correlated=.false., start_date=sdate(pt), end_date=edate(pt))
      call check_rel('instrument current var max '//key, vals, kv('cvar_'//name//pt//'_inst_max'), tol)
      call prd_var_stack(pp, part, gn, sd, sh, sn, is_grouped=.false., is_correlated=.false., &
         start_date=sdate(pt), end_date=edate(pt))
      call cmp_frame('instrument var stack '//key, 'vstacki_'//name//pt, sd, sh)
   end if
   call prd_var_stack(pp, part, gn, sd, sh, sn, is_correlated=is_corr, start_date=sdate(pt), &
      end_date=edate(pt))
   call cmp_frame('var stack '//key, 'vstack_'//key, sd, sh, sn)
   end subroutine var_case

! ---------------------------------------------------------------- 5. / 6.

subroutine test_tails()
real(dp), allocatable :: r(:)
integer, allocatable :: d(:), idx(:)
call prd_best_worst_returns(G, 10, r, d)
call bw_check('Gf', r, d)
call prd_best_worst_returns(G, 10, r, d, start_date=y0, end_date=y1)
call bw_check('Gy', r, d)
call prd_best_worst_returns(P, 5, r, d)
call bw_check('Pf', r, d)
call prd_contributors(G, r, idx, num_assets=2)
call contrib_check('Gf2', r, idx)
call prd_contributors(G, r, idx, num_assets=2, start_date=y0, end_date=y1)
call contrib_check('Gy2', r, idx)
call prd_contributors(G, r, idx, num_assets=10)
call contrib_check('Gf10', r, idx)
call prd_contributors(P, r, idx, num_assets=1, start_date=y0, end_date=y1)
call contrib_check('Py1', r, idx)
end subroutine test_tails

   subroutine bw_check(key, r, d)
   character(len=*), intent(in) :: key
   real(dp), intent(in) :: r(:)
   integer, intent(in) :: d(:)
   character(len=prd_name_len), allocatable :: lab(:)
   integer :: i
   logical :: ok
   call check_rel('best worst '//key, r, kv('bw_'//key), tol)
   call check_true('best worst dates '//key, size(d) == size(kv('bw_'//key//'_d')))
   if (size(d) /= size(kv('bw_'//key//'_d'))) return
   call check_true('best worst dates equal '//key, all(d == nint(kv('bw_'//key//'_d'))))
   lab = ks('bw_'//key)
   ok = size(lab) == size(d)
   if (ok) then
      do i = 1, size(d)
         if (prd_date_label(d(i)) /= trim(lab(i))) ok = .false.
      end do
   end if
   call check_true('best worst labels '//key, ok)
   end subroutine bw_check

   subroutine contrib_check(key, r, idx)
   character(len=*), intent(in) :: key
   real(dp), intent(in) :: r(:)
   integer, intent(in) :: idx(:)
   call check_rel('contributors '//key, r, kv('contrib_'//key), tol)
   call cmp_names('contributors names '//key, inst_names(idx), 'contrib_'//key)
   end subroutine contrib_check

! ---------------------------------------------------------------- 7. attribution

subroutine test_attribution()
real(dp), allocatable :: v(:)
integer :: k
character(len=1) :: name
do k = 1, 3
   name = 'PGC'(k:k)
   do ip = 1, 2
      pt = merge('f', 'y', ip == 1)
      select case (name)
      case ('P')
         call prd_get_performance_attribution_data(P, AM_TURNOVER, v, start_date=sdate(pt), end_date=edate(pt))
      case ('G')
         call prd_get_performance_attribution_data(G, AM_TURNOVER, v, start_date=sdate(pt), end_date=edate(pt))
      case ('C')
         call prd_get_performance_attribution_data(C, AM_TURNOVER, v, start_date=sdate(pt), end_date=edate(pt))
      end select
      call check_rel('turnover attribution '//name//pt, v, kv('attr_turn_'//name//pt), tol)
      select case (name)
      case ('P')
         call prd_get_performance_attribution_data(P, AM_COSTS, v, start_date=sdate(pt), end_date=edate(pt))
      case ('G')
         call prd_get_performance_attribution_data(G, AM_COSTS, v, start_date=sdate(pt), end_date=edate(pt))
      case ('C')
         call prd_get_performance_attribution_data(C, AM_COSTS, v, start_date=sdate(pt), end_date=edate(pt))
      end select
      call check_rel('costs attribution '//name//pt, v, kv('attr_cost_'//name//pt), tol)
   end do
end do
call prd_get_performance_attribution_data(G, AM_VOL_ADJUSTED_TURNOVER, v)
call check_rel('vol adjusted turnover Gf', v, kv('attr_vturn_Gf'), tol)
call prd_get_performance_attribution_data(G, AM_VOL_ADJUSTED_TURNOVER, v, start_date=y0, end_date=y1)
call check_rel('vol adjusted turnover Gy', v, kv('attr_vturn_Gy'), tol)
end subroutine test_attribution

! ---------------------------------------------------------------- 8. / 9.

subroutine test_vols_regimes()
integer, allocatable :: d(:), rid(:)
real(dp), allocatable :: x(:, :)
character(len=group_len) :: nm2(2)
type(tseries) :: sr
call prd_compute_portfolio_vol(G, d, x, nm2)
call cmp_frame('portfolio vols Gf', 'pvol_Gf', d, x, nm2)
call prd_compute_portfolio_vol(G, d, x, nm2, freq='W-WED', span=13, start_date=y0, end_date=y1)
call cmp_frame('portfolio vols Gy', 'pvol_Gy', d, x, nm2)
call prd_vol_regimes_data(G, prices%dates, prices%x(:, 1), 'SPY', sr, rid, partition=part, group_names=gn)
call cmp_frame('regimes returns quantiles', 'regime_rq_f', sr%dates, sr%x, sr%names)
call check_rel('regime ids returns quantiles', real(rid, dp), kv('regime_rq_f_ids'), 0.0_dp)
call prd_vol_regimes_data(G, prices%dates, prices%x(:, 1), 'SPY', sr, rid, partition=part, group_names=gn, &
   regime_classifier=RC_VOLS_QUANTILES)
call cmp_frame('regimes vols quantiles', 'regime_vq_f', sr%dates, sr%x, sr%names)
call check_rel('regime ids vols quantiles', real(rid, dp), kv('regime_vq_f_ids'), 0.0_dp)
call prd_vol_regimes_data(G, prices%dates, prices%x(:, 1), 'SPY', sr, rid, is_grouped=.false., &
   start_date=y0, end_date=y1)
call cmp_frame('regimes ungrouped 2024', 'regime_rq_y', sr%dates, sr%x, sr%names)
call check_rel('regime ids ungrouped 2024', real(rid, dp), kv('regime_rq_y_ids'), 0.0_dp)
end subroutine test_vols_regimes

! ---------------------------------------------------------------- 10.

subroutine test_multi()
integer, allocatable :: sd(:), bd(:)
real(dp), allocatable :: sx(:, :), bx(:, :), avg(:, :), cur(:, :)
integer :: k, base, last
character(len=2) :: mk
type(portfolio_data_t) :: s
type(portfolio_data_t) :: pair(2)
do k = 1, 2
   if (k == 1) then
      s = P; mk = 'PB'
   else
      s = G; mk = 'GB'
   end if
   do ip = 1, 2
      pt = merge('f', 'y', ip == 1)
      call prd_get_aligned_weights(s, B, sd, sx, bd, bx, start_date=sdate(pt), end_date=edate(pt))
      call cmp_frame('aligned weights '//mk//pt//' s', 'aw_'//mk//pt//'n_s', sd, sx, tickers)
      call cmp_frame('aligned weights '//mk//pt//' b', 'aw_'//mk//pt//'n_b', bd, bx, tickers)
      call prd_get_aligned_weights(s, B, sd, sx, bd, bx, partition=part1, start_date=sdate(pt), &
         end_date=edate(pt))
      call cmp_frame('aligned weights grouped '//mk//pt//' s', 'aw_'//mk//pt//'g_s', sd, sx, gn1)
      call cmp_frame('aligned weights grouped '//mk//pt//' b', 'aw_'//mk//pt//'g_b', bd, bx, gn1)
      call prd_get_aligned_turnover(s, B, sd, sx, bd, bx, start_date=sdate(pt), end_date=edate(pt))
      call cmp_frame('aligned turnover '//mk//pt//' s', 'at_'//mk//pt//'n_s', sd, sx, tickers)
      call cmp_frame('aligned turnover '//mk//pt//' b', 'at_'//mk//pt//'n_b', bd, bx, tickers)
      call prd_get_aligned_turnover(s, B, sd, sx, bd, bx, partition=part1, start_date=sdate(pt), &
         end_date=edate(pt))
      call cmp_frame('aligned turnover grouped '//mk//pt//' s', 'at_'//mk//pt//'g_s', sd, sx, gn1)
      call cmp_frame('aligned turnover grouped '//mk//pt//' b', 'at_'//mk//pt//'g_b', bd, bx, gn1)
      call prd_exposures_diff(s, B, part, sd, sx, start_date=sdate(pt), end_date=edate(pt))
      call cmp_frame('exposures diff '//mk//pt, 'ediff_'//mk//pt, sd, sx, gn)
      pair(1) = s
      pair(2) = B
      call prd_exposure_tables(pair, part1, avg, cur, base, last, start_date=sdate(pt), end_date=edate(pt))
      call check_rel('exposure table avg '//mk//pt, reshape(avg, [size(avg)]), &
         kv('etab_'//mk//pt//'_avg'), tol)
      call check_rel('exposure table cur '//mk//pt, reshape(cur, [size(cur)]), &
         kv('etab_'//mk//pt//'_cur'), tol)
      call cmp_names('exposure table rows '//mk//pt, gn1, 'etab_'//mk//pt//'_rows')
      call check_rel('exposure table period '//mk//pt, real([base, last], dp), &
         kv('etab_'//mk//pt//'_period'), 0.0_dp)
   end do
end do
end subroutine test_multi

! ---------------------------------------------------------------- 11.

subroutine test_brinson()
type(brinson_t) :: res
integer, allocatable :: d(:)
real(dp), allocatable :: pnl(:, :), w(:, :)
call prd_compute_brinson_attribution(P, B, part, gn, res, d)
call br_check(res, d, 'PBf', 'Portfolio', .true., .true.)
call prd_compute_brinson_attribution(P, B, part, gn, res, d, start_date=y0, end_date=y1)
call br_check(res, d, 'PBy', 'Portfolio', .true., .true.)
call prd_compute_brinson_attribution(G, B, psub, gsub, res, d, is_exclude_interaction_term=.false.)
call br_check(res, d, 'GBf', 'Portfolio', .true., .false.)
call prd_compute_brinson_attribution(C, B, part, gn, res, d, is_linked=.false., is_net=.true., &
   start_date=y0, end_date=y1)
call br_check(res, d, 'CBy', 'PortfolioC', .false., .true.)
call prd_compute_brinson_attribution(P, B, part, gn, res, d, freq='ME')
call cmp_frame('brinson ME active', 'br_PBf_me_active', d, res%active_total)
call cmp_frame('brinson ME allocation', 'br_PBf_me_alloc', d, res%allocation)
call prd_get_brinson_inputs(C, d, pnl, w, freq='ME', is_net=.true., start_date=y0, end_date=y1)
call cmp_frame('brinson inputs ME pnl', 'brin_Cy_me_pnl', d, pnl, tickers)
call cmp_frame('brinson inputs ME weights', 'brin_Cy_me_w', d, w, tickers)
end subroutine test_brinson

   subroutine br_check(res, d, key, sname, linked, excl)
   type(brinson_t), intent(in) :: res
   integer, intent(in) :: d(:)
   character(len=*), intent(in) :: key, sname
   logical, intent(in) :: linked, excl
   character(len=prd_name_len), allocatable :: cols(:)
   character(len=group_len), allocatable :: rows(:)
   integer :: g
   call check_rel('brinson totals '//key, reshape(res%totals, [size(res%totals)]), &
      kv('br_'//key//'_totals'), tol)
   call prd_brinson_totals_columns(sname, 'Benchmark60/40', cols, is_linked=linked, &
      is_exclude_interaction_term=excl)
   call cmp_names('brinson columns '//key, cols, 'br_'//key//'_totals_cols')
   allocate (rows(size(res%group_names) + 1))
   do g = 1, size(res%group_names)
      rows(g) = res%group_names(g)
   end do
   rows(size(rows)) = 'Total Sum'
   call cmp_names('brinson rows '//key, rows, 'br_'//key//'_totals_rows')
   deallocate (rows)
   call cmp_frame('brinson active '//key, 'br_'//key//'_active', d, res%active_total)
   call cmp_frame('brinson allocation '//key, 'br_'//key//'_alloc', d, res%allocation)
   call cmp_frame('brinson selection '//key, 'br_'//key//'_sel', d, res%selection)
   call cmp_frame('brinson interaction '//key, 'br_'//key//'_inter', d, res%interaction)
   end subroutine br_check

! ---------------------------------------------------------------- cross-check

subroutine cross_check_factsheet()
! the legend statistics quoted from the Python factsheet of G (groups sorted, full history)
integer, allocatable :: d(:)
real(dp), allocatable :: x(:, :), pv(:, :), iv(:, :)
character(len=group_name_len), allocatable :: vn(:)
character(len=group_len) :: nm2(2)
integer :: j
call prd_var_stack(G, part, gn, d, x, vn, is_correlated=.false.)
write (*, "(a)") 'Risk attribution, independent VaR (avg / last):'
do j = 1, size(vn)
   write (*, "(2x,a12,2f8.2)") trim(vn(j)), 100*avg_nonnan(x(:, j)), 100*x(size(x, 1), j)
end do
call prd_compute_portfolio_vars(G, part, gn, d, pv, vn, iv, is_correlated=.false.)
write (*, "(a,4f8.2)") 'Independent total VaR avg/min/max/last:', 100*avg_nonnan(pv(:, 1)), &
   100*minval(pv(:, 1)), 100*maxval(pv(:, 1)), 100*pv(size(pv, 1), 1)
call prd_compute_portfolio_vars(G, part, gn, d, pv, vn, iv, is_correlated=.true.)
write (*, "(a,4f8.2)") 'Correlated total VaR avg/min/max/last:', 100*avg_nonnan(pv(:, 1)), &
   100*minval(pv(:, 1)), 100*maxval(pv(:, 1)), 100*pv(size(pv, 1), 1)
call prd_compute_portfolio_vol(G, d, x, nm2)
do j = 1, 2
   write (*, "(a,a,2f8.2)") trim(nm2(j)), ' avg/last:', 100*avg_nonnan(x(:, j)), 100*x(size(x, 1), j)
end do
end subroutine cross_check_factsheet

real(dp) function avg_nonnan(x)
real(dp), intent(in) :: x(:)
avg_nonnan = sum(x, mask=.not. is_nan(x))/max(1, count(.not. is_nan(x)))
end function avg_nonnan

end program test_portfolio_report_data
