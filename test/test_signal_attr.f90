! compares qis_signal_ic_attribution, qis_grouped_asset_ic, qis_rolling_signal_monitor and
! qis_signal_data with their qis counterparts (references from python/ref_signal.py)
program test_signal_attr
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date, bdate_range
use qis_timeseries, only: tseries, read_csv
use qis_signal_ic, only: ic_panel_t, ic_summary_row_t, series_estimate_t
use qis_signal_ic_attribution
use qis_grouped_asset_ic
use qis_rolling_signal_monitor
use qis_signal_data
use test_utils
implicit none
call test_beta_reuse()
call test_cross_fit()
call test_rank_attr()
call test_grouped()
call test_monitor()
call test_signal_data()
call report('test_signal_attr')

contains

subroutine check_cross_fit(fname, res, name)
character(len=*), intent(in) :: fname, name
type(cross_fit_result_t), intent(in) :: res
integer :: iu, n, k, h, na, hg, f, tg, nw, j
character(len=10) :: d1, d2
real(dp) :: v(2), w(23)
logical :: found
open (newunit=iu, file=fname, status='old')
read (iu, *) n
call check_true(name//' folds count', n == size(res%folds))
do k = 1, n
   read (iu, *) h, d1, d2, na, hg, f, v
   if (k > size(res%folds)) cycle
   associate (r => res%folds(k))
      call check_true(name//' folds keys', r%horizon == h .and. r%formation_date == parse_date(d1) &
         .and. r%realisation_date == parse_date(d2) .and. r%n_assets == na .and. r%hedge == hg &
         .and. r%score_fold == f)
      call check_close_arr(name//' folds', [r%same, r%disjoint], v)
   end associate
end do
read (iu, *) n
call check_true(name//' summary count', n == size(res%report%summary))
do k = 1, n
   read (iu, *) hg, h, tg, nw, w
   found = .false.
   do j = 1, size(res%report%summary)
      associate (s => res%report%summary(j))
         if (s%scope /= hg .or. s%horizon /= h .or. s%target /= tg) cycle
         found = .true.
         call check_true(name//' n_windows', s%n_windows == nw)
         call check_close_arr(name//' summary', [s%mean_n_assets, est(s%ic), &
            real(s%paired%n_valid, dp), real(s%paired%n_selected, dp), s%paired%effective_n, &
            s%paired%mean, s%paired%se, s%paired%lower, s%paired%upper, s%paired%pvalue, &
            real(s%paired%status, dp)], w)
      end associate
   end do
   call check_true(name//' summary key found', found)
end do
close (iu)
end subroutine check_cross_fit

function est(e) result(v)
type(series_estimate_t), intent(in) :: e
real(dp) :: v(13)
v = [real(e%n_valid, dp), real(e%n_selected, dp), e%effective_n, e%mean, e%std, e%ic_ir, &
   e%hit_rate, e%se, e%lower, e%upper, e%pvalue, real(e%status, dp), real(e%effective_lags, dp)]
end function est

subroutine test_beta_reuse()
type(tseries) :: x, y
type(cross_fit_result_t) :: res
x = read_csv('data/ref/sig_beta_x.csv')
y = read_csv('data/ref/sig_beta_y.csv')
res = compute_beta_reuse_ic(x%dates, y%x, x%x, x%dates(26:), 1, horizons=[1, 3], freq='ME', &
   beta_ewma_span=8.0_dp, warmup_periods=4)
call check_cross_fit('data/ref/sig_beta_reuse.txt', res, 'beta reuse')
end subroutine test_beta_reuse

subroutine test_cross_fit()
type(tseries) :: x, y
type(cross_fit_result_t) :: res
type(hedge_folds_t) :: hedges(2)
integer :: iu, nd, ns, k, h, f
character(len=10), allocatable :: ds(:), ss(:)
integer, allocatable :: dd(:), sd(:), el(:)
real(dp), allocatable :: sa(:), sb(:), lv(:)
x = read_csv('data/ref/sig_beta_x.csv')
y = read_csv('data/ref/sig_beta_y.csv')
open (newunit=iu, file='data/ref/sig_cross_fit_in.txt', status='old')
read (iu, *) nd, ns
allocate (ds(nd), ss(ns), sa(nd*6), sb(nd*6), el(nd*6), lv(12))
read (iu, *) ds
read (iu, *) ss
dd = [(parse_date(ds(k)), k=1, nd)]
sd = [(parse_date(ss(k)), k=1, ns)]
read (iu, *) sa
read (iu, *) sb
read (iu, *) el
do h = 1, 2
   do f = 1, 2
      hedges(h)%fold(f)%factor_dates = x%dates
      hedges(h)%fold(f)%factor_increments = x%x
      hedges(h)%fold(f)%snapshot_dates = sd
      allocate (hedges(h)%fold(f)%loadings(6, 2, ns))
      do k = 1, ns
         read (iu, *) lv
         hedges(h)%fold(f)%loadings(:, :, k) = reshape(lv, [6, 2])
      end do
   end do
end do
close (iu)
res = compute_cross_fit_ic(dd, 'ME', y%dates, y%x(:, 1:6), dd, reshape(sa, [nd, 6]), dd, &
   reshape(sb, [nd, 6]), hedges, horizons=[1, 2], eligible_dates=dd, &
   eligible=reshape(el == 1, [nd, 6]), min_obs_per_date=4, ewma_span=5.0_dp, hac_lags=2, &
   warmup_periods=3)
call check_cross_fit('data/ref/sig_cross_fit.txt', res, 'cross fit')
end subroutine test_cross_fit

subroutine test_rank_attr()
integer :: iu, k
real(dp) :: sc(180), oc(180), sc2(180), oc2(180), w(30), v(6), c(4)
type(rank_ic_attribution_t) :: r(2)
type(signal_covariance_t) :: cv
open (newunit=iu, file='data/ref/sig_rank_attr.txt', status='old')
read (iu, *) sc
read (iu, *) oc
read (iu, *) sc2
read (iu, *) oc2
read (iu, *) w
r(1) = decompose_rank_ic(reshape(sc, [30, 6]), reshape(oc, [30, 6]), w)
r(2) = decompose_rank_ic(reshape(sc2, [30, 6]), reshape(oc2, [30, 6]), w, varying_membership=.true.)
do k = 1, 2
   read (iu, *) v
   call check_close_arr('rank attr mean_score_rank', r(k)%mean_score_rank, v)
   read (iu, *) v
   call check_close_arr('rank attr mean_outcome_rank', r(k)%mean_outcome_rank, v)
   read (iu, *) v
   call check_close_arr('rank attr persistent', r(k)%persistent, v)
   read (iu, *) v
   call check_close_arr('rank attr within', r(k)%within, v)
end do
read (iu, *) c
close (iu)
! outcomes reordered (columns f..a) in Python, aligned by label: same as the original order
cv = decompose_signal_covariance(reshape(sc, [30, 6]), reshape(oc, [30, 6]))
call check_close_arr('covariance split', [cv%pooled, cv%persistent, cv%common, cv%within], c)
end subroutine test_rank_attr

subroutine read_obs(obs)
type(ic_panel_t), intent(out) :: obs
integer :: iu, n, k, ios, el, i
character(len=512) :: line
character(len=10) :: fd, rd
integer :: fund, h, a
real(dp) :: s(2), t(3)
open (newunit=iu, file='data/ref/sig_obs.csv', status='old')
read (iu, '(a)') line
n = 0
do
   read (iu, '(a)', iostat=ios) line
   if (ios /= 0) exit
   n = n + 1
end do
rewind (iu)
read (iu, '(a)') line
allocate (obs%scope(n), obs%horizon(n), obs%formation_date(n), obs%realisation_date(n), &
   obs%asset(n), obs%eligible(n), obs%signals(n, 2), obs%targets(n, 3))
do k = 1, n
   read (iu, '(a)') line
   do i = 1, len_trim(line)
      if (line(i:i) == ',') line(i:i) = ' '
   end do
   read (line, *) fund, h, fd, rd, a, el, s, t
   obs%scope(k) = fund; obs%horizon(k) = h
   obs%formation_date(k) = parse_date(fd); obs%realisation_date(k) = parse_date(rd)
   obs%asset(k) = a; obs%eligible(k) = el == 1
   obs%signals(k, :) = s; obs%targets(k, :) = t
end do
close (iu)
end subroutine read_obs

subroutine test_grouped()
type(ic_panel_t) :: obs
type(grouped_asset_ic_t) :: g
type(asset_ic_page_t) :: pg
integer, allocatable :: cls(:, :)
integer :: iu, ju, ic, st, n, k, it, c, h, a, smp, sg, tg, nd, ip, m(11)
real(dp) :: v(2), w(7)
integer :: sigs(3), tgts(3), hzs(3)
call read_obs(obs)
allocate (cls(size(obs%asset), 2))
open (newunit=ju, file='data/ref/sig_grouped_cls.txt', status='old')
read (ju, *) cls(:, 1)
read (ju, *) cls(:, 2)
close (ju)
sigs = [1, 2, 1]; tgts = [1, 2, 3]; hzs = [1, 3, 3]
open (newunit=iu, file='data/ref/sig_grouped.txt', status='old')
do ic = 1, 2
   g = compute_grouped_asset_ic(obs, cls(:, ic), 1, scope=1, min_dates=8)
   read (iu, *) st, n
   call check_true('grouped static', (st == 1) .eqv. g%static)
   call check_true('grouped rows', n == size(g%rows))
   do k = 1, n
      read (iu, *) it, c, h, a, smp, sg, tg, nd, v
      if (k > size(g%rows)) cycle
      associate (r => g%rows(k))
         call check_true('grouped keys', ((it == 1) .eqv. g%is_total(k)) .and. c == g%group(k) &
            .and. r%horizon == h .and. r%asset == a .and. r%sample == smp .and. r%signal == sg &
            .and. r%target == tg .and. r%n_dates == nd)
         call check_close_arr('grouped ic slope', [r%ic, r%slope], v)
      end associate
   end do
   do ip = 1, 3
      if (ip == 3) then
         pg = grouped_asset_ic_page(g, sigs(ip), tgts(ip), hzs(ip), group_order=[3, 1, 2, 4])
      else
         pg = grouped_asset_ic_page(g, sigs(ip), tgts(ip), hzs(ip))
      end if
      read (iu, *) n
      call check_true('page count', n == size(pg%distributions))
      do k = 1, n
         read (iu, *) m, w
         if (k > size(pg%distributions)) cycle
         associate (d => pg%distributions(k))
            call check_true('page keys', all(m == [d%population_id, d%metric, d%n_assets, &
               d%n_eligible_assets, d%n_defined, d%n_excluded, d%n_windows, d%n_eligible, &
               d%n_missing_score, d%n_missing_target, d%n_dates]))
            call check_close_arr('page stats', [d%q1, d%median, d%q3, d%whisker_low, &
               d%whisker_high, d%positive_fraction, d%std], w)
         end associate
      end do
      ! n_dates was read into m? (column 11) - re-check via sums below
   end do
end do
close (iu)
end subroutine test_grouped

subroutine test_monitor()
type(tseries) :: rt, sg
type(rolling_signal_monitor_t) :: mon
integer :: iu, groups(5), nq, k, imode, il, ig, n
character(len=10) :: ds
character(len=8) :: tok(5)
integer, allocatable :: qd(:), na(:)
real(dp), allocatable :: el(:, :), a(:), md(:)
real(dp) :: b(5)
integer :: nb
rt = read_csv('data/ref/sig_mon_returns.csv')
sg = read_csv('data/ref/sig_mon_signals.csv')
open (newunit=iu, file='data/ref/sig_mon_meta.txt', status='old')
read (iu, *) groups
read (iu, *) nq
allocate (qd(nq), el(nq, 5))
do k = 1, nq
   read (iu, *) ds, tok
   qd(k) = parse_date(ds)
   el(k, :) = [(merge(nan(), merge(1.0_dp, 0.0_dp, tok(n) == '1'), tok(n) == 'nan'), n=1, 5)]
end do
close (iu)
open (newunit=iu, file='data/ref/sig_monitor.txt', status='old')
do imode = 1, 2
   if (imode == 1) then
      mon = compute_rolling_signal_monitor(rt%dates, rt%x, sg%dates, sg%x, groups, &
         MODE_HISTORICAL, lags=[7, 30, 91], start=parse_date('2020-01-01'))
   else
      mon = compute_rolling_signal_monitor(rt%dates, rt%x, sg%dates, sg%x, groups, MODE_PEARSON, &
         eligibility_dates=qd, eligibility=el, lags=[7, 30, 91], start=parse_date('2019-09-01'), &
         as_of=parse_date('2021-03-31'))
   end if
   do il = 1, 3
      read (iu, *) n
      call check_true('monitor rows', n == size(mon%dates))
      if (allocated(a)) deallocate (a)
      allocate (a(n*5))
      read (iu, *) a
      call check_close_arr('monitor assets', pack(mon%assets(:, :, il), .true.), a)
   end do
   do il = 1, 3
      do ig = 1, 5
         if (allocated(na)) deallocate (na, md)
         allocate (na(size(mon%dates)), md(size(mon%dates)))
         read (iu, *) na
         read (iu, *) md
         call check_true('monitor n_assets', all(na == mon%n_assets(:, ig, il)))
         call check_close_arr('monitor median', mon%median(:, ig, il), md)
      end do
   end do
   do il = 1, 3
      do ig = 1, 5
         read (iu, *) nb, b
         call check_true('monitor box n', nb == mon%boxes(ig, il)%n_dates)
         call check_close_arr('monitor box', [mon%boxes(ig, il)%q1, mon%boxes(ig, il)%median, &
            mon%boxes(ig, il)%q3, mon%boxes(ig, il)%whisker_low, mon%boxes(ig, il)%whisker_high], b)
      end do
   end do
end do
close (iu)
end subroutine test_monitor

subroutine test_signal_data()
type(strategy_signal_data_t) :: ssd, nc, d
type(signal_change_prediction_t) :: p
type(signal_change_prediction_t), allocatable :: ps(:)
type(current_signal_by_groups_t) :: cur
integer :: iu, ns, nr, nc_, k, g, gname, nd
real(dp), allocatable :: buf(:), params(:), row(:)
character(len=10) :: d1, d2
character(len=10), allocatable :: dts(:)
character(len=4096) :: line
real(dp) :: r2, tot(4)
integer :: gd(6)
ssd%dates = bdate_range(parse_date('2020-01-01'), parse_date('2021-03-31'))
ns = size(ssd%dates)
allocate (buf(ns*6))
open (newunit=iu, file='data/ref/sig_data_in.txt', status='old')
read (iu, *) buf; ssd%log_returns = reshape(buf, [ns, 6])
read (iu, *) buf; ssd%ra_carry = reshape(buf, [ns, 6])
read (iu, *) buf; ssd%momentum = reshape(buf, [ns, 6])
read (iu, *) buf; ssd%signal = reshape(buf, [ns, 6])
read (iu, *) buf; ssd%instrument_target_vols = reshape(buf, [ns, 6])
read (iu, *) buf; ssd%instrument_portfolio_leverages = reshape(buf, [ns, 6])
read (iu, *) buf; ssd%weights = reshape(buf, [ns, 6])
close (iu)
nc = ssd
deallocate (nc%ra_carry)
open (newunit=iu, file='data/ref/sig_data.txt', status='old')
! joint, blocks of 21 rows, with carry
p = estimate_signal_changes_joint(ssd, sample_size=21)
allocate (params(4))
read (iu, *) params, r2, d1, d2
call check_close_arr('joint params', p%fits(1)%params, params)
call check_close('joint r2', p%fits(1)%rsquared, r2)
call check_true('joint period', p%period_start == parse_date(d1) .and. p%period_end == parse_date(d2))
call check_predictions(iu, p, 'joint')
! joint, calendar months, no carry
p = estimate_signal_changes_joint(nc, sample_size=0, freq='ME')
deallocate (params); allocate (params(3))
read (iu, *) params, r2, d1, d2
call check_close_arr('joint ME params', p%fits(1)%params, params)
call check_close('joint ME r2', p%fits(1)%rsquared, r2)
call check_true('joint ME period', p%period_start == parse_date(d1) .and. &
   p%period_end == parse_date(d2))
call check_predictions(iu, p, 'joint ME')
! individual
p = estimate_signal_changes_individual(ssd, tickers=[2, 4, 5], sample_size=21)
call check_predictions(iu, p, 'individual')
! by groups
gd = [2, 1, 2, 1, 1, 2]
ps = estimate_signal_changes_by_groups(ssd, gd, sample_size=10)
deallocate (params); allocate (params(4))
do g = 1, size(ps)
   read (iu, *) gname, params
   call check_true('groups order', gname == merge(1, 2, g == 1))
   call check_close_arr('groups params', ps(g)%fits(1)%params, params)
   call check_predictions(iu, ps(g), 'groups')
end do
cur = get_current_signal_by_groups(ssd, gd)
read (iu, *) tot
call check_close_arr('current by groups', [cur%last_mean(1), cur%current_mean(1), &
   cur%last_mean(2), cur%current_mean(2)], tot)
! asdiff on calendar months
d = asdiff(ssd, freq='ME', sample_size=0)
read (iu, '(a)') line
read (line, *) nd
allocate (dts(nd))
read (line, *) nd, dts
call check_true('asdiff dates', size(d%dates) == nd)
if (size(d%dates) == nd) call check_true('asdiff dates', &
   all(d%dates == [(parse_date(dts(k)), k=1, nd)]))
deallocate (buf); allocate (buf(nd*6))
read (iu, *) buf
call check_close_arr('asdiff weights', pack(d%weights, .true.), buf)
close (iu)
nr = 0; nc_ = 0
if (allocated(row)) deallocate (row)
end subroutine test_signal_data

subroutine check_predictions(u, pr, name)
   integer, intent(in) :: u
   type(signal_change_prediction_t), intent(in) :: pr
   character(len=*), intent(in) :: name
   integer :: nrow, ncol, j
   real(dp), allocatable :: rr(:)
   read (u, *) nrow, ncol
   call check_true(name//' rows', nrow == size(pr%tickers))
   allocate (rr(ncol))
   do j = 1, nrow
      read (u, *) rr
      if (j > size(pr%tickers)) cycle
      call check_close_arr(name//' prediction', [pr%contributions(j, :), pr%predicted(j), &
         pr%actual(j), pr%residual(j), pr%residual_pct(j), pr%r2(j)], rr)
   end do
end subroutine check_predictions

end program test_signal_attr
