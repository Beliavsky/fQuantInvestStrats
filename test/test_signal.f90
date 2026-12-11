! compares qis_signal_diagnostics and qis_signal_ic with qis.perfstats.signal_diagnostics and
! qis.perfstats.signal_ic (references from python/ref_signal.py)
program test_signal
use qis_kinds, only: dp, nan, is_nan
use qis_dates, only: parse_date
use qis_timeseries, only: tseries, read_csv
use qis_signal_diagnostics
use qis_signal_ic
use test_utils
implicit none
call test_diagnostics('a', .false., .true., .true., 5, 10)
call test_diagnostics('b', .true., .false., .false., 4, 6)
call test_matched()
call report('test_signal')

contains

subroutine test_diagnostics(tag, fi, is_vol, is_log, mopd, mopg)
character(len=*), intent(in) :: tag
logical, intent(in) :: fi, is_vol, is_log
integer, intent(in) :: mopd, mopg
type(tseries) :: me, qe, sig
type(returns_frame_t) :: frames(2)
type(signal_diagnostics_result_t) :: res
type(per_asset_beta_t), allocatable :: betas(:)
type(ic_series_t), allocatable :: ts(:)
type(ic_ir_t), allocatable :: ir(:)
integer :: iu, groups(14), n, k, ih, im, a, fq, g, hh, nn
integer :: assets_me(11), assets_qe(3)
character(len=16) :: lab
character(len=10) :: d1, d2
real(dp) :: v(6), z, r, rnu, rng, b, t, ic
character(len=:), allocatable :: pre
pre = 'diag_'//tag//' '
me = read_csv('data/ref/sig_ret_me.csv')
qe = read_csv('data/ref/sig_ret_qe.csv')
sig = read_csv('data/ref/sig_signal.csv')
open (newunit=iu, file='data/ref/sig_meta.txt', status='old')
read (iu, *) assets_me
read (iu, *) assets_qe
read (iu, *) groups
close (iu)
frames(1)%freq = 'ME'; frames(1)%dates = me%dates; frames(1)%x = me%x; frames(1)%assets = assets_me
frames(2)%freq = 'QE'; frames(2)%dates = qe%dates; frames(2)%x = qe%x; frames(2)%assets = assets_qe
res = estimate_signal_diagnostics(frames, sig%dates, sig%x, group_data=groups, &
   horizons=[character(len=4) :: '1', '3', 'QE', 'YE'], fit_intercept=fi, &
   is_log_returns=is_log, is_vol_normalised=is_vol, min_obs_per_date=mopd, &
   min_obs_per_group=mopg)
open (newunit=iu, file='data/ref/sig_diag_'//tag//'.txt', status='old')
read (iu, *) d1, d2
call check_true(pre//'start date', res%start_date == parse_date(d1))
call check_true(pre//'end date', res%end_date == parse_date(d2))
do ih = 1, 4
   read (iu, *) lab, v
   call check_true(pre//'label', trim(lab) == trim(res%horizon_labels(ih)))
   call check_close_arr(pre//'pooled '//trim(lab), stats(res%pooled_universe(ih)), v)
end do
read (iu, *) n
call check_true(pre//'per_group count', n == size(res%per_group))
do k = 1, min(n, size(res%per_group))
   read (iu, *) lab, g, v
   call check_true(pre//'per_group key', trim(res%horizon_labels(res%per_group_horizon(k))) == &
      trim(lab) .and. res%per_group_group(k) == g)
   call check_close_arr(pre//'per_group', stats(res%per_group(k)), v)
end do
do ih = 1, 4
   read (iu, *) n
   call check_true(pre//'pairs count '//trim(res%horizon_labels(ih)), n == res%pairs(ih)%n)
   do k = 1, n
      read (iu, *) d1, a, fq, g, z, r, rnu, rng
      if (k > res%pairs(ih)%n) cycle
      associate (p => res%pairs(ih))
         if (.not. (p%date(k) == parse_date(d1) .and. p%asset(k) == a .and. &
            p%asset_freq(k) == fq .and. p%group(k) == g)) then
            call check_true(pre//'pair keys '//trim(res%horizon_labels(ih)), .false.)
            exit
         end if
         call check_close(pre//'pair z', p%z(k), z)
         call check_close(pre//'pair r', p%r(k), r)
         call check_close(pre//'pair r_norm_univ', p%r_norm_univ(k), rnu)
         call check_close(pre//'pair r_norm_group', p%r_norm_group(k), rng)
      end associate
   end do
end do
betas = compute_per_asset_betas(res, min_obs_per_asset=12, fit_intercept=fi)
read (iu, *) n
call check_true(pre//'betas count', n == size(betas))
do k = 1, n
   read (iu, *) hh, a, b, t, nn
   if (k > size(betas)) cycle
   call check_true(pre//'beta keys', betas(k)%horizon == hh .and. betas(k)%asset == a .and. &
      betas(k)%n == nn)
   call check_close(pre//'beta', betas(k)%beta, b)
   call check_close(pre//'beta t', betas(k)%t_stat, t)
end do
do im = 1, 2
   if (im == 1) then
      ts = compute_ic_timeseries(res, method=IC_SPEARMAN, return_col=R_NORM_UNIV, min_obs_per_date=3)
   else
      ts = compute_ic_timeseries(res, method=IC_PEARSON, return_col=R_NORM_GROUP, min_obs_per_date=3)
   end if
   do ih = 1, 4
      read (iu, *) n
      call check_true(pre//'ic series count', n == size(ts(ih)%ic))
      do k = 1, n
         read (iu, *) d1, nn, ic
         if (k > size(ts(ih)%ic)) cycle
         call check_true(pre//'ic series keys', ts(ih)%dates(k) == parse_date(d1) .and. &
            ts(ih)%n(k) == nn)
         call check_close(pre//'ic series', ts(ih)%ic(k), ic)
      end do
   end do
end do
do im = 1, 2
   if (im == 1) then
      ir = estimate_ic_ir(res, method=IC_SPEARMAN, return_col=R_NORM_UNIV, min_obs_per_date=3)
   else
      ir = estimate_ic_ir(res, method=IC_PEARSON, return_col=R_NORM_GROUP, &
         periods_per_year=12.0_dp, min_obs_per_date=3)
   end if
   do ih = 1, 4
      block
         real(dp) :: w(7)
         read (iu, *) w
         call check_close_arr(pre//'ic_ir', [ir(ih)%n_dates, ir(ih)%mean_ic, ir(ih)%std_ic, &
            ir(ih)%ic_ir, ir(ih)%ic_ir_an, ir(ih)%t_stat, ir(ih)%hit_rate], w)
      end block
   end do
end do
close (iu)
end subroutine test_diagnostics

function stats(s) result(v)
type(sig_stats_t), intent(in) :: s
real(dp) :: v(6)
v = [s%n, s%beta, s%se, s%t_stat, s%ic_pearson, s%ic_spearman]
end function stats

subroutine read_obs(obs)
type(ic_panel_t), intent(out) :: obs
integer :: iu, n, k, ios, el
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
   call commas_to_blanks(line)
   read (line, *) fund, h, fd, rd, a, el, s, t
   obs%scope(k) = fund; obs%horizon(k) = h
   obs%formation_date(k) = parse_date(fd); obs%realisation_date(k) = parse_date(rd)
   obs%asset(k) = a; obs%eligible(k) = el == 1
   obs%signals(k, :) = s; obs%targets(k, :) = t
end do
close (iu)
end subroutine read_obs

subroutine commas_to_blanks(line)
character(len=*), intent(inout) :: line
integer :: i
do i = 1, len_trim(line)
   if (line(i:i) == ',') line(i:i) = ' '
end do
end subroutine commas_to_blanks

subroutine test_matched()
type(ic_panel_t) :: obs
type(dated_ic_t), allocatable :: dated(:)
type(per_asset_ic_t), allocatable :: pa(:)
type(ic_dispersion_t), allocatable :: disp(:)
type(signal_ic_report_t) :: rep
integer :: iu, n, k, fund, h, smp, sg, tg, na, st, nw, ne, nms, nmt, a, nd, sst, iset, ns
character(len=10) :: fd, rd
real(dp) :: v(11), w3(3), z(:, :)
allocatable :: z
real(dp), allocatable :: zr(:)
call read_obs(obs)
dated = compute_matched_signal_ic(obs, 1, min_obs_per_date=4, slopes=.true., n_quantiles=3, &
   payoffs=.true.)
open (newunit=iu, file='data/ref/sig_matched.txt', status='old')
read (iu, *) n
call check_true('matched count', n == size(dated))
do k = 1, n
   read (iu, *) fund, h, fd, rd, smp, sg, tg, na, st, v
   if (k > size(dated)) cycle
   associate (d => dated(k))
      if (.not. (d%scope == fund .and. d%horizon == h .and. d%formation_date == parse_date(fd) &
         .and. d%realisation_date == parse_date(rd) .and. d%sample == smp .and. &
         d%signal == sg .and. d%target == tg .and. nint(d%n_assets) == na .and. &
         d%status == st)) then
         call check_true('matched keys row '//trim(adjustl(itoa(k))), .false.)
         exit
      end if
      call check_close_arr('matched values', [d%ic, d%ic_minus_reference, d%slope, &
         d%joint_slope, d%quantiles, d%quantile_spread, d%payoff, d%payoff_timing, &
         d%payoff_selection], v)
   end associate
end do
close (iu)
! pearson
block
   type(dated_ic_t), allocatable :: dp_(:)
   dp_ = compute_matched_signal_ic(obs, 1, min_obs_per_date=3, method=IC_PEARSON)
   open (newunit=iu, file='data/ref/sig_matched_p.txt', status='old')
   read (iu, *) n
   call check_true('matched pearson count', n == size(dp_))
   do k = 1, min(n, size(dp_))
      read (iu, *) st, w3(1:2)
      call check_true('matched pearson status', dp_(k)%status == st)
      call check_close_arr('matched pearson', [dp_(k)%ic, dp_(k)%ic_minus_reference], w3(1:2))
   end do
   close (iu)
end block
! reference target other than the first
block
   type(dated_ic_t), allocatable :: dr(:)
   dr = compute_matched_signal_ic(obs, 2, min_obs_per_date=4)
   open (newunit=iu, file='data/ref/sig_matched_r.txt', status='old')
   read (iu, *) n
   call check_true('matched ref2 count', n == size(dr))
   do k = 1, min(n, size(dr))
      read (iu, *) smp, sg, tg, st, w3(1:2)
      call check_true('matched ref2 keys', dr(k)%sample == smp .and. dr(k)%signal == sg .and. &
         dr(k)%target == tg .and. dr(k)%status == st)
      call check_close_arr('matched ref2', [dr(k)%ic, dr(k)%ic_minus_reference], w3(1:2))
   end do
   close (iu)
end block
! per-asset IC
pa =compute_per_asset_ic(obs, 1, min_dates=10, slopes=.true., as_of=parse_date('2017-12-31'))
open (newunit=iu, file='data/ref/sig_per_asset.txt', status='old')
read (iu, *) n
call check_true('per asset count', n == size(pa))
do k = 1, n
   read (iu, *) fund, h, a, smp, sg, tg, nd, st, w3(1:2), nw, ne, nms, nmt, w3(3), sst
   if (k > size(pa)) cycle
   associate (p => pa(k))
      if (.not. (p%scope == fund .and. p%horizon == h .and. p%asset == a .and. p%sample == smp &
         .and. p%signal == sg .and. p%target == tg .and. p%n_dates == nd .and. p%status == st &
         .and. p%n_windows == nw .and. p%n_eligible == ne .and. p%n_missing_score == nms .and. &
         p%n_missing_target == nmt .and. p%slope_status == sst)) then
         call check_true('per asset keys row '//trim(adjustl(itoa(k))), .false.)
         exit
      end if
      call check_close_arr('per asset values', [p%ic, p%ic_minus_reference, p%slope], w3)
   end associate
end do
close (iu)
! dispersion
disp = compute_dated_ic_dispersion(dated, as_of=parse_date('2017-06-30'))
open (newunit=iu, file='data/ref/sig_dispersion.txt', status='old')
read (iu, *) n
call check_true('dispersion count', n == size(disp))
do k = 1, min(n, size(disp))
   read (iu, *) fund, h, smp, sg, tg, nd, w3
   call check_true('dispersion keys', disp(k)%scope == fund .and. disp(k)%horizon == h .and. &
      disp(k)%sample == smp .and. disp(k)%signal == sg .and. disp(k)%target == tg .and. &
      disp(k)%n_dates == nd)
   call check_close_arr('dispersion', [disp(k)%observed_std, disp(k)%null_std, &
      disp(k)%dispersion_ratio], w3)
end do
close (iu)
! summaries
open (newunit=iu, file='data/ref/sig_summary.txt', status='old')
do iset = 1, 4
   select case (iset)
   case (1)
      rep = compute_signal_ic_summary(dated)
      ns = 0
   case (2)
      rep = compute_signal_ic_summary(dated, ewma_span=6.0_dp, warmup_periods=4, &
         extra_values=[EXTRA_SLOPE, EXTRA_QUANTILE_SPREAD, EXTRA_PAYOFF])
      ns = 3
   case (3)
      rep = compute_signal_ic_summary(dated, rolling_span=8, warmup_periods=0, hac_lags=2, &
         confidence_level=0.9_dp)
      ns = 0
   case (4)
      rep = compute_signal_ic_summary(dated, ewma_span=4.0_dp, scale_ewma_span_by_horizon=.true., &
         warmup_periods=2, as_of=parse_date('2017-09-30'))
      ns = 0
   end select
   call check_summary(iu, rep, ns, 'summary '//itoa(iset))
end do
close (iu)
! standardisation
z = standardise_scores_at_formation(obs%scope, obs%horizon, obs%asset, obs%formation_date, &
   obs%signals, min_history=6)
open (newunit=iu, file='data/ref/sig_standardise.txt', status='old')
allocate (zr(size(obs%asset)))
read (iu, *) zr
call check_close_arr('standardise s1', z(:, 1), zr)
read (iu, *) zr
call check_close_arr('standardise s2', z(:, 2), zr)
close (iu)
end subroutine test_matched

subroutine check_summary(iu, rep, nextra, name)
integer, intent(in) :: iu, nextra
type(signal_ic_report_t), intent(in) :: rep
character(len=*), intent(in) :: name
integer :: n, k, key(5), nw, j
real(dp), allocatable :: v(:), w(:)
read (iu, *) n
call check_true(name//' count', n == size(rep%summary))
allocate (v(2 + 26 + 6*nextra))
do k = 1, n
   read (iu, *) key, nw, v(1:2), v(3:)
   if (k > size(rep%summary)) cycle
   associate (s => rep%summary(k))
      call check_true(name//' keys', all(key == [s%scope, s%horizon, s%sample, s%signal, &
         s%target]) .and. nw == s%n_windows)
      call check_close(name//' mean_n_assets', s%mean_n_assets, v(1))
      call check_close(name//' ewma_span', s%ewma_span, v(2))
      call check_close_arr(name//' ic', est_vec(s%ic), v(3:15))
      w = est_vec(s%paired)
      w(5:7) = nan()
      call check_close_arr(name//' paired', w, v(16:28))
      do j = 1, nextra
         call check_close_arr(name//' extra', [s%extra(j)%mean, s%extra(j)%se, &
            s%extra(j)%lower, s%extra(j)%upper, s%extra(j)%pvalue, real(s%extra(j)%status, dp)], &
            v(29 + 6*(j - 1):28 + 6*j))
      end do
   end associate
end do
deallocate (v)
allocate (v(size(rep%weight)))
read (iu, *) v
call check_close_arr(name//' weights', rep%weight, v)
read (iu, *) v
call check_close_arr(name//' paired weights', rep%paired_weight, v)
end subroutine check_summary

function est_vec(e) result(v)
type(series_estimate_t), intent(in) :: e
real(dp) :: v(13)
v = [real(e%n_valid, dp), real(e%n_selected, dp), e%effective_n, e%mean, e%std, e%ic_ir, &
   e%hit_rate, e%se, e%lower, e%upper, e%pvalue, real(e%status, dp), real(e%effective_lags, dp)]
end function est_vec

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: b
write (b, '(i0)') i
s = trim(b)
end function itoa

end program test_signal
