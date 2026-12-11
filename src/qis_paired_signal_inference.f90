! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/paired_signal_inference.py: matched time-series Pearson IC and
! standardized-score beta of two forecasts per asset, paired medians across assets and
! calendar-block multinomial bootstrap inference (compute_paired_lag_tests), and the Holm
! family adjustments of adjust_paired_tests.
! The long-format pandas panel is passed as parallel arrays (one entry per panel row) with
! integer asset ids, integer serial dates and integer group codes (code 0 is reserved for
! 'Total'). numpy's Generator.multinomial stream cannot be reproduced; the bootstrap block
! weights are drawn with the qis_stats generator unless they are supplied (block_weights),
! which lets tests replay the exact numpy draws. The pandas orchestration layers
! (compute_paired_signal_report, compute_paired_history_sensitivity,
! compute_paired_lag_history_tests, assemble_paired_history_sensitivity) loop these two
! kernels over horizons, targets and cutoffs and are not translated.
module qis_paired_signal_inference
use qis_kinds, only: dp, nan, is_nan, is_finite, pos_inf, neg_inf, qis_error
use qis_np_ops, only: argsort, quantile, sort
use qis_stats, only: rng_seed, rng_int
use qis_multiple_testing, only: adjust_pvalues
implicit none
private
public :: paired_lag_test_row, compute_paired_lag_tests, paired_all_lags_row, &
   adjust_paired_tests, validate_draws, default_draws, paired_seed, metric_ic, &
   metric_beta_per_signal_sd, group_total, status_ok, status_all_draws_undefined, &
   status_no_qualifying_assets, status_fewer_than_two_blocks

integer, parameter :: default_draws = 99999
integer, parameter :: paired_seed = 20261204          ! SEED
integer, parameter :: metric_ic = 1                   ! 'ic'
integer, parameter :: metric_beta_per_signal_sd = 2   ! 'beta_per_signal_sd'
integer, parameter :: group_total = 0                 ! 'Total'
integer, parameter :: status_ok = 1                   ! 'ok'
integer, parameter :: status_all_draws_undefined = 2  ! 'all_draws_undefined'
integer, parameter :: status_no_qualifying_assets = 3 ! 'no_qualifying_assets'
integer, parameter :: status_fewer_than_two_blocks = 4 ! 'fewer_than_two_blocks'

! one row of the compute_paired_lag_tests table
type :: paired_lag_test_row
   integer :: lag = 0, lag_rows = 0, group = 0, metric = 0, n_assets = 0
   real(dp) :: candidate_median = 0, reference_median = 0, effect = 0
   integer :: time_blocks = 0
   real(dp) :: min_block_rows = 0, max_block_rows = 0
   integer :: draws = 0, undefined_draws = 0
   real(dp) :: ci95_low = 0, ci95_high = 0, p_one_sided = 0
   integer :: status = 0
end type paired_lag_test_row

! one row of the all-lags conjunction table of adjust_paired_tests
type :: paired_all_lags_row
   integer :: group = 0, n_lags = 0, n_tested = 0, positive_lags = 0
   real(dp) :: p_all_lags = 0, p_all_lags_holm = 0
end type paired_all_lags_row

contains

integer function validate_draws(draws) result(d)
! validate_draws: absent -> DEFAULT_DRAWS
integer, intent(in), optional :: draws
d = default_draws
if (present(draws)) then
   if (draws < 1) call qis_error('bootstrap_draws must be a positive integer')
   d = draws
end if
end function validate_draws

pure real(dp) function np_median(x) result(m)
! numpy.median: NaN if any NaN, mean of the two middle values for even sizes
real(dp), intent(in) :: x(:)
real(dp) :: s(size(x))
integer :: n
n = size(x)
if (n == 0 .or. any(is_nan(x))) then
   m = nan()
   return
end if
s = sort(x)
if (mod(n, 2) == 1) then
   m = s((n + 1)/2)
else
   m = (s(n/2) + s(n/2 + 1))/2.0_dp
end if
end function np_median

subroutine asset_fits(weighted, target_sd, min_dates, change, components)
! _asset_fits for one draw: weighted(9, lag, assets) sufficient statistics; change(assets, 2)
! holds the paired IC and beta differences, components(assets, metric, candidate/reference)
real(dp), intent(in) :: weighted(:, :, :), target_sd(:)
integer, intent(in) :: min_dates
real(dp), intent(out) :: change(:, :)
real(dp), intent(out), optional :: components(:, :, :)
integer :: lag, j, ph
real(dp) :: prod_ic(size(weighted, 2)), mom_ic(size(weighted, 2))
real(dp) :: prod_beta(size(weighted, 2)), mom_beta(size(weighted, 2))
real(dp) :: n, p, m, y, pp, mm, yy, py, my, vp, vm, vy, cov_p, cov_m, a, b, bp, bm, difference
logical :: ic_defined, broke
lag = size(weighted, 2)
change = nan()
if (present(components)) components = nan()
do j = 1, size(weighted, 3)
   ic_defined = .true.
   broke = .false.
   do ph = 1, lag
      n = weighted(1, ph, j); p = weighted(2, ph, j); m = weighted(3, ph, j)
      y = weighted(4, ph, j); pp = weighted(5, ph, j); mm = weighted(6, ph, j)
      yy = weighted(7, ph, j); py = weighted(8, ph, j); my = weighted(9, ph, j)
      if (n < min_dates) then
         broke = .true.; exit
      end if
      vp = pp - p*p/n; vm = mm - m*m/n; vy = yy - y*y/n
      if (vp <= 1.0e-13_dp*max(1.0_dp, pp) .or. vm <= 1.0e-13_dp*max(1.0_dp, mm)) then
         broke = .true.; exit
      end if
      cov_p = py - p*y/n; cov_m = my - m*y/n
      if (vy > 1.0e-13_dp*max(1.0_dp, yy)) then
         prod_ic(ph) = cov_p/sqrt(vp*vy)
         mom_ic(ph) = cov_m/sqrt(vm*vy)
      else
         ic_defined = .false.
      end if
      ! covariance divided by score SD, restored to the original target units
      prod_beta(ph) = cov_p/sqrt(n*vp)*target_sd(j)
      mom_beta(ph) = cov_m/sqrt(n*vm)*target_sd(j)
   end do
   if (broke) cycle
   if (ic_defined) then
      a = np_median(prod_ic); b = np_median(mom_ic)
      change(j, 1) = a - b
      if (present(components)) then
         components(j, 1, 1) = a; components(j, 1, 2) = b
      end if
   end if
   bp = np_median(prod_beta); bm = np_median(mom_beta)
   difference = bp - bm
   if (abs(difference) <= 1.0e-13_dp*abs(bm)) then
      change(j, 2) = 0.0_dp
   else
      change(j, 2) = difference
   end if
   if (present(components)) then
      components(j, 2, 1) = bp; components(j, 2, 2) = bm
   end if
end do
end subroutine asset_fits

subroutine bootstrap_interval(sample, effect, finite, metric, lo, hi)
! _bootstrap_interval: basic (reverse-percentile) 95% interval with undefined draws ranked
! in the worst tail; IC bounded in [-2, 2], beta unbounded when undefined draws reach a tail
real(dp), intent(in) :: sample(:), effect
logical, intent(in) :: finite(:)
integer, intent(in) :: metric
real(dp), intent(out) :: lo, hi
real(dp) :: upper, lower, smax, smin
if (metric == metric_ic) then
   upper = quantile(merge(sample, 2.0_dp, finite), 0.975_dp)
   lower = quantile(merge(sample, -2.0_dp, finite), 0.025_dp)
   lo = min(max(2.0_dp*effect - upper, -2.0_dp), 2.0_dp)
   hi = min(max(2.0_dp*effect - lower, -2.0_dp), 2.0_dp)
   return
end if
if (count(.not. finite) > floor(0.025_dp*(size(sample) - 1))) then
   lo = neg_inf(); hi = pos_inf()
   return
end if
smax = maxval(sample, mask=.not. is_nan(sample))
smin = minval(sample, mask=.not. is_nan(sample))
upper = quantile(merge(sample, smax, finite), 0.975_dp)
lower = quantile(merge(sample, smin, finite), 0.025_dp)
lo = 2.0_dp*effect - upper
hi = 2.0_dp*effect - lower
end subroutine bootstrap_interval

function compute_paired_lag_tests(asset, formation_date, realisation_date, eligible, &
   candidate, reference, target, group, dates, horizon, label, offsets, min_dates, &
   min_block_rows, draws, seed, groups, block_weights) result(rows)
! compute_paired_lag_tests: per asset and starting offset compare the Pearson IC and the beta
! per score SD of candidate and reference against target, take paired medians across the
! assets of each population (Total, then each group) and bootstrap calendar blocks;
! block_weights(draws, time_blocks) optionally supplies the multinomial block counts
integer, intent(in) :: asset(:), formation_date(:), realisation_date(:), group(:), dates(:)
logical, intent(in) :: eligible(:)
real(dp), intent(in) :: candidate(:), reference(:), target(:)
integer, intent(in) :: horizon
integer, intent(in), optional :: label, offsets, min_dates, min_block_rows, draws, seed
integer, intent(in), optional :: groups(:)
real(dp), intent(in), optional :: block_weights(:, :)
type(paired_lag_test_row), allocatable :: rows(:)
integer :: noff, mind, minb, ndraw, sd, nrow, nd, i, j, u, nu, t, ng, ntick, nextra, nslot
integer :: k, nb, nkeep, ph, col, ncol, d, b, g, metric, cnt, missing, exceed, s
integer, allocatable :: idx(:), time(:), tickers(:), instr(:), pair_asset(:), pair_group(:)
integer, allocatable :: gl(:), blocks(:), phase(:), lengths(:), prev(:), keep_idx(:)
integer, allocatable :: extra_slot(:)
logical, allocatable :: valid(:), moving(:), member(:, :), keep(:), pop(:, :), fin(:), flat_mask(:)
real(dp), allocatable :: raw(:, :, :), pairs(:, :, :), scales(:, :), means(:, :), mom(:, :, :, :)
real(dp), allocatable :: wsum(:, :, :), observed(:, :), components(:, :, :), samples(:, :)
real(dp), allocatable :: change(:, :), w(:), keys(:), vals(:), sub(:)
real(dp) :: lo, hi, effect, mx, mn
logical :: have_samples, found
integer :: lbl, cur_f
! ---- validation
noff = 1; if (present(offsets)) noff = offsets
mind = 12; if (present(min_dates)) mind = min_dates
minb = 6; if (present(min_block_rows)) minb = min_block_rows
sd = paired_seed; if (present(seed)) sd = seed
ndraw = 9999; if (present(draws)) ndraw = validate_draws(draws)
lbl = horizon; if (present(label)) lbl = label
if (horizon < 1 .or. mind < 2 .or. minb < 1 .or. noff < 1 .or. sd < 0) &
   call qis_error('invalid calendar, count or seed')
if (noff /= 1 .and. noff /= horizon) &
   call qis_error('supply distinct score columns and either one or all starting offsets')
nd = size(dates)
if (nd == 0) call qis_error('expected a nonempty increasing calendar of unique dates')
do i = 2, nd
   if (dates(i) <= dates(i - 1)) call qis_error('expected a nonempty increasing calendar of unique dates')
end do
nrow = size(asset)
if (any([size(formation_date), size(realisation_date), size(eligible), size(candidate), &
   size(reference), size(target), size(group)] /= nrow)) call qis_error('panel arrays must have equal sizes')
! time index of each realisation (0 when absent from the calendar)
allocate (time(nrow))
do i = 1, nrow
   time(i) = 0
   j = bsearch(dates, realisation_date(i))
   if (j > 0) time(i) = j
end do
! ---- one common formation date per realisation, non-overlapping within each offset
idx = argsort(real(realisation_date, dp))
allocate (prev(0:noff - 1))
prev = -huge(1)
u = 1
do while (u <= nrow)
   cur_f = formation_date(idx(u))
   nu = u
   do while (nu < nrow)
      if (realisation_date(idx(nu + 1)) /= realisation_date(idx(u))) exit
      if (formation_date(idx(nu + 1)) /= cur_f) &
         call qis_error('each realisation must have one common formation date')
      nu = nu + 1
   end do
   if (time(idx(u)) == 0) call qis_error('all realisations must belong to the supplied calendar')
   ph = mod(time(idx(u)) - 1, noff)
   if (prev(ph) /= -huge(1) .and. cur_f < prev(ph)) &
      call qis_error('expected non-overlapping windows within each starting offset')
   prev(ph) = realisation_date(idx(u))
   u = nu + 1
end do
! ---- groups
if (present(groups)) then
   gl = groups
else
   allocate (gl(0))
   do i = 1, nrow
      if (.not. any(gl == group(i))) gl = [gl, group(i)]
   end do
end if
ng = size(gl)
do i = 1, ng
   if (gl(i) == group_total .or. count(gl == gl(i)) > 1) &
      call qis_error('group order must cover the unique formation groups and exclude Total')
end do
do i = 1, nrow
   if (group(i) == group_total) call qis_error('supply explicit formation groups distinct from Total')
   if (.not. any(gl == group(i))) &
      call qis_error('group order must cover the unique formation groups and exclude Total')
end do
! ---- _matched_panel
if (any(formation_date >= realisation_date)) call qis_error('formation must precede realisation')
allocate (tickers(0), instr(nrow))
do i = 1, nrow
   j = findloc(tickers, asset(i), dim=1)
   if (j == 0) then
      tickers = [tickers, asset(i)]
      j = size(tickers)
   end if
   instr(i) = j
end do
ntick = size(tickers)
allocate (keys(nrow))
keys = real(time, dp)*(ntick + 1) + instr
idx = argsort(keys)
do i = 2, nrow
   if (keys(idx(i)) == keys(idx(i - 1))) &
      call qis_error('expected one observation per asset and realisation date at this horizon')
end do
! unique (asset, group) pairs in order of appearance; moving assets have several groups
allocate (pair_asset(0), pair_group(0))
do i = 1, nrow
   found = .false.
   do j = 1, size(pair_asset)
      if (pair_asset(j) == asset(i) .and. pair_group(j) == group(i)) found = .true.
   end do
   if (.not. found) then
      pair_asset = [pair_asset, asset(i)]
      pair_group = [pair_group, group(i)]
   end if
end do
allocate (moving(size(pair_asset)))
do j = 1, size(pair_asset)
   moving(j) = count(pair_asset == pair_asset(j)) > 1
end do
nextra = count(moving)
nslot = ntick + nextra
! extra slot of each (asset, group) pair of a moving asset
allocate (extra_slot(size(pair_asset)))
extra_slot = 0
s = 0
do j = 1, size(pair_asset)
   if (moving(j)) then
      s = s + 1
      extra_slot(j) = ntick + s
   end if
end do
allocate (raw(nd, nslot, 3), valid(nrow))
raw = nan()
valid = eligible .and. is_finite(candidate) .and. is_finite(reference) .and. is_finite(target)
do i = 1, nrow
   if (.not. valid(i)) cycle
   raw(time(i), instr(i), :) = [candidate(i), reference(i), target(i)]
   do j = 1, size(pair_asset)
      if (moving(j) .and. pair_asset(j) == asset(i) .and. pair_group(j) == group(i)) &
         raw(time(i), extra_slot(j), :) = [candidate(i), reference(i), target(i)]
   end do
end do
! membership(slot, population): population 1 = Total, 1 + g = group gl(g)
allocate (member(nslot, ng + 1))
member = .false.
member(1:ntick, 1) = .true.
do j = 1, size(pair_asset)
   do g = 1, ng
      if (pair_group(j) /= gl(g)) cycle
      if (moving(j)) then
         member(extra_slot(j), g + 1) = .true.
      else
         member(findloc(tickers, pair_asset(j), dim=1), g + 1) = .true.
      end if
   end do
end do
! ---- calendar blocks
allocate (phase(nd), blocks(nd))
k = nd/max(minb, 2*horizon)
nb = max(1, k)
do t = 1, nd
   phase(t) = mod(t - 1, noff)
   blocks(t) = (t - 1)*nb/nd
end do
allocate (lengths(0:nb - 1))
lengths = 0
do t = 1, nd
   lengths(blocks(t)) = lengths(blocks(t)) + 1
end do
! ---- drop unqualified histories
allocate (keep(nslot))
keep = .true.
do i = 0, noff - 1
   do j = 1, nslot
      keep(j) = keep(j) .and. count(is_finite(raw(i + 1:nd:noff, j, 1))) >= mind
   end do
end do
nkeep = count(keep)
keep_idx = pack([(j, j=1, nslot)], keep)
allocate (observed(nkeep, 2), components(nkeep, 2, 2))
observed = nan(); components = nan()
allocate (scales(nkeep, 3), means(nkeep, 3))
if (nkeep > 0) then
   pairs = raw(:, keep_idx, :)
   do j = 1, nkeep
      do s = 1, 3
         allocate (fin(nd))
         fin = .not. is_nan(pairs(:, j, s))
         means(j, s) = sum(pairs(:, j, s), mask=fin)/count(fin)
         scales(j, s) = sqrt(sum((pairs(:, j, s) - means(j, s))**2, mask=fin)/count(fin))
         if (scales(j, s) > 0.0_dp) then
            pairs(:, j, s) = (pairs(:, j, s) - means(j, s))/scales(j, s)
         else
            pairs(:, j, s) = pairs(:, j, s) - means(j, s)
         end if
         deallocate (fin)
      end do
   end do
   do i = 0, noff - 1
      do j = 1, nkeep
         sub = pairs(i + 1:nd:noff, j, 3)
         allocate (flat_mask(size(sub)))
         flat_mask = .not. is_nan(sub)
         if (any(flat_mask)) then
            mx = maxval(sub, mask=flat_mask); mn = minval(sub, mask=flat_mask)
            if (mx == mn) pairs(i + 1:nd:noff, j, 3) = merge(0.0_dp, nan(), flat_mask)
         end if
         deallocate (flat_mask)
      end do
   end do
   ! _block_moments: mom(stat, offset, asset, block)
   allocate (mom(9, noff, nkeep, nb))
   mom = 0.0_dp
   do t = 1, nd
      do j = 1, nkeep
         if (.not. is_finite(pairs(t, j, 1))) cycle
         associate (pr => pairs(t, j, 1), mo => pairs(t, j, 2), tg => pairs(t, j, 3))
            mom(:, phase(t) + 1, j, blocks(t) + 1) = mom(:, phase(t) + 1, j, blocks(t) + 1) + &
               [1.0_dp, pr, mo, tg, pr*pr, mo*mo, tg*tg, pr*tg, mo*tg]
         end associate
      end do
   end do
   wsum = sum(mom, dim=4)
   allocate (change(nkeep, 2))
   call asset_fits(wsum, scales(:, 3), mind, change, components)
   observed = change
end if
! ---- populations: column 2*(g-1) + metric, g = 1 (Total), 2.. (groups)
ncol = 2*(ng + 1)
allocate (pop(nkeep, ncol))
do g = 1, ng + 1
   do metric = 1, 2
      col = 2*(g - 1) + metric
      if (nkeep > 0) then
         pop(:, col) = member(keep_idx, g) .and. is_finite(observed(:, metric))
      end if
   end do
end do
have_samples = .false.
if (k >= 2 .and. any(pop)) then
   ! _resample
   have_samples = .true.
   allocate (samples(ndraw, ncol), w(nb))
   samples = nan()
   if (present(block_weights)) then
      if (size(block_weights, 1) /= ndraw .or. size(block_weights, 2) /= nb) &
         call qis_error('block_weights must have shape (draws, time_blocks)')
   else
      call rng_seed(sd + 7919*horizon)
   end if
   do d = 1, ndraw
      if (present(block_weights)) then
         w = block_weights(d, :)
      else
         w = 0.0_dp
         do i = 1, nb
            b = rng_int(1, nb)
            w(b) = w(b) + 1.0_dp
         end do
      end if
      wsum = 0.0_dp
      do b = 1, nb
         if (w(b) /= 0.0_dp) wsum = wsum + w(b)*mom(:, :, :, b)
      end do
      call asset_fits(wsum, scales(:, 3), 2, change)
      do col = 1, ncol
         if (any(pop(:, col))) samples(d, col) = np_median(pack(change(:, mod(col - 1, 2) + 1), pop(:, col)))
      end do
   end do
end if
! ---- table
allocate (rows(ncol))
do col = 1, ncol
   g = (col - 1)/2 + 1
   metric = mod(col - 1, 2) + 1
   cnt = 0
   if (nkeep > 0) cnt = count(pop(:, col))
   rows(col)%lag = lbl
   rows(col)%lag_rows = horizon
   rows(col)%group = group_total
   if (g > 1) rows(col)%group = gl(g - 1)
   rows(col)%metric = metric
   rows(col)%n_assets = cnt
   rows(col)%effect = nan()
   rows(col)%candidate_median = nan()
   rows(col)%reference_median = nan()
   if (cnt > 0) then
      rows(col)%effect = np_median(pack(observed(:, metric), pop(:, col)))
      rows(col)%candidate_median = np_median(pack(components(:, metric, 1), pop(:, col)))
      rows(col)%reference_median = np_median(pack(components(:, metric, 2), pop(:, col)))
   end if
   rows(col)%time_blocks = k
   if (k > 0) then
      rows(col)%min_block_rows = real(minval(lengths), dp)
      rows(col)%max_block_rows = real(maxval(lengths), dp)
   else
      rows(col)%min_block_rows = nan()
      rows(col)%max_block_rows = nan()
   end if
   rows(col)%draws = 0
   rows(col)%undefined_draws = 0
   rows(col)%ci95_low = nan(); rows(col)%ci95_high = nan(); rows(col)%p_one_sided = nan()
   if (cnt == 0) then
      rows(col)%status = status_no_qualifying_assets
   else
      rows(col)%status = status_fewer_than_two_blocks
   end if
   if (cnt > 0 .and. have_samples) then
      vals = samples(:, col)
      fin = is_finite(vals)
      missing = count(.not. fin)
      effect = rows(col)%effect
      exceed = missing + count(fin .and. (vals - effect >= effect))
      call bootstrap_interval(vals, effect, fin, metric, lo, hi)
      if (any(fin)) then
         rows(col)%status = status_ok
      else
         rows(col)%status = status_all_draws_undefined
      end if
      rows(col)%draws = ndraw
      rows(col)%undefined_draws = missing
      rows(col)%ci95_low = lo
      rows(col)%ci95_high = hi
      rows(col)%p_one_sided = real(1 + exceed, dp)/real(1 + ndraw, dp)
   end if
end do
end function compute_paired_lag_tests

pure integer function bsearch(a, v) result(j)
! position of v in the increasing array a, 0 when absent
integer, intent(in) :: a(:), v
integer :: lo, hi, mid
j = 0
lo = 1; hi = size(a)
do while (lo <= hi)
   mid = (lo + hi)/2
   if (a(mid) == v) then
      j = mid
      return
   else if (a(mid) < v) then
      lo = mid + 1
   else
      hi = mid - 1
   end if
end do
end function bsearch

subroutine adjust_paired_tests(rows, p_holm_family, p_holm_in_group, all_lags)
! adjust_paired_tests: Holm over the full planned family (untestable cells counted with p=1
! and reported as NaN), Holm across lags within each group, and the per-group all-lags
! conjunction p = max over lags with its Holm adjustment across groups. Supply rows with
! unique (group, lag) keys, i.e. one metric at a time, as assemble_paired_history_sensitivity
real(dp), allocatable, intent(out) :: p_holm_family(:), p_holm_in_group(:)
type(paired_lag_test_row), intent(in) :: rows(:)
type(paired_all_lags_row), allocatable, intent(out) :: all_lags(:)
real(dp), allocatable :: p(:), adj(:), pg(:), pall(:)
integer, allocatable :: order(:), members(:)
integer :: n, i, g
n = size(rows)
p = rows%p_one_sided
allocate (adj(n), p_holm_family(n), p_holm_in_group(n))
call adjust_pvalues(merge(1.0_dp, p, is_nan(p)), adj)
p_holm_family = merge(nan(), adj, is_nan(p))
allocate (order(0))
do i = 1, n
   if (.not. any(order == rows(i)%group)) order = [order, rows(i)%group]
end do
allocate (all_lags(size(order)))
do g = 1, size(order)
   members = pack([(i, i=1, n)], rows%group == order(g))
   pg = p(members)
   if (allocated(adj)) deallocate (adj)
   allocate (adj(size(pg)))
   call adjust_pvalues(merge(1.0_dp, pg, is_nan(pg)), adj)
   p_holm_in_group(members) = merge(nan(), adj, is_nan(pg))
   all_lags(g)%group = order(g)
   all_lags(g)%n_lags = size(pg)
   all_lags(g)%n_tested = count(.not. is_nan(pg))
   all_lags(g)%positive_lags = count(rows(members)%effect > 0.0_dp)
   if (all(.not. is_nan(pg))) then
      all_lags(g)%p_all_lags = maxval(pg)
   else
      all_lags(g)%p_all_lags = nan()
   end if
end do
pall = all_lags%p_all_lags
deallocate (adj)
allocate (adj(size(pall)))
call adjust_pvalues(merge(1.0_dp, pall, is_nan(pall)), adj)
all_lags%p_all_lags_holm = merge(nan(), adj, is_nan(pall))
end subroutine adjust_paired_tests

end module qis_paired_signal_inference
