! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/signal_ic.py: dated ICs on matched cross-sections, per-asset
! time-series ICs and slopes, the dispersion of dated ICs, the weighted IC summary with HAC
! inference, and the point-in-time standardisation of scores.
!
! Data mapping (pandas -> Fortran):
! - observations (one row per group, horizon, formation_date, realisation_date and asset) is
!   ic_panel_t: parallel arrays; the group_by columns are folded into one integer scope code,
!   the requested signals and targets are the columns of signals(nobs, ns), targets(nobs, nt)
!   and signal / target identifiers are column numbers; reference_target is a column number.
! - samples are numbered: 1 = 'common' (all targets), 1 + k = '{ref}_vs_{t}' for the k-th
!   non-reference target t (target order), nt + 1 = 'available_{ref}' (see sample_targets).
! - string enums (ICStatus, ICInferenceStatus, weighting) are integer parameters.
! - dated / summary tables are arrays of derived types. Skipped: the persisted identity hashes
!   (ic_scope_id, ic_window_id, ic_panel_id: sha256 of pandas object hashes), the JSON
!   score_family / sample_targets labels and the method / reference_target metadata columns.
module qis_signal_ic
use, intrinsic :: iso_fortran_env, only: int64
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_np_ops, only: argsort
use qis_regression, only: estimate_hac_regression, hac_regression_result, matrix_rank
use qis_linalg, only: lstsq
use qis_quantile_buckets, only: compute_bucket_codes
use qis_signal_diagnostics, only: ic_correlation, IC_SPEARMAN, IC_PEARSON
implicit none
private
public :: ic_panel_t, dated_ic_t, per_asset_ic_t, ic_dispersion_t, series_estimate_t, &
   ic_summary_row_t, signal_ic_report_t, IC_INSUFFICIENT_ASSETS, IC_INSUFFICIENT_DATES, &
   IC_CONSTANT_SCORE, IC_CONSTANT_TARGET, IC_OK, IC_NONFINITE_SLOPE, &
   INF_INSUFFICIENT_HISTORY, INF_INSUFFICIENT_DATES, INF_ZERO_DISPERSION, INF_OK, &
   WEIGHTING_EQUAL, WEIGHTING_ROLLING, WEIGHTING_EWMA, EXTRA_SLOPE, EXTRA_JOINT_SLOPE, &
   EXTRA_QUANTILE_SPREAD, EXTRA_PAYOFF, EXTRA_PAYOFF_TIMING, EXTRA_PAYOFF_SELECTION, &
   EXTRA_QUANTILE_BASE, IC_SPEARMAN, IC_PEARSON, n_samples, sample_targets, lex_order, &
   standardise_scores_at_formation, compute_matched_signal_ic, compute_per_asset_ic, &
   compute_dated_ic_dispersion, compute_signal_ic_summary, estimate_series, horizon_span, &
   matched_ic, ols_slope, per_asset_slope, dated_value

! ICStatus (IC_NONFINITE_SLOPE is the extra 'nonfinite_slope' slope status)
integer, parameter :: IC_INSUFFICIENT_ASSETS = 1, IC_INSUFFICIENT_DATES = 2, &
   IC_CONSTANT_SCORE = 3, IC_CONSTANT_TARGET = 4, IC_OK = 5, IC_NONFINITE_SLOPE = 6
! ICInferenceStatus
integer, parameter :: INF_INSUFFICIENT_HISTORY = 1, INF_INSUFFICIENT_DATES = 2, &
   INF_ZERO_DISPERSION = 3, INF_OK = 4
! summary weighting
integer, parameter :: WEIGHTING_EQUAL = 1, WEIGHTING_ROLLING = 2, WEIGHTING_EWMA = 3
! extra_values of compute_signal_ic_summary; quantile_k is EXTRA_QUANTILE_BASE + k
integer, parameter :: EXTRA_SLOPE = 1, EXTRA_JOINT_SLOPE = 2, EXTRA_QUANTILE_SPREAD = 3, &
   EXTRA_PAYOFF = 4, EXTRA_PAYOFF_TIMING = 5, EXTRA_PAYOFF_SELECTION = 6, &
   EXTRA_QUANTILE_BASE = 100
real(dp), parameter :: qnan = transfer(9221120237041090560_int64, 1.0_dp)

type :: ic_panel_t
   ! the point-in-time observation panel
   integer, allocatable :: scope(:), horizon(:), formation_date(:), realisation_date(:), asset(:)
   logical, allocatable :: eligible(:)
   real(dp), allocatable :: signals(:, :), targets(:, :)
end type ic_panel_t

type :: dated_ic_t
   ! one row of the dated IC table of compute_matched_signal_ic (also the input row of
   ! compute_signal_ic_summary and compute_dated_ic_dispersion)
   integer :: scope = 0, horizon = 0, formation_date = 0, realisation_date = 0
   integer :: sample = 1, signal = 1, target = 1, status = IC_OK
   real(dp) :: n_assets = qnan, ic = qnan, ic_minus_reference = qnan
   real(dp) :: slope = qnan, joint_slope = qnan, quantile_spread = qnan
   real(dp) :: payoff = qnan, payoff_timing = qnan, payoff_selection = qnan
   real(dp), allocatable :: quantiles(:)
end type dated_ic_t

type :: per_asset_ic_t
   ! one row of compute_per_asset_ic
   integer :: scope = 0, horizon = 0, asset = 0, sample = 1, signal = 1, target = 1
   integer :: n_dates = 0, status = IC_OK, min_dates = 0, as_of = 0
   real(dp) :: ic = qnan, ic_minus_reference = qnan
   integer :: n_windows = 0, n_eligible = 0, n_missing_score = 0, n_missing_target = 0
   real(dp) :: slope = qnan
   integer :: slope_status = 0
end type per_asset_ic_t

type :: ic_dispersion_t
   ! one row of compute_dated_ic_dispersion
   integer :: scope = 0, horizon = 0, sample = 1, signal = 1, target = 1, n_dates = 0, as_of = 0
   real(dp) :: observed_std = qnan, null_std = qnan, dispersion_ratio = qnan
end type ic_dispersion_t

type :: series_estimate_t
   ! _SeriesEstimate (n_selected = len(weights))
   integer :: n_valid = 0, n_selected = 0, effective_lags = 0, status = INF_INSUFFICIENT_DATES
   real(dp) :: effective_n = 0.0_dp, mean = qnan, std = qnan, ic_ir = qnan, hit_rate = qnan
   real(dp) :: se = qnan, lower = qnan, upper = qnan, pvalue = qnan
end type series_estimate_t

type :: ic_summary_row_t
   ! one row of SignalICReport.summary: ic holds n_valid, n_selected, effective_n, mean_ic,
   ! std_ic, ic_ir, hit_rate, ic_hac_se, ic_lower, ic_upper, ic_pvalue, inference and
   ! effective_hac_lags; paired the matching fields of ic_minus_reference; extra(k) those of
   ! extra_values(k)
   integer :: scope = 0, horizon = 0, sample = 1, signal = 1, target = 1, n_windows = 0
   real(dp) :: mean_n_assets = qnan, ewma_span = qnan
   type(series_estimate_t) :: ic, paired
   type(series_estimate_t), allocatable :: extra(:)
end type ic_summary_row_t

type :: signal_ic_report_t
   ! SignalICReport: dated rows through the cutoff sorted by realisation date, with weights
   type(dated_ic_t), allocatable :: dated(:)
   real(dp), allocatable :: weight(:), paired_weight(:)
   type(ic_summary_row_t), allocatable :: summary(:)
   integer :: as_of = 0, weighting = WEIGHTING_EQUAL, rolling_span = 0, warmup_periods = 12, &
      hac_lags = 3
   real(dp) :: confidence_level = 0.95_dp
end type signal_ic_report_t

contains

! ============================================================ helpers

function lex_order(keys) result(ord)
! stable lexicographic order of the rows of an integer key table (pandas sort / groupby)
integer, intent(in) :: keys(:, :)
integer :: ord(size(keys, 1))
integer :: p(size(keys, 1)), i, k
ord = [(i, i=1, size(keys, 1))]
do k = size(keys, 2), 1, -1
   p = argsort(real(keys(ord, k), dp))
   ord = ord(p)
end do
end function lex_order

pure integer function n_samples(n_targets)
! number of matched samples: common, one per non-reference target, available reference
integer, intent(in) :: n_targets
n_samples = n_targets + 1
end function n_samples

function sample_targets(n_targets, reference_target, sample) result(t)
! target columns of a sample (_matched_panel samples)
integer, intent(in) :: n_targets, reference_target, sample
integer, allocatable :: t(:)
integer :: i, k
if (sample == 1) then
   t = [(i, i=1, n_targets)]
else if (sample == n_targets + 1) then
   t = [reference_target]
else
   k = 0
   do i = 1, n_targets
      if (i == reference_target) cycle
      k = k + 1
      if (k == sample - 1) t = [reference_target, i]
   end do
end if
end function sample_targets

subroutine check_panel(obs, reference_target)
! _matched_panel validation
type(ic_panel_t), intent(in) :: obs
integer, intent(in) :: reference_target
integer :: n
n = size(obs%asset)
if (size(obs%signals, 2) == 0 .or. size(obs%targets, 2) == 0 .or. reference_target < 1 .or. &
   reference_target > size(obs%targets, 2)) &
   call qis_error('supply signals and targets including the reference_target')
if (size(obs%scope) /= n .or. size(obs%horizon) /= n .or. size(obs%formation_date) /= n .or. &
   size(obs%realisation_date) /= n .or. size(obs%eligible) /= n .or. &
   size(obs%signals, 1) /= n .or. size(obs%targets, 1) /= n) &
   call qis_error('observation columns must have the same length')
if (any(obs%formation_date >= obs%realisation_date)) &
   call qis_error('formation_date must precede realisation_date')
end subroutine check_panel

function window_keys(obs) result(k)
type(ic_panel_t), intent(in) :: obs
integer :: k(size(obs%asset), 4)
k(:, 1) = obs%scope; k(:, 2) = obs%horizon
k(:, 3) = obs%formation_date; k(:, 4) = obs%realisation_date
end function window_keys

logical function has_duplicates(keys) result(dup)
! any repeated row of an integer key table
integer, intent(in) :: keys(:, :)
integer :: ord(size(keys, 1)), i
dup = .false.
ord = lex_order(keys)
do i = 2, size(ord)
   if (all(keys(ord(i), :) == keys(ord(i - 1), :))) then
      dup = .true.
      return
   end if
end do
end function has_duplicates

subroutine next_group(keys, ord, i, j)
! end j of the run of equal keys starting at sorted position i
integer, intent(in) :: keys(:, :), ord(:), i
integer, intent(out) :: j
j = i
do while (j < size(ord))
   if (any(keys(ord(j + 1), :) /= keys(ord(i), :))) exit
   j = j + 1
end do
end subroutine next_group

subroutine matched_samples(obs, rows, reference_target, sample, mask, coverage)
! _matched_samples: eligible rows with every score finite and the sample's targets finite;
! coverage = (len(window), n_eligible, n_missing_score, n_missing_target)
type(ic_panel_t), intent(in) :: obs
integer, intent(in) :: rows(:), reference_target, sample
logical, allocatable, intent(out) :: mask(:)
integer, intent(out) :: coverage(4)
logical :: scored(size(rows))
integer, allocatable :: st(:)
integer :: j, n_eligible, n_scored
scored = obs%eligible(rows)
n_eligible = count(scored)
do j = 1, size(obs%signals, 2)
   scored = scored .and. is_finite(obs%signals(rows, j))
end do
n_scored = count(scored)
mask = scored
st = sample_targets(size(obs%targets, 2), reference_target, sample)
do j = 1, size(st)
   mask = mask .and. is_finite(obs%targets(rows, st(j)))
end do
coverage = [size(rows), n_eligible, n_eligible - n_scored, n_scored - count(mask)]
end subroutine matched_samples

subroutine matched_ic(score, outcome, reference_scale, min_count, method, insufficient, ic, &
   status)
! _matched_ic: correlation of matched scores and outcomes with its status
real(dp), intent(in) :: score(:), outcome(:), reference_scale
integer, intent(in) :: min_count, method, insufficient
real(dp), intent(out) :: ic
integer, intent(out) :: status
real(dp) :: scale
ic = nan()
if (size(score) < min_count) then
   status = insufficient
   return
end if
if (all(score == score(1))) then
   status = IC_CONSTANT_SCORE
   return
end if
scale = max(reference_scale, maxval(abs(outcome)))
if (maxval(outcome) - minval(outcome) <= 8.0_dp*epsilon(1.0_dp)*scale) then
   status = IC_CONSTANT_TARGET
   return
end if
ic = ic_correlation(score, outcome, method)
status = IC_OK
end subroutine matched_ic

function center_outcome(outcome) result(c)
! _center_outcome: exact zeros for a constant outcome
real(dp), intent(in) :: outcome(:)
real(dp) :: c(size(outcome))
if (all(outcome == outcome(1))) then
   c = 0.0_dp
else
   c = outcome - sum(outcome)/size(outcome)
end if
end function center_outcome

real(dp) function ols_slope(score, outcome) result(b)
! _ols_slope: coefficient of the score in the OLS of the outcome on the score with intercept
real(dp), intent(in) :: score(:), outcome(:)
real(dp) :: centred(size(score))
centred = score - sum(score)/size(score)
b = dot_product(centred, center_outcome(outcome))/dot_product(centred, centred)
end function ols_slope

subroutine per_asset_slope(score, outcome, status, slope, slope_status)
! _per_asset_slope: matched slope with exact binary rescaling (frexp / ldexp)
real(dp), intent(in) :: score(:), outcome(:)
integer, intent(in) :: status
real(dp), intent(out) :: slope
integer, intent(out) :: slope_status
real(dp), allocatable :: x(:), y(:)
integer :: x_exp, y_exp
slope = nan()
if (status /= IC_OK .and. status /= IC_CONSTANT_TARGET) then
   slope_status = status
   return
end if
x_exp = exponent(maxval(abs(score)))
y_exp = exponent(maxval(abs(outcome)))
x = scale(score, -x_exp)
y = scale(outcome, -y_exp)
slope = ols_slope(x - x(1), y - y(1))
if (is_finite(slope)) slope = scale(slope, y_exp - x_exp)
if (.not. is_finite(slope)) then
   slope = nan()
   slope_status = IC_NONFINITE_SLOPE
   return
end if
slope_status = IC_OK
end subroutine per_asset_slope

! ============================================================ standardisation

function standardise_scores_at_formation(scope, horizon, asset, formation_date, signals, &
   min_history) result(z)
! standardise_scores_at_formation: (s - expanding mean) / expanding population SD of each
! asset's finite history through formation (scope, horizon, asset); repeated windows with the
! same clock must agree and count once; short or constant histories give NaN
integer, intent(in) :: scope(:), horizon(:), asset(:), formation_date(:)
real(dp), intent(in) :: signals(:, :)
integer, intent(in), optional :: min_history
real(dp) :: z(size(signals, 1), size(signals, 2))
integer :: mh, n, i, j, k, m, rep(size(asset)), nh
integer, allocatable :: keys(:, :), ord(:), hist(:)
real(dp) :: v(size(signals, 1), size(signals, 2)), mean, sd, s
logical :: first(size(asset))
real(dp), allocatable :: h(:)
mh = 12
if (present(min_history)) mh = min_history
if (mh < 1) call qis_error('min_history must be a positive integer')
n = size(asset)
z = nan()
if (n == 0) return
v = signals
where (.not. is_finite(v)) v = nan()
! clock duplicates: identical rows collapse, conflicting scores raise
allocate (keys(n, 4))
keys(:, 1) = scope; keys(:, 2) = horizon; keys(:, 3) = asset; keys(:, 4) = formation_date
ord = lex_order(keys)
first = .true.
do i = 1, n
   rep(ord(i)) = ord(i)
   if (i > 1) then
      if (all(keys(ord(i), :) == keys(ord(i - 1), :))) then
         rep(ord(i)) = rep(ord(i - 1))
         first(ord(i)) = .false.
         do j = 1, size(v, 2)
            if (.not. (v(ord(i), j) == v(rep(ord(i)), j) .or. (is_nan(v(ord(i), j)) .and. &
               is_nan(v(rep(ord(i)), j))))) &
               call qis_error('conflicting scores at the same formation date')
         end do
      end if
   end if
end do
! histories: unique clocks of each (scope, horizon, asset), ordered by formation date
ord = lex_order(keys)
i = 1
do while (i <= n)
   k = i
   do while (k < n)
      if (any(keys(ord(k + 1), 1:3) /= keys(ord(i), 1:3))) exit
      k = k + 1
   end do
   hist = pack(ord(i:k), first(ord(i:k)))
   i = k + 1
   nh = size(hist)
   do j = 1, size(v, 2)
      do m = 1, nh
         s = v(hist(m), j)
         h = pack(v(hist(1:m), j), .not. is_nan(v(hist(1:m), j)))
         if (size(h) < mh) cycle
         if (is_nan(s)) cycle
         if (all(h == h(1))) cycle
         mean = sum(h)/size(h)
         sd = sqrt(sum((h - mean)**2)/size(h))
         if (sd > 0.0_dp) z(hist(m), j) = (s - mean)/sd
      end do
   end do
end do
do i = 1, n
   z(i, :) = z(rep(i), :)
end do
end function standardise_scores_at_formation

! ============================================================ dated matched IC

function compute_matched_signal_ic(obs, reference_target, min_obs_per_date, method, slopes, &
   n_quantiles, payoffs) result(dated)
! compute_matched_signal_ic: dated ICs of every signal and target of each window on the
! common, pairwise and available-reference matched samples
type(ic_panel_t), intent(in) :: obs
integer, intent(in) :: reference_target
integer, intent(in), optional :: min_obs_per_date, method, n_quantiles
logical, intent(in), optional :: slopes, payoffs
type(dated_ic_t), allocatable :: dated(:)
integer :: mo, meth, nq, nt, ns, i, j, s, isg, it, nrow, cov(4), ierr, k, rank
logical :: do_slopes, do_payoffs, any_ok
integer, allocatable :: keys(:, :), ord(:), rows(:), st(:), sel(:), codes(:)
logical, allocatable :: mask(:)
real(dp), allocatable :: ic(:, :), joint(:, :), design(:, :), coef(:), score(:), outcome(:)
integer, allocatable :: status(:, :)
real(dp) :: ref_scale
type(dated_ic_t) :: row
mo = 5; meth = IC_SPEARMAN; nq = 0
do_slopes = .false.; do_payoffs = .false.
if (present(min_obs_per_date)) mo = min_obs_per_date
if (present(method)) meth = method
if (present(n_quantiles)) nq = n_quantiles
if (present(slopes)) do_slopes = slopes
if (present(payoffs)) do_payoffs = payoffs
if (mo < 2) call qis_error('min_obs_per_date must be an integer of at least two')
if (present(n_quantiles)) then
   if (nq < 2) call qis_error('n_quantiles must be an integer of at least two, got '//str(nq))
end if
if (meth /= IC_SPEARMAN .and. meth /= IC_PEARSON) &
   call qis_error("IC method must be one of ['pearson', 'spearman']")
call check_panel(obs, reference_target)
nt = size(obs%targets, 2); ns = size(obs%signals, 2)
keys = window_keys(obs)
if (has_duplicates(reshape([keys, reshape(obs%asset, [size(obs%asset), 1])], &
   [size(obs%asset), 5]))) call qis_error('duplicate asset within a group and decision window')
ord = lex_order(keys)
allocate (dated(max(1, size(ord)*n_samples(nt)*ns*nt)))
nrow = 0
i = 1
do while (i <= size(ord))
   call next_group(keys, ord, i, j)
   rows = ord(i:j)
   i = j + 1
   do s = 1, n_samples(nt)
      call matched_samples(obs, rows, reference_target, s, mask, cov)
      sel = pack(rows, mask)
      st = sample_targets(nt, reference_target, s)
      ref_scale = 0.0_dp
      if (size(sel) > 0) ref_scale = maxval(abs(obs%targets(sel, reference_target)))
      allocate (ic(ns, size(st)), status(ns, size(st)), joint(ns, size(st)))
      do isg = 1, ns
         do it = 1, size(st)
            call matched_ic(obs%signals(sel, isg), obs%targets(sel, st(it)), ref_scale, mo, meth, &
               IC_INSUFFICIENT_ASSETS, ic(isg, it), status(isg, it))
         end do
      end do
      ! _joint_slopes
      joint = nan()
      if (do_slopes) then
         do it = 1, size(st)
            if (any(status(:, it) /= IC_OK .and. status(:, it) /= IC_CONSTANT_TARGET)) cycle
            outcome = obs%targets(sel, st(it))
            if (ns == 1) then
               joint(1, it) = ols_slope(obs%signals(sel, 1), outcome)
               cycle
            end if
            allocate (design(size(sel), ns))
            do isg = 1, ns
               design(:, isg) = obs%signals(sel, isg) - sum(obs%signals(sel, isg))/size(sel)
            end do
            rank = matrix_rank(design)
            if (rank >= ns) then
               coef = lstsq(design, center_outcome(outcome))
               joint(:, it) = coef
            end if
            deallocate (design)
         end do
      end if
      do isg = 1, ns
         score = obs%signals(sel, isg)
         ierr = 1
         if (nq > 0) then
            any_ok = any(status(isg, :) == IC_OK)
            if (any_ok) codes = compute_bucket_codes(score, nq, ierr=ierr)
         end if
         do it = 1, size(st)
            outcome = obs%targets(sel, st(it))
            row = dated_ic_t()
            row%scope = obs%scope(rows(1)); row%horizon = obs%horizon(rows(1))
            row%formation_date = obs%formation_date(rows(1))
            row%realisation_date = obs%realisation_date(rows(1))
            row%sample = s; row%signal = isg; row%target = st(it)
            row%n_assets = size(sel)
            row%ic = ic(isg, it)
            row%status = status(isg, it)
            row%ic_minus_reference = nan()
            if (st(it) /= reference_target) row%ic_minus_reference = ic(isg, it) - &
               ic(isg, findloc(st, reference_target, 1))
            if (do_slopes) then
               if (status(isg, it) == IC_OK .or. status(isg, it) == IC_CONSTANT_TARGET) &
                  row%slope = ols_slope(score, outcome)
               row%joint_slope = joint(isg, it)
            end if
            if (nq > 0) then
               allocate (row%quantiles(nq))
               row%quantiles = nan()
               if (status(isg, it) == IC_OK .and. ierr == 0) then
                  do k = 0, nq - 1
                     row%quantiles(k + 1) = sum(outcome, mask=codes == k)/count(codes == k)
                  end do
                  row%quantile_spread = row%quantiles(nq) - row%quantiles(1)
               end if
            end if
            if (do_payoffs .and. size(score) >= mo) then
               row%payoff = sum(score*outcome)/size(score)
               row%payoff_timing = (sum(score)/size(score))*(sum(outcome)/size(outcome))
               row%payoff_selection = row%payoff - row%payoff_timing
            end if
            nrow = nrow + 1
            dated(nrow) = row
         end do
      end do
      deallocate (ic, status, joint)
   end do
end do
dated = dated(:nrow)
end function compute_matched_signal_ic

! ============================================================ per-asset IC

integer function realised_cutoff(dates, as_of) result(cutoff)
! _realised_history: inclusive cutoff, the latest realisation by default
integer, intent(in) :: dates(:)
integer, intent(in), optional :: as_of
if (present(as_of)) then
   cutoff = as_of
else
   cutoff = maxval(dates)
end if
end function realised_cutoff

function compute_per_asset_ic(obs, reference_target, min_dates, method, as_of, slopes) &
   result(res)
! compute_per_asset_ic: each asset's IC (and slope) across its matched dates, per scope,
! horizon, sample, signal and target
type(ic_panel_t), intent(in) :: obs
integer, intent(in) :: reference_target
integer, intent(in), optional :: min_dates, method, as_of
logical, intent(in), optional :: slopes
type(per_asset_ic_t), allocatable :: res(:)
integer :: md, meth, cutoff, nt, ns, i, j, s, isg, it, nrow, cov(4)
logical :: do_slopes
integer, allocatable :: keys(:, :), ord(:), rows(:), sel(:), st(:), realised(:), k5(:, :)
logical, allocatable :: mask(:)
real(dp), allocatable :: ic(:)
integer, allocatable :: status(:)
real(dp) :: scale
type(per_asset_ic_t) :: row
md = 12; meth = IC_SPEARMAN; do_slopes = .false.
if (present(min_dates)) md = min_dates
if (present(method)) meth = method
if (present(slopes)) do_slopes = slopes
if (md < 2) call qis_error('min_dates must be an integer of at least two')
if (meth /= IC_SPEARMAN .and. meth /= IC_PEARSON) &
   call qis_error("IC method must be one of ['pearson', 'spearman']")
call check_panel(obs, reference_target)
nt = size(obs%targets, 2); ns = size(obs%signals, 2)
allocate (res(0))
if (size(obs%asset) == 0) return
keys = window_keys(obs)
if (has_duplicates(reshape([keys, reshape(obs%asset, [size(obs%asset), 1])], &
   [size(obs%asset), 5]))) call qis_error('duplicate asset within a group and decision window')
cutoff = realised_cutoff(obs%realisation_date, as_of)
realised = pack([(i, i=1, size(obs%asset))], obs%realisation_date <= cutoff)
allocate (k5(size(realised), 4))
k5(:, 1) = obs%scope(realised); k5(:, 2) = obs%horizon(realised)
k5(:, 3) = obs%asset(realised); k5(:, 4) = obs%formation_date(realised)
if (has_duplicates(k5)) call qis_error('duplicate formation_date within an asset and horizon')
k5(:, 4) = obs%realisation_date(realised)
if (has_duplicates(k5)) call qis_error('duplicate realisation_date within an asset and horizon')
keys = k5(:, 1:3)
ord = lex_order(keys)
deallocate (res)
allocate (res(size(realised)*n_samples(nt)*ns*nt))
nrow = 0
i = 1
do while (i <= size(ord))
   call next_group(keys, ord, i, j)
   rows = realised(ord(i:j))
   i = j + 1
   do s = 1, n_samples(nt)
      call matched_samples(obs, rows, reference_target, s, mask, cov)
      sel = pack(rows, mask)
      st = sample_targets(nt, reference_target, s)
      scale = 0.0_dp
      if (size(sel) > 0) scale = maxval(abs(obs%targets(sel, reference_target)))
      allocate (ic(size(st)), status(size(st)))
      do isg = 1, ns
         do it = 1, size(st)
            call matched_ic(obs%signals(sel, isg), obs%targets(sel, st(it)), scale, md, meth, &
               IC_INSUFFICIENT_DATES, ic(it), status(it))
         end do
         do it = 1, size(st)
            row = per_asset_ic_t()
            row%scope = obs%scope(rows(1)); row%horizon = obs%horizon(rows(1))
            row%asset = obs%asset(rows(1))
            row%sample = s; row%signal = isg; row%target = st(it)
            row%n_dates = size(sel); row%ic = ic(it); row%status = status(it)
            row%ic_minus_reference = nan()
            if (st(it) /= reference_target) row%ic_minus_reference = ic(it) - &
               ic(findloc(st, reference_target, 1))
            row%min_dates = md; row%as_of = cutoff
            row%n_windows = cov(1); row%n_eligible = cov(2)
            row%n_missing_score = cov(3); row%n_missing_target = cov(4)
            if (do_slopes) then
               if (size(sel) > 0) then
                  call per_asset_slope(obs%signals(sel, isg), obs%targets(sel, st(it)), &
                     status(it), row%slope, row%slope_status)
               else
                  row%slope = nan(); row%slope_status = status(it)
               end if
            end if
            nrow = nrow + 1
            res(nrow) = row
         end do
      end do
      deallocate (ic, status)
   end do
end do
res = res(:nrow)
end function compute_per_asset_ic

! ============================================================ dispersion

function group_key(d) result(k)
type(dated_ic_t), intent(in) :: d
integer :: k(5)
k = [d%scope, d%horizon, d%sample, d%signal, d%target]
end function group_key

subroutine first_appearance_groups(dated, idx, gid, ngroups)
! groupby(keys, sort=False): group number of each row of dated(idx) by first appearance
type(dated_ic_t), intent(in) :: dated(:)
integer, intent(in) :: idx(:)
integer, allocatable, intent(out) :: gid(:)
integer, intent(out) :: ngroups
integer :: keys(size(idx), 5), i, k
integer :: ord(size(idx))
integer, allocatable :: first(:), perm(:), inv(:)
allocate (gid(size(idx)))
do i = 1, size(idx)
   keys(i, :) = group_key(dated(idx(i)))
end do
ord = lex_order(keys)
! label runs of equal keys, then renumber by first appearance
gid = 0
allocate (first(size(idx)))
ngroups = 0
i = 1
do while (i <= size(ord))
   k = i
   do while (k < size(ord))
      if (any(keys(ord(k + 1), :) /= keys(ord(i), :))) exit
      k = k + 1
   end do
   ngroups = ngroups + 1
   gid(ord(i:k)) = ngroups
   first(ngroups) = minval(ord(i:k))
   i = k + 1
end do
! rank groups by first appearance
perm = argsort(real(first(:ngroups), dp))
allocate (inv(ngroups))
do k = 1, ngroups
   inv(perm(k)) = k
end do
do i = 1, size(idx)
   gid(i) = inv(gid(i))
end do
end subroutine first_appearance_groups

function compute_dated_ic_dispersion(dated_ic, as_of) result(res)
! compute_dated_ic_dispersion: sample SD of the finite dated ICs against the changing-basket
! null sqrt(mean(1 / (n_assets - 1))) on the same dates
type(dated_ic_t), intent(in) :: dated_ic(:)
integer, intent(in), optional :: as_of
type(ic_dispersion_t), allocatable :: res(:)
integer :: cutoff, ng, g, i
integer, allocatable :: idx(:), gid(:), rows(:), k6(:, :)
real(dp), allocatable :: v(:), c(:)
allocate (res(0))
if (size(dated_ic) == 0) return
cutoff = realised_cutoff(dated_ic%realisation_date, as_of)
idx = pack([(i, i=1, size(dated_ic))], dated_ic%realisation_date <= cutoff)
allocate (k6(size(idx), 6))
do i = 1, size(idx)
   k6(i, 1:5) = group_key(dated_ic(idx(i)))
   k6(i, 6) = dated_ic(idx(i))%realisation_date
end do
if (has_duplicates(k6)) call qis_error('duplicate realisation_date within a dated IC group')
call first_appearance_groups(dated_ic, idx, gid, ng)
deallocate (res)
allocate (res(ng))
do g = 1, ng
   rows = pack(idx, gid == g)
   v = pack(dated_ic(rows)%ic, is_finite(dated_ic(rows)%ic))
   c = pack(dated_ic(rows)%n_assets, is_finite(dated_ic(rows)%ic))
   if (.not. all(is_finite(c) .and. c >= 2.0_dp .and. c == aint(c))) &
      call qis_error('finite dated ICs require integer n_assets of at least two')
   res(g)%scope = dated_ic(rows(1))%scope; res(g)%horizon = dated_ic(rows(1))%horizon
   res(g)%sample = dated_ic(rows(1))%sample; res(g)%signal = dated_ic(rows(1))%signal
   res(g)%target = dated_ic(rows(1))%target
   res(g)%n_dates = size(c)
   res(g)%as_of = cutoff
   if (size(v) >= 2) then
      v = v - v(1)
      res(g)%observed_std = sqrt(sum((v - sum(v)/size(v))**2)/(size(v) - 1))
   end if
   if (size(c) > 0) res(g)%null_std = sqrt(sum(1.0_dp/(c - 1.0_dp))/size(c))
   res(g)%dispersion_ratio = res(g)%observed_std/res(g)%null_std
end do
end function compute_dated_ic_dispersion

! ============================================================ summary

subroutine estimate_series(values, ewma_span, rolling_span, warmup_periods, hac_lags, &
   confidence_level, est, weights, selected)
! _estimate_series: weighted mean, sample SD, IC-IR, hit rate and HAC interval of the finite
! values (in date order); weights(k) belongs to values(selected(k))
real(dp), intent(in) :: values(:)
real(dp), intent(in), optional :: ewma_span
integer, intent(in), optional :: rolling_span
integer, intent(in) :: warmup_periods, hac_lags
real(dp), intent(in) :: confidence_level
type(series_estimate_t), intent(out) :: est
real(dp), allocatable, intent(out) :: weights(:)
integer, allocatable, intent(out) :: selected(:)
integer, allocatable :: finite(:)
real(dp), allocatable :: x(:), obj(:), cs(:)
real(dp) :: decay, correction
type(hac_regression_result) :: fit
integer :: n, i
finite = pack([(i, i=1, size(values))], is_finite(values))
est%n_valid = size(finite)
allocate (weights(0), selected(0))
if (present(rolling_span)) then
   if (size(finite) < rolling_span) then
      est%status = INF_INSUFFICIENT_HISTORY
      return
   end if
   selected = finite(size(finite) - rolling_span + 1:)
else
   selected = finite
end if
n = size(selected)
if (n == 0) return
if (.not. present(ewma_span)) then
   weights = [(1.0_dp/n, i=1, n)]
   est%effective_n = n
else
   decay = 1.0_dp - 2.0_dp/(ewma_span + 1.0_dp)
   if (decay == 0.0_dp) decay = (ewma_span - 1.0_dp)/(ewma_span + 1.0_dp)
   obj = [(decay**real(n - i, dp), i=1, n)]
   est%effective_n = sum(obj)**2/dot_product(obj, obj)
   weights = obj/sum(obj)
end if
est%n_selected = n
x = values(selected)
est%effective_lags = min(hac_lags, n - 1)
est%mean = dot_product(weights, x)
est%hit_rate = sum(weights, mask=x > 0.0_dp)
if (n == 1) return
if (maxval(x) - minval(x) <= 8.0_dp*epsilon(1.0_dp)) then
   est%std = 0.0_dp
   est%status = INF_ZERO_DISPERSION
   return
end if
allocate (cs(n - 1))
cs(1) = weights(1)
do i = 2, n - 1
   cs(i) = cs(i - 1) + weights(i)
end do
correction = 2.0_dp*dot_product(weights(2:), cs)
est%std = sqrt(dot_product(weights, (x - est%mean)**2)/correction)
if (est%std == 0.0_dp) then
   est%status = INF_ZERO_DISPERSION
   return
end if
est%ic_ir = est%mean/est%std
if (est%effective_n < warmup_periods .or. est%effective_n <= 1.0_dp) return
if (present(ewma_span)) then
   if (ewma_span <= warmup_periods) return
end if
fit = estimate_hac_regression(reshape(x, [n, 1]), span=ewma_span, hac_lags=est%effective_lags, &
   confidence_level=confidence_level)
est%se = fit%hac_se(1, 1)
est%lower = fit%confidence_lower(1, 1)
est%upper = fit%confidence_upper(1, 1)
est%pvalue = fit%pvalues(1, 1)
est%status = INF_OK
end subroutine estimate_series

real(dp) function horizon_span(ewma_span, horizon) result(span)
! _horizon_span: span at horizon h decaying per window as h steps of ewma_span at horizon 1
real(dp), intent(in) :: ewma_span
integer, intent(in) :: horizon
real(dp) :: power
if (horizon < 1) call qis_error('scale_ewma_span_by_horizon requires positive integer '// &
   'horizons, got '//str(horizon))
if (horizon == 1) then
   span = ewma_span
   return
end if
power = ((ewma_span - 1.0_dp)/(ewma_span + 1.0_dp))**horizon
span = (1.0_dp + power)/(1.0_dp - power)
end function horizon_span

real(dp) function dated_value(d, which) result(v)
! value of an extra_values column of a dated row
type(dated_ic_t), intent(in) :: d
integer, intent(in) :: which
select case (which)
case (EXTRA_SLOPE)
   v = d%slope
case (EXTRA_JOINT_SLOPE)
   v = d%joint_slope
case (EXTRA_QUANTILE_SPREAD)
   v = d%quantile_spread
case (EXTRA_PAYOFF)
   v = d%payoff
case (EXTRA_PAYOFF_TIMING)
   v = d%payoff_timing
case (EXTRA_PAYOFF_SELECTION)
   v = d%payoff_selection
case default
   v = nan()
   if (which > EXTRA_QUANTILE_BASE .and. allocated(d%quantiles)) then
      if (which - EXTRA_QUANTILE_BASE <= size(d%quantiles)) &
         v = d%quantiles(which - EXTRA_QUANTILE_BASE)
   else
      call qis_error('extra_values must name distinct dated columns other than the group '// &
         'keys and the IC fields')
   end if
end select
end function dated_value

function compute_signal_ic_summary(dated_ic, as_of, ewma_span, rolling_span, warmup_periods, &
   hac_lags, confidence_level, extra_values, scale_ewma_span_by_horizon) result(rep)
! compute_signal_ic_summary: realised ICs and paired IC differences summarised per scope,
! horizon, sample, signal and target with equal, rolling or EWMA date weights and HAC intervals
type(dated_ic_t), intent(in) :: dated_ic(:)
integer, intent(in), optional :: as_of, rolling_span, warmup_periods, hac_lags
real(dp), intent(in), optional :: ewma_span, confidence_level
integer, intent(in), optional :: extra_values(:)
logical, intent(in), optional :: scale_ewma_span_by_horizon
type(signal_ic_report_t) :: rep
integer :: wp, hl, cutoff, ng, g, i, k
real(dp) :: cl, span
logical :: scale_span
integer, allocatable :: idx(:), ord(:), gid(:), rows(:), sel(:), k6(:, :), extras(:)
real(dp), allocatable :: w(:), counts(:)
wp = 12; hl = 3; cl = 0.95_dp; scale_span = .false.
if (present(warmup_periods)) wp = warmup_periods
if (present(hac_lags)) hl = hac_lags
if (present(confidence_level)) cl = confidence_level
if (present(scale_ewma_span_by_horizon)) scale_span = scale_ewma_span_by_horizon
if (present(extra_values)) then
   extras = extra_values
else
   allocate (extras(0))
end if
if (present(ewma_span) .and. present(rolling_span)) &
   call qis_error('supply only one of ewma_span and rolling_span')
if (present(rolling_span)) then
   if (rolling_span < 2) call qis_error('rolling_span must be an integer of at least two')
end if
if (wp < 0) call qis_error('warmup_periods must be a nonnegative integer')
if (hl < 0) call qis_error('hac_lags must be non-negative, got '//str(hl))
if (.not. (cl > 0.0_dp .and. cl < 1.0_dp)) &
   call qis_error('confidence_level must be between zero and one')
if (present(ewma_span)) then
   if (.not. is_finite(ewma_span) .or. ewma_span <= 1.0_dp) &
      call qis_error('span must be a finite number greater than one')
end if
if (scale_span .and. .not. present(ewma_span)) &
   call qis_error('scale_ewma_span_by_horizon requires ewma_span')
rep%weighting = WEIGHTING_EQUAL
if (present(rolling_span)) then
   rep%weighting = WEIGHTING_ROLLING
   rep%rolling_span = rolling_span
else if (present(ewma_span)) then
   rep%weighting = WEIGHTING_EWMA
end if
rep%warmup_periods = wp; rep%hac_lags = hl; rep%confidence_level = cl
allocate (rep%dated(0), rep%weight(0), rep%paired_weight(0), rep%summary(0))
if (size(dated_ic) == 0) return
cutoff = realised_cutoff(dated_ic%realisation_date, as_of)
rep%as_of = cutoff
idx = pack([(i, i=1, size(dated_ic))], dated_ic%realisation_date <= cutoff)
ord = argsort(real(dated_ic(idx)%realisation_date, dp))
idx = idx(ord)
rep%dated = dated_ic(idx)
allocate (k6(size(idx), 6))
do i = 1, size(idx)
   k6(i, 1:5) = group_key(rep%dated(i))
   k6(i, 6) = rep%dated(i)%realisation_date
end do
if (has_duplicates(k6)) call qis_error('duplicate realisation_date within a dated IC group')
rep%weight = [(nan(), i=1, size(idx))]
rep%paired_weight = rep%weight
call first_appearance_groups(rep%dated, [(i, i=1, size(idx))], gid, ng)
deallocate (rep%summary)
allocate (rep%summary(ng))
do g = 1, ng
   rows = pack([(i, i=1, size(idx))], gid == g)
   associate (row => rep%summary(g), d1 => rep%dated(rows(1)))
      row%scope = d1%scope; row%horizon = d1%horizon; row%sample = d1%sample
      row%signal = d1%signal; row%target = d1%target
      row%n_windows = size(rows)
      if (present(ewma_span)) then
         span = ewma_span
         if (scale_span) span = horizon_span(ewma_span, d1%horizon)
         row%ewma_span = span
         call estimate_series(rep%dated(rows)%ic, span, rolling_span, wp, hl, cl, row%ic, w, sel)
         rep%weight(rows(sel)) = w
         counts = rep%dated(rows(sel))%n_assets
         call estimate_series(rep%dated(rows)%ic_minus_reference, span, rolling_span, wp, hl, cl, &
            row%paired, w, sel)
         rep%paired_weight(rows(sel)) = w
      else
         row%ewma_span = nan()
         call estimate_series(rep%dated(rows)%ic, rolling_span=rolling_span, warmup_periods=wp, &
            hac_lags=hl, confidence_level=cl, est=row%ic, weights=w, selected=sel)
         rep%weight(rows(sel)) = w
         counts = rep%dated(rows(sel))%n_assets
         call estimate_series(rep%dated(rows)%ic_minus_reference, rolling_span=rolling_span, &
            warmup_periods=wp, hac_lags=hl, confidence_level=cl, est=row%paired, weights=w, &
            selected=sel)
         rep%paired_weight(rows(sel)) = w
      end if
      ! mean_n_assets over the selected IC dates
      counts = pack(counts, is_finite(counts))
      row%mean_n_assets = nan()
      if (size(counts) > 0) row%mean_n_assets = sum(counts)/size(counts)
      allocate (row%extra(size(extras)))
      do k = 1, size(extras)
         if (present(ewma_span)) then
            call estimate_series([(dated_value(rep%dated(rows(i)), extras(k)), i=1, size(rows))], &
               span, rolling_span, wp, hl, cl, row%extra(k), w, sel)
         else
            call estimate_series([(dated_value(rep%dated(rows(i)), extras(k)), i=1, size(rows))], &
               rolling_span=rolling_span, warmup_periods=wp, hac_lags=hl, confidence_level=cl, &
               est=row%extra(k), weights=w, selected=sel)
         end if
      end do
   end associate
end do
end function compute_signal_ic_summary

end module qis_signal_ic
