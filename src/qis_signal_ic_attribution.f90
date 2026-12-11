! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/signal_ic_attribution.py: cross-fitted (same-fold versus
! disjoint-fold) hedged rank ICs, the beta-reuse test built on EWM factor loadings, the
! persistent / within attribution of a weighted mean dated rank IC and the two-way split of a
! pooled score-return covariance.
!
! Data mapping: one native cadence (freq) with asset increments(t, n) on dates inc_dates; a
! hedge is a pair (fold A, fold B) of fold_adjustment_t (the ForwardReturnAdjustment inputs of
! qis_forward_return_targets: factor increments and dated asset-by-factor loading snapshots);
! hedges are identified by their position. Fold score panels are wide (dates, assets) with
! the same asset columns as the increments. In the summary scope = hedge position, target
! 1 = 'same', 2 = 'disjoint' (the reference). The summary rows follow the hedge positions
! (Python orders the melted rows by hedge name).
module qis_signal_ic_attribution
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: date_range, searchsorted_left, searchsorted_right
use qis_np_ops, only: cross_sectional_rank
use qis_ewm, only: compute_ewm_xy_beta_tensor
use qis_forward_return_targets, only: fwd_target_t, compute_forward_return_targets
use qis_signal_ic, only: ic_panel_t, dated_ic_t, signal_ic_report_t, &
   compute_matched_signal_ic, compute_signal_ic_summary
use qis_signal_diagnostics, only: np_sum, np_mean
implicit none
private
public :: fold_adjustment_t, hedge_folds_t, cross_fit_fold_t, cross_fit_result_t, &
   rank_ic_attribution_t, signal_covariance_t, compute_cross_fit_ic, compute_beta_reuse_ic, &
   decompose_rank_ic, decompose_signal_covariance, CF_SAME, CF_DISJOINT, FOLD_A, FOLD_B

integer, parameter :: CF_SAME = 1, CF_DISJOINT = 2   ! targets of the cross-fit summary
integer, parameter :: FOLD_A = 1, FOLD_B = 2

type :: fold_adjustment_t
   ! ForwardReturnAdjustment for one fold: factor increments (t, K) and snapshots (n, K, s)
   integer, allocatable :: factor_dates(:), snapshot_dates(:)
   real(dp), allocatable :: factor_increments(:, :), loadings(:, :, :)
end type fold_adjustment_t

type :: hedge_folds_t
   ! one hedge: fold A then fold B adjustment
   type(fold_adjustment_t) :: fold(2)
end type hedge_folds_t

type :: cross_fit_fold_t
   ! one row of the orientation table
   integer :: horizon = 0, formation_date = 0, realisation_date = 0, n_assets = 0, hedge = 0, &
      score_fold = FOLD_A
   real(dp) :: same = 0.0_dp, disjoint = 0.0_dp
end type cross_fit_fold_t

type :: cross_fit_result_t
   type(signal_ic_report_t) :: report
   type(cross_fit_fold_t), allocatable :: folds(:)
end type cross_fit_result_t

type :: rank_ic_attribution_t
   ! decompose_rank_ic, one entry per asset
   real(dp), allocatable :: mean_score_rank(:), mean_outcome_rank(:), persistent(:), within(:)
end type rank_ic_attribution_t

type :: signal_covariance_t
   ! decompose_signal_covariance
   real(dp) :: pooled = 0.0_dp, persistent = 0.0_dp, common = 0.0_dp, within = 0.0_dp
end type signal_covariance_t

contains

function lookup_panel(dates, x, date, asset) result(v)
! value of a (dates, assets) panel at an exact date, NaN when the date is absent
integer, intent(in) :: dates(:), date, asset
real(dp), intent(in) :: x(:, :)
real(dp) :: v
integer :: k
v = nan()
k = searchsorted_left(dates, date)
if (k <= size(dates)) then
   if (dates(k) == date) v = x(k, asset)
end if
end function lookup_panel

function compute_cross_fit_ic(decision_dates, freq, inc_dates, increments, score_dates_a, &
   scores_a, score_dates_b, scores_b, hedges, horizons, eligible_dates, eligible, &
   min_obs_per_date, ewma_span, rolling_span, warmup_periods, hac_lags, confidence_level) &
   result(res)
! compute_cross_fit_ic: same-fold and disjoint-fold hedged Spearman ICs of fold scores, both
! orientations averaged per window, summarised per hedge with the reuse effect as the paired
! difference same - disjoint
integer, intent(in) :: decision_dates(:), inc_dates(:), score_dates_a(:), score_dates_b(:)
character(len=*), intent(in) :: freq
real(dp), intent(in) :: increments(:, :), scores_a(:, :), scores_b(:, :)
type(hedge_folds_t), intent(in) :: hedges(:)
integer, intent(in), optional :: horizons(:)
integer, intent(in), optional :: eligible_dates(:)
logical, intent(in), optional :: eligible(:, :)
integer, intent(in), optional :: min_obs_per_date, rolling_span, warmup_periods, hac_lags
real(dp), intent(in), optional :: ewma_span, confidence_level
type(cross_fit_result_t) :: res
type(fwd_target_t), allocatable :: base(:), adj(:)
type(ic_panel_t) :: panel
type(dated_ic_t), allocatable :: dated(:), obs(:)
integer :: nh, nobs, ih, f, k, nw, w, i, mo, other, nrow
integer, allocatable :: wkeys(:, :), widx(:)
integer :: prev(3)
real(dp), allocatable :: ic(:, :, :), same(:, :, :), disj(:, :, :)
real(dp) :: ms, md
nh = size(hedges)
if (nh == 0) call qis_error('fold_adjustments must name at least one hedge')
if (.not. any([(any(score_dates_a == decision_dates(k)), k=1, size(decision_dates))])) &
   call qis_error('fold A scores: no row on a decision date')
if (.not. any([(any(score_dates_b == decision_dates(k)), k=1, size(decision_dates))])) &
   call qis_error('fold B scores: no row on a decision date')
mo = 5
if (present(min_obs_per_date)) mo = min_obs_per_date
base = compute_forward_return_targets(decision_dates, freq, inc_dates, increments, horizons)
nobs = size(base)
allocate (panel%scope(nobs), panel%horizon(nobs), panel%formation_date(nobs), &
   panel%realisation_date(nobs), panel%asset(nobs), panel%eligible(nobs), &
   panel%signals(nobs, 2), panel%targets(nobs, 1 + 2*nh))
panel%scope = 0
panel%horizon = base%horizon
panel%formation_date = base%formation_date
panel%realisation_date = base%realisation_date
panel%asset = base%asset
panel%targets(:, 1) = base%raw
do i = 1, nobs
   panel%signals(i, 1) = lookup_panel(score_dates_a, scores_a, base(i)%formation_date, base(i)%asset)
   panel%signals(i, 2) = lookup_panel(score_dates_b, scores_b, base(i)%formation_date, base(i)%asset)
   panel%eligible(i) = .true.
   if (present(eligible)) then
      panel%eligible(i) = .false.
      k = searchsorted_left(eligible_dates, base(i)%formation_date)
      if (k <= size(eligible_dates)) then
         if (eligible_dates(k) == base(i)%formation_date) &
            panel%eligible(i) = eligible(k, base(i)%asset)
      end if
   end if
end do
do ih = 1, nh
   do f = 1, 2
      associate (a => hedges(ih)%fold(f))
         adj = compute_forward_return_targets(decision_dates, freq, inc_dates, increments, &
            horizons, a%factor_dates, a%factor_increments, a%snapshot_dates, a%loadings)
      end associate
      panel%targets(:, 1 + 2*(ih - 1) + f) = adj%residual
   end do
end do
dated = compute_matched_signal_ic(panel, 1, min_obs_per_date=mo)
! wide common-sample ICs per window
widx = pack([(i, i=1, size(dated))], dated%sample == 1)
nw = 0
prev = -huge(1)
do i = 1, size(widx)
   associate (d => dated(widx(i)))
      if (nw > 0 .and. all([d%horizon, d%formation_date, d%realisation_date] == prev)) cycle
      prev = [d%horizon, d%formation_date, d%realisation_date]
      nw = nw + 1
   end associate
end do
allocate (wkeys(nw, 4), ic(nw, 2, 1 + 2*nh))
ic = nan()
w = 0
do i = 1, size(widx)
   associate (d => dated(widx(i)))
      if (w > 0) then
         if (.not. all([d%horizon, d%formation_date, d%realisation_date] == wkeys(w, 1:3))) w = w + 1
      else
         w = 1
      end if
      wkeys(w, :) = [d%horizon, d%formation_date, d%realisation_date, nint(d%n_assets)]
      ic(w, d%signal, d%target) = d%ic
   end associate
end do
! orientation table: hedge, score fold, window
allocate (res%folds(nw*nh*2), same(nw, nh, 2), disj(nw, nh, 2))
nrow = 0
do ih = 1, nh
   do f = 1, 2
      other = 3 - f
      do w = 1, nw
         nrow = nrow + 1
         same(w, ih, f) = ic(w, f, 1 + 2*(ih - 1) + f)
         disj(w, ih, f) = ic(w, f, 1 + 2*(ih - 1) + other)
         res%folds(nrow) = cross_fit_fold_t(horizon=wkeys(w, 1), formation_date=wkeys(w, 2), &
            realisation_date=wkeys(w, 3), n_assets=wkeys(w, 4), hedge=ih, score_fold=f, &
            same=same(w, ih, f), disjoint=disj(w, ih, f))
      end do
   end do
end do
! window means of the two orientations, requiring all four ICs, then melted same / disjoint
allocate (obs(2*nw*nh))
nrow = 0
do k = 1, 2
   do w = 1, nw
      do ih = 1, nh
         if (all(is_finite([same(w, ih, :), disj(w, ih, :)]))) then
            ms = (same(w, ih, 1) + same(w, ih, 2))/2.0_dp
            md = (disj(w, ih, 1) + disj(w, ih, 2))/2.0_dp
         else
            ms = nan(); md = nan()
         end if
         nrow = nrow + 1
         obs(nrow) = dated_ic_t(scope=ih, horizon=wkeys(w, 1), formation_date=wkeys(w, 2), &
            realisation_date=wkeys(w, 3), sample=1, signal=1, target=k, n_assets=wkeys(w, 4))
         if (k == CF_SAME) then
            obs(nrow)%ic = ms
            obs(nrow)%ic_minus_reference = ms - md
         else
            obs(nrow)%ic = md
            obs(nrow)%ic_minus_reference = nan()
         end if
      end do
   end do
end do
res%report = compute_signal_ic_summary(obs, ewma_span=ewma_span, rolling_span=rolling_span, &
   warmup_periods=warmup_periods, hac_lags=hac_lags, confidence_level=confidence_level)
end function compute_cross_fit_ic

function compute_beta_reuse_ic(dates, asset_returns, factor_returns, decision_dates, &
   score_factor, horizons, freq, beta_ewma_span, ewma_span, rolling_span, warmup_periods, &
   min_obs_per_date) result(res)
! compute_beta_reuse_ic: EWM through-origin loadings fitted on alternate native periods (folds A
! and B, decay squared) and on all periods; the score is the negative fold loading on
! score_factor; hedge 1 ('score_factor') takes the other loadings from the full fit, hedge 2
! ('joint') every loading from the fold
integer, intent(in) :: dates(:), decision_dates(:), score_factor
real(dp), intent(in) :: asset_returns(:, :), factor_returns(:, :)
integer, intent(in), optional :: horizons(:)
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: beta_ewma_span, ewma_span
integer, intent(in), optional :: rolling_span, warmup_periods, min_obs_per_date
type(cross_fit_result_t) :: res
character(len=:), allocatable :: fq
real(dp) :: span, decay, lam
integer, allocatable :: grid(:), rows(:), snaps(:), fdates(:)
real(dp), allocatable :: betas(:, :, :), full_load(:, :, :), fold_load(:, :, :), mixed(:, :, :), &
   scores(:, :, :)
type(hedge_folds_t) :: hedges(2)
integer :: n, nk, nd, f, i, k, t, nsnap, j
fq = 'ME'
if (present(freq)) fq = freq
span = 36.0_dp
if (present(beta_ewma_span)) span = beta_ewma_span
if (.not. is_finite(span) .or. span <= 1.0_dp) &
   call qis_error('beta_ewma_span must be finite and greater than one')
n = size(asset_returns, 2); nk = size(factor_returns, 2)
if (size(dates) == 0) call qis_error('returns must share a complete native grid containing '// &
   'the decision dates')
grid = date_range(dates(1), dates(size(dates)), fq)
if (size(grid) /= size(dates)) call qis_error('returns must share a complete native grid '// &
   'containing the decision dates')
if (any(grid /= dates) .or. size(factor_returns, 1) /= size(dates) .or. &
   size(asset_returns, 1) /= size(dates)) call qis_error('returns must share a complete '// &
   'native grid containing the decision dates')
do i = 1, size(decision_dates)
   if (.not. any(dates == decision_dates(i))) call qis_error('returns must share a complete '// &
      'native grid containing the decision dates')
end do
if (score_factor < 1 .or. score_factor > nk .or. .not. all(is_finite(asset_returns)) .or. &
   .not. all(is_finite(factor_returns))) &
   call qis_error('expected finite labelled asset and factor returns including score_factor')
if (size(decision_dates) < 2 .or. size(dates) < 4) &
   call qis_error('require at least two decisions and four native returns')
decay = 1.0_dp - 2.0_dp/(span + 1.0_dp)
nd = size(decision_dates) - 1
! full-fit loadings at every formation date
allocate (full_load(n, nk, nd), scores(nd, n, 2))
betas = compute_ewm_xy_beta_tensor(factor_returns, asset_returns, ewm_lambda=decay, &
   warmup_period=0, is_x_correlated=.true.)
do t = 1, nd
   k = searchsorted_right(dates, decision_dates(t))
   full_load(:, :, t) = transpose(betas(k, :, :))
end do
scores = nan()
do f = 1, 2
   rows = [(i, i=f, size(dates), 2)]
   lam = decay*decay
   fdates = dates(rows)
   betas = compute_ewm_xy_beta_tensor(factor_returns(rows, :), asset_returns(rows, :), &
      ewm_lambda=lam, warmup_period=0, is_x_correlated=.true.)
   snaps = pack(decision_dates(:nd), decision_dates(:nd) >= fdates(1))
   nsnap = size(snaps)
   allocate (fold_load(n, nk, nsnap), mixed(n, nk, nsnap))
   do j = 1, nsnap
      k = searchsorted_right(fdates, snaps(j))
      fold_load(:, :, j) = transpose(betas(k, :, :))
      t = searchsorted_left(decision_dates, snaps(j))
      mixed(:, :, j) = full_load(:, :, t)
      mixed(:, score_factor, j) = fold_load(:, score_factor, j)
      scores(t, :, f) = -fold_load(:, score_factor, j)
   end do
   hedges(1)%fold(f) = fold_adjustment_t(factor_dates=dates, snapshot_dates=snaps, &
      factor_increments=factor_returns, loadings=mixed)
   hedges(2)%fold(f) = fold_adjustment_t(factor_dates=dates, snapshot_dates=snaps, &
      factor_increments=factor_returns, loadings=fold_load)
   deallocate (fold_load, mixed)
end do
res = compute_cross_fit_ic(decision_dates, fq, dates, asset_returns, decision_dates(:nd), &
   scores(:, :, 1), decision_dates(:nd), scores(:, :, 2), hedges, horizons, &
   min_obs_per_date=min_obs_per_date, ewma_span=ewma_span, rolling_span=rolling_span, &
   warmup_periods=warmup_periods)
end function compute_beta_reuse_ic

function decompose_rank_ic(scores, outcomes, date_weights, varying_membership) result(res)
! decompose_rank_ic: persistent (asset mean unit ranks) and within-asset contributions of each
! asset to the weighted mean dated Spearman IC; scores, outcomes (t, n) and date_weights(t)
! share their date rows and asset columns
real(dp), intent(in) :: scores(:, :), outcomes(:, :), date_weights(:)
logical, intent(in), optional :: varying_membership
type(rank_ic_attribution_t) :: res
logical :: vary
integer :: n, ns, t, j
integer, allocatable :: sel(:)
real(dp), allocatable :: w(:), s(:, :), o(:, :), mass(:), a(:, :), b(:, :), mean_a(:), mean_b(:)
logical, allocatable :: matched(:, :)
vary = .false.
if (present(varying_membership)) vary = varying_membership
n = size(scores, 2)
if (size(outcomes, 2) /= n .or. size(outcomes, 1) /= size(scores, 1) .or. &
   size(date_weights) /= size(scores, 1)) &
   call qis_error('expected unique dates and matching unique asset labels')
if (any(date_weights < 0.0_dp .and. .not. is_nan(date_weights)) .or. &
   any(.not. is_finite(date_weights) .and. .not. is_nan(date_weights))) &
   call qis_error('date weights must be nonnegative and finite when supplied')
allocate (res%mean_score_rank(n), res%mean_outcome_rank(n), res%persistent(n), res%within(n))
res%mean_score_rank = nan(); res%mean_outcome_rank = nan()
res%persistent = nan(); res%within = nan()
sel = pack([(t, t=1, size(date_weights))], date_weights > 0.0_dp)
ns = size(sel)
if (ns == 0) return
w = date_weights(sel)
w = w/sum(w)
s = scores(sel, :); o = outcomes(sel, :)
matched = is_finite(s) .and. is_finite(o)
allocate (mass(n))
do j = 1, n
   mass(j) = sum(w, mask=matched(:, j))
end do
if (.not. vary .and. .not. all(matched)) &
   call qis_error('rank attribution requires a complete fixed basket on selected dates')
where (.not. matched) s = nan()
where (.not. matched) o = nan()
call unit_ranks(s, res%mean_score_rank, a)
call unit_ranks(o, res%mean_outcome_rank, b)
allocate (mean_a(n), mean_b(n))
do j = 1, n
   mean_a(j) = wsum(a(:, j))/mass(j)
   mean_b(j) = wsum(b(:, j))/mass(j)
end do
res%persistent = mass*mean_a*mean_b
do j = 1, n
   if (any(.not. is_nan(a(:, j)) .and. .not. is_nan(b(:, j)))) then
      res%within(j) = wsum((a(:, j) - mean_a(j))*(b(:, j) - mean_b(j)))
   else
      res%within(j) = nan()
   end if
end do
contains
real(dp) function wsum(v)
   ! sum over dates of w * v, skipping NaN
   real(dp), intent(in) :: v(:)
   wsum = sum(w*v, mask=.not. is_nan(v))
end function wsum
subroutine unit_ranks(panel, mean_rank, units)
   real(dp), intent(in) :: panel(:, :)
   real(dp), intent(out) :: mean_rank(:)
   real(dp), allocatable, intent(out) :: units(:, :)
   real(dp), allocatable :: ranks(:, :)
   real(dp) :: rm, nrm
   integer :: tt, jj
   ranks = cross_sectional_rank(panel)
   do jj = 1, size(panel, 2)
      mean_rank(jj) = wsum(ranks(:, jj))/mass(jj)
   end do
   units = ranks
   do tt = 1, size(panel, 1)
      if (any(.not. is_nan(ranks(tt, :)))) then
         rm = sum(ranks(tt, :), mask=.not. is_nan(ranks(tt, :)))/count(.not. is_nan(ranks(tt, :)))
      else
         rm = nan()
      end if
      units(tt, :) = ranks(tt, :) - rm
      nrm = sqrt(sum(units(tt, :)**2, mask=.not. is_nan(units(tt, :))))
      if (nrm == 0.0_dp) call qis_error('rank attribution requires nonconstant ranks on '// &
         'selected dates')
      units(tt, :) = units(tt, :)/nrm
   end do
end subroutine unit_ranks
end function decompose_rank_ic

function decompose_signal_covariance(scores, outcomes) result(c)
! decompose_signal_covariance: pooled = persistent + common + within covariance of a balanced
! (dates, assets) panel with equal cell weights and population divisors
real(dp), intent(in) :: scores(:, :), outcomes(:, :)
type(signal_covariance_t) :: c
real(dp), allocatable :: cs(:, :), co(:, :), as(:), ao(:), ds(:), do_(:)
if (size(scores) == 0 .or. any(shape(scores) /= shape(outcomes))) &
   call qis_error('expected nonempty panels with matching unique date and asset labels')
if (.not. all(is_finite(scores)) .or. .not. all(is_finite(outcomes))) &
   call qis_error('the balanced panel must contain finite real values on every date')
call parts(scores, cs, as, ds)
call parts(outcomes, co, ao, do_)
c%pooled = np_mean(pack(transpose(cs*co), .true.))
c%persistent = np_mean(as*ao)
c%common = np_mean(ds*do_)
c%within = np_mean(pack(transpose(inter(cs, as, ds)*inter(co, ao, do_)), .true.))
contains
subroutine parts(v, centered, asset, date)
   real(dp), intent(in) :: v(:, :)
   real(dp), allocatable, intent(out) :: centered(:, :), asset(:), date(:)
   integer :: jj
   centered = v - v(1, 1)
   centered = centered - np_mean(pack(transpose(centered), .true.))
   allocate (asset(size(v, 2)), date(size(v, 1)))
   do jj = 1, size(v, 2)
      asset(jj) = sum(centered(:, jj))/size(v, 1)
   end do
   do jj = 1, size(v, 1)
      date(jj) = np_mean(centered(jj, :))
   end do
end subroutine parts
function inter(centered, asset, date) result(x)
   real(dp), intent(in) :: centered(:, :), asset(:), date(:)
   real(dp) :: x(size(centered, 1), size(centered, 2))
   integer :: jj
   do jj = 1, size(centered, 2)
      x(:, jj) = centered(:, jj) - asset(jj) - date
   end do
end function inter
end function decompose_signal_covariance

end module qis_signal_ic_attribution
