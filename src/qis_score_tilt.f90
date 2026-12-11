! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/attribution/score_tilt.py: gross model-layer alpha split into the
! cross-sectional score-slope tilt, a universe term, a remainder and the log-return
! reconciliation, using the matched Pearson fits of qis/perfstats/signal_ic.py.
!
! Data mapping (pandas -> Fortran):
! - observations are parallel arrays formation_date, realisation_date, asset (integer asset
!   number), eligible, score and ret (the 'return' column).
! - opening weights are (tw, na) panels on weight_dates with column k = asset number k (an
!   asset number above na, or a missing column in pandas, is a zero position).
! - NAVs are columns on nav_dates (NaN = missing level).
! - dated terms are (retained window, term, layer) with terms ST_TERM_* and layers
!   ST_LAYER_* (Risk layer, Signals in the model, Total); the summary rows are
!   (layer, term) for the four terms plus 'Layer'. Exclusion status codes are the IC_* codes of
!   qis_signal_ic. Skipped: the window_diagnostics concatenation (a presentation view).
module qis_score_tilt
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_np_ops, only: argsort
use qis_regression, only: ols_alpha_beta_hac_result, estimate_ols_alpha_beta_hac
use qis_dates, only: get_annualization_factor
use qis_signal_ic, only: ic_panel_t, dated_ic_t, compute_matched_signal_ic, IC_PEARSON
implicit none
private
public :: score_tilt_t, compute_score_tilt_attribution

integer, parameter, public :: ST_LAYER_RISK = 1, ST_LAYER_SIGNALS = 2, ST_LAYER_TOTAL = 3
integer, parameter, public :: ST_TERM_SCORE_TILT = 1, ST_TERM_UNIVERSE = 2, ST_TERM_REMAINDER = 3, &
   ST_TERM_RECONCILIATION = 4, ST_TERM_LAYER = 5
! window statistics columns
integer, parameter, public :: ST_N_ASSETS = 1, ST_IC = 2, ST_SLOPE = 3, ST_RISK_WEIGHT = 4, &
   ST_RISK_TILT = 5, ST_FULL_WEIGHT = 6, ST_FULL_TILT = 7
! memo: means of the 7 window statistics, n_windows, n_excluded

! ScoreTiltAttribution
type :: score_tilt_t
   integer, allocatable :: dates(:)                 ! retained realisation dates
   integer, allocatable :: formation_dates(:)
   real(dp), allocatable :: dated_terms(:, :, :)     ! (window, 4 terms, 3 layers)
   real(dp), allocatable :: layer_returns(:, :)     ! (window, 3 layers)
   real(dp), allocatable :: summary(:, :)           ! (3 * 5, 4): alpha_an, low, high, beta
   real(dp), allocatable :: window_statistics(:, :) ! (window, 7)
   real(dp), allocatable :: memo(:)                 ! 9
   integer, allocatable :: excluded_dates(:), excluded_formation_dates(:), excluded_status(:)
   real(dp), allocatable :: excluded_n_assets(:)
end type score_tilt_t

contains

function compute_score_tilt_attribution(formation_date, realisation_date, asset, eligible, &
   score, ret, weight_dates, risk_weights, full_weights, nav_dates, benchmark_nav, &
   risk_layer_nav, full_model_nav, freq, min_obs_per_date, hac_lags, confidence_level) result(res)
! compute_score_tilt_attribution: split model-layer alpha by the cross-sectional slope and the
! actual opening weights (freq 'ME', min_obs_per_date 5, hac_lags 3, confidence_level 0.95)
integer, intent(in) :: formation_date(:), realisation_date(:), asset(:), weight_dates(:), nav_dates(:)
logical, intent(in) :: eligible(:)
real(dp), intent(in) :: score(:), ret(:), risk_weights(:, :), full_weights(:, :), &
   benchmark_nav(:), risk_layer_nav(:), full_model_nav(:)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: min_obs_per_date, hac_lags
real(dp), intent(in), optional :: confidence_level
type(score_tilt_t) :: res
character(len=:), allocatable :: fq
integer :: mo, lags, nobs, i, j, k, nw, nf, na, il, t, a, irow, nkeep
real(dp) :: cl, an, cnt, m, m2, delta, s
integer, allocatable :: fdates(:), rdates(:), ord(:), assets(:), keep(:), starts(:), ends(:), &
   wpos(:)
real(dp), allocatable :: z(:), scale(:), gmean(:), y(:, :), zz(:, :), mean_return(:), &
   residual(:, :), bench(:), x(:), opening(:, :), weighted(:, :), terms(:, :, :), lr(:, :), &
   series(:)
logical, allocatable :: scored(:), universe(:, :)
type(ic_panel_t) :: panel
type(dated_ic_t), allocatable :: fits(:)
type(ols_alpha_beta_hac_result) :: o
fq = 'ME'
if (present(freq)) fq = freq
mo = 5
if (present(min_obs_per_date)) mo = min_obs_per_date
lags = 3
if (present(hac_lags)) lags = hac_lags
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
nobs = size(asset)
if (size(formation_date) /= nobs .or. size(realisation_date) /= nobs .or. size(eligible) /= nobs &
   .or. size(score) /= nobs .or. size(ret) /= nobs) call qis_error('observation columns must align')
! periods: one non-overlapping window per formation date
allocate (fdates(0), rdates(0))
do i = 1, nobs
   if (.not. any(fdates == formation_date(i) .and. rdates == realisation_date(i))) then
      fdates = [fdates, formation_date(i)]
      rdates = [rdates, realisation_date(i)]
   end if
end do
ord = argsort(real(fdates, dp))
fdates = fdates(ord); rdates = rdates(ord)
do i = 1, size(fdates)
   if (fdates(i) >= rdates(i)) call qis_error('supply one non-overlapping attribution window per formation date')
   if (i > 1) then
      if (fdates(i) == fdates(i - 1) .or. rdates(i - 1) > fdates(i)) &
         call qis_error('supply one non-overlapping attribution window per formation date')
   end if
end do
nf = size(fdates)
! point-in-time z-scores per formation date (pandas groupby mean / std(ddof=0))
scored = eligible .and. is_finite(score) .and. is_finite(ret)
allocate (z(nobs), scale(nf), gmean(nf))
do k = 1, nf
   ! groupby std: Welford; groupby mean: compensated sum / count
   cnt = 0.0_dp; m = 0.0_dp; m2 = 0.0_dp
   do i = 1, nobs
      if (formation_date(i) /= fdates(k) .or. .not. scored(i)) cycle
      cnt = cnt + 1.0_dp
      delta = score(i) - m
      m = m + delta/cnt
      m2 = m2 + delta*(score(i) - m)
   end do
   if (cnt > 0.0_dp) then
      scale(k) = sqrt(m2/cnt)
      gmean(k) = kahan_mean(pack(score, formation_date == fdates(k) .and. scored))
   else
      scale(k) = nan()
      gmean(k) = nan()
   end if
end do
do i = 1, nobs
   k = findloc(fdates, formation_date(i), dim=1)
   z(i) = nan()
   if (scored(i)) then
      if (scale(k) > 0.0_dp) then
         z(i) = (score(i) - gmean(k))/scale(k)
      else if (scale(k) == 0.0_dp) then
         z(i) = 0.0_dp
      end if
   end if
end do
panel%scope = [(0, i=1, nobs)]
panel%horizon = [(1, i=1, nobs)]
panel%formation_date = formation_date
panel%realisation_date = realisation_date
panel%asset = asset
panel%eligible = eligible
panel%signals = reshape(z, [nobs, 1])
panel%targets = reshape(ret, [nobs, 1])
fits = compute_matched_signal_ic(panel, 1, min_obs_per_date=mo, method=IC_PEARSON, slopes=.true.)
fits = pack(fits, fits%sample == 1)
ord = argsort(real(fits%realisation_date, dp))
fits = fits(ord)
keep = pack([(i, i=1, size(fits))], .not. is_nan(fits%slope))
res%excluded_dates = pack(fits%realisation_date, is_nan(fits%slope))
res%excluded_formation_dates = pack(fits%formation_date, is_nan(fits%slope))
res%excluded_status = pack(fits%status, is_nan(fits%slope))
res%excluded_n_assets = pack(fits%n_assets, is_nan(fits%slope))
nw = size(keep)
if (nw < 3) call qis_error('score attribution needs at least three retained windows')
starts = fits(keep)%formation_date
ends = fits(keep)%realisation_date
res%dates = ends
res%formation_dates = starts
allocate (res%window_statistics(nw, 7))
res%window_statistics(:, ST_N_ASSETS) = fits(keep)%n_assets
res%window_statistics(:, ST_IC) = fits(keep)%ic
res%window_statistics(:, ST_SLOPE) = fits(keep)%slope
! pivots on the sorted asset numbers
allocate (assets(0))
do i = 1, nobs
   if (.not. any(assets == asset(i))) assets = [assets, asset(i)]
end do
assets = assets(argsort(real(assets, dp)))
na = size(assets)
allocate (y(nw, na), zz(nw, na))
y = nan(); zz = nan()
do i = 1, nobs
   t = findloc(starts, formation_date(i), dim=1)
   if (t == 0) cycle
   a = findloc(assets, asset(i), dim=1)
   y(t, a) = ret(i)
   zz(t, a) = z(i)
end do
universe = .not. is_nan(zz)
allocate (mean_return(nw), residual(nw, na))
do t = 1, nw
   mean_return(t) = sum(y(t, :), mask=universe(t, :) .and. .not. is_nan(y(t, :)))/ &
      count(universe(t, :) .and. .not. is_nan(y(t, :)))
   residual(t, :) = y(t, :) - mean_return(t) - zz(t, :)*res%window_statistics(t, ST_SLOPE)
end do
bench = nav_ratios(benchmark_nav)
x = log(bench)
if (all(x == x(1))) call qis_error('score attribution requires varying benchmark returns')
allocate (terms(nw, 4, 3), lr(nw, 3), wpos(nw))
do t = 1, nw
   wpos(t) = findloc(weight_dates, starts(t), dim=1)
   if (wpos(t) == 0) call qis_error('missing or nonfinite opening weights')
end do
do il = 1, 2
   if (il == 1) then
      opening = layer_opening(risk_weights)
      lr(:, ST_LAYER_RISK) = log(nav_ratios(risk_layer_nav))
   else
      opening = layer_opening(full_weights)
      lr(:, ST_LAYER_TOTAL) = log(nav_ratios(full_model_nav))
   end if
   irow = merge(ST_LAYER_RISK, ST_LAYER_TOTAL, il == 1)
   if (any(opening /= 0.0_dp .and. .not. is_finite(y))) call qis_error('missing return for a held asset')
   weighted = opening*merge(y, 0.0_dp, opening /= 0.0_dp)
   do t = 1, nw
      s = sum(merge(opening(t, :), 0.0_dp, universe(t, :)))
      if (il == 1) then
         res%window_statistics(t, ST_RISK_WEIGHT) = s
         res%window_statistics(t, ST_RISK_TILT) = sum(opening(t, :)*zz(t, :), mask=universe(t, :))
      else
         res%window_statistics(t, ST_FULL_WEIGHT) = s
         res%window_statistics(t, ST_FULL_TILT) = sum(opening(t, :)*zz(t, :), mask=universe(t, :))
      end if
      terms(t, ST_TERM_SCORE_TILT, irow) = res%window_statistics(t, ST_SLOPE)* &
         res%window_statistics(t, merge(ST_RISK_TILT, ST_FULL_TILT, il == 1))
      terms(t, ST_TERM_UNIVERSE, irow) = s*mean_return(t) + &
         sum(merge(weighted(t, :), 0.0_dp, .not. universe(t, :))) - (bench(t) - 1.0_dp)
      terms(t, ST_TERM_REMAINDER, irow) = sum(opening(t, :)*residual(t, :), &
         mask=.not. is_nan(opening(t, :)*residual(t, :)))
      terms(t, ST_TERM_RECONCILIATION, irow) = lr(t, irow) - x(t) - &
         (sum(weighted(t, :)) - (bench(t) - 1.0_dp))
   end do
end do
terms(:, :, ST_LAYER_SIGNALS) = terms(:, :, ST_LAYER_TOTAL) - terms(:, :, ST_LAYER_RISK)
lr(:, ST_LAYER_SIGNALS) = lr(:, ST_LAYER_TOTAL) - lr(:, ST_LAYER_RISK)
res%dated_terms = terms
res%layer_returns = lr
an = get_annualization_factor(fq)
allocate (res%summary(15, 4))
do il = 1, 3
   do k = 1, 5
      if (k <= 4) then
         series = terms(:, k, il)
      else
         series = lr(:, il)
      end if
      o = estimate_ols_alpha_beta_hac(x, series, lags, cl)
      res%summary((il - 1)*5 + k, :) = [an*o%alpha, an*o%alpha_confidence_interval(1), &
         an*o%alpha_confidence_interval(2), o%beta]
   end do
end do
allocate (res%memo(9))
do j = 1, 7
   nkeep = count(.not. is_nan(res%window_statistics(:, j)))
   res%memo(j) = sum(res%window_statistics(:, j), mask=.not. is_nan(res%window_statistics(:, j)))/nkeep
end do
res%memo(8) = real(nw, dp)
res%memo(9) = real(size(res%excluded_dates), dp)

contains

   function nav_ratios(nav) result(ratio)
   ! closing / opening NAV levels of each retained window
   real(dp), intent(in) :: nav(:)
   real(dp) :: ratio(nw)
   integer :: t, p0, p1
   real(dp) :: o0, c1
   if (size(nav) /= size(nav_dates)) call qis_error('NAV requires unique dated levels')
   do t = 1, nw
      p0 = findloc(nav_dates, starts(t), dim=1)
      p1 = findloc(nav_dates, ends(t), dim=1)
      o0 = nan(); c1 = nan()
      if (p0 > 0) o0 = nav(p0)
      if (p1 > 0) c1 = nav(p1)
      if (.not. (is_finite(o0) .and. o0 > 0.0_dp .and. is_finite(c1) .and. c1 > 0.0_dp)) &
         call qis_error('NAV levels must be finite and positive at both window boundaries')
      ratio(t) = c1/o0
   end do
   end function nav_ratios

   function layer_opening(w) result(op)
   ! opening weights at the retained formation dates on the pivot asset columns
   real(dp), intent(in) :: w(:, :)
   real(dp), allocatable :: op(:, :)
   integer :: t, k
   allocate (op(nw, na))
   op = 0.0_dp
   do t = 1, nw
      if (.not. all(is_finite(w(wpos(t), :)))) call qis_error('missing or nonfinite opening weights')
      do k = 1, size(w, 2)
         if (any(assets == k)) then
            op(t, findloc(assets, k, dim=1)) = w(wpos(t), k)
         else if (w(wpos(t), k) /= 0.0_dp) then
            call qis_error('missing observation for a held asset')
         end if
      end do
   end do
   end function layer_opening

end function compute_score_tilt_attribution

real(dp) function kahan_mean(v) result(m)
! pandas groupby mean: Kahan-compensated sum / count
real(dp), intent(in) :: v(:)
real(dp) :: s, c, yk, tk
integer :: i
s = 0.0_dp; c = 0.0_dp
do i = 1, size(v)
   yk = v(i) - c
   tk = s + yk
   c = (tk - s) - yk
   s = tk
end do
m = s/size(v)
end function kahan_mean

end module qis_score_tilt
