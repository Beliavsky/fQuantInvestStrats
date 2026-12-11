! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/attribution/component_score_tilt.py: gross model-layer returns
! attributed to within-sleeve cross-sectional partial score payoffs on disjoint eligibility
! sleeves, with full-sample OLS/HAC alpha regressions of every dated term.
!
! Data mapping (pandas -> Fortran):
! - the score panels are panels(t, n, ns) on the formation dates and instruments of returns;
!   scores are in design order, i.e. grouped by sleeve in sleeve order, score_sleeve(ns) gives
!   the sleeve number of each score (sleeve_scores mapping); sleeve_names / score_names label
!   them. sleeves(n) are the instrument sleeve labels ('' or another label = outside the fit).
! - aggregate(t, n), priced(t, n) (logical), returns(t, n), risk_weights(t, n) and
!   full_weights(t, n) share the formation dates starts(t) and the instrument axis (an
!   instrument absent from a weight frame is a zero column).
! - the per-date status strings are integer codes CST_* (with the failing score for constant
!   scores); dated contributions are (retained date, term, layer) with layers CST_LAYER_*.
module qis_component_score_tilt
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_np_ops, only: mean
use qis_regression, only: ols_result, ols, matrix_rank, svd_jacobi, ols_alpha_beta_hac_result, &
   estimate_ols_alpha_beta_hac
use qis_dates, only: get_annualization_factor
use qis_model_layer, only: model_layer_alpha_beta_t, PR_BENCHMARK, PR_RISK, PR_FULL
implicit none
private
public :: component_score_tilt_t, compute_component_score_tilt, signals_alpha_bridge

integer, parameter, public :: CST_LABEL_LEN = 64
integer, parameter, public :: CST_FITTED = 1, CST_FEW_NAMES = 2, CST_CONSTANT_SCORE = 3, &
   CST_COLLINEAR = 4
integer, parameter, public :: CST_LAYER_RISK = 1, CST_LAYER_SIGNALS = 2, CST_LAYER_TOTAL = 3
character(len=CST_LABEL_LEN), parameter, public :: CST_LAYERS(3) = [character(len=CST_LABEL_LEN) :: &
   'Risk layer', 'Signals in the model', 'Total']
character(len=CST_LABEL_LEN), parameter, public :: CST_OTHER_TERMS(3) = [character( &
   len=CST_LABEL_LEN) :: 'Sleeve means and outside holdings', 'Within-sleeve residual', &
   'Log-return reconciliation']
! summary columns: Annual alpha, CI low, CI high, Benchmark beta
integer, parameter, public :: CST_ALPHA = 1, CST_CI_LOW = 2, CST_CI_HIGH = 3, CST_BETA = 4

! ComponentScoreTilt
type :: component_score_tilt_t
   character(len=CST_LABEL_LEN), allocatable :: terms(:)       ! scores, other terms, 'Layer'
   real(dp), allocatable :: summary(:, :)        ! (3 * nterm, 4), rows (layer, term)
   integer, allocatable :: dates(:)              ! retained realisation dates
   real(dp), allocatable :: contributions(:, :, :)   ! (retained date, term, layer)
   integer, allocatable :: coverage_dates(:), formation_dates(:)
   real(dp), allocatable :: coverage(:, :)       ! numeric coverage columns
   character(len=CST_LABEL_LEN), allocatable :: coverage_columns(:)
   integer, allocatable :: status(:), status_score(:)
   real(dp), allocatable :: fits(:, :)           ! (retained date, fit column)
   character(len=CST_LABEL_LEN), allocatable :: fit_columns(:)
end type component_score_tilt_t

contains

function compute_component_score_tilt(starts, panels, score_sleeve, score_names, sleeve_names, &
   aggregate, priced, returns, sleeves, risk_weights, full_weights, bridge) result(res)
! compute_component_score_tilt: within-sleeve cross-sectional payoffs and paired gross layer
! alpha attribution
integer, intent(in) :: starts(:)
real(dp), intent(in) :: panels(:, :, :)
integer, intent(in) :: score_sleeve(:)
character(len=*), intent(in) :: score_names(:), sleeve_names(:), sleeves(:)
real(dp), intent(in) :: aggregate(:, :), returns(:, :), risk_weights(:, :), full_weights(:, :)
logical, intent(in) :: priced(:, :)
type(model_layer_alpha_beta_t), intent(in) :: bridge
type(component_score_tilt_t) :: res
integer :: nt, n, ns, nsl, np, nterm, ncol, t, i, k, a, b, s, c, il, nkept, ncov, nfit, m
logical, allocatable :: observed(:, :, :), reference(:, :), by_sleeve(:, :, :), eligible(:, :), &
   all_scores(:, :), retained(:, :), inside(:)
real(dp), allocatable :: design(:, :), y(:), exposure(:), pnl(:), terms(:), rows(:, :, :), &
   details(:, :), weights(:, :, :), x(:), sv(:), us(:, :), vv(:, :), opening(:), absw(:, :), mask_w(:)
integer, allocatable :: names(:), kept(:)
type(ols_result) :: fit
type(ols_alpha_beta_hac_result) :: o
real(dp) :: bench, layer_return, sleeve_means, an, den
integer :: status, bad_score
nt = size(starts); n = size(returns, 2); ns = size(score_sleeve); nsl = size(sleeve_names)
if (ns == 0 .or. size(panels, 3) /= ns .or. size(score_names) /= ns) &
   call qis_error('Each sleeve needs distinct applicable scores matching the score panels')
do s = 1, nsl
   if (count(score_sleeve == s) == 0) &
      call qis_error('Each sleeve needs distinct applicable scores matching the score panels')
end do
do k = 2, ns
   if (score_sleeve(k) < score_sleeve(k - 1)) &
      call qis_error('scores must be grouped by sleeve in sleeve order')
end do
if (any(score_sleeve < 1) .or. any(score_sleeve > nsl)) call qis_error('invalid score sleeve')
associate (ends => bridge%dates, nav => bridge%periodic_returns)
   if (nt == 0 .or. size(ends) /= nt) &
      call qis_error('Score windows must align one-to-one with disjoint bridge dates')
   do t = 1, nt
      if (starts(t) >= ends(t)) call qis_error('Score windows must align one-to-one with disjoint bridge dates')
      if (t > 1) then
         if (starts(t) <= starts(t - 1) .or. ends(t) <= ends(t - 1) .or. ends(t - 1) > starts(t)) &
            call qis_error('Score windows must align one-to-one with disjoint bridge dates')
      end if
   end do
   if (.not. all(is_finite(nav(:, [PR_BENCHMARK, PR_RISK, PR_FULL])))) &
      call qis_error('Require unique instrument labels and finite gross bridge returns')
   if (any(shape(panels(:, :, 1)) /= [nt, n]) .or. any(shape(aggregate) /= [nt, n]) .or. &
      any(shape(priced) /= [nt, n]) .or. size(returns, 1) /= nt .or. size(sleeves) /= n) &
      call qis_error('Component panels must share the return dates and instruments')
   np = ns*(ns - 1)/2
   allocate (observed(nt, n, ns), by_sleeve(nt, n, nsl))
   do k = 1, ns
      observed(:, :, k) = is_finite(panels(:, :, k)) .and. priced
   end do
   reference = is_finite(aggregate) .and. priced
   ! coverage columns: Aggregate, scores, pairs, All scores, sleeves, Eligible, Retained,
   ! Retained / aggregate, 6 gross shares
   ncov = 1 + ns + np + 1 + nsl + 1 + 2 + 6
   allocate (res%coverage(nt, ncov), res%coverage_columns(ncov))
   c = 1
   res%coverage_columns(c) = 'Aggregate'
   res%coverage(:, c) = real(count(reference, dim=2), dp)
   do k = 1, ns
      c = c + 1
      res%coverage_columns(c) = score_names(k)
      res%coverage(:, c) = real(count(observed(:, :, k), dim=2), dp)
   end do
   do a = 1, ns - 1
      do b = a + 1, ns
         c = c + 1
         res%coverage_columns(c) = trim(score_names(a))//' and '//trim(score_names(b))
         res%coverage(:, c) = real(count(observed(:, :, a) .and. observed(:, :, b), dim=2), dp)
      end do
   end do
   all_scores = priced
   do k = 1, ns
      all_scores = all_scores .and. observed(:, :, k)
   end do
   c = c + 1
   res%coverage_columns(c) = 'All scores'
   res%coverage(:, c) = real(count(all_scores, dim=2), dp)
   allocate (eligible(nt, n))
   eligible = .false.
   do s = 1, nsl
      do i = 1, n
         by_sleeve(:, i, s) = reference(:, i) .and. sleeves(i) == sleeve_names(s)
      end do
      do k = 1, ns
         if (score_sleeve(k) == s) by_sleeve(:, :, s) = by_sleeve(:, :, s) .and. observed(:, :, k)
      end do
      c = c + 1
      res%coverage_columns(c) = trim(sleeve_names(s))//' sleeve'
      res%coverage(:, c) = real(count(by_sleeve(:, :, s), dim=2), dp)
      eligible = eligible .or. by_sleeve(:, :, s)
   end do
   c = c + 1
   res%coverage_columns(c) = 'Eligible'
   res%coverage(:, c) = real(count(eligible, dim=2), dp)
   if (any(eligible .and. .not. is_finite(returns))) &
      call qis_error('A scored instrument lacks its subsequent return')
   allocate (weights(nt, n, 2))
   weights(:, :, 1) = risk_weights
   weights(:, :, 2) = full_weights
   do il = 1, 2
      if (any(shape(weights(:, :, il)) /= [nt, n])) call qis_error('opening weights must be aligned')
      if (.not. all(is_finite(weights(:, :, il))) .or. &
         any(weights(:, :, il) /= 0.0_dp .and. .not. is_finite(returns))) &
         call qis_error('layer has a missing opening weight or held return')
   end do
   ! dated fits
   ncol = nsl + ns
   nterm = ns + 3 + 1
   nfit = ns + nsl + 1 + 2*ns
   allocate (res%status(nt), res%status_score(nt), rows(nt, nterm, 2), details(nt, nfit), kept(0))
   res%status_score = 0
   allocate (terms(nterm), inside(n))
   an = get_annualization_factor(trim(bridge%freq))
   do t = 1, nt
      call design_matrix(t, design, names, status, bad_score)
      res%status(t) = status
      res%status_score(t) = bad_score
      if (status /= CST_FITTED) cycle
      m = size(names)
      y = returns(t, names)
      fit = ols(y, design)
      kept = [kept, t]
      nkept = size(kept)
      details(nkept, 1:ns) = fit%params(nsl + 1:)
      details(nkept, ns + 1:ns + nsl) = fit%params(1:nsl)
      if (allocated(sv)) deallocate (sv, us, vv)
      allocate (sv(ncol), us(m, ncol), vv(ncol, ncol))
      call svd_jacobi(design, sv, us, vv)
      details(nkept, ns + nsl + 1) = maxval(sv)/minval(sv)
      bench = nav(t, PR_BENCHMARK)
      inside = .false.
      inside(names) = .true.
      do il = 1, 2
         opening = weights(t, :, il)
         exposure = matmul(opening(names), design)
         pnl = opening*merge(returns(t, :), 0.0_dp, opening /= 0.0_dp)
         do k = 1, ns
            terms(k) = fit%params(nsl + k)*exposure(nsl + k)
         end do
         sleeve_means = 0.0_dp
         do s = 1, nsl
            sleeve_means = sleeve_means + exposure(s)*fit%params(s)
         end do
         terms(ns + 1) = sleeve_means + sum(pnl, mask=.not. inside) - expm1_(bench)
         terms(ns + 2) = dot_product(opening(names), fit%resid)
         layer_return = nav(t, merge(PR_RISK, PR_FULL, il == 1))
         terms(ns + 3) = layer_return - bench - (sum(pnl) - expm1_(bench))
         if (abs(sum(terms(1:ns + 3)) - (layer_return - bench)) > 1.0e-12_dp) &
            call qis_error('joint attribution fails to reconcile at row '//str(t))
         terms(nterm) = layer_return
         rows(nkept, :, il) = terms
         details(nkept, ns + nsl + 1 + (il - 1)*ns + 1:ns + nsl + 1 + il*ns) = exposure(nsl + 1:)
      end do
   end do
   nkept = size(kept)
   allocate (retained(nt, n))
   do t = 1, nt
      retained(t, :) = eligible(t, :) .and. res%status(t) == CST_FITTED
   end do
   c = c + 1
   res%coverage_columns(c) = 'Retained'
   res%coverage(:, c) = real(count(retained, dim=2), dp)
   c = c + 1
   res%coverage_columns(c) = 'Retained / aggregate'
   do t = 1, nt
      if (res%coverage(t, 1) == 0.0_dp) then
         res%coverage(t, c) = nan()
      else
         res%coverage(t, c) = res%coverage(t, c - 1)/res%coverage(t, 1)
      end if
   end do
   do il = 1, 3
      if (il <= 2) then
         absw = abs(weights(:, :, il))
      else
         absw = abs(weights(:, :, 2) - weights(:, :, 1))
      end if
      do k = 1, 2
         c = c + 1
         res%coverage_columns(c) = trim(merge('Risk layer', 'Total     ', il == 1))
         if (il == 3) res%coverage_columns(c) = 'Active'
         res%coverage_columns(c) = trim(res%coverage_columns(c))//' '// &
            trim(merge('retained ', 'aggregate', k == 1))//' gross share'
         do t = 1, nt
            den = sum(absw(t, :))
            if (k == 1) then
               mask_w = merge(absw(t, :), 0.0_dp, retained(t, :))
            else
               mask_w = merge(absw(t, :), 0.0_dp, reference(t, :))
            end if
            if (den == 0.0_dp) then
               res%coverage(t, c) = nan()
            else
               res%coverage(t, c) = sum(mask_w)/den
            end if
         end do
      end do
   end do
   res%formation_dates = starts
   res%coverage_dates = ends
   ! dated terms and summary
   res%terms = [character(len=CST_LABEL_LEN) :: score_names, CST_OTHER_TERMS, 'Layer']
   res%dates = ends(kept)
   allocate (res%contributions(nkept, nterm, 3))
   res%contributions(:, :, CST_LAYER_RISK) = rows(1:nkept, :, 1)
   res%contributions(:, :, CST_LAYER_TOTAL) = rows(1:nkept, :, 2)
   res%contributions(:, :, CST_LAYER_SIGNALS) = rows(1:nkept, :, 2) - rows(1:nkept, :, 1)
   x = nav(kept, PR_BENCHMARK)
   allocate (res%summary(3*nterm, 4))
   res%summary = nan()
   do il = 1, 3
      do k = 1, nterm
         if (nkept >= 3 .and. n_unique(x) >= 2) then
            o = estimate_ols_alpha_beta_hac(x, res%contributions(:, k, il), bridge%hac_lags, &
               bridge%confidence_level)
            res%summary((il - 1)*nterm + k, :) = [an*o%alpha, an*o%alpha_confidence_interval(1), &
               an*o%alpha_confidence_interval(2), o%beta]
         end if
      end do
   end do
   res%fits = details(1:nkept, :)
   allocate (res%fit_columns(nfit))
   do k = 1, ns
      res%fit_columns(k) = 'Slope | '//trim(score_names(k))
      res%fit_columns(ns + nsl + 1 + k) = 'Risk layer tilt | '//trim(score_names(k))
      res%fit_columns(2*ns + nsl + 1 + k) = 'Total tilt | '//trim(score_names(k))
   end do
   do s = 1, nsl
      res%fit_columns(ns + s) = trim(sleeve_names(s))//' sleeve mean'
   end do
   res%fit_columns(ns + nsl + 1) = 'Condition number'
end associate

contains

   subroutine design_matrix(t, design, names, status, bad_score)
   ! _design_matrix: the cross-section in sleeve order with one intercept per sleeve
   integer, intent(in) :: t
   real(dp), allocatable, intent(out) :: design(:, :)
   integer, allocatable, intent(out) :: names(:)
   integer, intent(out) :: status, bad_score
   integer :: s, k, r0, cnt, i
   integer, allocatable :: sn(:)
   real(dp), allocatable :: raw(:)
   real(dp) :: scale
   bad_score = 0
   allocate (names(0))
   do s = 1, nsl
      if (count(by_sleeve(t, :, s)) < 5) then
         status = CST_FEW_NAMES
         return
      end if
   end do
   do s = 1, nsl
      names = [names, pack([(i, i=1, n)], by_sleeve(t, :, s))]
   end do
   allocate (design(size(names), ncol))
   design = 0.0_dp
   r0 = 0
   do s = 1, nsl
      sn = pack([(i, i=1, n)], by_sleeve(t, :, s))
      cnt = size(sn)
      design(r0 + 1:r0 + cnt, s) = 1.0_dp
      do k = 1, ns
         if (score_sleeve(k) /= s) cycle
         raw = panels(t, sn, k)
         ! pandas mean / std(ddof=0) with numpy pairwise sums
         scale = sqrt(np_sum((raw - np_sum(raw)/size(raw))**2)/size(raw))
         if (.not. is_finite(scale) .or. scale == 0.0_dp) then
            status = CST_CONSTANT_SCORE
            bad_score = k
            return
         end if
         design(r0 + 1:r0 + cnt, nsl + k) = (raw - np_sum(raw)/size(raw))/scale
      end do
      r0 = r0 + cnt
   end do
   if (matrix_rank(design) /= ncol) then
      status = CST_COLLINEAR
      return
   end if
   status = CST_FITTED
   end subroutine design_matrix

end function compute_component_score_tilt

function signals_alpha_bridge(res, bridge) result(table)
! ComponentScoreTilt.signals_alpha_bridge: (term, 6) table with columns Mean contribution,
! Benchmark beta, Benchmark adjustment, Annual alpha, CI low, CI high
type(component_score_tilt_t), intent(in) :: res
type(model_layer_alpha_beta_t), intent(in) :: bridge
real(dp), allocatable :: table(:, :)
real(dp), allocatable :: bench(:)
integer :: nterm, k, t, nk
real(dp) :: an
integer, allocatable :: pos(:)
nterm = size(res%terms)
nk = size(res%dates)
allocate (pos(nk))
do t = 1, nk
   pos(t) = findloc(bridge%dates, res%dates(t), dim=1)
end do
bench = bridge%periodic_returns(pos, PR_BENCHMARK)
an = get_annualization_factor(trim(bridge%freq))
allocate (table(nterm, 6))
do k = 1, nterm
   associate (srow => res%summary(nterm + k, :))
      table(k, 1) = an*mean(res%contributions(:, k, CST_LAYER_SIGNALS))
      table(k, 2) = srow(CST_BETA)
      table(k, 3) = -an*mean(bench)*srow(CST_BETA)
      table(k, 4:6) = srow(CST_ALPHA:CST_CI_HIGH)
   end associate
end do
end function signals_alpha_bridge

recursive real(dp) function np_sum(a) result(res)
! numpy pairwise summation (add.reduce of a contiguous float64 vector)
real(dp), intent(in) :: a(:)
real(dp) :: r(8)
integer :: n, i, n2
n = size(a)
if (n < 8) then
   res = 0.0_dp
   do i = 1, n
      res = res + a(i)
   end do
else if (n <= 128) then
   r = a(1:8)
   i = 9
   do while (i <= n - mod(n, 8))
      r = r + a(i:i + 7)
      i = i + 8
   end do
   res = ((r(1) + r(2)) + (r(3) + r(4))) + ((r(5) + r(6)) + (r(7) + r(8)))
   do while (i <= n)
      res = res + a(i)
      i = i + 1
   end do
else
   n2 = n/2
   n2 = n2 - mod(n2, 8)
   res = np_sum(a(1:n2)) + np_sum(a(n2 + 1:n))
end if
end function np_sum

integer function n_unique(x) result(u)
real(dp), intent(in) :: x(:)
integer :: i
u = 0
do i = 1, size(x)
   if (.not. any(x(1:i - 1) == x(i))) u = u + 1
end do
end function n_unique

elemental real(dp) function expm1_(x) result(y)
! numpy.expm1 accuracy for small arguments
real(dp), intent(in) :: x
real(dp) :: u
u = exp(x)
if (u == 1.0_dp) then
   y = x
else if (u - 1.0_dp == -1.0_dp) then
   y = -1.0_dp
else
   y = (u - 1.0_dp)*x/log(u)
end if
end function expm1_

end module qis_component_score_tilt
