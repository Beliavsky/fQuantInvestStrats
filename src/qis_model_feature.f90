! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/attribution/model_feature.py (factorial / Harsanyi and Shapley
! attribution of layered-model feature effects, each analysed by the full-sample model-layer
! attribution) and qis/portfolio/attribution/decision_contributions.py (linked period
! contributions and Shapley allocation of complete coalition experiments).
!
! Data mapping (pandas -> Fortran):
! - features are numbered 1..nf in sorted name order; a coalition (frozenset of features) is
!   the bitmask with bit j-1 set when feature j is included; mappings keyed by coalitions are
!   arrays indexed by bitmask + 1 (the empty production coalition is index 1).
! - a ModelLayerNavs bundle is a (t, nl) panel with columns benchmark, risk layer, signal layer,
!   full model and optional full-model net (nl = 4 or 5) on a common date grid; the scenario
!   mapping is navs(t, nl, 2**nf).
! - deterministic orders (power set by size then lexicographically, factorial effects, Shapley
!   features, summary rows) follow the Python dictionaries.
module qis_model_feature
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_dates, only: get_annualization_factor
use qis_regression, only: hac_mean_result, estimate_hac_mean
use qis_model_layer, only: model_layer_alpha_beta_t, compute_model_layer_alpha_beta_attribution, &
   column_index, ML_ROW_RISK, ML_ROW_SIGNAL, ML_ROW_INTEGRATION, ML_ROW_FULL, ML_ROW_FULL_NET, &
   ML_COL_ALPHA_AN, ML_COL_AN_CI_LOW, ML_COL_AN_CI_HIGH, ML_COL_BETA, ML_COL_ALPHA_PVALUE, &
   ALPHA_HAC_LAGS, ALPHA_CONFIDENCE_LEVEL
implicit none
private
public :: model_feature_attribution_t, compute_model_feature_alpha_beta_attribution, &
   all_coalitions, harsanyi_powers, shapley_powers, link_return_contributions, &
   shapley_return_contributions, popcount_mask

real(dp), parameter, public :: MODEL_FEATURE_IDENTITY_TOLERANCE = 1.0e-10_dp
integer, parameter, public :: EFFECT_FACTORIAL = 1, EFFECT_SHAPLEY = 2, EFFECT_JOINT = 3
integer, parameter, public :: MF_LABEL_LEN = 64

! ModelFeatureAlphaBetaAttribution
type :: model_feature_attribution_t
   integer :: n_features = 0, n_layers = 4
   logical :: has_net = .false.
   integer, allocatable :: dates(:)
   integer, allocatable :: coalitions(:)              ! power-set order (bitmasks)
   real(dp), allocatable :: scenario_navs(:, :, :)     ! (t, nl, bitmask + 1), unit-normalised
   integer, allocatable :: factorial_coalitions(:)    ! non-empty coalitions in power-set order
   real(dp), allocatable :: factorial_effect_navs(:, :, :)  ! (t, nl, factorial effect)
   real(dp), allocatable :: shapley_feature_navs(:, :, :)   ! (t, nl, feature)
   real(dp), allocatable :: joint_effect_navs(:, :)
   type(model_layer_alpha_beta_t), allocatable :: factorial_effect_attributions(:)
   type(model_layer_alpha_beta_t), allocatable :: feature_attributions(:)
   type(model_layer_alpha_beta_t) :: joint_attribution
   real(dp), allocatable :: summary(:, :)             ! (effect row, summary column)
   character(len=MF_LABEL_LEN), allocatable :: summary_columns(:)
   integer, allocatable :: summary_effect_type(:)     ! EFFECT_*
   integer, allocatable :: summary_effect(:)          ! coalition bitmask (Shapley: feature number)
   real(dp), allocatable :: identity_errors(:)
   character(len=MF_LABEL_LEN), allocatable :: identity_names(:)
   character(len=16) :: freq = 'ME'
   integer :: hac_lags = ALPHA_HAC_LAGS
   real(dp) :: confidence_level = ALPHA_CONFIDENCE_LEVEL
end type model_feature_attribution_t

contains

! ------------------------------------------------------------ coalitions

pure integer function popcount_mask(mask) result(c)
integer, intent(in) :: mask
c = popcnt(mask)
end function popcount_mask

function subsets_of(items) result(masks)
! _all_coalitions(items): every subset of the given features by size, then lexicographically
integer, intent(in) :: items(:)
integer, allocatable :: masks(:)
integer :: m, s, k, pos(size(items)), i, mask, k2
m = size(items)
allocate (masks(2**m))
k = 0
do s = 0, m
   pos(1:s) = [(i, i=1, s)]
   do
      mask = 0
      do i = 1, s
         mask = ibset(mask, items(pos(i)) - 1)
      end do
      k = k + 1
      masks(k) = mask
      ! next combination
      i = s
      do while (i >= 1)
         if (pos(i) < m - s + i) exit
         i = i - 1
      end do
      if (i < 1) exit
      pos(i) = pos(i) + 1
      pos(i + 1:s) = [(pos(i) + k2, k2=1, s - i)]
   end do
end do
end function subsets_of

function all_coalitions(nf) result(masks)
! _all_coalitions: the complete power set of nf features in deterministic order
integer, intent(in) :: nf
integer, allocatable :: masks(:)
integer :: i
masks = subsets_of([(i, i=1, nf)])
end function all_coalitions

function members(mask, nf) result(items)
integer, intent(in) :: mask, nf
integer, allocatable :: items(:)
integer :: j
allocate (items(0))
do j = 1, nf
   if (btest(mask, j - 1)) items = [items, j]
end do
end function members

subroutine harsanyi_powers(coalition, nf, masks, powers)
! _harsanyi_powers: inclusion-exclusion powers of one Harsanyi dividend, in multiplication order
integer, intent(in) :: coalition, nf
integer, allocatable, intent(out) :: masks(:)
real(dp), allocatable, intent(out) :: powers(:)
integer, allocatable :: subs(:)
integer :: i
subs = subsets_of(members(coalition, nf))
masks = [coalition, 0]
do i = 1, size(subs)
   if (subs(i) /= coalition .and. subs(i) /= 0) masks = [masks, subs(i)]
end do
allocate (powers(size(masks)))
do i = 1, size(masks)
   powers(i) = real((-1)**(popcnt(coalition) - popcnt(masks(i))), dp)
end do
end subroutine harsanyi_powers

real(dp) function factorial_r(n) result(f)
integer, intent(in) :: n
integer :: i
f = 1.0_dp
do i = 2, n
   f = f*i
end do
end function factorial_r

subroutine shapley_powers(feature, nf, masks, powers)
! _shapley_powers: scenario powers producing one exact Shapley feature path
integer, intent(in) :: feature, nf
integer, allocatable, intent(out) :: masks(:)
real(dp), allocatable, intent(out) :: powers(:)
integer, allocatable :: others(:), subs(:)
integer :: i, j, s
real(dp) :: w
allocate (others(0))
do j = 1, nf
   if (j /= feature) others = [others, j]
end do
subs = subsets_of(others)
allocate (masks(2*size(subs)), powers(2*size(subs)))
do i = 1, size(subs)
   s = popcnt(subs(i))
   w = factorial_r(s)*factorial_r(nf - s - 1)/factorial_r(nf)
   masks(2*i - 1) = ibset(subs(i), feature - 1)
   powers(2*i - 1) = w
   masks(2*i) = subs(i)
   powers(2*i) = -w
end do
end subroutine shapley_powers

! ------------------------------------------------------------ model-feature attribution

function combine_layer_navs(scen, masks, powers) result(effect)
! _combine_layer_navs: products of scenario NAV powers, rebased to one; benchmark from the
! production scenario
real(dp), intent(in) :: scen(:, :, :)
integer, intent(in) :: masks(:)
real(dp), intent(in) :: powers(:)
real(dp), allocatable :: effect(:, :)
integer :: l, i
allocate (effect(size(scen, 1), size(scen, 2)))
effect(:, 1) = scen(:, 1, 1)
do l = 2, size(scen, 2)
   effect(:, l) = scen(:, l, masks(1) + 1)**powers(1)
   do i = 2, size(masks)
      effect(:, l) = effect(:, l)*scen(:, l, masks(i) + 1)**powers(i)
   end do
   effect(:, l) = effect(:, l)/effect(1, l)
end do
end function combine_layer_navs

function layer_attribution(dates, nav, freq, hac_lags, confidence_level) result(a)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: nav(:, :)
character(len=*), intent(in) :: freq
integer, intent(in) :: hac_lags
real(dp), intent(in) :: confidence_level
type(model_layer_alpha_beta_t) :: a
if (size(nav, 2) == 5) then
   a = compute_model_layer_alpha_beta_attribution(dates, nav(:, 1), nav(:, 2), nav(:, 3), &
      nav(:, 4), freq=freq, full_model_net_nav=nav(:, 5), hac_lags=hac_lags, &
      confidence_level=confidence_level)
else
   a = compute_model_layer_alpha_beta_attribution(dates, nav(:, 1), nav(:, 2), nav(:, 3), &
      nav(:, 4), freq=freq, hac_lags=hac_lags, confidence_level=confidence_level)
end if
end function layer_attribution

function annualised_mean_hac_interval(a, component) result(v)
! _annualised_mean_hac_interval: annualised mean and constant-only Bartlett-HAC interval
type(model_layer_alpha_beta_t), intent(in) :: a
character(len=*), intent(in) :: component
real(dp) :: v(3)
type(hac_mean_result) :: h
real(dp) :: an
integer :: k
k = column_index(a%component_names, component)
h = estimate_hac_mean(pack(a%component_returns(:, k), .not. is_nan(a%component_returns(:, k))), &
   a%hac_lags, a%confidence_level)
an = get_annualization_factor(trim(a%freq))
v(1) = an*h%mean
if (abs(v(1) - a%annualised_components(k)) > MODEL_FEATURE_IDENTITY_TOLERANCE) &
   call qis_error(component//' HAC mean does not match its annualised component')
v(2) = an*h%confidence_interval(1)
v(3) = an*h%confidence_interval(2)
end function annualised_mean_hac_interval

function summary_row(a, has_net) result(row)
! one row of _attribution_summary
type(model_layer_alpha_beta_t), intent(in) :: a
logical, intent(in) :: has_net
real(dp), allocatable :: row(:)
integer :: layers(5), il
row = annualised_mean_hac_interval(a, 'Full Model Return')
if (has_net) row = [row, annualised_mean_hac_interval(a, 'Full Model Net Return')]
layers = [ML_ROW_RISK, ML_ROW_SIGNAL, ML_ROW_INTEGRATION, ML_ROW_FULL, ML_ROW_FULL_NET]
do il = 1, merge(5, 4, has_net)
   associate (t => a%regression_table(layers(il), :))
      row = [row, t(ML_COL_ALPHA_AN), t(ML_COL_AN_CI_LOW), t(ML_COL_AN_CI_HIGH), t(ML_COL_BETA), &
         t(ML_COL_ALPHA_PVALUE)]
   end associate
end do
end function summary_row

function summary_column_names(has_net) result(names)
logical, intent(in) :: has_net
character(len=MF_LABEL_LEN), allocatable :: names(:)
character(len=16), parameter :: lnames(5) = [character(len=16) :: 'Risk Layer', 'Signal Layer', &
   'Integration', 'Full Model', 'Full Model Net']
integer :: il, nl, k
character(len=:), allocatable :: s
nl = merge(5, 4, has_net)
allocate(names(merge(6, 3, has_net) + 5*nl))
names(1) = 'Annualised Full Model Return'
names(2) = 'Annualised Full Model Return CI Low'
names(3) = 'Annualised Full Model Return CI High'
k = 3
if (has_net) then
   names(4) = 'Annualised Full Model Net Return'
   names(5) = 'Annualised Full Model Net Return CI Low'
   names(6) = 'Annualised Full Model Net Return CI High'
   k = 6
end if
do il = 1, nl
   s = trim(lnames(il))
   names(k + 1) = s//' Alpha'
   names(k + 2) = s//' Alpha CI Low'
   names(k + 3) = s//' Alpha CI High'
   names(k + 4) = s//' Beta'
   names(k + 5) = s//' Alpha p-value'
   k = k + 5
end do
end function summary_column_names

real(dp) function max_log_return_identity_error(left, parts) result(e)
! _max_log_return_identity_error: maximum pointwise log-return reconstruction error
real(dp), intent(in) :: left(:), parts(:, :)
real(dp) :: lr(size(left) - 1), rr(size(left) - 1)
integer :: n, k
n = size(left)
lr = log(left(2:n)) - log(left(1:n - 1))
rr = 0.0_dp
do k = 1, size(parts, 2)
   rr = rr + (log(parts(2:n, k)) - log(parts(1:n - 1, k)))
end do
e = maxval(abs(lr - rr))
end function max_log_return_identity_error

real(dp) function alpha_bridge_error(a) result(e)
type(model_layer_alpha_beta_t), intent(in) :: a
associate (t => a%regression_table(:, ML_COL_ALPHA_AN))
   e = abs(t(ML_ROW_FULL) - (t(ML_ROW_RISK) + t(ML_ROW_SIGNAL) + t(ML_ROW_INTEGRATION)))
end associate
end function alpha_bridge_error

function compute_model_feature_alpha_beta_attribution(dates, scenario_navs, freq, hac_lags, &
   confidence_level) result(res)
! compute_model_feature_alpha_beta_attribution: factorial and Shapley attribution of
! layered-model feature changes; scenario_navs(t, nl, 2**nf) indexed by coalition bitmask + 1
integer, intent(in) :: dates(:)
real(dp), intent(in) :: scenario_navs(:, :, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_level
type(model_feature_attribution_t) :: res
integer :: nt, nl, nc, nf, i, l, c, k, j, nrow, ne
logical, allocatable :: keep(:)
integer, allocatable :: masks(:)
real(dp), allocatable :: powers(:), parts(:, :)
character(len=20), parameter :: field(4) = [character(len=20) :: 'risk_layer_nav', &
   'signal_layer_nav', 'full_model_nav', 'full_model_net_nav']
res%freq = 'ME'
if (present(freq)) res%freq = freq
if (present(hac_lags)) res%hac_lags = hac_lags
if (present(confidence_level)) res%confidence_level = confidence_level
if (res%hac_lags < 0) call qis_error('hac_lags must be non-negative, got '//str(res%hac_lags))
if (.not. (res%confidence_level > 0.0_dp .and. res%confidence_level < 1.0_dp)) &
   call qis_error('confidence_level must be between zero and one')
nt = size(scenario_navs, 1); nl = size(scenario_navs, 2); nc = size(scenario_navs, 3)
if (size(dates) /= nt) call qis_error('dates and scenario NAVs must have the same length')
if (nl /= 4 .and. nl /= 5) call qis_error('scenario NAVs need 4 or 5 layer columns')
nf = 0
do while (2**nf < nc)
   nf = nf + 1
end do
if (nf < 1 .or. 2**nf /= nc) call qis_error('feature attribution requires the complete factorial experiment')
res%n_features = nf; res%n_layers = nl; res%has_net = nl == 5
res%coalitions = all_coalitions(nf)
! _align_scenario_layer_navs: common sample, positivity, unit normalisation, same benchmark
keep = [(.not. any(is_nan(scenario_navs(i, :, :))), i=1, nt)]
if (count(keep) < 3) call qis_error('factorial layer NAVs require at least three common observations')
res%dates = pack(dates, keep)
allocate (res%scenario_navs(count(keep), nl, nc))
do c = 1, nc
   do l = 1, nl
      res%scenario_navs(:, l, c) = pack(scenario_navs(:, l, c), keep)
   end do
end do
if (.not. all(is_finite(res%scenario_navs)) .or. any(res%scenario_navs <= 0.0_dp)) &
   call qis_error('factorial layer NAVs must be finite and strictly positive')
do c = 1, nc
   do l = 1, nl
      res%scenario_navs(:, l, c) = res%scenario_navs(:, l, c)/res%scenario_navs(1, l, c)
   end do
end do
do k = 2, nc
   c = res%coalitions(k) + 1
   if (maxval(abs(res%scenario_navs(:, 1, c) - res%scenario_navs(:, 1, 1))) > &
      MODEL_FEATURE_IDENTITY_TOLERANCE) call qis_error('benchmark changed in a coalition')
end do
do c = 2, nc
   res%scenario_navs(:, 1, c) = res%scenario_navs(:, 1, 1)
end do
nt = size(res%dates)
! effect paths
res%factorial_coalitions = res%coalitions(2:)
allocate (res%factorial_effect_navs(nt, nl, nc - 1), res%shapley_feature_navs(nt, nl, nf))
do k = 1, nc - 1
   call harsanyi_powers(res%factorial_coalitions(k), nf, masks, powers)
   res%factorial_effect_navs(:, :, k) = combine_layer_navs(res%scenario_navs, masks, powers)
end do
do j = 1, nf
   call shapley_powers(j, nf, masks, powers)
   res%shapley_feature_navs(:, :, j) = combine_layer_navs(res%scenario_navs, masks, powers)
end do
res%joint_effect_navs = combine_layer_navs(res%scenario_navs, [nc - 1, 0], [1.0_dp, -1.0_dp])
! attributions
allocate (res%factorial_effect_attributions(nc - 1), res%feature_attributions(nf))
do k = 1, nc - 1
   res%factorial_effect_attributions(k) = layer_attribution(res%dates, &
      res%factorial_effect_navs(:, :, k), trim(res%freq), res%hac_lags, res%confidence_level)
end do
do j = 1, nf
   res%feature_attributions(j) = layer_attribution(res%dates, res%shapley_feature_navs(:, :, j), &
      trim(res%freq), res%hac_lags, res%confidence_level)
end do
res%joint_attribution = layer_attribution(res%dates, res%joint_effect_navs, trim(res%freq), &
   res%hac_lags, res%confidence_level)
! _identity_errors
ne = 2*(nl - 1) + (nc - 1) + nf + 1
allocate (res%identity_errors(ne), res%identity_names(ne))
i = 0
do l = 2, nl
   parts = res%factorial_effect_navs(:, l, :)
   i = i + 1
   res%identity_names(i) = trim(field(l - 1))//' factorial sum = joint'
   res%identity_errors(i) = max_log_return_identity_error(res%joint_effect_navs(:, l), parts)
   parts = res%shapley_feature_navs(:, l, :)
   i = i + 1
   res%identity_names(i) = trim(field(l - 1))//' Shapley sum = joint'
   res%identity_errors(i) = max_log_return_identity_error(res%joint_effect_navs(:, l), parts)
end do
do k = 1, nc - 1
   i = i + 1
   res%identity_names(i) = 'factorial:'//coalition_label(res%factorial_coalitions(k), '+')// &
      ' QIS alpha bridge'
   res%identity_errors(i) = alpha_bridge_error(res%factorial_effect_attributions(k))
end do
do j = 1, nf
   i = i + 1
   res%identity_names(i) = 'Shapley:'//str(j)//' QIS alpha bridge'
   res%identity_errors(i) = alpha_bridge_error(res%feature_attributions(j))
end do
i = i + 1
res%identity_names(i) = 'joint QIS alpha bridge'
res%identity_errors(i) = alpha_bridge_error(res%joint_attribution)
if (any(res%identity_errors > MODEL_FEATURE_IDENTITY_TOLERANCE)) &
   call qis_error('model-feature attribution identity checks failed')
! _attribution_summary
nrow = (nc - 1) + nf + 1
res%summary_columns = summary_column_names(res%has_net)
allocate (res%summary(nrow, size(res%summary_columns)), res%summary_effect_type(nrow), &
   res%summary_effect(nrow))
do k = 1, nc - 1
   res%summary(k, :) = summary_row(res%factorial_effect_attributions(k), res%has_net)
   res%summary_effect_type(k) = EFFECT_FACTORIAL
   res%summary_effect(k) = res%factorial_coalitions(k)
end do
do j = 1, nf
   res%summary(nc - 1 + j, :) = summary_row(res%feature_attributions(j), res%has_net)
   res%summary_effect_type(nc - 1 + j) = EFFECT_SHAPLEY
   res%summary_effect(nc - 1 + j) = j
end do
res%summary(nrow, :) = summary_row(res%joint_attribution, res%has_net)
res%summary_effect_type(nrow) = EFFECT_JOINT
res%summary_effect(nrow) = nc - 1
end function compute_model_feature_alpha_beta_attribution

function coalition_label(mask, sep) result(s)
integer, intent(in) :: mask
character(len=*), intent(in) :: sep
character(len=:), allocatable :: s
integer :: j
s = ''
do j = 1, bit_size(mask) - 1
   if (btest(mask, j - 1)) then
      if (len(s) > 0) s = s//sep
      s = s//str(j)
   end if
end do
end function coalition_label

! ------------------------------------------------------------ decision contributions

function link_return_contributions(contributions, returns) result(linked)
! link_return_contributions: period contributions (t, g) linked on beginning wealth
real(dp), intent(in) :: contributions(:, :), returns(:)
real(dp) :: linked(size(contributions, 2))
real(dp) :: wealth
integer :: t
if (size(contributions, 1) == 0 .or. size(contributions, 2) == 0 .or. &
   size(contributions, 1) /= size(returns)) &
   call qis_error('expected nonempty aligned returns and unique ordered observations')
if (.not. (all(is_finite(contributions)) .and. all(is_finite(returns)) .and. all(returns > -1.0_dp))) &
   call qis_error('returns and contributions must be finite with positive wealth')
do t = 1, size(returns)
   if (abs(sum(contributions(t, :)) - returns(t)) > 1.0e-12_dp + 1.0e-12_dp*abs(returns(t))) &
      call qis_error('period contributions do not reconcile to returns')
end do
linked = 0.0_dp
wealth = 1.0_dp
do t = 1, size(returns)
   linked = linked + contributions(t, :)*wealth
   wealth = wealth*(1.0_dp + returns(t))
end do
end function link_return_contributions

function shapley_return_contributions(scenarios) result(alloc)
! shapley_return_contributions: Shapley allocation (g, nf) of full-minus-empty contribution
! vectors; scenarios(g, 2**nf) indexed by coalition bitmask + 1
real(dp), intent(in) :: scenarios(:, :)
real(dp), allocatable :: alloc(:, :)
integer :: nf, nc, j, i
integer, allocatable :: masks(:)
real(dp), allocatable :: powers(:)
nc = size(scenarios, 2)
nf = 0
do while (2**nf < nc)
   nf = nf + 1
end do
if (nf < 1 .or. 2**nf /= nc) call qis_error('feature attribution requires the complete factorial experiment')
if (size(scenarios, 1) == 0 .or. .not. all(is_finite(scenarios))) &
   call qis_error('expected finite vectors with identical unique group labels')
allocate (alloc(size(scenarios, 1), nf))
do j = 1, nf
   call shapley_powers(j, nf, masks, powers)
   alloc(:, j) = 0.0_dp
   do i = 1, size(masks)
      alloc(:, j) = alloc(:, j) + powers(i)*scenarios(:, masks(i) + 1)
   end do
end do
end function shapley_return_contributions

end module qis_model_feature
