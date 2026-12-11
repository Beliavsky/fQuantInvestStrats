! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/stress/scenarios.py (ScenarioMode, ShockConvention, StressScenarios:
! family expansion, simple/log conventions, independent and conditional completion) and
! qis/portfolio/stress/historical.py (HistoricalScenarioSelection: monthly window and
! factor-ranked selection).
!
! A request is a scenario-by-key matrix of anchors (NaN = unspecified). Each key is a factor
! index (> 0) or a factor family, given as -g for the g-th FactorGroupSpec of the RiskModel.
! Scenario labels are row indices; a numeric grid axis may be attached (axis). Factor return
! types (perfstats ReturnTypes) are integer codes per factor (absent = all LOG). Dates are
! integer day numbers of qis_dates. Skipped: descriptions, axis_label, metadata() /
! historical_captions (string formatting).
module qis_stress_scenarios
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: date_to_ymd, month_end
use qis_np_ops, only: argsort
use qis_risk_model, only: risk_model_t, risk_model_date_index
use qis_stress_testing, only: conditional_factor_shock, log1p
implicit none
private
public :: MODE_INDEPENDENT, MODE_CONDITIONAL, CONVENTION_LOG, CONVENTION_SIMPLE, &
   CONVENTION_MODEL, FACTOR_RETURN_LOG, FACTOR_RETURN_DIFFERENCE, stress_scenarios_t, &
   stress_scenarios_new, scenario_row_mode, expanded_anchors, resolve_scenarios, &
   historical_selection_t, historical_selection_new, historical_window, historical_select

! ScenarioMode (0 in scenario_modes = no row-specific override)
integer, parameter :: MODE_INDEPENDENT = 1, MODE_CONDITIONAL = 2
! ShockConvention
integer, parameter :: CONVENTION_LOG = 1, CONVENTION_SIMPLE = 2, CONVENTION_MODEL = 3
! perfstats ReturnTypes used for factor coordinates
integer, parameter :: FACTOR_RETURN_LOG = 1, FACTOR_RETURN_DIFFERENCE = 2

type :: stress_scenarios_t
   ! StressScenarios: requested factor/family anchors with explicit completion and units
   real(dp), allocatable :: anchors(:, :)     ! scenarios x keys, NaN = unspecified
   integer, allocatable :: keys(:)            ! > 0 factor index, < 0 minus a factor-group index
   integer :: mode = MODE_INDEPENDENT
   integer :: convention = CONVENTION_LOG
   integer, allocatable :: scenario_modes(:)  ! per scenario, 0 = use the batch mode
   logical :: has_scenario_modes = .false.
   real(dp), allocatable :: axis(:)           ! optional numeric scenario index (grid axis)
   logical :: has_axis = .false.
end type stress_scenarios_t

type :: historical_selection_t
   ! HistoricalScenarioSelection: worst monthly changes of a named factor
   integer :: factor = 1
   integer :: start_date = 0
   integer :: count = 10
   integer :: end_date = 0
   logical :: has_end_date = .false.
   logical :: ascending = .true.
   integer :: return_type = FACTOR_RETURN_LOG
end type historical_selection_t

contains

function stress_scenarios_new(anchors, keys, mode, convention, scenario_modes, axis) result(s)
! StressScenarios.__post_init__: nonempty request, finite supplied anchors, every row anchored
real(dp), intent(in) :: anchors(:, :)
integer, intent(in) :: keys(:)
integer, intent(in), optional :: mode, convention, scenario_modes(:)
real(dp), intent(in), optional :: axis(:)
type(stress_scenarios_t) :: s
integer :: i
if (present(mode)) s%mode = mode
if (present(convention)) s%convention = convention
if (s%mode < MODE_INDEPENDENT .or. s%mode > MODE_CONDITIONAL .or. &
    s%convention < CONVENTION_LOG .or. s%convention > CONVENTION_MODEL) &
   call qis_error('mode and convention must use their public enums')
if (size(anchors) == 0 .or. size(keys) /= size(anchors, 2)) &
   call qis_error('scenario anchors must be nonempty with unique labels')
do i = 1, size(keys)
   if (count(keys == keys(i)) > 1 .or. keys(i) == 0) &
      call qis_error('scenario anchors must be nonempty with unique labels')
end do
if (any(.not. is_finite(anchors) .and. .not. is_nan(anchors))) &
   call qis_error('every scenario needs finite supplied anchors')
do i = 1, size(anchors, 1)
   if (all(is_nan(anchors(i, :)))) call qis_error('every scenario needs finite supplied anchors')
end do
allocate (s%scenario_modes(size(anchors, 1)))
s%scenario_modes = 0
if (present(scenario_modes)) then
   if (size(scenario_modes) /= size(anchors, 1) .or. any(scenario_modes < 0) .or. &
       any(scenario_modes > MODE_CONDITIONAL)) &
      call qis_error('scenario_modes must map scenario IDs to ScenarioMode')
   s%scenario_modes = scenario_modes
   s%has_scenario_modes = any(scenario_modes > 0)
end if
if (present(axis)) then
   if (size(axis) /= size(anchors, 1)) call qis_error('axis must label every scenario')
   s%axis = axis
   s%has_axis = .true.
end if
s%anchors = anchors
s%keys = keys
end function stress_scenarios_new

integer function scenario_row_mode(s, i, mode) result(m)
! scenario_modes.get(label, mode): row-specific completion policy
type(stress_scenarios_t), intent(in) :: s
integer, intent(in) :: i
integer, intent(in), optional :: mode
m = s%mode
if (present(mode)) m = mode
if (s%scenario_modes(i) > 0) m = s%scenario_modes(i)
end function scenario_row_mode

function expanded_anchors(s, rm, risk_date, return_types) result(res)
! StressScenarios.expanded_anchors: expand families (simple bumps split before log1p);
! scenarios x factors with NaN only for unspecified factors
type(stress_scenarios_t), intent(in) :: s
type(risk_model_t), intent(in) :: rm
integer, intent(in) :: risk_date
integer, intent(in), optional :: return_types(:)
real(dp), allocatable :: res(:, :)
real(dp), allocatable :: row(:)
logical, allocatable :: supplied(:)
integer :: k, nk, i, j, g, m, f, ng
if (.not. rm%has_loadings) call qis_error('scenario resolution requires an exact factor-model date')
k = risk_model_date_index(rm, risk_date)
nk = size(rm%factor_loadings, 2)
ng = 0
if (allocated(rm%factor_groups)) ng = size(rm%factor_groups)
if (any(s%keys > nk) .or. any(s%keys < -ng)) call qis_error('unknown scenario factors/groups')
allocate (res(size(s%anchors, 1), nk), row(nk), supplied(nk))
res = nan()
do i = 1, size(s%anchors, 1)
   row = nan()
   supplied = .false.
   do j = 1, size(s%keys)
      if (is_nan(s%anchors(i, j))) cycle
      if (s%keys(j) < 0) then
         g = -s%keys(j)
         do m = 1, size(rm%factor_groups(g)%members)
            f = rm%factor_groups(g)%members(m)
            if (supplied(f)) call qis_error('conflicting family/member anchors')
            supplied(f) = .true.
            row(f) = s%anchors(i, j)*rm%factor_groups(g)%weights(m)
         end do
      else
         f = s%keys(j)
         if (supplied(f)) call qis_error('conflicting family/member anchors')
         supplied(f) = .true.
         row(f) = s%anchors(i, j)
      end if
   end do
   if (s%convention /= CONVENTION_MODEL .and. present(return_types)) then
      if (any(supplied .and. return_types /= FACTOR_RETURN_LOG)) &
         call qis_error('Non-log factors require MODEL shocks in their declared units')
   end if
   if (s%convention == CONVENTION_SIMPLE) then
      if (any(supplied .and. row <= -1.0_dp)) call qis_error('each expanded simple-return bump must exceed -1')
      where (supplied) row = log1p(row)
   end if
   if (any(supplied .and. .not. is_finite(row))) call qis_error('expanded factor anchors must be finite')
   res(i, :) = row
end do
end function expanded_anchors

function resolve_scenarios(s, rm, risk_date, mode, return_types) result(res)
! StressScenarios.resolve: complete log-shock vectors (independent: zero fill; conditional:
! E[x | anchors] under the factor covariance), preserving supplied anchors exactly
type(stress_scenarios_t), intent(in) :: s
type(risk_model_t), intent(in) :: rm
integer, intent(in) :: risk_date
integer, intent(in), optional :: mode, return_types(:)
real(dp), allocatable :: res(:, :)
real(dp), allocatable :: expanded(:, :)
integer, allocatable :: anchors(:)
integer :: i, k, f, nk
if (present(mode)) then
   if (mode < MODE_INDEPENDENT .or. mode > MODE_CONDITIONAL) call qis_error('mode must be a ScenarioMode')
end if
expanded = expanded_anchors(s, rm, risk_date, return_types)
nk = size(expanded, 2)
k = risk_model_date_index(rm, risk_date)
allocate (res(size(expanded, 1), nk))
do i = 1, size(expanded, 1)
   if (scenario_row_mode(s, i, mode) == MODE_INDEPENDENT) then
      res(i, :) = merge(0.0_dp, expanded(i, :), is_nan(expanded(i, :)))
   else if (.not. any(is_nan(expanded(i, :)))) then
      res(i, :) = expanded(i, :)
   else
      if (.not. rm%has_factor_block) call qis_error('conditional scenarios require factor covariance')
      anchors = pack([(f, f=1, nk)], .not. is_nan(expanded(i, :)))
      res(i, :) = conditional_factor_shock(rm%factor_covar(:, :, k), anchors, expanded(i, anchors))
      res(i, anchors) = expanded(i, anchors)
   end if
end do
end function resolve_scenarios

function historical_selection_new(factor, start_date, count, end_date, ascending, return_type) &
   result(sel)
! HistoricalScenarioSelection.__post_init__: named factor, positive count, ordered dates
integer, intent(in) :: factor, start_date
integer, intent(in), optional :: count, end_date, return_type
logical, intent(in), optional :: ascending
type(historical_selection_t) :: sel
sel%factor = factor
sel%start_date = start_date
if (present(count)) sel%count = count
if (present(ascending)) sel%ascending = ascending
if (present(return_type)) sel%return_type = return_type
if (sel%return_type /= FACTOR_RETURN_LOG .and. sel%return_type /= FACTOR_RETURN_DIFFERENCE) &
   call qis_error('Invalid historical ordering or return type')
if (factor < 1) call qis_error('historical ranking factor must be a nonempty name')
if (sel%count < 1) call qis_error('historical count must be a positive integer')
if (present(end_date)) then
   if (end_date < start_date) call qis_error('historical selection dates must be valid and ordered')
   sel%end_date = end_date
   sel%has_end_date = .true.
end if
end function historical_selection_new

logical function is_month_end(d)
integer, intent(in) :: d
integer :: y, m, dd
call date_to_ymd(d, y, m, dd)
is_month_end = d == month_end(y, m)
end function is_month_end

subroutine historical_window(sel, dates, history, cutoff, months, window)
! HistoricalScenarioSelection.window: month-end vectors reindexed to the calendar months from
! the start month to min(cutoff, end_date) rolled back to a month end
type(historical_selection_t), intent(in) :: sel
integer, intent(in) :: dates(:), cutoff
real(dp), intent(in) :: history(:, :)
integer, allocatable, intent(out) :: months(:)
real(dp), allocatable, intent(out) :: window(:, :)
integer :: i, j, y, m, d, last, end
if (size(dates) /= size(history, 1) .or. sel%factor > size(history, 2)) &
   call qis_error('historical selection requires unique month-end factor vectors')
do i = 1, size(dates)
   if (count(dates == dates(i)) > 1 .or. .not. is_month_end(dates(i))) &
      call qis_error('historical selection requires unique month-end factor vectors')
end do
end = cutoff
if (sel%has_end_date) end = min(end, sel%end_date)
call date_to_ymd(end, y, m, d)
last = month_end(y, m)
if (last /= end) then
   m = m - 1
   if (m == 0) then
      m = 12; y = y - 1
   end if
   last = month_end(y, m)
end if
call date_to_ymd(sel%start_date, y, m, d)
allocate (months(0))
do while (month_end(y, m) <= last)
   months = [months, month_end(y, m)]
   m = m + 1
   if (m == 13) then
      m = 1; y = y + 1
   end if
end do
allocate (window(size(months), size(history, 2)))
window = nan()
do i = 1, size(months)
   j = findloc(dates, months(i), dim=1)
   if (j > 0) window(i, :) = history(j, :)
end do
if (size(months) < sel%count) call qis_error('insufficient months for the requested historical scenario count')
if (.not. all(is_finite(window(:, sel%factor)))) call qis_error('missing ranking-factor history')
end subroutine historical_window

function historical_select(sel, dates, history, cutoff) result(rows)
! HistoricalScenarioSelection.select: window rows of the count most extreme ranking-factor
! changes (stable, chronological ties), all complete
type(historical_selection_t), intent(in) :: sel
integer, intent(in) :: dates(:), cutoff
real(dp), intent(in) :: history(:, :)
integer, allocatable :: rows(:)
integer, allocatable :: months(:), order(:)
real(dp), allocatable :: window(:, :)
integer :: i
call historical_window(sel, dates, history, cutoff, months, window)
if (sel%ascending) then
   order = argsort(window(:, sel%factor))
else
   order = argsort(-window(:, sel%factor))
end if
rows = order(1:sel%count)
do i = 1, size(rows)
   if (.not. all(is_finite(window(rows(i), :)))) &
      call qis_error('selected historical months lack complete factor shocks')
end do
end function historical_select

end module qis_stress_scenarios
