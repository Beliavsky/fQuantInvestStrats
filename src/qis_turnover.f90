! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/turnover.py (two-sided portfolio turnover) and
! qis/perfstats/drawdown_events.py (strategy returns over benchmark drawdown episodes).
module qis_turnover
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_perf_stats, only: dd_episode_t, compute_drawdowns_stats_table
use qis_dates, only: searchsorted_left
implicit none
private
public :: TURNOVER_TARGET_WEIGHTS, TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS, &
   TURNOVER_EXECUTED_NOTIONAL_NAV, TURNOVER_EXECUTED_NOTIONAL_GROSS, compute_turnover, &
   resolve_turnover_computation_type, dd_event_t, compute_benchmark_drawdown_events

! TurnoverComputationType
integer, parameter :: TURNOVER_TARGET_WEIGHTS = 1, TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS = 2, &
   TURNOVER_EXECUTED_NOTIONAL_NAV = 3, TURNOVER_EXECUTED_NOTIONAL_GROSS = 4

type :: dd_event_t
   ! one row of compute_benchmark_drawdown_events
   integer :: peak = 0, trough = 0, end = 0, recovery = -huge(1)   ! -huge = NaT
   character(len=32) :: name = ''
   real(dp) :: benchmark_trough_return = 0.0_dp, benchmark_recovery_return = 0.0_dp, &
      strategy_trough_return = 0.0_dp, strategy_recovery_return = 0.0_dp
end type dd_event_t

contains

integer function resolve_turnover_computation_type(default, computation_type, &
   is_unit_based_traded_volume) result(ct)
! resolve_turnover_computation_type: the enum or the deprecated boolean selector
integer, intent(in) :: default
integer, intent(in), optional :: computation_type
logical, intent(in), optional :: is_unit_based_traded_volume
if (present(computation_type) .and. present(is_unit_based_traded_volume)) &
   call qis_error('pass turnover_computation_type or is_unit_based_traded_volume, not both')
if (present(is_unit_based_traded_volume)) then
   call qis_warn('is_unit_based_traded_volume is deprecated for turnover')
   if (is_unit_based_traded_volume) then
      ct = TURNOVER_EXECUTED_NOTIONAL_GROSS
   else
      ct = TURNOVER_TARGET_WEIGHTS
   end if
else if (present(computation_type)) then
   ct = computation_type
else
   ct = default
end if
end function resolve_turnover_computation_type

function compute_turnover(computation_type, units, unit_notional, nav, input_weights, vols) &
   result(t)
! compute_turnover: per-instrument two-sided turnover; first row is NaN
integer, intent(in), optional :: computation_type
real(dp), intent(in), optional :: units(:, :), unit_notional(:, :), nav(:), &
   input_weights(:, :), vols(:, :)
real(dp), allocatable :: t(:, :)
real(dp), allocatable :: gross(:)
integer :: ct, i, n
ct = TURNOVER_EXECUTED_NOTIONAL_NAV
if (present(computation_type)) ct = computation_type
select case (ct)
case (TURNOVER_TARGET_WEIGHTS, TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS)
   if (.not. present(input_weights)) call qis_error('input_weights required')
   n = size(input_weights, 1)
   allocate (t(n, size(input_weights, 2)))
   t(1, :) = nan()
   if (n > 1) t(2:, :) = abs(input_weights(2:, :) - input_weights(:n - 1, :))
   if (ct == TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS) then
      if (.not. present(vols)) call qis_error('vols required')
      if (any(shape(vols) /= shape(input_weights))) &
         call qis_error('vols must be aligned with input_weights')
      if (any(vols < 0.0_dp) .or. any(.not. is_finite(vols) .and. .not. is_nan(vols))) &
         call qis_error('vols must not contain negative or infinite values')
      t = t*vols
   end if
case (TURNOVER_EXECUTED_NOTIONAL_NAV, TURNOVER_EXECUTED_NOTIONAL_GROSS)
   if (.not. (present(units) .and. present(unit_notional))) &
      call qis_error('units and unit_notional required')
   if (any(unit_notional < 0.0_dp) .or. &
       any(.not. is_finite(unit_notional) .and. .not. is_nan(unit_notional))) &
      call qis_error('unit_notional must not contain negative or infinite values')
   n = size(units, 1)
   allocate (t(n, size(units, 2)))
   t(1, :) = nan()
   if (n > 1) t(2:, :) = abs(units(2:, :) - units(:n - 1, :))*unit_notional(2:, :)
   if (ct == TURNOVER_EXECUTED_NOTIONAL_NAV) then
      if (.not. present(nav)) call qis_error('nav required for EXECUTED_NOTIONAL_NAV')
      do i = 1, n
         if (nav(i) == 0.0_dp) then
            t(i, :) = nan()
         else
            t(i, :) = t(i, :)/nav(i)
         end if
      end do
   else
      allocate (gross(n))
      do i = 1, n
         if (all(is_nan(units(i, :)*unit_notional(i, :)))) then
            gross(i) = nan()
         else
            gross(i) = sum(abs(units(i, :)*unit_notional(i, :)), &
               mask=.not. is_nan(units(i, :)*unit_notional(i, :)))
         end if
         if (gross(i) == 0.0_dp) then
            t(i, :) = nan()
         else
            t(i, :) = t(i, :)/gross(i)
         end if
      end do
   end if
case default
   call qis_error('unsupported turnover computation type')
end select
end function compute_turnover

function compute_benchmark_drawdown_events(strategy_dates, strategy_nav, benchmark_dates, &
   benchmark_nav, min_depth, window_peaks, window_troughs, window_names) result(events)
! compute_benchmark_drawdown_events: simple peak-to-trough and peak-to-recovery returns of the
! benchmark and the strategy over benchmark drawdown episodes deeper than min_depth (or over
! the supplied named windows)
integer, intent(in) :: strategy_dates(:), benchmark_dates(:)
real(dp), intent(in) :: strategy_nav(:), benchmark_nav(:)
real(dp), intent(in), optional :: min_depth
integer, intent(in), optional :: window_peaks(:), window_troughs(:)
character(len=*), intent(in), optional :: window_names(:)
type(dd_event_t), allocatable :: events(:)
type(dd_event_t), allocatable :: all_ev(:)
type(dd_episode_t), allocatable :: eps(:)
integer, allocatable :: bd(:), idx(:)
real(dp), allocatable :: bn(:)
logical, allocatable :: keep(:)
real(dp) :: md, loss
integer :: k, n, ip, it, j, i
md = 0.10_dp
if (present(min_depth)) md = min_depth
if (.not. is_finite(md) .or. md < 0.0_dp .or. md >= 1.0_dp) &
   call qis_error('min_depth must be a finite loss magnitude in [0, 1)')
bd = pack(benchmark_dates, .not. is_nan(benchmark_nav))
bn = pack(benchmark_nav, .not. is_nan(benchmark_nav))
if (present(window_peaks) .and. present(window_troughs)) then
   n = size(window_peaks)
   allocate (all_ev(n))
   do k = 1, n
      ip = locate(bd, window_peaks(k))
      it = locate(bd, window_troughs(k))
      if (ip == 0 .or. it == 0 .or. ip >= it) &
         call qis_error('supply observed benchmark peak and later trough dates')
      if (bn(ip) /= maxval(bn(ip:it)) .or. bn(it) /= minval(bn(ip:it))) &
         call qis_error('endpoints must be the peak and trough of the window')
      all_ev(k)%peak = bd(ip)
      all_ev(k)%trough = bd(it)
      all_ev(k)%end = bd(size(bd))
      do j = it + 1, size(bd)
         if (bn(j) >= bn(ip)) then
            all_ev(k)%recovery = bd(j)
            all_ev(k)%end = bd(j)
            exit
         end if
      end do
      if (present(window_names)) all_ev(k)%name = window_names(k)
   end do
else
   eps = compute_drawdowns_stats_table(bd, bn, freq='')
   n = size(eps)
   allocate (all_ev(n))
   do k = 1, n
      all_ev(k)%peak = eps(k)%start
      all_ev(k)%trough = eps(k)%trough
      all_ev(k)%end = eps(k)%end
      if (eps(k)%is_recovered) all_ev(k)%recovery = eps(k)%end
   end do
end if
do k = 1, n
   all_ev(k)%benchmark_trough_return = ret(bd, bn, all_ev(k)%peak, all_ev(k)%trough)
   all_ev(k)%benchmark_recovery_return = ret(bd, bn, all_ev(k)%peak, all_ev(k)%recovery)
   all_ev(k)%strategy_trough_return = ret(strategy_dates, strategy_nav, all_ev(k)%peak, &
      all_ev(k)%trough)
   all_ev(k)%strategy_recovery_return = ret(strategy_dates, strategy_nav, all_ev(k)%peak, &
      all_ev(k)%recovery)
end do
allocate (keep(n))
do k = 1, n
   loss = -all_ev(k)%benchmark_trough_return
   keep(k) = loss > md .and. .not. (abs(loss - md) <= 8.0_dp*epsilon(1.0_dp)*abs(md))
end do
events = pack(all_ev, keep)
! stable sort by (benchmark_trough_return, peak)
allocate (idx(size(events)))
idx = [(i, i=1, size(events))]
do i = 2, size(idx)
   k = idx(i)
   j = i - 1
   do while (j >= 1)
      if (.not. after(events(idx(j)), events(k))) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = k
end do
events = events(idx)
contains
integer function locate(dates, d)
   integer, intent(in) :: dates(:), d
   locate = searchsorted_left(dates, d)
   if (locate > size(dates)) then
      locate = 0
   else if (dates(locate) /= d) then
      locate = 0
   end if
end function locate
real(dp) function ret(dates, nav, d0, d1)
   integer, intent(in) :: dates(:), d0, d1
   real(dp), intent(in) :: nav(:)
   integer :: i0, i1
   ret = nan()
   if (d1 == -huge(1)) return
   i0 = locate(dates, d0)
   i1 = locate(dates, d1)
   if (i0 == 0 .or. i1 == 0) return
   ret = (nav(i1) - nav(i0))/nav(i0)
end function ret
logical function after(e1, e2)
   type(dd_event_t), intent(in) :: e1, e2
   after = e1%benchmark_trough_return > e2%benchmark_trough_return .or. &
      (e1%benchmark_trough_return == e2%benchmark_trough_return .and. e1%peak > e2%peak)
end function after
end function compute_benchmark_drawdown_events

end module qis_turnover
