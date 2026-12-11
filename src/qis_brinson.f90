! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/attribution/brinson.py: Brinson-Hood-Beebower sector attribution from
! weighted arithmetic return contributions with optional Frongello linking.
!
! Data mapping (pandas -> Fortran): the four input frames are (t, n) panels on one common
! instrument axis (an instrument missing from a frame is a NaN / zero column; NaN is filled
! with zero as in Python). Groups come either from labels per instrument (group_data, the
! categorical agg_df_by_groups_ax1 path: group_order first, then the other labels sorted) or
! from a look-through matrix aligned to the instruments (see qis_group_exposures). Outputs are
! matrices with the group names in %group_names; the total row / column is the last one.
! Skipped: the string column headers of the totals table (column order is BR_COL_*), the
! unsigned-integer exact subtraction (Fortran inputs are real).
module qis_brinson
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_group_exposures, only: group_len, resolve_group_partition, sorted_labels
implicit none
private
public :: brinson_t, compute_brinson_attribution_table, link_effects

! totals columns: strategy weight ave, benchmark weight ave, strategy return total/sum,
! benchmark return total/sum, asset allocation, instrument selection, [interaction], total active
integer, parameter, public :: BR_COL_STRATEGY_WEIGHT = 1, BR_COL_BENCHMARK_WEIGHT = 2, &
   BR_COL_STRATEGY_RETURN = 3, BR_COL_BENCHMARK_RETURN = 4, BR_COL_ALLOCATION = 5, &
   BR_COL_SELECTION = 6

type :: brinson_t
   character(len=group_len), allocatable :: group_names(:)
   real(dp), allocatable :: totals(:, :)         ! (g + 1, 7 | 8), last row is the total
   real(dp), allocatable :: active_total(:, :)   ! (t, 2 | 3): allocation, selection, [interaction]
   real(dp), allocatable :: allocation(:, :)     ! (t, g + 1), last column is the total
   real(dp), allocatable :: selection(:, :)
   real(dp), allocatable :: interaction(:, :)
end type brinson_t

contains

function link_effects(effects, strategy_returns, benchmark_returns) result(adjusted)
! _link_effects: Frongello-adjusted increments using only data through each date
real(dp), intent(in) :: effects(:, :), strategy_returns(:), benchmark_returns(:)
real(dp) :: adjusted(size(effects, 1), size(effects, 2))
real(dp) :: prior(size(effects, 1)), bwealth(size(effects, 1)), cum(size(effects, 1), size(effects, 2))
integer :: t, nt
nt = size(effects, 1)
if (any(strategy_returns <= -1.0_dp) .or. any(benchmark_returns <= -1.0_dp)) &
   call qis_error('Linked attribution requires returns greater than -100%')
prior(1) = 1.0_dp
do t = 2, nt
   prior(t) = prior(t - 1)*(1.0_dp + strategy_returns(t - 1))
end do
bwealth(1) = 1.0_dp + benchmark_returns(1)
do t = 2, nt
   bwealth(t) = bwealth(t - 1)*(1.0_dp + benchmark_returns(t))
end do
do t = 1, nt
   cum(t, :) = effects(t, :)*(prior(t)/bwealth(t))
   if (t > 1) cum(t, :) = cum(t - 1, :) + cum(t, :)
end do
do t = 1, nt
   cum(t, :) = cum(t, :)*bwealth(t)
end do
adjusted(1, :) = cum(1, :)
do t = 2, nt
   adjusted(t, :) = cum(t, :) - cum(t - 1, :)
end do
end function link_effects

function compute_brinson_attribution_table(benchmark_pnl, strategy_pnl, strategy_weights, &
   benchmark_weights, group_data, group_order, is_exclude_interaction_term, is_linked, &
   lookthrough_matrix, lookthrough_groups) result(res)
! compute_brinson_attribution_table: BHB allocation / selection / interaction by group, linked
! (default) or arithmetic; is_exclude_interaction_term (default .true.) folds interaction into
! selection
real(dp), intent(in) :: benchmark_pnl(:, :), strategy_pnl(:, :), strategy_weights(:, :), &
   benchmark_weights(:, :)
character(len=*), intent(in), optional :: group_data(:), group_order(:), lookthrough_groups(:)
logical, intent(in), optional :: is_exclude_interaction_term, is_linked
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
type(brinson_t) :: res
real(dp), allocatable :: partition(:, :), sp(:, :), bp(:, :), sw(:, :), bw(:, :), sr(:, :), br(:, :), &
   active(:, :), alloc(:, :), sel(:, :), inter(:, :), rp(:), rb(:)
character(len=group_len), allocatable :: groups(:), labels(:), order(:)
logical :: excl, linked
integer :: nt, n, ng, j, t, nc, i
real(dp) :: ps, pb
excl = .true.
if (present(is_exclude_interaction_term)) excl = is_exclude_interaction_term
linked = .true.
if (present(is_linked)) linked = is_linked
nt = size(strategy_pnl, 1); n = size(strategy_pnl, 2)
if (nt == 0) call qis_error('Brinson inputs require identical, ordered, unique return dates')
if (any(shape(benchmark_pnl) /= [nt, n]) .or. any(shape(strategy_weights) /= [nt, n]) .or. &
   any(shape(benchmark_weights) /= [nt, n])) &
   call qis_error('Brinson inputs require identical, ordered, unique return dates')
if (n == 0) call qis_error('Brinson requires at least one instrument')
if (present(lookthrough_matrix)) then
   call resolve_group_partition(group_data, partition, groups, lookthrough_matrix, &
      lookthrough_groups, group_order)
   if (present(group_order)) then
      allocate (order(0))
      do j = 1, size(group_order)
         if (any(groups == group_order(j)) .and. .not. any(order == group_order(j))) &
            order = [character(len=group_len) :: order, group_order(j)]
      end do
      do j = 1, size(groups)
         if (.not. any(order == groups(j))) order = [character(len=len(order)) :: order, groups(j)]
      end do
      partition = partition(:, [(findloc(groups, order(j), dim=1), j=1, size(order))])
      groups = order
   end if
else
   if (.not. present(group_data)) call qis_error('Brinson requires group_data or lookthrough_matrix')
   if (size(group_data) /= n) call qis_error('Every attribution instrument requires an asset-class label')
   if (any(len_trim(group_data) == 0)) &
      call qis_error('Every attribution instrument requires an asset-class label')
   labels = sorted_labels(group_data)
   allocate (groups(0))
   if (present(group_order)) then
      do j = 1, size(group_order)
         if (any(labels == group_order(j)) .and. .not. any(groups == group_order(j))) &
            groups = [character(len=group_len) :: groups, group_order(j)]
      end do
   end if
   do j = 1, size(labels)
      if (.not. any(groups == labels(j))) groups = [character(len=len(groups)) :: groups, labels(j)]
   end do
   allocate (partition(n, size(groups)))
   partition = 0.0_dp
   do i = 1, n
      partition(i, findloc(groups, group_data(i), dim=1)) = 1.0_dp
   end do
end if
ng = size(groups)
res%group_names = groups
sp = group(strategy_pnl); bp = group(benchmark_pnl)
sw = group(strategy_weights); bw = group(benchmark_weights)
allocate (sr(nt, ng), br(nt, ng))
sr = 0.0_dp; br = 0.0_dp
where (sw /= 0.0_dp) sr = sp/sw
where (bw /= 0.0_dp) br = bp/bw
where (is_nan(sr)) sr = 0.0_dp
where (is_nan(br)) br = 0.0_dp
active = sp - bp
alloc = (sw - bw)*br
sel = bw*(sr - br)
inter = active - alloc - sel
if (excl) then
   sel = sel + inter
   inter = inter*0.0_dp
end if
if (linked) then
   rp = sum(sp, dim=2); rb = sum(bp, dim=2)
   alloc = link_effects(alloc, rp, rb)
   sel = link_effects(sel, rp, rb)
   inter = link_effects(inter, rp, rb)
   active = alloc + sel + inter
   ps = 1.0_dp; pb = 1.0_dp
   do t = 1, nt
      sp(t, :) = sp(t, :)*ps
      bp(t, :) = bp(t, :)*pb
      ps = ps*(1.0_dp + rp(t))
      pb = pb*(1.0_dp + rb(t))
   end do
end if
nc = merge(7, 8, excl)
allocate (res%totals(ng + 1, nc))
res%totals(1:ng, 1) = sum(sw, dim=1)/real(nt, dp)
res%totals(1:ng, 2) = sum(bw, dim=1)/real(nt, dp)
res%totals(1:ng, 3) = sum(sp, dim=1)
res%totals(1:ng, 4) = sum(bp, dim=1)
res%totals(1:ng, 5) = sum(alloc, dim=1)
res%totals(1:ng, 6) = sum(sel, dim=1)
if (.not. excl) res%totals(1:ng, 7) = sum(inter, dim=1)
res%totals(1:ng, nc) = sum(active, dim=1)
res%totals(ng + 1, :) = sum(res%totals(1:ng, :), dim=1)
allocate (res%allocation(nt, ng + 1), res%selection(nt, ng + 1), res%interaction(nt, ng + 1))
res%allocation(:, 1:ng) = alloc
res%allocation(:, ng + 1) = sum(alloc, dim=2)
res%selection(:, 1:ng) = sel
res%selection(:, ng + 1) = sum(sel, dim=2)
res%interaction(:, 1:ng) = inter
res%interaction(:, ng + 1) = sum(inter, dim=2)
allocate (res%active_total(nt, merge(2, 3, excl)))
res%active_total(:, 1) = res%allocation(:, ng + 1)
res%active_total(:, 2) = res%selection(:, ng + 1)
if (.not. excl) res%active_total(:, 3) = res%interaction(:, ng + 1)

contains

   function group(frame) result(g)
   real(dp), intent(in) :: frame(:, :)
   real(dp), allocatable :: g(:, :)
   real(dp) :: filled(size(frame, 1), size(frame, 2))
   filled = merge(0.0_dp, frame, is_nan(frame))
   if (.not. all(is_finite(filled))) call qis_error('Brinson inputs must be finite')
   g = matmul(filled, partition)
   end function group

end function compute_brinson_attribution_table

end module qis_brinson
