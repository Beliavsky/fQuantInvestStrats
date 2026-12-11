! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/attribution/group_exposures.py (static accounting partitions) and the
! categorical grouping of qis/utils/df_groups.py (agg_df_by_groups_ax1) that it falls back on.
!
! Labels are character strings per asset ('' = missing). A look-through matrix is given aligned to
! the assets, lookthrough_matrix(n_assets, n_lt_groups) with group names lookthrough_groups; a row
! that is entirely NaN means "no override" (the asset is not a row of the Python DataFrame) and
! the asset falls back on its label. A partition is an asset-by-group matrix of fractions.
module qis_group_exposures
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
implicit none
private
public :: group_len, resolve_group_partition, aggregate_grouped_data, &
   compute_lookthrough_exposures, unique_labels, sorted_labels, group_partition_sum

integer, parameter :: group_len = 64

contains

function unique_labels(labels) result(u)
! pd.unique: distinct non-empty labels in first-seen order
character(len=*), intent(in) :: labels(:)
character(len=group_len), allocatable :: u(:)
integer :: i
allocate (u(0))
do i = 1, size(labels)
   if (len_trim(labels(i)) == 0) cycle
   if (.not. any(u == labels(i))) u = [character(len=group_len) :: u, labels(i)]
end do
end function unique_labels

function sorted_labels(labels) result(u)
! np.unique: distinct non-empty labels in sorted order; the categorical df_groups path
! (get_group_dict) orders groups this way when no group_order is given
character(len=*), intent(in) :: labels(:)
character(len=group_len), allocatable :: u(:)
character(len=group_len) :: tmp
integer :: i, j
u = unique_labels(labels)
do i = 2, size(u)
   j = i
   do while (j > 1)
      if (llt(u(j - 1), u(j)) .or. u(j - 1) == u(j)) exit
      tmp = u(j); u(j) = u(j - 1); u(j - 1) = tmp
      j = j - 1
   end do
end do
end function sorted_labels

subroutine resolve_group_partition(group_data, partition, group_names, lookthrough_matrix, &
   lookthrough_groups, group_order)
! resolve_group_partition: labels and explicit fractional overrides into one partition.
! Groups are the look-through columns first, then the labels of the other assets in first-seen
! order; group_order moves preferred groups to the front.
character(len=*), intent(in), optional :: group_data(:)
real(dp), allocatable, intent(out) :: partition(:, :)
character(len=group_len), allocatable, intent(out) :: group_names(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
character(len=*), intent(in), optional :: group_order(:)
logical, allocatable :: is_override(:)
character(len=group_len), allocatable :: groups(:), labels(:), preferred(:)
integer :: n, i, j, g, nlt
n = -1
if (present(group_data)) n = size(group_data)
if (present(lookthrough_matrix)) then
   if (n >= 0 .and. size(lookthrough_matrix, 1) /= n) &
      call qis_error('lookthrough_matrix rows must be aligned with group_data')
   n = size(lookthrough_matrix, 1)
   if (.not. present(lookthrough_groups)) call qis_error('lookthrough_groups required')
   if (size(lookthrough_groups) /= size(lookthrough_matrix, 2)) &
      call qis_error('lookthrough_groups must name the lookthrough_matrix columns')
   nlt = size(lookthrough_matrix, 2)
   if (nlt == 0) call qis_error('Look-through requires named exposure groups')
   do j = 1, nlt
      if (len_trim(lookthrough_groups(j)) == 0 .or. count(lookthrough_groups == lookthrough_groups(j)) > 1) &
         call qis_error('Look-through instrument identifiers and group names must be unique')
   end do
else
   nlt = 0
end if
if (n < 0) call qis_error('resolve_group_partition: group_data or lookthrough_matrix required')
allocate (is_override(n), labels(n))
is_override = .false.
labels = ''
if (present(group_data)) labels = group_data
if (nlt > 0) then
   do i = 1, n
      if (all(is_nan(lookthrough_matrix(i, :)))) cycle
      is_override(i) = .true.
      if (.not. all(is_finite(lookthrough_matrix(i, :))) .or. any(lookthrough_matrix(i, :) < 0.0_dp)) &
         call qis_error('Look-through fractions must be finite and nonnegative')
      if (abs(sum(lookthrough_matrix(i, :)) - 1.0_dp) > 1.0e-10_dp) &
         call qis_error('Look-through rows must sum to one')
   end do
end if
do i = 1, n
   if (.not. is_override(i) .and. len_trim(labels(i)) == 0) &
      call qis_error('Missing group labels or look-through mappings')
end do
allocate (groups(0))
if (nlt > 0) groups = [character(len=group_len) :: lookthrough_groups]
do i = 1, n
   if (is_override(i)) cycle
   if (.not. any(groups == labels(i))) groups = [character(len=group_len) :: groups, labels(i)]
end do
if (present(group_order)) then
   allocate (preferred(0))
   do j = 1, size(group_order)
      if (any(groups == group_order(j)) .and. .not. any(preferred == group_order(j))) &
         preferred = [character(len=group_len) :: preferred, group_order(j)]
   end do
   do j = 1, size(groups)
      if (.not. any(preferred == groups(j))) preferred = [character(len=group_len) :: preferred, groups(j)]
   end do
   groups = preferred
end if
group_names = groups
allocate (partition(n, size(groups)))
partition = 0.0_dp
do i = 1, n
   if (is_override(i)) then
      do j = 1, nlt
         g = findloc(groups, lookthrough_groups(j), dim=1)
         partition(i, g) = lookthrough_matrix(i, j)
      end do
   else
      g = findloc(groups, labels(i), dim=1)
      partition(i, g) = 1.0_dp
   end if
end do
end subroutine resolve_group_partition

function aggregate_grouped_data(df, partition, add_total) result(res)
! aggregate_grouped_data: df.fillna(0) @ partition, with an optional leading total column equal
! to the row nansum (as both the categorical nansum path and the look-through path compute).
! Column order is that of the partition: Python's categorical path (dfg.agg_df_by_groups_ax1)
! without group_order sorts the labels, i.e. group_order=sorted_labels(group_data)
real(dp), intent(in) :: df(:, :), partition(:, :)
logical, intent(in), optional :: add_total
real(dp), allocatable :: res(:, :)
real(dp) :: filled(size(df, 1), size(df, 2))
integer :: off, g, i
logical :: tot
tot = .false.
if (present(add_total)) tot = add_total
off = merge(1, 0, tot)
allocate (res(size(df, 1), size(partition, 2) + off))
filled = merge(0.0_dp, df, is_nan(df))
do g = 1, size(partition, 2)
   res(:, g + off) = matmul(filled, partition(:, g))
end do
if (tot) then
   do i = 1, size(df, 1)
      res(i, 1) = sum(filled(i, :))
   end do
end if
end function aggregate_grouped_data

function group_partition_sum(x, partition, skipna) result(res)
! per-group sum of x weighted by partition fractions over the group members (fraction /= 0);
! skipna=.false. propagates NaN (pandas sum(skipna=False)), .true. is a nansum with min_count=1
real(dp), intent(in) :: x(:), partition(:, :)
logical, intent(in) :: skipna
real(dp) :: res(size(partition, 2))
integer :: g, i, cnt
do g = 1, size(partition, 2)
   res(g) = 0.0_dp
   cnt = 0
   do i = 1, size(x)
      if (partition(i, g) == 0.0_dp) cycle
      if (is_nan(x(i))) then
         if (.not. skipna) then
            res(g) = nan()
            exit
         end if
      else
         res(g) = res(g) + x(i)*partition(i, g)
         cnt = cnt + 1
      end if
   end do
   if (skipna .and. cnt == 0 .and. count(partition(:, g) /= 0.0_dp) > 0) res(g) = nan()
end do
end function group_partition_sum

function compute_lookthrough_exposures(weights, partition) result(res)
! compute_lookthrough_exposures: date-by-sleeve exposures weights.fillna(0) @ partition
! (the partition from resolve_group_partition)
real(dp), intent(in) :: weights(:, :), partition(:, :)
real(dp), allocatable :: res(:, :)
real(dp) :: filled(size(weights, 1), size(weights, 2))
filled = merge(0.0_dp, weights, is_nan(weights))
if (.not. all(is_finite(filled))) call qis_error('Look-through inputs must be finite')
res = matmul(filled, partition)
end function compute_lookthrough_exposures

end module qis_group_exposures
