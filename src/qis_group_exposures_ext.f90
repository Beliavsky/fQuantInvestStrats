! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the remaining functions of qis/portfolio/attribution/group_exposures.py:
! split_grouped_data (with the categorical fallback qis/utils/df_groups.py split_df_by_groups)
! and resolve_reporting_inputs, plus the alignment of a name-indexed look-through matrix
! (_align_partition) onto an asset list.
!
! Look-through matrices are given by instrument name: lookthrough_assets(k) names row k of
! lookthrough_matrix(k, g), with column names lookthrough_groups(g). Rows may be a superset of
! the assets of a calculation, as in Python. Labels are character strings ('' = missing).
module qis_group_exposures_ext
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_group_exposures, only: group_len, resolve_group_partition
use qis_ewm_covar_risk, only: get_group_dict, group_name_len
implicit none
private
public :: split_group_t, split_grouped_data, align_lookthrough_matrix, resolve_reporting_inputs

type :: split_group_t
   ! one entry of the dict returned by split_grouped_data: the group name, the instrument
   ! columns of df it holds, their fractions and the sub-panel df(:, cols) * fractions
   character(len=group_len) :: name = ''
   integer, allocatable :: cols(:)
   real(dp), allocatable :: fractions(:)
   real(dp), allocatable :: x(:, :)
end type split_group_t

contains

function align_lookthrough_matrix(lookthrough_assets, lookthrough_matrix, lookthrough_groups, &
   assets) result(aligned)
! _align_partition: validate every supplied row (unique names and groups, finite, nonnegative,
! row sums one within 1e-10) and align the rows onto assets; an asset without a row gets an
! all-NaN row (no override, as qis_group_exposures.resolve_group_partition expects)
character(len=*), intent(in) :: lookthrough_assets(:), lookthrough_groups(:), assets(:)
real(dp), intent(in) :: lookthrough_matrix(:, :)
real(dp), allocatable :: aligned(:, :)
integer :: i, k
if (size(lookthrough_matrix, 1) /= size(lookthrough_assets) .or. &
   size(lookthrough_matrix, 2) /= size(lookthrough_groups)) &
   call qis_error('lookthrough_matrix must be named by lookthrough_assets and lookthrough_groups')
do i = 1, size(lookthrough_assets)
   if (len_trim(lookthrough_assets(i)) == 0 .or. count(lookthrough_assets == lookthrough_assets(i)) > 1) &
      call qis_error('Look-through instrument identifiers and group names must be unique')
end do
if (size(lookthrough_groups) == 0) call qis_error('Look-through requires named exposure groups')
do k = 1, size(lookthrough_groups)
   if (len_trim(lookthrough_groups(k)) == 0 .or. count(lookthrough_groups == lookthrough_groups(k)) > 1) &
      call qis_error('Look-through instrument identifiers and group names must be unique')
end do
do i = 1, size(assets)
   if (count(assets == assets(i)) > 1) &
      call qis_error('Look-through instrument identifiers must be unique and nonmissing')
end do
if (.not. all(is_finite(lookthrough_matrix)) .or. any(lookthrough_matrix < 0.0_dp)) &
   call qis_error('Look-through fractions must be finite and nonnegative')
do i = 1, size(lookthrough_assets)
   if (abs(sum(lookthrough_matrix(i, :)) - 1.0_dp) > 1.0e-10_dp) &
      call qis_error('Look-through rows must sum to one; invalid instrument: '//trim(lookthrough_assets(i)))
end do
allocate (aligned(size(assets), size(lookthrough_groups)))
aligned = nan()
do i = 1, size(assets)
   k = findloc(lookthrough_assets, assets(i), dim=1)
   if (k > 0) aligned(i, :) = lookthrough_matrix(k, :)
end do
end function align_lookthrough_matrix

subroutine split_grouped_data(df, groups, group_data, group_order, total_column, &
   lookthrough_matrix, lookthrough_groups)
! split_grouped_data: each group's instrument contributions. With lookthrough_matrix (aligned
! to the columns of df, NaN rows = no override) the partition of resolve_group_partition splits
! the supplied rows by their fractions, every partition group is returned (possibly empty) and
! the total_column (if given and non-empty) comes first with all of df. Without it the
! categorical split_df_by_groups: groups of get_group_dict (total first, group_order, then the
! sorted labels), empty groups omitted.
real(dp), intent(in) :: df(:, :)
type(split_group_t), allocatable, intent(out) :: groups(:)
character(len=*), intent(in), optional :: group_data(:), group_order(:), total_column
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
real(dp), allocatable :: partition(:, :)
character(len=group_len), allocatable :: names(:), go(:)
character(len=group_name_len), allocatable :: gnames(:)
logical, allocatable :: members(:, :)
integer, allocatable :: all_cols(:)
logical :: tot
integer :: g, off, j, k, n
n = size(df, 2)
all_cols = [(j, j=1, n)]
tot = .false.
if (present(total_column)) tot = len_trim(total_column) > 0
if (present(lookthrough_matrix)) then
   if (size(lookthrough_matrix, 1) /= n) &
      call qis_error('split_grouped_data: lookthrough_matrix rows must be aligned with df columns')
   if (present(group_order)) go = group_order  ! resolve_group_partition needs group_len labels
   call resolve_group_partition(group_data, partition, names, lookthrough_matrix, &
      lookthrough_groups, go)
   if (tot) then
      if (any(names == total_column)) call qis_error('Total label cannot also be a reporting group')
   end if
   off = merge(1, 0, tot)
   allocate (groups(size(names) + off))
   if (tot) then
      groups(1)%name = total_column
      groups(1)%cols = all_cols
      groups(1)%fractions = [(1.0_dp, j=1, n)]
      groups(1)%x = df
   end if
   do g = 1, size(names)
      groups(g + off)%name = names(g)
      groups(g + off)%cols = pack(all_cols, partition(:, g) /= 0.0_dp)
      groups(g + off)%fractions = partition(groups(g + off)%cols, g)
      allocate (groups(g + off)%x(size(df, 1), size(groups(g + off)%cols)))
      do k = 1, size(groups(g + off)%cols)
         groups(g + off)%x(:, k) = df(:, groups(g + off)%cols(k))*groups(g + off)%fractions(k)
      end do
   end do
else
   if (.not. present(group_data)) call qis_error('split_grouped_data: group_data required')
   call get_group_dict(group_data, members, gnames, group_order, total_column)
   allocate (groups(0))
   do g = 1, size(gnames)
      if (.not. any(members(:, g))) cycle
      groups = [groups, split_group_t(name=gnames(g), cols=pack(all_cols, members(:, g)), &
         fractions=[(1.0_dp, j=1, count(members(:, g)))], x=df(:, pack(all_cols, members(:, g))))]
   end do
end if
end subroutine split_grouped_data

subroutine resolve_reporting_inputs(portfolio_assets, portfolio_labels, portfolio_sizes, assets, &
   labels, partition, group_names, group_data_assets, group_data, lookthrough_assets, &
   lookthrough_matrix, lookthrough_groups)
! resolve_reporting_inputs: one shared partition for portfolios with different instrument
! universes. Portfolio p holds portfolio_sizes(p) consecutive entries of portfolio_assets with
! their group labels portfolio_labels. assets is the union of the instruments (first-seen
! order). With group_data (labels by group_data_assets) the labels are that series; otherwise
! the portfolio labels combined (first portfolio first), rejecting conflicting labels of an
! instrument without a look-through row. labels are aligned to assets ('' = none). Without
! lookthrough_matrix (Python returns group_data, None) the partition is not allocated;
! otherwise partition / group_names are resolve_group_partition(labels, assets, lookthrough).
character(len=*), intent(in) :: portfolio_assets(:), portfolio_labels(:)
integer, intent(in) :: portfolio_sizes(:)
character(len=group_len), allocatable, intent(out) :: assets(:), labels(:)
real(dp), allocatable, intent(out) :: partition(:, :)
character(len=group_len), allocatable, intent(out) :: group_names(:)
character(len=*), intent(in), optional :: group_data_assets(:), group_data(:)
character(len=*), intent(in), optional :: lookthrough_assets(:), lookthrough_groups(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=group_len), allocatable :: seen(:), seen_labels(:)
real(dp), allocatable :: aligned(:, :)
integer :: p, i, k, start
logical :: in_lt
if (size(portfolio_assets) /= size(portfolio_labels) .or. sum(portfolio_sizes) /= size(portfolio_assets)) &
   call qis_error('resolve_reporting_inputs: portfolio_sizes must partition portfolio_assets')
if (present(group_data) .neqv. present(group_data_assets)) &
   call qis_error('resolve_reporting_inputs: group_data needs group_data_assets')
allocate (assets(0), seen(0), seen_labels(0))
start = 0
do p = 1, size(portfolio_sizes)
   do i = start + 1, start + portfolio_sizes(p)
      if (.not. any(assets == portfolio_assets(i))) assets = [character(len=group_len) :: assets, portfolio_assets(i)]
      if (present(group_data) .or. .not. present(lookthrough_matrix)) cycle
      k = findloc(seen, portfolio_assets(i), dim=1)
      if (k > 0) then
         ! labels.loc[shared].ne(current.loc[shared]): a missing label never equals
         if (seen_labels(k) /= portfolio_labels(i) .or. len_trim(seen_labels(k)) == 0) then
            in_lt = any(lookthrough_assets == portfolio_assets(i))
            if (.not. in_lt) call qis_error('Conflicting portfolio group labels; supply group_data for ' &
               //trim(portfolio_assets(i)))
         end if
      else
         seen = [character(len=group_len) :: seen, portfolio_assets(i)]
         seen_labels = [character(len=group_len) :: seen_labels, portfolio_labels(i)]
      end if
   end do
   start = start + portfolio_sizes(p)
end do
allocate (labels(size(assets)))
labels = ''
if (present(group_data)) then
   if (size(group_data) /= size(group_data_assets)) &
      call qis_error('resolve_reporting_inputs: group_data must be named by group_data_assets')
   do i = 1, size(assets)
      k = findloc(group_data_assets, assets(i), dim=1)
      if (k > 0) labels(i) = group_data(k)
   end do
else if (present(lookthrough_matrix)) then
   do i = 1, size(assets)
      k = findloc(seen, assets(i), dim=1)
      if (k > 0) labels(i) = seen_labels(k)
   end do
end if
if (.not. present(lookthrough_matrix)) return
if (.not. present(lookthrough_assets) .or. .not. present(lookthrough_groups)) &
   call qis_error('resolve_reporting_inputs: lookthrough_assets and lookthrough_groups required')
aligned = align_lookthrough_matrix(lookthrough_assets, lookthrough_matrix, lookthrough_groups, assets)
call resolve_group_partition(labels, partition, group_names, aligned, lookthrough_groups)
end subroutine resolve_reporting_inputs

end module qis_group_exposures_ext
