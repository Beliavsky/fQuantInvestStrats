! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the numeric part of qis/utils/df_cut.py: x_bins_cut (bucketing a variable into
! bins with optionally infinite outer bins) and add_quantile_classification (bins from the
! sample quantiles of qis.utils.quantile_buckets).
!
! The pandas Categorical is represented by its 0-based codes (-1 = no bin, as pandas) and,
! optionally, the label strings. Python's xvar_format '{:.2f}' is the number of decimals
! xvar_decimals (default 2). add_classification's frame copy / row sort / string hue column is
! plumbing: the codes are returned in the input order. Labels are produced exactly as in Python
! on the infinite-bounds path; on the pass-through path (both bounds finite) Python returns the
! bare pd.cut result without labels, and labels is returned empty.
! Note the Python behaviour kept here: on the infinite-bounds path the codes always use
! pandas' default right-closed bins (right / include_lowest only change the labels), except the
! default both-infinite right=True path, which is the one quantile rule of qis.
module qis_df_cut
use qis_kinds, only: dp, nan, is_nan, is_finite, pos_inf, neg_inf, qis_error, str
use qis_quantile_buckets, only: assign_bucket_codes, compute_quantile_edges, &
   compute_sample_quantiles
implicit none
private
public :: LABEL_LEN, x_bins_cut, add_quantile_classification, pd_cut_codes, format_fixed

integer, parameter :: LABEL_LEN = 64

contains

function format_fixed(x, decimals) result(s)
! Python '{:.<decimals>f}'.format(x)
real(dp), intent(in) :: x
integer, intent(in) :: decimals
character(len=:), allocatable :: s
character(len=64) :: buf
character(len=16) :: fmt
if (is_nan(x)) then
   s = 'nan'
else if (.not. is_finite(x)) then
   if (x > 0.0_dp) then
      s = 'inf'
   else
      s = '-inf'
   end if
else
   write (fmt, "('(f0.',i0,')')") decimals
   write (buf, fmt) x
   s = trim(adjustl(buf))
   if (s(1:1) == '.') then
      s = '0'//s
   else if (len(s) >= 2) then
      if (s(1:2) == '-.') s = '-0'//s(2:)
   end if
   if (s(len(s):len(s)) == '.') s = s(1:len(s) - 1)   ! decimals = 0
end if
end function format_fixed

pure function pd_cut_codes(a, bins, right, include_lowest) result(codes)
! pd.cut(a, bins, right, include_lowest).codes: ids = searchsorted(bins, a, side='left' if
! right else 'right'); include_lowest maps a == bins(1) into the first bin; NaN and values
! outside the bins give -1
real(dp), intent(in) :: a(:), bins(:)
logical, intent(in) :: right, include_lowest
integer :: codes(size(a))
integer :: i, ids, nb
nb = size(bins)
do i = 1, size(a)
   if (is_nan(a(i))) then
      codes(i) = -1
      cycle
   end if
   if (right) then
      ids = count(bins < a(i))
   else
      ids = count(bins <= a(i))
   end if
   if (include_lowest .and. a(i) == bins(1)) ids = 1
   if (ids == 0 .or. ids == nb) then
      codes(i) = -1
   else
      codes(i) = ids - 1
   end if
end do
end function pd_cut_codes

subroutine x_bins_cut(a, bins, codes, labels, lower_infinite, upper_infinite, xvar_decimals, &
   is_value_labels, value_label, bucket_prefix, right, include_lowest)
! x_bins_cut: bin codes of a for the edges bins with the outer bins extended to -inf / +inf
! (defaults lower_infinite = upper_infinite = .true., right = .true., include_lowest =
! .false.), and the labels '<e1', '=(e1, e2]', ..., '>en' (or '<value_label>-<i>' with
! is_value_labels = .false.; bucket_prefix prepended; 'bin_<i>' when labels repeat)
real(dp), intent(in) :: a(:), bins(:)
integer, allocatable, intent(out) :: codes(:)
character(len=LABEL_LEN), allocatable, intent(out), optional :: labels(:)
logical, intent(in), optional :: lower_infinite, upper_infinite, is_value_labels, right, &
   include_lowest
integer, intent(in), optional :: xvar_decimals
character(len=*), intent(in), optional :: value_label, bucket_prefix
logical :: li, ui, ivl, rt, il, dup
integer :: dec, num_labels, i, k
real(dp), allocatable :: bf(:)
character(len=LABEL_LEN), allocatable :: lab(:)
character(len=:), allocatable :: symbol_lower, left_bracket, right_bracket, symbol_upper, vl, s
li = .true.; ui = .true.; ivl = .true.; rt = .true.; il = .false.; dec = 2
if (present(lower_infinite)) li = lower_infinite
if (present(upper_infinite)) ui = upper_infinite
if (present(is_value_labels)) ivl = is_value_labels
if (present(right)) rt = right
if (present(include_lowest)) il = include_lowest
if (present(xvar_decimals)) dec = xvar_decimals
vl = 'regime'
if (present(value_label)) vl = value_label
if (.not. li .and. .not. ui) then   ! quick pass-through to pd.cut
   codes = pd_cut_codes(a, bins, rt, il)
   if (present(labels)) allocate (labels(0))
   return
end if
bf = bins
num_labels = size(bins) - 1
if (ui) then
   bf = [bf, pos_inf()]
   num_labels = num_labels + 1
end if
if (li) then
   bf = [neg_inf(), bf]
   num_labels = num_labels + 1
end if
if (il .and. rt) then
   symbol_lower = '<='
else
   symbol_lower = '<'
end if
if (rt) then
   left_bracket = '=('; right_bracket = ']'; symbol_upper = '>'
else
   left_bracket = '['; right_bracket = ')'; symbol_upper = '>='
end if
allocate (lab(num_labels))
do i = 0, num_labels - 1
   if (i == 0 .and. ivl) then
      if (li) then
         s = symbol_lower//format_fixed(bf(2), dec)
      else if (il) then
         s = make_label(i, '[', right_bracket)
      else
         s = make_label(i, left_bracket, right_bracket)
      end if
   else if (ui .and. i == num_labels - 1 .and. ivl) then
      s = symbol_upper//format_fixed(bf(i + 1), dec)
   else
      s = make_label(i, left_bracket, right_bracket)
   end if
   if (present(bucket_prefix)) s = bucket_prefix//s
   lab(i + 1) = s
end do
dup = .false.
do i = 2, num_labels
   do k = 1, i - 1
      if (lab(i) == lab(k)) dup = .true.
   end do
end do
if (dup) then
   do i = 1, num_labels
      write (lab(i), "('bin_',i0)") i
   end do
end if
if (li .and. ui .and. rt) then
   codes = assign_bucket_codes(a, bins)    ! the one quantile rule of qis
else
   codes = pd_cut_codes(a, bf, .true., .false.)
end if
if (present(labels)) labels = lab

contains

function make_label(i, lb, rb) result(label)
integer, intent(in) :: i
character(len=*), intent(in) :: lb, rb
character(len=:), allocatable :: label
if (ivl) then
   label = lb//format_fixed(bf(i + 1), dec)//', '//format_fixed(bf(i + 2), dec)//rb
else
   label = vl//'-'//str(i + 1)
end if
end function make_label

end subroutine x_bins_cut

subroutine add_quantile_classification(x, codes, labels, num_buckets, num_buckets_probs, bins, &
   xvar_decimals, is_value_labels, bucket_prefix, lower_infinite, upper_infinite, right, &
   include_lowest)
! add_quantile_classification: bucket codes (input order) of x by x_bins_cut, with the edges
! the q-1 interior sample quantiles of num_buckets equal buckets, or the sample quantiles at
! the interior probabilities num_buckets_probs, or the fixed bins (default
! [-3, -1.5, 0, 1.5, 3])
real(dp), intent(in) :: x(:)
integer, allocatable, intent(out) :: codes(:)
character(len=LABEL_LEN), allocatable, intent(out), optional :: labels(:)
integer, intent(in), optional :: num_buckets, xvar_decimals
real(dp), intent(in), optional :: num_buckets_probs(:), bins(:)
logical, intent(in), optional :: is_value_labels, lower_infinite, upper_infinite, right, &
   include_lowest
character(len=*), intent(in), optional :: bucket_prefix
real(dp), allocatable :: b(:)
if (present(num_buckets)) then
   b = compute_quantile_edges(x, num_buckets)
else if (present(num_buckets_probs)) then
   b = compute_sample_quantiles(x, num_buckets_probs)
else if (present(bins)) then
   b = bins
else
   b = [-3.0_dp, -1.5_dp, 0.0_dp, 1.5_dp, 3.0_dp]
end if
call x_bins_cut(x, b, codes, labels, lower_infinite=lower_infinite, &
   upper_infinite=upper_infinite, xvar_decimals=xvar_decimals, is_value_labels=is_value_labels, &
   bucket_prefix=bucket_prefix, right=right, include_lowest=include_lowest)
end subroutine add_quantile_classification

end module qis_df_cut
