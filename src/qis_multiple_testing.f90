! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/multiple_testing.py: Holm (FWER) and Benjamini-Yekutieli (FDR)
! adjustments of an explicit family of p-values, as statsmodels.stats.multitest.multipletests.
! Bonferroni and Benjamini-Hochberg are added as extensions (statsmodels 'bonferroni' and
! 'fdr_bh'); they are not members of the Python MultipleTestingMethod enum.
module qis_multiple_testing
use qis_kinds, only: dp, is_finite, qis_error
use qis_np_ops, only: argsort
implicit none
private
public :: adjust_pvalues, multiple_testing_holm, multiple_testing_bhy, &
   multiple_testing_bonferroni, multiple_testing_bh

! MultipleTestingMethod
integer, parameter :: multiple_testing_holm = 1        ! 'holm'
integer, parameter :: multiple_testing_bhy = 2         ! 'fdr_by'
integer, parameter :: multiple_testing_bonferroni = 3  ! extension: 'bonferroni'
integer, parameter :: multiple_testing_bh = 4          ! extension: 'fdr_bh'

contains

subroutine adjust_pvalues(pvalues, pvalue_adjusted, reject, method, significance_level, &
   error_control)
! adjust_pvalues: adjusted p-values in the supplied hypothesis order and
! reject = pvalue_adjusted <= significance_level; error_control returns 'FWER' or 'FDR'
real(dp), intent(in) :: pvalues(:)
real(dp), intent(out) :: pvalue_adjusted(:)
logical, intent(out), optional :: reject(:)
integer, intent(in), optional :: method
real(dp), intent(in), optional :: significance_level
character(len=4), intent(out), optional :: error_control
real(dp) :: level, ps(size(pvalues)), adj(size(pvalues)), cm
integer :: meth, n, i, idx(size(pvalues))
meth = multiple_testing_holm
if (present(method)) meth = method
level = 0.05_dp
if (present(significance_level)) level = significance_level
n = size(pvalues)
if (n == 0) call qis_error('pvalues must contain a nonempty hypothesis family')
if (.not. is_finite(level) .or. .not. (level > 0.0_dp .and. level < 1.0_dp)) &
   call qis_error('significance_level must be finite and strictly between zero and one')
if (any(.not. is_finite(pvalues) .or. pvalues < 0.0_dp .or. pvalues > 1.0_dp)) &
   call qis_error('pvalues must be finite and in [0, 1]')
idx = argsort(pvalues)
ps = pvalues(idx)
select case (meth)
case (multiple_testing_holm)
   do i = 1, n
      adj(i) = ps(i)*(n - i + 1)
      if (i > 1) adj(i) = max(adj(i), adj(i - 1))
   end do
case (multiple_testing_bhy, multiple_testing_bh)
   cm = 1.0_dp
   if (meth == multiple_testing_bhy) then
      cm = 0.0_dp
      do i = 1, n
         cm = cm + 1.0_dp/i
      end do
   end if
   do i = 1, n
      adj(i) = ps(i)/((real(i, dp)/n)/cm)
   end do
   do i = n - 1, 1, -1
      adj(i) = min(adj(i), adj(i + 1))
   end do
case (multiple_testing_bonferroni)
   adj = ps*n
case default
   call qis_error('method must be a MultipleTestingMethod member')
end select
adj = min(adj, 1.0_dp)
pvalue_adjusted(idx) = adj
if (present(reject)) reject = pvalue_adjusted <= level
if (present(error_control)) then
   if (meth == multiple_testing_holm .or. meth == multiple_testing_bonferroni) then
      error_control = 'FWER'
   else
      error_control = 'FDR '
   end if
end if
end subroutine adjust_pvalues

end module qis_multiple_testing
