! helpers for the test programs: tolerance checks with a running failure count
module test_utils
use qis_kinds, only: dp, is_nan
implicit none
private
public :: check_close, check_true, nfail, ncheck, report, check_close_arr

integer, save :: nfail = 0, ncheck = 0

contains

subroutine check_close(name, got, expected, tol)
character(len=*), intent(in) :: name
real(dp), intent(in) :: got, expected
real(dp), intent(in), optional :: tol
real(dp) :: t
t = 1.0e-9_dp
if (present(tol)) t = tol
ncheck = ncheck + 1
if (is_nan(got) .and. is_nan(expected)) return
if (is_nan(got) .neqv. is_nan(expected)) then
   nfail = nfail + 1
   write (*, "('FAIL ',a,': got ',es22.14,' expected ',es22.14)") name, got, expected
   return
end if
if (abs(got - expected) > t*max(1.0_dp, abs(expected))) then
   nfail = nfail + 1
   write (*, "('FAIL ',a,': got ',es22.14,' expected ',es22.14)") name, got, expected
end if
end subroutine check_close

subroutine check_close_arr(name, got, expected, tol)
character(len=*), intent(in) :: name
real(dp), intent(in) :: got(:), expected(:)
real(dp), intent(in), optional :: tol
integer :: i, nbad
real(dp) :: t
t = 1.0e-9_dp
if (present(tol)) t = tol
ncheck = ncheck + 1
if (size(got) /= size(expected)) then
   nfail = nfail + 1
   write (*, "('FAIL ',a,': size ',i0,' expected ',i0)") name, size(got), size(expected)
   return
end if
nbad = 0
do i = 1, size(got)
   if (is_nan(got(i)) .and. is_nan(expected(i))) cycle
   if ((is_nan(got(i)) .neqv. is_nan(expected(i))) .or. &
       abs(got(i) - expected(i)) > t*max(1.0_dp, abs(expected(i)))) then
      nbad = nbad + 1
      if (nbad <= 3) write (*, "('FAIL ',a,'(',i0,'): got ',es22.14,' expected ',es22.14)") &
         name, i, got(i), expected(i)
   end if
end do
if (nbad > 0) nfail = nfail + 1
end subroutine check_close_arr

subroutine check_true(name, cond)
character(len=*), intent(in) :: name
logical, intent(in) :: cond
ncheck = ncheck + 1
if (.not. cond) then
   nfail = nfail + 1
   write (*, "('FAIL ',a)") name
end if
end subroutine check_true

subroutine report(test_name)
character(len=*), intent(in) :: test_name
if (nfail == 0) then
   write (*, "(a,': all ',i0,' checks passed')") test_name, ncheck
else
   write (*, "(a,': ',i0,' of ',i0,' checks FAILED')") test_name, nfail, ncheck
   error stop 1
end if
end subroutine report

end module test_utils
