! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Basic kinds, NaN handling and small helpers shared by all modules.
module qis_kinds
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan, &
   ieee_is_finite, ieee_positive_inf, ieee_negative_inf
implicit none
private
public :: dp, nan, is_nan, is_finite, pos_inf, neg_inf, qis_error, qis_warn, &
   to_upper, str, pi, sqrt2, verbose_warnings

integer, parameter :: dp = kind(1.0d0)
real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
real(dp), parameter :: sqrt2 = 1.41421356237309504880168872420969808_dp
logical, save :: verbose_warnings = .false. ! set .true. to print warnings like the Python code

interface str
   module procedure str_int, str_real
end interface str

contains

elemental function nan() result(x)
! quiet NaN, used as the missing-value marker (as numpy.nan in the Python code)
real(dp) :: x
x = ieee_value(1.0_dp, ieee_quiet_nan)
end function nan

elemental function pos_inf() result(x)
real(dp) :: x
x = ieee_value(1.0_dp, ieee_positive_inf)
end function pos_inf

elemental function neg_inf() result(x)
real(dp) :: x
x = ieee_value(1.0_dp, ieee_negative_inf)
end function neg_inf

elemental logical function is_nan(x)
real(dp), intent(in) :: x
is_nan = ieee_is_nan(x)
end function is_nan

elemental logical function is_finite(x)
real(dp), intent(in) :: x
is_finite = ieee_is_finite(x)
end function is_finite

subroutine qis_error(msg)
! fatal error, the analogue of raising ValueError in Python
character(len=*), intent(in) :: msg
write (*, "('qis error: ', a)") trim(msg)
error stop 1
end subroutine qis_error

subroutine qis_warn(msg)
! non-fatal warning, the analogue of warnings.warn
character(len=*), intent(in) :: msg
if (verbose_warnings) write (*, "('qis warning: ', a)") trim(msg)
end subroutine qis_warn

pure function to_upper(s) result(u)
character(len=*), intent(in) :: s
character(len=len(s)) :: u
integer :: i, ic
u = s
do i = 1, len(s)
   ic = iachar(s(i:i))
   if (ic >= iachar('a') .and. ic <= iachar('z')) u(i:i) = achar(ic - 32)
end do
end function to_upper

function str_int(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=32) :: buf
write (buf, "(i0)") i
s = trim(buf)
end function str_int

function str_real(x) result(s)
real(dp), intent(in) :: x
character(len=:), allocatable :: s
character(len=32) :: buf
write (buf, "(es23.15e3)") x
s = trim(adjustl(buf))
end function str_real

end module qis_kinds
