! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/tail_risk.py: historical CVaR (expected shortfall) of equally
! weighted observations, integrating exactly the worst 1 - confidence_level probability mass.
module qis_tail_risk
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_np_ops, only: sort
implicit none
private
public :: compute_cvar

interface compute_cvar
   module procedure compute_cvar_1d, compute_cvar_2d
end interface compute_cvar

contains

real(dp) function compute_cvar_1d(returns, confidence_level) result(cvar)
! compute_cvar for a Series: loss-positive empirical expected shortfall, NaN values omitted
real(dp), intent(in) :: returns(:)
real(dp), intent(in), optional :: confidence_level
real(dp), allocatable :: v(:), w(:)
real(dp) :: cl, tail_mass
integer :: n, i
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
if (.not. is_finite(cl) .or. .not. (cl > 0.0_dp .and. cl < 1.0_dp)) &
   call qis_error('confidence_level must be finite and strictly between zero and one')
if (any(.not. is_finite(returns) .and. .not. is_nan(returns))) &
   call qis_error('returns must not contain infinite observations')
v = sort(pack(returns, .not. is_nan(returns)))
n = size(v)
if (n == 0) then
   cvar = nan()
   return
end if
tail_mass = n*(1.0_dp - cl)
w = [(min(max(tail_mass - (i - 1), 0.0_dp), 1.0_dp), i=1, n)]
cvar = -sum(v*w)/tail_mass
end function compute_cvar_1d

function compute_cvar_2d(returns, confidence_level) result(cvar)
! compute_cvar for a DataFrame: one value per column
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: confidence_level
real(dp) :: cvar(size(returns, 2))
integer :: j
do j = 1, size(returns, 2)
   cvar(j) = compute_cvar_1d(returns(:, j), confidence_level)
end do
end function compute_cvar_2d

end module qis_tail_risk
