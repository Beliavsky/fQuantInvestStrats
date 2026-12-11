! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/smart_diversification/overlay_curve.py: the principal-overlay mixes
! behind a smart-diversification curve, each backtested with backtest_model_portfolio.
! Data mapping: the two NAVs are columns on one (union) date grid, NaN = missing. Skipped: the
! string column names "<overlay> <weight>" (the weights are returned in overlay_weights).
module qis_overlay_curve
use qis_kinds, only: dp, qis_error
use qis_backtester, only: portfolio_data_t, backtest_model_portfolio
implicit none
private
public :: create_overlay_portfolio_curve

contains

subroutine create_overlay_portfolio_curve(dates, principal_nav, overlay_nav, navs, &
   overlay_weights, principal_weight, max_overlay_weight, rebalancing_freq, &
   is_principal_weight_fixed)
! create_overlay_portfolio_curve: navs(t, 11) of the principal mixed with the overlay at eleven
! overlay weights from zero to max_overlay_weight (defaults: principal_weight 1,
! max_overlay_weight 1, rebalancing_freq 'QE', is_principal_weight_fixed .true.)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: principal_nav(:), overlay_nav(:)
real(dp), allocatable, intent(out) :: navs(:, :)
real(dp), allocatable, intent(out) :: overlay_weights(:)
real(dp), intent(in), optional :: principal_weight, max_overlay_weight
character(len=*), intent(in), optional :: rebalancing_freq
logical, intent(in), optional :: is_principal_weight_fixed
type(portfolio_data_t) :: pd
real(dp) :: pw, mw, prices(size(dates), 2), w(2)
character(len=:), allocatable :: freq
logical :: fixed
integer :: i
pw = 1.0_dp
if (present(principal_weight)) pw = principal_weight
mw = 1.0_dp
if (present(max_overlay_weight)) mw = max_overlay_weight
freq = 'QE'
if (present(rebalancing_freq)) freq = rebalancing_freq
fixed = .true.
if (present(is_principal_weight_fixed)) fixed = is_principal_weight_fixed
if (size(principal_nav) /= size(dates) .or. size(overlay_nav) /= size(dates)) &
   call qis_error('NAVs must share the date grid')
prices(:, 1) = principal_nav
prices(:, 2) = overlay_nav
! np.linspace(0, max_overlay_weight, 11)
allocate (overlay_weights(11), navs(size(dates), 11))
do i = 1, 11
   overlay_weights(i) = real(i - 1, dp)*(mw/10.0_dp)
end do
overlay_weights(11) = mw
do i = 1, 11
   if (fixed) then
      w = [pw, overlay_weights(i)]
   else
      w = [1.0_dp - overlay_weights(i), overlay_weights(i)]
   end if
   pd = backtest_model_portfolio(dates, prices, w, rebalancing_freq=freq, &
      is_rebalanced_at_first_date=.true.)
   navs(:, i) = pd%nav
end do
end subroutine create_overlay_portfolio_curve

end module qis_overlay_curve
