! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/stress/accounting.py: PositionRole, ReportingBasis, AccountAssetClass,
! HistorySource, ReturnBasis and the numerics of PortfolioAccounting (validation, gross asset
! allocation, allocation with borrowing, gross assets, borrowing, denominator, holding
! reconciliation, balance-sheet summary), plus the "equity after stress" exhibit of
! run_portfolio_stress_test.
!
! The ledger is a set of aligned arrays (one row per position, in ledger order): signed
! reference-currency marks, PositionRole codes and, optionally, AccountAssetClass codes and
! integer allocation-currency codes (1..n; order the codes like the sorted currency names to
! reproduce pandas' pivot-table column order).
! Skipped: ResponseProvenance / provenance_frame (string metadata only) and the denominator label.
module qis_stress_accounting
use qis_kinds, only: dp, is_finite, qis_error
implicit none
private
public :: ROLE_ASSET, ROLE_CASH, ROLE_FINANCING, ROLE_SHORT, ROLE_DERIVATIVE, ROLE_OTHER, &
   BASIS_NET_EQUITY, BASIS_GROSS_ASSETS, BASIS_FIXED_NOTIONAL, CLASS_LIQUIDITY, CLASS_BORROWING, &
   CLASS_CREDIT, CLASS_FIXED_INCOME, CLASS_EQUITY, CLASS_ALTERNATIVES, N_ASSET_CLASSES, &
   HISTORY_OBSERVED, HISTORY_SYNTHETIC, HISTORY_PROXY, RETURN_BASIS_TOTAL, RETURN_BASIS_EXCESS, &
   RETURN_BASIS_PRICE, portfolio_accounting_t, portfolio_accounting_new, gross_asset_allocation, &
   allocation_with_borrowing, accounting_gross_assets, accounting_borrowing, &
   accounting_denominator, reconcile_holdings, accounting_summary, equity_after_stress

! PositionRole
integer, parameter :: ROLE_ASSET = 1, ROLE_CASH = 2, ROLE_FINANCING = 3, ROLE_SHORT = 4, &
   ROLE_DERIVATIVE = 5, ROLE_OTHER = 6
! ReportingBasis
integer, parameter :: BASIS_NET_EQUITY = 1, BASIS_GROSS_ASSETS = 2, BASIS_FIXED_NOTIONAL = 3
! AccountAssetClass (CREDIT is an alias of BORROWING); 0 = no allocation mapping
integer, parameter :: CLASS_LIQUIDITY = 1, CLASS_BORROWING = 2, CLASS_CREDIT = 2, &
   CLASS_FIXED_INCOME = 3, CLASS_EQUITY = 4, CLASS_ALTERNATIVES = 5, N_ASSET_CLASSES = 5
! HistorySource and ReturnBasis (ResponseProvenance enums)
integer, parameter :: HISTORY_OBSERVED = 1, HISTORY_SYNTHETIC = 2, HISTORY_PROXY = 3
integer, parameter :: RETURN_BASIS_TOTAL = 1, RETURN_BASIS_EXCESS = 2, RETURN_BASIS_PRICE = 3

type :: portfolio_accounting_t
   ! PortfolioAccounting: reconciled reference-currency account ledger
   real(dp), allocatable :: mtm(:)
   integer, allocatable :: role(:)
   integer, allocatable :: asset_class(:)      ! allocated only with an allocation mapping
   integer, allocatable :: currency(:)         ! allocation-currency codes, 1..n
   logical :: has_allocation = .false.
   real(dp) :: net_equity = 0.0_dp
   integer :: reporting_basis = BASIS_NET_EQUITY
   real(dp) :: fixed_notional = 0.0_dp
   real(dp) :: tolerance = 0.01_dp
end type portfolio_accounting_t

contains

function portfolio_accounting_new(mtm, role, net_equity, reporting_basis, fixed_notional, &
   tolerance, asset_class, currency) result(acc)
! PortfolioAccounting.__post_init__: reject ambiguous roles or unreconciled equity
real(dp), intent(in) :: mtm(:), net_equity
integer, intent(in) :: role(:)
integer, intent(in), optional :: reporting_basis
real(dp), intent(in), optional :: fixed_notional, tolerance
integer, intent(in), optional :: asset_class(:), currency(:)
type(portfolio_accounting_t) :: acc
if (size(mtm) == 0 .or. size(role) /= size(mtm)) &
   call qis_error('accounting requires unique position IDs and mtm/role columns')
if (.not. all(is_finite(mtm)) .or. any(role < ROLE_ASSET .or. role > ROLE_OTHER)) &
   call qis_error('finite marks and explicit PositionRole values required')
acc%reporting_basis = BASIS_NET_EQUITY
if (present(reporting_basis)) acc%reporting_basis = reporting_basis
acc%tolerance = 0.01_dp
if (present(tolerance)) acc%tolerance = tolerance
if (acc%reporting_basis < BASIS_NET_EQUITY .or. acc%reporting_basis > BASIS_FIXED_NOTIONAL .or. &
    .not. is_finite(net_equity) .or. net_equity <= 0.0_dp .or. .not. is_finite(acc%tolerance) .or. &
    acc%tolerance < 0.0_dp) &
   call qis_error('positive equity, ReportingBasis and nonnegative tolerance required')
if (any(role == ROLE_ASSET .and. mtm < 0.0_dp)) &
   call qis_error('ASSET marks must be nonnegative; declare short/other liabilities')
if (any((role == ROLE_FINANCING .or. role == ROLE_SHORT) .and. mtm > 0.0_dp)) &
   call qis_error('FINANCING and SHORT marks must be nonpositive')
if (abs(sum(mtm) - net_equity) > acc%tolerance) &
   call qis_error('signed accounting ledger does not reconcile to net equity')
if (acc%reporting_basis == BASIS_FIXED_NOTIONAL) then
   if (.not. present(fixed_notional)) call qis_error('FIXED_NOTIONAL requires a positive explicit fixed_notional')
   if (.not. is_finite(fixed_notional) .or. fixed_notional <= 0.0_dp) &
      call qis_error('FIXED_NOTIONAL requires a positive explicit fixed_notional')
   acc%fixed_notional = fixed_notional
else if (present(fixed_notional)) then
   call qis_error('fixed_notional applies only to FIXED_NOTIONAL reporting')
end if
if (present(asset_class) .neqv. present(currency)) &
   call qis_error('allocation requires both asset_class and currency columns')
if (present(asset_class)) then
   if (size(asset_class) /= size(mtm) .or. size(currency) /= size(mtm)) &
      call qis_error('allocation requires both asset_class and currency columns')
   if (any(asset_class < CLASS_LIQUIDITY .or. asset_class > CLASS_ALTERNATIVES)) &
      call qis_error('every allocation needs a declared AccountAssetClass')
   acc%asset_class = asset_class
   where (role == ROLE_FINANCING) acc%asset_class = CLASS_BORROWING
   if (any(role /= ROLE_FINANCING .and. acc%asset_class == CLASS_BORROWING)) &
      call qis_error('Borrowing allocation is reserved for FINANCING positions')
   if (any(currency < 1)) call qis_error('every allocation needs a nonempty currency classification')
   acc%currency = currency
   acc%has_allocation = .true.
end if
acc%mtm = mtm
acc%role = role
acc%net_equity = net_equity
end function portfolio_accounting_new

subroutine gross_asset_allocation(acc, allocation, currencies)
! PortfolioAccounting.gross_asset_allocation: positive marks by asset class (rows, in
! AccountAssetClass order) and allocation currency (columns = sorted codes with a positive mark);
! empty without an allocation mapping
type(portfolio_accounting_t), intent(in) :: acc
real(dp), allocatable, intent(out) :: allocation(:, :)
integer, allocatable, intent(out) :: currencies(:)
integer :: i, j, c
if (.not. acc%has_allocation) then
   allocate (allocation(0, 0), currencies(0))
   return
end if
allocate (currencies(0))
do c = 1, maxval(acc%currency)
   if (any(acc%currency == c .and. acc%mtm > 0.0_dp)) currencies = [currencies, c]
end do
allocate (allocation(N_ASSET_CLASSES, size(currencies)))
allocation = 0.0_dp
do i = 1, size(acc%mtm)
   if (.not. acc%mtm(i) > 0.0_dp) cycle
   j = findloc(currencies, acc%currency(i), dim=1)
   allocation(acc%asset_class(i), j) = allocation(acc%asset_class(i), j) + acc%mtm(i)
end do
end subroutine gross_asset_allocation

subroutine allocation_with_borrowing(acc, allocation, currencies)
! PortfolioAccounting.allocation_with_borrowing: gross allocation with the Borrowing row
! replaced by signed financing marks by currency (new financing currencies appended in order)
type(portfolio_accounting_t), intent(in) :: acc
real(dp), allocatable, intent(out) :: allocation(:, :)
integer, allocatable, intent(out) :: currencies(:)
real(dp), allocatable :: gross(:, :)
integer, allocatable :: fin(:)
integer :: c, i, j
call gross_asset_allocation(acc, gross, currencies)
if (.not. acc%has_allocation) then
   allocate (allocation(0, 0))
   return
end if
allocate (fin(0))
do c = 1, maxval(acc%currency)
   if (any(acc%currency == c .and. acc%role == ROLE_FINANCING)) fin = [fin, c]
end do
do i = 1, size(fin)
   if (.not. any(currencies == fin(i))) currencies = [currencies, fin(i)]
end do
allocate (allocation(N_ASSET_CLASSES, size(currencies)))
allocation = 0.0_dp
allocation(:, 1:size(gross, 2)) = gross
allocation(CLASS_BORROWING, :) = 0.0_dp
do i = 1, size(acc%mtm)
   if (acc%role(i) /= ROLE_FINANCING) cycle
   j = findloc(currencies, acc%currency(i), dim=1)
   allocation(CLASS_BORROWING, j) = allocation(CLASS_BORROWING, j) + acc%mtm(i)
end do
end subroutine allocation_with_borrowing

real(dp) function accounting_gross_assets(acc) result(g)
! PortfolioAccounting.gross_assets: positive accounting marks
type(portfolio_accounting_t), intent(in) :: acc
g = sum(max(acc%mtm, 0.0_dp))
end function accounting_gross_assets

real(dp) function accounting_borrowing(acc) result(b)
! PortfolioAccounting.borrowing: positive drawn borrowing from declared financing rows
type(portfolio_accounting_t), intent(in) :: acc
b = -sum(acc%mtm, mask=acc%role == ROLE_FINANCING)
end function accounting_borrowing

real(dp) function accounting_denominator(acc) result(d)
! PortfolioAccounting.denominator: amount specified by the declared reporting basis
type(portfolio_accounting_t), intent(in) :: acc
select case (acc%reporting_basis)
case (BASIS_NET_EQUITY)
   d = acc%net_equity
case (BASIS_GROSS_ASSETS)
   d = accounting_gross_assets(acc)
case default
   d = acc%fixed_notional
end select
end function accounting_denominator

subroutine reconcile_holdings(acc, positions, observed_mtm)
! PortfolioAccounting.reconcile_holdings: every valued holding (ledger row positions(h), 0 =
! missing) has the ledger mark within the tolerance
type(portfolio_accounting_t), intent(in) :: acc
integer, intent(in) :: positions(:)
real(dp), intent(in) :: observed_mtm(:)
integer :: h
do h = 1, size(positions)
   if (positions(h) < 1 .or. positions(h) > size(acc%mtm)) &
      call qis_error('valued holding missing from accounting')
   if (abs(acc%mtm(positions(h)) - observed_mtm(h)) > acc%tolerance) &
      call qis_error('holding mark differs from accounting')
end do
end subroutine reconcile_holdings

function accounting_summary(acc) result(s)
! PortfolioAccounting.summary: [gross_assets, borrowing, other_liabilities, net_equity,
! assets_to_equity, debt_to_equity, reporting_denominator]
type(portfolio_accounting_t), intent(in) :: acc
real(dp) :: s(7), liabilities, gross, borrowing
liabilities = -sum(min(acc%mtm, 0.0_dp))
gross = accounting_gross_assets(acc)
borrowing = accounting_borrowing(acc)
s = [gross, borrowing, liabilities - borrowing, acc%net_equity, gross/acc%net_equity, &
   borrowing/acc%net_equity, accounting_denominator(acc)]
end function accounting_summary

function equity_after_stress(acc, pnl, denominator) result(t)
! run_portfolio_stress_test "<batch> equity after stress": scenarios x [portfolio_pnl,
! pnl_to_net_equity, equity_after_stress, reporting_return]
type(portfolio_accounting_t), intent(in) :: acc
real(dp), intent(in) :: pnl(:), denominator
real(dp) :: t(size(pnl), 4)
t(:, 1) = pnl
t(:, 2) = pnl/acc%net_equity
t(:, 3) = acc%net_equity + pnl
t(:, 4) = pnl/denominator
end function equity_after_stress

end module qis_stress_accounting
