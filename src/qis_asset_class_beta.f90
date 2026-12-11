! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/attribution/asset_class_beta.py: the full-sample full-minus-risk
! benchmark log-return beta attributed to opening holdings by asset class.
!
! Data mapping (pandas -> Fortran): opening weights and instrument P&L of both legs are (t, n)
! panels on one common instrument axis (an instrument absent from a leg is a zero column),
! weights on the opening dates weight_dates(t), P&L on the bridge dates. asset_classes(n) holds
! the labels ('' = missing -> 'Unclassified'). The table rows follow pandas: the outer join
! sorts the class labels (and the reconciliation row) by name, then group_order classes move to
! the front, and the 'Total' row is last.
module qis_asset_class_beta
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_np_ops, only: var, cov
use qis_model_layer, only: model_layer_alpha_beta_t, PR_BENCHMARK, PR_RISK, PR_FULL, &
   ML_ROW_FULL, ML_ROW_RISK, ML_COL_BETA
use qis_group_exposures, only: group_len, sorted_labels
implicit none
private
public :: asset_class_beta_t, compute_asset_class_active_beta

character(len=*), parameter, public :: RESIDUAL_LABEL = 'NAV less opening holdings'
! table columns: Overweight, Underweight, Net active, Log beta
integer, parameter, public :: ACB_OVERWEIGHT = 1, ACB_UNDERWEIGHT = 2, ACB_NET_ACTIVE = 3, &
   ACB_LOG_BETA = 4

type :: asset_class_beta_t
   character(len=group_len), allocatable :: rows(:)
   real(dp), allocatable :: table(:, :)     ! (rows, 4), NaN where pandas has no value
end type asset_class_beta_t

contains

function compute_asset_class_active_beta(bridge, weight_dates, full_weights, risk_weights, &
   full_pnl, risk_pnl, asset_classes, group_order) result(res)
! compute_asset_class_active_beta: mean signed over/underweights and the dimensionless log
! beta of each class' full-minus-risk log contribution, reconciled to the bridge betas
type(model_layer_alpha_beta_t), intent(in) :: bridge
integer, intent(in) :: weight_dates(:)
real(dp), intent(in) :: full_weights(:, :), risk_weights(:, :), full_pnl(:, :), risk_pnl(:, :)
character(len=*), intent(in) :: asset_classes(:)
character(len=*), intent(in), optional :: group_order(:)
type(asset_class_beta_t) :: res
integer :: nt, n, i, j, g, ng, k, nr
logical, allocatable :: held(:)
character(len=group_len), allocatable :: mapping(:), classes(:), rows(:), front(:)
real(dp), allocatable :: active(:, :), wt(:, :), fl(:, :), rl(:, :), spread(:, :), slopes(:), &
   bench(:), part(:, :)
logical :: fres, rres
real(dp) :: vb, total_beta
nt = size(bridge%dates); n = size(full_weights, 2)
associate (rets => bridge%periodic_returns)
   if (size(weight_dates) /= nt) &
      call qis_error('Opening weights must match the bridge windows in chronological order')
   do i = 1, nt
      if (weight_dates(i) >= bridge%dates(i)) &
         call qis_error('Opening weights must match the bridge windows in chronological order')
      if (i > 1) then
         if (weight_dates(i) <= weight_dates(i - 1) .or. bridge%dates(i - 1) > weight_dates(i)) &
            call qis_error('Opening weights must match the bridge windows in chronological order')
      end if
   end do
   bench = rets(:, PR_BENCHMARK)
   if (.not. all(is_finite(rets(:, [PR_BENCHMARK, PR_FULL, PR_RISK]))) .or. &
      all(bench == bench(1))) &
      call qis_error('Bridge returns must be finite and benchmark variance must be positive')
   if (any(shape(risk_weights) /= [nt, n]) .or. any(shape(full_pnl) /= [nt, n]) .or. &
      any(shape(risk_pnl) /= [nt, n]) .or. size(full_weights, 1) /= nt .or. size(asset_classes) /= n) &
      call qis_error('Class P&L and benchmark must share every bridge date')
   if (.not. (all(is_finite(full_weights)) .and. all(is_finite(risk_weights)) .and. &
      all(is_finite(full_pnl)) .and. all(is_finite(risk_pnl)))) &
      call qis_error('Opening weights and instrument P&L must be finite')
   held = [(any(full_weights(:, j) /= 0.0_dp) .or. any(risk_weights(:, j) /= 0.0_dp), j=1, n)]
   mapping = asset_classes
   where (len_trim(mapping) == 0) mapping = 'Unclassified'
   do j = 1, n
      if (held(j) .and. (mapping(j) == 'Total' .or. mapping(j) == RESIDUAL_LABEL)) &
         call qis_error('Asset classes cannot use a reserved total or reconciliation label')
   end do
   classes = sorted_labels(pack(mapping, held))
   ng = size(classes)
   allocate (part(n, ng))
   part = 0.0_dp
   do j = 1, n
      if (held(j)) part(j, findloc(classes, mapping(j), dim=1)) = 1.0_dp
   end do
   active = full_weights - risk_weights
   allocate (wt(ng, 3))
   wt(:, 1) = sum(matmul(max(active, 0.0_dp), part), dim=1)/real(nt, dp)
   wt(:, 2) = sum(matmul(min(active, 0.0_dp), part), dim=1)/real(nt, dp)
   wt(:, 3) = sum(matmul(active, part), dim=1)/real(nt, dp)
   call log_contributions(full_pnl, rets(:, PR_FULL), fl, fres)
   call log_contributions(risk_pnl, rets(:, PR_RISK), rl, rres)
   ! spread columns: classes [+ residual]
   nr = ng
   if (fres .or. rres) nr = ng + 1
   allocate (spread(nt, nr))
   spread(:, 1:ng) = fl(:, 1:ng) - rl(:, 1:ng)
   if (nr > ng) then
      spread(:, nr) = 0.0_dp
      if (fres) spread(:, nr) = fl(:, ng + 1)
      if (rres) spread(:, nr) = spread(:, nr) - rl(:, ng + 1)
   end if
   do i = 1, nt
      if (abs(sum(spread(i, :)) - (rets(i, PR_FULL) - rets(i, PR_RISK))) > 1.0e-12_dp) &
         call qis_error('Asset-class log contributions do not reconcile to full minus risk')
   end do
   vb = var(bench, 1)
   allocate (slopes(nr))
   do k = 1, nr
      slopes(k) = cov(spread(:, k), bench, 1)/vb
   end do
end associate
! rows: sorted union of classes and the residual, group_order classes first, then Total
rows = classes
if (nr > ng) rows = [rows, [character(len=group_len) :: RESIDUAL_LABEL]]
rows = sorted_labels(rows)
allocate (front(0))
if (present(group_order)) then
   do j = 1, size(group_order)
      if (any(classes == group_order(j)) .and. .not. any(front == group_order(j))) &
         front = [character(len=len(front)) :: front, group_order(j)]
   end do
end if
do j = 1, size(rows)
   if (.not. any(front == rows(j))) front = [character(len=len(front)) :: front, rows(j)]
end do
rows = front
allocate (res%table(size(rows) + 1, 4))
res%table = nan()
do k = 1, size(rows)
   g = findloc(classes, rows(k), dim=1)
   if (g > 0) then
      res%table(k, 1:3) = wt(g, :)
      res%table(k, 4) = slopes(g)
   else
      res%table(k, 4) = slopes(nr)
   end if
end do
do j = 1, 4
   res%table(size(rows) + 1, j) = sum(res%table(1:size(rows), j), &
      mask=.not. is_nan(res%table(1:size(rows), j)))
end do
res%rows = [rows, [character(len=group_len) :: 'Total']]
total_beta = res%table(size(rows) + 1, 4)
if (abs(total_beta - (bridge%regression_table(ML_ROW_FULL, ML_COL_BETA) - &
   bridge%regression_table(ML_ROW_RISK, ML_COL_BETA))) > 1.0e-10_dp) &
   call qis_error('Asset-class beta contributions do not reconcile to the bridge regression')

contains

   subroutine log_contributions(pnl, log_return, lc, has_residual)
   real(dp), intent(in) :: pnl(:, :), log_return(:)
   real(dp), allocatable, intent(out) :: lc(:, :)
   logical, intent(out) :: has_residual
   real(dp) :: grouped(size(pnl, 1), ng), nav_return(size(pnl, 1)), gap(size(pnl, 1)), &
      conversion(size(pnl, 1))
   integer :: t
   grouped = matmul(pnl, part)
   do t = 1, size(nav_return)
      nav_return(t) = expm1_(log_return(t))
   end do
   gap = nav_return - sum(grouped, dim=2)
   has_residual = maxval(abs(gap)) > 1.0e-12_dp
   allocate (lc(size(pnl, 1), ng + merge(1, 0, has_residual)))
   lc(:, 1:ng) = grouped
   if (has_residual) lc(:, ng + 1) = gap
   conversion = 1.0_dp
   where (nav_return /= 0.0_dp) conversion = log_return/nav_return
   do t = 1, size(pnl, 1)
      lc(t, :) = lc(t, :)*conversion(t)
   end do
   end subroutine log_contributions

end function compute_asset_class_active_beta

elemental real(dp) function expm1_(x) result(y)
! numpy.expm1 accuracy for small arguments
real(dp), intent(in) :: x
real(dp) :: u
u = exp(x)
if (u == 1.0_dp) then
   y = x
else if (u - 1.0_dp == -1.0_dp) then
   y = -1.0_dp
else
   y = (u - 1.0_dp)*x/log(u)
end if
end function expm1_

end module qis_asset_class_beta
