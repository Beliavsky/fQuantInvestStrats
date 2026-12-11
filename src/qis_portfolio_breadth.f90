! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/attribution/portfolio_breadth.py: point-in-time universe, capital and
! risk breadth on target-weight dates, from provided dated covariance matrices or a causal
! zero-filled EWM second-moment covariance of the return rows.
!
! Data mapping (pandas -> Fortran): returns(tr, n) and weights(tw, n) share one asset axis (the
! returns columns; a weights column absent in pandas is a NaN column here); NaN weights are
! zero. Dates are serial; both panels are sorted chronologically as in Python. Explicit cash
! columns are a logical mask is_cash(n) and are removed from every output. Provided covariances
! are covars(k, n, n) on the same asset axis with dates covar_dates(k). The metrics columns
! are the PB_* indices; NaT covariance dates are NO_DATE.
module qis_portfolio_breadth
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_np_ops, only: argsort
use qis_linalg, only: sym_eig
use qis_ewm, only: compute_ewm_covar_tensor, NAN_ZERO_FILL
use qis_risk_contributions, only: compute_portfolio_risk_contributions
use qis_dates, only: searchsorted_right
implicit none
private
public :: portfolio_breadth_t, compute_portfolio_breadth, inverse_hhi

integer, parameter, public :: PB_INVESTABLE_COUNT = 1, PB_INVESTED_COUNT = 2, &
   PB_EFFECTIVE_UNIVERSE_COUNT = 3, PB_EFFECTIVE_CAPITAL_COUNT = 4, PB_EFFECTIVE_RISK_COUNT = 5, &
   PB_SELECTION_COVERAGE = 6, PB_SIZING_EVENNESS = 7, PB_CAPITAL_UTILISATION = 8, &
   PB_RISK_BREADTH_EFFICIENCY = 9, PB_RISK_MEASURABLE_COUNT = 10, PB_GROSS_WEIGHT = 11, &
   PB_INVESTABLE_GROSS_WEIGHT = 12, PB_UNAVAILABLE_INVESTED_COUNT = 13, &
   PB_UNAVAILABLE_GROSS_WEIGHT = 14, PB_NUM_METRICS = 14
character(len=32), parameter, public :: PB_METRIC_NAMES(14) = [character(len=32) :: &
   'Investable assets', 'Invested assets', 'Effective independent assets', &
   'Effective capital assets', 'Effective risk contributors', 'Selection coverage', &
   'Sizing evenness', 'Capital utilisation', 'Risk breadth efficiency', &
   'Risk-measurable assets', 'Gross target weight', 'Investable gross target weight', &
   'Unavailable invested assets', 'Unavailable gross target weight']
integer, parameter, public :: COVARIANCE_PROVIDED = 1, COVARIANCE_RETURNS_EWMA = 2
integer, parameter, public :: PB_NO_DATE = -huge(1)
real(dp), parameter :: PSD_RELATIVE_TOLERANCE = 1.0e-8_dp

! PortfolioBreadthResult
type :: portfolio_breadth_t
   integer, allocatable :: dates(:)                   ! sorted evaluation dates
   integer, allocatable :: assets(:)                  ! retained (non-cash) asset numbers
   real(dp), allocatable :: metrics(:, :)              ! (tw, 14)
   logical, allocatable :: availability(:, :)         ! (tw, n retained)
   real(dp), allocatable :: absolute_weight_shares(:, :)
   real(dp), allocatable :: absolute_risk_contribution_shares(:, :)
   integer, allocatable :: covariance_dates(:)
   integer :: span = 36
   real(dp) :: position_threshold = 1.0e-4_dp
   integer :: covariance_source = COVARIANCE_RETURNS_EWMA
end type portfolio_breadth_t

contains

real(dp) function inverse_hhi(values) result(r)
! _inverse_hhi: participation ratio of non-negative values, zero for no mass
real(dp), intent(in) :: values(:)
real(dp) :: total
total = sum(values)
if (total <= 0.0_dp) then
   r = 0.0_dp
   return
end if
r = 1.0_dp/sum((values/total)**2)
end function inverse_hhi

pure real(dp) function safe_ratio(num, den) result(r)
! _safe_ratio
real(dp), intent(in) :: num, den
r = 0.0_dp
if (den > 0.0_dp) r = num/den
end function safe_ratio

function validated_risk_submatrix(values) result(sym)
! _validated_risk_submatrix: finite, symmetric and positive semidefinite up to tolerance
real(dp), intent(in) :: values(:, :)
real(dp) :: sym(size(values, 1), size(values, 2))
real(dp) :: w(size(values, 1)), v(size(values, 1), size(values, 1)), scale
if (.not. all(is_finite(values))) &
   call qis_error('positive-variance covariance submatrix must be fully finite')
if (any(abs(values - transpose(values)) > 1.0e-12_dp + 1.0e-10_dp*abs(transpose(values)))) &
   call qis_error('positive-variance covariance submatrix must be symmetric')
sym = 0.5_dp*(values + transpose(values))
call sym_eig(sym, w, v, ascending=.true.)
scale = max(1.0_dp, maxval(abs(w)))
if (minval(w) < -PSD_RELATIVE_TOLERANCE*scale) &
   call qis_error('positive-variance covariance submatrix must be positive semidefinite')
end function validated_risk_submatrix

real(dp) function effective_independent_count(c) result(r)
! _effective_independent_count: inverse-HHI of correlation eigenvalue shares
real(dp), intent(in) :: c(:, :)
real(dp) :: vol(size(c, 1)), corr(size(c, 1), size(c, 1)), w(size(c, 1)), v(size(c, 1), size(c, 1)), scale
integer :: i, j
do i = 1, size(c, 1)
   vol(i) = sqrt(c(i, i))
end do
do j = 1, size(c, 1)
   do i = 1, size(c, 1)
      corr(i, j) = c(i, j)/(vol(i)*vol(j))
   end do
end do
corr = 0.5_dp*(corr + transpose(corr))
call sym_eig(corr, w, v, ascending=.true.)
scale = max(1.0_dp, maxval(abs(w)))
where (abs(w) <= PSD_RELATIVE_TOLERANCE*scale) w = 0.0_dp
if (minval(w) < 0.0_dp) call qis_error('eligible-assets correlation matrix must be positive semidefinite')
r = inverse_hhi(w)
end function effective_independent_count

subroutine compute_date_breadth(weights, availability, has_cov, covariance, threshold, metrics, &
   weight_shares, risk_shares)
! _compute_date_breadth: breadth metrics and normalised audit shares on one evaluation date
real(dp), intent(in) :: weights(:)
logical, intent(in) :: availability(:), has_cov
real(dp), intent(in) :: covariance(:, :)
real(dp), intent(in) :: threshold
real(dp), intent(out) :: metrics(PB_NUM_METRICS), weight_shares(:), risk_shares(:)
real(dp) :: aw(size(weights)), material_gross, investable_gross, eff_capital, eff_universe, &
   eff_risk, total, investable_count, invested_count
logical :: material(size(weights)), invested(size(weights)), risk_measurable(size(weights))
real(dp), allocatable :: rc(:, :), rw(:), contrib(:)
integer, allocatable :: ra(:)
integer :: i
aw = abs(weights)
material = aw > threshold
invested = availability .and. material
weight_shares = 0.0_dp
investable_gross = sum(aw, mask=availability)
material_gross = sum(aw, mask=invested)
if (material_gross > 0.0_dp) where (invested) weight_shares = aw/material_gross
eff_capital = inverse_hhi(weight_shares)
risk_shares = 0.0_dp
risk_measurable = .false.
eff_universe = 0.0_dp
eff_risk = 0.0_dp
if (has_cov .and. any(availability)) then
   do i = 1, size(weights)
      risk_measurable(i) = availability(i) .and. is_finite(covariance(i, i))
      if (risk_measurable(i)) risk_measurable(i) = covariance(i, i) > 0.0_dp
   end do
   ra = pack([(i, i=1, size(weights))], risk_measurable)
   if (size(ra) > 0) then
      rc = validated_risk_submatrix(covariance(ra, ra))
      eff_universe = effective_independent_count(rc)
      rw = merge(weights(ra), 0.0_dp, invested(ra))
      contrib = abs(compute_portfolio_risk_contributions(rw, rc))
      total = sum(contrib)
      if (total > 0.0_dp) then
         risk_shares(ra) = contrib/total
         eff_risk = inverse_hhi(risk_shares)
      end if
   end if
end if
investable_count = real(count(availability), dp)
invested_count = real(count(invested), dp)
metrics = [investable_count, invested_count, eff_universe, eff_capital, eff_risk, &
   safe_ratio(invested_count, investable_count), safe_ratio(eff_capital, invested_count), &
   safe_ratio(eff_capital, investable_count), safe_ratio(eff_risk, invested_count), &
   real(count(risk_measurable), dp), sum(aw), investable_gross, &
   real(count(.not. availability .and. material), dp), sum(aw, mask=.not. availability)]
end subroutine compute_date_breadth

function compute_portfolio_breadth(return_dates, returns, weight_dates, weights, covar_dates, &
   covars, span, position_threshold, is_cash) result(res)
! compute_portfolio_breadth: point-in-time universe, capital and risk breadth on the target
! weight dates (span default 36 return rows, position_threshold default 1e-4)
integer, intent(in) :: return_dates(:), weight_dates(:)
real(dp), intent(in) :: returns(:, :), weights(:, :)
integer, intent(in), optional :: covar_dates(:)
real(dp), intent(in), optional :: covars(:, :, :)
integer, intent(in), optional :: span
real(dp), intent(in), optional :: position_threshold
logical, intent(in), optional :: is_cash(:)
type(portfolio_breadth_t) :: res
integer, allocatable :: ri(:), wi(:), ci(:), rdates(:), cdates(:)
real(dp), allocatable :: r(:, :), w(:, :), tensor(:, :, :), cov(:, :), cv(:, :, :)
logical, allocatable :: finite_cum(:, :), avail(:)
logical :: has_cov
integer :: n, na, tr, tw, i, j, pos
if (present(span)) res%span = span
if (present(position_threshold)) res%position_threshold = position_threshold
if (res%span <= 0) call qis_error('span must be a positive integer')
if (.not. is_finite(res%position_threshold) .or. res%position_threshold < 0.0_dp) &
   call qis_error('position_threshold must be a finite non-negative number')
n = size(returns, 2)
tr = size(returns, 1); tw = size(weights, 1)
if (tr == 0 .or. tw == 0 .or. n == 0) call qis_error('returns and weights must not be empty')
if (size(weights, 2) /= n .or. size(return_dates) /= tr .or. size(weight_dates) /= tw) &
   call qis_error('weights and returns must share the asset axis')
res%assets = [(j, j=1, n)]
if (present(is_cash)) res%assets = pack(res%assets, .not. is_cash)
na = size(res%assets)
if (na == 0) call qis_error('returns must contain at least one non-cash asset')
ri = argsort(real(return_dates, dp))
wi = argsort(real(weight_dates, dp))
do i = 2, tr
   if (return_dates(ri(i)) == return_dates(ri(i - 1))) call qis_error('returns index must be unique')
end do
do i = 2, tw
   if (weight_dates(wi(i)) == weight_dates(wi(i - 1))) call qis_error('weights index must be unique')
end do
rdates = return_dates(ri)
res%dates = weight_dates(wi)
r = returns(ri, res%assets)
w = weights(wi, res%assets)
if (any(.not. is_nan(r) .and. .not. is_finite(r))) call qis_error('returns must not contain infinite values')
if (any(.not. is_nan(w) .and. .not. is_finite(w))) call qis_error('weights must not contain infinite values')
where (is_nan(w)) w = 0.0_dp
allocate (res%metrics(tw, PB_NUM_METRICS), res%availability(tw, na), &
   res%absolute_weight_shares(tw, na), res%absolute_risk_contribution_shares(tw, na), &
   res%covariance_dates(tw), cov(na, na), avail(na))
if (present(covars)) then
   res%covariance_source = COVARIANCE_PROVIDED
   if (.not. present(covar_dates)) call qis_error('covar_dates required with covars')
   if (size(covar_dates) == 0) call qis_error('covar_dict must not be empty')
   if (size(covars, 1) /= size(covar_dates) .or. size(covars, 2) /= n .or. size(covars, 3) /= n) &
      call qis_error('covariance must be non-empty and square on the asset axis')
   if (any(.not. is_nan(covars) .and. .not. is_finite(covars))) &
      call qis_error('covariance must not contain infinite values')
   ci = argsort(real(covar_dates, dp))
   cdates = covar_dates(ci)
   do i = 2, size(cdates)
      if (cdates(i) == cdates(i - 1)) call qis_error('covar_dict dates must be unique')
   end do
   cv = covars(ci, res%assets, res%assets)
else
   res%covariance_source = COVARIANCE_RETURNS_EWMA
   allocate (tensor(tr, na, na), finite_cum(tr, na))
   tensor = compute_ewm_covar_tensor(r, span=real(res%span, dp), nan_backfill=NAN_ZERO_FILL)
   finite_cum(1, :) = is_finite(r(1, :))
   do i = 2, tr
      finite_cum(i, :) = finite_cum(i - 1, :) .or. is_finite(r(i, :))
   end do
end if
do i = 1, tw
   if (res%covariance_source == COVARIANCE_PROVIDED) then
      pos = searchsorted_right(cdates, res%dates(i))
   else
      pos = searchsorted_right(rdates, res%dates(i))
   end if
   if (pos < 1) then
      res%covariance_dates(i) = PB_NO_DATE
      has_cov = .false.
      avail = .false.
      cov = nan()
   else
      has_cov = .true.
      if (res%covariance_source == COVARIANCE_PROVIDED) then
         res%covariance_dates(i) = cdates(pos)
         cov = cv(pos, :, :)
         do j = 1, na
            avail(j) = is_finite(cov(j, j))
            if (avail(j)) avail(j) = cov(j, j) > 0.0_dp
         end do
      else
         res%covariance_dates(i) = rdates(pos)
         cov = tensor(pos, :, :)
         avail = finite_cum(pos, :)
      end if
   end if
   res%availability(i, :) = avail
   call compute_date_breadth(w(i, :), avail, has_cov, cov, res%position_threshold, &
      res%metrics(i, :), res%absolute_weight_shares(i, :), res%absolute_risk_contribution_shares(i, :))
end do
end function compute_portfolio_breadth

end module qis_portfolio_breadth
