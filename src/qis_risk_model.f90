! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/risk_model.py (RiskModel: ex-ante tracking error, factor
! exposures, benchmark beta, systematic/residual decomposition, Euler marginal tracking-error
! contributions, grouped variants) and qis/portfolio/risk/factor_groups.py (FactorGroupSpec).
!
! The asset universe is fixed across dates and arrays are aligned to it (labels are dropped):
!   covar(n, n, n_dates), factor_loadings(n, k, n_dates) (assets x factors, B),
!   factor_covar(k, k, n_dates), residual_vars(n, n_dates).
! An asset whose variance is NaN on a date is unavailable there (its row/column may be NaN).
! Weights are vectors w(n); dated weight inputs are panels w(t_w, n) with dates, selected as of
! each covariance date (zero before the first weight date). Groups are labels per asset
! ('' = unassigned) or look-through fractions, resolved by qis_group_exposures.
module qis_risk_model
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_linalg, only: cholesky, sym_eig, eye
use qis_timeseries, only: reindex_ffill
use qis_group_exposures, only: group_len, resolve_group_partition, group_partition_sum
use qis_risk_contributions, only: fill_unavailable_unheld, quad_form, bilinear_form
implicit none
private
public :: WEIGHT_TOL, COVAR_SYMMETRY_TOL, COVAR_PSD_TOL, UNASSIGNED_GROUP, &
   factor_group_spec_t, factor_group_spec_new, risk_model_t, risk_model_new, &
   risk_model_date_index, compute_tracking_error, compute_tre_at_date, &
   compute_tre_by_group_at_date, compute_tre_by_group_loadings_at_date, compute_tre_history, &
   compute_tre_by_group_history, compute_exposures_at_date, compute_exposures_history, &
   compute_benchmark_beta_at_date, compute_benchmark_beta_history, &
   compute_benchmark_beta_loadings_at_date, compute_tre_decomposition_at_date, &
   compute_tre_decomposition_history, compute_marginal_tre_at_date, &
   compute_marginal_tre_by_group_at_date, compute_factor_group_exposures_at_date, &
   aligned_weight_history, validate_square_matrix

real(dp), parameter :: WEIGHT_TOL = 1.0e-10_dp
real(dp), parameter :: COVAR_SYMMETRY_TOL = 1.0e-12_dp
real(dp), parameter :: COVAR_PSD_TOL = 1.0e-10_dp
character(len=*), parameter :: UNASSIGNED_GROUP = 'Unassigned'

type :: factor_group_spec_t
   ! FactorGroupSpec: named factor family with a bump allocation over its members
   character(len=group_len) :: group_id = ''
   integer, allocatable :: members(:)      ! factor indices into the loading columns
   real(dp), allocatable :: weights(:)     ! nonnegative, summing to one
end type factor_group_spec_t

type :: risk_model_t
   ! RiskModel: dated covariances with an optional point-in-time factor block
   integer, allocatable :: dates(:)
   real(dp), allocatable :: covar(:, :, :)
   real(dp), allocatable :: factor_loadings(:, :, :)
   real(dp), allocatable :: factor_covar(:, :, :)
   real(dp), allocatable :: residual_vars(:, :)
   type(factor_group_spec_t), allocatable :: factor_groups(:)
   logical :: has_loadings = .false.
   logical :: has_factor_block = .false.
end type risk_model_t

contains

! ---------------------------------------------------------------- construction

function factor_group_spec_new(group_id, members, weights) result(g)
! FactorGroupSpec.__post_init__: distinct members, nonnegative weights summing to one
! (None = equal split)
character(len=*), intent(in) :: group_id
integer, intent(in) :: members(:)
real(dp), intent(in), optional :: weights(:)
type(factor_group_spec_t) :: g
integer :: i
if (len_trim(group_id) == 0 .or. size(members) == 0) &
   call qis_error('factor group needs a name and distinct nonempty members')
do i = 1, size(members)
   if (count(members == members(i)) > 1 .or. members(i) < 1) &
      call qis_error('factor group needs a name and distinct nonempty members')
end do
g%group_id = group_id
g%members = members
if (present(weights)) then
   g%weights = weights
else
   allocate (g%weights(size(members)))
   g%weights = 1.0_dp/size(members)
end if
if (size(g%weights) /= size(members) .or. .not. all(is_finite(g%weights)) .or. &
    any(g%weights < 0.0_dp) .or. abs(sum(g%weights) - 1.0_dp) > 1.0e-12_dp) &
   call qis_error('factor-group weights must be nonnegative and sum to one')
end function factor_group_spec_new

function risk_model_new(dates, covar, factor_loadings, factor_covar, residual_vars, &
   factor_groups) result(rm)
! RiskModel.__post_init__: sort the date grid and validate covariance and factor data
integer, intent(in) :: dates(:)
real(dp), intent(in) :: covar(:, :, :)
real(dp), intent(in), optional :: factor_loadings(:, :, :), factor_covar(:, :, :), residual_vars(:, :)
type(factor_group_spec_t), intent(in), optional :: factor_groups(:)
type(risk_model_t) :: rm
integer, allocatable :: order(:)
integer :: i, j, tmp, k, nd, n
real(dp) :: tol
nd = size(dates)
n = size(covar, 1)
if (nd == 0) call qis_error('covar must not be empty')
if (size(covar, 3) /= nd) call qis_error('covar must have one matrix per date')
order = [(i, i=1, nd)]
do i = 2, nd
   j = i
   do while (j > 1)
      if (dates(order(j - 1)) <= dates(order(j))) exit
      tmp = order(j); order(j) = order(j - 1); order(j - 1) = tmp
      j = j - 1
   end do
end do
rm%dates = dates(order)
do i = 2, nd
   if (rm%dates(i) == rm%dates(i - 1)) call qis_error('covar has duplicate date')
end do
rm%covar = covar(:, :, order)
if ((present(factor_covar) .or. present(residual_vars)) .and. .not. present(factor_loadings)) &
   call qis_error('factor_loadings is required when factor_covar or residual_vars is supplied')
if (present(residual_vars) .and. .not. present(factor_covar)) &
   call qis_error('factor_covar is required when residual_vars is supplied')
if (present(factor_covar) .and. .not. present(residual_vars)) &
   call qis_error('residual_vars is required when factor_covar is supplied')
do k = 1, nd
   call validate_square_matrix(rm%covar(:, :, k), allow_unavailable=.true.)
end do
if (present(factor_loadings)) then
   if (size(factor_loadings, 1) /= n .or. size(factor_loadings, 3) /= nd) &
      call qis_error('factor_loadings asset or date mismatch')
   rm%factor_loadings = factor_loadings(:, :, order)
   if (.not. all(is_finite(rm%factor_loadings))) call qis_error('factor_loadings contains non-finite values')
   rm%has_loadings = .true.
end if
if (present(factor_covar)) then
   if (size(factor_covar, 1) /= size(factor_loadings, 2) .or. size(factor_covar, 3) /= nd) &
      call qis_error('factor_covar factor or date mismatch')
   if (size(residual_vars, 1) /= n .or. size(residual_vars, 2) /= nd) &
      call qis_error('residual_vars asset or date mismatch')
   rm%factor_covar = factor_covar(:, :, order)
   rm%residual_vars = residual_vars(:, order)
   do k = 1, nd
      call validate_square_matrix(rm%factor_covar(:, :, k))
      if (.not. all(is_finite(rm%residual_vars(:, k)))) call qis_error('residual_vars contains non-finite values')
      tol = COVAR_PSD_TOL*max(1.0_dp, maxval(abs(rm%residual_vars(:, k))))
      if (any(rm%residual_vars(:, k) < -tol)) call qis_error('residual_vars has negative variances')
   end do
   rm%has_factor_block = .true.
end if
if (present(factor_groups)) then
   if (.not. rm%has_loadings) call qis_error('factor_groups requires factor_loadings')
   do k = 1, size(factor_groups)
      if (any(factor_groups(k)%members > size(rm%factor_loadings, 2))) &
         call qis_error('factor group has unknown members')
   end do
   rm%factor_groups = factor_groups
end if
end function risk_model_new

subroutine validate_square_matrix(matrix, allow_unavailable)
! RiskModel._validate_square_matrix: finite (outside unavailable assets), symmetric within
! COVAR_SYMMETRY_TOL and positive semi-definite within COVAR_PSD_TOL of the scale
real(dp), intent(in) :: matrix(:, :)
logical, intent(in), optional :: allow_unavailable
real(dp), allocatable :: v(:, :), l(:, :)
integer, allocatable :: idx(:)
integer :: i, info
real(dp) :: tol
if (size(matrix, 1) /= size(matrix, 2)) call qis_error('matrix must be square')
idx = [(i, i=1, size(matrix, 1))]
if (present(allow_unavailable)) then
   if (allow_unavailable) idx = pack(idx, [(is_finite(matrix(i, i)), i=1, size(matrix, 1))])
end if
v = matrix(idx, idx)
if (.not. all(is_finite(v))) call qis_error('covariance contains non-finite values')
if (any(abs(v - transpose(v)) > COVAR_SYMMETRY_TOL)) call qis_error('covariance is not symmetric')
if (size(v) == 0) return
v = 0.5_dp*(v + transpose(v))
tol = 1.0_dp
do i = 1, size(v, 1)
   tol = max(tol, abs(v(i, i)))
end do
tol = COVAR_PSD_TOL*tol
allocate (l(size(v, 1), size(v, 1)))
call cholesky(v + tol*eye(size(v, 1)), l, info)
if (info /= 0) call qis_error('covariance is not positive semi-definite')
end subroutine validate_square_matrix

integer function risk_model_date_index(rm, date) result(k)
! RiskModel._covar_at_date: exact covariance-grid date (error otherwise)
type(risk_model_t), intent(in) :: rm
integer, intent(in) :: date
k = findloc(rm%dates, date, dim=1)
if (k == 0) call qis_error('date is not on the covar grid')
end function risk_model_date_index

function aligned_weight_history(rm, weights, weight_dates) result(w)
! RiskModel._aligned_weight_history: a static vector (weights(1, n) without weight_dates) or
! dated weights selected as of each covariance date; NaN and dates before the first weight are 0
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: weights(:, :)
integer, intent(in), optional :: weight_dates(:)
real(dp), allocatable :: w(:, :)
integer :: k
if (present(weight_dates)) then
   if (size(weight_dates) /= size(weights, 1)) call qis_error('weight_dates must index the weights')
   do k = 2, size(weight_dates)
      if (weight_dates(k) <= weight_dates(k - 1)) call qis_error('weight dates must be unique and sorted')
   end do
   w = reindex_ffill(weight_dates, weights, rm%dates)
else
   allocate (w(size(rm%dates), size(weights, 2)))
   do k = 1, size(rm%dates)
      w(k, :) = weights(1, :)
   end do
end if
where (is_nan(w)) w = 0.0_dp
end function aligned_weight_history

! ---------------------------------------------------------------- tracking error

real(dp) function compute_tracking_error(active_weights, covar) result(te)
! RiskModel._compute_tracking_error: sqrt(d' covar d), a negative variance within the rounding
! bound gamma_(2n+1) |d|'|covar||d| is treated as zero
real(dp), intent(in) :: active_weights(:), covar(:, :)
real(dp) :: c(size(active_weights), size(active_weights)), variance, magnitude, ef, tol
c = fill_unavailable_unheld(covar, active_weights)
variance = quad_form(active_weights, c)
if (variance < 0.0_dp) then
   magnitude = quad_form(abs(active_weights), abs(c))
   ef = (2*size(active_weights) + 1)*epsilon(1.0_dp)
   if (is_finite(magnitude) .and. ef < 1.0_dp) then
      tol = ef/(1.0_dp - ef)*magnitude
      if (variance >= -tol) variance = 0.0_dp
   end if
end if
te = sqrt(variance)
end function compute_tracking_error

real(dp) function compute_tre_at_date(rm, benchmark_weights, portfolio_weights, date) result(te)
! RiskModel.compute_tre_at_date (no groups): ex-ante tracking error sqrt(d' covar d)
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:), portfolio_weights(:)
integer, intent(in) :: date
integer :: k
k = risk_model_date_index(rm, date)
te = compute_tracking_error(clean(portfolio_weights) - clean(benchmark_weights), rm%covar(:, :, k))
end function compute_tre_at_date

pure function clean(w) result(c)
real(dp), intent(in) :: w(:)
real(dp) :: c(size(w))
c = merge(0.0_dp, w, is_nan(w))
end function clean

subroutine group_partition_for(group_data, partition, group_names, lookthrough_matrix, &
   lookthrough_groups)
! RiskModel._align_groups (missing labels become 'Unassigned') or the look-through partition
character(len=*), intent(in) :: group_data(:)
real(dp), allocatable, intent(out) :: partition(:, :)
character(len=group_len), allocatable, intent(out) :: group_names(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
character(len=group_len) :: labels(size(group_data))
if (present(lookthrough_matrix)) then
   call resolve_group_partition(group_data, partition, group_names, lookthrough_matrix, lookthrough_groups)
else
   labels = group_data
   where (len_trim(labels) == 0) labels = UNASSIGNED_GROUP
   call resolve_group_partition(labels, partition, group_names)
end if
end subroutine group_partition_for

function compute_tre_by_group_at_date(rm, benchmark_weights, portfolio_weights, date, &
   group_data, group_names, lookthrough_matrix, lookthrough_groups) result(res)
! RiskModel.compute_tre_at_date with group_data (and optional lookthrough_matrix):
! [total, standalone tracking error of each group]
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:), portfolio_weights(:)
integer, intent(in) :: date
character(len=*), intent(in) :: group_data(:)
character(len=group_len), allocatable, intent(out) :: group_names(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
real(dp), allocatable :: res(:)
real(dp), allocatable :: partition(:, :)
call group_partition_for(group_data, partition, group_names, lookthrough_matrix, lookthrough_groups)
res = compute_tre_by_group_loadings_at_date(rm, benchmark_weights, portfolio_weights, date, partition)
end function compute_tre_by_group_at_date

function compute_tre_by_group_loadings_at_date(rm, benchmark_weights, portfolio_weights, date, &
   group_loadings) result(res)
! RiskModel.compute_tre_by_group_loadings_at_date: [total, sqrt((d*L_g)' covar (d*L_g)) per
! group]; NaN loadings are zero, infinite loadings are rejected
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:), portfolio_weights(:), group_loadings(:, :)
integer, intent(in) :: date
real(dp) :: res(size(group_loadings, 2) + 1)
real(dp) :: d(size(portfolio_weights)), l(size(group_loadings, 1), size(group_loadings, 2))
integer :: k, g
if (any(.not. is_finite(group_loadings) .and. .not. is_nan(group_loadings))) &
   call qis_error('group_loadings contains infinite values')
k = risk_model_date_index(rm, date)
l = merge(0.0_dp, group_loadings, is_nan(group_loadings))
d = clean(portfolio_weights) - clean(benchmark_weights)
res(1) = compute_tracking_error(d, rm%covar(:, :, k))
do g = 1, size(l, 2)
   res(g + 1) = compute_tracking_error(d*l(:, g), rm%covar(:, :, k))
end do
end function compute_tre_by_group_loadings_at_date

function compute_tre_history(rm, benchmark_weights, portfolio_weights, benchmark_dates, &
   portfolio_dates) result(te)
! RiskModel.compute_tre_history (no groups): tracking error on the covariance date grid
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:, :), portfolio_weights(:, :)
integer, intent(in), optional :: benchmark_dates(:), portfolio_dates(:)
real(dp) :: te(size(rm%dates))
real(dp), allocatable :: bh(:, :), ph(:, :)
integer :: k
bh = aligned_weight_history(rm, benchmark_weights, benchmark_dates)
ph = aligned_weight_history(rm, portfolio_weights, portfolio_dates)
do k = 1, size(rm%dates)
   te(k) = compute_tracking_error(ph(k, :) - bh(k, :), rm%covar(:, :, k))
end do
end function compute_tre_history

function compute_tre_by_group_history(rm, benchmark_weights, portfolio_weights, group_data, &
   group_names, benchmark_dates, portfolio_dates, lookthrough_matrix, lookthrough_groups) result(te)
! RiskModel.compute_tre_history with groups: dates x [total, groups]
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:, :), portfolio_weights(:, :)
character(len=*), intent(in) :: group_data(:)
character(len=group_len), allocatable, intent(out) :: group_names(:)
integer, intent(in), optional :: benchmark_dates(:), portfolio_dates(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
real(dp), allocatable :: te(:, :)
real(dp), allocatable :: bh(:, :), ph(:, :), partition(:, :)
integer :: k
call group_partition_for(group_data, partition, group_names, lookthrough_matrix, lookthrough_groups)
bh = aligned_weight_history(rm, benchmark_weights, benchmark_dates)
ph = aligned_weight_history(rm, portfolio_weights, portfolio_dates)
allocate (te(size(rm%dates), size(partition, 2) + 1))
do k = 1, size(rm%dates)
   te(k, :) = compute_tre_by_group_loadings_at_date(rm, bh(k, :), ph(k, :), rm%dates(k), partition)
end do
end function compute_tre_by_group_history

! ---------------------------------------------------------------- exposures and beta

function compute_exposures_at_date(rm, portfolio_weights, date) result(e)
! RiskModel.compute_exposures_at_date: factor exposures B' w
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: portfolio_weights(:)
integer, intent(in) :: date
real(dp), allocatable :: e(:)
integer :: k
if (.not. rm%has_loadings) call qis_error('factor_loadings is required for factor exposure computations')
k = risk_model_date_index(rm, date)
e = matmul(clean(portfolio_weights), rm%factor_loadings(:, :, k))
end function compute_exposures_at_date

function compute_exposures_history(rm, portfolio_weights, portfolio_dates) result(e)
! RiskModel.compute_exposures_history: dates x factors
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: portfolio_weights(:, :)
integer, intent(in), optional :: portfolio_dates(:)
real(dp), allocatable :: e(:, :)
real(dp), allocatable :: ph(:, :)
integer :: k
if (.not. rm%has_loadings) call qis_error('factor_loadings is required for factor exposure computations')
ph = aligned_weight_history(rm, portfolio_weights, portfolio_dates)
allocate (e(size(rm%dates), size(rm%factor_loadings, 2)))
do k = 1, size(rm%dates)
   e(k, :) = matmul(ph(k, :), rm%factor_loadings(:, :, k))
end do
end function compute_exposures_history

real(dp) function compute_benchmark_beta_at_date(rm, benchmark_weights, portfolio_weights, date) &
   result(beta)
! RiskModel.compute_benchmark_beta_at_date: (w_p' covar w_b) / (w_b' covar w_b)
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:), portfolio_weights(:)
integer, intent(in) :: date
real(dp), allocatable :: c(:, :)
real(dp) :: bvar
integer :: k
k = risk_model_date_index(rm, date)
c = fill_unavailable_unheld(rm%covar(:, :, k), clean(benchmark_weights), clean(portfolio_weights))
bvar = quad_form(clean(benchmark_weights), c)
if (.not. (bvar > 0.0_dp) .and. .not. is_nan(bvar)) call qis_error('benchmark variance must be positive')
beta = bilinear_form(clean(portfolio_weights), c, clean(benchmark_weights))/bvar
end function compute_benchmark_beta_at_date

function compute_benchmark_beta_history(rm, benchmark_weights, portfolio_weights, &
   benchmark_dates, portfolio_dates) result(beta)
! RiskModel.compute_benchmark_beta_history: NaN (with a warning) where the benchmark variance
! is nonpositive
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:, :), portfolio_weights(:, :)
integer, intent(in), optional :: benchmark_dates(:), portfolio_dates(:)
real(dp) :: beta(size(rm%dates))
real(dp), allocatable :: bh(:, :), ph(:, :), c(:, :)
real(dp) :: bvar
integer :: k
bh = aligned_weight_history(rm, benchmark_weights, benchmark_dates)
ph = aligned_weight_history(rm, portfolio_weights, portfolio_dates)
do k = 1, size(rm%dates)
   c = fill_unavailable_unheld(rm%covar(:, :, k), bh(k, :), ph(k, :))
   bvar = quad_form(bh(k, :), c)
   if (bvar <= 0.0_dp) then
      beta(k) = nan()
      call qis_warn('benchmark variance is nonpositive; setting benchmark beta to NaN')
   else
      beta(k) = bilinear_form(ph(k, :), c, bh(k, :))/bvar
   end if
end do
end function compute_benchmark_beta_history

function compute_benchmark_beta_loadings_at_date(rm, benchmark_weights, date) result(c_load)
! RiskModel.compute_benchmark_beta_loadings_at_date: covar w_b / (w_b' covar w_b), NaN for
! unavailable assets
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:)
integer, intent(in) :: date
real(dp) :: c_load(size(benchmark_weights))
real(dp), allocatable :: c(:, :)
real(dp) :: bvar, b(size(benchmark_weights))
integer :: k, i
k = risk_model_date_index(rm, date)
b = clean(benchmark_weights)
c = fill_unavailable_unheld(rm%covar(:, :, k), b)
bvar = quad_form(b, c)
if (.not. (bvar > 0.0_dp) .and. .not. is_nan(bvar)) call qis_error('benchmark variance must be positive')
c_load = matmul(c, b)/bvar
do i = 1, size(b)
   if (.not. is_finite(rm%covar(i, i, k))) c_load(i) = nan()
end do
end function compute_benchmark_beta_loadings_at_date

! ---------------------------------------------------------------- factor decomposition

function compute_tre_decomposition_at_date(rm, benchmark_weights, portfolio_weights, date) &
   result(res)
! RiskModel.compute_tre_decomposition_at_date: [tracking_error, factor_te, residual_te] from
! the factor block
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:), portfolio_weights(:)
integer, intent(in) :: date
real(dp) :: res(3)
real(dp), allocatable :: e(:)
real(dp) :: d(size(portfolio_weights)), fvar, rvar
integer :: k
if (.not. rm%has_factor_block) call qis_error('factor_covar and residual_vars are required for decomposition')
k = risk_model_date_index(rm, date)
d = clean(portfolio_weights) - clean(benchmark_weights)
e = matmul(d, rm%factor_loadings(:, :, k))
fvar = quad_form(e, rm%factor_covar(:, :, k))
rvar = dot_product(d**2, rm%residual_vars(:, k))
res = [sqrt(fvar + rvar), sqrt(fvar), sqrt(rvar)]
end function compute_tre_decomposition_at_date

function compute_tre_decomposition_history(rm, benchmark_weights, portfolio_weights, &
   benchmark_dates, portfolio_dates) result(res)
! RiskModel.compute_tre_decomposition_history: dates x [tracking_error, factor_te, residual_te]
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:, :), portfolio_weights(:, :)
integer, intent(in), optional :: benchmark_dates(:), portfolio_dates(:)
real(dp) :: res(size(rm%dates), 3)
real(dp), allocatable :: bh(:, :), ph(:, :)
integer :: k
if (.not. rm%has_factor_block) call qis_error('factor_covar and residual_vars are required for decomposition')
bh = aligned_weight_history(rm, benchmark_weights, benchmark_dates)
ph = aligned_weight_history(rm, portfolio_weights, portfolio_dates)
do k = 1, size(rm%dates)
   res(k, :) = compute_tre_decomposition_at_date(rm, bh(k, :), ph(k, :), rm%dates(k))
end do
end function compute_tre_decomposition_history

function compute_marginal_tre_at_date(rm, benchmark_weights, portfolio_weights, date) result(res)
! RiskModel.compute_marginal_tre_at_date: assets x [mcte] or, with a factor block,
! assets x [mcte, mcte_systematic, mcte_residual]; zeros when TE = 0
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:), portfolio_weights(:)
integer, intent(in) :: date
real(dp), allocatable :: res(:, :)
real(dp), allocatable :: c(:, :), e(:)
real(dp) :: d(size(portfolio_weights)), te
integer :: k
k = risk_model_date_index(rm, date)
d = clean(portfolio_weights) - clean(benchmark_weights)
c = fill_unavailable_unheld(rm%covar(:, :, k), d)
te = compute_tracking_error(d, c)
allocate (res(size(d), merge(3, 1, rm%has_factor_block)))
if (te == 0.0_dp) then
   res = 0.0_dp
   return
end if
res(:, 1) = d*matmul(c, d)/te
if (rm%has_factor_block) then
   e = matmul(d, rm%factor_loadings(:, :, k))
   res(:, 2) = d*matmul(rm%factor_loadings(:, :, k), matmul(rm%factor_covar(:, :, k), e))/te
   res(:, 3) = d*(rm%residual_vars(:, k)*d)/te
end if
end function compute_marginal_tre_at_date

function compute_marginal_tre_by_group_at_date(rm, benchmark_weights, portfolio_weights, date, &
   group_data, group_names, lookthrough_matrix, lookthrough_groups) result(res)
! RiskModel.compute_marginal_tre_at_date with group_data / lookthrough_matrix:
! rows [Total, groups] of the additive Euler columns (NaN propagates)
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: benchmark_weights(:), portfolio_weights(:)
integer, intent(in) :: date
character(len=*), intent(in) :: group_data(:)
character(len=group_len), allocatable, intent(out) :: group_names(:)
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
real(dp), allocatable :: res(:, :)
real(dp), allocatable :: contrib(:, :), partition(:, :)
integer :: j
call group_partition_for(group_data, partition, group_names, lookthrough_matrix, lookthrough_groups)
contrib = compute_marginal_tre_at_date(rm, benchmark_weights, portfolio_weights, date)
allocate (res(size(partition, 2) + 1, size(contrib, 2)))
do j = 1, size(contrib, 2)
   res(1, j) = sum(contrib(:, j))
   res(2:, j) = group_partition_sum(contrib(:, j), partition, skipna=.false.)
end do
end function compute_marginal_tre_by_group_at_date

function compute_factor_group_exposures_at_date(rm, portfolio_weights, date) result(res)
! RiskModel.compute_factor_group_exposures_at_date: families x [exposure_sum, split_bump_exposure]
type(risk_model_t), intent(in) :: rm
real(dp), intent(in) :: portfolio_weights(:)
integer, intent(in) :: date
real(dp), allocatable :: res(:, :)
real(dp), allocatable :: e(:)
integer :: g, ng
e = compute_exposures_at_date(rm, portfolio_weights, date)
ng = 0
if (allocated(rm%factor_groups)) ng = size(rm%factor_groups)
allocate (res(ng, 2))
do g = 1, ng
   res(g, 1) = sum(e(rm%factor_groups(g)%members))
   res(g, 2) = dot_product(e(rm%factor_groups(g)%members), rm%factor_groups(g)%weights)
end do
end function compute_factor_group_exposures_at_date

end module qis_risk_model
