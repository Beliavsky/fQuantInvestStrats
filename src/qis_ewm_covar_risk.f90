! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/ewm_covar_risk.py: EWM portfolio variance from the recursion of
! the asset covariance, instrument and grouped 99% VaR, and the VaR weight limit.
!
! Panels are x(t, n): rows = dates, columns = assets. Group labels are character strings per
! asset; groups are ordered as qis.utils.df_groups.get_group_dict orders them (group_order
! first, then the remaining labels sorted), with an optional leading total column.
! The look-through variants take lookthrough_matrix(n_assets, n_lt_groups) aligned to the
! assets (an all-NaN row = no override, see qis_group_exposures.resolve_group_partition) with
! its group names lookthrough_groups.
module qis_ewm_covar_risk
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_np_ops, only: shift
use qis_dates, only: infer_annualisation_factor
use qis_timeseries, only: tseries
use qis_returns, only: to_returns
use qis_ewm, only: compute_rolling_mean_adj, MEAN_ADJ_NONE, INIT_ZERO, NAN_FFILL
use qis_group_exposures, only: group_len, resolve_group_partition, aggregate_grouped_data
implicit none
private

real(dp), parameter, public :: VAR99 = 2.3263_dp
real(dp), parameter, public :: VAR99_SCALER_BP = VAR99*10000.0_dp
integer, parameter, public :: group_name_len = 64

public :: limit_weights_to_max_var_limit, compute_portfolio_vol, to_recursion_returns, &
   compute_ewm_var_np, compute_portfolio_var_np, compute_portfolio_correlated_var_by_groups, &
   compute_portfolio_independent_var_by_ac, get_group_dict, align_inner

contains

elemental real(dp) function limit_weights_to_max_var_limit(weights, vols, max_var_limit_bp, &
   annualization_factor) result(weights1)
! limit_weights_to_max_var_limit: cap |w| so that the instrument 99% VaR in bp stays within
! max_var_limit_bp (default 25) given annualised vols
real(dp), intent(in) :: weights, vols
real(dp), intent(in), optional :: max_var_limit_bp, annualization_factor
real(dp) :: saf, limit, instrument_var, weight_limit
limit = 25.0_dp
if (present(max_var_limit_bp)) limit = max_var_limit_bp
saf = sqrt(252.0_dp)
if (present(annualization_factor)) saf = sqrt(annualization_factor)
instrument_var = VAR99_SCALER_BP*abs(weights)*vols/saf
weights1 = weights
if (instrument_var > limit) then
   weight_limit = limit/(VAR99_SCALER_BP*vols/saf)
   if (weights > 0.0_dp) then
      weights1 = weight_limit
   else if (weights < 0.0_dp) then
      weights1 = -weight_limit
   end if
end if
end function limit_weights_to_max_var_limit

function to_recursion_returns(returns, span, ewm_lambda, mean_adj_type, init_type, nan_backfill) &
   result(returns_np)
! _to_recursion_returns: non-finite returns set to zero, then the mean removed under
! mean_adj_type (default NONE)
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: mean_adj_type, init_type, nan_backfill
real(dp) :: returns_np(size(returns, 1), size(returns, 2))
integer :: mat, it, nb
real(dp) :: lam
mat = MEAN_ADJ_NONE
if (present(mean_adj_type)) mat = mean_adj_type
it = INIT_ZERO
if (present(init_type)) it = init_type
nb = NAN_FFILL
if (present(nan_backfill)) nb = nan_backfill
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
returns_np = merge(returns, 0.0_dp, is_finite(returns))
if (mat /= MEAN_ADJ_NONE) then
   if (present(span)) then
      returns_np = compute_rolling_mean_adj(returns_np, mean_adj_type=mat, span=span, &
         init_type=it, nan_backfill=nb)
   else
      returns_np = compute_rolling_mean_adj(returns_np, mean_adj_type=mat, ewm_lambda=lam, &
         init_type=it, nan_backfill=nb)
   end if
end if
end function to_recursion_returns

function compute_ewm_var_np(returns, ewm_lambda) result(variances)
! _compute_ewm_var_np: zero-seeded EWM variance of each column; a non-finite update deflates
! the last state
real(dp), intent(in) :: returns(:, :), ewm_lambda
real(dp) :: variances(size(returns, 1), size(returns, 2))
real(dp) :: last_var(size(returns, 2)), v(size(returns, 2))
integer :: i
last_var = 0.0_dp
do i = 1, size(returns, 1)
   v = (1.0_dp - ewm_lambda)*returns(i, :)**2 + ewm_lambda*last_var
   where (.not. is_finite(v)) v = ewm_lambda*last_var
   variances(i, :) = v
   last_var = v
end do
end function compute_ewm_var_np

function compute_portfolio_var_np(returns, weights, span, ewm_lambda, covar0) result(portfolio_var)
! compute_portfolio_var_np: w_t' S_t w_t with S_t the EWM covariance recursion (zero seed or
! covar0; a non-finite entry deflates)
real(dp), intent(in) :: returns(:, :), weights(:, :)
real(dp), intent(in), optional :: span, ewm_lambda, covar0(:, :)
real(dp) :: portfolio_var(size(returns, 1))
real(dp) :: last(size(returns, 2), size(returns, 2)), c(size(returns, 2), size(returns, 2)), &
   w(size(returns, 2))
real(dp) :: lam
integer :: i, j, n
n = size(returns, 2)
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
if (present(span)) lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
if (present(covar0)) then
   last = merge(covar0, 0.0_dp, is_finite(covar0))
else
   last = 0.0_dp
end if
do i = 1, size(returns, 1)
   do j = 1, n
      c(:, j) = (1.0_dp - lam)*returns(i, :)*returns(i, j) + lam*last(:, j)
   end do
   where (.not. is_finite(c)) c = lam*last
   last = c
   w = merge(weights(i, :), 0.0_dp, is_finite(weights(i, :)))
   portfolio_var(i) = dot_product(w, matmul(c, w))
end do
end function compute_portfolio_var_np

function compute_portfolio_vol(returns, weights, span, ewm_lambda, is_return_vol, mean_adj_type, &
   init_type, annualize, annualization_factor, nan_backfill, weight_lag, dates) &
   result(portfolio_vol)
! compute_portfolio_vol: EWM portfolio vol (variance with is_return_vol = .false.) of weights
! lagged by weight_lag (default 1) on aligned returns; annualize uses annualization_factor or
! the factor inferred from dates
real(dp), intent(in) :: returns(:, :), weights(:, :)
real(dp), intent(in), optional :: span, ewm_lambda, annualization_factor
logical, intent(in), optional :: is_return_vol, annualize
integer, intent(in), optional :: mean_adj_type, init_type, nan_backfill, weight_lag, dates(:)
real(dp) :: portfolio_vol(size(returns, 1))
real(dp) :: w(size(weights, 1), size(weights, 2)), rn(size(returns, 1), size(returns, 2))
real(dp) :: lam, af
integer :: wl
wl = 1
if (present(weight_lag)) wl = weight_lag
if (wl < 0) call qis_error("weight_lag must be non-negative")
if (any(shape(returns) /= shape(weights))) call qis_error("compute_portfolio_vol: align inputs")
w = weights
if (wl /= 0) w = shift(w, wl)
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
rn = to_recursion_returns(returns, span, lam, mean_adj_type, init_type, nan_backfill)
w = merge(w, 0.0_dp, is_finite(w))
if (present(span)) lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
portfolio_vol = compute_portfolio_var_np(rn, w, ewm_lambda=lam)
if (present(annualize)) then
   if (annualize) then
      if (present(annualization_factor)) then
         af = annualization_factor
      else if (present(dates)) then
         af = infer_annualisation_factor(dates)
      else
         call qis_warn("in compute_ewm: annualization_factor for np array, default is 1")
         af = 1.0_dp
      end if
      portfolio_vol = af*portfolio_vol
   end if
end if
if (present(is_return_vol)) then
   if (is_return_vol) portfolio_vol = sqrt(portfolio_vol)
else
   portfolio_vol = sqrt(portfolio_vol)
end if
end function compute_portfolio_vol

subroutine align_inner(d1, d2, i1, i2)
! DataFrame.align(join='inner') of two sorted date indices: positions of the common dates
integer, intent(in) :: d1(:), d2(:)
integer, allocatable, intent(out) :: i1(:), i2(:)
integer :: a, b, k
allocate (i1(min(size(d1), size(d2))), i2(min(size(d1), size(d2))))
a = 1; b = 1; k = 0
do while (a <= size(d1) .and. b <= size(d2))
   if (d1(a) == d2(b)) then
      k = k + 1
      i1(k) = a; i2(k) = b
      a = a + 1; b = b + 1
   else if (d1(a) < d2(b)) then
      a = a + 1
   else
      b = b + 1
   end if
end do
i1 = i1(1:k)
i2 = i2(1:k)
end subroutine align_inner

subroutine get_group_dict(group_data, members, group_names, group_order, total_column)
! qis.utils.df_groups.get_group_dict: members(n, ngroups) flags assets of each group; a
! total_column (if given and non-empty) comes first with all assets, then group_order (labels
! present in the data) and the remaining labels sorted
character(len=*), intent(in) :: group_data(:)
logical, allocatable, intent(out) :: members(:, :)
character(len=group_name_len), allocatable, intent(out) :: group_names(:)
character(len=*), intent(in), optional :: group_order(:), total_column
character(len=group_name_len), allocatable :: labels(:), groups(:)
character(len=group_name_len) :: tmp
integer :: i, j, k, off
logical :: tot
allocate (labels(0))
do i = 1, size(group_data)
   if (len_trim(group_data(i)) == 0) call qis_error("group data is nan")
   if (.not. any(labels == group_data(i))) labels = [character(len=group_name_len) :: labels, group_data(i)]
end do
do i = 2, size(labels)  ! np.unique sorts
   tmp = labels(i)
   j = i - 1
   do while (j >= 1)
      if (llt(labels(j), tmp) .or. labels(j) == tmp) exit
      labels(j + 1) = labels(j)
      j = j - 1
   end do
   labels(j + 1) = tmp
end do
tot = .false.
if (present(total_column)) tot = len_trim(total_column) > 0
if (tot) then
   if (any(labels == total_column)) call qis_error("total_column duplicates a group_data label")
end if
allocate (groups(0))
if (present(group_order)) then
   do k = 1, size(group_order)
      if (any(labels == group_order(k)) .and. .not. any(groups == group_order(k))) &
         groups = [character(len=group_name_len) :: groups, group_order(k)]
   end do
end if
do k = 1, size(labels)
   if (.not. any(groups == labels(k))) groups = [character(len=group_name_len) :: groups, labels(k)]
end do
off = merge(1, 0, tot)
allocate (members(size(group_data), size(groups) + off), group_names(size(groups) + off))
if (tot) then
   group_names(1) = total_column
   members(:, 1) = .true.
end if
do k = 1, size(groups)
   group_names(k + off) = groups(k)
   members(:, k + off) = group_data == groups(k)
end do
end subroutine get_group_dict

subroutine compute_portfolio_correlated_var_by_groups(prices, weight_dates, weights, var_dates, &
   portfolio_vars, var_names, group_data, group_order, total_column, freq, vol_span, &
   mean_adj_type, start_date, end_date, lookthrough_matrix, lookthrough_groups)
! compute_portfolio_correlated_var_by_groups: 99% VaR (VAR99 x EWM vol, no lag, not
! annualised) of each group's sub-portfolio on the log returns at freq (default 'B'), with
! the total first (total_column default 'Total'; '' = None). Without group_data the single
! column is 'Total VAR'. start_date / end_date restrict the output dates (time_period).
! With lookthrough_matrix the sleeves are those of split_grouped_data: the total (all weights)
! first, then every partition group with the weights of its members scaled by their
! fractions, each on the original instrument returns (an empty sleeve has zero VaR)
type(tseries), intent(in) :: prices
integer, intent(in) :: weight_dates(:)
real(dp), intent(in) :: weights(:, :)
integer, allocatable, intent(out) :: var_dates(:)
real(dp), allocatable, intent(out) :: portfolio_vars(:, :)
character(len=group_name_len), allocatable, intent(out) :: var_names(:)
character(len=*), intent(in), optional :: group_data(:), group_order(:), total_column, freq
real(dp), intent(in), optional :: vol_span
integer, intent(in), optional :: mean_adj_type, start_date, end_date
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
type(tseries) :: returns
integer, allocatable :: i1(:), i2(:), cols(:)
logical, allocatable :: members(:, :)
real(dp), allocatable :: r(:, :), w(:, :), partition(:, :), fractions(:, :), wg(:, :)
character(len=group_len), allocatable :: lt_names(:), go(:)
character(len=:), allocatable :: fr, tc
real(dp) :: vs
integer :: g, j, off
fr = 'B'
if (present(freq)) fr = freq
tc = 'Total'
if (present(total_column)) tc = total_column
vs = 33.0_dp
if (present(vol_span)) vs = vol_span
returns = to_returns(prices, freq=fr, is_log_returns=.true.)
call align_inner(weight_dates, returns%dates, i1, i2)
w = weights(i1, :)
r = returns%x(i2, :)
var_dates = returns%dates(i2)
if (present(lookthrough_matrix)) then
   if (present(group_order)) go = group_order  ! resolve_group_partition needs group_len labels
   call resolve_group_partition(group_data, partition, lt_names, lookthrough_matrix, &
      lookthrough_groups, go)
   if (len_trim(tc) > 0) then
      if (any(lt_names == tc)) call qis_error('Total label cannot also be a reporting group')
   end if
   off = merge(1, 0, len_trim(tc) > 0)
   allocate (members(size(w, 2), size(lt_names) + off), var_names(size(lt_names) + off), &
      fractions(size(w, 2), size(lt_names) + off))
   if (off == 1) then
      var_names(1) = tc
      members(:, 1) = .true.
      fractions(:, 1) = 1.0_dp
   end if
   do g = 1, size(lt_names)
      var_names(g + off) = lt_names(g)
      members(:, g + off) = partition(:, g) /= 0.0_dp
      fractions(:, g + off) = partition(:, g)
   end do
   allocate (portfolio_vars(size(var_dates), size(var_names)))
   do g = 1, size(var_names)
      cols = pack([(j, j=1, size(w, 2))], members(:, g))
      if (size(cols) == 0) then
         portfolio_vars(:, g) = 0.0_dp
         cycle
      end if
      wg = w(:, cols)
      do j = 1, size(cols)
         wg(:, j) = wg(:, j)*fractions(cols(j), g)
      end do
      portfolio_vars(:, g) = VAR99*compute_portfolio_vol(r(:, cols), wg, span=vs, &
         mean_adj_type=mean_adj_type, annualize=.false., weight_lag=0)
   end do
   call restrict_dates(var_dates, portfolio_vars, start_date, end_date)
   return
else if (present(group_data)) then
   call get_group_dict(group_data, members, var_names, group_order, tc)
else
   allocate (members(size(w, 2), 1), var_names(1))
   members = .true.
   var_names(1) = 'Total VAR'
end if
allocate (portfolio_vars(size(var_dates), size(var_names)))
do g = 1, size(var_names)
   cols = pack([(j, j=1, size(w, 2))], members(:, g))
   if (size(cols) == 0) then
      portfolio_vars(:, g) = 0.0_dp
      cycle
   end if
   portfolio_vars(:, g) = VAR99*compute_portfolio_vol(r(:, cols), w(:, cols), span=vs, &
      mean_adj_type=mean_adj_type, annualize=.false., weight_lag=0)
end do
call restrict_dates(var_dates, portfolio_vars, start_date, end_date)
end subroutine compute_portfolio_correlated_var_by_groups

subroutine restrict_dates(dates, x, start_date, end_date)
! TimePeriod.locate on the rows
integer, allocatable, intent(inout) :: dates(:)
real(dp), allocatable, intent(inout) :: x(:, :)
integer, intent(in), optional :: start_date, end_date
logical, allocatable :: keep(:)
integer, allocatable :: rows(:)
integer :: i
keep = [(.true., i=1, size(dates))]
if (present(start_date)) keep = keep .and. dates >= start_date
if (present(end_date)) keep = keep .and. dates <= end_date
if (all(keep)) return
rows = pack([(i, i=1, size(dates))], keep)
dates = dates(rows)
x = x(rows, :)
end subroutine restrict_dates

subroutine compute_portfolio_independent_var_by_ac(prices, weight_dates, weights, var_dates, &
   instrument_vars, ac_vars, ac_names, group_data, group_order, total_column, freq, vol_span, &
   mean_adj_type, start_date, end_date, lookthrough_matrix, lookthrough_groups)
! compute_portfolio_independent_var_by_ac: instrument 99% VaR VAR99 sigma_i |w_i| from EWM
! variances (span vol_span, default 33; vol_span <= 0 means None, lambda 0.94) of log returns at freq (default 'B'), and its
! nansum by group with the total first (total_column default 'Total'; '' = None); without
! group_data ac_vars is the row nansum (one column, ac_names absent). With lookthrough_matrix
! (aggregate_grouped_data) the groups are the resolve_group_partition columns of the NaN-zeroed
! instrument VaRs, after the total row nansum (when total_column is non-empty)
type(tseries), intent(in) :: prices
integer, intent(in) :: weight_dates(:)
real(dp), intent(in) :: weights(:, :)
integer, allocatable, intent(out) :: var_dates(:)
real(dp), allocatable, intent(out) :: instrument_vars(:, :), ac_vars(:, :)
character(len=group_name_len), allocatable, intent(out) :: ac_names(:)
character(len=*), intent(in), optional :: group_data(:), group_order(:), total_column, freq
real(dp), intent(in), optional :: vol_span
integer, intent(in), optional :: mean_adj_type, start_date, end_date
real(dp), intent(in), optional :: lookthrough_matrix(:, :)
character(len=*), intent(in), optional :: lookthrough_groups(:)
type(tseries) :: returns
integer, allocatable :: i1(:), i2(:), d2(:)
logical, allocatable :: members(:, :)
real(dp), allocatable :: rn(:, :), fin(:, :), partition(:, :)
character(len=group_len), allocatable :: lt_names(:), go(:)
character(len=:), allocatable :: fr, tc
real(dp) :: lam, vs
integer :: g, i
fr = 'B'
if (present(freq)) fr = freq
tc = 'Total'
if (present(total_column)) tc = total_column
vs = 33.0_dp
if (present(vol_span)) vs = vol_span
lam = 0.94_dp
if (vs > 0.0_dp) lam = 1.0_dp - 2.0_dp/(vs + 1.0_dp)
returns = to_returns(prices, freq=fr, is_log_returns=.true.)
call align_inner(weight_dates, returns%dates, i1, i2)
var_dates = returns%dates(i2)
if (vs > 0.0_dp) then
   rn = to_recursion_returns(returns%x(i2, :), span=vs, ewm_lambda=lam, &
      mean_adj_type=mean_adj_type)
else
   rn = to_recursion_returns(returns%x(i2, :), ewm_lambda=lam, mean_adj_type=mean_adj_type)
end if
instrument_vars = VAR99*sqrt(compute_ewm_var_np(rn, lam))*abs(weights(i1, :))
fin = merge(instrument_vars, 0.0_dp, is_finite(instrument_vars))
if (present(lookthrough_matrix)) then
   if (present(group_order)) go = group_order  ! resolve_group_partition needs group_len labels
   call resolve_group_partition(group_data, partition, lt_names, lookthrough_matrix, &
      lookthrough_groups, go)
   if (len_trim(tc) > 0) then
      if (any(lt_names == tc)) call qis_error('Total label cannot also be a reporting group')
      ac_vars = aggregate_grouped_data(instrument_vars, partition, add_total=.true.)
      ac_names = [character(len=group_name_len) :: tc, lt_names]
   else
      ac_vars = aggregate_grouped_data(instrument_vars, partition, add_total=.false.)
      ac_names = [character(len=group_name_len) :: lt_names]
   end if
else if (present(group_data)) then
   call get_group_dict(group_data, members, ac_names, group_order, tc)
   allocate (ac_vars(size(var_dates), size(ac_names)))
   do g = 1, size(ac_names)
      do i = 1, size(var_dates)
         ac_vars(i, g) = sum(fin(i, :), mask=members(:, g))
      end do
   end do
else
   allocate (ac_vars(size(var_dates), 1), ac_names(0))
   do i = 1, size(var_dates)
      ac_vars(i, 1) = sum(fin(i, :))
   end do
end if
d2 = var_dates
call restrict_dates(var_dates, instrument_vars, start_date, end_date)
call restrict_dates(d2, ac_vars, start_date, end_date)
end subroutine compute_portfolio_independent_var_by_ac

end module qis_ewm_covar_risk
