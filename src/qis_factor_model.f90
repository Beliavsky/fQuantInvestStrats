! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/factor_model.py (LinearModel: factor loadings, exposures,
! attribution, alpha, EWM R^2, residual correlations, factor risk contributions, beta
! attribution) and qis/portfolio/risk/ewm_factor_model.py (EwmLinearModel.fit, portfolio EWM
! benchmark betas and beta/alpha attribution, estimate_ewm_factor_model).
!
! Factors x(t, nx) and assets y(t, ny) share the dates of the model. Loadings are the tensor
! loadings(t_l, nx, ny) on loading_dates (the Python dict factor -> dates x assets);
! x_covars(nc, nx, nx) on x_covar_dates; residual_vars(t_r, ny) on residual_dates. Weight panels
! are w(t_w, ny) on their own sorted dates with the assets of y (union of labels not modelled).
module qis_factor_model
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_np_ops, only: shift, ffill
use qis_dates, only: searchsorted_right
use qis_timeseries, only: tseries, reindex_ffill, ts_new
use qis_returns, only: to_returns
use qis_ewm, only: compute_ewm, compute_ewm_covar, compute_rolling_mean_adj, &
   compute_ewm_xy_beta_tensor, MEAN_ADJ_NONE, MEAN_ADJ_EWMA, INIT_X0
implicit none
private

type, public :: linear_model_t
   ! LinearModel / EwmLinearModel
   integer, allocatable :: dates(:)              ! index of x and y
   real(dp), allocatable :: x(:, :)              ! factors (t, nx)
   real(dp), allocatable :: y(:, :)              ! assets (t, ny)
   integer, allocatable :: loading_dates(:)
   real(dp), allocatable :: loadings(:, :, :)    ! (t_l, nx, ny)
   integer, allocatable :: x_covar_dates(:)
   real(dp), allocatable :: x_covars(:, :, :)    ! (nc, nx, nx)
   integer, allocatable :: residual_dates(:)
   real(dp), allocatable :: residual_vars(:, :)  ! (t_r, ny)
end type linear_model_t

public :: linear_model_new, find_upto_index, held_weighted_sum, get_factor1_loadings, &
   get_factor_loadings, get_loadings_at_date, compute_agg_factor_exposures, &
   get_asset_factor_betas, get_asset_factor_attribution, get_factor_alpha, get_model_ewm_r2, &
   get_model_residuals_corrs, compute_factor_risk_contribution, compute_active_factor_risk, &
   compute_benchmarks_beta_attribution_from_prices, &
   compute_benchmarks_beta_attribution_from_returns, ewm_linear_model_fit, &
   aggregate_available_benchmark_betas, compute_portfolio_ewm_benchmark_betas, &
   compute_portfolio_benchmark_ewm_beta_alpha_attribution, estimate_ewm_factor_model, &
   pandas_ewm_mean

contains

! ---------------------------------------------------------------- helpers

pure integer function find_upto_index(index, date) result(k)
! find_upto_date_from_datetime_index: position of the last index date <= date (0 = None)
integer, intent(in) :: index(:), date
k = searchsorted_right(index, date)
end function find_upto_index

function held_weighted_sum(values, weights) result(total)
! _held_weighted_sum for panels: per row, sum over held assets (w /= 0 after NaN -> 0) of
! value * w, NaN if a held value is NaN; NaN for a row whose weights are all NaN
real(dp), intent(in) :: values(:, :), weights(:, :)
real(dp) :: total(size(values, 1))
integer :: i
do i = 1, size(values, 1)
   if (all(is_nan(weights(i, :)))) then
      total(i) = nan()
   else
      total(i) = held_sum_vec(values(i, :), weights(i, :))
   end if
end do
end function held_weighted_sum

real(dp) function held_sum_vec(values, weights) result(total)
! _held_weighted_sum for a weight Series: sum over held assets, NaN if a held value is NaN
real(dp), intent(in) :: values(:), weights(:)
integer :: j
total = 0.0_dp
do j = 1, size(values)
   if (is_nan(weights(j))) cycle
   if (weights(j) == 0.0_dp) cycle
   total = total + values(j)*weights(j)
end do
end function held_sum_vec

function linear_model_new(dates, x, y, loading_dates, loadings, x_covar_dates, x_covars, &
   residual_dates, residual_vars) result(m)
! LinearModel(x, y, loadings, x_covars, residual_vars)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :), y(:, :)
integer, intent(in), optional :: loading_dates(:), x_covar_dates(:), residual_dates(:)
real(dp), intent(in), optional :: loadings(:, :, :), x_covars(:, :, :), residual_vars(:, :)
type(linear_model_t) :: m
if (size(x, 1) /= size(dates) .or. size(y, 1) /= size(dates)) &
   call qis_error("linear_model_new: x and y must have one row per date")
m%dates = dates
m%x = x
m%y = y
if (present(loadings)) then
   if (size(loadings, 2) /= size(x, 2)) call qis_error("loadings must have one entry per factor")
   m%loadings = loadings
   if (present(loading_dates)) then
      m%loading_dates = loading_dates
   else
      m%loading_dates = dates
   end if
end if
if (present(x_covars)) then
   m%x_covars = x_covars
   m%x_covar_dates = x_covar_dates
end if
if (present(residual_vars)) then
   m%residual_vars = residual_vars
   m%residual_dates = residual_dates
end if
end function linear_model_new

function get_factor1_loadings(m) result(l)
! LinearModel.get_factor1_loadings
type(linear_model_t), intent(in) :: m
real(dp) :: l(size(m%loadings, 1), size(m%loadings, 3))
l = m%loadings(:, 1, :)
end function get_factor1_loadings

function get_factor_loadings(m, factor) result(l)
! LinearModel.get_factor_loadings (factor is the index of the factor)
type(linear_model_t), intent(in) :: m
integer, intent(in) :: factor
real(dp) :: l(size(m%loadings, 1), size(m%loadings, 3))
l = m%loadings(:, factor, :)
end function get_factor_loadings

function get_loadings_at_date(m, date) result(betas)
! LinearModel.get_loadings_at_date: loadings (nx, ny) at the last loading date <= date
type(linear_model_t), intent(in) :: m
integer, intent(in) :: date
real(dp) :: betas(size(m%loadings, 2), size(m%loadings, 3))
integer :: k
if (.not. allocated(m%loadings)) call qis_error("loadings are not available; fit the model or supply them")
k = find_upto_index(m%loading_dates, date)
if (k < 1) call qis_error("get_loadings_at_date: date before the first loading date")
betas = m%loadings(k, :, :)
end function get_loadings_at_date

function compute_agg_factor_exposures(m, weight_dates, weights) result(exposures)
! LinearModel.compute_agg_factor_exposures: held-weighted loadings with the weights forward
! filled onto the loading dates, shape (t_l, nx)
type(linear_model_t), intent(in) :: m
integer, intent(in) :: weight_dates(:)
real(dp), intent(in) :: weights(:, :)
real(dp) :: exposures(size(m%loadings, 1), size(m%loadings, 2))
real(dp) :: w(size(m%loadings, 1), size(weights, 2))
integer :: f
w = reindex_ffill(weight_dates, weights, m%loading_dates)
do f = 1, size(m%loadings, 2)
   exposures(:, f) = held_weighted_sum(m%loadings(:, f, :), w)
end do
end function compute_agg_factor_exposures

function get_asset_factor_betas(m, asset) result(exps)
! LinearModel.get_asset_factor_betas: loadings of one asset (default the first), (t_l, nx)
type(linear_model_t), intent(in) :: m
integer, intent(in), optional :: asset
real(dp) :: exps(size(m%loadings, 1), size(m%loadings, 2))
integer :: a
a = 1
if (present(asset)) a = asset
exps = m%loadings(:, :, a)
end function get_asset_factor_betas

function get_asset_factor_attribution(m, asset, add_total) result(attribution)
! LinearModel.get_asset_factor_attribution: x_t times the asset's lagged betas, with the
! total (NaN-propagating sum) as the first column when add_total (default)
type(linear_model_t), intent(in) :: m
integer, intent(in), optional :: asset
logical, intent(in), optional :: add_total
real(dp), allocatable :: attribution(:, :)
real(dp), allocatable :: a(:, :)
logical :: tot
integer :: i
tot = .true.
if (present(add_total)) tot = add_total
a = m%x*shift(get_asset_factor_betas(m, asset), 1)
if (tot) then
   allocate (attribution(size(a, 1), size(a, 2) + 1))
   do i = 1, size(a, 1)
      attribution(i, 1) = sum(a(i, :))
   end do
   attribution(:, 2:) = a
else
   attribution = a
end if
end function get_asset_factor_attribution

function loadings_on_dates(m, dates, f) result(l)
! loadings[factor].reindex(index=dates).ffill()
type(linear_model_t), intent(in) :: m
integer, intent(in) :: dates(:), f
real(dp) :: l(size(dates), size(m%loadings, 3))
integer :: i, k
l = nan()
do i = 1, size(dates)
   k = find_upto_index(m%loading_dates, dates(i))
   if (k >= 1) then
      if (m%loading_dates(k) == dates(i)) l(i, :) = m%loadings(k, f, :)
   end if
end do
l = ffill(l)
end function loadings_on_dates

subroutine get_factor_alpha(m, factor_alpha, explained_returns, x, y, lag, span)
! LinearModel.get_factor_alpha: y minus the returns explained by the (lag-shifted, default 1)
! loadings; with span the alpha is EWM-smoothed. x and y default to the model's (on its dates)
type(linear_model_t), intent(in) :: m
real(dp), allocatable, intent(out) :: factor_alpha(:, :), explained_returns(:, :)
real(dp), intent(in), optional :: x(:, :), y(:, :)
integer, intent(in), optional :: lag
real(dp), intent(in), optional :: span
real(dp), allocatable :: xx(:, :), yy(:, :), b(:, :)
integer :: lg, f, j
lg = 1
if (present(lag)) lg = lag
if (present(x)) then
   xx = x
else
   xx = m%x
end if
if (present(y)) then
   yy = y
else
   yy = m%y
end if
allocate (explained_returns(size(yy, 1), size(yy, 2)))
explained_returns = 0.0_dp
do f = 1, size(xx, 2)
   b = loadings_on_dates(m, m%dates, f)
   if (lg /= 0) b = shift(b, lg)
   do j = 1, size(yy, 2)
      explained_returns(:, j) = explained_returns(:, j) + b(:, j)*xx(:, f)
   end do
end do
factor_alpha = yy - explained_returns
if (present(span)) factor_alpha = compute_ewm(factor_alpha, span=span)
end subroutine get_factor_alpha

function pandas_ewm_mean(x, span) result(y)
! DataFrame.ewm(span=span, adjust=True, ignore_na=True).mean(), column by column
real(dp), intent(in) :: x(:, :), span
real(dp) :: y(size(x, 1), size(x, 2))
real(dp) :: alpha, old_wt_factor, weighted, old_wt, cur
integer :: i, j, nobs
logical :: is_obs
alpha = 2.0_dp/(span + 1.0_dp)
old_wt_factor = 1.0_dp - alpha
do j = 1, size(x, 2)
   weighted = x(1, j)
   is_obs = .not. is_nan(weighted)
   nobs = merge(1, 0, is_obs)
   y(1, j) = merge(weighted, nan(), nobs >= 1)
   old_wt = 1.0_dp
   do i = 2, size(x, 1)
      cur = x(i, j)
      is_obs = .not. is_nan(cur)
      if (is_obs) nobs = nobs + 1
      if (.not. is_nan(weighted)) then
         if (is_obs) then
            old_wt = old_wt*old_wt_factor
            if (weighted /= cur) then
               weighted = (old_wt*weighted + cur)/(old_wt + 1.0_dp)
            end if
            old_wt = old_wt + 1.0_dp
         end if
      else if (is_obs) then
         weighted = cur
      end if
      y(i, j) = merge(weighted, nan(), nobs >= 1)
   end do
end do
end function pandas_ewm_mean

function get_model_ewm_r2(m, span, lag) result(r_2)
! LinearModel.get_model_ewm_r2: 1 - EWM(residual^2) / EWM(y^2) over the jointly observed
! dates (span default 52, lag default 0), clipped to [0, 1]
type(linear_model_t), intent(in) :: m
real(dp), intent(in), optional :: span
integer, intent(in), optional :: lag
real(dp), allocatable :: r_2(:, :)
real(dp), allocatable :: res(:, :), expl(:, :), r2(:, :), y2(:, :)
logical, allocatable :: joint(:, :)
real(dp) :: sp
integer :: lg
sp = 52.0_dp
if (present(span)) sp = span
lg = 0
if (present(lag)) lg = lag
call get_factor_alpha(m, res, expl, lag=lg)
joint = .not. is_nan(res) .and. .not. is_nan(m%y)
r2 = merge(res**2, nan(), joint)
y2 = merge(m%y**2, nan(), joint)
r_2 = 1.0_dp - pandas_ewm_mean(r2, sp)/pandas_ewm_mean(y2, sp)
where (.not. is_nan(r_2)) r_2 = max(0.0_dp, min(1.0_dp, r_2))
end function get_model_ewm_r2

subroutine get_model_residuals_corrs(m, corr, avg_corr, span)
! LinearModel.get_model_residuals_corrs: EWM correlation (span default 52) of the residuals
! at the last date and each asset's mean off-diagonal correlation
type(linear_model_t), intent(in) :: m
real(dp), intent(out) :: corr(:, :), avg_corr(:)
real(dp), intent(in), optional :: span
real(dp), allocatable :: res(:, :), expl(:, :)
real(dp) :: sp
integer :: i, j, c
sp = 52.0_dp
if (present(span)) sp = span
call get_factor_alpha(m, res, expl, lag=0)
corr = compute_ewm_covar(res, span=sp, is_corr=.true.)
do i = 1, size(corr, 1)
   c = 0
   avg_corr(i) = 0.0_dp
   do j = 1, size(corr, 2)
      if (j == i .or. is_nan(corr(i, j))) cycle
      c = c + 1
      avg_corr(i) = avg_corr(i) + corr(i, j)
   end do
   if (c > 0) then
      avg_corr(i) = avg_corr(i)/c
   else
      avg_corr(i) = nan()
   end if
end do
end subroutine get_model_residuals_corrs

subroutine compute_factor_risk_contribution(m, weight_dates, weights, factor_rcs_ratios, &
   factor_risk_contrib_idio, factor_risk_contrib, portfolio_var)
! LinearModel.compute_factor_risk_contribution at each x_covar date: factor variance shares of
! the systematic variance (nc, nx), of the total variance with the idiosyncratic share last
! (nc, nx+1), their normalisation to sum one (nc, nx+1), and [systematic, idiosyncratic]
! variances (nc, 2)
type(linear_model_t), intent(in) :: m
integer, intent(in) :: weight_dates(:)
real(dp), intent(in) :: weights(:, :)
real(dp), allocatable, intent(out) :: factor_rcs_ratios(:, :), factor_risk_contrib_idio(:, :), &
   factor_risk_contrib(:, :), portfolio_var(:, :)
real(dp), allocatable :: w(:), betas(:, :), rv(:), e(:), fcov(:, :), marginal(:), fv(:)
real(dp) :: pvf, pvi, ptot, s
integer :: nc, nx, k, kw, kr, f, c
if (.not. allocated(m%x_covars)) call qis_error("self.x_covars must be provided")
if (.not. allocated(m%residual_vars)) call qis_error("self.residual_vars must be provided")
nc = size(m%x_covar_dates)
nx = size(m%x_covars, 2)
allocate (factor_risk_contrib(nc, nx), factor_risk_contrib_idio(nc, nx + 1), &
   factor_rcs_ratios(nc, nx + 1), portfolio_var(nc, 2), e(nx))
do k = 1, nc
   kw = find_upto_index(weight_dates, m%x_covar_dates(k))
   if (kw < 1) call qis_error("compute_factor_risk_contribution: no weights up to the date")
   w = merge(0.0_dp, weights(kw, :), is_nan(weights(kw, :)))
   betas = get_loadings_at_date(m, m%x_covar_dates(k))
   kr = find_upto_index(m%residual_dates, m%x_covar_dates(k))
   if (kr < 1) then
      rv = [(nan(), f=1, size(w))]
   else
      rv = m%residual_vars(kr, :)
   end if
   do f = 1, nx
      e(f) = held_sum_vec(betas(f, :), w)
   end do
   fcov = m%x_covars(k, :, :)
   marginal = matmul(fcov, e)
   pvf = dot_product(e, marginal)
   pvi = held_sum_vec(rv, w**2)
   ptot = pvf + pvi
   fv = e*marginal
   if (pvf > 0.0_dp) then
      factor_risk_contrib(k, :) = fv/pvf
   else
      factor_risk_contrib(k, :) = nan()
   end if
   portfolio_var(k, :) = [pvf, pvi]
   if (ptot > 0.0_dp) then
      factor_risk_contrib_idio(k, 1:nx) = fv/ptot
      factor_risk_contrib_idio(k, nx + 1) = pvi/ptot
   else
      factor_risk_contrib_idio(k, :) = nan()
   end if
   c = count(.not. is_nan(factor_risk_contrib_idio(k, :)))
   s = sum(factor_risk_contrib_idio(k, :), mask=.not. is_nan(factor_risk_contrib_idio(k, :)))
   if (c > 0) then
      factor_rcs_ratios(k, :) = factor_risk_contrib_idio(k, :)/s
   else
      factor_rcs_ratios(k, :) = nan()
   end if
end do
end subroutine compute_factor_risk_contribution

subroutine compute_active_factor_risk(m, weight_dates, portfolio_weights, benchmark_weights, &
   out_dates, portfolio_exposures, benchmark_exposures, active_exposures, &
   factor_marginal_risks, factor_risk_contributions, factor_risk_contributions_rc)
! LinearModel.compute_active_factor_risk (deprecated in Python): portfolio, benchmark and active
! factor exposures B'w, marginal risks 2 F a and contributions at the x_covar dates that have
! weights; NaN weights and loadings count as zero
type(linear_model_t), intent(in) :: m
integer, intent(in) :: weight_dates(:)
real(dp), intent(in) :: portfolio_weights(:, :), benchmark_weights(:, :)
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: portfolio_exposures(:, :), benchmark_exposures(:, :), &
   active_exposures(:, :), factor_marginal_risks(:, :), factor_risk_contributions(:, :), &
   factor_risk_contributions_rc(:, :)
real(dp), allocatable :: betas(:, :), pw(:), bw(:)
integer, allocatable :: idx(:)
integer :: nc, nx, k, kw, q
real(dp) :: s
call qis_warn("LinearModel.compute_active_factor_risk is deprecated")
if (.not. allocated(m%x_covars)) call qis_error("self.x_covars must be provided")
if (.not. allocated(m%residual_vars)) call qis_error("self.residual_vars must be provided")
nc = size(m%x_covar_dates)
nx = size(m%x_covars, 2)
allocate (idx(nc))
q = 0
do k = 1, nc
   if (find_upto_index(weight_dates, m%x_covar_dates(k)) >= 1) then
      q = q + 1
      idx(q) = k
   end if
end do
out_dates = m%x_covar_dates(idx(1:q))
allocate (portfolio_exposures(q, nx), benchmark_exposures(q, nx), active_exposures(q, nx), &
   factor_marginal_risks(q, nx), factor_risk_contributions(q, nx), &
   factor_risk_contributions_rc(q, nx))
do k = 1, q
   kw = find_upto_index(weight_dates, out_dates(k))
   pw = merge(0.0_dp, portfolio_weights(kw, :), is_nan(portfolio_weights(kw, :)))
   bw = merge(0.0_dp, benchmark_weights(kw, :), is_nan(benchmark_weights(kw, :)))
   betas = get_loadings_at_date(m, out_dates(k))
   betas = merge(0.0_dp, betas, is_nan(betas))
   portfolio_exposures(k, :) = matmul(betas, pw)
   benchmark_exposures(k, :) = matmul(betas, bw)
   active_exposures(k, :) = portfolio_exposures(k, :) - benchmark_exposures(k, :)
   factor_marginal_risks(k, :) = 2.0_dp*matmul(m%x_covars(idx(k), :, :), active_exposures(k, :))
   factor_risk_contributions(k, :) = factor_marginal_risks(k, :)*active_exposures(k, :)
   s = sum(factor_risk_contributions(k, :), mask=.not. is_nan(factor_risk_contributions(k, :)))
   factor_risk_contributions_rc(k, :) = factor_risk_contributions(k, :)/s
   where (is_nan(factor_risk_contributions_rc(k, :))) factor_risk_contributions_rc(k, :) = 0.0_dp
end do
end subroutine compute_active_factor_risk

function compute_benchmarks_beta_attribution_from_prices(portfolio_nav, benchmark_prices, &
   portfolio_benchmark_betas) result(joint_attrib)
! compute_benchmarks_beta_attribution_from_prices: on the grid of the betas, attribution
! beta_{t-1} x_t of the benchmark returns and the residual (alpha) of the nav returns as the
! last column; inputs are already on the beta grid
real(dp), intent(in) :: portfolio_nav(:), benchmark_prices(:, :), portfolio_benchmark_betas(:, :)
real(dp) :: joint_attrib(size(benchmark_prices, 1), size(benchmark_prices, 2) + 1)
real(dp) :: x(size(benchmark_prices, 1), size(benchmark_prices, 2)), p(size(benchmark_prices, 1), &
   size(benchmark_prices, 2)), total(size(portfolio_nav))
integer :: i, t, nb
t = size(portfolio_nav)
nb = size(benchmark_prices, 2)
p = ffill(benchmark_prices)
x = nan()
x(2:t, :) = p(2:t, :)/p(1:t - 1, :) - 1.0_dp
total = nan()
total(2:t) = portfolio_nav(2:t)/portfolio_nav(1:t - 1) - 1.0_dp
joint_attrib(:, 1:nb) = shift(portfolio_benchmark_betas, 1)*x
do i = 1, t
   joint_attrib(i, nb + 1) = total(i) - sum(joint_attrib(i, 1:nb))
end do
end function compute_benchmarks_beta_attribution_from_prices

function compute_benchmarks_beta_attribution_from_returns(portfolio_returns, benchmark_returns, &
   portfolio_benchmark_betas, add_total) result(joint_attrib)
! compute_benchmarks_beta_attribution_from_returns: beta_{t-1} x_t per benchmark and the
! residual last; with add_total (total_name given) the portfolio returns come first
real(dp), intent(in) :: portfolio_returns(:), benchmark_returns(:, :), &
   portfolio_benchmark_betas(:, :)
logical, intent(in), optional :: add_total
real(dp), allocatable :: joint_attrib(:, :)
real(dp), allocatable :: xa(:, :)
integer :: i, nb, off
logical :: tot
tot = .false.
if (present(add_total)) tot = add_total
off = merge(1, 0, tot)
nb = size(benchmark_returns, 2)
xa = shift(portfolio_benchmark_betas, 1)*benchmark_returns
allocate (joint_attrib(size(portfolio_returns), nb + 1 + off))
if (tot) joint_attrib(:, 1) = portfolio_returns
joint_attrib(:, off + 1:off + nb) = xa
do i = 1, size(portfolio_returns)
   joint_attrib(i, off + nb + 1) = portfolio_returns(i) - sum(xa(i, :))
end do
end function compute_benchmarks_beta_attribution_from_returns

! ---------------------------------------------------------------- EwmLinearModel

subroutine ewm_linear_model_fit(m, span, ewm_lambda, is_x_correlated, mean_adj_type, init_type, &
   warmup_period)
! EwmLinearModel.fit: loadings from the EWM cross product of x and y and the EWM covariance of
! x (zero seeds), after removing the mean under mean_adj_type (default NONE). span default 31
! (span <= 0 means None and uses ewm_lambda, default 0.94); warmup_period default 20
type(linear_model_t), intent(inout) :: m
real(dp), intent(in), optional :: span, ewm_lambda
logical, intent(in), optional :: is_x_correlated
integer, intent(in), optional :: mean_adj_type, init_type, warmup_period
real(dp), allocatable :: x(:, :), y(:, :)
real(dp) :: lam
integer :: mat, it, wp
logical :: cx
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
if (present(span)) then
   if (span > 0.0_dp) lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
else
   lam = 1.0_dp - 2.0_dp/(31.0_dp + 1.0_dp)
end if
mat = MEAN_ADJ_NONE
if (present(mean_adj_type)) mat = mean_adj_type
it = INIT_X0
if (present(init_type)) it = init_type
wp = 20
if (present(warmup_period)) wp = warmup_period
cx = .true.
if (present(is_x_correlated)) cx = is_x_correlated
x = m%x
y = m%y
if (mat /= MEAN_ADJ_NONE) then
   x = compute_rolling_mean_adj(x, mean_adj_type=mat, ewm_lambda=lam, init_type=it)
   y = compute_rolling_mean_adj(y, mean_adj_type=mat, ewm_lambda=lam, init_type=it)
end if
m%loadings = compute_ewm_xy_beta_tensor(x, y, ewm_lambda=lam, is_x_correlated=cx, &
   warmup_period=wp)
m%loading_dates = m%dates
end subroutine ewm_linear_model_fit

function aggregate_available_benchmark_betas(loading_dates, loadings, weight_dates, weights) &
   result(exposures)
! _aggregate_available_benchmark_betas: per factor and date, sum of the finite loadings of the
! held assets times their weights (forward filled onto the loading dates); zero when nothing
! is held, NaN without a portfolio or when no held asset has a loading (the coverage warning
! is not reproduced)
integer, intent(in) :: loading_dates(:), weight_dates(:)
real(dp), intent(in) :: loadings(:, :, :), weights(:, :)
real(dp) :: exposures(size(loadings, 1), size(loadings, 2))
real(dp) :: w(size(loadings, 1), size(weights, 2))
integer :: i, f, j, c
logical :: no_portfolio, any_held, held, avail
real(dp) :: s
w = reindex_ffill(weight_dates, weights, loading_dates)
do f = 1, size(loadings, 2)
   do i = 1, size(loadings, 1)
      no_portfolio = all(is_nan(w(i, :)))
      any_held = .false.
      c = 0
      s = 0.0_dp
      do j = 1, size(w, 2)
         held = .not. is_nan(w(i, j))
         if (held) held = w(i, j) /= 0.0_dp
         any_held = any_held .or. held
         avail = held .and. is_finite(loadings(i, f, j))
         if (avail) then
            c = c + 1
            s = s + loadings(i, f, j)*w(i, j)
         end if
      end do
      if (no_portfolio) then
         exposures(i, f) = nan()
      else if (.not. any_held) then
         exposures(i, f) = 0.0_dp
      else if (c == 0) then
         exposures(i, f) = nan()
      else
         exposures(i, f) = s
      end if
   end do
end do
end function aggregate_available_benchmark_betas

subroutine compute_portfolio_ewm_benchmark_betas(instrument_prices, weight_dates, weights, &
   benchmark_prices, beta_dates, benchmark_betas, freq_beta, factor_beta_span, mean_adj_type, &
   start_date, end_date, model)
! compute_portfolio_ewm_benchmark_betas: EWM betas (span factor_beta_span, default 63, mean
! adjustment default EWMA) of the instruments on the benchmarks at freq_beta (absent = None),
! masked until each instrument has more than factor_beta_span paired returns, aggregated with
! the portfolio weights; benchmark_prices are on the instrument grid
type(tseries), intent(in) :: instrument_prices, benchmark_prices
integer, intent(in) :: weight_dates(:)
real(dp), intent(in) :: weights(:, :)
integer, allocatable, intent(out) :: beta_dates(:)
real(dp), allocatable, intent(out) :: benchmark_betas(:, :)
character(len=*), intent(in), optional :: freq_beta
integer, intent(in), optional :: factor_beta_span, mean_adj_type, start_date, end_date
type(linear_model_t), intent(out), optional :: model
type(tseries) :: xr, yr
type(linear_model_t) :: mm
real(dp), allocatable :: w(:, :)
integer, allocatable :: cnt(:), rows(:)
logical, allocatable :: keep(:)
integer :: span, mat, i, j
span = 63
if (present(factor_beta_span)) span = factor_beta_span
mat = MEAN_ADJ_EWMA
if (present(mean_adj_type)) mat = mean_adj_type
xr = to_returns(benchmark_prices, freq=freq_beta, is_log_returns=.true.)
yr = to_returns(instrument_prices, freq=freq_beta, is_log_returns=.true.)
mm = linear_model_new(yr%dates, xr%x, yr%x)
call ewm_linear_model_fit(mm, span=real(span, dp), is_x_correlated=.true., mean_adj_type=mat, &
   init_type=INIT_X0, warmup_period=span)
! warm-up counted on each instrument's own paired returns
allocate (cnt(size(yr%x, 2)))
cnt = 0
do i = 1, size(yr%x, 1)
   do j = 1, size(yr%x, 2)
      if (.not. is_nan(yr%x(i, j)) .and. all(.not. is_nan(xr%x(i, :)))) cnt(j) = cnt(j) + 1
      if (cnt(j) <= span) mm%loadings(i, :, j) = nan()
   end do
end do
! weights on the instrument grid, then on the beta grid
w = reindex_ffill(instrument_prices%dates, reindex_ffill(weight_dates, weights, &
   instrument_prices%dates), mm%loading_dates)
benchmark_betas = aggregate_available_benchmark_betas(mm%loading_dates, mm%loadings, &
   mm%loading_dates, w)
beta_dates = mm%loading_dates
keep = [(.true., i=1, size(beta_dates))]
if (present(start_date)) keep = keep .and. beta_dates >= start_date
if (present(end_date)) keep = keep .and. beta_dates <= end_date
rows = pack([(i, i=1, size(beta_dates))], keep)
beta_dates = beta_dates(rows)
benchmark_betas = benchmark_betas(rows, :)
if (present(model)) model = mm
end subroutine compute_portfolio_ewm_benchmark_betas

subroutine compute_portfolio_benchmark_ewm_beta_alpha_attribution(instrument_prices, &
   weight_dates, weights, benchmark_prices, portfolio_nav, attrib_dates, joint_attrib, &
   freq_beta, factor_beta_span, start_date, end_date)
! compute_portfolio_benchmark_ewm_beta_alpha_attribution: portfolio EWM benchmark betas and the
! beta / alpha attribution of the nav (on the instrument grid) at the beta dates
type(tseries), intent(in) :: instrument_prices, benchmark_prices
integer, intent(in) :: weight_dates(:)
real(dp), intent(in) :: weights(:, :), portfolio_nav(:)
integer, allocatable, intent(out) :: attrib_dates(:)
real(dp), allocatable, intent(out) :: joint_attrib(:, :)
character(len=*), intent(in), optional :: freq_beta
integer, intent(in), optional :: factor_beta_span, start_date, end_date
real(dp), allocatable :: betas(:, :), bp(:, :), nav(:, :)
integer, allocatable :: rows(:)
logical, allocatable :: keep(:)
integer :: i
call compute_portfolio_ewm_benchmark_betas(instrument_prices, weight_dates, weights, &
   benchmark_prices, attrib_dates, betas, freq_beta=freq_beta, factor_beta_span=factor_beta_span)
bp = reindex_ffill(instrument_prices%dates, benchmark_prices%x, attrib_dates)
nav = reindex_ffill(instrument_prices%dates, reshape(portfolio_nav, [size(portfolio_nav), 1]), &
   attrib_dates)
joint_attrib = compute_benchmarks_beta_attribution_from_prices(nav(:, 1), bp, betas)
keep = [(.true., i=1, size(attrib_dates))]
if (present(start_date)) keep = keep .and. attrib_dates >= start_date
if (present(end_date)) keep = keep .and. attrib_dates <= end_date
rows = pack([(i, i=1, size(attrib_dates))], keep)
attrib_dates = attrib_dates(rows)
joint_attrib = joint_attrib(rows, :)
end subroutine compute_portfolio_benchmark_ewm_beta_alpha_attribution

function estimate_ewm_factor_model(asset_prices, factor_prices, freq, span, mean_adj_type) &
   result(m)
! estimate_ewm_factor_model: EwmLinearModel fitted on log returns at freq (default 'W-WED')
! with span (default 26), correlated factors and the default X0 seed and warm-up
type(tseries), intent(in) :: asset_prices, factor_prices
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: span
integer, intent(in), optional :: mean_adj_type
type(linear_model_t) :: m
type(tseries) :: y, x
character(len=:), allocatable :: fr
real(dp) :: sp
fr = 'W-WED'
if (present(freq)) fr = freq
sp = 26.0_dp
if (present(span)) sp = span
y = to_returns(asset_prices, freq=fr, is_log_returns=.true., drop_first=.true.)
x = to_returns(factor_prices, freq=fr, is_log_returns=.true., drop_first=.true.)
m = linear_model_new(y%dates, reindex_exact(x%dates, x%x, y%dates), y%x)
call ewm_linear_model_fit(m, span=sp, is_x_correlated=.true., mean_adj_type=mean_adj_type)
end function estimate_ewm_factor_model

function reindex_exact(dates, x, new_dates) result(y)
! DataFrame.reindex(index=new_dates): NaN at dates not in the index
integer, intent(in) :: dates(:), new_dates(:)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(new_dates), size(x, 2))
integer :: i, k
y = nan()
do i = 1, size(new_dates)
   k = searchsorted_right(dates, new_dates(i))
   if (k >= 1) then
      if (dates(k) == new_dates(i)) y(i, :) = x(k, :)
   end if
end do
end function reindex_exact

end module qis_factor_model
