! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/utils/regression.py: statsmodels-style OLS with classical statistics,
! statsmodels HAC (Bartlett / Newey-West) robust covariance, the joint equal-weight / EWMA
! Bartlett-HAC regression kernel, the HAC mean, the EWMA alpha/beta wrapper, the Newey-West
! lag rule and the prediction R-squared.
! Skipped: reg_model_params_to_str and the label string of fit_multivariate_ols (chart legend
! formatting) and the statsmodels summary printout.
module qis_regression
use qis_kinds, only: dp, nan, is_nan, is_finite, pos_inf, qis_error, qis_warn, str
use qis_linalg, only: inverse
use qis_stats, only: norm_sf, norm_ppf, t_sf, t_ppf, f_sf
implicit none
private
public :: ols_result, ols, fit_ols, fit_multivariate_ols, filter_x_y, get_ols_x, ols_hac_cov, &
   ols_conf_int, estimate_ols_alpha_beta, ols_alpha_beta_hac_result, estimate_ols_alpha_beta_hac, &
   hac_regression_result, estimate_hac_regression, newey_west_lag_rule, hac_mean_result, &
   estimate_hac_mean, ewma_alpha_beta_hac_result, estimate_ewma_alpha_beta_hac, &
   prediction_r_squared, svd_jacobi, matrix_rank, pinv

! fitted statsmodels OLS results (subset of statsmodels RegressionResults)
type :: ols_result
   integer :: nobs = 0, k = 0, rank = 0, k_constant = 0
   real(dp) :: df_model = 0, df_resid = 0
   real(dp), allocatable :: exog(:, :), endog(:)
   real(dp), allocatable :: params(:), bse(:), tvalues(:), pvalues(:)
   real(dp), allocatable :: normalized_cov_params(:, :), cov_params(:, :)
   real(dp), allocatable :: resid(:), fittedvalues(:)
   real(dp) :: ssr = 0, centered_tss = 0, uncentered_tss = 0, ess = 0, scale = 0
   real(dp) :: rsquared = 0, rsquared_adj = 0, fvalue = 0, f_pvalue = 0
end type ols_result

! OlsAlphaBetaHacResult
type :: ols_alpha_beta_hac_result
   real(dp) :: alpha, beta, r_squared, alpha_pvalue, alpha_hac_se
   real(dp) :: alpha_confidence_interval(2)
end type ols_alpha_beta_hac_result

! HacRegressionResult: arrays are (parameter, equation) with the intercept first; the joint
! covariance is ordered (equation, parameter), i.e. index (e-1)*k + p
type :: hac_regression_result
   real(dp), allocatable :: coefficients(:, :), hac_se(:, :), pvalues(:, :)
   real(dp), allocatable :: confidence_lower(:, :), confidence_upper(:, :)
   real(dp), allocatable :: parameter_covariance(:, :)
   real(dp), allocatable :: r_squared(:)
   real(dp), allocatable :: weights(:)        ! weights of the retained rows
   logical, allocatable :: retained(:)        ! retained input rows
   real(dp) :: span = 0                       ! NaN for equal weights (Python None)
   logical :: is_ewma = .false.               ! weighting == 'ewma'
   real(dp) :: ewm_lambda = 0                 ! NaN for equal weights
   integer :: nobs = 0, hac_lags = 0
   real(dp) :: effective_nobs = 0, confidence_level = 0
end type hac_regression_result

! HacMeanResult
type :: hac_mean_result
   real(dp) :: mean, hac_se, pvalue, confidence_interval(2)
   integer :: nobs
end type hac_mean_result

! EwmaAlphaBetaHacResult (per equation arrays)
type :: ewma_alpha_beta_hac_result
   real(dp), allocatable :: alpha(:), beta(:), r_squared(:), alpha_pvalue(:), alpha_hac_se(:)
   real(dp), allocatable :: alpha_ci_lower(:), alpha_ci_upper(:)
   real(dp), allocatable :: parameter_covariance(:, :), weights(:)
   real(dp) :: ewm_lambda, effective_nobs, confidence_level
   integer :: nobs, hac_lags
end type ewma_alpha_beta_hac_result

contains

! ------------------------------------------------------------ SVD helpers (numpy.linalg)

subroutine svd_jacobi(a, s, u_s, v)
! one-sided Jacobi SVD: a = (u_s diag(1/s)) diag(s) v^T; u_s = a v holds U*S column-wise
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: s(:), u_s(:, :), v(:, :)
integer :: n, p, q, sweep, i
real(dp) :: alpha, beta, gamma, zeta, t, c, sn, tmp(size(a, 1)), tmpv(size(a, 2))
logical :: rotated
n = size(a, 2)
u_s = a
v = 0.0_dp
do i = 1, n
   v(i, i) = 1.0_dp
end do
do sweep = 1, 100
   rotated = .false.
   do p = 1, n - 1
      do q = p + 1, n
         alpha = sum(u_s(:, p)**2)
         beta = sum(u_s(:, q)**2)
         gamma = sum(u_s(:, p)*u_s(:, q))
         if (gamma == 0.0_dp) cycle
         if (abs(gamma) <= 1.0e-15_dp*sqrt(alpha*beta)) cycle
         rotated = .true.
         zeta = (beta - alpha)/(2.0_dp*gamma)
         t = sign(1.0_dp, zeta)/(abs(zeta) + sqrt(1.0_dp + zeta*zeta))
         c = 1.0_dp/sqrt(1.0_dp + t*t)
         sn = c*t
         tmp = u_s(:, p)
         u_s(:, p) = c*tmp - sn*u_s(:, q)
         u_s(:, q) = sn*tmp + c*u_s(:, q)
         tmpv = v(:, p)
         v(:, p) = c*tmpv - sn*v(:, q)
         v(:, q) = sn*tmpv + c*v(:, q)
      end do
   end do
   if (.not. rotated) exit
end do
do i = 1, n
   s(i) = sqrt(sum(u_s(:, i)**2))
end do
end subroutine svd_jacobi

integer function matrix_rank(a) result(r)
! numpy.linalg.matrix_rank with the default tolerance S.max() * max(M, N) * eps
real(dp), intent(in) :: a(:, :)
real(dp) :: s(size(a, 2)), u_s(size(a, 1), size(a, 2)), v(size(a, 2), size(a, 2)), tol
if (size(a, 1) == 0 .or. size(a, 2) == 0) then
   r = 0
   return
end if
call svd_jacobi(a, s, u_s, v)
tol = maxval(s)*max(size(a, 1), size(a, 2))*epsilon(1.0_dp)
r = count(s > tol)
end function matrix_rank

function pinv(a, rcond) result(p)
! numpy.linalg.pinv: Moore-Penrose pseudo-inverse with relative cutoff rcond (default 1e-15)
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: rcond
real(dp) :: p(size(a, 2), size(a, 1))
real(dp) :: s(size(a, 2)), u_s(size(a, 1), size(a, 2)), v(size(a, 2), size(a, 2)), cut
integer :: i
call svd_jacobi(a, s, u_s, v)
cut = 1.0e-15_dp
if (present(rcond)) cut = rcond
cut = cut*maxval(s)
p = 0.0_dp
do i = 1, size(s)
   if (s(i) > cut) p = p + spread(v(:, i), 2, size(a, 1))*spread(u_s(:, i), 1, size(a, 2))/s(i)**2
end do
end function pinv

! ------------------------------------------------------------ statsmodels OLS

function ols(y, exog) result(res)
! statsmodels.api.OLS(y, exog).fit() (method='pinv') with its classical statistics
real(dp), intent(in) :: y(:), exog(:, :)
type(ols_result) :: res
real(dp) :: s(size(exog, 2)), u_s(size(exog, 1), size(exog, 2)), v(size(exog, 2), size(exog, 2))
real(dp) :: cut, ybar
integer :: i, n, k, nconst
logical :: implicit_check
n = size(exog, 1); k = size(exog, 2)
res%nobs = n; res%k = k
res%exog = exog; res%endog = y
call svd_jacobi(exog, s, u_s, v)
cut = 1.0e-15_dp*maxval(s)
allocate (res%normalized_cov_params(k, k))
res%normalized_cov_params = 0.0_dp
res%params = [(0.0_dp, i=1, k)]
do i = 1, k
   if (s(i) > cut) then
      res%normalized_cov_params = res%normalized_cov_params + &
         spread(v(:, i), 2, k)*spread(v(:, i), 1, k)/s(i)**2
      res%params = res%params + v(:, i)*sum(u_s(:, i)*y)/s(i)**2
   end if
end do
res%rank = count(s > maxval(s)*max(n, k)*epsilon(1.0_dp))
! statsmodels' constant detection (_handle_constant)
nconst = 0
implicit_check = .true.
do i = 1, k
   if (maxval(exog(:, i)) == minval(exog(:, i))) then
      if (exog(1, i) /= 0.0_dp) then
         nconst = 1
         implicit_check = .false.
      end if
   end if
end do
if (implicit_check) then
   nconst = 0
   if (matrix_rank(exog) == matrix_rank(reshape([[(1.0_dp, i=1, n)], reshape(exog, [n*k])], &
      [n, k + 1]))) nconst = 1
end if
res%k_constant = nconst
res%df_model = real(res%rank - nconst, dp)
res%df_resid = real(n - res%rank, dp)
res%fittedvalues = matmul(exog, res%params)
res%resid = y - res%fittedvalues
res%ssr = sum(res%resid**2)
ybar = sum(y)/n
res%centered_tss = sum((y - ybar)**2)
res%uncentered_tss = sum(y**2)
res%scale = res%ssr/res%df_resid
if (nconst == 1) then
   res%rsquared = 1.0_dp - res%ssr/res%centered_tss
   res%ess = res%centered_tss - res%ssr
else
   res%rsquared = 1.0_dp - res%ssr/res%uncentered_tss
   res%ess = res%uncentered_tss - res%ssr
end if
res%rsquared_adj = 1.0_dp - (n - nconst)/res%df_resid*(1.0_dp - res%rsquared)
res%fvalue = (res%ess/res%df_model)/res%scale
res%f_pvalue = f_sf(res%fvalue, res%df_model, res%df_resid)
res%cov_params = res%scale*res%normalized_cov_params
allocate (res%bse(k))
do i = 1, k
   res%bse(i) = sqrt(res%cov_params(i, i))
end do
res%tvalues = res%params/res%bse
res%pvalues = 2.0_dp*t_sf(abs(res%tvalues), res%df_resid)
end function ols

function ols_conf_int(res, alpha, use_t, cov) result(ci)
! RegressionResults.conf_int(alpha): Student t (use_t, default) or normal reference;
! cov optionally replaces the classical covariance (for robust covariances)
type(ols_result), intent(in) :: res
real(dp), intent(in), optional :: alpha
logical, intent(in), optional :: use_t
real(dp), intent(in), optional :: cov(:, :)
real(dp) :: ci(res%k, 2), a, q, se(res%k)
integer :: i
logical :: ut
a = 0.05_dp
if (present(alpha)) a = alpha
ut = .true.
if (present(use_t)) ut = use_t
if (ut) then
   q = t_ppf(1.0_dp - 0.5_dp*a, res%df_resid)
else
   q = norm_ppf(1.0_dp - 0.5_dp*a)
end if
do i = 1, res%k
   if (present(cov)) then
      se(i) = sqrt(cov(i, i))
   else
      se(i) = res%bse(i)
   end if
end do
ci(:, 1) = res%params - q*se
ci(:, 2) = res%params + q*se
end function ols_conf_int

function ols_hac_cov(res, maxlags, use_correction) result(cov)
! get_robustcov_results(cov_type='HAC', maxlags, use_correction): Bartlett-kernel
! Newey-West sandwich with optional nobs / (nobs - k) small-sample correction
type(ols_result), intent(in) :: res
integer, intent(in) :: maxlags
logical, intent(in), optional :: use_correction
real(dp) :: cov(res%k, res%k)
real(dp) :: xu(res%nobs, res%k), s(res%k, res%k), sl(res%k, res%k), w
integer :: lag, j
do j = 1, res%k
   xu(:, j) = res%exog(:, j)*res%resid
end do
s = matmul(transpose(xu), xu)
do lag = 1, maxlags
   w = 1.0_dp - real(lag, dp)/(maxlags + 1.0_dp)
   sl = matmul(transpose(xu(lag + 1:, :)), xu(1:res%nobs - lag, :))
   s = s + w*(sl + transpose(sl))
end do
cov = matmul(matmul(res%normalized_cov_params, s), transpose(res%normalized_cov_params))
if (present(use_correction)) then
   if (use_correction) cov = cov*res%nobs/real(res%nobs - res%k, dp)
end if
end function ols_hac_cov

subroutine filter_x_y(x, y, cond)
! filter_x_y: rows where y and every column of x are finite
real(dp), intent(in) :: x(:, :), y(:)
logical, allocatable, intent(out) :: cond(:)
integer :: j
cond = is_finite(y)
do j = 1, size(x, 2)
   cond = cond .and. is_finite(x(:, j))
end do
end subroutine filter_x_y

function get_ols_x(x, order, fit_intercept, added_constant) result(design)
! get_ols_x: powers x, x^2, ... x^order and sm.add_constant (has_constant='skip': no
! constant is prepended when a column already is a non-zero constant)
real(dp), intent(in) :: x(:)
integer, intent(in) :: order
logical, intent(in), optional :: fit_intercept
logical, intent(out), optional :: added_constant
real(dp), allocatable :: design(:, :), pw(:, :)
logical :: fi, skip
integer :: n, j
n = size(x)
fi = .true.
if (present(fit_intercept)) fi = fit_intercept
select case (order)
case (0)
   allocate (pw(n, 1)); pw = 1.0_dp
   fi = .false.
case (1:4)
   allocate (pw(n, order))
   pw(:, 1) = x
   if (order >= 2) pw(:, 2) = x*x
   if (order >= 3) pw(:, 3) = x*pw(:, 2)
   if (order >= 4) pw(:, 4) = pw(:, 2)*pw(:, 2)
case default
   call qis_error('get_ols_x: order = '//str(order)//' is not implemented')
end select
if (present(added_constant)) added_constant = .false.
if (.not. fi) then
   design = pw
   return
end if
skip = .false.
do j = 1, size(pw, 2)
   if (n > 0) then
      if (maxval(pw(:, j)) == minval(pw(:, j)) .and. all(pw(:, j) /= 0.0_dp)) skip = .true.
   end if
end do
if (skip) then
   design = pw
   return
end if
allocate (design(n, size(pw, 2) + 1))
design(:, 1) = 1.0_dp
design(:, 2:) = pw
if (present(added_constant)) added_constant = .true.
end function get_ols_x

function fit_ols(x, y, order, fit_intercept) result(res)
! fit_ols: drop non-finite pairs, build the polynomial design and fit OLS
real(dp), intent(in) :: x(:), y(:)
integer, intent(in), optional :: order
logical, intent(in), optional :: fit_intercept
type(ols_result) :: res
logical, allocatable :: cond(:)
integer :: o
o = 1
if (present(order)) o = order
call filter_x_y(reshape(x, [size(x), 1]), y, cond)
res = ols(pack(y, cond), get_ols_x(pack(x, cond), o, fit_intercept))
end function fit_ols

subroutine fit_multivariate_ols(x, y, prediction, params, fit_intercept, cond)
! fit_multivariate_ols (numeric part): OLS of y on the columns of x on jointly finite rows;
! prediction has the input length with NaN on dropped rows; params has 'intercept' first
real(dp), intent(in) :: x(:, :), y(:)
real(dp), allocatable, intent(out) :: prediction(:), params(:)
logical, intent(in), optional :: fit_intercept
logical, allocatable, intent(out), optional :: cond(:)
logical, allocatable :: c(:)
real(dp), allocatable :: xx(:, :), d(:, :)
type(ols_result) :: res
logical :: fi
integer :: j, n
fi = .true.
if (present(fit_intercept)) fi = fit_intercept
call filter_x_y(x, y, c)
n = count(c)
allocate (xx(n, size(x, 2)))
do j = 1, size(x, 2)
   xx(:, j) = pack(x(:, j), c)
end do
if (fi) then
   allocate (d(n, size(x, 2) + 1))
   d(:, 1) = 1.0_dp
   d(:, 2:) = xx
else
   d = xx
end if
res = ols(pack(y, c), d)
allocate (prediction(size(y)))
prediction = nan()
prediction = unpack(res%fittedvalues, c, prediction)
params = res%params
if (present(cond)) cond = c
end subroutine fit_multivariate_ols

subroutine estimate_ols_alpha_beta(x, y, alpha, beta, r2, alpha_pvalue, order, fit_intercept)
! estimate_ols_alpha_beta: alpha, beta, R^2 and the classical alpha p-value; NaN (with a
! warning) when the fit fails or alpha / beta are not identified
real(dp), intent(in) :: x(:), y(:)
real(dp), intent(out) :: alpha, beta, r2, alpha_pvalue
integer, intent(in), optional :: order
logical, intent(in), optional :: fit_intercept
type(ols_result) :: res
integer :: o, n_expected
logical :: fi
o = 1
if (present(order)) o = order
fi = .true.
if (present(fit_intercept)) fi = fit_intercept
alpha = nan(); beta = nan(); r2 = nan(); alpha_pvalue = nan()
if (o < 0 .or. o > 4) then
   call qis_warn('estimate_ols_alpha_beta: order is not implemented; returning NaN')
   return
end if
if (count(is_finite(x) .and. is_finite(y)) == 0) then
   call qis_warn('estimate_ols_alpha_beta: no finite observations; returning NaN')
   return
end if
res = fit_ols(x, y, o, fi)
if (o < 1) then
   call qis_warn('OLS beta is not identified for order < 1; returning NaN')
   return
end if
n_expected = o
if (fi) n_expected = o + 1
if (res%k /= n_expected .or. res%rank < n_expected) then
   call qis_warn('OLS alpha and beta are not identified; returning NaN')
   return
end if
r2 = res%rsquared
if (fi) then
   alpha = res%params(1)
   beta = res%params(2)
   alpha_pvalue = res%pvalues(1)
else
   alpha = 0.0_dp
   beta = res%params(1)
end if
end subroutine estimate_ols_alpha_beta

function estimate_ols_alpha_beta_hac(x, y, hac_lags, confidence_level) result(r)
! estimate_ols_alpha_beta_hac: OLS alpha/beta with statsmodels HAC (use_correction=True,
! normal reference) inference for alpha
real(dp), intent(in) :: x(:), y(:)
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_level
type(ols_alpha_beta_hac_result) :: r
type(ols_result) :: res
real(dp), allocatable :: cov(:, :), ci(:, :)
integer :: lags
real(dp) :: cl, z
lags = 3
if (present(hac_lags)) lags = hac_lags
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
if (lags < 0) call qis_error('hac_lags must be non-negative')
if (.not. (cl > 0.0_dp .and. cl < 1.0_dp)) call qis_error('confidence_level must be between zero and one')
res = fit_ols(x, y)
if (res%k < 2 .or. res%nobs < 1) call qis_error('OLS HAC estimation failed')
cov = ols_hac_cov(res, min(lags, res%nobs - 1), .true.)
r%alpha = res%params(1)
r%beta = res%params(2)
r%r_squared = nan()
if (res%centered_tss > 0.0_dp) r%r_squared = res%rsquared
r%alpha_hac_se = sqrt(cov(1, 1))
if (r%alpha == 0.0_dp .and. r%alpha_hac_se == 0.0_dp) then
   r%alpha_pvalue = 1.0_dp
else
   z = r%alpha/r%alpha_hac_se
   r%alpha_pvalue = 2.0_dp*norm_sf(abs(z))
end if
ci = ols_conf_int(res, 1.0_dp - cl, .false., cov)
r%alpha_confidence_interval = ci(1, :)
if (.not. (is_finite(r%alpha) .and. is_finite(r%beta) .and. is_finite(r%alpha_pvalue) .and. &
   is_finite(r%alpha_hac_se) .and. all(is_finite(r%alpha_confidence_interval)))) &
   call qis_error('OLS HAC estimation produced non-finite outputs')
end function estimate_ols_alpha_beta_hac

! ------------------------------------------------------------ joint Bartlett-HAC kernel

function estimate_hac_regression(y, x, span, hac_lags, confidence_level) result(r)
! estimate_hac_regression: joint equal-weight (span absent) or EWMA-weighted regressions of
! the columns of y(t, m) on an intercept and the optional factors x(t, q), with a joint
! Bartlett-HAC covariance (T/(T-k) correction) and normal-reference pointwise inference
real(dp), intent(in) :: y(:, :)
real(dp), intent(in), optional :: x(:, :)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_level
type(hac_regression_result) :: r
real(dp), allocatable :: yv(:, :), design(:, :), w(:), bread(:, :), wd(:, :), params(:, :)
real(dp), allocatable :: resid(:, :), scores(:, :), meat(:, :), lagged(:, :), cov(:, :)
real(dp), allocatable :: se(:, :), z(:, :), variances(:), wmean(:), wtss(:)
integer :: lags, nobs, k, m, t, i, j, e1, e2, lag, eff_lags, nrow
real(dp) :: cl, lam, wsum, kw, crit, tol
logical :: ok
lags = 3
if (present(hac_lags)) lags = hac_lags
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
if (lags < 0) call qis_error('hac_lags must be non-negative, got '//str(lags))
if (.not. (cl > 0.0_dp .and. cl < 1.0_dp)) call qis_error('confidence_level must be between zero and one')
r%is_ewma = present(span)
if (r%is_ewma) then
   if (.not. is_finite(span) .or. span <= 1.0_dp) &
      call qis_error('span must be a finite number greater than one')
end if
nrow = size(y, 1); m = size(y, 2)
if (m == 0) call qis_error('y must contain at least one dependent series')
r%retained = [(all(is_finite(y(t, :))), t=1, nrow)]
k = 1
if (present(x)) then
   if (size(x, 1) /= nrow) call qis_error('x and y must have the same rows')
   do t = 1, nrow
      r%retained(t) = r%retained(t) .and. all(is_finite(x(t, :)))
   end do
   k = 1 + size(x, 2)
end if
nobs = count(r%retained)
if (nobs <= k) call qis_error('HAC estimation requires more than '//str(k)// &
   ' common finite rows, got '//str(nobs))
allocate (yv(nobs, m), design(nobs, k))
do j = 1, m
   yv(:, j) = pack(y(:, j), r%retained)
end do
design(:, 1) = 1.0_dp
do j = 2, k
   design(:, j) = pack(x(:, j - 1), r%retained)
end do
allocate (w(nobs))
if (r%is_ewma) then
   r%span = span
   lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
   r%ewm_lambda = lam
   do t = 1, nobs
      w(t) = lam**real(nobs - t, dp)
   end do
else
   r%span = nan()
   r%ewm_lambda = nan()
   w = 1.0_dp
end if
wsum = sum(w)
if (r%is_ewma) then
   r%effective_nobs = wsum**2/sum(w**2)
else
   r%effective_nobs = real(nobs, dp)
end if
if (.not. is_finite(r%effective_nobs) .or. r%effective_nobs <= k) &
   call qis_error('Weights must have Kish effective sample size above '//str(k))
allocate (wd(nobs, k))
do j = 1, k
   wd(:, j) = sqrt(w)*design(:, j)
end do
if (matrix_rank(wd) < k) call qis_error('Weighted design is singular in the retained sample')
do j = 1, k
   wd(:, j) = w*design(:, j)
end do
bread = inverse(matmul(transpose(design), wd), ok)
if (.not. ok) call qis_error('Weighted HAC estimation failed')
allocate (params(k, m))
do j = 1, m
   params(:, j) = matmul(bread, matmul(transpose(design), w*yv(:, j)))
end do
resid = yv - matmul(design, params)
allocate (scores(nobs, m*k))
do j = 1, m
   do i = 1, k
      scores(:, (j - 1)*k + i) = wd(:, i)*resid(:, j)
   end do
end do
meat = matmul(transpose(scores), scores)
eff_lags = min(lags, nobs - 1)
do lag = 1, eff_lags
   kw = 1.0_dp - real(lag, dp)/(eff_lags + 1.0_dp)
   lagged = matmul(transpose(scores(lag + 1:, :)), scores(1:nobs - lag, :))
   meat = meat + kw*(lagged + transpose(lagged))
end do
allocate (cov(m*k, m*k))
do e1 = 1, m
   do e2 = 1, m
      cov((e1 - 1)*k + 1:e1*k, (e2 - 1)*k + 1:e2*k) = matmul(matmul(bread, &
         meat((e1 - 1)*k + 1:e1*k, (e2 - 1)*k + 1:e2*k)), bread)
   end do
end do
cov = real(nobs, dp)/real(nobs - k, dp)*cov
cov = 0.5_dp*(cov + transpose(cov))
allocate (wmean(m), wtss(m), r%r_squared(m))
r%r_squared = nan()
do j = 1, m
   wmean(j) = sum(w*yv(:, j))/wsum
   wtss(j) = sum(w*(yv(:, j) - wmean(j))**2)
   if (wtss(j) > 0.0_dp) r%r_squared(j) = 1.0_dp - sum(w*resid(:, j)**2)/wtss(j)
end do
allocate (variances(m*k))
do i = 1, m*k
   variances(i) = cov(i, i)
end do
tol = 100.0_dp*epsilon(1.0_dp)*max(1.0_dp, maxval(abs(variances)))
if (any(variances < -tol)) call qis_error('HAC estimation produced negative parameter variances')
se = reshape(sqrt(max(variances, 0.0_dp)), [k, m])
allocate (z(k, m))
do j = 1, m
   do i = 1, k
      if (se(i, j) > 0.0_dp) then
         z(i, j) = abs(params(i, j))/se(i, j)
      else if (params(i, j) == 0.0_dp) then
         z(i, j) = 0.0_dp
      else
         z(i, j) = pos_inf()
      end if
   end do
end do
r%pvalues = 2.0_dp*norm_sf(z)
crit = norm_ppf(0.5_dp + 0.5_dp*cl)
r%confidence_lower = params - crit*se
r%confidence_upper = params + crit*se
if (.not. (all(is_finite(params)) .and. all(is_finite(r%pvalues)) .and. all(is_finite(se)) .and. &
   all(is_finite(cov)) .and. all(is_finite(r%confidence_lower)) .and. &
   all(is_finite(r%confidence_upper)))) call qis_error('HAC estimation produced non-finite outputs')
do j = 1, m
   if (wtss(j) > 0.0_dp .and. .not. is_finite(r%r_squared(j))) &
      call qis_error('HAC estimation produced non-finite outputs')
end do
r%coefficients = params
r%hac_se = se
r%parameter_covariance = cov
r%weights = w
r%nobs = nobs
r%hac_lags = eff_lags
r%confidence_level = cl
end function estimate_hac_regression

pure integer function newey_west_lag_rule(nobs) result(lags)
! newey_west_lag_rule: floor(4 * (nobs / 100) ** (2 / 9))
integer, intent(in) :: nobs
lags = floor(4.0_dp*(real(nobs, dp)/100.0_dp)**(2.0_dp/9.0_dp))
end function newey_west_lag_rule

function estimate_hac_mean(y, hac_lags, confidence_level) result(r)
! estimate_hac_mean: sample mean of the finite values with Bartlett HAC inference
real(dp), intent(in) :: y(:)
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_level
type(hac_mean_result) :: r
type(hac_regression_result) :: h
real(dp), allocatable :: v(:)
integer :: lags
real(dp) :: cl
lags = 3
if (present(hac_lags)) lags = hac_lags
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
if (lags < 0) call qis_error('hac_lags must be non-negative, got '//str(lags))
if (.not. (cl > 0.0_dp .and. cl < 1.0_dp)) call qis_error('confidence_level must be between zero and one')
v = pack(y, is_finite(y))
r%nobs = size(v)
if (r%nobs < 2) call qis_error('HAC mean estimation requires at least two finite observations')
h = estimate_hac_regression(reshape(v, [r%nobs, 1]), hac_lags=min(lags, r%nobs - 1), &
   confidence_level=cl)
r%mean = h%coefficients(1, 1)
r%hac_se = h%hac_se(1, 1)
r%pvalue = h%pvalues(1, 1)
r%confidence_interval = [h%confidence_lower(1, 1), h%confidence_upper(1, 1)]
if (r%mean == 0.0_dp .and. r%hac_se == 0.0_dp) &
   call qis_error('HAC mean estimation produced non-finite outputs')
end function estimate_hac_mean

function estimate_ewma_alpha_beta_hac(x, y, span, hac_lags, confidence_level) result(r)
! estimate_ewma_alpha_beta_hac: joint EWMA-WLS alpha/beta of the columns of y on one x
real(dp), intent(in) :: x(:), y(:, :)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_level
type(ewma_alpha_beta_hac_result) :: r
type(hac_regression_result) :: h
real(dp) :: sp
sp = 36.0_dp
if (present(span)) sp = span
if (size(x) /= size(y, 1)) call qis_error('x and y must have the same number of rows')
h = estimate_hac_regression(y, reshape(x, [size(x), 1]), sp, hac_lags, confidence_level)
if (any(is_nan(h%r_squared))) call qis_error('y series must vary in the retained sample')
r%alpha = h%coefficients(1, :)
r%beta = h%coefficients(2, :)
r%r_squared = h%r_squared
r%alpha_pvalue = h%pvalues(1, :)
r%alpha_hac_se = h%hac_se(1, :)
r%alpha_ci_lower = h%confidence_lower(1, :)
r%alpha_ci_upper = h%confidence_upper(1, :)
r%parameter_covariance = h%parameter_covariance
r%weights = h%weights
r%ewm_lambda = h%ewm_lambda
r%nobs = h%nobs
r%effective_nobs = h%effective_nobs
r%hac_lags = h%hac_lags
r%confidence_level = h%confidence_level
end function estimate_ewma_alpha_beta_hac

real(dp) function prediction_r_squared(actual, prediction, benchmark, benchmark_series, &
   weights) result(r2)
! prediction_r_squared: 1 - weighted SSE / weighted benchmark SSE (no clipping); the
! benchmark is a constant (benchmark), aligned predictions (benchmark_series) or, if both
! are absent, the weighted mean of actual
real(dp), intent(in) :: actual(:), prediction(:)
real(dp), intent(in), optional :: benchmark, benchmark_series(:), weights(:)
real(dp) :: w(size(actual)), b(size(actual)), den
if (size(actual) == 0 .or. size(prediction) /= size(actual)) &
   call qis_error('Actual and prediction must have the same nonempty unique index')
w = 1.0_dp
if (present(weights)) then
   if (size(weights) /= size(actual)) call qis_error('Weights must be aligned')
   w = weights
end if
if (.not. all(is_finite(w)) .or. any(w < 0.0_dp) .or. sum(w) <= 0.0_dp) &
   call qis_error('Weights must be aligned, finite, nonnegative with positive mass')
if (.not. all(is_finite(actual)) .or. .not. all(is_finite(prediction))) &
   call qis_error('Actual and prediction must be finite')
if (present(benchmark_series)) then
   if (size(benchmark_series) /= size(actual)) call qis_error('Benchmark must be aligned')
   b = benchmark_series
else if (present(benchmark)) then
   b = benchmark
else
   b = sum(w*actual)/sum(w)
end if
if (.not. all(is_finite(b))) call qis_error('Benchmark must be finite')
den = sum(w*(actual - b)**2)
if (den <= 0.0_dp) then
   r2 = nan()
else
   r2 = 1.0_dp - sum(w*(actual - prediction)**2)/den
end if
end function prediction_r_squared

end module qis_regression
