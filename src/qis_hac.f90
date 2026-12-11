! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/utils/hac_intercept_prewhitening.py: AR(1)-prewhitened Bartlett HAC
! inference for OLS intercepts (Andrews and Monahan 1992), one response at a time.
module qis_hac
use qis_kinds, only: dp, nan, is_finite, qis_error, str
use qis_stats, only: norm_sf, norm_ppf
use qis_regression, only: hac_regression_result, estimate_hac_regression, pinv
implicit none
private
public :: prewhitened_intercept_result, estimate_prewhitened_intercepts, degeneracy_rtol

! residual RMS or standard error at or below this fraction of the response scale is degenerate
real(dp), parameter :: degeneracy_rtol = 1.0e-12_dp

! PrewhitenedInterceptResult: the table columns are per-response arrays
type :: prewhitened_intercept_result
   real(dp), allocatable :: estimate(:), standard_error(:), statistic(:), pvalue_normal(:)
   real(dp), allocatable :: ci_lower_pointwise(:), ci_upper_pointwise(:), rho(:)
   integer :: nobs = 0, n_parameters = 0, hac_lags = 0
   real(dp) :: confidence_level = 0
   real(dp), allocatable :: influence(:, :)    ! (T, M)
   real(dp), allocatable :: innovations(:, :)  ! (T-1, M), rows 2..T
end type prewhitened_intercept_result

contains

subroutine validate_settings(nobs, n_parameters, hac_lags)
! _validate_settings
integer, intent(in) :: nobs, n_parameters, hac_lags
if (nobs < 3) call qis_error('prewhitening requires at least three observations, got T='//str(nobs))
if (.not. (1 <= n_parameters .and. n_parameters < nobs)) &
   call qis_error('require 1 <= k < T')
if (hac_lags < 0 .or. hac_lags > nobs - 2) &
   call qis_error('hac_lags must be an integer in [0, '//str(nobs - 2)//']')
end subroutine validate_settings

subroutine ar1_bartlett(influence, n_parameters, hac_lags, variances, rho, innovations)
! _ar1_bartlett: scalar AR(1) filter of each influence column and recoloured Bartlett variance
real(dp), intent(in) :: influence(:, :)
integer, intent(in) :: n_parameters, hac_lags
real(dp), intent(out) :: variances(:), rho(:)
real(dp), intent(out) :: innovations(:, :)
real(dp) :: unit(size(influence, 1)), v(size(influence, 1) - 1), scale, den, meat, weight, corr
integer :: nobs, j, lag
nobs = size(influence, 1)
call validate_settings(nobs, n_parameters, hac_lags)
do j = 1, size(influence, 2)
   if (.not. all(is_finite(influence(:, j)))) call qis_error('nonfinite influence; response '//str(j))
   scale = maxval(abs(influence(:, j)))
   if (scale == 0.0_dp) call qis_error('degenerate zero influence; response '//str(j))
   unit = influence(:, j)/scale
   den = sum(unit(1:nobs - 1)**2)
   if (den <= 0.0_dp .or. .not. is_finite(den)) call qis_error('zero/nonfinite AR denominator')
   rho(j) = sum(unit(2:)*unit(1:nobs - 1))/den
   if (.not. is_finite(rho(j)) .or. abs(rho(j)) >= 1.0_dp) &
      call qis_error('unstable/nonfinite AR(1) filter; response '//str(j))
   v = unit(2:) - rho(j)*unit(1:nobs - 1)
   meat = sum(v**2)
   do lag = 1, hac_lags
      weight = 1.0_dp - lag/(hac_lags + 1.0_dp)
      meat = meat + 2.0_dp*weight*sum(v(lag + 1:)*v(1:nobs - 1 - lag))
   end do
   corr = real(nobs, dp)/real(nobs - n_parameters, dp)
   variances(j) = corr*(scale/(1.0_dp - rho(j)))**2*meat/real(nobs, dp)**2
   if (.not. is_finite(variances(j)) .or. variances(j) <= 0.0_dp) &
      call qis_error('invalid/nonpositive prewhitened variance')
   innovations(:, j) = v*scale
end do
end subroutine ar1_bartlett

function estimate_prewhitened_intercepts(y, x, hac_lags, confidence_level) result(r)
! estimate_prewhitened_intercepts: OLS intercepts of each column of y(T, M) on an intercept
! and the optional factors x(T, q), with AR(1)-prewhitened Bartlett HAC standard errors
real(dp), intent(in) :: y(:, :)
real(dp), intent(in), optional :: x(:, :)
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_level
type(prewhitened_intercept_result) :: r
type(hac_regression_result) :: fitted
real(dp), allocatable :: scales(:), ny(:, :), nx(:, :), design(:, :), resid(:, :), rms(:)
real(dp), allocatable :: arow(:), pinvx(:, :), variances(:), se(:), intercepts(:), fscale(:)
integer :: lags, nobs, k, m, j
real(dp) :: cl, crit
lags = 3
if (present(hac_lags)) lags = hac_lags
cl = 0.95_dp
if (present(confidence_level)) cl = confidence_level
if (.not. is_finite(cl) .or. .not. (cl > 0.0_dp .and. cl < 1.0_dp)) &
   call qis_error('confidence_level must be strictly between zero and one')
nobs = size(y, 1); m = size(y, 2)
k = 1
if (present(x)) k = 1 + size(x, 2)
call validate_settings(nobs, k, lags)
if (.not. all(is_finite(y))) call qis_error('nonfinite responses')
allocate (scales(m))
do j = 1, m
   scales(j) = maxval(abs(y(:, j)))
end do
if (any(scales == 0.0_dp)) call qis_error('zero response scale')
ny = y/spread(scales, 1, nobs)
allocate (design(nobs, k))
design(:, 1) = 1.0_dp
if (present(x)) then
   if (.not. all(is_finite(x))) call qis_error('factors must be complete and finite; no row deletion')
   allocate (fscale(size(x, 2)))
   do j = 1, size(x, 2)
      fscale(j) = maxval(abs(x(:, j)))
   end do
   if (any(fscale == 0.0_dp)) call qis_error('constant zero factors')
   nx = x/spread(fscale, 1, nobs)
   design(:, 2:) = nx
   fitted = estimate_hac_regression(ny, nx, hac_lags=lags, confidence_level=cl)
else
   fitted = estimate_hac_regression(ny, hac_lags=lags, confidence_level=cl)
end if
if (fitted%nobs /= nobs .or. fitted%hac_lags /= lags) &
   call qis_error('canonical OLS fit changed the sample or lag count')
resid = ny - matmul(design, fitted%coefficients)
allocate (rms(m))
do j = 1, m
   rms(j) = sqrt(sum(resid(:, j)**2)/nobs)
end do
if (any(.not. is_finite(rms) .or. rms <= degeneracy_rtol)) &
   call qis_error('degenerate residuals relative to response scale')
! intercept row of (X'X)^{-1} X' (np.linalg.solve(r, q.T)[0] in the Python code)
pinvx = pinv(design)
arow = pinvx(1, :)
r%influence = nobs*spread(arow, 2, m)*resid
allocate (variances(m), r%rho(m), r%innovations(nobs - 1, m))
call ar1_bartlett(r%influence, k, lags, variances, r%rho, r%innovations)
se = sqrt(variances)
if (any(se <= degeneracy_rtol)) call qis_error('degenerate standard errors relative to response scale')
intercepts = fitted%coefficients(1, :)
crit = norm_ppf(0.5_dp + 0.5_dp*cl)
r%statistic = intercepts/se
r%estimate = intercepts*scales
r%standard_error = se*scales
r%pvalue_normal = 2.0_dp*norm_sf(abs(r%statistic))
r%ci_lower_pointwise = (intercepts - crit*se)*scales
r%ci_upper_pointwise = (intercepts + crit*se)*scales
if (.not. (all(is_finite(r%estimate)) .and. all(is_finite(r%standard_error)) .and. &
   all(is_finite(r%ci_lower_pointwise)) .and. all(is_finite(r%ci_upper_pointwise)))) &
   call qis_error('nonfinite/unrepresentable prewhitened output')
r%influence = r%influence*spread(scales, 1, nobs)
r%innovations = r%innovations*spread(scales, 1, nobs - 1)
r%nobs = nobs
r%n_parameters = k
r%hac_lags = lags
r%confidence_level = cl
end function estimate_prewhitened_intercepts

end module qis_hac
