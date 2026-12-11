! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/unsmoothing/dimson_beta.py: Dimson (1979) aggregated-coefficient
! beta of each asset on the contemporaneous and num_lags lagged market returns, with
! classical OLS standard errors. Asset and market returns must be on the same dates.
module qis_dimson_beta
use qis_kinds, only: dp, nan, is_finite, qis_error
use qis_linalg, only: inverse
implicit none
private
public :: dimson_beta_result, estimate_dimson_beta

! one entry per asset (the rows of the Python DataFrame)
type :: dimson_beta_result
   real(dp), allocatable :: beta_0(:), beta_dimson(:), smoothing_ratio(:), t_beta_0(:)
   real(dp), allocatable :: sum_lag_beta(:), t_sum_lag(:), ar1(:), r2(:)
   integer, allocatable :: n_obs(:)
   real(dp), allocatable :: se_beta_dimson(:), t_beta_dimson(:)
end type dimson_beta_result

contains

function estimate_dimson_beta(asset_returns, market_returns, num_lags, min_obs) result(r)
! estimate_dimson_beta: per asset OLS of r_i,t on 1, m_t, ..., m_{t-L}; NaN rows dropped
real(dp), intent(in) :: asset_returns(:, :), market_returns(:)
integer, intent(in), optional :: num_lags, min_obs
type(dimson_beta_result) :: r
integer :: lags, mo, nt, na, j, k, t, n, p
real(dp), allocatable :: mkt(:, :), x(:, :), y(:), xtx_inv(:, :), b(:), resid(:), cov(:, :)
real(dp), allocatable :: c_all(:), c_lag(:)
logical, allocatable :: ok(:)
real(dp) :: sigma2, se0, se_lag, se_dim, tss, ym, y1m, y2m
lags = 3
if (present(num_lags)) lags = num_lags
mo = 36
if (present(min_obs)) mo = min_obs
if (lags < 0) call qis_error('num_lags must be >= 0')
nt = size(asset_returns, 1); na = size(asset_returns, 2)
if (size(market_returns) /= nt) call qis_error('market_returns must be on the asset dates')
allocate (mkt(nt, lags + 1))
mkt = nan()
do k = 0, lags
   do t = k + 1, nt
      mkt(t, k + 1) = market_returns(t - k)
   end do
end do
allocate (r%beta_0(na), r%beta_dimson(na), r%smoothing_ratio(na), r%t_beta_0(na), &
   r%sum_lag_beta(na), r%t_sum_lag(na), r%ar1(na), r%r2(na), r%n_obs(na), &
   r%se_beta_dimson(na), r%t_beta_dimson(na))
p = lags + 2
allocate (c_all(p), c_lag(p))
c_all = 1.0_dp; c_all(1) = 0.0_dp
c_lag = 1.0_dp; c_lag(1:2) = 0.0_dp
do j = 1, na
   ok = is_finite(asset_returns(:, j))
   do k = 1, lags + 1
      ok = ok .and. is_finite(mkt(:, k))
   end do
   n = count(ok)
   r%n_obs(j) = n
   r%beta_0(j) = nan(); r%beta_dimson(j) = nan(); r%smoothing_ratio(j) = nan()
   r%t_beta_0(j) = nan(); r%sum_lag_beta(j) = nan(); r%t_sum_lag(j) = nan()
   r%ar1(j) = nan(); r%r2(j) = nan(); r%se_beta_dimson(j) = nan(); r%t_beta_dimson(j) = nan()
   if (n < max(mo, lags + 3)) cycle
   y = pack(asset_returns(:, j), ok)
   if (allocated(x)) deallocate (x)
   allocate (x(n, p))
   x(:, 1) = 1.0_dp
   do k = 1, lags + 1
      x(:, k + 1) = pack(mkt(:, k), ok)
   end do
   xtx_inv = inverse(matmul(transpose(x), x))
   b = matmul(xtx_inv, matmul(transpose(x), y))
   resid = y - matmul(x, b)
   if (n - p > 0) then
      sigma2 = sum(resid**2)/(n - p)
   else
      sigma2 = nan()
   end if
   cov = sigma2*xtx_inv
   r%beta_0(j) = b(2)
   r%beta_dimson(j) = sum(c_all*b)
   r%sum_lag_beta(j) = sum(c_lag*b)
   se0 = sqrt(cov(2, 2))
   se_lag = nan()
   if (lags >= 1) se_lag = sqrt(dot_product(c_lag, matmul(cov, c_lag)))
   se_dim = sqrt(dot_product(c_all, matmul(cov, c_all)))
   if (abs(r%beta_0(j)) > 1.0e-8_dp) r%smoothing_ratio(j) = r%beta_dimson(j)/r%beta_0(j)
   if (se0 > 0.0_dp) r%t_beta_0(j) = r%beta_0(j)/se0
   if (lags >= 1) then
      if (se_lag > 0.0_dp) r%t_sum_lag(j) = r%sum_lag_beta(j)/se_lag
   end if
   ! pd.Series(y).autocorr(lag=1): Pearson correlation of y[1:] with y[:-1]
   y1m = sum(y(2:))/(n - 1)
   y2m = sum(y(1:n - 1))/(n - 1)
   r%ar1(j) = sum((y(2:) - y1m)*(y(1:n - 1) - y2m))/ &
      sqrt(sum((y(2:) - y1m)**2)*sum((y(1:n - 1) - y2m)**2))
   ym = sum(y)/n
   tss = sum((y - ym)**2)
   if (tss > 0.0_dp) r%r2(j) = 1.0_dp - sum(resid**2)/tss
   r%se_beta_dimson(j) = se_dim
   if (se_dim > 0.0_dp) r%t_beta_dimson(j) = r%beta_dimson(j)/se_dim
end do
end function estimate_dimson_beta

end module qis_dimson_beta
