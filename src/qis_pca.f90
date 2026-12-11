! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/linear/pca.py: eigen decomposition of a covariance or correlation
! matrix ordered from the largest eigenvalue down with a sign convention, explained-variance
! shares, their path through an EWM tensor, and unit-variance eigen-portfolios.
module qis_pca
use qis_kinds, only: dp, nan, is_finite, qis_error
use qis_linalg, only: sym_eig
use qis_np_ops, only: covar_to_corr
use qis_dates, only: generate_dates_schedule, searchsorted_right
use qis_ewm, only: compute_ewm_covar_tensor
implicit none
private
public :: apply_pca, compute_pca_r2, compute_data_pca_r2, compute_eigen_portfolio_weights

contains

subroutine apply_pca(cmatrix, eigen_values, eigen_vectors, is_max_sign_positive, eigen_signs)
! apply_pca: eigenvalues (descending) and eigenvectors (columns) of a symmetric matrix
! (lower triangle read, as np.linalg.eigh). is_max_sign_positive (default) makes the
! largest-magnitude loading positive; eigen_signs(n) instead fixes the sign of the first loading
real(dp), intent(in) :: cmatrix(:, :)
real(dp), intent(out) :: eigen_values(:), eigen_vectors(:, :)
logical, intent(in), optional :: is_max_sign_positive
real(dp), intent(in), optional :: eigen_signs(:)
real(dp), allocatable :: lower(:, :), w(:), v(:, :)
integer :: n, i, j, k
logical :: msp
msp = .true.
if (present(is_max_sign_positive)) msp = is_max_sign_positive
n = size(cmatrix, 1)
allocate (lower(n, n), w(n), v(n, n))
do j = 1, n
   do i = 1, n
      if (i >= j) then
         lower(i, j) = cmatrix(i, j)
      else
         lower(i, j) = cmatrix(j, i)
      end if
   end do
end do
call sym_eig(lower, w, v, ascending=.true.)
do k = 1, n
   eigen_values(k) = w(n + 1 - k)
   eigen_vectors(:, k) = v(:, n + 1 - k)
end do
if (present(eigen_signs)) then
   if (size(eigen_signs) /= n) call qis_error("eigen_signs must have one entry per eigenvector")
   do k = 1, n
      if (sgn(eigen_vectors(1, k))*sgn(eigen_signs(k)) < 0.0_dp) &
         eigen_vectors(:, k) = -eigen_vectors(:, k)
   end do
else if (msp) then
   do k = 1, n
      j = maxloc(abs(eigen_vectors(:, k)), dim=1)
      if (eigen_vectors(j, k) < 0.0_dp) eigen_vectors(:, k) = -eigen_vectors(:, k)
   end do
end if
contains
   real(dp) function sgn(x)
   real(dp), intent(in) :: x
   if (x > 0.0_dp) then
      sgn = 1.0_dp
   else if (x < 0.0_dp) then
      sgn = -1.0_dp
   else
      sgn = 0.0_dp
   end if
   end function sgn
end subroutine apply_pca

function compute_pca_r2(cmatrix, is_cumulative) result(out)
! compute_pca_r2: eigenvalue shares nu_j / sum nu (cumulative with is_cumulative)
real(dp), intent(in) :: cmatrix(:, :)
logical, intent(in), optional :: is_cumulative
real(dp) :: out(size(cmatrix, 1))
real(dp) :: ev(size(cmatrix, 1)), evec(size(cmatrix, 1), size(cmatrix, 1)), s
integer :: k
call apply_pca(cmatrix, ev, evec)
s = sum(ev)
out = ev/s
if (present(is_cumulative)) then
   if (is_cumulative) then
      do k = 1, size(ev)
         out(k) = sum(ev(1:k))/s
      end do
   end if
end if
end function compute_pca_r2

subroutine compute_data_pca_r2(dates, data, sample_dates, pca_r2s, freq, start_date, end_date, &
   ewm_lambda, is_corr)
! compute_data_pca_r2: explained-variance shares of the zero-seeded EWM correlation (or
! second-moment) tensor at the sampling dates of freq over [start_date, end_date] (default the
! span of the data); each sampling date takes the last row on or before it. pca_r2s(k, n)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: data(:, :)
integer, allocatable, intent(out) :: sample_dates(:)
real(dp), allocatable, intent(out) :: pca_r2s(:, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: start_date, end_date
real(dp), intent(in), optional :: ewm_lambda
logical, intent(in), optional :: is_corr
real(dp), allocatable :: tensor(:, :, :)
character(len=:), allocatable :: fr
real(dp) :: lam
integer :: sd, ed, k, idx
logical :: ic
fr = 'ME'
if (present(freq)) fr = freq
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
ic = .true.
if (present(is_corr)) ic = is_corr
sd = dates(1)
ed = dates(size(dates))
if (present(start_date)) sd = start_date
if (present(end_date)) ed = end_date
tensor = compute_ewm_covar_tensor(data, ewm_lambda=lam, is_corr=ic)
sample_dates = generate_dates_schedule(sd, ed, fr)
allocate (pca_r2s(size(sample_dates), size(data, 2)))
do k = 1, size(sample_dates)
   idx = searchsorted_right(dates, sample_dates(k))
   if (idx < 1) call qis_error("compute_data_pca_r2: sampling date before the data")
   pca_r2s(k, :) = compute_pca_r2(tensor(idx, :, :))
end do
end subroutine compute_data_pca_r2

function compute_eigen_portfolio_weights(covar) result(weights)
! compute_eigen_portfolio_weights: principal portfolios of the correlation matrix, one per row
! (descending eigenvalue), scaled to unit variance w_ij = v_ij / (sigma_i sqrt(lambda_j))
real(dp), intent(in) :: covar(:, :)
real(dp) :: weights(size(covar, 1), size(covar, 1))
real(dp) :: corr(size(covar, 1), size(covar, 1)), vols(size(covar, 1)), ev(size(covar, 1)), &
   evec(size(covar, 1), size(covar, 1)), tol
integer :: i, j, n
n = size(covar, 1)
corr = covar_to_corr(covar)
if (.not. all(is_finite(corr))) &
   call qis_error("unit-variance eigen-portfolios require finite, positive asset variances")
do i = 1, n
   vols(i) = sqrt(covar(i, i))
end do
call apply_pca(corr, ev, evec, is_max_sign_positive=.true.)
tol = 100.0_dp*epsilon(1.0_dp)*max(1.0_dp, maxval(abs(ev)))
if (any(ev <= tol)) call qis_error( &
   "unit-variance eigen-portfolios require materially positive correlation eigenvalues")
do j = 1, n
   do i = 1, n
      weights(j, i) = evec(i, j)/(vols(i)*sqrt(ev(j)))
   end do
end do
end function compute_eigen_portfolio_weights

end module qis_pca
