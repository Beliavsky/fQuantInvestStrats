! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/linear/auto_corr.py: sample ACF / PACF (the statsmodels acf with
! adjusted=False and pacf with its default 'ywadjusted' method), lagged Pearson
! autocorrelations, EWM autocorrelation states and block autocorrelations
! (with the integer-index resampling of qis/utils/df_freq.df_resample_at_int_index).
!
! Panels are x(t, n): rows = dates, columns = series. NaN = missing.
module qis_auto_corr
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_linalg, only: solve, pinv_sym
use qis_np_ops, only: nanmean, nanstd, nanmedian, ffill
use qis_ewm, only: compute_rolling_mean_adj, compute_ewm, NAN_FFILL, NAN_DEFLATED_FFILL, &
   INIT_ZERO, INIT_VAR, MEAN_ADJ_EWMA
use qis_corr_cov_matrix, only: np_corrcoef
implicit none
private

! aggregation_type of compute_ewm_matrix_autocorr
integer, parameter, public :: AGG_MEAN = 1, AGG_MEDIAN = 2

public :: sm_acf, sm_pacf, estimate_acf_from_path, estimate_acf_from_paths, &
   compute_autocorr_df, compute_path_lagged_corr, compute_path_lagged_corr_given_lags, &
   compute_path_autocorr, compute_path_autocorr_given_lags, compute_ewm_matrix_autocorr, &
   compute_ewm_matrix_autocorr_df, compute_ewm_vector_autocorr, compute_ewm_vector_autocorr_df, &
   compute_autocorrelation_at_int_periods, df_resample_at_int_index

interface compute_ewm_vector_autocorr
   module procedure compute_ewm_vector_autocorr_2d, compute_ewm_vector_autocorr_1d
end interface compute_ewm_vector_autocorr

contains

function sm_acf(x, nlags) result(acf)
! statsmodels.tsa.stattools.acf(x, nlags) (adjusted=False): autocovariances about the mean
! divided by n, normalised by lag 0; entries 0..nlags
real(dp), intent(in) :: x(:)
integer, intent(in) :: nlags
real(dp) :: acf(0:nlags)
real(dp) :: xd(size(x)), acov0
integer :: n, k
n = size(x)
xd = x - sum(x)/n
acov0 = sum(xd*xd)/n
do k = 0, nlags
   acf(k) = (sum(xd(1:n - k)*xd(k + 1:n))/n)/acov0
end do
end function sm_acf

function sm_pacf(x, nlags) result(pacf)
! statsmodels.tsa.stattools.pacf(x, nlags) with the default method 'ywadjusted': the last
! Yule-Walker coefficient of the AR(k) fit with autocovariances divided by n - k
real(dp), intent(in) :: x(:)
integer, intent(in) :: nlags
real(dp) :: pacf(0:nlags)
real(dp) :: xd(size(x)), r(0:nlags)
real(dp), allocatable :: rm(:, :), rho(:), sol(:, :)
integer :: n, k, i, j
logical :: ok
n = size(x)
xd = x - sum(x)/n
r(0) = sum(xd**2)/n
do k = 1, nlags
   r(k) = sum(xd(1:n - k)*xd(k + 1:n))/(n - k)
end do
pacf(0) = 1.0_dp
do k = 1, nlags
   allocate (rm(k, k))
   do j = 1, k
      do i = 1, k
         rm(i, j) = r(abs(i - j))
      end do
   end do
   sol = solve(rm, reshape(r(1:k), [k, 1]), ok)
   if (ok) then
      rho = sol(:, 1)
   else
      rho = matmul(pinv_sym(rm), r(1:k))
   end if
   pacf(k) = rho(k)
   deallocate (rm)
end do
end function sm_pacf

subroutine estimate_acf_from_path(path, acfs, pacfs, nlags)
! estimate_acf_from_path: acf and pacf at lags 1..nlags of the finite values; NaN unless more
! than 2 nlags finite values remain
real(dp), intent(in) :: path(:)
real(dp), allocatable, intent(out) :: acfs(:), pacfs(:)
integer, intent(in), optional :: nlags
real(dp), allocatable :: data(:), a(:)
integer :: nl
nl = 10
if (present(nlags)) nl = nlags
data = pack(path, .not. is_nan(path))
allocate (acfs(nl), pacfs(nl))
if (size(data) > 2.0_dp*nl) then
   a = sm_pacf(data, nl)
   pacfs = a(2:)
   a = sm_acf(data, nl)
   acfs = a(2:)
else
   acfs = nan()
   pacfs = nan()
end if
end subroutine estimate_acf_from_path

subroutine estimate_acf_from_paths(paths, acfs, m_acf, std_acf, nlags, is_pacf)
! estimate_acf_from_paths: table (nlags+1, n) of pacf (default) or acf per column, lag 0
! included, with its nanmean and nanstd (ddof=0) across columns
real(dp), intent(in) :: paths(:, :)
real(dp), allocatable, intent(out) :: acfs(:, :), m_acf(:), std_acf(:)
integer, intent(in), optional :: nlags
logical, intent(in), optional :: is_pacf
real(dp), allocatable :: data(:)
integer :: nl, j, i
logical :: ip
nl = 10
if (present(nlags)) nl = nlags
ip = .true.
if (present(is_pacf)) ip = is_pacf
allocate (acfs(nl + 1, size(paths, 2)), m_acf(nl + 1), std_acf(nl + 1))
do j = 1, size(paths, 2)
   data = pack(paths(:, j), .not. is_nan(paths(:, j)))
   if (size(data) > 2.0_dp*nl) then
      if (ip) then
         acfs(:, j) = sm_pacf(data, nl)
      else
         acfs(:, j) = sm_acf(data, nl)
      end if
   else
      acfs(:, j) = nan()
   end if
end do
do i = 1, nl + 1
   m_acf(i) = nanmean(acfs(i, :))
   std_acf(i) = nanstd(acfs(i, :))
end do
end subroutine estimate_acf_from_paths

function compute_path_lagged_corr(a1, a2, num_lags) result(acorr)
! compute_path_lagged_corr: corr(a1[k:], a2[:-k]) for k = 0..num_lags-1
real(dp), intent(in) :: a1(:), a2(:)
integer, intent(in), optional :: num_lags
real(dp), allocatable :: acorr(:)
integer :: nl, k, t
nl = 20
if (present(num_lags)) nl = num_lags
t = size(a1)
allocate (acorr(nl))
acorr = 1.0_dp
if (nl > 0) acorr(1) = np_corrcoef(a1, a2)
do k = 1, nl - 1
   acorr(k + 1) = np_corrcoef(a1(k + 1:t), a2(1:t - k))
end do
end function compute_path_lagged_corr

function compute_path_lagged_corr_given_lags(a1, a2, lags) result(acorr)
! compute_path_lagged_corr_given_lags: corr(a1[k:], a2[:-k]) at the given lags
real(dp), intent(in) :: a1(:), a2(:)
integer, intent(in), optional :: lags(:)
real(dp), allocatable :: acorr(:)
integer, allocatable :: lg(:)
integer :: i, k, t
if (present(lags)) then
   lg = lags
else
   lg = [1, 5, 10]
end if
t = size(a1)
allocate (acorr(size(lg)))
do i = 1, size(lg)
   k = lg(i)
   if (k == 0) then
      acorr(i) = np_corrcoef(a1, a2)
   else
      acorr(i) = np_corrcoef(a1(k + 1:t), a2(1:t - k))
   end if
end do
end function compute_path_lagged_corr_given_lags

function compute_path_autocorr(a, num_lags) result(acfs)
! compute_path_autocorr: lagged autocorrelation of each column at lags 0..num_lags-1,
! shape (num_lags, n); lag 0 is one by definition
real(dp), intent(in) :: a(:, :)
integer, intent(in), optional :: num_lags
real(dp), allocatable :: acfs(:, :)
integer :: nl, j
nl = 20
if (present(num_lags)) nl = num_lags
allocate (acfs(nl, size(a, 2)))
do j = 1, size(a, 2)
   acfs(:, j) = compute_path_lagged_corr(a(:, j), a(:, j), nl)
end do
if (nl > 0) acfs(1, :) = 1.0_dp
end function compute_path_autocorr

function compute_autocorr_df(df, num_lags) result(acfs)
! compute_autocorr_df: compute_path_autocorr indexed by lag 0..num_lags-1
real(dp), intent(in) :: df(:, :)
integer, intent(in), optional :: num_lags
real(dp), allocatable :: acfs(:, :)
acfs = compute_path_autocorr(df, num_lags)
end function compute_autocorr_df

function compute_path_autocorr_given_lags(a, lags) result(acfs)
! compute_path_autocorr_given_lags: shape (n, len(lags)); a lag of 0 gives one
real(dp), intent(in) :: a(:, :)
integer, intent(in), optional :: lags(:)
real(dp), allocatable :: acfs(:, :)
integer, allocatable :: lg(:)
integer :: j, i
if (present(lags)) then
   lg = lags
else
   lg = [1, 5, 10]
end if
allocate (acfs(size(a, 2), size(lg)))
do j = 1, size(a, 2)
   acfs(j, :) = compute_path_lagged_corr_given_lags(a(:, j), a(:, j), lg)
end do
do i = 1, size(lg)
   if (lg(i) == 0) acfs(:, i) = 1.0_dp
end do
end function compute_path_autocorr_given_lags

subroutine compute_ewm_matrix_autocorr(a, trace_cov, trace_off, ewm_lambda, covar0, lag, &
   aggregation_type, is_normalize)
! compute_ewm_matrix_autocorr: EWM lagged cross moments G_t and contemporaneous moments C_t,
! aggregated to the diagonal and off-diagonal (AGG_MEAN) or medians (AGG_MEDIAN)
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: trace_cov(:), trace_off(:)
real(dp), intent(in), optional :: ewm_lambda, covar0(:, :)
integer, intent(in), optional :: lag, aggregation_type
logical, intent(in), optional :: is_normalize
real(dp) :: lam, covar(size(a, 2), size(a, 2)), auto_covar(size(a, 2), size(a, 2)), &
   ac(size(a, 2), size(a, 2)), d(size(a, 2))
integer :: n, t, lg, agg, idx, i, j, num_off_diag
logical :: norm
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
lg = 1
if (present(lag)) lg = lag
agg = AGG_MEAN
if (present(aggregation_type)) agg = aggregation_type
norm = .true.
if (present(is_normalize)) norm = is_normalize
n = size(a, 2)
t = size(a, 1)
num_off_diag = n*(n - 1)
if (present(covar0)) then
   covar = covar0
   auto_covar = covar0
else
   covar = 0.0_dp
   auto_covar = 0.0_dp
end if
trace_cov = nan()
trace_off = nan()
do idx = lg + 1, t
   do j = 1, n
      do i = 1, n
         auto_covar(i, j) = (1.0_dp - lam)*a(idx - lg, i)*a(idx, j) + lam*auto_covar(i, j)
         covar(i, j) = (1.0_dp - lam)*a(idx, i)*a(idx, j) + lam*covar(i, j)
      end do
   end do
   if (norm) then
      ac = auto_covar/covar
   else
      ac = auto_covar
   end if
   do i = 1, n
      d(i) = ac(i, i)
   end do
   if (agg == AGG_MEAN) then
      trace_cov(idx) = sum(d, mask=.not. is_nan(d))/n
      if (num_off_diag > 0) then
         trace_off(idx) = (sum(ac, mask=.not. is_nan(ac)) - sum(d, mask=.not. is_nan(d))) &
            /num_off_diag
      end if
   else
      trace_cov(idx) = nanmedian(d)
      trace_off(idx) = nanmedian(reshape(ac, [n*n]))
   end if
end do
end subroutine compute_ewm_matrix_autocorr

subroutine compute_ewm_matrix_autocorr_df(data, out_rows, diagonal, off_diag, ewm_lambda, &
   mean_adj_type, lag, aggregation_type, is_normalize)
! compute_ewm_matrix_autocorr_df: forward-fill, drop rows with any NaN (out_rows are the
! retained row indices), remove the mean (default EWMA) and aggregate the EWM autocorrelation
real(dp), intent(in) :: data(:, :)
integer, allocatable, intent(out) :: out_rows(:)
real(dp), allocatable, intent(out) :: diagonal(:), off_diag(:)
real(dp), intent(in), optional :: ewm_lambda
integer, intent(in), optional :: mean_adj_type, lag, aggregation_type
logical, intent(in), optional :: is_normalize
real(dp), allocatable :: filled(:, :), x(:, :)
real(dp) :: lam
integer :: mat, i
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
mat = MEAN_ADJ_EWMA
if (present(mean_adj_type)) mat = mean_adj_type
if (size(data, 1) == 1) call qis_error('data must be time series')
filled = ffill(data)
out_rows = pack([(i, i=1, size(data, 1))], [(.not. any(is_nan(filled(i, :))), i=1, size(data, 1))])
filled = filled(out_rows, :)
x = compute_rolling_mean_adj(filled, mean_adj_type=mat, ewm_lambda=lam)
allocate (diagonal(size(out_rows)), off_diag(size(out_rows)))
call compute_ewm_matrix_autocorr(x, diagonal, off_diag, ewm_lambda=lam, lag=lag, &
   aggregation_type=aggregation_type, is_normalize=is_normalize)
end subroutine compute_ewm_matrix_autocorr_df

function compute_ewm_vector_autocorr_2d(a, span, ewm_lambda, lag, is_normalize, nan_backfill, &
   var_init_type) result(autocorr)
! compute_ewm_vector_autocorr: EWM lagged moment over EWM second moment, column by column,
! shape (t, n); NaN for the first lag rows and where the second moment is not positive
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: lag, nan_backfill, var_init_type
logical, intent(in), optional :: is_normalize
real(dp) :: autocorr(size(a, 1), size(a, 2))
real(dp), dimension(size(a, 2)) :: last_auto, last_cov, cur_auto, cur_cov, fill_a, fill_c
real(dp) :: lam
integer :: lg, nb, vit, idx, j, t, n
logical :: norm
call vector_autocorr_args(span, ewm_lambda, lag, is_normalize, nan_backfill, var_init_type, &
   lam, lg, norm, nb, vit)
t = size(a, 1)
n = size(a, 2)
last_auto = 0.0_dp
last_cov = 0.0_dp
if (vit == INIT_VAR) then
   do j = 1, n
      last_cov(j) = nanvar0(a(:, j))
   end do
end if
autocorr = nan()
do idx = lg + 1, t
   cur_auto = (1.0_dp - lam)*(a(idx - lg, :)*a(idx, :)) + lam*last_auto
   cur_cov = (1.0_dp - lam)*(a(idx, :)*a(idx, :)) + lam*last_cov
   select case (nb)
   case (NAN_FFILL)
      fill_a = last_auto
      fill_c = last_cov
   case (NAN_DEFLATED_FFILL)
      fill_a = lam*last_auto
      fill_c = lam*last_cov
   case default
      fill_a = 0.0_dp
      fill_c = 0.0_dp
   end select
   where (.not. is_finite(cur_auto)) cur_auto = fill_a
   where (.not. is_finite(cur_cov)) cur_cov = fill_c
   last_auto = cur_auto
   last_cov = cur_cov
   if (norm) then
      where (cur_cov > 0.0_dp)
         autocorr(idx, :) = cur_auto/cur_cov
      elsewhere
         autocorr(idx, :) = nan()
      end where
   else
      autocorr(idx, :) = cur_auto
   end if
end do
end function compute_ewm_vector_autocorr_2d

function compute_ewm_vector_autocorr_1d(a, span, ewm_lambda, lag, is_normalize, nan_backfill, &
   var_init_type) result(autocorr)
! compute_ewm_vector_autocorr for a 1-d series: both states are filled when the lagged
! moment is not finite; shape (t, 1) as in Python
real(dp), intent(in) :: a(:)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: lag, nan_backfill, var_init_type
logical, intent(in), optional :: is_normalize
real(dp) :: autocorr(size(a), 1)
real(dp) :: lam, last_auto, last_cov, cur_auto, cur_cov
integer :: lg, nb, vit, idx
logical :: norm
call vector_autocorr_args(span, ewm_lambda, lag, is_normalize, nan_backfill, var_init_type, &
   lam, lg, norm, nb, vit)
last_auto = 0.0_dp
last_cov = 0.0_dp
if (vit == INIT_VAR) last_cov = nanvar0(a)
autocorr = nan()
do idx = lg + 1, size(a)
   cur_auto = (1.0_dp - lam)*(a(idx - lg)*a(idx)) + lam*last_auto
   cur_cov = (1.0_dp - lam)*(a(idx)*a(idx)) + lam*last_cov
   if (.not. is_finite(cur_auto)) then
      select case (nb)
      case (NAN_FFILL)
         cur_auto = last_auto
         cur_cov = last_cov
      case (NAN_DEFLATED_FFILL)
         cur_auto = lam*last_auto
         cur_cov = lam*last_cov
      case default
         cur_auto = 0.0_dp
         cur_cov = 0.0_dp
      end select
   end if
   last_auto = cur_auto
   last_cov = cur_cov
   if (norm) then
      if (cur_cov > 0.0_dp) then
         autocorr(idx, 1) = cur_auto/cur_cov
      else
         autocorr(idx, 1) = nan()
      end if
   else
      autocorr(idx, 1) = cur_auto
   end if
end do
end function compute_ewm_vector_autocorr_1d

subroutine vector_autocorr_args(span, ewm_lambda, lag, is_normalize, nan_backfill, &
   var_init_type, lam, lg, norm, nb, vit)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: lag, nan_backfill, var_init_type
logical, intent(in), optional :: is_normalize
real(dp), intent(out) :: lam
integer, intent(out) :: lg, nb, vit
logical, intent(out) :: norm
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
if (present(span)) lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
lg = 1
if (present(lag)) lg = lag
norm = .true.
if (present(is_normalize)) norm = is_normalize
nb = NAN_FFILL
if (present(nan_backfill)) nb = nan_backfill
vit = INIT_ZERO
if (present(var_init_type)) vit = var_init_type
if (vit /= INIT_ZERO .and. vit /= INIT_VAR) &
   call qis_error("var_init_type must be InitType.ZERO or InitType.VAR")
end subroutine vector_autocorr_args

real(dp) function nanvar0(x)
! np.nanvar (ddof=0)
real(dp), intent(in) :: x(:)
real(dp) :: m
integer :: k
k = count(.not. is_nan(x))
if (k == 0) then
   nanvar0 = nan()
   return
end if
m = sum(x, mask=.not. is_nan(x))/k
nanvar0 = sum((x - m)**2, mask=.not. is_nan(x))/k
end function nanvar0

function compute_ewm_vector_autocorr_df(data, span, lag, is_normalize, var_init_type) &
   result(autocorr)
! compute_ewm_vector_autocorr_df: EWM autocorrelation of data minus its EWM mean (default
! span 30)
real(dp), intent(in) :: data(:, :)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: lag, var_init_type
logical, intent(in), optional :: is_normalize
real(dp) :: autocorr(size(data, 1), size(data, 2))
real(dp) :: sp
sp = 30.0_dp
if (present(span)) sp = span
autocorr = compute_ewm_vector_autocorr_2d(data - compute_ewm(data, span=sp), span=sp, lag=lag, &
   is_normalize=is_normalize, var_init_type=var_init_type)
end function compute_ewm_vector_autocorr_df

subroutine df_resample_at_int_index(df, sampled, sampled_rows, sample_size, is_sum, &
   drop_incomplete_first)
! qis.utils.df_freq.df_resample_at_int_index: consecutive blocks of sample_size rows counted
! back from the last row; is_sum (default) aggregates with np.nansum, otherwise the last row of
! each block is taken (func=None). sampled_rows are the last row index of each block.
! drop_incomplete_first defaults to is_sum (pass .true. for a custom aggregating func)
real(dp), intent(in) :: df(:, :)
real(dp), allocatable, intent(out) :: sampled(:, :)
integer, allocatable, intent(out) :: sampled_rows(:)
integer, intent(in), optional :: sample_size
logical, intent(in), optional :: is_sum, drop_incomplete_first
integer :: ss, t, t0, nb, b, i, lo, hi, j
logical :: sm, drop
ss = 5
if (present(sample_size)) ss = sample_size
if (ss <= 0) call qis_error('sample_size must be a positive integer')
sm = .true.
if (present(is_sum)) sm = is_sum
drop = sm
if (present(drop_incomplete_first)) drop = drop_incomplete_first
t = size(df, 1)
if (ss == 1) then
   sampled = df
   sampled_rows = [(i, i=1, t)]
   return
end if
t0 = 0
if (drop) t0 = mod(t, ss)
! block of row r (0-based, after dropping): (T'-1)//ss - (T'-1-r)//ss
nb = (t - t0 + ss - 1)/ss
allocate (sampled(nb, size(df, 2)), sampled_rows(nb))
hi = t
do b = nb, 1, -1
   lo = max(t0 + 1, hi - ss + 1)
   sampled_rows(b) = hi
   do j = 1, size(df, 2)
      if (sm) then
         sampled(b, j) = sum(df(lo:hi, j), mask=.not. is_nan(df(lo:hi, j)))
      else
         sampled(b, j) = df(hi, j)
      end if
   end do
   hi = lo - 1
end do
end subroutine df_resample_at_int_index

function compute_autocorrelation_at_int_periods(data, span, is_returns, demean) result(autocorr)
! compute_autocorrelation_at_int_periods: lag-one Pearson autocorrelation of non-overlapping
! blocks of span rows (sums for returns, last values for levels)
real(dp), intent(in) :: data(:, :)
integer, intent(in), optional :: span
logical, intent(in), optional :: is_returns, demean
real(dp) :: autocorr(size(data, 2))
real(dp), allocatable :: rs(:, :), ac(:, :)
integer, allocatable :: rows(:)
integer :: sp, j
logical :: ir, dm
sp = 30
if (present(span)) sp = span
ir = .true.
if (present(is_returns)) ir = is_returns
dm = .true.
if (present(demean)) dm = demean
! both the nansum and the last-value lambda are aggregating funcs: the incomplete first
! block is dropped
call df_resample_at_int_index(data, rs, rows, sample_size=sp, is_sum=ir, &
   drop_incomplete_first=.true.)
if (dm) then
   do j = 1, size(rs, 2)
      rs(:, j) = rs(:, j) - nanmean(rs(:, j))
   end do
end if
ac = compute_path_autocorr(rs, num_lags=2)
autocorr = ac(2, :)
end function compute_autocorrelation_at_int_periods

end module qis_auto_corr
