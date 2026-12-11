! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/linear/corr_cov_matrix.py: rolling EWM covariance on a rebalancing
! schedule, pairwise (masked) covariance / correlation, EWM correlation paths of column pairs,
! correlation to a pivot row and eigenvalue clipping.
!
! Panels are x(t, n): rows = dates, columns = assets; tensors are a(t, n, n). NaN = missing.
module qis_corr_cov_matrix
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_linalg, only: sym_eig
use qis_dates, only: generate_rebalancing_indicators, infer_annualisation_factor
use qis_timeseries, only: tseries
use qis_returns, only: to_returns
use qis_ewm, only: compute_ewm, compute_ewm_covar_tensor, compute_ewm_covar_tensor_vol_norm_returns, &
   compute_ewm_corr_pairs, compute_ewm_corr_top_row, set_init_dim2, INIT_ZERO, NAN_ZERO_FILL, covar_update_xy
implicit none
private

! CorrMatrixOutput
integer, parameter, public :: CORR_FULL = 1, CORR_TOP_ROW = 2, CORR_SUB_TOP = 3

public :: estimate_rolling_ewma_covar, np_corrcoef, compute_path_corr, &
   compute_masked_covar_corr, corr_to_pivot_row, compute_ewm_corr_df, &
   compute_ewm_corr_single, matrix_regularization

contains

subroutine estimate_rolling_ewma_covar(prices, covar_dates, covars, returns_freq, &
   rebalancing_freq, span, is_apply_vol_normalised_returns, demean, apply_an_factor, &
   warmup_period, start_date, end_date)
! estimate_rolling_ewma_covar: EWM covariance of log returns at returns_freq, sampled on the
! rebalancing_freq schedule; covars(k, n, n) is the (annualised) matrix at covar_dates(k).
! start_date / end_date are the bounds of time_period (absent = not applied);
! warmup_period absent means None
type(tseries), intent(in) :: prices
integer, allocatable, intent(out) :: covar_dates(:)
real(dp), allocatable, intent(out) :: covars(:, :, :)
character(len=*), intent(in), optional :: returns_freq, rebalancing_freq
real(dp), intent(in), optional :: span
logical, intent(in), optional :: is_apply_vol_normalised_returns, demean, apply_an_factor
integer, intent(in), optional :: warmup_period, start_date, end_date
type(tseries) :: returns
character(len=:), allocatable :: rfreq, bfreq
real(dp) :: sp, lam, an_factor
logical :: vol_norm, dm, ann
real(dp), allocatable :: x(:, :), prior_mean(:, :), tensor(:, :, :), tnorm(:, :, :), vol(:, :), &
   last(:, :)
logical, allocatable :: upd(:, :)
integer, allocatable :: num_returns(:, :)
logical, allocatable :: flags(:), available(:)
integer :: t, n, i, j, k, nk, wp, sd, ed, kb, q
integer, parameter :: nblk = 32
real(dp), allocatable :: buf(:, :, :)
rfreq = 'W-WED'
if (present(returns_freq)) rfreq = returns_freq
bfreq = 'QE'
if (present(rebalancing_freq)) bfreq = rebalancing_freq
sp = 52.0_dp
if (present(span)) sp = span
vol_norm = .false.
if (present(is_apply_vol_normalised_returns)) vol_norm = is_apply_vol_normalised_returns
dm = .true.
if (present(demean)) dm = demean
ann = .true.
if (present(apply_an_factor)) ann = apply_an_factor
wp = 0
if (present(warmup_period)) wp = warmup_period

returns = to_returns(prices, is_log_returns=.true., drop_first=.true., freq=rfreq)
t = size(returns%x, 1)
n = size(returns%x, 2)
if (dm) then
   lam = 1.0_dp - 2.0_dp/(sp + 1.0_dp)
   prior_mean = compute_ewm(returns%x, span=sp, init_type=INIT_ZERO)
   x = sqrt(0.5_dp*(1.0_dp + lam))*((returns%x - prior_mean)/lam)
else
   x = returns%x
end if
if (vol_norm) then
   allocate (tensor(t, n, n), tnorm(t, n, n), vol(t, n))
   call compute_ewm_covar_tensor_vol_norm_returns(x, tensor, tnorm, vol, span=sp, &
      nan_backfill=NAN_ZERO_FILL)
end if
! assets are available once they have more than warmup_period returns
allocate (num_returns(t, n))
do j = 1, n
   k = 0
   do i = 1, t
      if (is_finite(returns%x(i, j))) k = k + 1
      num_returns(i, j) = k
   end do
end do
flags = generate_rebalancing_indicators(returns%dates, bfreq)
if (ann) then
   an_factor = infer_annualisation_factor(returns%dates)
else
   an_factor = 1.0_dp
end if
sd = returns%dates(1)
ed = returns%dates(t)
if (present(start_date)) sd = start_date
if (present(end_date)) ed = end_date
nk = 0
do i = 1, t
   if (flags(i) .and. returns%dates(i) >= sd .and. returns%dates(i) <= ed) nk = nk + 1
end do
allocate (covar_dates(nk), covars(nk, n, n), available(n))
! without vol normalisation the EWM covariance recursion (compute_ewm_covar_tensor with
! NAN_ZERO_FILL, zero start) runs here and only the matrices at the selected dates are kept,
! instead of materialising the (t, n, n) tensor
if (.not. vol_norm) then
   allocate (last(n, n), upd(n, n))
   last = 0.0_dp
   lam = 1.0_dp - 2.0_dp/(sp + 1.0_dp)
end if
! the matrices are collected for blocks of nblk selected dates and written to covars(k, :, :)
! in contiguous runs along k (one date at a time is a stride-nk write of every entry)
allocate (buf(nblk, n, n))
k = 0
kb = 0
do i = 1, t
   if (.not. vol_norm) call covar_update_xy(last, x(i, :), x(i, :), lam, NAN_ZERO_FILL)
   if (.not. (flags(i) .and. returns%dates(i) >= sd .and. returns%dates(i) <= ed)) cycle
   k = k + 1
   kb = kb + 1
   covar_dates(k) = returns%dates(i)
   available = num_returns(i, :) > wp
   do j = 1, n
      do q = 1, n
         if (available(q) .and. available(j)) then
            if (vol_norm) then
               buf(kb, q, j) = an_factor*tensor(i, q, j)
            else
               buf(kb, q, j) = an_factor*last(q, j)
            end if
         else
            buf(kb, q, j) = nan()
         end if
      end do
   end do
   if (kb == nblk .or. k == nk) then
      do j = 1, n
         do q = 1, n
            covars(k - kb + 1:k, q, j) = buf(1:kb, q, j)
         end do
      end do
      kb = 0
   end if
end do
end subroutine estimate_rolling_ewma_covar

real(dp) function np_corrcoef(a1, a2) result(c)
! np.corrcoef(a1, a2)[0][1]: Pearson correlation (ddof cancels), NaN propagates, clipped to
! [-1, 1]
real(dp), intent(in) :: a1(:), a2(:)
real(dp) :: m1, m2, s11, s22, s12
integer :: n
n = size(a1)
if (n == 0) then
   c = nan()
   return
end if
m1 = sum(a1)/n
m2 = sum(a2)/n
s11 = sum((a1 - m1)**2)/(n - 1)
s22 = sum((a2 - m2)**2)/(n - 1)
s12 = sum((a1 - m1)*(a2 - m2))/(n - 1)
c = s12/sqrt(s11)/sqrt(s22)
if (is_finite(c)) c = max(-1.0_dp, min(1.0_dp, c))
end function np_corrcoef

function compute_path_corr(a1, a2) result(acorr)
! compute_path_corr: correlation between matching columns of a1 and a2
real(dp), intent(in) :: a1(:, :), a2(:, :)
real(dp) :: acorr(size(a1, 2))
integer :: j
do j = 1, size(a1, 2)
   acorr(j) = np_corrcoef(a1(:, j), a2(:, j))
end do
end function compute_path_corr

function compute_masked_covar_corr(data, is_covar, bias) result(covar)
! compute_masked_covar_corr: pairwise-complete covariance (pandas DataFrame.cov, ddof=1, or
! the overlap count with bias) or correlation (DataFrame.corr) when data have NaN; the
! common-sample np.cov / np.corrcoef otherwise
real(dp), intent(in) :: data(:, :)
logical, intent(in), optional :: is_covar, bias
real(dp) :: covar(size(data, 2), size(data, 2))
logical :: cv, bs, has_nan, ok(size(data, 1))
integer :: i, j, nij, n, t
real(dp) :: mi, mj, sij, sii, sjj
cv = .true.
if (present(is_covar)) cv = is_covar
bs = .false.
if (present(bias)) bs = bias
n = size(data, 2)
t = size(data, 1)
has_nan = any(is_nan(data))
do j = 1, n
   do i = 1, n
      if (has_nan) then
         ok = .not. (is_nan(data(:, i)) .or. is_nan(data(:, j)))
      else
         ok = .true.
      end if
      nij = count(ok)
      if (nij == 0) then
         covar(i, j) = nan()
         cycle
      end if
      mi = sum(data(:, i), mask=ok)/nij
      mj = sum(data(:, j), mask=ok)/nij
      sij = sum((data(:, i) - mi)*(data(:, j) - mj), mask=ok)
      if (cv) then
         if (bs) then
            if (has_nan .and. nij < 2) then
               covar(i, j) = nan()
            else
               covar(i, j) = sij/nij
            end if
         else
            if (nij < 2) then
               covar(i, j) = nan()
            else
               covar(i, j) = sij/(nij - 1)
            end if
         end if
      else
         sii = sum((data(:, i) - mi)**2, mask=ok)
         sjj = sum((data(:, j) - mj)**2, mask=ok)
         if (nij < 2 .and. has_nan) then
            covar(i, j) = nan()
         else
            covar(i, j) = sij/sqrt(sii*sjj)
            if (.not. has_nan .and. is_finite(covar(i, j))) &
               covar(i, j) = max(-1.0_dp, min(1.0_dp, covar(i, j)))
         end if
      end if
   end do
end do
end function compute_masked_covar_corr

function corr_to_pivot_row(pivot, data, is_normalized, vol_scalers) result(corrs)
! corr_to_pivot_row: uncentred correlation of the pivot returns with each column of data;
! vol_scalers(n, 2) holds [pivot vol, asset vol] per column
real(dp), intent(in) :: pivot(:), data(:, :)
logical, intent(in), optional :: is_normalized
real(dp), intent(in), optional :: vol_scalers(:, :)
real(dp) :: corrs(size(data, 2))
real(dp) :: cross(size(pivot)), std2, num_sum
logical :: cond(size(pivot)), norm
integer :: j
norm = .true.
if (present(is_normalized)) norm = is_normalized
do j = 1, size(data, 2)
   cross = pivot*data(:, j)
   cond = .not. is_nan(cross)
   if (present(vol_scalers)) then
      std2 = count(cond)*vol_scalers(j, 1)*vol_scalers(j, 2)
   else if (norm) then
      if (any(cond)) then
         std2 = sqrt(nansum1(pivot**2, cond)*nansum1(data(:, j)**2, cond))
      else
         std2 = sqrt(nansum1(pivot**2, cond .or. .true.)*nansum1(data(:, j)**2, cond .or. .true.))
      end if
   else
      std2 = 1.0_dp
   end if
   num_sum = nansum1(cross, cond .or. .true.)
   if (.not. is_nan(std2) .and. .not. abs(std2) <= 1.0e-8_dp .and. .not. is_nan(num_sum)) then
      corrs(j) = num_sum/std2
   else
      corrs(j) = nan()
   end if
end do
contains
   real(dp) function nansum1(x, mask)
   real(dp), intent(in) :: x(:)
   logical, intent(in) :: mask(:)
   nansum1 = sum(x, mask=mask .and. .not. is_nan(x))
   end function nansum1
end function corr_to_pivot_row

function compute_ewm_corr_df(df, corr_matrix_output, span, ewm_lambda, init_value, init_type) &
   result(corrs)
! compute_ewm_corr_df: uncentred EWM correlation path of each requested pair of columns,
! shape (t, npairs). FULL / SUB_TOP: pairs (i, j), j < i, ordered by i then j;
! TOP_ROW: pairs (1, j), j > 1
real(dp), intent(in) :: df(:, :)
integer, intent(in), optional :: corr_matrix_output, init_type
real(dp), intent(in), optional :: span, ewm_lambda, init_value(:, :)
real(dp), allocatable :: corrs(:, :)
real(dp), allocatable :: corr(:, :, :), seed(:, :)
integer :: cmo, n, t, i, j, k
real(dp) :: lam
cmo = CORR_FULL
if (present(corr_matrix_output)) cmo = corr_matrix_output
n = size(df, 2)
t = size(df, 1)
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
if (present(init_value)) then
   seed = init_value
else
   seed = set_init_dim2(n, init_type)
end if
if (.not. present(init_value) .and. n > 1) then
   if (cmo == CORR_TOP_ROW) then
      if (present(span)) then
         corrs = compute_ewm_corr_top_row(df, span=span)
      else
         corrs = compute_ewm_corr_top_row(df, ewm_lambda=lam)
      end if
      corrs = corrs(:, 2:)
   else
      if (present(span)) then
         corrs = compute_ewm_corr_pairs(df, span=span)
      else
         corrs = compute_ewm_corr_pairs(df, ewm_lambda=lam)
      end if
   end if
   return
end if
if (present(span)) then
   corr = compute_ewm_covar_tensor(df, span=span, is_corr=.true., covar0=seed)
else
   corr = compute_ewm_covar_tensor(df, ewm_lambda=lam, is_corr=.true., covar0=seed)
end if
if (cmo == CORR_TOP_ROW) then
   allocate (corrs(t, max(n - 1, 0)))
   do j = 2, n
      corrs(:, j - 1) = corr(:, 1, j)
   end do
else
   allocate (corrs(t, n*(n - 1)/2))
   k = 0
   do i = 1, n
      do j = 1, i - 1
         k = k + 1
         corrs(:, k) = corr(:, i, j)
      end do
   end do
end if
end function compute_ewm_corr_df

function compute_ewm_corr_single(returns, ewm_lambda, span) result(corr)
! compute_ewm_corr_single: uncentred EWM correlation path of a two-column panel
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: ewm_lambda, span
real(dp) :: corr(size(returns, 1))
real(dp), allocatable :: c(:, :)
real(dp) :: lam
if (size(returns, 2) /= 2) call qis_error("compute_ewm_corr_single: should be two columns")
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
if (present(span)) lam = 1.0_dp - 2.0_dp/(1.0_dp + span)
c = compute_ewm_corr_df(returns, CORR_SUB_TOP, ewm_lambda=lam)
corr = c(:, 1)
end function compute_ewm_corr_single

function matrix_regularization(covar, cut) result(covar_a)
! matrix_regularization: eigenvalues at or below cut are set to zero
real(dp), intent(in) :: covar(:, :)
real(dp), intent(in), optional :: cut
real(dp) :: covar_a(size(covar, 1), size(covar, 1))
real(dp), allocatable :: w(:), v(:, :), lower(:, :)
real(dp) :: c
integer :: i, j, n
c = 1.0e-5_dp
if (present(cut)) c = cut
n = size(covar, 1)
allocate (w(n), v(n, n), lower(n, n))
! eigh reads the lower triangle only
do j = 1, n
   do i = 1, n
      if (i >= j) then
         lower(i, j) = covar(i, j)
      else
         lower(i, j) = covar(j, i)
      end if
   end do
end do
call sym_eig(lower, w, v, ascending=.true.)
where (.not. (w > c)) w = 0.0_dp
covar_a = matmul(v*spread(w, 1, n), transpose(v))
end function matrix_regularization

end module qis_corr_cov_matrix
