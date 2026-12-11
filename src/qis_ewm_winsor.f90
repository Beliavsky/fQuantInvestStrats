! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/linear/ewm_winsor_outliers.py: outlier filtering and winsorising of a
! time series driven by the EWM score (x_t - m_t) / v_t.
! Data are x(t, n): rows are dates, columns are assets.
module qis_ewm_winsor
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_np_ops, only: nanquantile
use qis_ewm, only: compute_ewm, compute_ewm_vol
implicit none
private

! ReplacementType: what a rejected observation becomes
integer, parameter, public :: REPLACE_EWMA_MEAN = 1, REPLACE_NAN = 2, REPLACE_QUANTILES = 3
! OutlierPolicyTypes presets
integer, parameter, public :: OUTLIER_HARD_CEIL_POLICY = 1, OUTLIER_RANGE_CEIL_POLICY = 2, &
   OUTLIER_SOFT_RANGE_CEIL_POLICY = 3, OUTLIER_SOFT_POSITIVE_LOG_POLICY = 4

! OutlierPolicy: a cut is active only when its use_* flag is set (the Python None otherwise)
type, public :: outlier_policy
   real(dp) :: abs_ceil = 0.0_dp, abs_floor = 0.0_dp
   real(dp) :: std_abs_ceil = 0.0_dp, std_abs_floor = 0.0_dp
   real(dp) :: std_ewm_ceil = 0.0_dp, std_ewm_floor = 0.0_dp
   logical :: use_abs_ceil = .false., use_abs_floor = .false.
   logical :: use_std_abs_ceil = .false., use_std_abs_floor = .false.
   logical :: use_std_ewm_ceil = .false., use_std_ewm_floor = .false.
   real(dp) :: ewm_lambda = 0.94_dp
   logical :: is_log_transform = .false.
   integer :: nan_replacement_type = REPLACE_NAN
end type outlier_policy

public :: make_outlier_policy, outlier_policy_preset, score_of_move, filter_outliers, &
   ewm_insample_winsorising, compute_ewm_score, ewm_winsdor_markovian_score

contains

function make_outlier_policy(abs_ceil, abs_floor, std_abs_ceil, std_abs_floor, std_ewm_ceil, &
   std_ewm_floor, ewm_lambda, is_log_transform, nan_replacement_type) result(p)
! OutlierPolicy(...): absent cuts are None
real(dp), intent(in), optional :: abs_ceil, abs_floor, std_abs_ceil, std_abs_floor, &
   std_ewm_ceil, std_ewm_floor, ewm_lambda
logical, intent(in), optional :: is_log_transform
integer, intent(in), optional :: nan_replacement_type
type(outlier_policy) :: p
if (present(abs_ceil)) then
   p%abs_ceil = abs_ceil; p%use_abs_ceil = .true.
end if
if (present(abs_floor)) then
   p%abs_floor = abs_floor; p%use_abs_floor = .true.
end if
if (present(std_abs_ceil)) then
   p%std_abs_ceil = std_abs_ceil; p%use_std_abs_ceil = .true.
end if
if (present(std_abs_floor)) then
   p%std_abs_floor = std_abs_floor; p%use_std_abs_floor = .true.
end if
if (present(std_ewm_ceil)) then
   p%std_ewm_ceil = std_ewm_ceil; p%use_std_ewm_ceil = .true.
end if
if (present(std_ewm_floor)) then
   p%std_ewm_floor = std_ewm_floor; p%use_std_ewm_floor = .true.
end if
if (present(ewm_lambda)) p%ewm_lambda = ewm_lambda
if (present(is_log_transform)) p%is_log_transform = is_log_transform
if (present(nan_replacement_type)) p%nan_replacement_type = nan_replacement_type
end function make_outlier_policy

function outlier_policy_preset(preset) result(p)
! OutlierPolicyTypes: the ready-made policies
integer, intent(in) :: preset
type(outlier_policy) :: p
select case (preset)
case (OUTLIER_HARD_CEIL_POLICY, OUTLIER_RANGE_CEIL_POLICY)
   p = make_outlier_policy(abs_floor=0.0001_dp, std_abs_ceil=10.0_dp)
case (OUTLIER_SOFT_RANGE_CEIL_POLICY)
   p = make_outlier_policy(abs_floor=1.0e-8_dp, std_ewm_ceil=score_of_move(10.0_dp, 0.94_dp), &
      std_abs_ceil=10.0_dp)
case (OUTLIER_SOFT_POSITIVE_LOG_POLICY)
   p = make_outlier_policy(abs_floor=1.0e-8_dp, std_ewm_ceil=score_of_move(10.0_dp, 0.94_dp), &
      is_log_transform=.true.)
case default
   call qis_error("outlier_policy_preset: unknown preset")
end select
end function outlier_policy_preset

pure real(dp) function score_of_move(num_std, ewm_lambda)
! score_of_move: EWM score of a move of num_std standard deviations (ewm_lambda default 0.94)
real(dp), intent(in) :: num_std
real(dp), intent(in), optional :: ewm_lambda
real(dp) :: l
l = 0.94_dp
if (present(ewm_lambda)) l = ewm_lambda
score_of_move = l*num_std/sqrt(l + (1.0_dp - l)*num_std**2)
end function score_of_move

subroutine compute_ewm_score(data, ewm_mean, score, ewm_lambda, is_clip, clip_quantile)
! compute_ewm_score: contemporaneous EWM score (x_t - m_t) / max(sigma_t, c), c the
! clip_quantile (default 0.16) quantile of each column's sigma (np.fmax semantics)
real(dp), intent(in) :: data(:, :)
real(dp), intent(out), dimension(:, :) :: ewm_mean, score
real(dp), intent(in), optional :: ewm_lambda, clip_quantile
logical, intent(in), optional :: is_clip
real(dp) :: ewm_vol(size(data, 1), size(data, 2)), lam, cq, fl
integer :: j, i
logical :: clip
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
cq = 0.16_dp
if (present(clip_quantile)) cq = clip_quantile
clip = .true.
if (present(is_clip)) clip = is_clip
ewm_mean = compute_ewm(data, ewm_lambda=lam)
ewm_vol = compute_ewm_vol(data, ewm_lambda=lam)
if (clip) then
   do j = 1, size(data, 2)
      fl = nanquantile(ewm_vol(:, j), cq)
      do i = 1, size(data, 1)
         if (is_nan(ewm_vol(i, j))) then
            ewm_vol(i, j) = fl
         else if (.not. is_nan(fl)) then
            ewm_vol(i, j) = max(ewm_vol(i, j), fl)
         end if
      end do
   end do
end if
where (is_finite(data))
   score = (data - ewm_mean)/ewm_vol
elsewhere
   score = nan()
end where
end subroutine compute_ewm_score

function filter_outliers(data, policy) result(filtered_data)
! filter_outliers: absolute cuts, optional log, full-sample std cuts, EWM score cuts, inverse
! log; rejected points become nan or, with REPLACE_EWMA_MEAN, the EWM mean
real(dp), intent(in) :: data(:, :)
type(outlier_policy), intent(in) :: policy
real(dp) :: filtered_data(size(data, 1), size(data, 2))
real(dp), dimension(size(data, 1), size(data, 2)) :: clean, ewm_mean, score
logical, dimension(size(data, 1), size(data, 2)) :: nn, log_cond
real(dp) :: m, s
integer :: j, cnt
clean = data
nn = is_finite(data)
if (policy%use_abs_ceil) where (nn .and. clean > policy%abs_ceil) clean = nan()
if (policy%use_abs_floor) where (nn .and. clean < policy%abs_floor) clean = nan()
if (policy%is_log_transform) then
   if (.not. policy%use_abs_floor) call qis_error('is_log_transform must be applied with abs_floor > 0')
   log_cond = nn .and. clean > 0.0_dp
   where (log_cond)
      clean = log(clean)
   elsewhere
      clean = nan()
   end where
end if
if (policy%use_std_abs_ceil .or. policy%use_std_abs_floor) then
   do j = 1, size(data, 2)
      cnt = count(.not. is_nan(clean(:, j)))
      if (cnt > 0) then
         m = sum(clean(:, j), mask=.not. is_nan(clean(:, j)))/cnt
         s = sqrt(sum((clean(:, j) - m)**2, mask=.not. is_nan(clean(:, j)))/cnt)
      else
         m = nan()
         s = nan()
      end if
      if (policy%use_std_abs_ceil) &
         where (nn(:, j) .and. clean(:, j) > m + s*policy%std_abs_ceil) clean(:, j) = nan()
      if (policy%use_std_abs_floor) &
         where (nn(:, j) .and. clean(:, j) < m + s*policy%std_abs_floor) clean(:, j) = nan()
   end do
end if
if (policy%use_std_ewm_ceil .or. policy%use_std_ewm_floor) then
   call compute_ewm_score(clean, ewm_mean, score, ewm_lambda=policy%ewm_lambda)
   if (policy%use_std_ewm_ceil) where (nn .and. score > policy%std_ewm_ceil) clean = nan()
   if (policy%use_std_ewm_floor) where (nn .and. score < policy%std_ewm_floor) clean = nan()
end if
if (policy%is_log_transform) then
   where (log_cond)
      clean = exp(clean)
   elsewhere
      clean = nan()
   end where
end if
if (policy%nan_replacement_type == REPLACE_EWMA_MEAN) then
   call compute_ewm_score(clean, ewm_mean, score, ewm_lambda=policy%ewm_lambda)
   where (is_finite(clean))
      filtered_data = clean
   elsewhere
      filtered_data = ewm_mean
   end where
else
   where (nn)
      filtered_data = clean
   elsewhere
      filtered_data = nan()
   end where
end if
end function filter_outliers

function ewm_insample_winsorising(data, ewm_lambda, quantile_cut, nan_replacement_type) &
   result(winsor_data)
! ewm_insample_winsorising: replace points whose EWM score lies outside the full-sample
! [quantile_cut, 1 - quantile_cut] quantiles of the score (defaults 0.94, 0.025, EWMA_MEAN)
real(dp), intent(in) :: data(:, :)
real(dp), intent(in), optional :: ewm_lambda, quantile_cut
integer, intent(in), optional :: nan_replacement_type
real(dp) :: winsor_data(size(data, 1), size(data, 2))
real(dp), dimension(size(data, 1), size(data, 2)) :: ewm_mean, score
real(dp) :: lam, qc, lq, uq, dl, du
integer :: rt, j, i
logical :: lo, hi
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
qc = 0.025_dp
if (present(quantile_cut)) qc = quantile_cut
rt = REPLACE_EWMA_MEAN
if (present(nan_replacement_type)) rt = nan_replacement_type
if (rt < REPLACE_EWMA_MEAN .or. rt > REPLACE_QUANTILES) &
   call qis_error('replacement_type not implemented')
call compute_ewm_score(data, ewm_mean, score, ewm_lambda=lam)
winsor_data = data
do j = 1, size(data, 2)
   lq = nanquantile(score(:, j), qc)
   uq = nanquantile(score(:, j), 1.0_dp - qc)
   dl = nanquantile(data(:, j), qc)
   du = nanquantile(data(:, j), 1.0_dp - qc)
   do i = 1, size(data, 1)
      lo = score(i, j) < lq
      hi = score(i, j) > uq
      select case (rt)
      case (REPLACE_EWMA_MEAN)
         if (lo .or. hi) winsor_data(i, j) = ewm_mean(i, j)
      case (REPLACE_NAN)
         if (lo .or. hi) winsor_data(i, j) = nan()
      case (REPLACE_QUANTILES)
         if (lo) winsor_data(i, j) = dl
         if (hi) winsor_data(i, j) = du
      end select
   end do
end do
end function ewm_insample_winsorising

subroutine ewm_winsdor_markovian_score(a, init_value, clean_a, ewm, ewm2, score, init_var, &
   score_threshold, span, ewm_lambda, is_start_from_first_nonan)
! ewm_winsdor_markovian_score: non-anticipating EWM outlier filter. score_t is
! (x_t - ewm_{t-1}) / sqrt(ewm2_{t-1}); an outlier (|score| >= score_threshold, default 5) or
! a missing value leaves the state unchanged. init_value and init_var (default 0.1) have
! size 1 or n. span (default 31) takes precedence; pass ewm_lambda alone for span=None
real(dp), intent(in) :: a(:, :), init_value(:)
real(dp), intent(out), dimension(:, :) :: clean_a, ewm, ewm2, score
real(dp), intent(in), optional :: init_var(:), score_threshold, span, ewm_lambda
logical, intent(in), optional :: is_start_from_first_nonan
real(dp) :: lam, l1, thr, iv(size(a, 2)), init(size(a, 2)), last, last2, at, cur, cur2, &
   sv, st
integer :: j, t, n
logical :: sf, is_outlier, is_hold
n = size(a, 2)
if (present(span)) then
   lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
else if (present(ewm_lambda)) then
   lam = ewm_lambda
else
   lam = 1.0_dp - 2.0_dp/(31.0_dp + 1.0_dp)
end if
l1 = 1.0_dp - lam
thr = 5.0_dp
if (present(score_threshold)) thr = score_threshold
sf = .true.
if (present(is_start_from_first_nonan)) sf = is_start_from_first_nonan
if (size(init_value) == 1) then
   init = init_value(1)
else
   init = init_value
end if
iv = 0.1_dp
if (present(init_var)) then
   if (size(init_var) == 1) then
      iv = init_var(1)
   else
      iv = init_var
   end if
end if
clean_a = nan()
ewm = nan()
ewm2 = nan()
score = nan()
if (size(a, 1) == 0) return
do j = 1, n
   if (sf .and. .not. is_finite(a(1, j))) then
      last = nan()
   else
      last = init(j)
   end if
   last2 = np_maximum(last*last, iv(j))
   ewm(1, j) = last
   ewm2(1, j) = last2
   score(1, j) = 0.0_dp
   do t = 2, size(a, 1)
      at = a(t, j)
      if (sf) then
         if (.not. is_finite(last) .and. is_finite(at)) then
            last = init(j)
            last2 = np_maximum(init(j)*init(j), iv(j))
         end if
      end if
      cur = lam*last + l1*at
      cur2 = lam*last2 + l1*(at - cur)**2
      if (last2 > 0.0_dp) then
         sv = sqrt(last2)
      else
         sv = nan()
      end if
      st = (at - last)/sv
      is_outlier = abs(st) >= thr
      is_hold = is_outlier .or. .not. is_finite(at)
      if (is_hold) then
         cur = last
         cur2 = last2
      end if
      if (is_outlier) then
         clean_a(t, j) = clean_a(t - 1, j)
      else
         clean_a(t, j) = at
      end if
      ewm(t, j) = cur
      ewm2(t, j) = cur2
      score(t, j) = st
      last = cur
      last2 = cur2
   end do
end do
contains
   pure real(dp) function np_maximum(x, y)
   ! numpy.maximum: nan if either argument is nan
   real(dp), intent(in) :: x, y
   if (is_nan(x) .or. is_nan(y)) then
      np_maximum = nan()
   else
      np_maximum = max(x, y)
   end if
   end function np_maximum
end subroutine ewm_winsdor_markovian_score

end module qis_ewm_winsor
