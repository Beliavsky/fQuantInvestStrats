! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/signal_diagnostics.py: cross-sectional predictive regressions of
! forward returns on a lagged signal, with per-asset native-cadence horizons, pooled and
! per-group fits, per-asset betas, per-date IC series and the IC information ratio.
!
! Data mapping (pandas -> Fortran):
! - signal: wide panel signal(t, n) on sorted dates signal_dates(t); the n columns are the
!   asset universe, an asset is identified by its column number 1..n.
! - asset_returns_dict: array of returns_frame_t (dict order = array order). Each frame has its
!   frequency key, sorted dates, returns x(t, k) and assets(k), the signal column of each frame
!   column (0 = the asset has no signal column; it is dropped with a warning).
! - group_data: integer codes per signal column (0 = no group / NaN label). The default
!   group_order is the order of first appearance over the signal columns.
! - horizons: character labels; an all-digit label is an integer horizon in native periods,
!   any other label is a pandas period-end frequency ('ME', 'QE', 'YE', ...).
! - pairs frames: sig_pairs_t, parallel arrays with the pandas columns; asset_freq holds the
!   index of the frame (asset_returns_dict key) of the asset.
! Resampling supports the period-end frequencies with unit multiplier (labels by roll-forward,
! as pandas resample with closed='right', label='right').
module qis_signal_diagnostics
use, intrinsic :: iso_fortran_env, only: int64
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn, str
use qis_dates, only: parse_freq, freq_t, roll_forward, date_range, get_annualization_factor, &
   searchsorted_left
use qis_np_ops, only: rank_data, argsort, median
use qis_forward_return_targets, only: NO_DATE
implicit none
private
public :: returns_frame_t, sig_pairs_t, sig_stats_t, signal_diagnostics_result_t, &
   per_asset_beta_t, ic_series_t, ic_ir_t, NO_DATE, IC_SPEARMAN, IC_PEARSON, R_NORM_UNIV, &
   R_NORM_GROUP, estimate_signal_diagnostics, compute_per_asset_betas, compute_ic_timeseries, &
   estimate_ic_ir, per_date_ic, ic_correlation, pearson_r, spearman_r, fit_through_origin, &
   fit_with_intercept, apply_cross_sectional_normalisation, resample_last, period_label, &
   compound_complete_periods, align_to_period_labels, ic_periods_per_year, &
   infer_periods_per_year, np_sum, np_mean, rolling_sum

! per-date IC methods (_IC_METHODS)
integer, parameter :: IC_SPEARMAN = 1, IC_PEARSON = 2
! return columns of the pairs frame used by the IC functions
integer, parameter :: R_NORM_UNIV = 1, R_NORM_GROUP = 2
real(dp), parameter :: qnan = transfer(9221120237041090560_int64, 1.0_dp)

type :: returns_frame_t
   ! one value of asset_returns_dict
   character(len=16) :: freq = 'ME'
   integer, allocatable :: dates(:)
   integer, allocatable :: assets(:)   ! signal column of each frame column, 0 = not covered
   real(dp), allocatable :: x(:, :)
end type returns_frame_t

type :: sig_pairs_t
   ! long pairs frame ['date', 'asset', 'asset_freq', 'group', 'z', 'r', 'r_norm_univ',
   ! 'r_norm_group']
   integer :: n = 0
   integer, allocatable :: date(:), asset(:), asset_freq(:), group(:)
   real(dp), allocatable :: z(:), r(:), r_norm_univ(:), r_norm_group(:)
end type sig_pairs_t

type :: sig_stats_t
   ! one row of the regression tables (SignalDiagnosticsColumns); defined = .false. is the
   ! Python None of the fitters (an all-NaN row in pooled_universe)
   logical :: defined = .false.
   real(dp) :: n = qnan, beta = qnan, se = qnan, t_stat = qnan, ic_pearson = qnan, &
      ic_spearman = qnan
end type sig_stats_t

type :: signal_diagnostics_result_t
   ! SignalDiagnosticsResult
   character(len=16), allocatable :: horizon_labels(:)
   type(sig_stats_t), allocatable :: pooled_universe(:)   ! one per horizon
   integer, allocatable :: per_group_horizon(:), per_group_group(:)  ! keys of per_group rows
   type(sig_stats_t), allocatable :: per_group(:)
   type(sig_pairs_t), allocatable :: pairs(:)             ! one per horizon
   integer, allocatable :: group_order(:)
   character(len=16), allocatable :: freqs(:)             ! frame keys (asset_freq index)
   integer :: start_date = NO_DATE, end_date = NO_DATE
   logical :: fit_intercept = .false.
end type signal_diagnostics_result_t

type :: per_asset_beta_t
   ! one row of compute_per_asset_betas
   integer :: horizon = 0, asset = 0, asset_freq = 0, group = 0, n = 0
   real(dp) :: beta = qnan, t_stat = qnan
end type per_asset_beta_t

type :: ic_series_t
   ! per-date IC frame: date -> (n, IC)
   integer, allocatable :: dates(:), n(:)
   real(dp), allocatable :: ic(:)
end type ic_series_t

type :: ic_ir_t
   ! one row of estimate_ic_ir (_IC_IR_COLS)
   real(dp) :: n_dates = qnan, mean_ic = qnan, std_ic = qnan, ic_ir = qnan, ic_ir_an = qnan, &
      t_stat = qnan, hit_rate = qnan
end type ic_ir_t

contains

! ============================================================ numpy summation

recursive real(dp) function np_sum(a) result(res)
! numpy pairwise summation (add.reduce of a contiguous float64 vector), bitwise as numpy
real(dp), intent(in) :: a(:)
real(dp) :: r(8)
integer :: n, i, n2
n = size(a)
if (n < 8) then
   res = 0.0_dp
   do i = 1, n
      res = res + a(i)
   end do
else if (n <= 128) then
   r = a(1:8)
   i = 9
   do while (i <= n - mod(n, 8))
      r = r + a(i:i + 7)
      i = i + 8
   end do
   res = ((r(1) + r(2)) + (r(3) + r(4))) + ((r(5) + r(6)) + (r(7) + r(8)))
   do while (i <= n)
      res = res + a(i)
      i = i + 1
   end do
else
   n2 = n/2
   n2 = n2 - mod(n2, 8)
   res = np_sum(a(1:n2)) + np_sum(a(n2 + 1:n))
end if
end function np_sum

real(dp) function np_mean(a)
! numpy mean: pairwise sum / n
real(dp), intent(in) :: a(:)
np_mean = np_sum(a)/size(a)
end function np_mean

! ============================================================ correlations

real(dp) function pearson_r(x, y) result(r)
! scipy.stats.pearsonr statistic: NaN for fewer than two points or a constant input
real(dp), intent(in) :: x(:), y(:)
real(dp) :: xm(size(x)), ym(size(y)), xmax, ymax, nx, ny
integer :: n
n = size(x)
r = nan()
if (n < 2) return
if (all(x == x(1)) .or. all(y == y(1))) return
xm = x - np_mean(x)
ym = y - np_mean(y)
xmax = maxval(abs(xm)); ymax = maxval(abs(ym))
nx = xmax*sqrt(sum((xm/xmax)**2))
ny = ymax*sqrt(sum((ym/ymax)**2))
r = sum((xm/nx)*(ym/ny))
r = max(-1.0_dp, min(1.0_dp, r))
end function pearson_r

real(dp) function spearman_r(x, y) result(r)
! scipy.stats.spearmanr statistic: numpy.corrcoef of the average ranks (NaN for a constant
! input or fewer than two points)
real(dp), intent(in) :: x(:), y(:)
real(dp) :: rx(size(x)), ry(size(y)), cxy, cxx, cyy
integer :: n
n = size(x)
r = nan()
if (n < 2) return
if (all(x == x(1)) .or. all(y == y(1))) return
rx = rank_data(x); ry = rank_data(y)
rx = rx - np_mean(rx); ry = ry - np_mean(ry)
cxy = sum(rx*ry)/(n - 1)
cxx = sum(rx*rx)/(n - 1)
cyy = sum(ry*ry)/(n - 1)
r = cxy/sqrt(cxx)/sqrt(cyy)
r = max(-1.0_dp, min(1.0_dp, r))
end function spearman_r

real(dp) function ic_correlation(x, y, method) result(r)
! _ic_correlation(method)(x, y)[0]: 'spearman' (IC_SPEARMAN) or 'pearson' (IC_PEARSON)
real(dp), intent(in) :: x(:), y(:)
integer, intent(in) :: method
select case (method)
case (IC_SPEARMAN)
   r = spearman_r(x, y)
case (IC_PEARSON)
   r = pearson_r(x, y)
case default
   call qis_error("IC method must be one of ['pearson', 'spearman']")
   r = nan()
end select
end function ic_correlation

! ============================================================ fitters

integer function residual_dof(n, n_params, dates, mask) result(dof)
! _residual_dof: n - n_params, or n - T - 1 with T distinct dates of demeaned returns
integer, intent(in) :: n, n_params
integer, intent(in), optional :: dates(:)
logical, intent(in) :: mask(:)
if (.not. present(dates)) then
   dof = n - n_params
else
   dof = n - count_unique(pack(dates, mask)) - 1
end if
end function residual_dof

integer function count_unique(v) result(k)
integer, intent(in) :: v(:)
integer :: idx(size(v)), i
k = 0
if (size(v) == 0) return
idx = argsort(real(v, dp))
k = 1
do i = 2, size(v)
   if (v(idx(i)) /= v(idx(i - 1))) k = k + 1
end do
end function count_unique

function fit_through_origin(z_in, r_in, dates) result(s)
! _fit_through_origin: no-intercept OLS beta = sum(zr) / sum(z^2); with dates the residual
! variance uses n - T - 1 degrees of freedom
real(dp), intent(in) :: z_in(:), r_in(:)
integer, intent(in), optional :: dates(:)
type(sig_stats_t) :: s
logical :: mask(size(z_in))
real(dp), allocatable :: z(:), r(:), e(:)
real(dp) :: zz, beta, sigma2, se
integer :: dof, n
mask = is_finite(z_in) .and. is_finite(r_in)
dof = residual_dof(count(mask), 1, dates, mask)
z = pack(z_in, mask); r = pack(r_in, mask)
n = size(z)
if (n < 5) return
zz = np_sum(z*z)
if (zz <= 0.0_dp) return
beta = np_sum(z*r)/zz
e = r - beta*z
if (dof > 0) then
   sigma2 = np_sum(e**2)/dof
else
   sigma2 = nan()
end if
se = nan()
if (is_finite(sigma2)) then
   if (sigma2 > 0.0_dp) se = sqrt(sigma2/zz)
end if
s%defined = .true.
s%n = n
s%beta = beta
s%se = se
s%t_stat = nan()
if (se > 0.0_dp) s%t_stat = beta/se
s%ic_pearson = pearson_r(z, r)
s%ic_spearman = spearman_r(z, r)
end function fit_through_origin

function fit_with_intercept(z_in, r_in, dates) result(s)
! _fit_with_intercept: scipy.stats.linregress slope statistics; with dates the residual
! variance uses n - T - 1 degrees of freedom instead of n - 2
real(dp), intent(in) :: z_in(:), r_in(:)
integer, intent(in), optional :: dates(:)
type(sig_stats_t) :: s
logical :: mask(size(z_in))
real(dp), allocatable :: z(:), r(:), xd(:), yd(:)
real(dp) :: ssxm, ssym, ssxym, rv, slope, slope_se
integer :: dof, n
mask = is_finite(z_in) .and. is_finite(r_in)
dof = residual_dof(count(mask), 2, dates, mask)
z = pack(z_in, mask); r = pack(r_in, mask)
n = size(z)
if (n < 5) return
xd = z - np_mean(z)
yd = r - np_mean(r)
ssxm = sum(xd*xd)/n
ssym = sum(yd*yd)/n
ssxym = sum(xd*yd)/n
if (ssxm == 0.0_dp .or. ssym == 0.0_dp) then
   if (ssxym == 0.0_dp) then
      rv = nan()
   else
      rv = 0.0_dp
   end if
else
   rv = max(-1.0_dp, min(1.0_dp, ssxym/sqrt(ssxm*ssym)))
end if
slope = ssxym/ssxm
slope_se = sqrt((1.0_dp - rv**2)*ssym/ssxm/(n - 2))
if (dof > 0) then
   slope_se = slope_se*sqrt(real(n - 2, dp)/dof)
else
   slope_se = nan()
end if
s%defined = .true.
s%n = n
s%beta = slope
s%se = slope_se
s%t_stat = nan()
if (slope_se > 0.0_dp) s%t_stat = slope/slope_se
s%ic_pearson = rv
s%ic_spearman = spearman_r(z, r)
end function fit_with_intercept

function run_fit(fit_intercept, z, r, dates) result(s)
logical, intent(in) :: fit_intercept
real(dp), intent(in) :: z(:), r(:)
integer, intent(in), optional :: dates(:)
type(sig_stats_t) :: s
if (fit_intercept) then
   s = fit_with_intercept(z, r, dates)
else
   s = fit_through_origin(z, r, dates)
end if
end function run_fit

! ============================================================ calendar helpers

function checked_freq(freq) result(f)
character(len=*), intent(in) :: freq
type(freq_t) :: f
f = parse_freq(freq)
if (f%mult /= 1) call qis_error('signal diagnostics: resampling supports unit-multiplier '// &
   'period-end frequencies, got '//trim(freq))
end function checked_freq

integer function period_label(date, freq) result(lab)
! label of the resample(freq) period holding date (period end, closed right)
integer, intent(in) :: date
character(len=*), intent(in) :: freq
lab = roll_forward(date, checked_freq(freq))
end function period_label

subroutine resample_last(dates, x, freq, out_dates, out)
! df.resample(freq).last(): one row per period label from the period of the first date to
! that of the last; the last non-NaN value of each column in the period
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: out(:, :)
type(freq_t) :: f
integer :: i, k, lab
if (size(dates) == 0) then
   allocate (out_dates(0), out(0, size(x, 2)))
   return
end if
f = checked_freq(freq)
out_dates = date_range(roll_forward(dates(1), f), roll_forward(dates(size(dates)), f), freq)
allocate (out(size(out_dates), size(x, 2)))
out = nan()
do i = 1, size(dates)
   lab = roll_forward(dates(i), f)
   k = searchsorted_left(out_dates, lab)
   where (.not. is_nan(x(i, :))) out(k, :) = x(i, :)
end do
end subroutine resample_last

function shift_rows(x, k) result(y)
! df.shift(k) along rows, NaN filled
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: k
real(dp) :: y(size(x, 1), size(x, 2))
integer :: t, n
n = size(x, 1)
y = nan()
do t = 1, n
   if (t - k >= 1 .and. t - k <= n) y(t, :) = x(t - k, :)
end do
end function shift_rows

subroutine intersect_sorted(a, b, ia, ib)
! positions of the common values of two sorted unique date vectors (Index.intersection)
integer, intent(in) :: a(:), b(:)
integer, allocatable, intent(out) :: ia(:), ib(:)
integer :: i, j, k, buf_a(size(a)), buf_b(size(a))
i = 1; j = 1; k = 0
do while (i <= size(a) .and. j <= size(b))
   if (a(i) == b(j)) then
      k = k + 1
      buf_a(k) = i; buf_b(k) = j
      i = i + 1; j = j + 1
   else if (a(i) < b(j)) then
      i = i + 1
   else
      j = j + 1
   end if
end do
ia = buf_a(1:k); ib = buf_b(1:k)
end subroutine intersect_sorted

subroutine align_to_period_labels(dates, freq, signal_dates, new_dates, keep_signal)
! _align_to_period_labels: relabel a native frame dated inside its periods to the period-end
! labels of its key; keep_signal marks the signal rows known at the return dates
integer, intent(in) :: dates(:), signal_dates(:)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: new_dates(:)
logical, allocatable, intent(out) :: keep_signal(:)
integer, allocatable :: labels(:), off_dates(:), off_labels(:)
logical, allocatable :: off(:)
integer :: i, k
new_dates = dates
allocate (keep_signal(size(signal_dates)))
keep_signal = .true.
if (size(dates) == 0) return
if (size(dates) > 1) then
   if (any(dates(2:) <= dates(:size(dates) - 1))) return
end if
labels = [(period_label(dates(i), freq), i=1, size(dates))]
if (size(dates) > 1) then
   if (any(labels(2:) == labels(:size(labels) - 1))) then
      call qis_warn("estimate_signal_diagnostics: the returns frame under key '"//trim(freq)// &
         "' has more than one date in some periods; only dates on the period labels are paired")
      return
   end if
end if
off = labels /= dates
if (.not. any(off)) return
off_dates = pack(dates, off)
off_labels = pack(labels, off)
if (any(off_labels < off_dates)) then
   call qis_warn("estimate_signal_diagnostics: the key '"//trim(freq)// &
      "' labels periods by their start; only dates on the period labels are paired")
   return
end if
do i = 1, size(signal_dates)
   k = searchsorted_left(off_dates, signal_dates(i)) - 1
   if (k >= 1) then
      if (signal_dates(i) <= off_labels(k)) keep_signal(i) = .false.
   end if
end do
new_dates = labels
end subroutine align_to_period_labels

subroutine compound_complete_periods(dates, x, native_freq, horizon_freq, is_log_returns, &
   out_dates, total)
! _compound_complete_periods: native returns compounded (log returns summed) within the
! horizon_freq periods; a period is kept only when the asset has a finite return at every row
! of the frame inside it and the frame covers the period from its first to its last native
! period
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: native_freq, horizon_freq
logical, intent(in) :: is_log_returns
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: total(:, :)
type(freq_t) :: fh, fn
integer, allocatable :: rows(:), obs(:, :), grid(:)
real(dp), allocatable :: prod(:, :), comp(:, :)
real(dp) :: yk, tk
integer :: jj
integer :: i, k, np, first_native, last_native, g, lab
fh = checked_freq(horizon_freq)
fn = checked_freq(native_freq)
if (size(dates) == 0) then
   allocate (out_dates(0), total(0, size(x, 2)))
   return
end if
out_dates = date_range(roll_forward(dates(1), fh), roll_forward(dates(size(dates)), fh), &
   horizon_freq)
np = size(out_dates)
allocate (rows(np), obs(np, size(x, 2)), total(np, size(x, 2)), prod(np, size(x, 2)))
allocate (comp(np, size(x, 2)))
rows = 0; obs = 0; total = 0.0_dp; prod = 1.0_dp; comp = 0.0_dp
do i = 1, size(dates)
   k = searchsorted_left(out_dates, roll_forward(dates(i), fh))
   rows(k) = rows(k) + 1
   do jj = 1, size(x, 2)
      if (.not. is_finite(x(i, jj))) cycle
      obs(k, jj) = obs(k, jj) + 1
      ! pandas groupby sum: Kahan summation
      yk = x(i, jj) - comp(k, jj)
      tk = total(k, jj) + yk
      comp(k, jj) = tk - total(k, jj) - yk
      total(k, jj) = tk
      prod(k, jj) = prod(k, jj)*(1.0_dp + x(i, jj))
   end do
end do
if (.not. is_log_returns) total = prod - 1.0_dp
! _rows_per_complete_period: edge periods covered only from their first / to their last
! native period
grid = date_range(dates(1) - 800, dates(size(dates)) + 800, native_freq)
first_native = huge(1); last_native = -huge(1)
do g = 1, size(grid)
   lab = roll_forward(grid(g), fh)
   if (lab == out_dates(1)) first_native = min(first_native, grid(g))
   if (lab == out_dates(np)) last_native = max(last_native, grid(g))
end do
if (roll_forward(dates(1), fn) /= first_native) rows(1) = 0
if (roll_forward(dates(size(dates)), fn) /= last_native) rows(np) = 0
do k = 1, np
   where (.not. (obs(k, :) == rows(k) .and. rows(k) > 0)) total(k, :) = nan()
   where (obs(k, :) == 0) total(k, :) = nan()
end do
end subroutine compound_complete_periods

! ============================================================ pairs

subroutine push_pair(p, date, asset, afreq, group, z, r)
type(sig_pairs_t), intent(inout) :: p
integer, intent(in) :: date, asset, afreq, group
real(dp), intent(in) :: z, r
integer :: cap
if (.not. allocated(p%date)) call alloc_pairs(p, 64)
cap = size(p%date)
if (p%n == cap) call grow_pairs(p, 2*cap)
p%n = p%n + 1
p%date(p%n) = date; p%asset(p%n) = asset; p%asset_freq(p%n) = afreq; p%group(p%n) = group
p%z(p%n) = z; p%r(p%n) = r
p%r_norm_univ(p%n) = nan(); p%r_norm_group(p%n) = nan()
end subroutine push_pair

subroutine alloc_pairs(p, cap)
type(sig_pairs_t), intent(inout) :: p
integer, intent(in) :: cap
allocate (p%date(cap), p%asset(cap), p%asset_freq(cap), p%group(cap), p%z(cap), p%r(cap), &
   p%r_norm_univ(cap), p%r_norm_group(cap))
end subroutine alloc_pairs

subroutine grow_pairs(p, cap)
type(sig_pairs_t), intent(inout) :: p
integer, intent(in) :: cap
type(sig_pairs_t) :: q
call alloc_pairs(q, cap)
q%n = p%n
q%date(:p%n) = p%date(:p%n); q%asset(:p%n) = p%asset(:p%n)
q%asset_freq(:p%n) = p%asset_freq(:p%n); q%group(:p%n) = p%group(:p%n)
q%z(:p%n) = p%z(:p%n); q%r(:p%n) = p%r(:p%n)
q%r_norm_univ(:p%n) = p%r_norm_univ(:p%n); q%r_norm_group(:p%n) = p%r_norm_group(:p%n)
call move_alloc(q%date, p%date); call move_alloc(q%asset, p%asset)
call move_alloc(q%asset_freq, p%asset_freq); call move_alloc(q%group, p%group)
call move_alloc(q%z, p%z); call move_alloc(q%r, p%r)
call move_alloc(q%r_norm_univ, p%r_norm_univ); call move_alloc(q%r_norm_group, p%r_norm_group)
end subroutine grow_pairs

function select_pairs(p, keep) result(q)
! rows keep(:) of a pairs frame, in that order
type(sig_pairs_t), intent(in) :: p
integer, intent(in) :: keep(:)
type(sig_pairs_t) :: q
q%n = size(keep)
q%date = p%date(keep); q%asset = p%asset(keep); q%asset_freq = p%asset_freq(keep)
q%group = p%group(keep); q%z = p%z(keep); q%r = p%r(keep)
q%r_norm_univ = p%r_norm_univ(keep); q%r_norm_group = p%r_norm_group(keep)
end function select_pairs

subroutine pair_frame_from_aligned_values(p, dates, sig, ret, assets, afreq, groups)
! _pair_frame_from_aligned_values: jointly finite values, date-major and asset-minor
type(sig_pairs_t), intent(inout) :: p
integer, intent(in) :: dates(:), assets(:), afreq(:), groups(:)
real(dp), intent(in) :: sig(:, :), ret(:, :)
integer :: t, j
do t = 1, size(dates)
   do j = 1, size(assets)
      if (is_finite(sig(t, j)) .and. is_finite(ret(t, j))) &
         call push_pair(p, dates(t), assets(j), afreq(j), groups(j), sig(t, j), ret(t, j))
   end do
end do
end subroutine pair_frame_from_aligned_values

function apply_cross_sectional_normalisation(p, is_vol_normalised, min_obs_per_date) result(q)
! _apply_cross_sectional_normalisation: forward returns normalised across the active universe
! (r_norm_univ) and within groups (r_norm_group) at each date; dates with fewer than
! min_obs_per_date assets (or zero dispersion) are dropped; output ordered by date
type(sig_pairs_t), intent(in) :: p
logical, intent(in) :: is_vol_normalised
integer, intent(in) :: min_obs_per_date
type(sig_pairs_t) :: q
integer, allocatable :: ord(:), idx(:), keep(:), sub(:)
real(dp), allocatable :: rv(:), un(:), gn(:)
integer :: i, j, k, nkeep, g
real(dp) :: u_mean, u_std, g_mean, g_std
logical, allocatable :: done(:)
allocate (keep(max(1, p%n)), un(max(1, p%n)), gn(max(1, p%n)))
un = nan(); gn = nan()
nkeep = 0
if (p%n > 0) then
   ord = argsort(real(p%date(:p%n), dp))
   i = 1
   do while (i <= p%n)
      j = i
      do while (j < p%n)
         if (p%date(ord(j + 1)) /= p%date(ord(i))) exit
         j = j + 1
      end do
      idx = ord(i:j)
      i = j + 1
      rv = p%r(idx)
      if (size(rv) < min_obs_per_date) cycle
      u_mean = np_mean(rv)
      if (is_vol_normalised) then
         u_std = sample_std(rv)
         if (u_std <= 0.0_dp) cycle
      else
         u_std = 1.0_dp
      end if
      un(idx) = (rv - u_mean)/u_std
      keep(nkeep + 1:nkeep + size(idx)) = idx
      nkeep = nkeep + size(idx)
      ! per group on this date
      allocate (done(size(idx)))
      done = .false.
      do k = 1, size(idx)
         if (done(k)) cycle
         g = p%group(idx(k))
         done(k) = .true.
         if (g == 0) cycle
         sub = pack(idx, p%group(idx) == g)
         done = done .or. p%group(idx) == g
         if (size(sub) < 2) cycle
         g_mean = np_mean(p%r(sub))
         if (is_vol_normalised) then
            g_std = sample_std(p%r(sub))
            if (g_std <= 0.0_dp) cycle
         else
            g_std = 1.0_dp
         end if
         gn(sub) = (p%r(sub) - g_mean)/g_std
      end do
      deallocate (done)
   end do
end if
q = select_pairs(p, keep(:nkeep))
if (nkeep > 0) then
   q%r_norm_univ = un(keep(:nkeep))
   q%r_norm_group = gn(keep(:nkeep))
end if
end function apply_cross_sectional_normalisation

real(dp) function sample_std(x) result(s)
! numpy std(ddof=1)
real(dp), intent(in) :: x(:)
if (size(x) < 2) then
   s = nan()
else
   s = sqrt(np_sum((x - np_mean(x))**2)/(size(x) - 1))
end if
end function sample_std

logical function is_int_label(label)
character(len=*), intent(in) :: label
integer :: i
is_int_label = len_trim(label) > 0
do i = 1, len_trim(label)
   if (index('0123456789', label(i:i)) == 0) is_int_label = .false.
end do
end function is_int_label

! ============================================================ public entry point

function estimate_signal_diagnostics(asset_returns, signal_dates, signal, group_data, horizons, &
   fit_intercept, is_log_returns, is_vol_normalised, min_obs_per_date, min_obs_per_group, &
   group_order) result(res)
! estimate_signal_diagnostics: pooled (universe-normalised) and per-group (within-group
! normalised) regressions of forward returns on the lagged signal at each horizon
type(returns_frame_t), intent(in) :: asset_returns(:)
integer, intent(in) :: signal_dates(:)
real(dp), intent(in) :: signal(:, :)
integer, intent(in), optional :: group_data(:)
character(len=*), intent(in), optional :: horizons(:)
logical, intent(in), optional :: fit_intercept, is_log_returns, is_vol_normalised
integer, intent(in), optional :: min_obs_per_date, min_obs_per_group
integer, intent(in), optional :: group_order(:)
type(signal_diagnostics_result_t) :: res
character(len=16), allocatable :: hz(:)
logical :: fi, is_log, is_vol, has_groups
integer :: mopd, mopg, nf, na, k, j, ih, h, t, g, nrow, ngr
integer, allocatable :: first_frame(:), groups(:), cols(:), adates(:), sig_grid(:), ia(:), ib(:), &
   sampled(:), afreq(:), gcol(:), union(:), sel(:)
logical, allocatable :: covered(:), keep_sig(:), here(:)
real(dp), allocatable :: sig_rs(:, :), sig_lag(:, :), cum(:, :), xr(:, :), ret_rs(:, :), &
   tot(:, :)
integer, allocatable :: tot_dates(:)
type(sig_pairs_t) :: raw, normed
type(sig_stats_t) :: fit
type(sig_stats_t), allocatable :: grp_rows(:)
integer, allocatable :: grp_h(:), grp_g(:)
logical, allocatable :: gm(:)

fi = .false.; is_log = .true.; is_vol = .true.; mopd = 5; mopg = 10
if (present(fit_intercept)) fi = fit_intercept
if (present(is_log_returns)) is_log = is_log_returns
if (present(is_vol_normalised)) is_vol = is_vol_normalised
if (present(min_obs_per_date)) mopd = min_obs_per_date
if (present(min_obs_per_group)) mopg = min_obs_per_group
if (present(horizons)) then
   allocate (hz(size(horizons)))
   do k = 1, size(horizons)
      hz(k) = trim(adjustl(horizons(k)))
   end do
else
   hz = [character(len=16) :: '1', '3', '6']
end if
nf = size(asset_returns)
na = size(signal, 2)
if (nf == 0) call qis_error('asset_returns_dict must be a non-empty dict')
if (size(signal_dates) /= size(signal, 1)) call qis_error('signal dates and rows differ')
has_groups = present(group_data)
allocate (groups(na))
groups = 0
if (has_groups) then
   if (size(group_data) /= na) call qis_error('group_data must hold one code per signal column')
   groups = group_data
end if

! projection onto the signal columns and asset -> native frame map (_asset_to_freq_map)
allocate (first_frame(na), covered(nf))
first_frame = 0
covered = .false.
do k = 1, nf
   if (.not. allocated(asset_returns(k)%dates)) cycle
   if (size(asset_returns(k)%dates) == 0 .or. size(asset_returns(k)%x, 2) == 0) cycle
   if (any(asset_returns(k)%assets <= 0)) call qis_warn('estimate_signal_diagnostics: '// &
      'assets of asset_returns_dict without a signal column are dropped')
   do j = 1, size(asset_returns(k)%assets)
      a: block
         integer :: aj
         aj = asset_returns(k)%assets(j)
         if (aj <= 0) exit a
         if (aj > na) call qis_error('frame asset index outside the signal columns')
         covered(k) = .true.
         if (first_frame(aj) == 0) then
            first_frame(aj) = k
         else if (first_frame(aj) /= k) then
            call qis_warn('estimate_signal_diagnostics: an asset appears in several frequency '// &
               'frames and is assigned to the first one')
         end if
      end block a
   end do
end do
if (.not. any(covered)) call qis_error('No overlap between asset_returns_dict columns and '// &
   'signal panel columns')

! group ordering
if (has_groups) then
   if (present(group_order)) then
      res%group_order = group_order
   else
      allocate (res%group_order(0))
      do j = 1, na
         if (groups(j) /= 0 .and. .not. any(res%group_order == groups(j))) &
            res%group_order = [res%group_order, groups(j)]
      end do
   end if
else
   allocate (res%group_order(0))
end if
allocate (res%freqs(nf))
do k = 1, nf
   res%freqs(k) = asset_returns(k)%freq
end do

allocate (res%horizon_labels(size(hz)), res%pooled_universe(size(hz)), res%pairs(size(hz)))
allocate (grp_rows(0), grp_h(0), grp_g(0))
res%fit_intercept = fi
do ih = 1, size(hz)
   res%horizon_labels(ih) = hz(ih)
   raw = sig_pairs_t()
   call alloc_pairs(raw, 64)
   if (is_int_label(hz(ih))) then
      read (hz(ih), *) h
      if (h < 1) call qis_error('horizon must be a positive int or a pandas frequency string')
      ! _build_pairs_int_horizon on the period-aligned frames
      do k = 1, nf
         if (.not. covered(k)) cycle
         here = [(asset_returns(k)%assets(j) > 0, j=1, size(asset_returns(k)%assets))]
         do j = 1, size(here)
            if (here(j)) here(j) = first_frame(asset_returns(k)%assets(j)) == k
         end do
         if (.not. any(here)) cycle
         cols = pack([(j, j=1, size(here))], here)
         call align_to_period_labels(asset_returns(k)%dates, asset_returns(k)%freq, &
            signal_dates, adates, keep_sig)
         call resample_last(pack(signal_dates, keep_sig), &
            signal_rows(signal, keep_sig), asset_returns(k)%freq, sig_grid, sig_rs)
         xr = asset_returns(k)%x(:, cols)
         cum = forward_window(xr, h, is_log)
         gcol = asset_returns(k)%assets(cols)
         sig_lag = shift_rows(sig_rs(:, gcol), 1)
         call intersect_sorted(adates, sig_grid, ia, ib)
         sampled = [(t, t=1, size(ia), h)]
         afreq = [(k, j=1, size(cols))]
         call pair_frame_from_aligned_values(raw, adates(ia(sampled)), sig_lag(ib(sampled), :), &
            cum(ia(sampled), :), gcol, afreq, groups(gcol))
      end do
   else
      ! _build_pairs_string_horizon on the projected frames
      union = [integer ::]
      do k = 1, nf
         if (.not. covered(k)) cycle
         if (.not. any(first_frame == k)) cycle
         call compound_complete_periods(asset_returns(k)%dates, asset_returns(k)%x(:, 1:1), &
            asset_returns(k)%freq, hz(ih), is_log, tot_dates, tot)
         union = merge_sorted(union, tot_dates)
      end do
      if (size(union) > 0) then
         ! columns: frames in order, each frame's own assets in column order
         gcol = [integer ::]; afreq = [integer ::]
         do k = 1, nf
            if (.not. covered(k)) cycle
            do j = 1, size(asset_returns(k)%assets)
               if (asset_returns(k)%assets(j) <= 0) cycle
               if (first_frame(asset_returns(k)%assets(j)) /= k) cycle
               gcol = [gcol, asset_returns(k)%assets(j)]
               afreq = [afreq, k]
            end do
         end do
         allocate (ret_rs(size(union), size(gcol)))
         ret_rs = nan()
         nrow = 0
         do k = 1, nf
            if (.not. covered(k)) cycle
            here = [(asset_returns(k)%assets(j) > 0, j=1, size(asset_returns(k)%assets))]
            do j = 1, size(here)
               if (here(j)) here(j) = first_frame(asset_returns(k)%assets(j)) == k
            end do
            if (.not. any(here)) cycle
            cols = pack([(j, j=1, size(here))], here)
            call compound_complete_periods(asset_returns(k)%dates, asset_returns(k)%x(:, cols), &
               asset_returns(k)%freq, hz(ih), is_log, tot_dates, tot)
            do t = 1, size(tot_dates)
               ret_rs(searchsorted_left(union, tot_dates(t)), nrow + 1:nrow + size(cols)) = tot(t, :)
            end do
            nrow = nrow + size(cols)
         end do
         call resample_last(signal_dates, signal, hz(ih), sig_grid, sig_rs)
         sig_rs = shift_rows(sig_rs, 1)
         call intersect_sorted(union, sig_grid, ia, ib)
         call pair_frame_from_aligned_values(raw, union(ia), sig_rs(ib, gcol), ret_rs(ia, :), &
            gcol, afreq, groups(gcol))
         deallocate (gcol, afreq, ret_rs)
      end if
      deallocate (union)
   end if

   normed = apply_cross_sectional_normalisation(raw, is_vol, mopd)
   if (normed%n > 0) then
      if (res%start_date == NO_DATE) then
         res%start_date = minval(normed%date)
         res%end_date = maxval(normed%date)
      else
         res%start_date = min(res%start_date, minval(normed%date))
         res%end_date = max(res%end_date, maxval(normed%date))
      end if
      fit = run_fit(fi, normed%z, normed%r_norm_univ, normed%date)
      if (fit%defined) then
         res%pooled_universe(ih) = fit
      else
         res%pooled_universe(ih) = sig_stats_t()
      end if
   else
      res%pooled_universe(ih) = sig_stats_t()
   end if
   if (has_groups) then
      do g = 1, size(res%group_order)
         if (normed%n == 0) exit
         gm = normed%group == res%group_order(g) .and. .not. is_nan(normed%z) .and. &
            .not. is_nan(normed%r_norm_group)
         ngr = count(gm)
         if (ngr < mopg) cycle
         sel = pack([(j, j=1, normed%n)], gm)
         fit = run_fit(fi, normed%z(sel), normed%r_norm_group(sel), normed%date(sel))
         if (fit%defined) then
            grp_rows = [grp_rows, fit]
            grp_h = [grp_h, ih]
            grp_g = [grp_g, res%group_order(g)]
         end if
      end do
   end if
   res%pairs(ih) = normed
end do
res%per_group = grp_rows
res%per_group_horizon = grp_h
res%per_group_group = grp_g
contains
function signal_rows(s, keep) result(o)
   real(dp), intent(in) :: s(:, :)
   logical, intent(in) :: keep(:)
   real(dp), allocatable :: o(:, :)
   integer :: jj
   allocate (o(count(keep), size(s, 2)))
   do jj = 1, size(s, 2)
      o(:, jj) = pack(s(:, jj), keep)
   end do
end function signal_rows
end function estimate_signal_diagnostics

function forward_window(x, h, is_log) result(c)
! cum.shift(-h+1) of the rolling(h) sum (log) or compounded return (simple): the return over
! rows t..t+h-1, NaN when a row is missing or beyond the frame
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: h
logical, intent(in) :: is_log
real(dp) :: c(size(x, 1), size(x, 2))
integer :: t, j, n
n = size(x, 1)
c = nan()
do j = 1, size(x, 2)
   if (is_log) then
      c(:, j) = shift_up(rolling_sum(x(:, j), h), h - 1)
   else
      do t = 1, n - h + 1
         if (any(is_nan(x(t:t + h - 1, j)))) cycle
         c(t, j) = product(1.0_dp + x(t:t + h - 1, j)) - 1.0_dp
      end do
   end if
end do
contains
function shift_up(v, k) result(w)
   real(dp), intent(in) :: v(:)
   integer, intent(in) :: k
   real(dp) :: w(size(v))
   w = nan()
   if (k < size(v)) w(1:size(v) - k) = v(k + 1:)
end function shift_up
end function forward_window

function rolling_sum(v, h) result(out)
! pandas Series.rolling(h).sum() (min_periods = h): Kahan-compensated add / remove updates
real(dp), intent(in) :: v(:)
integer, intent(in) :: h
real(dp) :: out(size(v))
integer :: i, j, nobs, ncs, st
real(dp) :: s, ca, cr, y, t, prev, val
nobs = 0; s = 0.0_dp; ca = 0.0_dp; cr = 0.0_dp; ncs = 0
if (size(v) == 0) return
prev = v(1)
do i = 1, size(v)
   st = max(1, i - h + 1)
   if (i > 1) then
      do j = max(1, i - h), st - 1
         val = v(j)
         if (val == val) then
            nobs = nobs - 1
            y = -val - cr; t = s + y; cr = t - s - y; s = t
         end if
      end do
   end if
   val = v(i)
   if (val == val) then
      nobs = nobs + 1
      y = val - ca; t = s + y; ca = t - s - y; s = t
      if (val == prev) then
         ncs = ncs + 1
      else
         ncs = 1
      end if
      prev = val
   end if
   if (nobs >= h) then
      if (ncs >= nobs) then
         out(i) = prev*nobs
      else
         out(i) = s
      end if
   else
      out(i) = nan()
   end if
end do
end function rolling_sum

function merge_sorted(a, b) result(c)
! sorted union of two sorted unique integer vectors
integer, intent(in) :: a(:), b(:)
integer, allocatable :: c(:)
integer :: i, j, k, buf(size(a) + size(b))
i = 1; j = 1; k = 0
do while (i <= size(a) .or. j <= size(b))
   k = k + 1
   if (j > size(b)) then
      buf(k) = a(i); i = i + 1
   else if (i > size(a)) then
      buf(k) = b(j); j = j + 1
   else if (a(i) < b(j)) then
      buf(k) = a(i); i = i + 1
   else if (b(j) < a(i)) then
      buf(k) = b(j); j = j + 1
   else
      buf(k) = a(i); i = i + 1; j = j + 1
   end if
end do
c = buf(:k)
end function merge_sorted

! ============================================================ per-asset betas

function compute_per_asset_betas(result, min_obs_per_asset, fit_intercept) result(rows)
! compute_per_asset_betas: one beta per (horizon, asset) from the asset's (z, r_norm_univ)
! pairs; rows ordered by horizon then asset column
type(signal_diagnostics_result_t), intent(in) :: result
integer, intent(in), optional :: min_obs_per_asset
logical, intent(in), optional :: fit_intercept
type(per_asset_beta_t), allocatable :: rows(:)
integer :: mo, ih, a, k
logical :: fi
integer, allocatable :: sel(:)
type(sig_stats_t) :: fit
mo = 12; fi = .false.
if (present(min_obs_per_asset)) mo = min_obs_per_asset
if (present(fit_intercept)) fi = fit_intercept
allocate (rows(0))
do ih = 1, size(result%horizon_labels)
   associate (p => result%pairs(ih))
      if (p%n == 0) cycle
      do a = minval(p%asset), maxval(p%asset)
         sel = pack([(k, k=1, p%n)], p%asset == a)
         if (size(sel) == 0) cycle
         if (size(sel) < mo) cycle
         fit = run_fit(fi, p%z(sel), p%r_norm_univ(sel))
         if (.not. fit%defined) cycle
         rows = [rows, per_asset_beta_t(horizon=ih, asset=a, asset_freq=p%asset_freq(sel(1)), &
            group=p%group(sel(1)), n=nint(fit%n), beta=fit%beta, t_stat=fit%t_stat)]
      end do
   end associate
end do
end function compute_per_asset_betas

! ============================================================ IC series and IC-IR

function per_date_ic(pairs, method, return_col, min_obs_per_date) result(s)
! _per_date_ic: one cross-sectional IC of (z, forward return) per date, sorted by date
type(sig_pairs_t), intent(in) :: pairs
integer, intent(in), optional :: method, return_col
integer, intent(in), optional :: min_obs_per_date
type(ic_series_t) :: s
integer :: m, rc, mo, i, j, nn
integer, allocatable :: ord(:), idx(:)
real(dp), allocatable :: z(:), r(:)
logical, allocatable :: mask(:)
real(dp) :: ic
m = IC_SPEARMAN; rc = R_NORM_UNIV; mo = 5
if (present(method)) m = method
if (present(return_col)) rc = return_col
if (present(min_obs_per_date)) mo = min_obs_per_date
if (m /= IC_SPEARMAN .and. m /= IC_PEARSON) &
   call qis_error("IC method must be one of ['pearson', 'spearman']")
allocate (s%dates(0), s%n(0), s%ic(0))
if (pairs%n == 0) return
ord = argsort(real(pairs%date(:pairs%n), dp))
i = 1
do while (i <= pairs%n)
   j = i
   do while (j < pairs%n)
      if (pairs%date(ord(j + 1)) /= pairs%date(ord(i))) exit
      j = j + 1
   end do
   idx = ord(i:j)
   i = j + 1
   z = pairs%z(idx)
   if (rc == R_NORM_UNIV) then
      r = pairs%r_norm_univ(idx)
   else
      r = pairs%r_norm_group(idx)
   end if
   mask = is_finite(z) .and. is_finite(r)
   z = pack(z, mask); r = pack(r, mask)
   nn = size(z)
   if (nn < mo) cycle
   if (pop_std(z) == 0.0_dp .or. pop_std(r) == 0.0_dp) cycle
   if (nn < 2) cycle
   ic = ic_correlation(z, r, m)
   if (is_finite(ic)) then
      s%dates = [s%dates, pairs%date(idx(1))]
      s%n = [s%n, nn]
      s%ic = [s%ic, ic]
   end if
end do
contains
real(dp) function pop_std(x)
   real(dp), intent(in) :: x(:)
   pop_std = sqrt(np_sum((x - np_mean(x))**2)/size(x))
end function pop_std
end function per_date_ic

function compute_ic_timeseries(result, method, return_col, min_obs_per_date) result(ts)
! compute_ic_timeseries: per-date IC series for every horizon, in horizon order
type(signal_diagnostics_result_t), intent(in) :: result
integer, intent(in), optional :: method, return_col, min_obs_per_date
type(ic_series_t), allocatable :: ts(:)
integer :: ih
allocate (ts(size(result%horizon_labels)))
do ih = 1, size(ts)
   ts(ih) = per_date_ic(result%pairs(ih), method, return_col, min_obs_per_date)
end do
end function compute_ic_timeseries

real(dp) function infer_periods_per_year(dates) result(ppy)
! _infer_periods_per_year: median day gap classified into a qis frequency
integer, intent(in) :: dates(:)
real(dp), parameter :: gaps(7) = [3.0_dp, 10.0_dp, 20.0_dp, 45.0_dp, 75.0_dp, 135.0_dp, 270.0_dp]
character(len=3), parameter :: freqs(7) = ['B  ', 'W  ', '2W ', 'ME ', '2ME', 'QE ', '2QE']
integer, allocatable :: s(:)
real(dp) :: med
integer :: i
ppy = nan()
if (size(dates) < 2) return
s = dates(argsort(real(dates, dp)))
med = median(real(s(2:) - s(:size(s) - 1), dp))
if (.not. (is_finite(med) .and. med > 0.0_dp)) return
do i = 1, 7
   if (med <= gaps(i)) then
      ppy = get_annualization_factor(trim(freqs(i)))
      return
   end if
end do
ppy = get_annualization_factor('YE')
end function infer_periods_per_year

real(dp) function ic_periods_per_year(label, pairs, freqs, periods_per_year, ic_dates) result(ppy)
! _ic_periods_per_year: a string horizon is its own grid; an integer horizon h has af / h
! periods per year, af = periods_per_year or the factor of the finest native frequency
character(len=*), intent(in) :: label
type(sig_pairs_t), intent(in) :: pairs
character(len=*), intent(in) :: freqs(:)
real(dp), intent(in), optional :: periods_per_year
integer, intent(in) :: ic_dates(:)
integer :: h, k
if (.not. is_int_label(label)) then
   ppy = get_annualization_factor(trim(label))
   return
end if
read (label, *) h
if (present(periods_per_year)) then
   ppy = periods_per_year/h
   return
end if
if (pairs%n > 0) then
   ppy = -huge(1.0_dp)
   do k = 1, size(freqs)
      if (any(pairs%asset_freq(:pairs%n) == k)) &
         ppy = max(ppy, get_annualization_factor(trim(freqs(k))))
   end do
   if (ppy > -huge(1.0_dp)) then
      ppy = ppy/h
      return
   end if
end if
ppy = infer_periods_per_year(ic_dates)
end function ic_periods_per_year

function estimate_ic_ir(result, method, return_col, periods_per_year, min_obs_per_date) &
   result(rows)
! estimate_ic_ir: mean, std, IC_IR, annualised IC_IR, t-stat and hit rate of the per-date IC
type(signal_diagnostics_result_t), intent(in) :: result
integer, intent(in), optional :: method, return_col, min_obs_per_date
real(dp), intent(in), optional :: periods_per_year
type(ic_ir_t), allocatable :: rows(:)
type(ic_series_t), allocatable :: ts(:)
integer :: ih, n
real(dp) :: ppy
ts = compute_ic_timeseries(result, method, return_col, min_obs_per_date)
allocate (rows(size(ts)))
do ih = 1, size(ts)
   n = size(ts(ih)%ic)
   if (n == 0) cycle
   associate (r => rows(ih), s => ts(ih)%ic)
      r%n_dates = n
      r%mean_ic = np_sum(s)/n
      if (n > 1) then
         r%std_ic = sqrt(np_sum((r%mean_ic - s)**2)/(n - 1))
      else
         r%std_ic = nan()
      end if
      ppy = ic_periods_per_year(result%horizon_labels(ih), result%pairs(ih), result%freqs, &
         periods_per_year, ts(ih)%dates)
      r%ic_ir = nan()
      if (r%std_ic > 0.0_dp) r%ic_ir = r%mean_ic/r%std_ic
      r%ic_ir_an = nan()
      if (is_finite(r%ic_ir) .and. is_finite(ppy)) r%ic_ir_an = r%ic_ir*sqrt(ppy)
      r%t_stat = nan()
      if (is_finite(r%ic_ir)) r%t_stat = r%ic_ir*sqrt(real(n, dp))
      r%hit_rate = real(count(s > 0.0_dp), dp)/n
   end associate
end do
end function estimate_ic_ir

end module qis_signal_diagnostics
