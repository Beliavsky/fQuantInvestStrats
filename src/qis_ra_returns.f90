! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/linear/ra_returns.py: returns divided by a lagged EWM volatility and the
! signals built on them (long/short filters, CDF signal maps, rolling and periodic sums,
! risk-adjusted momentum).
!
! Panels are x(t, n): rows = dates, columns = assets. NaN = missing. A Python weight_lag of
! None maps to weight_lag = 0 (no shift).
module qis_ra_returns
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_stats, only: norm_cdf
use qis_np_ops, only: shift
use qis_dates, only: parse_freq, roll_forward, date_range, freq_t
use qis_ewm, only: compute_ewm_vol, compute_ewm_long_short_filter, ewm_recursion, MEAN_ADJ_NONE
implicit none
private

! SignalMapType
integer, parameter, public :: SIGNAL_NORMAL_CDF = 1, SIGNAL_LAPLACE_CDF = 2, SIGNAL_EXP_CDF = 3
! ReturnsTransform
integer, parameter, public :: ROLLING_RA_RETURNS = 1, EWMA_RETURNS_MOMENTUM = 2
real(dp), parameter :: EXP_CDF_ANCHOR = 1.25_dp

public :: compute_ra_returns, compute_ewm_long_short_filtered_ra_returns, map_signal_to_weight, &
   compute_rolling_ra_returns, compute_sum_rolling_ra_returns, compute_sum_freq_ra_returns, &
   compute_ewm_ra_returns_momentum, get_paired_rareturns_signals, compute_returns_transform, &
   rolling_sum, resample_freq_labels

contains

subroutine compute_ra_returns(returns, ra_returns, weights, ewm_vol, span, ewm_lambda, spans, &
   ewm_lambdas, vol_target, mean_adj_type, init_value, vol_floor_quantile, &
   vol_floor_quantile_roll_period, warmup_period, is_log_returns_to_arithmetic, weight_lag)
! compute_ra_returns: ra_t = w_t r_t with w = vol_target / sigma (per-period EWM vol, not
! annualised) lagged by weight_lag (default 1); vol_target absent is the unit target
real(dp), intent(in) :: returns(:, :)
real(dp), intent(out) :: ra_returns(:, :), weights(:, :), ewm_vol(:, :)
real(dp), intent(in), optional :: span, ewm_lambda, spans(:), ewm_lambdas(:), vol_target, &
   init_value(:), vol_floor_quantile
integer, intent(in), optional :: mean_adj_type, vol_floor_quantile_roll_period, warmup_period, &
   weight_lag
logical, intent(in), optional :: is_log_returns_to_arithmetic
real(dp) :: lam, vt
integer :: wl
logical :: to_arith
vt = 1.0_dp
if (present(vol_target)) vt = vol_target
wl = 1
if (present(weight_lag)) wl = weight_lag
to_arith = .false.
if (present(is_log_returns_to_arithmetic)) to_arith = is_log_returns_to_arithmetic
if (present(spans)) then
   ewm_vol = compute_ewm_vol(returns, ewm_lambdas=1.0_dp - 2.0_dp/(spans + 1.0_dp), &
      mean_adj_type=mean_adj_type, init_value=init_value, vol_floor_quantile=vol_floor_quantile, &
      vol_floor_quantile_roll_period=vol_floor_quantile_roll_period, warmup_period=warmup_period)
else if (present(ewm_lambdas) .and. .not. present(span)) then
   ewm_vol = compute_ewm_vol(returns, ewm_lambdas=ewm_lambdas, &
      mean_adj_type=mean_adj_type, init_value=init_value, vol_floor_quantile=vol_floor_quantile, &
      vol_floor_quantile_roll_period=vol_floor_quantile_roll_period, warmup_period=warmup_period)
else
   lam = 0.94_dp
   if (present(ewm_lambda)) lam = ewm_lambda
   if (present(span)) lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
   ewm_vol = compute_ewm_vol(returns, ewm_lambda=lam, &
      mean_adj_type=mean_adj_type, init_value=init_value, vol_floor_quantile=vol_floor_quantile, &
      vol_floor_quantile_roll_period=vol_floor_quantile_roll_period, warmup_period=warmup_period)
end if
! npo.to_finite_reciprocal(fill_value=nan, is_gt_zero=True)
where (is_finite(ewm_vol) .and. ewm_vol > 0.0_dp)
   weights = 1.0_dp/ewm_vol
elsewhere
   weights = nan()
end where
where (.not. is_finite(weights)) weights = nan()
weights = vt*weights
if (wl /= 0) weights = shift(weights, wl)
if (to_arith) then
   ra_returns = expm1_(returns)*weights
else
   ra_returns = returns*weights
end if
end subroutine compute_ra_returns

elemental real(dp) function expm1_(x)
! np.expm1, accurate for small arguments (u - 1) x / log(u)
real(dp), intent(in) :: x
real(dp) :: u
u = exp(x)
if (u == 1.0_dp .or. .not. is_finite(x)) then
   expm1_ = u - 1.0_dp
   if (u == 1.0_dp) expm1_ = x
else if (u - 1.0_dp == -1.0_dp) then
   expm1_ = -1.0_dp
else
   expm1_ = (u - 1.0_dp)*x/log(u)
end if
end function expm1_

function compute_ewm_long_short_filtered_ra_returns(returns, vol_span, long_span, short_span, &
   warmup_period, weight_lag, mean_adj_type) result(filter)
! compute_ewm_long_short_filtered_ra_returns: long/short EWM filter of returns divided by their
! lagged EWM vol at vol_span (default 31). vol_span <= 0, short_span <= 0 and
! warmup_period <= 0 mean None. Defaults long_span=63, short_span=5, warmup_period=21
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: vol_span, long_span, short_span
integer, intent(in), optional :: warmup_period, weight_lag, mean_adj_type
real(dp) :: filter(size(returns, 1), size(returns, 2))
real(dp), dimension(size(returns, 1), size(returns, 2)) :: ra, w, v
real(dp) :: vs, ls, ss
integer :: wp
vs = 31.0_dp
if (present(vol_span)) vs = vol_span
ls = 63.0_dp
if (present(long_span)) ls = long_span
ss = 5.0_dp
if (present(short_span)) ss = short_span
wp = 21
if (present(warmup_period)) wp = warmup_period
if (vs > 0.0_dp .and. vs < 1.0_dp) call qis_error( &
   "compute_ewm_long_short_filtered_ra_returns: vol_span must be >= 1")
if (ls < 1.0_dp) call qis_error("compute_ewm_long_short: long_span must be >= 1")
if (ss > 0.0_dp) then
   if (ss < 1.0_dp) call qis_error("compute_ewm_long_short: short_span must be >= 1")
   if (ss >= ls) call qis_error("compute_ewm_long_short: short_span must be strictly less than long_span")
end if
if (vs > 0.0_dp) then
   call compute_ra_returns(returns, ra, w, v, span=vs, mean_adj_type=mean_adj_type, &
      weight_lag=weight_lag)
else
   ra = returns
end if
filter = compute_ewm_long_short_filter(ra, long_span=ls, short_span=ss, warmup_period=wp)
end function compute_ewm_long_short_filtered_ra_returns

function map_signal_to_weight(signals, signal_map_type, loc, loc_df, scale, tail_level, &
   slope_right, slope_left, tail_decay_right, tail_decay_left) result(weight)
! map_signal_to_weight: weight in (-1, 1) from a signal through 2 F(x) - 1 for the normal or
! Laplace cdf, or the asymmetric exponential map ExpCDF with optional tail fading.
! loc is a scalar (default 0) or a panel loc_df(t, n); scale, tail_level, slope_right,
! slope_left, tail_decay_right, tail_decay_left are size 1 or n (per column)
real(dp), intent(in) :: signals(:, :)
integer, intent(in), optional :: signal_map_type
real(dp), intent(in), optional :: loc, loc_df(:, :), scale(:), tail_level(:), slope_right(:), &
   slope_left(:), tail_decay_right(:), tail_decay_left(:)
real(dp) :: weight(size(signals, 1), size(signals, 2))
real(dp), dimension(size(signals, 2)) :: sc, tl, sr, sl, tdr, tdl, scale_neg, scale_pos
real(dp), dimension(size(signals, 1)) :: x, lc, z, s_neg, s_pos, xl, xr, fl, fr
integer :: smt, n, j, i
n = size(signals, 2)
smt = SIGNAL_NORMAL_CDF
if (present(signal_map_type)) smt = signal_map_type
sc = col(scale, 1.0_dp, 'scale')
tl = col(tail_level, 1.0_dp, 'tail_level')
sr = col(slope_right, 0.5_dp, 'slope_right')
sl = col(slope_left, 0.5_dp, 'slope_left')
tdr = col(tail_decay_right, 0.0_dp, 'tail_decay_right')
tdl = col(tail_decay_left, 0.0_dp, 'tail_decay_left')
if (smt == SIGNAL_NORMAL_CDF .or. smt == SIGNAL_LAPLACE_CDF) then
   if (any(tl /= 1.0_dp) .or. any(sr /= 0.5_dp) .or. any(sl /= 0.5_dp) .or. &
       present(tail_decay_right) .or. present(tail_decay_left)) &
      call qis_warn("map_signal_to_weight: ExpCDF-only arguments ignored")
end if
if (smt == SIGNAL_EXP_CDF) then
   if (any(tl <= sr) .or. any(tl <= sl)) &
      call qis_error("must be tail>slope_positive and tail > slope_negative")
   scale_neg = EXP_CDF_ANCHOR**2*sc/log(tl/(tl - sl))
   scale_pos = EXP_CDF_ANCHOR**2*sc/log(tl/(tl - sr))
end if
do j = 1, n
   x = signals(:, j)
   if (present(loc_df)) then
      lc = loc_df(:, j)
   else if (present(loc)) then
      lc = loc
   else
      lc = 0.0_dp
   end if
   select case (smt)
   case (SIGNAL_NORMAL_CDF)
      weight(:, j) = 2.0_dp*norm_cdf((x - lc)/sc(j)) - 1.0_dp
   case (SIGNAL_LAPLACE_CDF)
      z = (x - lc)/sc(j)
      do i = 1, size(x)
         if (is_nan(z(i))) then
            weight(i, j) = nan()
         else if (z(i) > 0.0_dp) then
            weight(i, j) = 2.0_dp*(1.0_dp - 0.5_dp*exp(-z(i))) - 1.0_dp
         else
            weight(i, j) = 2.0_dp*(0.5_dp*exp(z(i))) - 1.0_dp
         end if
      end do
   case (SIGNAL_EXP_CDF)
      s_neg = -tl(j)*(1.0_dp - exp(-(x - lc)**2/scale_neg(j)))
      s_pos = tl(j)*(1.0_dp - exp(-(x - lc)**2/scale_pos(j)))
      where (is_finite(x) .and. x < lc)
         weight(:, j) = s_neg
      elsewhere
         weight(:, j) = s_pos
      end where
      if (present(tail_decay_right) .or. present(tail_decay_left)) then
         xl = x + tl(j) - merge(lc, 0.0_dp, lc < 0.0_dp)
         if (present(tail_decay_left)) then
            where (xl < 0.0_dp)
               fl = exp(xl/tdl(j))
            elsewhere
               fl = 1.0_dp
            end where
         else
            fl = 1.0_dp
         end if
         xr = x - tl(j) - merge(lc, 0.0_dp, lc > 0.0_dp)
         if (present(tail_decay_right)) then
            where (xr > 0.0_dp)
               fr = exp(-xr/tdr(j))
            elsewhere
               fr = 1.0_dp
            end where
         else
            fr = 1.0_dp
         end if
         where (xr > 0.0_dp)
            weight(:, j) = weight(:, j)*fr
         elsewhere
            weight(:, j) = weight(:, j)*fl
         end where
      end if
   case default
      call qis_error("map_signal_to_weight: signal_map_type not implemented")
   end select
end do
contains
   function col(v, default, name) result(w)
   real(dp), intent(in), optional :: v(:)
   real(dp), intent(in) :: default
   character(len=*), intent(in) :: name
   real(dp) :: w(n)
   if (.not. present(v)) then
      w = default
   else if (size(v) == 1) then
      w = v(1)
   else if (size(v) == n) then
      w = v
   else
      call qis_error(name//" must have one entry per column")
   end if
   end function col
end function map_signal_to_weight

function rolling_sum(x, window) result(y)
! DataFrame.rolling(window).sum(): NaN unless all window values are present
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: window
real(dp) :: y(size(x, 1), size(x, 2))
integer :: i, j
y = nan()
do j = 1, size(x, 2)
   do i = window, size(x, 1)
      if (all(.not. is_nan(x(i - window + 1:i, j)))) y(i, j) = sum(x(i - window + 1:i, j))
   end do
end do
end function rolling_sum

function compute_rolling_ra_returns(returns, span, ewm_lambda_eod, vol_target, weight_shift, &
   is_log_returns_to_arithmetic) result(ra)
! compute_rolling_ra_returns: ra returns of the rolling span-sum of returns (span > 1, with
! lambda from span) or of the returns themselves (span = 1, lambda = ewm_lambda_eod)
real(dp), intent(in) :: returns(:, :)
integer, intent(in), optional :: span, weight_shift
real(dp), intent(in), optional :: ewm_lambda_eod, vol_target
logical, intent(in), optional :: is_log_returns_to_arithmetic
real(dp) :: ra(size(returns, 1), size(returns, 2))
real(dp), dimension(size(returns, 1), size(returns, 2)) :: rr, w, v
real(dp) :: lam
integer :: sp
logical :: la
sp = 1
if (present(span)) sp = span
la = .true.
if (present(is_log_returns_to_arithmetic)) la = is_log_returns_to_arithmetic
if (sp > 1) then
   rr = rolling_sum(returns, sp)
   lam = 1.0_dp - 2.0_dp/(sp + 1.0_dp)
else
   lam = 0.94_dp
   if (present(ewm_lambda_eod)) lam = ewm_lambda_eod
   rr = returns
end if
call compute_ra_returns(rr, ra, w, v, ewm_lambda=lam, vol_target=vol_target, &
   weight_lag=weight_shift, is_log_returns_to_arithmetic=la)
end function compute_rolling_ra_returns

function compute_sum_rolling_ra_returns(returns, span, ewm_lambda, vol_target, weight_shift, &
   is_log_returns_to_arithmetic, is_norm) result(s)
! compute_sum_rolling_ra_returns: rolling span-sum of ra returns, divided by sqrt(span) when
! is_norm (default)
real(dp), intent(in) :: returns(:, :)
integer, intent(in), optional :: span, weight_shift
real(dp), intent(in), optional :: ewm_lambda, vol_target
logical, intent(in), optional :: is_log_returns_to_arithmetic, is_norm
real(dp) :: s(size(returns, 1), size(returns, 2))
real(dp), dimension(size(returns, 1), size(returns, 2)) :: ra, w, v
real(dp) :: lam
integer :: sp
logical :: la, nm
sp = 1
if (present(span)) sp = span
lam = 0.94_dp
if (present(ewm_lambda)) lam = ewm_lambda
la = .true.
if (present(is_log_returns_to_arithmetic)) la = is_log_returns_to_arithmetic
nm = .true.
if (present(is_norm)) nm = is_norm
call compute_ra_returns(returns, ra, w, v, ewm_lambda=lam, vol_target=vol_target, &
   weight_lag=weight_shift, is_log_returns_to_arithmetic=la)
if (sp > 1) then
   s = rolling_sum(ra, sp)
   if (nm) s = s/sqrt(real(sp, dp))
else
   s = ra
end if
end function compute_sum_rolling_ra_returns

subroutine resample_freq_labels(dates, freq, labels, bin)
! pandas resample(freq) bins: labels are the period ends from the first to the last
! observation; bin(i) is the label index of dates(i)
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: labels(:), bin(:)
type(freq_t) :: f
integer :: i, k
f = parse_freq(freq)
f%mult = 1
allocate (bin(size(dates)))
labels = date_range(roll_forward(dates(1), f), roll_forward(dates(size(dates)), f), freq)
k = 1
do i = 1, size(dates)
   do while (labels(k) < dates(i))
      k = k + 1
   end do
   bin(i) = k
end do
end subroutine resample_freq_labels

subroutine compute_sum_freq_ra_returns(dates, returns, out_dates, sums, freq, span, ewm_lambda, &
   vol_target, weight_shift, is_log_returns_to_arithmetic, is_norm, warmup_period)
! compute_sum_freq_ra_returns: ra returns summed over the periods of freq (default 'B': no
! resampling), divided by sqrt of the number of terms when is_norm (default)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: returns(:, :)
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: sums(:, :)
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: span, ewm_lambda, vol_target
integer, intent(in), optional :: weight_shift, warmup_period
logical, intent(in), optional :: is_log_returns_to_arithmetic, is_norm
real(dp), dimension(size(returns, 1), size(returns, 2)) :: ra, w, v
integer, allocatable :: bin(:), cnt(:, :)
character(len=:), allocatable :: fr
logical :: la, nm
integer :: i, j
fr = 'B'
if (present(freq)) fr = freq
la = .true.
if (present(is_log_returns_to_arithmetic)) la = is_log_returns_to_arithmetic
nm = .true.
if (present(is_norm)) nm = is_norm
call compute_ra_returns(returns, ra, w, v, span=span, ewm_lambda=ewm_lambda, &
   vol_target=vol_target, weight_lag=weight_shift, is_log_returns_to_arithmetic=la, &
   warmup_period=warmup_period)
if (fr == 'B' .or. fr == 'D') then
   out_dates = dates
   sums = ra
   return
end if
call resample_freq_labels(dates, fr, out_dates, bin)
allocate (sums(size(out_dates), size(returns, 2)), cnt(size(out_dates), size(returns, 2)))
sums = 0.0_dp
cnt = 0
do j = 1, size(returns, 2)
   do i = 1, size(dates)
      if (.not. is_nan(ra(i, j))) then
         sums(bin(i), j) = sums(bin(i), j) + ra(i, j)
         cnt(bin(i), j) = cnt(bin(i), j) + 1
      end if
   end do
end do
if (nm) then
   where (cnt > 0)
      sums = sums/sqrt(real(cnt, dp))
   elsewhere
      sums = nan()
   end where
end if
end subroutine compute_sum_freq_ra_returns

function compute_ewm_ra_returns_momentum(returns, momentum_span, momentum_lambda, vol_span, &
   vol_lambda, weight_shift) result(signal)
! compute_ewm_ra_returns_momentum: unit-variance EWM of the ra returns (default momentum_span
! 63, vol_span 31; the lambdas override the spans)
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: momentum_span, momentum_lambda, vol_span, vol_lambda
integer, intent(in), optional :: weight_shift
real(dp) :: signal(size(returns, 1), size(returns, 2))
real(dp), dimension(size(returns, 1), size(returns, 2)) :: ra, w, v
real(dp) :: ml, vl
ml = 1.0_dp - 2.0_dp/(63.0_dp + 1.0_dp)
if (present(momentum_span)) ml = 1.0_dp - 2.0_dp/(momentum_span + 1.0_dp)
if (present(momentum_lambda)) ml = momentum_lambda
vl = 1.0_dp - 2.0_dp/(31.0_dp + 1.0_dp)
if (present(vol_span)) vl = 1.0_dp - 2.0_dp/(vol_span + 1.0_dp)
if (present(vol_lambda)) vl = vol_lambda
call compute_ra_returns(returns, ra, w, v, ewm_lambda=vl, weight_lag=weight_shift)
signal = ewm_recursion(ra, [0.0_dp], ewm_lambda=ml, is_unit_vol_scaling=.true.)
end function compute_ewm_ra_returns_momentum

subroutine get_paired_rareturns_signals(dates, returns, signal, out_dates, ra_return, indicator, &
   freq, span, is_nonoverlapping, ra_returns_ewm_vol_lambda, is_mean_adjust_returns)
! get_paired_rareturns_signals: normalised period sums of ra returns at freq (default 'BQE')
! paired with the last signal of the previous period, or rolling span sums paired with the
! signal span rows earlier (is_nonoverlapping = .false.)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: returns(:, :), signal(:, :)
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: ra_return(:, :), indicator(:, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: span
logical, intent(in), optional :: is_nonoverlapping, is_mean_adjust_returns
real(dp), intent(in), optional :: ra_returns_ewm_vol_lambda
character(len=:), allocatable :: fr
integer, allocatable :: labels(:), bin(:)
real(dp) :: lam, s
integer :: sp, i, j, k, c
logical :: nonov
fr = 'BQE'
if (present(freq)) fr = freq
sp = 63
if (present(span)) sp = span
nonov = .true.
if (present(is_nonoverlapping)) nonov = is_nonoverlapping
lam = 0.94_dp
if (present(ra_returns_ewm_vol_lambda)) lam = ra_returns_ewm_vol_lambda
if (nonov) then
   call compute_sum_freq_ra_returns(dates, returns, out_dates, ra_return, freq=fr, &
      ewm_lambda=lam, is_norm=.true.)
   call resample_freq_labels(dates, fr, labels, bin)
   allocate (indicator(size(labels), size(signal, 2)))
   indicator = nan()
   do i = 1, size(dates)
      do j = 1, size(signal, 2)
         if (.not. is_nan(signal(i, j))) indicator(bin(i), j) = signal(i, j)
      end do
   end do
   indicator = shift(indicator, 1)
else
   out_dates = dates
   ra_return = compute_sum_rolling_ra_returns(returns, span=sp, ewm_lambda=lam, is_norm=.true.)
   indicator = shift(signal, sp)
end if
if (present(is_mean_adjust_returns)) then
   if (is_mean_adjust_returns) then
      do j = 1, size(ra_return, 2)
         s = 0.0_dp
         c = 0
         do k = 1, size(ra_return, 1)
            if (.not. is_nan(ra_return(k, j))) then
               s = s + ra_return(k, j)
               c = c + 1
            end if
            if (c > 0) ra_return(k, j) = ra_return(k, j) - s/c
         end do
      end do
   end if
end if
end subroutine get_paired_rareturns_signals

function compute_returns_transform(returns, returns_transform, momentum_span, vol_span, &
   rolling_ra_returns_span) result(out)
! compute_returns_transform: rolling ra returns (default, span 31) or ra momentum
! (momentum_span 31, vol_span 33)
real(dp), intent(in) :: returns(:, :)
integer, intent(in), optional :: returns_transform, rolling_ra_returns_span
real(dp), intent(in), optional :: momentum_span, vol_span
real(dp) :: out(size(returns, 1), size(returns, 2))
integer :: rt, rs
real(dp) :: ms, vs
rt = ROLLING_RA_RETURNS
if (present(returns_transform)) rt = returns_transform
rs = 31
if (present(rolling_ra_returns_span)) rs = rolling_ra_returns_span
ms = 31.0_dp
if (present(momentum_span)) ms = momentum_span
vs = 33.0_dp
if (present(vol_span)) vs = vol_span
select case (rt)
case (ROLLING_RA_RETURNS)
   out = compute_rolling_ra_returns(returns, span=rs, weight_shift=1)
case (EWMA_RETURNS_MOMENTUM)
   out = compute_ewm_ra_returns_momentum(returns, momentum_span=ms, vol_span=vs, weight_shift=1)
case default
   call qis_error("returns_transform not implemented")
end select
end function compute_returns_transform

end module qis_ra_returns
