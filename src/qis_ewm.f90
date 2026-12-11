! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/linear/ewm.py: the exponentially weighted moving-average engine.
!
! Every estimator is the recursion s_t = (1 - lambda) x_t + lambda s_{t-1}, applied to the
! observations (mean), their squares (variance) or outer products (covariance, beta).
! Data are x(t, n): rows are dates, columns are assets; tensors are a(t, n, n).
! Missing values are NaN. Decay is given as ewm_lambda or span (span takes precedence,
! lambda = 1 - 2/(span + 1)); the column-wise functions also accept one decay per column
! through the optional arrays spans(:) / ewm_lambdas(:) (the ndarray decay of the Python code).
! Python keyword defaults map to optional arguments with the same defaults. A Python argument
! whose default is None maps to an absent optional argument unless documented otherwise.
module qis_ewm
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_linalg, only: sym_eig, solve
use qis_dates, only: infer_annualisation_factor, date_range
implicit none
private

! NanBackfill: what the recursion carries across a missing observation
integer, parameter, public :: NAN_FFILL = 1          ! hold the last state
integer, parameter, public :: NAN_DEFLATED_FFILL = 2 ! decay the last state by lambda
integer, parameter, public :: NAN_ZERO_FILL = 3      ! reset the state to zero
integer, parameter, public :: NAN_NAN_FILL = 4       ! reset to zero and report nan at the gap
! InitType: seed of a recursion when no init_value is given
integer, parameter, public :: INIT_ZERO = 1, INIT_X0 = 2, INIT_MEAN = 3, INIT_VAR = 4
! MeanAdjType: which mean is removed before a second moment
integer, parameter, public :: MEAN_ADJ_NONE = 1, MEAN_ADJ_INSAMPLE = 2, &
   MEAN_ADJ_EXPANDING = 3, MEAN_ADJ_EWMA = 4
! CrossXyType: statistic returned by compute_ewm_cross_xy
integer, parameter, public :: CROSS_XY_COVAR = 1, CROSS_XY_BETA = 2, CROSS_XY_CORR = 3
! relative eigenvalue threshold of the unit-diagonal factor moment matrix (_BETA_SINGULAR_RCOND)
real(dp), parameter, public :: BETA_SINGULAR_RCOND = 1.0e-12_dp

public :: ewm_recursion, compute_ewm, compute_ewm_vol, compute_ewm_newey_west_vol, &
   compute_roll_mean, compute_rolling_mean_adj, compute_ewm_cross_xy, &
   compute_ewm_long_short, compute_ewm_long_short_filter, &
   compute_ewm_covar, compute_ewm_covar_newey_west, compute_ewm_covar_tensor, &
   compute_ewm_corr_top_row, compute_ewm_corr_pairs, compute_ewm_covar_tensor_vol_norm_returns, &
   compute_ewm_xy_beta_tensor, compute_one_factor_ewm_betas, solve_betas, &
   compute_ewm_beta_alpha_forecast, compute_ewm_alpha_r2_given_prediction, &
   compute_ewm_sharpe, compute_ewm_sharpe_from_prices, compute_ewm_std1_norm, &
   ewm_vol_assymetric, compute_ewm_trend_slope, &
   set_init_dim1, set_init_dim2, second_moment_init, to_decay, covar_update, covar_update_xy, &
   covar_to_corr_vols, set_warmup_nans, rolling_quantile_lower, finite_or_nan, &
   to_finite_ratio, resolve_annualization_factor, log_returns

interface ewm_recursion
   module procedure ewm_recursion_2d, ewm_recursion_1d
end interface ewm_recursion
interface compute_ewm
   module procedure compute_ewm_2d, compute_ewm_1d
end interface compute_ewm
interface compute_ewm_vol
   module procedure compute_ewm_vol_2d, compute_ewm_vol_1d
end interface compute_ewm_vol
interface compute_roll_mean
   module procedure compute_roll_mean_2d, compute_roll_mean_1d
end interface compute_roll_mean
interface compute_rolling_mean_adj
   module procedure compute_rolling_mean_adj_2d, compute_rolling_mean_adj_1d
end interface compute_rolling_mean_adj
interface compute_ewm_cross_xy
   module procedure compute_ewm_cross_xy_2d, compute_ewm_cross_xy_12, compute_ewm_cross_xy_11
end interface compute_ewm_cross_xy
interface compute_ewm_covar
   module procedure compute_ewm_covar_2d, compute_ewm_covar_1d
end interface compute_ewm_covar
interface compute_ewm_xy_beta_tensor
   module procedure compute_ewm_xy_beta_tensor_2d, compute_ewm_xy_beta_tensor_12
end interface compute_ewm_xy_beta_tensor
interface compute_ewm_beta_alpha_forecast
   module procedure compute_ewm_beta_alpha_forecast_2d, compute_ewm_beta_alpha_forecast_12
end interface compute_ewm_beta_alpha_forecast
interface compute_ewm_trend_slope
   module procedure compute_ewm_trend_slope_2d, compute_ewm_trend_slope_1d
end interface compute_ewm_trend_slope
interface set_warmup_nans
   module procedure set_warmup_nans_2d, set_warmup_nans_1d
end interface set_warmup_nans

contains

! ============================================================ small helpers

elemental real(dp) function finite_or_nan(x)
! npo.to_finite_np(data, fill_value=np.nan): +/-inf become nan
real(dp), intent(in) :: x
if (is_finite(x)) then
   finite_or_nan = x
else
   finite_or_nan = nan()
end if
end function finite_or_nan

function bcast(v, n, name) result(w)
! broadcast a scalar-like (size 1) or per-column (size n) vector to n entries
real(dp), intent(in) :: v(:)
integer, intent(in) :: n
character(len=*), intent(in) :: name
real(dp) :: w(n)
if (size(v) == 1) then
   w = v(1)
else if (size(v) == n) then
   w = v
else
   call qis_error(name//": size does not match the number of columns")
end if
end function bcast

subroutine check_span(s)
real(dp), intent(in) :: s(:)
if (any(.not. is_finite(s))) call qis_error("span must be finite and >= 1")
if (any(s < 1.0_dp)) call qis_error("span must be finite and >= 1")
end subroutine check_span

subroutine check_lambda(l)
real(dp), intent(in) :: l(:)
if (any(.not. is_finite(l))) call qis_error("ewm_lambda must be finite and in [0, 1)")
if (any(l < 0.0_dp) .or. any(l >= 1.0_dp)) call qis_error("ewm_lambda must be finite and in [0, 1)")
end subroutine check_lambda

function to_decay(n, span, ewm_lambda, spans, ewm_lambdas) result(lam)
! _to_decay: validate and select the decay of n columns; a span takes precedence over a decay,
! and per-column spans/ewm_lambdas (size 1 or n) take precedence over the scalars
integer, intent(in) :: n
real(dp), intent(in), optional :: span, ewm_lambda, spans(:), ewm_lambdas(:)
real(dp) :: lam(n)
if (present(spans)) then
   call check_span(spans)
   lam = 1.0_dp - 2.0_dp/(bcast(spans, n, 'spans') + 1.0_dp)
else if (present(span)) then
   call check_span([span])
   lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
else if (present(ewm_lambdas)) then
   call check_lambda(ewm_lambdas)
   lam = bcast(ewm_lambdas, n, 'ewm_lambdas')
else if (present(ewm_lambda)) then
   call check_lambda([ewm_lambda])
   lam = ewm_lambda
else
   lam = 0.94_dp
end if
end function to_decay

real(dp) function scalar_decay(span, ewm_lambda) result(lam)
! decay of the covariance and beta kernels, which take a scalar smoothing parameter
real(dp), intent(in), optional :: span, ewm_lambda
real(dp) :: l(1)
l = to_decay(1, span=span, ewm_lambda=ewm_lambda)
lam = l(1)
end function scalar_decay

function set_init_dim1(data, init_type) result(init_value)
! set_init_dim1: seed of an EWM recursion run on data, one value per column. ZERO gives 0,
! X0 the first finite value, MEAN the nanmean, VAR the nanvar (ddof=0); an empty column gives 0
real(dp), intent(in) :: data(:, :)
integer, intent(in), optional :: init_type
real(dp) :: init_value(size(data, 2))
integer :: it, j, i, cnt
real(dp) :: s, m
it = INIT_X0
if (present(init_type)) it = init_type
do j = 1, size(data, 2)
   init_value(j) = 0.0_dp
   select case (it)
   case (INIT_ZERO)
   case (INIT_X0)
      do i = 1, size(data, 1)
         if (is_finite(data(i, j))) then
            init_value(j) = data(i, j)
            exit
         end if
      end do
   case (INIT_MEAN, INIT_VAR)
      cnt = 0
      s = 0.0_dp
      do i = 1, size(data, 1)
         if (is_finite(data(i, j))) then
            cnt = cnt + 1
            s = s + data(i, j)
         end if
      end do
      if (cnt > 0) then
         m = s/cnt
         if (it == INIT_MEAN) then
            init_value(j) = m
         else
            s = 0.0_dp
            do i = 1, size(data, 1)
               if (is_finite(data(i, j))) s = s + (data(i, j) - m)**2
            end do
            init_value(j) = s/cnt
         end if
      end if
   case default
      call qis_error("in set_init_dim1: unsupported init_type")
   end select
end do
end function set_init_dim1

function set_init_dim2(n, init_type) result(init_value)
! set_init_dim2: seed matrix of an EWM covariance recursion, zeros for ZERO and X0
integer, intent(in) :: n
integer, intent(in), optional :: init_type
real(dp) :: init_value(n, n)
if (present(init_type)) then
   if (init_type /= INIT_ZERO .and. init_type /= INIT_X0) &
      call qis_error("in set_initial_condition_dim2: unsupported init_type")
end if
init_value = 0.0_dp
end function set_init_dim2

function second_moment_init(x, y, init_type) result(init_value)
! _second_moment_init: seed of the EWM second moment of x*y on the scale of that product.
! VAR gives the full-sample covariance over the rows where both are finite
real(dp), intent(in) :: x(:, :), y(:, :)
integer, intent(in) :: init_type
real(dp) :: init_value(size(x, 2))
integer :: j, i, cnt
real(dp) :: mx, my, s
logical :: both
if (init_type /= INIT_VAR) then
   init_value = set_init_dim1(x*y, init_type)
   return
end if
do j = 1, size(x, 2)
   cnt = 0
   mx = 0.0_dp
   my = 0.0_dp
   do i = 1, size(x, 1)
      both = is_finite(x(i, j)) .and. is_finite(y(i, j))
      if (both) then
         cnt = cnt + 1
         mx = mx + x(i, j)
         my = my + y(i, j)
      end if
   end do
   if (cnt == 0) then
      init_value(j) = 0.0_dp
      cycle
   end if
   mx = mx/cnt
   my = my/cnt
   s = 0.0_dp
   do i = 1, size(x, 1)
      if (is_finite(x(i, j)) .and. is_finite(y(i, j))) s = s + (x(i, j) - mx)*(y(i, j) - my)
   end do
   init_value(j) = s/cnt
end do
end function second_moment_init

integer function mean_init_type(init_type)
! _mean_init_type: VAR maps to MEAN for a mean recursion
integer, intent(in) :: init_type
mean_init_type = init_type
if (init_type == INIT_VAR) mean_init_type = INIT_MEAN
end function mean_init_type

subroutine check_mean_init_type(init_type, name)
! _check_mean_init_type
integer, intent(in) :: init_type
character(len=*), intent(in) :: name
if (init_type == INIT_VAR) call qis_error(name//": InitType.VAR seeds a second-moment "// &
   "recursion; a mean recursion takes ZERO, X0 or MEAN")
end subroutine check_mean_init_type

function resolve_annualization_factor(annualization_factor, dates, name) result(af)
! the annualisation factor: given, inferred from dates (infer_annualisation_factor_from_df),
! or 1 with a warning (the ndarray fallback of _annualise)
real(dp), intent(in), optional :: annualization_factor
integer, intent(in), optional :: dates(:)
character(len=*), intent(in) :: name
real(dp) :: af
if (present(annualization_factor)) then
   af = annualization_factor
else if (present(dates)) then
   af = infer_annualisation_factor(dates)
else
   call qis_warn("in "//name//" annualization_factor for np array default is 1")
   af = 1.0_dp
end if
end function resolve_annualization_factor

function set_warmup_nans_2d(a, warmup_period) result(b)
! npo.set_nans_for_warmup_period: in each column, values before the (warmup_period+1)-th
! finite value are set to nan (the whole column if it has no more finite values)
real(dp), intent(in) :: a(:, :)
integer, intent(in) :: warmup_period
real(dp) :: b(size(a, 1), size(a, 2))
integer :: j, i, cnt
b = a
if (warmup_period <= 0) return
do j = 1, size(a, 2)
   cnt = 0
   do i = 1, size(a, 1)
      if (is_finite(a(i, j))) then
         if (cnt == warmup_period) exit
         cnt = cnt + 1
      end if
      b(i, j) = nan()
   end do
end do
end function set_warmup_nans_2d

function set_warmup_nans_1d(a, warmup_period) result(b)
real(dp), intent(in) :: a(:)
integer, intent(in) :: warmup_period
real(dp) :: b(size(a))
real(dp) :: c(size(a), 1)
c = set_warmup_nans_2d(reshape(a, [size(a), 1]), warmup_period)
b = c(:, 1)
end function set_warmup_nans_1d

function to_finite_ratio(x, y) result(r)
! npo.to_finite_ratio(x, y, fill_value=nan): x / y where y is not close to zero, else nan
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp) :: r(size(x, 1), size(x, 2))
real(dp) :: xf(size(x, 1), size(x, 2)), yf(size(x, 1), size(x, 2))
xf = finite_or_nan(x)
yf = finite_or_nan(y)
where (.not. (abs(yf) <= 1.0e-8_dp))
   r = xf/yf
elsewhere
   r = nan()
end where
end function to_finite_ratio

function rolling_quantile_lower(x, window, min_periods, q) result(r)
! pandas Series.rolling(window, min_periods).quantile(q, interpolation='lower'): the
! floor(q (nobs-1))-th order statistic of the finite values in the trailing window
real(dp), intent(in) :: x(:), q
integer, intent(in) :: window, min_periods
real(dp) :: r(size(x))
real(dp) :: buf(window)
integer :: nobs, t, k, pos, idx
real(dp) :: v
nobs = 0
do t = 1, size(x)
   if (t > window) then  ! remove the value leaving the window
      v = x(t - window)
      if (is_finite(v)) then
         do pos = 1, nobs
            if (buf(pos) == v) exit
         end do
         buf(pos:nobs - 1) = buf(pos + 1:nobs)
         nobs = nobs - 1
      end if
   end if
   v = x(t)
   if (is_finite(v)) then  ! sorted insertion
      k = nobs
      do while (k >= 1)
         if (buf(k) <= v) exit
         buf(k + 1) = buf(k)
         k = k - 1
      end do
      buf(k + 1) = v
      nobs = nobs + 1
   end if
   if (nobs >= max(min_periods, 1)) then
      idx = int(q*(nobs - 1))
      r(t) = buf(idx + 1)
   else
      r(t) = nan()
   end if
end do
end function rolling_quantile_lower

function log_returns(prices) result(r)
! np.log(prices / prices.shift(1)): first row nan
real(dp), intent(in) :: prices(:, :)
real(dp) :: r(size(prices, 1), size(prices, 2))
integer :: t
r(1, :) = nan()
do t = 2, size(prices, 1)
   r(t, :) = log(prices(t, :)/prices(t - 1, :))
end do
end function log_returns

! ============================================================ the recursion

function ewm_kernel(a, init_value, lam, is_start_from_first_nonan, is_unit_vol_scaling, &
                    nan_backfill) result(ewm)
! _ewm_recursion_kernel, column by column
real(dp), intent(in) :: a(:, :), init_value(:), lam(:)
logical, intent(in) :: is_start_from_first_nonan, is_unit_vol_scaling
integer, intent(in) :: nan_backfill
real(dp) :: ewm(size(a, 1), size(a, 2))
integer :: i, j
real(dp) :: state, cur, l, l1, qnan
logical :: started
! finiteness tested inline (abs(v) <= huge(v) is false for NaN and infinities)
qnan = nan()
do j = 1, size(a, 2)
   l = lam(j)
   l1 = 1.0_dp - l
   state = init_value(j)
   started = .not. is_start_from_first_nonan
   do i = 1, size(a, 1)
      if (.not. started) then
         if (.not. abs(a(i, j)) <= huge(cur)) then
            ewm(i, j) = qnan
            cycle
         end if
         started = .true.
      end if
      cur = l*state + l1*a(i, j)
      if (abs(cur) <= huge(cur)) then
         state = cur
         ewm(i, j) = state
      else
         select case (nan_backfill)
         case (NAN_FFILL)
         case (NAN_DEFLATED_FFILL)
            state = l*state
         case default
            state = 0.0_dp
         end select
         if (nan_backfill == NAN_NAN_FILL) then
            ewm(i, j) = qnan
         else
            ewm(i, j) = state
         end if
      end if
   end do
   if (is_unit_vol_scaling) then
      if (l >= 1.0_dp) call qis_error("ewm_lambda must be < 1 for unit-variance scaling")
      ewm(:, j) = sqrt((1.0_dp + l)/(1.0_dp - l))*ewm(:, j)
   end if
end do
end function ewm_kernel

function run_ewm(a, init_value, lam, nan_backfill, is_unit_vol_scaling) result(ewm)
! _run_ewm
real(dp), intent(in) :: a(:, :), init_value(:), lam(:)
integer, intent(in), optional :: nan_backfill
logical, intent(in), optional :: is_unit_vol_scaling
real(dp) :: ewm(size(a, 1), size(a, 2))
integer :: nb
logical :: uv
nb = NAN_FFILL
if (present(nan_backfill)) nb = nan_backfill
uv = .false.
if (present(is_unit_vol_scaling)) uv = is_unit_vol_scaling
ewm = ewm_kernel(a, bcast(init_value, size(a, 2), 'init_value'), &
   bcast(lam, size(a, 2), 'ewm_lambda'), .true., uv, nb)
end function run_ewm

function ewm_recursion_2d(a, init_value, span, ewm_lambda, is_start_from_first_nonan, &
                          is_unit_vol_scaling, nan_backfill, spans, ewm_lambdas) result(ewm)
! ewm_recursion: s_t = lambda s_{t-1} + (1 - lambda) x_t; init_value (size 1 or n) is the
! state before each column's first finite observation
real(dp), intent(in) :: a(:, :), init_value(:)
real(dp), intent(in), optional :: span, ewm_lambda, spans(:), ewm_lambdas(:)
logical, intent(in), optional :: is_start_from_first_nonan, is_unit_vol_scaling
integer, intent(in), optional :: nan_backfill
real(dp) :: ewm(size(a, 1), size(a, 2))
logical :: sf, uv
integer :: nb
sf = .true.
if (present(is_start_from_first_nonan)) sf = is_start_from_first_nonan
uv = .false.
if (present(is_unit_vol_scaling)) uv = is_unit_vol_scaling
nb = NAN_FFILL
if (present(nan_backfill)) nb = nan_backfill
ewm = ewm_kernel(a, bcast(init_value, size(a, 2), 'init_value'), &
   to_decay(size(a, 2), span, ewm_lambda, spans, ewm_lambdas), sf, uv, nb)
end function ewm_recursion_2d

function ewm_recursion_1d(a, init_value, span, ewm_lambda, is_start_from_first_nonan, &
                          is_unit_vol_scaling, nan_backfill) result(ewm)
! ewm_recursion for a single series
real(dp), intent(in) :: a(:), init_value
real(dp), intent(in), optional :: span, ewm_lambda
logical, intent(in), optional :: is_start_from_first_nonan, is_unit_vol_scaling
integer, intent(in), optional :: nan_backfill
real(dp) :: ewm(size(a))
real(dp) :: e(size(a), 1)
e = ewm_recursion_2d(reshape(a, [size(a), 1]), [init_value], span, ewm_lambda, &
   is_start_from_first_nonan, is_unit_vol_scaling, nan_backfill)
ewm = e(:, 1)
end function ewm_recursion_1d

! ============================================================ long/short filter

subroutine validate_long_short_spans(long_span, short_span)
! _validate_long_short_spans; short_span absent means a single (long) leg
real(dp), intent(in) :: long_span(:)
real(dp), intent(in), optional :: short_span(:)
if (any(long_span < 1.0_dp)) call qis_error("compute_ewm_long_short: long_span must be >= 1")
if (present(short_span)) then
   if (any(short_span < 1.0_dp)) call qis_error("compute_ewm_long_short: short_span must be >= 1")
   if (any(short_span >= long_span)) call qis_error( &
      "compute_ewm_long_short: short_span must be strictly less than long_span")
end if
end subroutine validate_long_short_spans

function compute_ewm_long_short(a, init_value, long_span, short_span) result(ls_filter)
! compute_ewm_long_short: unit-variance long/short EWM band-pass. long_span and short_span
! have size 1 or n (per column); short_span absent uses the long leg alone (short_span=None)
real(dp), intent(in) :: a(:, :), init_value(:), long_span(:)
real(dp), intent(in), optional :: short_span(:)
real(dp) :: ls_filter(size(a, 1), size(a, 2))
real(dp), dimension(size(a, 2)) :: ll, sl, covar, wl, ws, ldl, lds, init
integer :: n, j
n = size(a, 2)
init = bcast(init_value, n, 'init_value')
ll = 1.0_dp - 2.0_dp/(bcast(long_span, n, 'long_span') + 1.0_dp)
if (present(short_span)) then
   sl = 1.0_dp - 2.0_dp/(bcast(short_span, n, 'short_span') + 1.0_dp)
   covar = sqrt(1.0_dp/(1.0_dp - ll**2) + 1.0_dp/(1.0_dp - sl**2) - 2.0_dp/(1.0_dp - ll*sl))
   wl = 1.0_dp/(sqrt(1.0_dp - ll**2)*covar)
   ws = 1.0_dp/(sqrt(1.0_dp - sl**2)*covar)
   ldl = sqrt((1.0_dp + ll)/(1.0_dp - ll))
   lds = sqrt((1.0_dp + sl)/(1.0_dp - sl))
   ls_filter = ewm_kernel(a, init, ll, .true., .false., NAN_FFILL)
   do j = 1, n
      ls_filter(:, j) = wl(j)*ldl(j)*ls_filter(:, j)
   end do
   ls_filter = ls_filter - spread(ws*lds, 1, size(a, 1))*ewm_kernel(a, init, sl, .true., &
      .false., NAN_FFILL)
else
   wl = sqrt((1.0_dp + ll)/(1.0_dp - ll))
   ls_filter = spread(wl, 1, size(a, 1))*ewm_kernel(a, init, ll, .true., .false., NAN_FFILL)
end if
end function compute_ewm_long_short

function compute_ewm_long_short_filter(data, long_span, short_span, warmup_period, &
                                       long_spans, short_spans) result(ls_filter)
! compute_ewm_long_short_filter: validated long/short filter from a zero seed, with the first
! warmup_period finite values of each column masked. Defaults long_span=63, short_span=5,
! warmup_period=21. short_span <= 0 means None (long leg only); warmup_period <= 0 means None.
! Per-column spans can be given as long_spans(:) / short_spans(:)
real(dp), intent(in) :: data(:, :)
real(dp), intent(in), optional :: long_span, short_span, long_spans(:), short_spans(:)
integer, intent(in), optional :: warmup_period
real(dp) :: ls_filter(size(data, 1), size(data, 2))
real(dp), allocatable :: ls(:), ss(:)
integer :: wp
logical :: has_short
if (present(long_spans)) then
   ls = long_spans
else
   ls = [63.0_dp]
   if (present(long_span)) ls = [long_span]
end if
has_short = .true.
if (present(short_spans)) then
   ss = short_spans
else
   ss = [5.0_dp]
   if (present(short_span)) then
      ss = [short_span]
      if (short_span <= 0.0_dp) has_short = .false.
   end if
end if
wp = 21
if (present(warmup_period)) wp = warmup_period
if (has_short) then
   call validate_long_short_spans(bcast(ls, size(data, 2), 'long_span'), &
      bcast(ss, size(data, 2), 'short_span'))
   ls_filter = compute_ewm_long_short(finite_or_nan(data), [0.0_dp], ls, ss)
else
   call validate_long_short_spans(ls)
   ls_filter = compute_ewm_long_short(finite_or_nan(data), [0.0_dp], ls)
end if
if (wp > 0) ls_filter = set_warmup_nans(ls_filter, wp)
end function compute_ewm_long_short_filter

! ============================================================ covariance recursions

subroutine covar_update(last_covar, product, ewm_lambda, nan_backfill, is_updated)
! _covar_update: one step of the matrix recursion, missing-value policy entry by entry
real(dp), intent(inout) :: last_covar(:, :)
real(dp), intent(in) :: product(:, :), ewm_lambda
integer, intent(in) :: nan_backfill
logical, intent(out) :: is_updated(:, :)
real(dp) :: covar(size(last_covar, 1), size(last_covar, 2))
covar = (1.0_dp - ewm_lambda)*product + ewm_lambda*last_covar
is_updated = is_finite(covar)
select case (nan_backfill)
case (NAN_FFILL)
   where (is_updated) last_covar = covar
case (NAN_DEFLATED_FFILL)
   where (is_updated)
      last_covar = covar
   elsewhere
      last_covar = ewm_lambda*last_covar
   end where
case default
   where (is_updated)
      last_covar = covar
   elsewhere
      last_covar = 0.0_dp
   end where
end select
end subroutine covar_update

subroutine covar_update_xy(last_covar, x, y, ewm_lambda, nan_backfill, is_updated)
! covar_update with product = outer(x, y), fused into one pass without temporaries (the same
! arithmetic, element by element: (1 - lambda)*(x(i)*y(j)) + lambda*last); is_updated is
! optional, callers that do not use it skip its stores
real(dp), intent(inout) :: last_covar(:, :)
real(dp), intent(in) :: x(:), y(:), ewm_lambda
integer, intent(in) :: nan_backfill
logical, intent(out), optional :: is_updated(:, :)
real(dp) :: w, c, yj
logical :: ok
integer :: i, j
w = 1.0_dp - ewm_lambda
if (present(is_updated)) then
   select case (nan_backfill)
   case (NAN_FFILL)
      do j = 1, size(y)
         yj = y(j)
         do i = 1, size(x)
            c = w*(x(i)*yj) + ewm_lambda*last_covar(i, j)
            ok = abs(c) <= huge(c)
            is_updated(i, j) = ok
            if (ok) last_covar(i, j) = c
         end do
      end do
   case (NAN_DEFLATED_FFILL)
      do j = 1, size(y)
         yj = y(j)
         do i = 1, size(x)
            c = w*(x(i)*yj) + ewm_lambda*last_covar(i, j)
            ok = abs(c) <= huge(c)
            is_updated(i, j) = ok
            last_covar(i, j) = merge(c, ewm_lambda*last_covar(i, j), ok)
         end do
      end do
   case default
      do j = 1, size(y)
         yj = y(j)
         do i = 1, size(x)
            c = w*(x(i)*yj) + ewm_lambda*last_covar(i, j)
            ok = abs(c) <= huge(c)
            is_updated(i, j) = ok
            last_covar(i, j) = merge(c, 0.0_dp, ok)
         end do
      end do
   end select
   return
end if
select case (nan_backfill)
case (NAN_FFILL)
   do j = 1, size(y)
      yj = y(j)
      do i = 1, size(x)
         c = w*(x(i)*yj) + ewm_lambda*last_covar(i, j)
         if (abs(c) <= huge(c)) last_covar(i, j) = c
      end do
   end do
case (NAN_DEFLATED_FFILL)
   do j = 1, size(y)
      yj = y(j)
      do i = 1, size(x)
         c = w*(x(i)*yj) + ewm_lambda*last_covar(i, j)
         last_covar(i, j) = merge(c, ewm_lambda*last_covar(i, j), abs(c) <= huge(c))
      end do
   end do
case default
   do j = 1, size(y)
      yj = y(j)
      do i = 1, size(x)
         c = w*(x(i)*yj) + ewm_lambda*last_covar(i, j)
         last_covar(i, j) = merge(c, 0.0_dp, abs(c) <= huge(c))
      end do
   end do
end select
end subroutine covar_update_xy

subroutine covar_to_corr_vols(values, corr, vols, valid)
! npo._covar_to_corr_array: correlation, volatilities and validity of the variances
real(dp), intent(in) :: values(:, :)
real(dp), intent(out) :: corr(:, :), vols(:)
logical, intent(out), optional :: valid(:)
logical :: ok(size(values, 1))
real(dp) :: scale, tol
integer :: i, j, n
n = size(values, 1)
scale = 0.0_dp
do j = 1, n
   do i = 1, n
      if (is_finite(values(i, j))) scale = max(scale, abs(values(i, j)))
   end do
end do
tol = 100.0_dp*epsilon(1.0_dp)*scale
vols = nan()
ok = .false.
do i = 1, n
   if (is_finite(values(i, i))) then
      if (values(i, i) < -tol) &
         call qis_error("covariance diagonal contains materially negative values")
      if (values(i, i) > tol) then
         vols(i) = sqrt(values(i, i))
         ok(i) = .true.
      end if
   end if
end do
corr = nan()
do i = 1, n
   if (ok(i)) then
      do j = 1, n
         if (ok(j) .and. is_finite(values(i, j))) corr(i, j) = values(i, j)/(vols(i)*vols(j))
      end do
      corr(i, i) = 1.0_dp
   end if
end do
if (present(valid)) valid = ok
end subroutine covar_to_corr_vols

function corr_of(values) result(corr)
real(dp), intent(in) :: values(:, :)
real(dp) :: corr(size(values, 1), size(values, 1)), vols(size(values, 1))
call covar_to_corr_vols(values, corr, vols)
end function corr_of

pure function outer(x, y) result(m)
real(dp), intent(in) :: x(:), y(:)
real(dp) :: m(size(x), size(y))
integer :: j
do j = 1, size(y)
   m(:, j) = x*y(j)
end do
end function outer

function compute_ewm_covar_2d(a, b, span, ewm_lambda, covar0, is_corr, nan_backfill) &
   result(covar)
! compute_ewm_covar: EWM covariance matrix (n, n) at the final observation; with b the
! cross-covariance of a with b. Default nan_backfill is DEFLATED_FFILL
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: b(:, :), span, ewm_lambda, covar0(:, :)
logical, intent(in), optional :: is_corr
integer, intent(in), optional :: nan_backfill
real(dp) :: covar(size(a, 2), size(a, 2))
real(dp) :: lam, last(size(a, 2), size(a, 2))
logical :: upd(size(a, 2), size(a, 2)), corr_flag
integer :: nb, i, n
n = size(a, 2)
if (present(b)) then
   if (any(shape(a) /= shape(b))) call qis_error("a and b must have the same shape")
end if
lam = scalar_decay(span, ewm_lambda)
nb = NAN_DEFLATED_FFILL
if (present(nan_backfill)) nb = nan_backfill
corr_flag = .false.
if (present(is_corr)) corr_flag = is_corr
if (present(covar0)) then
   last = merge(covar0, 0.0_dp, is_finite(covar0))
else
   last = 0.0_dp
end if
upd = .true.
do i = 1, size(a, 1)
   if (present(b)) then
      call covar_update_xy(last, a(i, :), b(i, :), lam, nb, upd)
   else
      call covar_update_xy(last, a(i, :), a(i, :), lam, nb, upd)
   end if
end do
if (corr_flag) then
   covar = corr_of(last)
else
   covar = last
end if
if (nb == NAN_NAN_FILL) where (.not. upd) covar = nan()
end function compute_ewm_covar_2d

function compute_ewm_covar_1d(a, b, span, ewm_lambda, covar0, is_corr, nan_backfill) &
   result(covar)
! compute_ewm_covar for a single cross-section a(n): one update
real(dp), intent(in) :: a(:)
real(dp), intent(in), optional :: b(:), span, ewm_lambda, covar0(:, :)
logical, intent(in), optional :: is_corr
integer, intent(in), optional :: nan_backfill
real(dp) :: covar(size(a), size(a))
if (present(b)) then
   covar = compute_ewm_covar_2d(reshape(a, [1, size(a)]), reshape(b, [1, size(b)]), span, &
      ewm_lambda, covar0, is_corr, nan_backfill)
else
   covar = compute_ewm_covar_2d(reshape(a, [1, size(a)]), span=span, ewm_lambda=ewm_lambda, &
      covar0=covar0, is_corr=is_corr, nan_backfill=nan_backfill)
end if
end function compute_ewm_covar_1d

function compute_ewm_covar_newey_west(a, num_lags, span, ewm_lambda, covar0, is_corr, &
                                      nan_backfill) result(ewm_nw)
! compute_ewm_covar_newey_west: S_T + sum_k (1 - k/(L+1)) lambda^(k/2) (C_k + C_k')
real(dp), intent(in) :: a(:, :)
integer, intent(in), optional :: num_lags
real(dp), intent(in), optional :: span, ewm_lambda, covar0(:, :)
logical, intent(in), optional :: is_corr
integer, intent(in), optional :: nan_backfill
real(dp) :: ewm_nw(size(a, 2), size(a, 2))
real(dp) :: lam, a_m(size(a, 1), size(a, 2)), c(size(a, 2), size(a, 2)), weight
integer :: nl, m, t
nl = 2
if (present(num_lags)) nl = num_lags
lam = scalar_decay(span, ewm_lambda)
ewm_nw = compute_ewm_covar_2d(a, ewm_lambda=lam, covar0=covar0, is_corr=.false., &
   nan_backfill=nan_backfill)
t = size(a, 1)
do m = 1, nl
   a_m = nan()
   if (m < t) a_m(m + 1:t, :) = a(1:t - m, :)
   c = compute_ewm_covar_2d(a, a_m, ewm_lambda=lam, nan_backfill=nan_backfill)
   weight = (1.0_dp - real(m, dp)/(nl + 1))*lam**(0.5_dp*m)
   ewm_nw = ewm_nw + weight*(c + transpose(c))
end do
if (present(is_corr)) then
   if (is_corr) ewm_nw = corr_of(ewm_nw)
end if
end function compute_ewm_covar_newey_west

function compute_ewm_covar_tensor(a, span, ewm_lambda, covar0, is_corr, nan_backfill) &
   result(output_covar)
! compute_ewm_covar_tensor: EWM covariance matrix at every date, shape (t, n, n)
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: span, ewm_lambda, covar0(:, :)
logical, intent(in), optional :: is_corr
integer, intent(in), optional :: nan_backfill
real(dp) :: output_covar(size(a, 1), size(a, 2), size(a, 2))
! matrices are collected for blocks of nblk dates and written to output_covar(t, :, :) in
! contiguous runs along t (writing one date's matrix at a time is stride-t, cache hostile)
integer, parameter :: nblk = 32
real(dp) :: lam, last(size(a, 2), size(a, 2)), c(size(a, 2), size(a, 2))
real(dp), allocatable :: buf(:, :, :)
logical :: upd(size(a, 2), size(a, 2)), corr_flag
integer :: nb, i, i0, k, p, q, n
n = size(a, 2)
allocate (buf(nblk, n, n))
lam = scalar_decay(span, ewm_lambda)
nb = NAN_DEFLATED_FFILL
if (present(nan_backfill)) nb = nan_backfill
corr_flag = .false.
if (present(is_corr)) corr_flag = is_corr
if (present(covar0)) then
   last = merge(covar0, 0.0_dp, is_finite(covar0))
else
   last = 0.0_dp
end if
i0 = 1
k = 0
do i = 1, size(a, 1)
   if (nb == NAN_NAN_FILL) then
      call covar_update_xy(last, a(i, :), a(i, :), lam, nb, upd)
   else
      call covar_update_xy(last, a(i, :), a(i, :), lam, nb)
   end if
   if (corr_flag) then
      c = corr_of(last)
   else
      c = last
   end if
   if (nb == NAN_NAN_FILL) where (.not. upd) c = nan()
   k = k + 1
   do q = 1, n
      do p = 1, n
         buf(k, p, q) = c(p, q)
      end do
   end do
   if (k == nblk .or. i == size(a, 1)) then
      do q = 1, n
         do p = 1, n
            output_covar(i0:i0 + k - 1, p, q) = buf(1:k, p, q)
         end do
      end do
      i0 = i + 1
      k = 0
   end if
end do
end function compute_ewm_covar_tensor

function compute_ewm_corr_top_row(a, span, ewm_lambda) result(output)
! _compute_ewm_corr_top_row: first row of the zero-seeded DEFLATED_FFILL EWM correlation at
! every date, shape (t, n) (the Python (t, 1, n))
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
real(dp) :: output(size(a, 1), size(a, 2))
real(dp) :: lam, last(size(a, 2), size(a, 2)), c(size(a, 2), size(a, 2))
logical :: upd(size(a, 2), size(a, 2))
integer :: i
lam = scalar_decay(span, ewm_lambda)
last = 0.0_dp
do i = 1, size(a, 1)
   call covar_update_xy(last, a(i, :), a(i, :), lam, NAN_DEFLATED_FFILL, upd)
   c = corr_of(last)
   output(i, :) = c(1, :)
end do
end function compute_ewm_corr_top_row

function compute_ewm_corr_pairs(a, span, ewm_lambda) result(output)
! _compute_ewm_corr_pairs: lower-triangle EWM correlations at every date, pairs ordered by
! row then column (i > j), shape (t, n(n-1)/2)
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
real(dp) :: output(size(a, 1), size(a, 2)*(size(a, 2) - 1)/2)
real(dp) :: lam, last(size(a, 2), size(a, 2)), c(size(a, 2), size(a, 2))
logical :: upd(size(a, 2), size(a, 2))
integer :: i, p, q, pair
lam = scalar_decay(span, ewm_lambda)
last = 0.0_dp
do i = 1, size(a, 1)
   call covar_update_xy(last, a(i, :), a(i, :), lam, NAN_DEFLATED_FFILL, upd)
   c = corr_of(last)
   pair = 0
   do p = 1, size(a, 2)
      do q = 1, p - 1
         pair = pair + 1
         output(i, pair) = c(p, q)
      end do
   end do
end do
end function compute_ewm_corr_pairs

subroutine compute_ewm_covar_tensor_vol_norm_returns(a, output_covar, output_covar_norm, &
   ewm_vol, span, ewm_lambda, covar0, is_corr, nan_backfill)
! compute_ewm_covar_tensor_vol_norm_returns: covariance tensor estimated on returns divided by
! their X0-seeded EWM vols, rebuilt as D C D; also returns the normalised-return covariance
! (or correlation with is_corr) tensor and the EWM vols (t, n)
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: output_covar(:, :, :)
real(dp), intent(out) :: output_covar_norm(:, :, :)
real(dp), intent(out) :: ewm_vol(:, :)
real(dp), intent(in), optional :: span, ewm_lambda, covar0(:, :)
logical, intent(in), optional :: is_corr
integer, intent(in), optional :: nan_backfill
real(dp) :: lam, last(size(a, 2), size(a, 2)), c(size(a, 2), size(a, 2)), &
   cc(size(a, 2), size(a, 2)), nvols(size(a, 2)), ratio(size(a, 2))
real(dp) :: a_var(size(a, 1), size(a, 2)), a_norm(size(a, 1), size(a, 2)), init_var(size(a, 2))
logical :: upd(size(a, 2), size(a, 2)), corr_flag
integer :: nb, i, j, n
n = size(a, 2)
lam = scalar_decay(span, ewm_lambda)
nb = NAN_DEFLATED_FFILL
if (present(nan_backfill)) nb = nan_backfill
corr_flag = .false.
if (present(is_corr)) corr_flag = is_corr
if (present(covar0)) then
   last = merge(covar0, 0.0_dp, is_finite(covar0))
else
   last = 0.0_dp
end if
a_var = a**2
init_var = 0.0_dp
do j = 1, n
   do i = 1, size(a, 1)
      if (is_finite(a_var(i, j))) then
         init_var(j) = a_var(i, j)
         exit
      end if
   end do
end do
ewm_vol = sqrt(ewm_kernel(a_var, init_var, spread(lam, 1, n), .true., .false., nb))
where (ewm_vol > 0.0_dp)
   a_norm = a/ewm_vol
elsewhere
   a_norm = nan()
end where
do i = 1, size(a, 1)
   call covar_update_xy(last, a_norm(i, :), a_norm(i, :), lam, nb, upd)
   if (corr_flag) then
      c = corr_of(last)
   else
      c = last
   end if
   if (nb == NAN_NAN_FILL) where (.not. upd) c = nan()
   call covar_to_corr_vols(c, cc, nvols)
   ratio = ewm_vol(i, :)/nvols
   output_covar(i, :, :) = c*outer(ratio, ratio)
   output_covar_norm(i, :, :) = c
end do
end subroutine compute_ewm_covar_tensor_vol_norm_returns

! ============================================================ betas

function solve_betas(covar_xx, cross_xy, is_x_correlated) result(betas)
! _solve_betas: covar_xx^{-1} cross_xy with a scale-free singularity test; factors with a
! non-positive second moment get nan betas
real(dp), intent(in) :: covar_xx(:, :), cross_xy(:, :)
logical, intent(in) :: is_x_correlated
real(dp) :: betas(size(cross_xy, 1), size(cross_xy, 2))
integer, allocatable :: valid(:)
real(dp), allocatable :: scale(:), ud(:, :), w(:), v(:, :), rhs(:, :), sol(:, :)
integer :: i, k, nv
logical :: ok
betas = nan()
valid = pack([(i, i=1, size(covar_xx, 1))], [(is_finite(covar_xx(i, i)) .and. &
   covar_xx(i, i) > 0.0_dp, i=1, size(covar_xx, 1))])
nv = size(valid)
if (nv == 0) return
scale = 1.0_dp/sqrt([(covar_xx(valid(k), valid(k)), k=1, nv)])
if (is_x_correlated .and. nv > 1) then
   ud = covar_xx(valid, valid)*outer(scale, scale)
   if (.not. all(is_finite(ud))) return
   allocate (w(nv), v(nv, nv))
   call sym_eig(ud, w, v, ascending=.true.)
   if (w(1) <= BETA_SINGULAR_RCOND*w(nv)) return
   rhs = spread(scale, 2, size(cross_xy, 2))*cross_xy(valid, :)
   sol = solve(ud, rhs, ok)
   if (.not. ok) return
   betas(valid, :) = spread(scale, 2, size(cross_xy, 2))*sol
else
   betas(valid, :) = cross_xy(valid, :)*spread(scale**2, 2, size(cross_xy, 2))
end if
end function solve_betas

function compute_ewm_xy_beta_tensor_2d(x, y, span, ewm_lambda, warmup_period, &
   is_x_correlated, nan_backfill) result(betas_ts)
! compute_ewm_xy_beta_tensor: beta_t = E[x x']_t^{-1} E[x y']_t from zero-seeded recursions,
! shape (t, nx, ny); rows with 0-based index <= warmup_period (default 20) are nan
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: warmup_period, nan_backfill
logical, intent(in), optional :: is_x_correlated
real(dp) :: betas_ts(size(x, 1), size(x, 2), size(y, 2))
real(dp) :: lam, cxx(size(x, 2), size(x, 2)), cxy(size(x, 2), size(y, 2)), &
   b(size(x, 2), size(y, 2))
logical :: uxy(size(x, 2), size(y, 2)), uxx(size(x, 2), size(x, 2)), corr_x
integer :: wp, nb, t
if (size(x, 1) /= size(y, 1)) call qis_error("first time series dimension of x and y must be equal")
wp = 20
if (present(warmup_period)) wp = warmup_period
nb = NAN_FFILL
if (present(nan_backfill)) nb = nan_backfill
corr_x = .true.
if (present(is_x_correlated)) corr_x = is_x_correlated
lam = scalar_decay(span, ewm_lambda)
cxx = 0.0_dp
cxy = 0.0_dp
betas_ts = nan()
do t = 1, size(x, 1)
   call covar_update_xy(cxy, x(t, :), y(t, :), lam, nb, uxy)
   call covar_update_xy(cxx, x(t, :), x(t, :), lam, nb, uxx)
   if (t - 1 > wp) then
      b = solve_betas(cxx, cxy, corr_x)
      if (nb == NAN_NAN_FILL) where (.not. uxy) b = nan()
      betas_ts(t, :, :) = b
   end if
end do
end function compute_ewm_xy_beta_tensor_2d

function compute_ewm_xy_beta_tensor_12(x, y, span, ewm_lambda, warmup_period, &
   is_x_correlated, nan_backfill) result(betas_ts)
! compute_ewm_xy_beta_tensor for a single factor x(t): shape (t, 1, ny)
real(dp), intent(in) :: x(:), y(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: warmup_period, nan_backfill
logical, intent(in), optional :: is_x_correlated
real(dp) :: betas_ts(size(x), 1, size(y, 2))
betas_ts = compute_ewm_xy_beta_tensor_2d(reshape(x, [size(x), 1]), y, span, ewm_lambda, &
   warmup_period, .false., nan_backfill)
end function compute_ewm_xy_beta_tensor_12

function compute_one_factor_ewm_betas(x, y, span, ewm_lambda, nan_backfill, warmup_period) &
   result(betas)
! compute_one_factor_ewm_betas: EWM betas (t, ny) of every column of y on one factor x
real(dp), intent(in) :: x(:), y(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: nan_backfill, warmup_period
real(dp) :: betas(size(y, 1), size(y, 2))
real(dp) :: b(size(x), 1, size(y, 2))
b = compute_ewm_xy_beta_tensor_12(finite_or_nan(x), finite_or_nan(y), span, ewm_lambda, &
   warmup_period, nan_backfill=nan_backfill)
betas = b(:, 1, :)
end function compute_one_factor_ewm_betas

! ============================================================ column-wise wrappers

function compute_ewm_2d(data, span, ewm_lambda, init_value, init_type, is_unit_vol_scaling, &
                        nan_backfill, spans, ewm_lambdas) result(ewm)
! compute_ewm: EWM of each column; init_value (size 1 or n) overrides init_type (default X0)
real(dp), intent(in) :: data(:, :)
real(dp), intent(in), optional :: span, ewm_lambda, init_value(:), spans(:), ewm_lambdas(:)
integer, intent(in), optional :: init_type, nan_backfill
logical, intent(in), optional :: is_unit_vol_scaling
real(dp) :: ewm(size(data, 1), size(data, 2))
real(dp) :: a(size(data, 1), size(data, 2))
real(dp), allocatable :: init(:)
integer :: it
a = finite_or_nan(data)
if (present(init_value)) then
   init = init_value
else
   it = INIT_X0
   if (present(init_type)) it = init_type
   call check_mean_init_type(it, 'compute_ewm')
   init = set_init_dim1(a, it)
end if
ewm = run_ewm(a, init, to_decay(size(a, 2), span, ewm_lambda, spans, ewm_lambdas), &
   nan_backfill, is_unit_vol_scaling)
end function compute_ewm_2d

function compute_ewm_1d(data, span, ewm_lambda, init_value, init_type, is_unit_vol_scaling, &
                        nan_backfill) result(ewm)
! compute_ewm for a single series
real(dp), intent(in) :: data(:)
real(dp), intent(in), optional :: span, ewm_lambda, init_value
integer, intent(in), optional :: init_type, nan_backfill
logical, intent(in), optional :: is_unit_vol_scaling
real(dp) :: ewm(size(data))
real(dp) :: e(size(data), 1)
if (present(init_value)) then
   e = compute_ewm_2d(reshape(data, [size(data), 1]), span, ewm_lambda, [init_value], &
      init_type, is_unit_vol_scaling, nan_backfill)
else
   e = compute_ewm_2d(reshape(data, [size(data), 1]), span, ewm_lambda, &
      init_type=init_type, is_unit_vol_scaling=is_unit_vol_scaling, nan_backfill=nan_backfill)
end if
ewm = e(:, 1)
end function compute_ewm_1d

function compute_ewm_vol_2d(data, span, ewm_lambda, mean_adj_type, init_type, init_value, &
   apply_sqrt, annualize, annualization_factor, vol_floor_quantile, &
   vol_floor_quantile_roll_period, warmup_period, nan_backfill, dates, spans, ewm_lambdas) &
   result(ewm)
! compute_ewm_vol: EWM volatility (variance when apply_sqrt=.false.) of each column.
! annualize uses annualization_factor, else the factor inferred from dates, else 1.
! vol_floor_quantile absent means None; warmup_period absent or <= 0 means None
real(dp), intent(in) :: data(:, :)
real(dp), intent(in), optional :: span, ewm_lambda, init_value(:), annualization_factor, &
   vol_floor_quantile, spans(:), ewm_lambdas(:)
integer, intent(in), optional :: mean_adj_type, init_type, vol_floor_quantile_roll_period, &
   warmup_period, nan_backfill, dates(:)
logical, intent(in), optional :: apply_sqrt, annualize
real(dp) :: ewm(size(data, 1), size(data, 2))
real(dp) :: a(size(data, 1), size(data, 2)), lam(size(data, 2)), fl(size(data, 1))
real(dp), allocatable :: init(:)
integer :: mat, it, rp, j
logical :: do_ann
a = finite_or_nan(data)
lam = to_decay(size(a, 2), span, ewm_lambda, spans, ewm_lambdas)
mat = MEAN_ADJ_NONE
if (present(mean_adj_type)) mat = mean_adj_type
it = INIT_X0
if (present(init_type)) it = init_type
if (mat /= MEAN_ADJ_NONE) then
   a = compute_rolling_mean_adj_2d(a, mean_adj_type=mat, ewm_lambdas=lam, &
      init_type=mean_init_type(it), nan_backfill=nan_backfill)
end if
if (present(init_value)) then
   init = init_value
else
   init = second_moment_init(a, a, it)
end if
ewm = run_ewm(a**2, init, lam, nan_backfill)
if (present(vol_floor_quantile)) then
   rp = 5*260
   if (present(vol_floor_quantile_roll_period)) rp = vol_floor_quantile_roll_period
   do j = 1, size(ewm, 2)
      fl = rolling_quantile_lower(ewm(:, j), rp, int(0.2_dp*rp), vol_floor_quantile)
      where (ewm(:, j) < fl) ewm(:, j) = fl
   end do
end if
if (present(warmup_period)) ewm = set_warmup_nans(ewm, warmup_period)
do_ann = present(annualization_factor)
if (present(annualize)) do_ann = do_ann .or. annualize
if (do_ann) ewm = resolve_annualization_factor(annualization_factor, dates, 'compute_ewm')*ewm
if (present(apply_sqrt)) then
   if (apply_sqrt) ewm = sqrt(ewm)
else
   ewm = sqrt(ewm)
end if
end function compute_ewm_vol_2d

function compute_ewm_vol_1d(data, span, ewm_lambda, mean_adj_type, init_type, init_value, &
   apply_sqrt, annualize, annualization_factor, vol_floor_quantile, &
   vol_floor_quantile_roll_period, warmup_period, nan_backfill, dates) result(ewm)
! compute_ewm_vol for a single series
real(dp), intent(in) :: data(:)
real(dp), intent(in), optional :: span, ewm_lambda, init_value, annualization_factor, &
   vol_floor_quantile
integer, intent(in), optional :: mean_adj_type, init_type, vol_floor_quantile_roll_period, &
   warmup_period, nan_backfill, dates(:)
logical, intent(in), optional :: apply_sqrt, annualize
real(dp) :: ewm(size(data))
real(dp) :: e(size(data), 1)
if (present(init_value)) then
   e = compute_ewm_vol_2d(reshape(data, [size(data), 1]), span, ewm_lambda, mean_adj_type, &
      init_type, [init_value], apply_sqrt, annualize, annualization_factor, &
      vol_floor_quantile, vol_floor_quantile_roll_period, warmup_period, nan_backfill, dates)
else
   e = compute_ewm_vol_2d(reshape(data, [size(data), 1]), span, ewm_lambda, mean_adj_type, &
      init_type, apply_sqrt=apply_sqrt, annualize=annualize, &
      annualization_factor=annualization_factor, vol_floor_quantile=vol_floor_quantile, &
      vol_floor_quantile_roll_period=vol_floor_quantile_roll_period, &
      warmup_period=warmup_period, nan_backfill=nan_backfill, dates=dates)
end if
ewm = e(:, 1)
end function compute_ewm_vol_1d

subroutine newey_west_variance(a, init_value, lam, num_lags, nan_backfill, variance, nw_variance)
! _newey_west_variance: EWM variance and EWM Newey-West variance of every column
real(dp), intent(in) :: a(:, :), init_value(:), lam(:)
integer, intent(in) :: num_lags, nan_backfill
real(dp), intent(out) :: variance(:, :), nw_variance(:, :)
real(dp) :: cross(max(num_lags, 1)), history(max(num_lags, 1)), state, x, nw, l, partner, &
   product, weight
integer :: col, row, k
logical :: started
variance = nan()
nw_variance = nan()
do col = 1, size(a, 2)
   l = lam(col)
   state = init_value(col)
   cross = 0.0_dp
   history = nan()
   started = .false.
   do row = 1, size(a, 1)
      x = a(row, col)
      if (.not. started) then
         if (.not. is_finite(x)) cycle
         started = .true.
      end if
      if (.not. is_finite(x)) then
         if (nan_backfill == NAN_FFILL) then
            variance(row, col) = variance(row - 1, col)
            nw_variance(row, col) = nw_variance(row - 1, col)
            cycle
         else if (nan_backfill == NAN_DEFLATED_FFILL) then
            x = 0.0_dp
         else
            state = 0.0_dp
            cross = 0.0_dp
            history = nan()
            if (nan_backfill == NAN_ZERO_FILL) then
               variance(row, col) = 0.0_dp
               nw_variance(row, col) = 0.0_dp
            end if
            cycle
         end if
      end if
      state = l*state + (1.0_dp - l)*x*x
      nw = state
      do k = 1, num_lags
         partner = history(k)
         if (is_finite(partner)) then
            product = x*partner
         else
            product = 0.0_dp
         end if
         cross(k) = l*cross(k) + (1.0_dp - l)*product
         weight = (1.0_dp - real(k, dp)/(num_lags + 1.0_dp))*2.0_dp*l**(0.5_dp*k)
         nw = nw + weight*cross(k)
      end do
      do k = num_lags, 2, -1
         history(k) = history(k - 1)
      end do
      if (num_lags > 0) history(1) = x
      variance(row, col) = state
      nw_variance(row, col) = nw
   end do
end do
end subroutine newey_west_variance

subroutine compute_ewm_newey_west_vol(data, ewm_nw, nw_ratio, num_lags, span, ewm_lambda, &
   mean_adj_type, init_type, init_value, apply_sqrt, annualize, annualization_factor, &
   warmup_period, nan_backfill, dates, spans, ewm_lambdas)
! compute_ewm_newey_west_vol: EWM Newey-West volatility (or variance) and its ratio to the
! uncorrected EWM variance (nan where that variance is not positive); num_lags default 2
real(dp), intent(in) :: data(:, :)
real(dp), intent(out) :: ewm_nw(:, :), nw_ratio(:, :)
integer, intent(in), optional :: num_lags, mean_adj_type, init_type, warmup_period, &
   nan_backfill, dates(:)
real(dp), intent(in), optional :: span, ewm_lambda, init_value(:), annualization_factor, &
   spans(:), ewm_lambdas(:)
logical, intent(in), optional :: apply_sqrt, annualize
real(dp) :: a(size(data, 1), size(data, 2)), lam(size(data, 2)), ewm0(size(data, 1), size(data, 2))
real(dp), allocatable :: init(:)
integer :: mat, it, nl, nb
logical :: do_ann
a = finite_or_nan(data)
lam = to_decay(size(a, 2), span, ewm_lambda, spans, ewm_lambdas)
mat = MEAN_ADJ_NONE
if (present(mean_adj_type)) mat = mean_adj_type
it = INIT_X0
if (present(init_type)) it = init_type
nl = 2
if (present(num_lags)) nl = num_lags
nb = NAN_FFILL
if (present(nan_backfill)) nb = nan_backfill
if (mat /= MEAN_ADJ_NONE) then
   a = compute_rolling_mean_adj_2d(a, mean_adj_type=mat, ewm_lambdas=lam, &
      init_type=mean_init_type(it), nan_backfill=nb)
end if
if (present(init_value)) then
   init = bcast(init_value, size(a, 2), 'init_value')
else
   init = second_moment_init(a, a, it)
end if
call newey_west_variance(a, init, lam, nl, nb, ewm0, ewm_nw)
where (ewm0 > 0.0_dp)  ! nan compares false
   nw_ratio = ewm_nw/ewm0
elsewhere
   nw_ratio = nan()
end where
if (present(warmup_period)) then
   ewm_nw = set_warmup_nans(ewm_nw, warmup_period)
   nw_ratio = set_warmup_nans(nw_ratio, warmup_period)
end if
do_ann = present(annualization_factor)
if (present(annualize)) do_ann = do_ann .or. annualize
if (do_ann) ewm_nw = resolve_annualization_factor(annualization_factor, dates, 'compute_ewm')*ewm_nw
if (present(apply_sqrt)) then
   if (apply_sqrt) ewm_nw = sqrt(ewm_nw)
else
   ewm_nw = sqrt(ewm_nw)
end if
end subroutine compute_ewm_newey_west_vol

function compute_roll_mean_2d(data, mean_adj_type, span, ewm_lambda, init_value, &
                              nan_backfill, spans, ewm_lambdas) result(mean)
! compute_roll_mean: NONE zeros, INSAMPLE the full-sample nanmean (look-ahead), EXPANDING the
! expanding mean of the finite values, EWMA (default) the EWM mean seeded with init_value or X0
real(dp), intent(in) :: data(:, :)
integer, intent(in), optional :: mean_adj_type, nan_backfill
real(dp), intent(in), optional :: span, ewm_lambda, init_value(:), spans(:), ewm_lambdas(:)
real(dp) :: mean(size(data, 1), size(data, 2))
integer :: mat, i, j, cnt
real(dp) :: s, m
mat = MEAN_ADJ_EWMA
if (present(mean_adj_type)) mat = mean_adj_type
select case (mat)
case (MEAN_ADJ_NONE)
   mean = 0.0_dp
case (MEAN_ADJ_INSAMPLE)
   do j = 1, size(data, 2)
      cnt = count(is_finite(data(:, j)))
      if (cnt > 0) then
         m = sum(data(:, j), mask=is_finite(data(:, j)))/cnt
      else
         m = nan()
      end if
      mean(:, j) = m
   end do
case (MEAN_ADJ_EXPANDING)
   do j = 1, size(data, 2)
      cnt = 0
      s = 0.0_dp
      do i = 1, size(data, 1)
         if (is_finite(data(i, j))) then
            cnt = cnt + 1
            s = s + data(i, j)
         end if
         if (cnt > 0) then
            mean(i, j) = s/cnt
         else
            mean(i, j) = nan()
         end if
      end do
   end do
case (MEAN_ADJ_EWMA)
   mean = compute_ewm_2d(data, span, ewm_lambda, init_value, nan_backfill=nan_backfill, &
      spans=spans, ewm_lambdas=ewm_lambdas)
case default
   call qis_error("compute_roll_mean: mean_adj_type is not implemented")
end select
end function compute_roll_mean_2d

function compute_roll_mean_1d(data, mean_adj_type, span, ewm_lambda, init_value, &
                              nan_backfill) result(mean)
! compute_roll_mean for a single series
real(dp), intent(in) :: data(:)
integer, intent(in), optional :: mean_adj_type, nan_backfill
real(dp), intent(in), optional :: span, ewm_lambda, init_value
real(dp) :: mean(size(data))
real(dp) :: e(size(data), 1)
if (present(init_value)) then
   e = compute_roll_mean_2d(reshape(data, [size(data), 1]), mean_adj_type, span, ewm_lambda, &
      [init_value], nan_backfill)
else
   e = compute_roll_mean_2d(reshape(data, [size(data), 1]), mean_adj_type, span, ewm_lambda, &
      nan_backfill=nan_backfill)
end if
mean = e(:, 1)
end function compute_roll_mean_1d

function compute_rolling_mean_adj_2d(data, mean_adj_type, span, ewm_lambda, init_type, &
   init_value, nan_backfill, spans, ewm_lambdas) result(x_mean)
! compute_rolling_mean_adj: data minus its mean path under mean_adj_type (default EWMA)
real(dp), intent(in) :: data(:, :)
integer, intent(in), optional :: mean_adj_type, init_type, nan_backfill
real(dp), intent(in), optional :: span, ewm_lambda, init_value(:), spans(:), ewm_lambdas(:)
real(dp) :: x_mean(size(data, 1), size(data, 2))
integer :: mat, it
mat = MEAN_ADJ_EWMA
if (present(mean_adj_type)) mat = mean_adj_type
if (mat == MEAN_ADJ_NONE) then
   x_mean = data
   return
end if
if (.not. present(init_value) .and. mat == MEAN_ADJ_EWMA) then
   it = INIT_X0
   if (present(init_type)) it = init_type
   call check_mean_init_type(it, 'compute_rolling_mean_adj')
   x_mean = data - compute_roll_mean_2d(data, mat, span, ewm_lambda, &
      set_init_dim1(finite_or_nan(data), it), nan_backfill, spans, ewm_lambdas)
else
   x_mean = data - compute_roll_mean_2d(data, mat, span, ewm_lambda, init_value, &
      nan_backfill, spans, ewm_lambdas)
end if
end function compute_rolling_mean_adj_2d

function compute_rolling_mean_adj_1d(data, mean_adj_type, span, ewm_lambda, init_type, &
   init_value, nan_backfill) result(x_mean)
! compute_rolling_mean_adj for a single series
real(dp), intent(in) :: data(:)
integer, intent(in), optional :: mean_adj_type, init_type, nan_backfill
real(dp), intent(in), optional :: span, ewm_lambda, init_value
real(dp) :: x_mean(size(data))
real(dp) :: e(size(data), 1)
if (present(init_value)) then
   e = compute_rolling_mean_adj_2d(reshape(data, [size(data), 1]), mean_adj_type, span, &
      ewm_lambda, init_type, [init_value], nan_backfill)
else
   e = compute_rolling_mean_adj_2d(reshape(data, [size(data), 1]), mean_adj_type, span, &
      ewm_lambda, init_type, nan_backfill=nan_backfill)
end if
x_mean = e(:, 1)
end function compute_rolling_mean_adj_1d

function compute_ewm_cross_xy_2d(x_data, y_data, span, ewm_lambda, cross_xy_type, &
   mean_adj_type, init_type, var_init_type, nan_backfill, warmup_period, spans, ewm_lambdas) &
   result(cross_xy)
! compute_ewm_cross_xy: EWM cross moment (COVAR, default), beta (BETA) or correlation (CORR)
! of y on x, column by column. init_type (default ZERO) seeds M^{xy}, var_init_type (default
! X0) seeds M^{xx} and M^{yy}. warmup_period absent means None
real(dp), intent(in) :: x_data(:, :), y_data(:, :)
real(dp), intent(in), optional :: span, ewm_lambda, spans(:), ewm_lambdas(:)
integer, intent(in), optional :: cross_xy_type, mean_adj_type, init_type, var_init_type, &
   nan_backfill, warmup_period
real(dp) :: cross_xy(size(y_data, 1), size(y_data, 2))
real(dp), dimension(size(y_data, 1), size(y_data, 2)) :: x, y, xy_covar, x_var, y_var, divisor
real(dp) :: lam(size(y_data, 2))
integer :: cxt, mat, it, vit, i, j, cnt
if (any(shape(x_data) /= shape(y_data))) &
   call qis_error("x_data and y_data must have the same shape")
cxt = CROSS_XY_COVAR
if (present(cross_xy_type)) cxt = cross_xy_type
mat = MEAN_ADJ_NONE
if (present(mean_adj_type)) mat = mean_adj_type
it = INIT_ZERO
if (present(init_type)) it = init_type
vit = INIT_X0
if (present(var_init_type)) vit = var_init_type
x = x_data
y = y_data
if (mat /= MEAN_ADJ_NONE) then
   x = compute_rolling_mean_adj_2d(x, mat, span, ewm_lambda, mean_init_type(it), &
      nan_backfill=nan_backfill, spans=spans, ewm_lambdas=ewm_lambdas)
   y = compute_rolling_mean_adj_2d(y, mat, span, ewm_lambda, mean_init_type(it), &
      nan_backfill=nan_backfill, spans=spans, ewm_lambdas=ewm_lambdas)
end if
x = finite_or_nan(x)
y = finite_or_nan(y)
lam = to_decay(size(y, 2), span, ewm_lambda, spans, ewm_lambdas)
xy_covar = run_ewm(x*y, second_moment_init(x, y, it), lam, nan_backfill)
select case (cxt)
case (CROSS_XY_COVAR)
   cross_xy = xy_covar
case (CROSS_XY_BETA, CROSS_XY_CORR)
   x_var = run_ewm(x**2, second_moment_init(x, x, vit), lam, nan_backfill)
   if (cxt == CROSS_XY_BETA) then
      divisor = x_var
   else
      y_var = run_ewm(y**2, second_moment_init(y, y, vit), lam, nan_backfill)
      divisor = sqrt(x_var*y_var)
   end if
   where (divisor > 0.0_dp)
      cross_xy = xy_covar/divisor
   elsewhere
      cross_xy = nan()
   end where
case default
   call qis_error("unknown cross_xy_type")
end select
if (present(warmup_period)) then
   do j = 1, size(x, 2)
      cnt = 0
      do i = 1, size(x, 1)
         if (is_finite(x(i, j)) .and. is_finite(y(i, j))) cnt = cnt + 1
         if (.not. (cnt > warmup_period)) cross_xy(i, j) = nan()
      end do
   end do
end if
end function compute_ewm_cross_xy_2d

function compute_ewm_cross_xy_12(x_data, y_data, span, ewm_lambda, cross_xy_type, &
   mean_adj_type, init_type, var_init_type, nan_backfill, warmup_period) result(cross_xy)
! compute_ewm_cross_xy with a single factor series x paired with every column of y
real(dp), intent(in) :: x_data(:), y_data(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: cross_xy_type, mean_adj_type, init_type, var_init_type, &
   nan_backfill, warmup_period
real(dp) :: cross_xy(size(y_data, 1), size(y_data, 2))
if (size(x_data) /= size(y_data, 1)) call qis_error("x_data and y_data must have the same length")
cross_xy = compute_ewm_cross_xy_2d(spread(x_data, 2, size(y_data, 2)), y_data, span, &
   ewm_lambda, cross_xy_type, mean_adj_type, init_type, var_init_type, nan_backfill, &
   warmup_period)
end function compute_ewm_cross_xy_12

function compute_ewm_cross_xy_11(x_data, y_data, span, ewm_lambda, cross_xy_type, &
   mean_adj_type, init_type, var_init_type, nan_backfill, warmup_period) result(cross_xy)
! compute_ewm_cross_xy for two series
real(dp), intent(in) :: x_data(:), y_data(:)
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: cross_xy_type, mean_adj_type, init_type, var_init_type, &
   nan_backfill, warmup_period
real(dp) :: cross_xy(size(y_data))
real(dp) :: e(size(y_data), 1)
e = compute_ewm_cross_xy_2d(reshape(x_data, [size(x_data), 1]), &
   reshape(y_data, [size(y_data), 1]), span, ewm_lambda, cross_xy_type, mean_adj_type, &
   init_type, var_init_type, nan_backfill, warmup_period)
cross_xy = e(:, 1)
end function compute_ewm_cross_xy_11

subroutine compute_ewm_beta_alpha_forecast_2d(x_data, y_data, beta, alpha, y_prediction, &
   x_var, resid_var, ewm_r2, span, ewm_lambda, mean_adj_type, init_type, beta_init_value, &
   annualize, nan_backfill, annualization_factor, dates)
! compute_ewm_beta_alpha_forecast: one-factor EWM beta, alpha, one-step-ahead prediction,
! factor variance, residual variance and R^2; x_data has one factor column per asset.
! beta_init_value (size 1 or n) is the optional beta prior. annualize uses
! annualization_factor or the factor inferred from dates
real(dp), intent(in) :: x_data(:, :), y_data(:, :)
real(dp), intent(out), dimension(:, :) :: beta, alpha, &
   y_prediction, x_var, resid_var, ewm_r2
real(dp), intent(in), optional :: span, ewm_lambda, beta_init_value(:), annualization_factor
integer, intent(in), optional :: mean_adj_type, init_type, nan_backfill, dates(:)
logical, intent(in), optional :: annualize
real(dp), dimension(size(y_data, 1), size(y_data, 2)) :: x, y, xy, x2, xy_covar, y_fit0, &
   resid, y_var0, y_var
real(dp) :: lam(size(y_data, 2)), xy_init(size(y_data, 2)), x2_init(size(y_data, 2)), &
   binit(size(y_data, 2)), an, pv
integer :: mat, it, n, nt, j, i, first
n = size(y_data, 2)
nt = size(y_data, 1)
if (size(x_data, 2) /= n) call qis_error("x_data and y_data must have the same number of columns")
mat = MEAN_ADJ_NONE
if (present(mean_adj_type)) mat = mean_adj_type
it = INIT_X0
if (present(init_type)) it = init_type
x = x_data
y = y_data
if (mat /= MEAN_ADJ_NONE) then
   x = compute_rolling_mean_adj_2d(x, mat, span, ewm_lambda, mean_init_type(it), &
      nan_backfill=nan_backfill)
   y = compute_rolling_mean_adj_2d(y, mat, span, ewm_lambda, mean_init_type(it), &
      nan_backfill=nan_backfill)
end if
y_var0 = y  ! the (mean-adjusted) y_data, used for the R^2 denominator
x = finite_or_nan(x)
y = finite_or_nan(y)
lam = to_decay(n, span, ewm_lambda)
xy = x*y
x2 = x**2
xy_init = second_moment_init(x, y, it)
x2_init = second_moment_init(x, x, it)
if (present(beta_init_value)) then
   binit = bcast(beta_init_value, n, 'beta_init_value')
   if (.not. all(is_finite(binit))) call qis_error('beta_init_value must contain only finite values')
   do j = 1, n
      first = 0
      do i = 1, nt
         if (is_finite(x(i, j)) .and. is_finite(y(i, j)) .and. .not. (abs(x(i, j)) <= 1.0e-8_dp)) then
            first = i
            exit
         end if
      end do
      if (first == 0) cycle
      pv = x2(first, j)
      x2(1:first - 1, j) = nan()
      xy(1:first - 1, j) = nan()
      x2(first, j) = pv
      xy(first, j) = binit(j)*pv
      x2_init(j) = pv
      xy_init(j) = binit(j)*pv
   end do
end if
xy_covar = run_ewm(xy, xy_init, lam, nan_backfill)
x_var = run_ewm(x2, x2_init, lam, nan_backfill)
where (x_var > 0.0_dp)
   beta = xy_covar/x_var
elsewhere
   beta = nan()
end where
y_fit0 = beta*x
resid = y - y_fit0
alpha = run_ewm(resid, set_init_dim1(resid, mean_init_type(it)), lam, nan_backfill)
y_prediction(1, :) = nan()
if (nt > 1) y_prediction(2:, :) = beta(1:nt - 1, :)*x(2:, :) + alpha(1:nt - 1, :)
resid = y - (y_fit0 + alpha)
resid_var = run_ewm(resid**2, second_moment_init(resid, resid, it), lam, nan_backfill)
an = 1.0_dp
if (present(annualize)) then
   if (annualize) then
      an = resolve_annualization_factor(annualization_factor, dates, &
         'compute_ewm_beta_alpha_forecast')
      resid_var = an*resid_var
      x_var = an*x_var
   end if
end if
y_var0 = y_var0 - compute_ewm_2d(y_var0, span, ewm_lambda, nan_backfill=nan_backfill)
y_var = an*run_ewm(y_var0**2, [0.0_dp], lam, nan_backfill)
where (y_var > 0.0_dp)
   ewm_r2 = 1.0_dp - resid_var/y_var
elsewhere
   ewm_r2 = nan()
end where
where (ewm_r2 < 0.0_dp) ewm_r2 = 0.0_dp
where (ewm_r2 > 1.0_dp) ewm_r2 = 1.0_dp
end subroutine compute_ewm_beta_alpha_forecast_2d

subroutine compute_ewm_beta_alpha_forecast_12(x_data, y_data, beta, alpha, y_prediction, &
   x_var, resid_var, ewm_r2, span, ewm_lambda, mean_adj_type, init_type, beta_init_value, &
   annualize, nan_backfill, annualization_factor, dates)
! compute_ewm_beta_alpha_forecast with a single factor series paired with every asset
real(dp), intent(in) :: x_data(:), y_data(:, :)
real(dp), intent(out), dimension(:, :) :: beta, alpha, &
   y_prediction, x_var, resid_var, ewm_r2
real(dp), intent(in), optional :: span, ewm_lambda, beta_init_value(:), annualization_factor
integer, intent(in), optional :: mean_adj_type, init_type, nan_backfill, dates(:)
logical, intent(in), optional :: annualize
call compute_ewm_beta_alpha_forecast_2d(spread(x_data, 2, size(y_data, 2)), y_data, beta, &
   alpha, y_prediction, x_var, resid_var, ewm_r2, span, ewm_lambda, mean_adj_type, &
   init_type, beta_init_value, annualize, nan_backfill, annualization_factor, dates)
end subroutine compute_ewm_beta_alpha_forecast_12

subroutine compute_ewm_alpha_r2_given_prediction(y_data, y_prediction, ewm_alpha, ewm_r2, &
   span, ewm_lambda, nan_backfill)
! compute_ewm_alpha_r2_given_prediction: EWM alpha of the prediction error and in-sample R^2
real(dp), intent(in) :: y_data(:, :), y_prediction(:, :)
real(dp), intent(out), dimension(:, :) :: ewm_alpha, ewm_r2
real(dp), intent(in), optional :: span, ewm_lambda
integer, intent(in), optional :: nan_backfill
real(dp), dimension(size(y_data, 1), size(y_data, 2)) :: resid, resid_var, y_var
real(dp) :: lam(size(y_data, 2))
lam = to_decay(size(y_data, 2), span, ewm_lambda)
resid = y_data - y_prediction
ewm_alpha = compute_ewm_2d(resid, ewm_lambdas=lam, nan_backfill=nan_backfill)
resid_var = run_ewm((resid - ewm_alpha)**2, [0.0_dp], lam, nan_backfill)
y_var = run_ewm((y_data - compute_ewm_2d(y_data, ewm_lambdas=lam, nan_backfill=nan_backfill))**2, &
   [0.0_dp], lam, nan_backfill)
where (y_var > 0.0_dp)
   ewm_r2 = 1.0_dp - resid_var/y_var
elsewhere
   ewm_r2 = nan()
end where
where (ewm_r2 < 0.0_dp) ewm_r2 = 0.0_dp
where (ewm_r2 > 1.0_dp) ewm_r2 = 1.0_dp
end subroutine compute_ewm_alpha_r2_given_prediction

function compute_ewm_sharpe(returns, span, norm_type, initial_sharpes, annualization_factor, &
                            dates, spans) result(sharpe)
! compute_ewm_sharpe: annualised EWM Sharpe paths (span default 260, norm_type default 1);
! missing returns are zero. The annualisation factor is annualization_factor or inferred
! from dates
real(dp), intent(in) :: returns(:, :)
real(dp), intent(in), optional :: span, initial_sharpes(:), annualization_factor, spans(:)
integer, intent(in), optional :: norm_type, dates(:)
real(dp) :: sharpe(size(returns, 1), size(returns, 2))
real(dp), dimension(size(returns, 1), size(returns, 2)) :: x, ewm_mean, v, ewm_vol
real(dp) :: lam(size(returns, 2)), an, san, init_mean(size(returns, 2)), init_var(size(returns, 2))
integer :: nt
real(dp) :: sp
nt = 1
if (present(norm_type)) nt = norm_type
sp = 260.0_dp
if (present(span)) sp = span
x = merge(returns, 0.0_dp, is_finite(returns))
if (present(spans)) then
   lam = to_decay(size(x, 2), spans=spans)
else
   lam = to_decay(size(x, 2), span=sp)
end if
if (.not. present(annualization_factor) .and. .not. present(dates)) &
   call qis_error("compute_ewm_sharpe: annualization_factor or dates is required")
an = resolve_annualization_factor(annualization_factor, dates, 'compute_ewm_sharpe')
san = sqrt(an)
if (present(initial_sharpes)) then
   init_mean = 0.1_dp*bcast(initial_sharpes, size(x, 2), 'initial_sharpes')/san**2
   init_var = (0.1_dp/san)**2
else
   init_mean = 0.0_dp
   init_var = 0.0_dp
end if
select case (nt)
case (0)
   sharpe = an*run_ewm(x, init_mean, lam, NAN_ZERO_FILL)
case (1, 2)
   ewm_mean = run_ewm(x, init_mean, lam, NAN_ZERO_FILL)
   if (nt == 2) then
      v = (x - ewm_mean)**2
   else
      v = x**2
   end if
   ewm_vol = sqrt(run_ewm(v, init_var, lam, NAN_ZERO_FILL))
   where (ewm_vol > 0.0_dp)
      sharpe = san*(ewm_mean/ewm_vol)
   elsewhere
      sharpe = nan()
   end where
case default
   call qis_error("compute_ewm_sharpe: norm_type not implemented")
end select
end function compute_ewm_sharpe

subroutine compute_ewm_sharpe_from_prices(dates, prices, sharpe, out_dates, freq, span, &
                                          initial_sharpes, norm_type)
! compute_ewm_sharpe_from_prices: prices.asfreq(freq, method='ffill') (default 'QE'), log
! returns and compute_ewm_sharpe (span default 40, norm_type default 2) on the new dates
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :)
real(dp), allocatable, intent(out) :: sharpe(:, :)
integer, allocatable, intent(out) :: out_dates(:)
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: span, initial_sharpes(:)
integer, intent(in), optional :: norm_type
real(dp), allocatable :: p(:, :)
integer :: i, k, nt
real(dp) :: sp
nt = 2
if (present(norm_type)) nt = norm_type
sp = 40.0_dp
if (present(span)) sp = span
if (present(freq)) then
   out_dates = date_range(dates(1), dates(size(dates)), freq)
else
   out_dates = date_range(dates(1), dates(size(dates)), 'QE')
end if
allocate (p(size(out_dates), size(prices, 2)))
k = 0
do i = 1, size(out_dates)  ! reindex with method='ffill'
   do while (k < size(dates))
      if (dates(k + 1) > out_dates(i)) exit
      k = k + 1
   end do
   if (k == 0) then
      p(i, :) = nan()
   else
      p(i, :) = prices(k, :)
   end if
end do
sharpe = compute_ewm_sharpe(log_returns(p), span=sp, norm_type=nt, &
   initial_sharpes=initial_sharpes, dates=out_dates)
end subroutine compute_ewm_sharpe_from_prices

function compute_ewm_std1_norm(data, span, mean_adj_type, is_demean, is_nans_to_zero) &
   result(ewm_std1_norm)
! compute_ewm_std1_norm: smoothed volatility-normalised signal with unit standard deviation
! for IID input (span default 260, mean_adj_type default EWMA)
real(dp), intent(in) :: data(:, :)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: mean_adj_type
logical, intent(in), optional :: is_demean, is_nans_to_zero
real(dp) :: ewm_std1_norm(size(data, 1), size(data, 2))
real(dp), dimension(size(data, 1), size(data, 2)) :: a, x_demean, ewm_vol
real(dp) :: sp, lam(1)
integer :: mat
logical :: dm, n2z
sp = 260.0_dp
if (present(span)) sp = span
mat = MEAN_ADJ_EWMA
if (present(mean_adj_type)) mat = mean_adj_type
dm = .true.
if (present(is_demean)) dm = is_demean
n2z = .true.
if (present(is_nans_to_zero)) n2z = is_nans_to_zero
a = finite_or_nan(data)
if (dm) then
   x_demean = a - compute_roll_mean_2d(a, mat, span=sp)
else
   x_demean = a
end if
ewm_vol = sqrt(compute_ewm_2d(x_demean**2, span=sp))
ewm_std1_norm = compute_ewm_2d(to_finite_ratio(x_demean, ewm_vol), span=sp, &
   init_type=INIT_ZERO, is_unit_vol_scaling=.true.)
if (dm .and. mat == MEAN_ADJ_EWMA) then
   lam = to_decay(1, span=sp)
   ewm_std1_norm = sqrt(1.0_dp + lam(1))*ewm_std1_norm
end if
if (n2z) where (is_nan(ewm_std1_norm)) ewm_std1_norm = 0.0_dp
end function compute_ewm_std1_norm

subroutine ewm_vol_assymetric(returns, ewm_m, ewm_p, ewm_lambda, annualization_factor, &
                              ewm_lambdas)
! ewm_vol_assymetric / ewm_vol_assymetric_np: EWM downside (ewm_m) and upside (ewm_p) vols
! from squared negative / positive returns. As in the Python code both recursions start at
! the mean over all columns of the squared negative (positive) returns
real(dp), intent(in) :: returns(:, :)
real(dp), intent(out), dimension(:, :) :: ewm_m, ewm_p
real(dp), intent(in), optional :: ewm_lambda, annualization_factor, ewm_lambdas(:)
real(dp), dimension(size(returns, 1), size(returns, 2)) :: r2m, r2p
real(dp) :: lam(size(returns, 2)), af, m0, p0
integer :: t, j, cnt
if (present(ewm_lambdas)) then
   lam = bcast(ewm_lambdas, size(returns, 2), 'ewm_lambdas')
else if (present(ewm_lambda)) then
   lam = ewm_lambda
else
   lam = 0.94_dp
end if
af = 1.0_dp
if (present(annualization_factor)) af = annualization_factor
where (returns < 0.0_dp)
   r2m = returns**2
elsewhere
   r2m = nan()
end where
where (returns > 0.0_dp)
   r2p = returns**2
elsewhere
   r2p = nan()
end where
cnt = count(.not. is_nan(r2m))
m0 = nan()
if (cnt > 0) m0 = sum(r2m, mask=.not. is_nan(r2m))/cnt
cnt = count(.not. is_nan(r2p))
p0 = nan()
if (cnt > 0) p0 = sum(r2p, mask=.not. is_nan(r2p))/cnt
if (size(returns, 1) > 0) then
   ewm_m(1, :) = m0
   ewm_p(1, :) = p0
end if
do j = 1, size(returns, 2)
   do t = 2, size(returns, 1)
      if (is_nan(r2m(t, j))) then
         ewm_m(t, j) = ewm_m(t - 1, j)
      else
         ewm_m(t, j) = lam(j)*ewm_m(t - 1, j) + (1.0_dp - lam(j))*r2m(t, j)
      end if
      if (is_nan(r2p(t, j))) then
         ewm_p(t, j) = ewm_p(t - 1, j)
      else
         ewm_p(t, j) = lam(j)*ewm_p(t - 1, j) + (1.0_dp - lam(j))*r2p(t, j)
      end if
   end do
end do
ewm_m = sqrt(af*ewm_m)
ewm_p = sqrt(af*ewm_p)
end subroutine ewm_vol_assymetric

! ============================================================ trend slope

function compute_ewm_trend_slope_2d(data, span, min_periods) result(out)
! compute_ewm_trend_slope: exponentially weighted linear trend slope with an intercept per row
! (span default 12, decay (span-1)/(span+1); min_periods default 2); ages are row counts
real(dp), intent(in) :: data(:, :)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: min_periods
real(dp) :: out(size(data, 1), size(data, 2))
real(dp) :: sp, decay, mass, mean_age, mean_y, xx, xy, origin, y, factor, old_mass, &
   old_share, age, dy
integer :: mp, j, t, cnt, last, gap
sp = 12.0_dp
if (present(span)) sp = span
mp = 2
if (present(min_periods)) mp = min_periods
if (.not. is_finite(sp) .or. sp <= 1.0_dp) call qis_error("span must be a finite scalar greater than one")
if (mp < 2) call qis_error("min_periods must be an integer >= 2")
decay = (sp - 1.0_dp)/(sp + 1.0_dp)
out = nan()
do j = 1, size(data, 2)
   mass = 0.0_dp
   mean_age = 0.0_dp
   mean_y = 0.0_dp
   xx = 0.0_dp
   xy = 0.0_dp
   origin = 0.0_dp
   cnt = 0
   last = 1
   do t = 1, size(data, 1)
      y = data(t, j)
      if (.not. is_finite(y)) cycle
      cnt = cnt + 1
      if (cnt == 1) origin = y
      y = y - origin
      gap = t - last
      factor = decay**gap
      old_mass = mass*factor
      mass = old_mass + 1.0_dp
      old_share = old_mass/mass
      age = mean_age + gap
      dy = y - mean_y
      xx = factor*xx + old_share*age*age
      xy = factor*xy + old_share*age*dy
      mean_age = old_share*age
      mean_y = mean_y + dy/mass
      last = t
      if (cnt >= mp .and. xx > 0.0_dp) out(t, j) = xy/xx
   end do
end do
end function compute_ewm_trend_slope_2d

function compute_ewm_trend_slope_1d(data, span, min_periods) result(out)
! compute_ewm_trend_slope for a single series
real(dp), intent(in) :: data(:)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: min_periods
real(dp) :: out(size(data))
real(dp) :: e(size(data), 1)
e = compute_ewm_trend_slope_2d(reshape(data, [size(data), 1]), span, min_periods)
out = e(:, 1)
end function compute_ewm_trend_slope_1d

end module qis_ewm
