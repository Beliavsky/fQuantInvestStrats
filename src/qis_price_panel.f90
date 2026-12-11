! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/unsmoothing/price_panel.py: reconstruction of native price panels
! through the AR (qis_ar_lag) and joint (qis_joint_lag) return-unsmoothing engines, per cadence.
!
! Conventions: the per-cadence mappings span / warmup_period of Python are the arrays
! span(:) / warmup_period(:) aligned with the cadence names cadences(:); an absent
! warmup_period is the empty mapping (no warmup mask). frequency(:) holds one cadence for all
! assets (size 1) or one per asset. factor_prices(:) is a price series on prices%dates.
! The long-form diagnostics DataFrame becomes the price_panel_diagnostics arrays, ticker =
! column index in prices, frequency = index into cadences(:).
module qis_price_panel
use qis_kinds, only: dp, nan, is_nan, qis_error, str
use qis_np_ops, only: shift
use qis_dates, only: date_to_ymd
use qis_timeseries, only: tseries, reindex_ffill
use qis_returns, only: to_returns, returns_to_nav, log_returns_to_nav
use qis_ar_lag, only: adjust_returns_with_ar, sorted_unique_index
use qis_joint_lag, only: adjust_returns_with_joint_unsmoothing
implicit none
private
public :: UNSMOOTHING_METHOD_AR, UNSMOOTHING_METHOD_JOINT, price_panel_diagnostics, &
   observed_in_ending_month, compute_unsmoothed_price_panel

! UnsmoothingMethod
integer, parameter :: UNSMOOTHING_METHOD_AR = 1      ! 'ar'
integer, parameter :: UNSMOOTHING_METHOD_JOINT = 2   ! 'joint'
integer, parameter :: MIN_OBSERVATIONS_AFTER_WARMUP = 1

! long-form diagnostics: one row per (asset, date) with a fitted or applied coefficient
type :: price_panel_diagnostics
   integer, allocatable :: date(:), ticker(:), frequency(:)
   integer :: method = 0
   real(dp), allocatable :: fitted_ar(:), fitted_lagged_beta(:), applied_ar(:), &
      applied_lagged_beta(:)
   logical, allocatable :: has_adjusted_return(:)
end type price_panel_diagnostics

contains

function observed_in_ending_month(native_dates, prices, dates) result(observed)
! _observed_in_ending_month: a sampled return is kept only when the calendar month ending at
! its date contains a native (non-nan) mark of the asset
integer, intent(in) :: native_dates(:), dates(:)
real(dp), intent(in) :: prices(:, :)
logical :: observed(size(dates), size(prices, 2))
integer :: j, i, k, last, y1, m1, d1, y2, m2, d2
observed = .false.
do j = 1, size(prices, 2)
   k = 0
   last = 0
   do i = 1, size(dates)
      do while (k < size(native_dates))
         if (native_dates(k + 1) > dates(i)) exit
         k = k + 1
         if (.not. is_nan(prices(k, j))) last = k
      end do
      if (last == 0) cycle
      call date_to_ymd(native_dates(last), y1, m1, d1)
      call date_to_ymd(dates(i), y2, m2, d2)
      observed(i, j) = y1 == y2 .and. m1 == m2
   end do
end do
end function observed_in_ending_month

subroutine compute_unsmoothed_price_panel(prices, frequency, method, cadences, span, &
   is_log_returns, nav, warmup_period, factor_prices, mean_adj_type, &
   apply_ewma_mean_smoother, max_ar_coeff, min_ar_coeff, max_factor_beta, min_factor_beta, &
   ar_order, ar_max_value_for_beta, ar_min_value_for_beta, ar_non_negative, &
   ar_non_negative_tol, diagnostics)
! compute_unsmoothed_price_panel: per cadence, sample native marks to returns (no forward
! fill, a return needs a mark in its ending month), unsmooth with the AR or JOINT engine,
! rebuild NAVs (log_returns_to_nav / returns_to_nav) and align them to the price grid with a
! backward as-of lookup. nav(t, n) is on prices%dates. Optional diagnostics (return_diagnostics)
! hold fitted / applied coefficients (AR: theta_sum and a zero factor beta).
type(tseries), intent(in) :: prices
character(len=*), intent(in) :: frequency(:), cadences(:)
integer, intent(in) :: method, span(:)
logical, intent(in) :: is_log_returns
real(dp), allocatable, intent(out) :: nav(:, :)
integer, intent(in), optional :: warmup_period(:), mean_adj_type, ar_order
real(dp), intent(in), optional :: factor_prices(:), max_ar_coeff, min_ar_coeff, &
   max_factor_beta, min_factor_beta, ar_max_value_for_beta, ar_min_value_for_beta, &
   ar_non_negative_tol
logical, intent(in), optional :: apply_ewma_mean_smoother, ar_non_negative
type(price_panel_diagnostics), intent(out), optional :: diagnostics
character(len=max(len(frequency), 1)), allocatable :: freqs(:)
integer, allocatable :: groups(:), cols(:)
type(tseries) :: sub, ret, fts, fret
real(dp), allocatable :: u(:, :), phi(:, :), beta(:, :), fr(:), nav_g(:, :), aphi(:, :), &
   abeta(:, :)
logical, allocatable :: obs(:, :)
integer :: n, g, i, j, c, ic, bspan, warmup, cnt, ng, t
logical :: has_warmup, do_diag

n = size(prices%x, 2)
do_diag = present(diagnostics)
if (method /= UNSMOOTHING_METHOD_AR .and. method /= UNSMOOTHING_METHOD_JOINT) &
   call qis_error('unknown unsmoothing method '//str(method))
if (method == UNSMOOTHING_METHOD_JOINT .and. .not. present(factor_prices)) &
   call qis_error('joint unsmoothing requires factor_prices')
if (size(prices%dates) > 1) then
   if (any(prices%dates(2:) <= prices%dates(:size(prices%dates) - 1))) &
      call qis_error('prices require a unique increasing date index')
end if
if (size(cadences) == 0 .or. size(span) /= size(cadences)) &
   call qis_error('span must be a per-cadence mapping')
if (any(span <= 0)) call qis_error('span must hold positive integers')
has_warmup = .false.
if (present(warmup_period)) then
   if (size(warmup_period) /= size(cadences)) &
      call qis_error('warmup_period must be a per-cadence mapping')
   if (any(warmup_period <= 0)) call qis_error('warmup_period must hold positive integers')
   has_warmup = .true.
end if
if (size(frequency) == 1) then
   allocate (freqs(n))
   freqs = frequency(1)
else if (size(frequency) == n) then
   freqs = frequency
else
   call qis_error('frequency must cover every asset')
end if
do i = 1, n
   if (.not. any(cadences == freqs(i))) &
      call qis_error('span has no horizon for '//trim(freqs(i)))
end do

nav = prices%x
if (do_diag) then
   diagnostics%method = method
   allocate (diagnostics%date(0), diagnostics%ticker(0), diagnostics%frequency(0), &
      diagnostics%fitted_ar(0), diagnostics%fitted_lagged_beta(0), diagnostics%applied_ar(0), &
      diagnostics%applied_lagged_beta(0), diagnostics%has_adjusted_return(0))
end if
groups = sorted_unique_index(freqs)
ng = size(groups)
do g = 1, ng
   cols = pack([(i, i=1, n)], freqs == freqs(groups(g)))
   ic = findloc(cadences, freqs(groups(g)), dim=1)
   bspan = span(ic)
   warmup = -1
   if (has_warmup) warmup = warmup_period(ic)
   sub%dates = prices%dates; sub%x = prices%x(:, cols); sub%names = prices%names(cols)
   ret = to_returns(sub, freq=trim(freqs(groups(g))), is_log_returns=is_log_returns, &
      ffill_nans=.false., drop_first=.false.)
   obs = observed_in_ending_month(prices%dates, sub%x, ret%dates)
   where (.not. obs) ret%x = nan()
   if (warmup >= 0) then
      do j = 1, size(cols)
         cnt = count(.not. is_nan(ret%x(:, j)))
         if (cnt < warmup + MIN_OBSERVATIONS_AFTER_WARMUP) call qis_error( &
            'unsmoothing at cadence '//trim(freqs(groups(g)))//' with warmup '//str(warmup)// &
            ' requires at least '//str(warmup + 1)//' observed returns: column '// &
            str(cols(j))//' has '//str(cnt))
      end do
   end if
   allocate (u(size(ret%x, 1), size(cols)), phi(size(ret%x, 1), size(cols)), &
      beta(size(ret%x, 1), size(cols)))
   if (method == UNSMOOTHING_METHOD_AR) then
      call adjust_returns_with_ar(ret%x, u, ar_order=ar_order, span=bspan, &
         mean_adj_type=mean_adj_type, warmup_period=warmup, &
         max_value_for_beta=ar_max_value_for_beta, min_value_for_beta=ar_min_value_for_beta, &
         apply_ewma_mean_smoother=apply_ewma_mean_smoother, non_negative=ar_non_negative, &
         non_negative_tol=ar_non_negative_tol, betas=phi)
      beta = phi*0.0_dp
   else
      fts%dates = prices%dates
      fts%x = reshape(factor_prices, [size(factor_prices), 1])
      allocate (fts%names(1))
      fts%names(1) = 'factor'
      fret = to_returns(fts, freq=trim(freqs(groups(g))), is_log_returns=is_log_returns, &
         drop_first=.false.)
      ! reindex the factor returns to the asset return dates
      allocate (fr(size(ret%dates)))
      fr = nan()
      do t = 1, size(ret%dates)
         i = findloc(fret%dates, ret%dates(t), dim=1)
         if (i > 0) fr(t) = fret%x(i, 1)
      end do
      call adjust_returns_with_joint_unsmoothing(ret%x, fr, u, span=bspan, &
         mean_adj_type=mean_adj_type, warmup_period=warmup, max_ar_coeff=max_ar_coeff, &
         min_ar_coeff=min_ar_coeff, max_factor_beta=max_factor_beta, &
         min_factor_beta=min_factor_beta, apply_ewma_mean_smoother=apply_ewma_mean_smoother, &
         phi1=phi, beta1=beta)
      deallocate (fr, fts%names)
   end if
   if (do_diag) then
      aphi = shift(phi, 1)
      abeta = shift(beta, 1)
      do c = 1, size(cols)
         do t = 1, size(ret%dates)
            if (is_nan(phi(t, c)) .and. is_nan(aphi(t, c))) cycle
            diagnostics%date = [diagnostics%date, ret%dates(t)]
            diagnostics%ticker = [diagnostics%ticker, cols(c)]
            diagnostics%frequency = [diagnostics%frequency, ic]
            diagnostics%fitted_ar = [diagnostics%fitted_ar, phi(t, c)]
            diagnostics%fitted_lagged_beta = [diagnostics%fitted_lagged_beta, beta(t, c)]
            diagnostics%applied_ar = [diagnostics%applied_ar, aphi(t, c)]
            diagnostics%applied_lagged_beta = [diagnostics%applied_lagged_beta, abeta(t, c)]
            diagnostics%has_adjusted_return = [diagnostics%has_adjusted_return, &
               .not. is_nan(u(t, c))]
         end do
      end do
   end if
   if (is_log_returns) then
      nav_g = log_returns_to_nav(u)
   else
      nav_g = returns_to_nav(u)
   end if
   nav(:, cols) = reindex_ffill(ret%dates, nav_g, prices%dates)
   deallocate (u, phi, beta)
end do
end subroutine compute_unsmoothed_price_panel

end module qis_price_panel
