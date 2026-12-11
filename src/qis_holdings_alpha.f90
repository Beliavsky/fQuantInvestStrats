! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/reports/_holdings_alpha.py (compute_holdings_alpha: report-only
! holdings alpha against lagged, fully covered holdings betas) and the numeric parts of
! qis/portfolio/reports/alpha_coverage.py (HoldingsAlphaCoverage: explicit proxy / dust policy).
! Also hosts the strict sampling helpers shared with the performance-inference appendix
! (_strict_log_returns and the price sampling of _sample_returns): prices are sampled on
! completed calendar boundaries without filling, and a boundary whose native resampling bin
! holds no observation is missing instead of carrying a stale price.
!
! Panels are x(t, n) with serial dates (qis_dates); NaN marks a missing value. The weights must
! have the instrument columns of the instrument prices in the same order (PortfolioData).
module qis_holdings_alpha
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: date_range, searchsorted_right, parse_freq, freq_t
use qis_timeseries, only: tseries, reindex_ffill, ts_new
use qis_returns, only: prices_at_freq, to_returns_arr, compute_excess_returns, RT_RELATIVE, RT_LOG
use qis_ewm, only: MEAN_ADJ_EWMA, INIT_X0
use qis_factor_model, only: linear_model_t, linear_model_new, ewm_linear_model_fit
implicit none
private
public :: holdings_alpha_coverage_t, holdings_alpha_t, holdings_alpha_coverage_new, &
   validate_alpha_coverage, coverage_for_instruments, compute_holdings_alpha, &
   strict_levels_at_freq, strict_log_returns, sample_returns, observed_bin_mask, &
   reindex_exact_rows, eligible_loadings, locate_rows

type :: holdings_alpha_coverage_t
   ! HoldingsAlphaCoverage: proxy_map(j) is the column of proxy_prices used for weight column j
   ! (0 = no proxy); tolerances are in NAV units
   real(dp) :: weight_tolerance = 1.0e-6_dp
   real(dp) :: total_weight_tolerance = 1.0e-5_dp
   integer, allocatable :: proxy_map(:)
   logical :: has_proxy_prices = .false.
   type(tseries) :: proxy_prices
end type holdings_alpha_coverage_t

type :: holdings_alpha_t
   ! output of compute_holdings_alpha: alpha and diagnostics on the report return dates
   integer, allocatable :: dates(:)
   real(dp), allocatable :: alpha(:)
   real(dp), allocatable :: lagged_beta(:), strict_beta(:), strict_alpha(:), total_gross(:)
   real(dp), allocatable :: direct_gross(:), proxy_gross(:), omitted_gross(:), uncovered_gross(:)
   logical, allocatable :: complete_coverage(:), strict_complete_coverage(:), unknown_weights(:)
   integer :: estimation_start = -huge(1)       ! -huge = NaT
   logical :: coverage_enabled = .false., proxy_assisted = .false., omission_used = .false.
   integer :: n_unavailable = 0                 ! report dates without a fully covered beta
   integer :: n_proxy_dates = 0, n_omitted_dates = 0
end type holdings_alpha_t

contains

! ---------------------------------------------------------------- coverage policy

function holdings_alpha_coverage_new(n_instruments, weight_tolerance, total_weight_tolerance, &
   proxy_map, proxy_prices) result(c)
! HoldingsAlphaCoverage(...) with __post_init__ validation
integer, intent(in) :: n_instruments
real(dp), intent(in), optional :: weight_tolerance, total_weight_tolerance
integer, intent(in), optional :: proxy_map(:)
type(tseries), intent(in), optional :: proxy_prices
type(holdings_alpha_coverage_t) :: c
if (present(weight_tolerance)) c%weight_tolerance = weight_tolerance
if (present(total_weight_tolerance)) c%total_weight_tolerance = total_weight_tolerance
allocate (c%proxy_map(n_instruments))
c%proxy_map = 0
if (present(proxy_map)) then
   if (size(proxy_map) /= n_instruments) call qis_error('proxy_map must have one entry per instrument')
   c%proxy_map = proxy_map
end if
if (present(proxy_prices)) then
   c%proxy_prices = proxy_prices
   c%has_proxy_prices = .true.
end if
call validate_alpha_coverage(c, n_instruments)
end function holdings_alpha_coverage_new

subroutine validate_alpha_coverage(c, n_instruments)
! validate_alpha_coverage / HoldingsAlphaCoverage.__post_init__
type(holdings_alpha_coverage_t), intent(in) :: c
integer, intent(in), optional :: n_instruments
real(dp), allocatable :: v(:)
integer :: i
if (.not. (is_finite(c%weight_tolerance) .and. c%weight_tolerance >= 0.0_dp .and. &
   c%weight_tolerance < 1.0_dp)) call qis_error('weight_tolerance must be finite and in [0, 1) NAV units')
if (.not. (is_finite(c%total_weight_tolerance) .and. c%total_weight_tolerance >= 0.0_dp .and. &
   c%total_weight_tolerance < 1.0_dp)) &
   call qis_error('total_weight_tolerance must be finite and in [0, 1) NAV units')
if (.not. allocated(c%proxy_map)) return
if (present(n_instruments)) then
   if (size(c%proxy_map) /= n_instruments) &
      call qis_error('proxy_map instruments absent from the report')
end if
if (any(c%proxy_map /= 0)) then
   if (.not. c%has_proxy_prices) call qis_error('proxy_map requires explicit proxy_prices')
end if
if (c%has_proxy_prices) then
   if (size(c%proxy_prices%dates) == 0) call qis_error('proxy_prices must be a nonempty DataFrame')
   do i = 2, size(c%proxy_prices%dates)
      if (c%proxy_prices%dates(i) <= c%proxy_prices%dates(i - 1)) &
         call qis_error('proxy_prices need unique increasing dates and unique columns')
   end do
   if (any(c%proxy_map < 0 .or. c%proxy_map > size(c%proxy_prices%x, 2))) &
      call qis_error('all proxy_map values must name supplied proxy_prices columns')
   v = pack(c%proxy_prices%x, .not. is_nan(c%proxy_prices%x))
   if (any(.not. is_finite(v)) .or. any(v <= 0.0_dp)) &
      call qis_error('proxy_prices must be positive finite levels or NaN')
end if
end subroutine validate_alpha_coverage

function coverage_for_instruments(c, columns) result(r)
! HoldingsAlphaCoverage.for_instruments: keep the mappings of the given universe columns
! (columns(k) is the position of the k-th constituent instrument in the universe map)
type(holdings_alpha_coverage_t), intent(in) :: c
integer, intent(in) :: columns(:)
type(holdings_alpha_coverage_t) :: r
r = c
r%proxy_map = c%proxy_map(columns)
end function coverage_for_instruments

! ---------------------------------------------------------------- strict sampling helpers

function locate_rows(dates, start_date, end_date) result(rows)
! TimePeriod.locate: positions of the dates in [start_date, end_date]
integer, intent(in) :: dates(:)
integer, intent(in), optional :: start_date, end_date
integer, allocatable :: rows(:)
logical :: keep(size(dates))
integer :: i
keep = .true.
if (present(start_date)) keep = keep .and. dates >= start_date
if (present(end_date)) keep = keep .and. dates <= end_date
rows = pack([(i, i=1, size(dates))], keep)
end function locate_rows

function observed_bin_mask(dates, x, levels_dates, freq) result(mask)
! prices.resample(freq).count().reindex(levels_dates).gt(0): a level date is observed if its
! native resampling bin holds a non-missing value (bins (prev, d] for the end-anchored
! ME/QE/YE/BME/BQE/BYE/W offsets, [d, next) otherwise, as pandas)
integer, intent(in) :: dates(:), levels_dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
logical, allocatable :: mask(:, :)
type(freq_t) :: f
integer, allocatable :: nb(:)
integer :: i, j, lo, hi, k0, k1
logical :: right
allocate (mask(size(levels_dates), size(x, 2)))
mask = .false.
if (size(dates) == 0) return
f = parse_freq(freq)
select case (trim(f%base))
case ('ME', 'QE', 'YE', 'BME', 'BQE', 'BYE', 'W')
   right = .true.
case default
   right = .false.
end select
do i = 1, size(levels_dates)
   if (levels_dates(i) < dates(1) .and. right) cycle
   if (right) then
      nb = date_range(levels_dates(i) - 800, levels_dates(i) - 1, freq)
      if (size(nb) > 0) then
         lo = nb(size(nb))
      else
         lo = -1000000000
      end if
      hi = levels_dates(i)
      k0 = searchsorted_right(dates, lo) + 1
      k1 = searchsorted_right(dates, hi)
   else
      nb = date_range(levels_dates(i) + 1, levels_dates(i) + 800, freq)
      if (size(nb) > 0) then
         hi = nb(1) - 1
      else
         hi = 1000000000
      end if
      k0 = searchsorted_right(dates, levels_dates(i) - 1) + 1
      k1 = searchsorted_right(dates, hi)
   end if
   ! bins outside the resampled range [first, last] of the data do not exist
   if (levels_dates(i) > dates(size(dates)) .and. .not. right) cycle
   do j = 1, size(x, 2)
      if (k1 >= k0) mask(i, j) = any(.not. is_nan(x(k0:k1, j)))
   end do
end do
end function observed_bin_mask

subroutine strict_levels_at_freq(dates, x, freq, level_dates, levels)
! prices_at_freq(prices, freq, ffill_nans=False) masked where the native bin is unobserved
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: level_dates(:)
real(dp), allocatable, intent(out) :: levels(:, :)
type(tseries) :: p
logical, allocatable :: mask(:, :)
if (size(dates) == 0) then
   allocate (level_dates(0), levels(0, size(x, 2)))
   return
end if
p = prices_at_freq(ts_new(dates, x), freq, ffill_nans=.false.)
level_dates = p%dates
levels = p%x
mask = observed_bin_mask(dates, x, level_dates, freq)
where (.not. mask) levels = nan()
end subroutine strict_levels_at_freq

subroutine strict_log_returns(dates, x, freq, ret_dates, returns)
! _strict_log_returns: log returns of the strictly sampled levels (first row NaN)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: ret_dates(:)
real(dp), allocatable, intent(out) :: returns(:, :)
real(dp), allocatable :: levels(:, :)
call strict_levels_at_freq(dates, x, freq, ret_dates, levels)
returns = to_returns_arr(levels, return_type=RT_LOG)
end subroutine strict_log_returns

subroutine sample_returns(dates, x, freq, ret_dates, returns, start_date, end_date, rate_dates, rates)
! _sample_returns (_performance_inference.py): simple returns of the strictly sampled levels
! inside [start_date, end_date], in excess of the cash rate if given; the opening level is
! dropped after the cash accrual
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: ret_dates(:)
real(dp), allocatable, intent(out) :: returns(:, :)
integer, intent(in), optional :: start_date, end_date, rate_dates(:)
real(dp), intent(in), optional :: rates(:)
integer, allocatable :: rows(:), ld(:)
real(dp), allocatable :: levels(:, :), r(:, :)
rows = locate_rows(dates, start_date, end_date)
call strict_levels_at_freq(dates(rows), x(rows, :), freq, ld, levels)
r = to_returns_arr(levels, return_type=RT_RELATIVE)
if (present(rates) .and. size(ld) > 0) r = compute_excess_returns(ld, r, rate_dates, rates)
if (size(ld) <= 1) then
   allocate (ret_dates(0), returns(0, size(x, 2)))
   return
end if
ret_dates = ld(2:)
returns = r(2:, :)
end subroutine sample_returns

function reindex_exact_rows(dates, x, new_dates) result(y)
! DataFrame.reindex(new_dates): NaN at dates absent from the index
integer, intent(in) :: dates(:), new_dates(:)
real(dp), intent(in) :: x(:, :)
real(dp), allocatable :: y(:, :)
integer :: i, k
allocate (y(size(new_dates), size(x, 2)))
y = nan()
do i = 1, size(new_dates)
   k = searchsorted_right(dates, new_dates(i))
   if (k >= 1) then
      if (dates(k) == new_dates(i)) y(i, :) = x(k, :)
   end if
end do
end function reindex_exact_rows

function eligible_loadings(asset_returns, factor_returns, dates, span) result(loading)
! _eligible_loadings: EWM (EWMA mean, X0 seed, warm-up span) betas of each asset on the first
! factor, kept once the asset has more than span paired observations and on paired dates only
real(dp), intent(in) :: asset_returns(:, :), factor_returns(:, :)
integer, intent(in) :: dates(:), span
real(dp), allocatable :: loading(:, :)
type(linear_model_t) :: m
logical :: fx
integer :: i, j, cnt(size(asset_returns, 2))
m = linear_model_new(dates, factor_returns, asset_returns)
call ewm_linear_model_fit(m, span=real(span, dp), is_x_correlated=.true., &
   mean_adj_type=MEAN_ADJ_EWMA, init_type=INIT_X0, warmup_period=span)
loading = m%loadings(:, 1, :)
cnt = 0
do i = 1, size(asset_returns, 1)
   fx = all(is_finite(factor_returns(i, :)))
   do j = 1, size(asset_returns, 2)
      if (fx .and. is_finite(asset_returns(i, j))) then
         cnt(j) = cnt(j) + 1
         if (cnt(j) <= span) loading(i, j) = nan()
      else
         loading(i, j) = nan()
      end if
   end do
end do
end function eligible_loadings

! ---------------------------------------------------------------- holdings alpha

subroutine compute_holdings_alpha(instrument_prices, weight_dates, weights, benchmark_prices, &
   return_dates, portfolio_returns, benchmark_returns, freq_beta, factor_beta_span, res, &
   alpha_coverage)
! compute_holdings_alpha: portfolio return minus the lagged, fully covered holdings beta times
! the benchmark return on the beta grid; betas are EWM log-return betas of the instruments on the
! single benchmark (first column of benchmark_prices); unknown coverage stays NaN
type(tseries), intent(in) :: instrument_prices, benchmark_prices
integer, intent(in) :: weight_dates(:), return_dates(:), factor_beta_span
real(dp), intent(in) :: weights(:, :), portfolio_returns(:), benchmark_returns(:)
character(len=*), intent(in) :: freq_beta
type(holdings_alpha_t), intent(out) :: res
type(holdings_alpha_coverage_t), intent(in), optional :: alpha_coverage
integer, allocatable :: grid(:), ad(:), fd(:), rows(:), pgrid(:), pd_(:), pfd(:), pos(:)
real(dp), allocatable :: ar(:, :), fr(:, :), loading(:, :), aw(:, :), strict_beta(:), beta(:)
real(dp), allocatable :: gross(:, :), proxies(:, :), prr(:, :), pfr(:, :), pr(:), br(:)
real(dp), allocatable :: alpha_g(:), strict_alpha_g(:), mgross(:, :), tg(:)
logical, allocatable :: known(:), held(:, :), missing(:, :), strict_complete(:), proxy_used(:, :)
logical, allocatable :: remaining(:, :), omitted(:, :), uncovered(:, :), complete(:), tiny(:, :)
logical, allocatable :: within(:)
integer :: endd, start, nt, n, i, j, k, nr, lab
logical :: cov
real(dp) :: s
type(tseries) :: bp1
cov = present(alpha_coverage)
if (cov) call validate_alpha_coverage(alpha_coverage, size(weights, 2))
res%coverage_enabled = cov
if (size(portfolio_returns) /= size(return_dates) .or. size(benchmark_returns) /= size(return_dates)) &
   call qis_error('portfolio and benchmark return dates must match exactly')
if (factor_beta_span < 1) call qis_error('factor_beta_span must be a positive integer')
if (size(instrument_prices%x, 2) /= size(weights, 2)) &
   call qis_error('weights must have the instrument columns of instrument_prices')
if (size(instrument_prices%dates) == 0 .or. size(weights, 1) == 0 .or. &
   size(benchmark_prices%dates) == 0) &
   call qis_error('holdings alpha requires instrument prices, weights and benchmark history')
nr = size(return_dates)
res%dates = return_dates
if (nr == 0) then
   allocate (res%alpha(0), res%lagged_beta(0), res%strict_beta(0), res%strict_alpha(0), &
      res%total_gross(0), res%direct_gross(0), res%proxy_gross(0), res%omitted_gross(0), &
      res%uncovered_gross(0), res%complete_coverage(0), res%strict_complete_coverage(0), &
      res%unknown_weights(0))
   return
end if
bp1 = ts_new(benchmark_prices%dates, benchmark_prices%x(:, 1:1))
endd = return_dates(nr)
rows = locate_rows(instrument_prices%dates, end_date=endd)
call strict_log_returns(instrument_prices%dates(rows), instrument_prices%x(rows, :), freq_beta, ad, ar)
rows = locate_rows(bp1%dates, end_date=endd)
call strict_log_returns(bp1%dates(rows), bp1%x(rows, :), freq_beta, fd, fr)
start = min(instrument_prices%dates(1), bp1%dates(1))
grid = date_range(start, endd, freq_beta)
pos = [(searchsorted_right(grid, return_dates(i)), i=1, nr)]
do i = 1, nr
   if (pos(i) < 1) call qis_error('report returns must lie on the beta-estimation grid')
   if (grid(pos(i)) /= return_dates(i)) call qis_error('report returns must lie on the beta-estimation grid')
end do
ar = reindex_exact_rows(ad, ar, grid)
fr = reindex_exact_rows(fd, fr, grid)
nt = size(grid); n = size(weights, 2)
do i = 1, nt
   if (all(is_finite(fr(i, :))) .and. any(is_finite(ar(i, :)))) then
      res%estimation_start = grid(i)
      exit
   end if
end do
loading = eligible_loadings(ar, fr, grid, factor_beta_span)
aw = reindex_ffill(weight_dates, weights, grid)
allocate (known(nt), held(nt, n), missing(nt, n), strict_complete(nt), strict_beta(nt))
do i = 1, nt
   known(i) = all(is_finite(aw(i, :)))
end do
held = .not. (aw == 0.0_dp)           ! NaN weights count as held (pandas ne)
missing = held .and. .not. is_finite(loading)
do i = 1, nt
   strict_complete(i) = known(i) .and. .not. any(missing(i, :))
end do
strict_beta = held_beta(loading, aw, held)
where (.not. strict_complete) strict_beta = nan()
allocate (proxy_used(nt, n))
proxy_used = .false.
if (cov) then
   if (allocated(alpha_coverage%proxy_map)) then
      if (any(alpha_coverage%proxy_map > 0)) then
         rows = locate_rows(alpha_coverage%proxy_prices%dates, end_date=endd)
         if (size(rows) > 0) then
            pgrid = date_range(min(alpha_coverage%proxy_prices%dates(1), bp1%dates(1)), endd, freq_beta)
            call strict_log_returns(alpha_coverage%proxy_prices%dates(rows), &
               alpha_coverage%proxy_prices%x(rows, :), freq_beta, pd_, prr)
            prr = reindex_exact_rows(pd_, prr, pgrid)
            rows = locate_rows(bp1%dates, end_date=endd)
            call strict_log_returns(bp1%dates(rows), bp1%x(rows, :), freq_beta, pfd, pfr)
            pfr = reindex_exact_rows(pfd, pfr, pgrid)
            proxies = reindex_exact_rows(pgrid, eligible_loadings(prr, pfr, pgrid, factor_beta_span), grid)
            do j = 1, n
               k = alpha_coverage%proxy_map(j)
               if (k <= 0) cycle
               proxy_used(:, j) = missing(:, j) .and. is_finite(proxies(:, k))
               where (proxy_used(:, j)) loading(:, j) = proxies(:, k)
            end do
         end if
      end if
   end if
end if
remaining = missing .and. .not. proxy_used
gross = abs(aw)
allocate (omitted(nt, n))
omitted = .false.
if (cov) then
   tiny = remaining .and. (gross <= alpha_coverage%weight_tolerance)
   allocate (within(nt))
   do i = 1, nt
      s = 0.0_dp
      do j = 1, n
         if (tiny(i, j) .and. .not. is_nan(gross(i, j))) s = s + gross(i, j)
      end do
      within(i) = (s <= alpha_coverage%total_weight_tolerance) .and. known(i)
      omitted(i, :) = tiny(i, :) .and. within(i)
   end do
end if
uncovered = remaining .and. .not. omitted
allocate (complete(nt))
do i = 1, nt
   complete(i) = known(i) .and. .not. any(uncovered(i, :))
end do
beta = held_beta(loading, aw, held .and. .not. omitted)
where (.not. complete) beta = nan()
! attribution on the grid: r_p(t) - beta(t-1) r_b(t)
allocate (pr(nt), br(nt))
pr = nan(); br = nan()
pr(pos) = portfolio_returns
br(pos) = benchmark_returns
alpha_g = attrib_alpha(pr, br, beta)
strict_alpha_g = attrib_alpha(pr, br, strict_beta)
res%alpha = alpha_g(pos)
res%strict_alpha = strict_alpha_g(pos)
res%lagged_beta = lag_real(beta, nan(), pos)
res%strict_beta = lag_real(strict_beta, nan(), pos)
res%complete_coverage = lag_logical(complete, .false., pos)
res%strict_complete_coverage = lag_logical(strict_complete, .false., pos)
res%unknown_weights = lag_logical(.not. known, .true., pos)
allocate (tg(nt))
do i = 1, nt
   tg(i) = sum(gross(i, :))   ! skipna=False: NaN propagates
end do
res%total_gross = lag_real(tg, nan(), pos)
allocate (mgross(nt, 4))
do lab = 1, 4
   do i = 1, nt
      s = 0.0_dp
      do j = 1, n
         select case (lab)
         case (1)
            if (.not. (held(i, j) .and. .not. missing(i, j))) cycle
         case (2)
            if (.not. proxy_used(i, j)) cycle
         case (3)
            if (.not. omitted(i, j)) cycle
         case (4)
            if (.not. uncovered(i, j)) cycle
         end select
         if (.not. is_nan(gross(i, j))) s = s + gross(i, j)
      end do
      if (known(i)) then
         mgross(i, lab) = s
      else
         mgross(i, lab) = nan()
      end if
   end do
end do
res%direct_gross = lag_real(mgross(:, 1), nan(), pos)
res%proxy_gross = lag_real(mgross(:, 2), nan(), pos)
res%omitted_gross = lag_real(mgross(:, 3), nan(), pos)
res%uncovered_gross = lag_real(mgross(:, 4), nan(), pos)
res%n_proxy_dates = count(res%proxy_gross > 0.0_dp)
res%n_omitted_dates = count(res%omitted_gross > 0.0_dp)
res%proxy_assisted = res%n_proxy_dates > 0
res%omission_used = res%n_omitted_dates > 0
res%n_unavailable = count(.not. res%complete_coverage)

contains

   function held_beta(l, w, use) result(b)
   ! loading.where(use, 0.0).mul(w).sum(axis=1, skipna=False)
   real(dp), intent(in) :: l(:, :), w(:, :)
   logical, intent(in) :: use(:, :)
   real(dp) :: b(size(l, 1))
   integer :: ii, jj
   real(dp) :: v
   do ii = 1, size(l, 1)
      b(ii) = 0.0_dp
      do jj = 1, size(l, 2)
         if (use(ii, jj)) then
            v = l(ii, jj)
         else
            v = 0.0_dp
         end if
         b(ii) = b(ii) + v*w(ii, jj)
      end do
   end do
   end function held_beta

end subroutine compute_holdings_alpha

function attrib_alpha(pr, br, beta) result(a)
! compute_benchmarks_beta_attribution_from_returns(...).Alpha for one benchmark
real(dp), intent(in) :: pr(:), br(:), beta(:)
real(dp) :: a(size(pr))
a(1) = nan()
if (size(pr) > 1) a(2:) = pr(2:) - beta(1:size(pr) - 1)*br(2:)
end function attrib_alpha

function lag_real(x, fill, pos) result(y)
! x.shift(1, fill_value=fill) taken at the grid positions pos
real(dp), intent(in) :: x(:), fill
integer, intent(in) :: pos(:)
real(dp) :: y(size(pos))
integer :: i
do i = 1, size(pos)
   if (pos(i) > 1) then
      y(i) = x(pos(i) - 1)
   else
      y(i) = fill
   end if
end do
end function lag_real

function lag_logical(x, fill, pos) result(y)
! boolean x.shift(1, fill_value=fill) taken at the grid positions pos
logical, intent(in) :: x(:), fill
integer, intent(in) :: pos(:)
logical :: y(size(pos))
integer :: i
do i = 1, size(pos)
   if (pos(i) > 1) then
      y(i) = x(pos(i) - 1)
   else
      y(i) = fill
   end if
end do
end function lag_logical

end module qis_holdings_alpha
