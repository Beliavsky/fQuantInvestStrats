! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/datasets/synthetic.py: the seeded synthetic multi-asset price panel with
! realistic data defects (gaps, late start, fat tails, stale prices, delisting, appraisal
! smoothing, monthly reporting) and the daily-rebalanced 60/40 benchmark.
!
! Log returns follow a one-market-factor / one-group-factor structure
!    z_i = beta_i f_mkt + gamma_i f_group(i) + sqrt(1 - beta_i^2 - gamma_i^2) eps_i
!    r_i = (mu_i - sigma_i^2/2) dt + sigma_i sqrt(dt) z_i,  P_i = 100 exp(cumsum r_i)
!
! Randomness: numpy's PCG64 Generator cannot be reproduced in Fortran. The draws (market
! factor, group factors, normal and raw Student-t idiosyncratic innovations, and the uniforms
! of the GAPS / STALE quirks) can be passed in, in which case the panel is a deterministic
! function of them and equals the Python panel built from the same draws; otherwise they are
! drawn from the seedable generator of qis_stats (so the same seed reproduces the same panel
! within this library, but not the Python numbers).
module qis_synthetic
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_dates, only: parse_date, bdate_range, date_to_ymd
use qis_np_ops, only: ffill
use qis_stats, only: rng_seed, rng_uniform, rng_normal
use qis_timeseries, only: tseries, ts_new
implicit none
private
public :: TRADING_DAYS_PER_YEAR, INITIAL_PRICE, DQ_CLEAN, DQ_GAPS, DQ_LATE_START, &
   DQ_FAT_TAILS, DQ_STALE, DQ_DELISTED, DQ_SMOOTHED, DQ_MONTHLY_REPORTED, &
   synthetic_instrument_t, synthetic_instrument, synthetic_universe, GROUP_ORDER, &
   BENCHMARK_TICKER, GAP_PROBABILITY, LATE_START_FRACTION, DELISTED_FRACTION, &
   STALE_RUN_PROBABILITY, FAT_TAIL_DF, SMOOTHING_AR1, generate_synthetic_prices, &
   generate_synthetic_universe, apply_ar1_smoothing, apply_reporting_quirks, &
   compute_benchmark_prices, num_quirk_draws, unique_groups

real(dp), parameter :: TRADING_DAYS_PER_YEAR = 260.0_dp
real(dp), parameter :: INITIAL_PRICE = 100.0_dp
! DataQuirk members, in declaration order
integer, parameter :: DQ_CLEAN = 1, DQ_GAPS = 2, DQ_LATE_START = 3, DQ_FAT_TAILS = 4, &
   DQ_STALE = 5, DQ_DELISTED = 6, DQ_SMOOTHED = 7, DQ_MONTHLY_REPORTED = 8
! quirk parameters (frozen)
real(dp), parameter :: GAP_PROBABILITY = 0.015_dp, LATE_START_FRACTION = 0.25_dp, &
   DELISTED_FRACTION = 0.90_dp, STALE_RUN_PROBABILITY = 0.12_dp, FAT_TAIL_DF = 4.0_dp, &
   SMOOTHING_AR1 = 0.35_dp
character(len=16), parameter :: GROUP_ORDER(4) = [character(len=16) :: 'Equities', 'Bonds', &
   'Commodities', 'Alternatives']
character(len=16), parameter :: BENCHMARK_TICKER = 'SBM_6040'

type :: synthetic_instrument_t
   ! SyntheticInstrument
   character(len=16) :: ticker = ''
   character(len=16) :: group = ''
   real(dp) :: vol = 0.0_dp         ! annualised volatility of the clean path
   real(dp) :: drift = 0.0_dp       ! annualised expected log return of the clean path
   real(dp) :: beta_market = 0.0_dp ! loading on the market factor
   real(dp) :: beta_group = 0.0_dp  ! loading on the group factor
   integer :: quirk = DQ_CLEAN
end type synthetic_instrument_t

contains

function synthetic_instrument(ticker, group, vol, drift, beta_market, beta_group, quirk) &
   result(s)
! SyntheticInstrument(...) with its __post_init__ validation
character(len=*), intent(in) :: ticker, group
real(dp), intent(in) :: vol, drift, beta_market, beta_group
integer, intent(in), optional :: quirk
type(synthetic_instrument_t) :: s
if (.not. (beta_market**2 + beta_group**2 < 1.0_dp)) &
   call qis_error('systematic variance must be below 1.0 for '//ticker)
if (.not. (vol > 0.0_dp)) call qis_error('vol must be positive for '//ticker)
s%ticker = ticker; s%group = group; s%vol = vol; s%drift = drift
s%beta_market = beta_market; s%beta_group = beta_group
if (present(quirk)) s%quirk = quirk
end function synthetic_instrument

function synthetic_universe() result(u)
! SYNTHETIC_UNIVERSE (frozen)
type(synthetic_instrument_t) :: u(10)
u(1) = synthetic_instrument('SEQ_US', 'Equities', 0.17_dp, 0.080_dp, 0.90_dp, 0.20_dp, DQ_CLEAN)
u(2) = synthetic_instrument('SEQ_EU', 'Equities', 0.19_dp, 0.055_dp, 0.78_dp, 0.42_dp, DQ_GAPS)
u(3) = synthetic_instrument('SEQ_EM', 'Equities', 0.22_dp, 0.050_dp, 0.70_dp, 0.45_dp, &
   DQ_LATE_START)
u(4) = synthetic_instrument('SBD_TSY', 'Bonds', 0.06_dp, 0.030_dp, -0.25_dp, 0.80_dp, DQ_CLEAN)
u(5) = synthetic_instrument('SBD_IG', 'Bonds', 0.07_dp, 0.035_dp, 0.15_dp, 0.82_dp, DQ_CLEAN)
u(6) = synthetic_instrument('SBD_HY', 'Bonds', 0.10_dp, 0.050_dp, 0.55_dp, 0.55_dp, &
   DQ_FAT_TAILS)
u(7) = synthetic_instrument('SCM_GLD', 'Commodities', 0.15_dp, 0.040_dp, 0.10_dp, 0.55_dp, &
   DQ_STALE)
u(8) = synthetic_instrument('SCM_BCOM', 'Commodities', 0.14_dp, 0.015_dp, 0.35_dp, 0.60_dp, &
   DQ_DELISTED)
u(9) = synthetic_instrument('SAL_HF', 'Alternatives', 0.08_dp, 0.050_dp, 0.60_dp, 0.35_dp, &
   DQ_SMOOTHED)
u(10) = synthetic_instrument('SAL_PE', 'Alternatives', 0.11_dp, 0.090_dp, 0.65_dp, 0.40_dp, &
   DQ_MONTHLY_REPORTED)
end function synthetic_universe

subroutine unique_groups(instruments, groups, group_index)
! list(dict.fromkeys(groups)) and the position of each instrument's group in it
type(synthetic_instrument_t), intent(in) :: instruments(:)
character(len=16), allocatable, intent(out) :: groups(:)
integer, intent(out) :: group_index(:)
character(len=16) :: buf(size(instruments))
integer :: i, k, ng
ng = 0
do i = 1, size(instruments)
   k = findloc(buf(1:ng), instruments(i)%group, dim=1)
   if (k == 0) then
      ng = ng + 1
      buf(ng) = instruments(i)%group
      k = ng
   end if
   group_index(i) = k
end do
groups = buf(1:ng)
end subroutine unique_groups

pure integer function num_quirk_draws(instruments, apply_quirks) result(m)
! number of uniform vectors _apply_reporting_quirks draws (one per GAPS / STALE instrument)
type(synthetic_instrument_t), intent(in) :: instruments(:)
logical, intent(in) :: apply_quirks
integer :: i
m = 0
if (.not. apply_quirks) return
do i = 1, size(instruments)
   if (instruments(i)%quirk == DQ_GAPS .or. instruments(i)%quirk == DQ_STALE) m = m + 1
end do
end function num_quirk_draws

real(dp) function standard_t_draw(df) result(t)
! Student-t deviate z / sqrt(chi2_df / df) with chi2_df a sum of df squared normals
! (df integer; FAT_TAIL_DF = 4)
real(dp), intent(in) :: df
real(dp) :: chi2
integer :: k
chi2 = 0.0_dp
do k = 1, nint(df)
   chi2 = chi2 + rng_normal()**2
end do
t = rng_normal()/sqrt(chi2/df)
end function standard_t_draw

pure function apply_ar1_smoothing(log_returns, ar1) result(y)
! _apply_ar1_smoothing: lfilter([1 - phi], [1, -phi]), y_t = (1 - phi) r_t + phi y_{t-1}
real(dp), intent(in) :: log_returns(:), ar1
real(dp) :: y(size(log_returns))
integer :: t
if (size(y) == 0) return
y(1) = (1.0_dp - ar1)*log_returns(1)
do t = 2, size(y)
   y(t) = (1.0_dp - ar1)*log_returns(t) + ar1*y(t - 1)
end do
end function apply_ar1_smoothing

function generate_synthetic_prices(instruments, start, end, seed, apply_quirks, &
   market_factor, group_factors, normal_idiosyncratic, t_idiosyncratic, quirk_uniforms) &
   result(price_df)
! generate_synthetic_prices: business-day panel from start to end (inclusive). The optional
! draws are, in the Python draw order: market_factor(t), group_factors(t, n_groups),
! normal_idiosyncratic(t, n), t_idiosyncratic(t, n) (raw standard_t(4), standardised here) and
! quirk_uniforms(t, num_quirk_draws) for the GAPS / STALE instruments in instrument order.
! Pass all path draws or none; without them the qis_stats generator seeded by seed is used.
type(synthetic_instrument_t), intent(in), optional :: instruments(:)
character(len=*), intent(in), optional :: start, end
integer, intent(in), optional :: seed
logical, intent(in), optional :: apply_quirks
real(dp), intent(in), optional :: market_factor(:), group_factors(:, :), &
   normal_idiosyncratic(:, :), t_idiosyncratic(:, :), quirk_uniforms(:, :)
type(tseries) :: price_df
type(synthetic_instrument_t), allocatable :: inst(:)
character(len=16), allocatable :: groups(:), names(:)
integer, allocatable :: dates(:), gidx(:)
real(dp), allocatable :: mf(:), gf(:, :), ni(:, :), ti(:, :), qu(:, :), z(:), lr(:), x(:, :)
integer :: nd, ni_, i, t, sd, nq
real(dp) :: dt, idio_var, s
logical :: quirks, fat
if (present(instruments)) then
   inst = instruments
else
   inst = synthetic_universe()
end if
if (size(inst) == 0) call qis_error('instruments must not be empty')
if (present(start) .and. present(end)) then
   dates = bdate_range(parse_date(start), parse_date(end))
else if (present(start)) then
   dates = bdate_range(parse_date(start), parse_date('2025-12-31'))
else if (present(end)) then
   dates = bdate_range(parse_date('2005-01-03'), parse_date(end))
else
   dates = bdate_range(parse_date('2005-01-03'), parse_date('2025-12-31'))
end if
nd = size(dates)
if (nd == 0) call qis_error('no business day in the requested range')
sd = 20260725
if (present(seed)) sd = seed
quirks = .true.
if (present(apply_quirks)) quirks = apply_quirks
ni_ = size(inst)
allocate (gidx(ni_))
call unique_groups(inst, groups, gidx)
nq = num_quirk_draws(inst, quirks)

if (present(market_factor)) then
   mf = market_factor; gf = group_factors; ni = normal_idiosyncratic; ti = t_idiosyncratic
   if (size(mf) /= nd .or. size(gf, 2) /= size(groups) .or. size(ni, 2) /= ni_) &
      call qis_error('generate_synthetic_prices: draws do not match dates / instruments')
else
   ! same order as the Python draws
   call rng_seed(sd)
   allocate (mf(nd), gf(nd, size(groups)), ni(nd, ni_), ti(nd, ni_))
   do t = 1, nd
      mf(t) = rng_normal()
   end do
   do t = 1, nd
      do i = 1, size(groups)
         gf(t, i) = rng_normal()
      end do
   end do
   do t = 1, nd
      do i = 1, ni_
         ni(t, i) = rng_normal()
      end do
   end do
   do t = 1, nd
      do i = 1, ni_
         ti(t, i) = standard_t_draw(FAT_TAIL_DF)
      end do
   end do
end if
ti = ti/sqrt(FAT_TAIL_DF/(FAT_TAIL_DF - 2.0_dp))

dt = 1.0_dp/TRADING_DAYS_PER_YEAR
allocate (x(nd, ni_), z(nd), lr(nd), names(ni_))
do i = 1, ni_
   names(i) = inst(i)%ticker
   idio_var = 1.0_dp - inst(i)%beta_market**2 - inst(i)%beta_group**2
   fat = quirks .and. inst(i)%quirk == DQ_FAT_TAILS
   if (fat) then
      z = inst(i)%beta_market*mf + inst(i)%beta_group*gf(:, gidx(i)) + sqrt(idio_var)*ti(:, i)
   else
      z = inst(i)%beta_market*mf + inst(i)%beta_group*gf(:, gidx(i)) + sqrt(idio_var)*ni(:, i)
   end if
   lr = (inst(i)%drift - 0.5_dp*inst(i)%vol**2)*dt + inst(i)%vol*sqrt(dt)*z
   if (quirks .and. (inst(i)%quirk == DQ_SMOOTHED .or. inst(i)%quirk == DQ_MONTHLY_REPORTED)) &
      lr = apply_ar1_smoothing(lr, SMOOTHING_AR1)
   s = 0.0_dp
   do t = 1, nd
      s = s + lr(t)
      x(t, i) = INITIAL_PRICE*exp(s)
   end do
end do

if (quirks) then
   if (present(quirk_uniforms)) then
      qu = quirk_uniforms
      if (size(qu, 2) < nq .or. size(qu, 1) /= nd) &
         call qis_error('generate_synthetic_prices: quirk_uniforms do not match')
   else
      allocate (qu(nd, nq))
      do i = 1, nq
         do t = 1, nd
            qu(t, i) = rng_uniform()
         end do
      end do
   end if
   x = apply_reporting_quirks(dates, x, inst, qu)
end if
price_df = ts_new(dates, x, names)
end function generate_synthetic_prices

function apply_reporting_quirks(dates, prices, instruments, quirk_uniforms) result(p)
! _apply_reporting_quirks: GAPS (uniform < GAP_PROBABILITY -> NaN), LATE_START (leading
! int(0.25 n) rows NaN), DELISTED (rows from int(0.9 n) NaN), STALE (uniform <
! STALE_RUN_PROBABILITY repeats the previous price, first row exempt), MONTHLY_REPORTED (NaN
! except at month ends). quirk_uniforms(:, m) is the m-th rng.random(num_dates) draw.
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :)
type(synthetic_instrument_t), intent(in) :: instruments(:)
real(dp), intent(in) :: quirk_uniforms(:, :)
real(dp) :: p(size(prices, 1), size(prices, 2))
logical :: is_month_end(size(dates)), is_repeated(size(dates))
integer :: nd, i, t, m, y1, m1, d1, y2, m2, d2, k
p = prices
nd = size(dates)
do t = 1, nd - 1
   call date_to_ymd(dates(t), y1, m1, d1)
   call date_to_ymd(dates(t + 1), y2, m2, d2)
   is_month_end(t) = (y1 /= y2) .or. (m1 /= m2)
end do
if (nd > 0) is_month_end(nd) = .true.
m = 0
do i = 1, size(instruments)
   select case (instruments(i)%quirk)
   case (DQ_GAPS)
      m = m + 1
      where (quirk_uniforms(:, m) < GAP_PROBABILITY) p(:, i) = nan()
   case (DQ_LATE_START)
      k = int(LATE_START_FRACTION*nd)
      p(1:k, i) = nan()
   case (DQ_DELISTED)
      k = int(DELISTED_FRACTION*nd)
      p(k + 1:, i) = nan()
   case (DQ_STALE)
      m = m + 1
      is_repeated = quirk_uniforms(:, m) < STALE_RUN_PROBABILITY
      is_repeated(1) = .false.
      where (is_repeated) p(:, i) = nan()
      p(:, i) = ffill(p(:, i))
   case (DQ_MONTHLY_REPORTED)
      where (.not. is_month_end) p(:, i) = nan()
   end select
end do
end function apply_reporting_quirks

function compute_benchmark_prices(prices, columns, weights) result(nav)
! _compute_benchmark_prices: daily-rebalanced fixed-weight benchmark of prices(:, columns),
! returns = weighted sum of simple returns (first row 0), nav = 100 cumprod(1 + r)
real(dp), intent(in) :: prices(:, :), weights(:)
integer, intent(in) :: columns(:)
real(dp) :: nav(size(prices, 1))
real(dp) :: r, acc
integer :: t, k
if (abs(sum(weights) - 1.0_dp) > 1.0e-8_dp) &
   call qis_error('benchmark weights must sum to one')
if (any(is_nan(prices(:, columns)))) call qis_error('benchmark components must be free of nans')
acc = 1.0_dp
do t = 1, size(prices, 1)
   r = 0.0_dp
   if (t > 1) then
      do k = 1, size(columns)
         r = r + (prices(t, columns(k))/prices(t - 1, columns(k)) - 1.0_dp)*weights(k)
      end do
   end if
   acc = acc*(1.0_dp + r)
   nav(t) = INITIAL_PRICE*acc
end do
end function compute_benchmark_prices

subroutine generate_synthetic_universe(prices, benchmark_prices, group_data, start, end, seed, &
   apply_quirks, market_factor, group_factors, normal_idiosyncratic, t_idiosyncratic, &
   quirk_uniforms)
! generate_synthetic_universe: the panel of SYNTHETIC_UNIVERSE, the 60/40 benchmark
! (SEQ_US 0.6, SBD_TSY 0.4) and the group label of every ticker (group_order = GROUP_ORDER)
type(tseries), intent(out) :: prices, benchmark_prices
character(len=16), allocatable, intent(out) :: group_data(:)
character(len=*), intent(in), optional :: start, end
integer, intent(in), optional :: seed
logical, intent(in), optional :: apply_quirks
real(dp), intent(in), optional :: market_factor(:), group_factors(:, :), &
   normal_idiosyncratic(:, :), t_idiosyncratic(:, :), quirk_uniforms(:, :)
type(synthetic_instrument_t) :: u(10)
real(dp), allocatable :: nav(:)
integer :: i
u = synthetic_universe()
prices = generate_synthetic_prices(u, start, end, seed, apply_quirks, market_factor, &
   group_factors, normal_idiosyncratic, t_idiosyncratic, quirk_uniforms)
nav = compute_benchmark_prices(prices%x, [1, 4], [0.6_dp, 0.4_dp])
benchmark_prices = ts_new(prices%dates, reshape(nav, [size(nav), 1]), [BENCHMARK_TICKER])
allocate (group_data(size(u)))
do i = 1, size(u)
   group_data(i) = u(i)%group
end do
end subroutine generate_synthetic_universe

end module qis_synthetic
