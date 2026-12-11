! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/fx/fx_rates_data.py (FxRatesData, load_fx_rates_data) and
! qis/fx/cash_index.py (compute_monthly_cash_index).
!
! FxRatesData holds two panels on one date index: fx_spots, quoted as USD per one unit of each
! currency (the USD column is identically one), and domestic_rates, the annualised short rate
! per currency. Dictionaries keyed by currency are represented by a currency-code array plus a
! matrix whose columns follow that array. Cash accrues ACT/365F on opening quotes.
! The module also holds small generic helpers (accurate log1p/expm1, as-of / exact reindexing,
! calendar offset arithmetic) shared by the other qis_fx_* modules.
module qis_fx_rates_data
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: date_range, roll_forward, parse_freq, freq_t, searchsorted_right, &
   month_end, date_to_ymd
use qis_np_ops, only: ffill
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_returns, only: multiply_df_by_dt, returns_to_nav
implicit none
private
public :: ccy_len, fx_rates_data_t, fx_rates_data_new, fx_rates_data_load, load_fx_rates_data, &
   get_local_to_reference_fx_rate, get_local_rate, get_forward_rate_for_local_ccy, &
   build_local_cash_nav, get_period_cash_returns, fetch_local_rates, &
   compute_monthly_cash_index, spot_column, rate_column, &
   fx_log1p, fx_expm1, ccy_index, argsort_int, union_dates, reindex_exact, reindex_asof, &
   offset_add, offset_rollforward, unique_ccys

integer, parameter :: ccy_len = 16

type :: fx_rates_data_t
   ! FxRatesData: spots and rates aligned on the (sorted) spot dates
   integer, allocatable :: dates(:)
   character(len=ccy_len), allocatable :: spot_ccys(:), rate_ccys(:)
   real(dp), allocatable :: fx_spots(:, :)        ! USD per 1 unit of each spot currency
   real(dp), allocatable :: domestic_rates(:, :)  ! annual decimal rates, as of each spot date
end type fx_rates_data_t

contains

! ------------------------------------------------------------ generic helpers

elemental real(dp) function fx_log1p(x) result(y)
! numpy.log1p, accurate for small x
real(dp), intent(in) :: x
real(dp) :: u
if (is_nan(x)) then
   y = x
   return
end if
u = 1.0_dp + x
if (u == 1.0_dp) then
   y = x
else if (u <= 0.0_dp) then
   y = log(u)
else
   y = log(u)*(x/(u - 1.0_dp))
end if
end function fx_log1p

elemental real(dp) function fx_expm1(x) result(y)
! numpy.expm1, accurate for small x
real(dp), intent(in) :: x
real(dp) :: u
if (is_nan(x)) then
   y = x
   return
end if
if (abs(x) > 0.5_dp) then
   y = exp(x) - 1.0_dp
   return
end if
u = exp(x)
if (u == 1.0_dp) then
   y = x
else
   y = (u - 1.0_dp)*(x/log(u))
end if
end function fx_expm1

pure integer function ccy_index(names, ccy) result(k)
! position of a currency code in a code array, 0 if absent
character(len=*), intent(in) :: names(:), ccy
integer :: i
k = 0
do i = 1, size(names)
   if (trim(names(i)) == trim(ccy)) then
      k = i
      return
   end if
end do
end function ccy_index

function unique_ccys(codes) result(u)
! dict.fromkeys(codes): unique codes in order of first appearance
character(len=*), intent(in) :: codes(:)
character(len=ccy_len), allocatable :: u(:)
integer :: i
allocate (u(0))
do i = 1, size(codes)
   if (ccy_index(u, codes(i)) == 0) u = [character(len=len(u)) :: u, codes(i)(1:min(len(codes(i)), ccy_len))]
end do
end function unique_ccys

pure function argsort_int(a) result(idx)
! stable argsort of integers (sort_index(kind='stable'))
integer, intent(in) :: a(:)
integer :: idx(size(a))
integer :: i, j, t
idx = [(i, i=1, size(a))]
do i = 2, size(a)
   t = idx(i)
   j = i - 1
   do while (j >= 1)
      if (a(idx(j)) <= a(t)) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = t
end do
end function argsort_int

function union_dates(a, b) result(u)
! sorted union of two date arrays (Index.union)
integer, intent(in) :: a(:), b(:)
integer, allocatable :: u(:), c(:), idx(:)
integer :: i, n
c = [a, b]
idx = argsort_int(c)
allocate (u(size(c)))
n = 0
do i = 1, size(c)
   if (n > 0) then
      if (u(n) == c(idx(i))) cycle
   end if
   n = n + 1
   u(n) = c(idx(i))
end do
u = u(1:n)
end function union_dates

function reindex_exact(dates, x, new_dates) result(y)
! Series.reindex(new_dates): exact label matches, NaN otherwise (dates sorted)
integer, intent(in) :: dates(:), new_dates(:)
real(dp), intent(in) :: x(:)
real(dp) :: y(size(new_dates))
integer :: i, k
do i = 1, size(new_dates)
   k = searchsorted_right(dates, new_dates(i))
   y(i) = nan()
   if (k >= 1) then
      if (dates(k) == new_dates(i)) y(i) = x(k)
   end if
end do
end function reindex_exact

function reindex_asof(dates, x, new_dates) result(y)
! Series.reindex(new_dates, method='ffill'): value at the last date <= each new date
integer, intent(in) :: dates(:), new_dates(:)
real(dp), intent(in) :: x(:)
real(dp) :: y(size(new_dates))
integer :: i, k
do i = 1, size(new_dates)
   k = searchsorted_right(dates, new_dates(i))
   if (k >= 1) then
      y(i) = x(k)
   else
      y(i) = nan()
   end if
end do
end function reindex_asof

integer function offset_rollforward(date, freq) result(res)
! pandas DateOffset.rollforward: date itself if on the offset, else the next offset date
integer, intent(in) :: date
character(len=*), intent(in) :: freq
res = roll_forward(date, parse_freq(freq))
end function offset_rollforward

integer function offset_add(date, freq) result(res)
! pandas date + to_offset(freq): an off-offset date first rolls to the next offset date,
! which counts as one of the mult steps
integer, intent(in) :: date
character(len=*), intent(in) :: freq
type(freq_t) :: f
integer, allocatable :: r(:)
character(len=:), allocatable :: s
integer :: i
f = parse_freq(freq)
s = trim(adjustl(freq))
i = verify(s, '0123456789')
if (i > 1) s = s(i:)
r = date_range(date + 1, date + 400*(f%mult + 1), s)
if (size(r) < f%mult) call qis_error('offset_add: offset too long for '//trim(freq))
res = r(f%mult)
end function offset_add

! ------------------------------------------------------------ FxRatesData

function fx_rates_data_new(spot_dates, spot_ccys, fx_spots, rate_dates, rate_ccys, &
   domestic_rates) result(data)
! FxRatesData.__post_init__: sort each source calendar, forward fill causally and retain
! off-grid rate updates before sampling the rates on the spot dates
integer, intent(in) :: spot_dates(:), rate_dates(:)
character(len=*), intent(in) :: spot_ccys(:), rate_ccys(:)
real(dp), intent(in) :: fx_spots(:, :), domestic_rates(:, :)
type(fx_rates_data_t) :: data
integer, allocatable :: idx(:), rd(:)
real(dp), allocatable :: r(:, :)
integer :: j
idx = argsort_int(spot_dates)
data%dates = spot_dates(idx)
data%fx_spots = ffill(fx_spots(idx, :))
allocate (data%spot_ccys(size(spot_ccys)), data%rate_ccys(size(rate_ccys)))
data%spot_ccys = spot_ccys
data%rate_ccys = rate_ccys
idx = argsort_int(rate_dates)
rd = rate_dates(idx)
r = ffill(domestic_rates(idx, :))
allocate (data%domestic_rates(size(data%dates), size(rate_ccys)))
do j = 1, size(rate_ccys)
   data%domestic_rates(:, j) = reindex_asof(rd, r(:, j), data%dates)
end do
end function fx_rates_data_new

function spot_column(data, ccy) result(x)
! fx_spots[ccy]
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in) :: ccy
real(dp) :: x(size(data%dates))
integer :: k
k = ccy_index(data%spot_ccys, ccy)
if (k == 0) call qis_error('fx_spots lacks currency '//trim(ccy))
x = data%fx_spots(:, k)
end function spot_column

function rate_column(data, ccy) result(x)
! domestic_rates[ccy]
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in) :: ccy
real(dp) :: x(size(data%dates))
integer :: k
k = ccy_index(data%rate_ccys, ccy)
if (k == 0) call qis_error('domestic_rates lacks currency '//trim(ccy))
x = data%domestic_rates(:, k)
end function rate_column

function get_local_to_reference_fx_rate(data, local_ccy, reference_ccy) result(x)
! FxRatesData.get_local_to_reference_fx_rate: reference units per one local unit
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in), optional :: local_ccy, reference_ccy
real(dp) :: x(size(data%dates))
character(len=ccy_len) :: l, r
l = 'USD'; r = 'CHF'
if (present(local_ccy)) l = local_ccy
if (present(reference_ccy)) r = reference_ccy
x = spot_column(data, l)/spot_column(data, r)
end function get_local_to_reference_fx_rate

function get_period_cash_returns(data, dates, local_ccy, quote_lag, is_log_returns) result(cash)
! FxRatesData.get_period_cash_returns: ACT/365F accrual on the supplied (sorted) boundaries,
! as-of quotes lagged by quote_lag boundaries; the first boundary earns zero
type(fx_rates_data_t), intent(in) :: data
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: local_ccy
integer, intent(in), optional :: quote_lag
logical, intent(in), optional :: is_log_returns
real(dp) :: cash(size(dates))
integer :: lag
lag = 1
if (present(quote_lag)) lag = quote_lag
if (lag < 0) call qis_error('quote_lag must be a nonnegative integer')
if (size(dates) == 0) return
cash = multiply_df_by_dt(data%dates, rate_column(data, local_ccy), dates, lag=lag, &
   is_actual_calendar_dt=.true., annualization_factor=365.0_dp)
if (any(cash <= -1.0_dp)) call qis_error('Cash gross factors must be strictly positive')
if (present(is_log_returns)) then
   if (is_log_returns) cash = fx_log1p(cash)
end if
end function get_period_cash_returns

function get_local_rate(data, freq, local_ccy, annualise) result(ts)
! FxRatesData.get_local_rate: as-of annual quotes sampled at freq (asfreq, method='ffill'),
! or the earned ACT/365F cash on that grid
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in), optional :: freq, local_ccy
logical, intent(in), optional :: annualise
type(tseries) :: ts
character(len=ccy_len) :: ccy
character(len=:), allocatable :: f
integer, allocatable :: d(:)
real(dp), allocatable :: v(:)
logical :: ann
f = 'ME'
if (present(freq)) f = trim(freq)
ccy = 'USD'
if (present(local_ccy)) ccy = local_ccy
ann = .false.
if (present(annualise)) ann = annualise
d = date_range(data%dates(1), data%dates(size(data%dates)), f)
if (ann) then
   v = reindex_asof(data%dates, rate_column(data, ccy), d)
else
   v = get_period_cash_returns(data, d, ccy)
end if
ts = ts_new(d, reshape(v, [size(d), 1]), [ccy])
end function get_local_rate

function get_forward_rate_for_local_ccy(data, local_ccy, reference_ccy, freq, is_log_returns, &
   period_dates) result(ts)
! FxRatesData.get_forward_rate_for_local_ccy: opening-labelled cash-growth premiums
! (1 + c_local) / (1 + c_reference) - 1 for the interval starting at each boundary
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in), optional :: local_ccy, reference_ccy, freq
logical, intent(in), optional :: is_log_returns
integer, intent(in), optional :: period_dates(:)
type(tseries) :: ts
character(len=ccy_len) :: l, r
character(len=:), allocatable :: f
integer, allocatable :: pd(:)
real(dp), allocatable :: lc(:), rc(:), premium(:), fwd(:)
integer :: first, last, i, n
logical :: default_schedule
l = 'USD'; r = 'CHF'; f = 'ME'
if (present(local_ccy)) l = local_ccy
if (present(reference_ccy)) r = reference_ccy
if (present(freq)) f = trim(freq)
default_schedule = .not. present(period_dates)
if (default_schedule) then
   first = offset_rollforward(data%dates(1), f)
   last = offset_rollforward(data%dates(size(data%dates)), f)
   pd = date_range(first, offset_add(last, f), f)
else
   pd = period_dates
   do i = 2, size(pd)
      if (pd(i) <= pd(i - 1)) call qis_error('period_dates must be ordered unique nonmissing timestamps')
   end do
end if
lc = get_period_cash_returns(data, pd, l, quote_lag=1)
rc = get_period_cash_returns(data, pd, r, quote_lag=1)
premium = (1.0_dp + lc)/(1.0_dp + rc) - 1.0_dp
if (present(is_log_returns)) then
   if (is_log_returns) premium = fx_log1p(premium)
end if
n = size(pd)
allocate (fwd(n))
fwd = nan()
if (n > 1) fwd(1:n - 1) = premium(2:n)
if (default_schedule) then
   n = n - 1
end if
ts = ts_new(pd(1:n), reshape(fwd(1:n), [n, 1]), [trim(l)//'-'//trim(r)])
end function get_forward_rate_for_local_ccy

function build_local_cash_nav(data, local_ccy, freq) result(ts)
! FxRatesData.build_local_cash_nav: money-market NAV compounding the earned cash at freq;
! missing after the first unknown accrual
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in) :: local_ccy
character(len=*), intent(in), optional :: freq
type(tseries) :: ts
real(dp), allocatable :: nav(:, :)
integer :: i
logical :: seen
if (present(freq)) then
   ts = get_local_rate(data, freq, local_ccy, .false.)
else
   ts = get_local_rate(data, 'B', local_ccy, .false.)
end if
nav = returns_to_nav(ts%x)
seen = .false.
do i = 1, size(nav, 1)
   if (is_nan(ts%x(i, 1))) seen = .true.
   if (seen) nav(i, 1) = nan()
end do
ts%x = nav
ts%names(1) = 'cash_'//trim(local_ccy)
end function build_local_cash_nav

function fetch_local_rates(data, local_ccys, assets, freq, annualise) result(ts)
! FxRatesData.fetch_local_rates: per-asset domestic short-rate panel
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in) :: local_ccys(:), assets(:)
character(len=*), intent(in), optional :: freq
logical, intent(in), optional :: annualise
type(tseries) :: ts, one
integer :: j
do j = 1, size(local_ccys)
   if (present(freq)) then
      one = get_local_rate(data, freq, local_ccys(j), annualise)
   else
      one = get_local_rate(data, 'ME', local_ccys(j), annualise)
   end if
   if (j == 1) then
      ts%dates = one%dates
      allocate (ts%x(size(one%dates), size(local_ccys)), ts%names(size(local_ccys)))
   end if
   ts%x(:, j) = one%x(:, 1)
   ts%names(j) = assets(j)
end do
end function fetch_local_rates

subroutine load_fx_rates_data(local_path, fx_spots, domestic_rates, file_name)
! load_fx_rates_data: read <file_name>_fx_spots.csv and <file_name>_domestic_rates.csv and heal
! a stale GBp = GBP mapping to GBp = 0.01 * GBP
character(len=*), intent(in) :: local_path
type(tseries), intent(out) :: fx_spots, domestic_rates
character(len=*), intent(in), optional :: file_name
character(len=:), allocatable :: fn
integer :: kp, kg, i
real(dp) :: gbp_val, minor_val
fn = 'fx_hedging_data'
if (present(file_name)) fn = trim(file_name)
fx_spots = read_csv(trim(local_path)//'/'//fn//'_fx_spots.csv')
domestic_rates = read_csv(trim(local_path)//'/'//fn//'_domestic_rates.csv')
kp = 0; kg = 0
do i = 1, size(fx_spots%names)
   if (trim(fx_spots%names(i)) == 'GBp') kp = i
   if (trim(fx_spots%names(i)) == 'GBP') kg = i
end do
if (kp > 0 .and. kg > 0) then
   do i = size(fx_spots%dates), 1, -1
      if (.not. is_nan(fx_spots%x(i, kp)) .and. .not. is_nan(fx_spots%x(i, kg))) then
         gbp_val = fx_spots%x(i, kg)
         minor_val = fx_spots%x(i, kp)
         if (gbp_val > 0.0_dp .and. abs(minor_val - gbp_val) < 1.0e-12_dp) &
            fx_spots%x(:, kp) = 0.01_dp*fx_spots%x(:, kg)
         exit
      end if
   end do
end if
end subroutine load_fx_rates_data

function fx_rates_data_load(local_path, file_name) result(data)
! FxRatesData.load: construct from the saved CSV pair
character(len=*), intent(in) :: local_path
character(len=*), intent(in), optional :: file_name
type(fx_rates_data_t) :: data
type(tseries) :: s, r
call load_fx_rates_data(local_path, s, r, file_name)
data = fx_rates_data_new(s%dates, s%names, s%x, r%dates, r%names, r%x)
end function fx_rates_data_load

! ------------------------------------------------------------ cash_index.py

function compute_monthly_cash_index(data, currency, dates) result(res)
! compute_monthly_cash_index: one ACT/365F cash index with calendar month-end opening resets,
! simple interest within a month, normalised to one at the first supported month-end
type(fx_rates_data_t), intent(in) :: data
character(len=*), intent(in) :: currency
integer, intent(in) :: dates(:)
real(dp) :: res(size(dates))
real(dp), allocatable :: rates(:), earned(:), levels(:), opening(:)
integer, allocatable :: resets(:)
integer :: i, k, first, start, y, m, dd, pos
real(dp) :: elapsed, gross
res = nan()
rates = rate_column(data, currency)
first = 0
do i = 1, size(rates)
   if (.not. is_nan(rates(i))) then
      first = i
      exit
   end if
end do
if (size(dates) == 0 .or. first == 0) return
call date_to_ymd(data%dates(first), y, m, dd)
start = month_end(y, m)
if (start > dates(size(dates))) return
resets = date_range(start, dates(size(dates)), 'ME')
earned = get_period_cash_returns(data, resets, currency, quote_lag=1)
allocate (levels(size(resets)))
levels(1) = 1.0_dp + earned(1)
do k = 2, size(resets)
   levels(k) = levels(k - 1)*(1.0_dp + earned(k))
end do
opening = reindex_asof(data%dates, rates, resets)
do i = 1, size(dates)
   if (dates(i) < start) cycle
   pos = searchsorted_right(resets, dates(i))
   elapsed = real(dates(i) - resets(pos), dp)/365.0_dp
   if (elapsed == 0.0_dp) then
      gross = 1.0_dp
   else
      gross = 1.0_dp + opening(pos)*elapsed
   end if
   if (gross <= 0.0_dp) call qis_error('Cash gross factors must be strictly positive')
   res(i) = levels(pos)*gross
end do
end function compute_monthly_cash_index

end module qis_fx_rates_data
