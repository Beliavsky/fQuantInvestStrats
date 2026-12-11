! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the calendar parts of qis/utils/dates.py, qis/utils/annualisation.py and
! the frequency inference of pandas that they rely on.
!
! Dates are integer serial day numbers counted from 1970-01-01 (= 0), the pandas epoch,
! so differences of dates are calendar days. Weekdays follow pandas: 0 = Monday ... 6 = Sunday.
module qis_dates
use qis_kinds, only: dp, qis_error, qis_warn, to_upper
implicit none
private
public :: ymd_to_date, date_to_ymd, weekday, is_leap_year, days_in_month, month_end, &
   parse_date, date_str, freq_t, parse_freq, generate_dates_schedule, infer_freq, &
   get_annualization_factor, infer_annualisation_factor, infer_data_periods_per_year, &
   get_annualisation_conversion_factor, is_on_offset, generate_rebalancing_indicators, &
   set_rebalancing_on_given_index, generate_sample_dates, shift_date_by_years, &
   add_months, last_bday_of_month, roll_forward, BUS_DAYS_PER_YEAR, &
   CALENDAR_DAYS_PER_YEAR, CALENDAR_DAYS_PER_YEAR_SHARPE, WEEK_DAYS_PER_YEAR, &
   date_range, bdate_range, searchsorted_right, searchsorted_left

integer, parameter :: BUS_DAYS_PER_YEAR = 252
integer, parameter :: WEEK_DAYS_PER_YEAR = 260
integer, parameter :: CALENDAR_DAYS_PER_YEAR = 365
real(dp), parameter :: CALENDAR_DAYS_PER_YEAR_SHARPE = 365.25_dp

character(len=3), parameter :: day_names(0:6) = ['MON', 'TUE', 'WED', 'THU', 'FRI', 'SAT', 'SUN']
character(len=3), parameter :: month_names(12) = ['JAN', 'FEB', 'MAR', 'APR', 'MAY', 'JUN', &
   'JUL', 'AUG', 'SEP', 'OCT', 'NOV', 'DEC']

type :: freq_t
   ! parsed pandas-style frequency string
   character(len=8) :: base = 'ME'  ! D, B, W, ME, BME, MS, BMS, QE, BQE, QS, YE, BYE, YS,
                                    ! SE, M-FRI, Q-FRI, Q-3FRI, WOM, H
   integer :: mult = 1              ! multiplier, as in '2W' or '3ME'
   integer :: wday = 6              ! weekday anchor for W (pandas 'W' = 'W-SUN') and WOM
   integer :: month = 12            ! year-end month anchor for QE/YE (QE-DEC, YE-DEC)
   integer :: week = 1              ! week of month for WOM-3FRI
end type freq_t

contains

! ---------------------------------------------------------------- civil calendar

pure integer function ymd_to_date(y, m, d) result(days)
! days since 1970-01-01 (algorithm of H. Hinnant, "chrono-compatible low-level date algorithms")
integer, intent(in) :: y, m, d
integer :: yy, era, yoe, doy, doe, mp
yy = y
if (m <= 2) yy = yy - 1
if (yy >= 0) then
   era = yy/400
else
   era = (yy - 399)/400
end if
yoe = yy - era*400
if (m > 2) then
   mp = m - 3
else
   mp = m + 9
end if
doy = (153*mp + 2)/5 + d - 1
doe = yoe*365 + yoe/4 - yoe/100 + doy
days = era*146097 + doe - 719468
end function ymd_to_date

pure subroutine date_to_ymd(days, y, m, d)
integer, intent(in) :: days
integer, intent(out) :: y, m, d
integer :: z, era, doe, yoe, doy, mp
z = days + 719468
if (z >= 0) then
   era = z/146097
else
   era = (z - 146096)/146097
end if
doe = z - era*146097
yoe = (doe - doe/1460 + doe/36524 - doe/146096)/365
y = yoe + era*400
doy = doe - (365*yoe + yoe/4 - yoe/100)
mp = (5*doy + 2)/153
d = doy - (153*mp + 2)/5 + 1
if (mp < 10) then
   m = mp + 3
else
   m = mp - 9
end if
if (m <= 2) y = y + 1
end subroutine date_to_ymd

elemental integer function weekday(days)
! 0 = Monday, ..., 6 = Sunday (pandas convention); 1970-01-01 was a Thursday
integer, intent(in) :: days
weekday = modulo(days + 3, 7)
end function weekday

pure logical function is_leap_year(y)
integer, intent(in) :: y
is_leap_year = (mod(y, 4) == 0 .and. mod(y, 100) /= 0) .or. mod(y, 400) == 0
end function is_leap_year

pure integer function days_in_month(y, m)
integer, intent(in) :: y, m
integer, parameter :: dim(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
days_in_month = dim(m)
if (m == 2 .and. is_leap_year(y)) days_in_month = 29
end function days_in_month

pure integer function month_end(y, m)
integer, intent(in) :: y, m
month_end = ymd_to_date(y, m, days_in_month(y, m))
end function month_end

pure integer function last_bday_of_month(y, m)
integer, intent(in) :: y, m
integer :: d
d = month_end(y, m)
do while (weekday(d) >= 5)
   d = d - 1
end do
last_bday_of_month = d
end function last_bday_of_month

pure integer function add_months(date, n) result(res)
! shift a date by n months, clipping the day to the month length (pandas DateOffset(months=n))
integer, intent(in) :: date, n
integer :: y, m, d, k
call date_to_ymd(date, y, m, d)
k = (y*12 + m - 1) + n
y = (k - modulo(k, 12))/12
m = modulo(k, 12) + 1
res = ymd_to_date(y, m, min(d, days_in_month(y, m)))
end function add_months

pure integer function shift_date_by_years(date, n) result(res)
integer, intent(in) :: date, n
res = add_months(date, 12*n)
end function shift_date_by_years

integer function parse_date(s) result(days)
! parse 'YYYY-MM-DD' (optionally followed by a time, which is ignored) or 'YYYYMMDD'
character(len=*), intent(in) :: s
integer :: y, m, d, ios
character(len=:), allocatable :: t
t = trim(adjustl(s))
if (len(t) >= 10 .and. (t(5:5) == '-' .or. t(5:5) == '/')) then
   read (t(1:4), *, iostat=ios) y
   if (ios == 0) read (t(6:7), *, iostat=ios) m
   if (ios == 0) read (t(9:10), *, iostat=ios) d
else if (len(t) >= 8) then
   read (t(1:4), *, iostat=ios) y
   if (ios == 0) read (t(5:6), *, iostat=ios) m
   if (ios == 0) read (t(7:8), *, iostat=ios) d
else
   ios = 1
end if
if (ios /= 0) call qis_error("parse_date: cannot parse date '"//t//"'")
days = ymd_to_date(y, m, d)
end function parse_date

function date_str(days) result(s)
integer, intent(in) :: days
character(len=10) :: s
integer :: y, m, d
call date_to_ymd(days, y, m, d)
write (s, "(i4.4,'-',i2.2,'-',i2.2)") y, m, d
end function date_str

! ---------------------------------------------------------------- frequencies

function parse_freq(freq) result(f)
! parse a pandas offset alias such as 'D', 'B', 'W-FRI', '2W', 'ME', 'BME', 'QE', 'QE-DEC',
! 'YE', 'MS', 'M-FRI', 'Q-3FRI', 'WOM-3FRI'
character(len=*), intent(in) :: freq
type(freq_t) :: f
character(len=:), allocatable :: s, base, anchor
integer :: i, ipos, k
s = trim(adjustl(freq))
if (s == 'M-FRI' .or. s == 'Q-FRI' .or. s == 'Q-3FRI' .or. s == 'SE') then
   f%base = s
   if (s /= 'Q-3FRI') then
      f%wday = 4
   else
      f%wday = 4; f%week = 3
   end if
   return
end if
! leading multiplier
i = 0
do while (i < len(s))
   if (index('0123456789', s(i + 1:i + 1)) == 0) exit
   i = i + 1
end do
if (i > 0) then
   read (s(1:i), *) f%mult
   s = s(i + 1:)
end if
ipos = index(s, '-')
if (ipos > 0) then
   base = s(1:ipos - 1)
   anchor = to_upper(s(ipos + 1:))
else
   base = s
   anchor = ''
end if
select case (base)
case ('D')
   f%base = 'D'
case ('B', 'C')
   f%base = 'B'
case ('h', 'H')
   f%base = 'H'
case ('W', 'WE')
   f%base = 'W'
   f%wday = 6
case ('ME', 'M')
   f%base = 'ME'
case ('BME', 'BM')
   f%base = 'BME'
case ('MS')
   f%base = 'MS'
case ('BMS')
   f%base = 'BMS'
case ('QE', 'Q')
   f%base = 'QE'
case ('BQE', 'BQ')
   f%base = 'BQE'
case ('QS')
   f%base = 'QS'
   f%month = 1
case ('YE', 'Y', 'A')
   f%base = 'YE'
case ('BYE', 'BA', 'BY')
   f%base = 'BYE'
case ('YS', 'AS')
   f%base = 'YS'
   f%month = 1
case ('WOM')
   f%base = 'WOM'
case default
   call qis_error("parse_freq: unsupported frequency '"//trim(freq)//"'")
end select
if (len(anchor) > 0) then
   if (f%base == 'W') then
      f%wday = -1
      do k = 0, 6
         if (anchor == day_names(k)) f%wday = k
      end do
      if (f%wday < 0) call qis_error("parse_freq: bad weekday anchor in '"//trim(freq)//"'")
   else if (f%base == 'WOM') then
      read (anchor(1:1), *) f%week
      f%wday = -1
      do k = 0, 6
         if (anchor(2:) == day_names(k)) f%wday = k
      end do
      if (f%wday < 0) call qis_error("parse_freq: bad WOM anchor in '"//trim(freq)//"'")
   else
      f%month = -1
      do k = 1, 12
         if (anchor == month_names(k)) f%month = k
      end do
      if (f%month < 0) call qis_error("parse_freq: bad month anchor in '"//trim(freq)//"'")
   end if
end if
end function parse_freq

pure logical function is_quarter_month(m, anchor_month)
! true when month m ends a quarter of a year ending in anchor_month
integer, intent(in) :: m, anchor_month
is_quarter_month = modulo(m - anchor_month, 3) == 0
end function is_quarter_month

logical function is_on_offset(date, f)
! true if date lies on the (unmultiplied) offset f
integer, intent(in) :: date
type(freq_t), intent(in) :: f
integer :: y, m, d, wd
call date_to_ymd(date, y, m, d)
wd = weekday(date)
select case (trim(f%base))
case ('D', 'H')
   is_on_offset = .true.
case ('B')
   is_on_offset = wd < 5
case ('W')
   is_on_offset = wd == f%wday
case ('ME')
   is_on_offset = d == days_in_month(y, m)
case ('BME')
   is_on_offset = date == last_bday_of_month(y, m)
case ('MS')
   is_on_offset = d == 1
case ('BMS')
   is_on_offset = date == first_bday_of_month(y, m)
case ('QE')
   is_on_offset = d == days_in_month(y, m) .and. is_quarter_month(m, f%month)
case ('BQE')
   is_on_offset = date == last_bday_of_month(y, m) .and. is_quarter_month(m, f%month)
case ('QS')
   is_on_offset = d == 1 .and. is_quarter_month(m, f%month)
case ('YE')
   is_on_offset = d == days_in_month(y, m) .and. m == f%month
case ('BYE')
   is_on_offset = date == last_bday_of_month(y, m) .and. m == f%month
case ('YS')
   is_on_offset = d == 1 .and. m == f%month
case ('WOM')
   is_on_offset = date == week_of_month_date(y, m, f%week, f%wday)
case default
   is_on_offset = .false.
end select
end function is_on_offset

pure integer function first_bday_of_month(y, m)
integer, intent(in) :: y, m
integer :: d
d = ymd_to_date(y, m, 1)
do while (weekday(d) >= 5)
   d = d + 1
end do
first_bday_of_month = d
end function first_bday_of_month

pure integer function week_of_month_date(y, m, week, wday)
! the week-th weekday wday of month m (pandas WOM-3FRI: third Friday)
integer, intent(in) :: y, m, week, wday
integer :: d
d = ymd_to_date(y, m, 1)
d = d + modulo(wday - weekday(d), 7)
week_of_month_date = d + 7*(week - 1)
end function week_of_month_date

integer function roll_forward(date, f) result(res)
! first date on the offset f at or after date
integer, intent(in) :: date
type(freq_t), intent(in) :: f
res = date
do while (.not. is_on_offset(res, f))
   res = next_on_offset(res, f)
end do
end function roll_forward

integer function next_on_offset(date, f) result(res)
! the next date strictly after date that lies on the unmultiplied offset f
integer, intent(in) :: date
type(freq_t), intent(in) :: f
integer :: y, m, d, k, cand
call date_to_ymd(date, y, m, d)
select case (trim(f%base))
case ('D', 'H')
   res = date + 1
case ('B')
   res = date + 1
   do while (weekday(res) >= 5)
      res = res + 1
   end do
case ('W')
   res = date + 1 + modulo(f%wday - weekday(date + 1), 7)
case ('ME', 'BME', 'MS', 'BMS', 'WOM', 'QE', 'BQE', 'QS', 'YE', 'BYE', 'YS')
   ! scan month by month for the first on-offset date after date
   do k = 0, 14
      call month_candidate(y, m, k, f, cand)
      if (cand > date) then
         res = cand
         return
      end if
   end do
   res = huge(1)
case default
   res = date + 1
end select
end function next_on_offset

subroutine month_candidate(y, m, k, f, cand)
! candidate date in the month y/m shifted by k months, or -huge if that month is not eligible
integer, intent(in) :: y, m, k
type(freq_t), intent(in) :: f
integer, intent(out) :: cand
integer :: yy, mm, kk
kk = y*12 + m - 1 + k
yy = (kk - modulo(kk, 12))/12
mm = modulo(kk, 12) + 1
cand = -huge(1)
select case (trim(f%base))
case ('ME')
   cand = month_end(yy, mm)
case ('BME')
   cand = last_bday_of_month(yy, mm)
case ('MS')
   cand = ymd_to_date(yy, mm, 1)
case ('BMS')
   cand = first_bday_of_month(yy, mm)
case ('WOM')
   cand = week_of_month_date(yy, mm, f%week, f%wday)
case ('QE')
   if (is_quarter_month(mm, f%month)) cand = month_end(yy, mm)
case ('BQE')
   if (is_quarter_month(mm, f%month)) cand = last_bday_of_month(yy, mm)
case ('QS')
   if (is_quarter_month(mm, f%month)) cand = ymd_to_date(yy, mm, 1)
case ('YE')
   if (mm == f%month) cand = month_end(yy, mm)
case ('BYE')
   if (mm == f%month) cand = last_bday_of_month(yy, mm)
case ('YS')
   if (mm == f%month) cand = ymd_to_date(yy, mm, 1)
end select
end subroutine month_candidate

function date_range(start, end, freq) result(dates)
! pandas.date_range(start, end, freq): on-offset dates in [start, end], stepping mult periods
integer, intent(in) :: start, end
character(len=*), intent(in) :: freq
integer, allocatable :: dates(:)
dates = offset_range(start, end, parse_freq(freq))
end function date_range

function bdate_range(start, end) result(dates)
! business days (Mon-Fri) in [start, end]
integer, intent(in) :: start, end
integer, allocatable :: dates(:)
dates = offset_range(start, end, parse_freq('B'))
end function bdate_range

function offset_range(start, end, f) result(dates)
integer, intent(in) :: start, end
type(freq_t), intent(in) :: f
integer, allocatable :: dates(:), buf(:)
integer :: n, d, k
allocate (buf(max(16, (end - start + 1) + 16)))
n = 0
if (end < start) then
   allocate (dates(0))
   return
end if
d = roll_forward(start, f)
do while (d <= end)
   n = n + 1
   if (n > size(buf)) call grow(buf)
   buf(n) = d
   do k = 1, f%mult
      d = next_on_offset(d, f)
   end do
end do
dates = buf(1:n)
end function offset_range

subroutine grow(buf)
integer, allocatable, intent(inout) :: buf(:)
integer, allocatable :: tmp(:)
allocate (tmp(2*size(buf)))
tmp(1:size(buf)) = buf
call move_alloc(tmp, buf)
end subroutine grow

function generate_dates_schedule(start, end, freq, include_start_date, include_end_date) &
   result(dates)
! translation of qis.utils.dates.generate_dates_schedule for daily-or-coarser frequencies
integer, intent(in) :: start, end
character(len=*), intent(in) :: freq
logical, intent(in), optional :: include_start_date, include_end_date
integer, allocatable :: dates(:), weekly(:), periods(:)
logical :: inc_start, inc_end
type(freq_t) :: f
integer :: i, j, n
inc_start = .false.; inc_end = .false.
if (present(include_start_date)) inc_start = include_start_date
if (present(include_end_date)) inc_end = include_end_date
f = parse_freq(freq)
select case (trim(f%base))
case ('SE')
   dates = [start, end]
   return
case ('M-FRI', 'Q-FRI', 'Q-3FRI')
   if (f%base == 'Q-3FRI') then
      weekly = offset_range(start, end, parse_freq('WOM-3FRI'))
   else
      weekly = offset_range(start, end, parse_freq('W-FRI'))
   end if
   if (f%base == 'M-FRI') then
      periods = offset_range(start, end, parse_freq('ME'))
   else
      periods = offset_range(start, end, parse_freq('QE'))
   end if
   ! last weekly date on or before each period end (reindex ffill, dropna)
   allocate (dates(size(periods)))
   n = 0
   do i = 1, size(periods)
      j = searchsorted_right(weekly, periods(i))
      if (j >= 1) then
         n = n + 1
         dates(n) = weekly(j)
      end if
   end do
   dates = dates(1:n)
   if (.not. inc_end .and. n > 0) dates = dates(1:n - 1)
case default
   dates = offset_range(start, end, f)
end select
n = size(dates)
if (n == 0) then
   if (inc_start .and. inc_end) then
      dates = [start, end]
   else if (inc_start) then
      dates = [start]
   else if (inc_end) then
      dates = [end]
   end if
   return
end if
if (inc_start) then
   if (dates(1) > start) dates = [start, dates]
end if
if (inc_end) then
   if (dates(size(dates)) < end) dates = [dates, end]
end if
end function generate_dates_schedule

pure integer function searchsorted_right(a, x) result(j)
! index of the last element of sorted a that is <= x (0 if none)
integer, intent(in) :: a(:), x
integer :: lo, hi, mid
lo = 0; hi = size(a)
do while (lo < hi)
   mid = (lo + hi + 1)/2
   if (a(mid) <= x) then
      lo = mid
   else
      hi = mid - 1
   end if
end do
j = lo
end function searchsorted_right

pure integer function searchsorted_left(a, x) result(j)
! index of the first element of sorted a that is >= x (size(a)+1 if none)
integer, intent(in) :: a(:), x
integer :: lo, hi, mid
lo = 1; hi = size(a) + 1
do while (lo < hi)
   mid = (lo + hi)/2
   if (a(mid) < x) then
      lo = mid + 1
   else
      hi = mid
   end if
end do
j = lo
end function searchsorted_left

function infer_freq(dates) result(freq)
! a subset of pandas.infer_freq: returns '' when no regular frequency is recognised.
! Recognised: D, kD, B, W-XXX, kW-XXX, ME, BME, MS, QE-XXX, BQE-XXX, YE-XXX
integer, intent(in) :: dates(:)
character(len=:), allocatable :: freq
integer :: n, i, d0, k, y, m, dd, y1, m1, d1, mstep
logical :: ok
integer, allocatable :: deltas(:)
freq = ''
n = size(dates)
if (n < 3) return
deltas = dates(2:n) - dates(1:n - 1)
if (any(deltas <= 0)) return
d0 = deltas(1)
if (all(deltas == d0)) then
   if (mod(d0, 7) == 0) then
      k = d0/7
      if (k == 1) then
         freq = 'W-'//day_names(weekday(dates(1)))
      else
         freq = trim(itoa(k))//'W-'//day_names(weekday(dates(1)))
      end if
   else if (d0 == 1) then
      freq = 'D'
   else
      freq = trim(itoa(d0))//'D'
   end if
   return
end if
! business days: all weekdays, consecutive in the business calendar
ok = all(weekday(dates) < 5)
if (ok) then
   ! consecutive business days: the next one is +3 days after a Friday (weekday 4), else +1
   do i = 1, n - 1
      if (dates(i) + merge(3, 1, weekday(dates(i)) == 4) /= dates(i + 1)) then
         ok = .false.
         exit
      end if
   end do
   if (ok) then
      freq = 'B'
      return
   end if
end if
! monthly-type: constant month step
call date_to_ymd(dates(1), y, m, dd)
call date_to_ymd(dates(2), y1, m1, d1)
mstep = (y1*12 + m1) - (y*12 + m)
if (mstep <= 0) return
do i = 2, n
   call date_to_ymd(dates(i - 1), y, m, dd)
   call date_to_ymd(dates(i), y1, m1, d1)
   if ((y1*12 + m1) - (y*12 + m) /= mstep) return
end do
if (all_on(dates, 'ME')) then
   freq = month_freq('ME', 'QE', 'YE')
else if (all_on(dates, 'BME')) then
   freq = month_freq('BME', 'BQE', 'BYE')
else if (all_on(dates, 'MS')) then
   freq = month_freq('MS', 'QS', 'YS')
end if
contains
logical function all_on(ds, fs)
   integer, intent(in) :: ds(:)
   character(len=*), intent(in) :: fs
   type(freq_t) :: ff
   integer :: ii
   ff = parse_freq(fs)
   all_on = .true.
   do ii = 1, size(ds)
      if (.not. is_on_offset(ds(ii), ff)) then
         all_on = .false.
         return
      end if
   end do
end function all_on
function month_freq(fm, fq, fy) result(s)
   character(len=*), intent(in) :: fm, fq, fy
   character(len=:), allocatable :: s
   integer :: yy, mm, ddd, am
   call date_to_ymd(dates(1), yy, mm, ddd)
   if (mstep == 1) then
      s = fm
   else if (mstep == 3 .or. mstep == 6 .or. mstep == 9) then
      am = modulo(mm - 1, 3) + 10 ! anchor month among OCT, NOV, DEC
      if (fq == 'QS') am = modulo(mm - 1, 3) + 1
      if (mstep == 3) then
         s = fq//'-'//month_names(am)
      else
         s = trim(itoa(mstep/3))//fq//'-'//month_names(am)
      end if
   else if (mod(mstep, 12) == 0) then
      if (mstep == 12) then
         s = fy//'-'//month_names(mm)
      else
         s = trim(itoa(mstep/12))//fy//'-'//month_names(mm)
      end if
   else
      s = trim(itoa(mstep))//fm
   end if
end function month_freq
end function infer_freq

function itoa(i) result(s)
integer, intent(in) :: i
character(len=12) :: s
write (s, "(i0)") i
end function itoa

! ---------------------------------------------------------------- annualisation

real(dp) function get_annualization_factor(freq, is_calendar, default_trading_days) result(af)
! translation of qis.utils.annualisation.get_annualization_factor
character(len=*), intent(in) :: freq
logical, intent(in), optional :: is_calendar
integer, intent(in), optional :: default_trading_days
real(dp) :: an_days
character(len=:), allocatable :: s, u, base
integer :: i, mult, ipos
an_days = BUS_DAYS_PER_YEAR
if (present(default_trading_days)) an_days = default_trading_days
if (present(is_calendar)) then
   if (is_calendar) an_days = 365.0_dp
end if
s = trim(adjustl(freq))
select case (s)
case ('1min', 'min', 'T')
   af = an_days*24.0_dp*60.0_dp; return
case ('5min', '5T')
   af = an_days*24.0_dp*12.0_dp; return
case ('15min', '15T')
   af = an_days*24.0_dp*4.0_dp; return
case ('h', 'H')
   af = an_days*24.0_dp; return
case ('D')
   af = 365.0_dp; return
case ('B', 'C')
   af = an_days; return
case ('W', 'W-MON', 'W-TUE', 'W-WED', 'W-THU', 'W-FRI', 'W-SAT', 'W-SUN', 'WE')
   af = 52.0_dp; return
case ('SM', '2W', '2W-MON', '2W-TUE', '2W-WED', '2W-THU', '2W-FRI', '2W-SAT', '2W-SUN')
   af = 26.0_dp; return
case ('3W', '3W-MON', '3W-TUE', '3W-WED', '3W-THU', '3W-FRI', '3W-SAT', '3W-SUN')
   af = 17.33_dp; return
case ('4W', '4W-MON', '4W-TUE', '4W-WED', '4W-THU', '4W-FRI', '4W-SAT', '4W-SUN')
   af = 13.0_dp; return
case ('ME', 'M', 'BM', 'MS', 'BMS', 'BME')
   af = 12.0_dp; return
case ('2M', '2ME', '2BM', '2MS', '2BMS')
   af = 6.0_dp; return
case ('QE', 'Q', 'DQ', 'BQ', 'QS', 'BQS', 'QE-DEC', 'QE-JAN', 'QE-FEB', 'Q-DEC')
   af = 4.0_dp; return
case ('2Q', '2QE', '2BQ', '2QS', '2BQS')
   af = 2.0_dp; return
case ('3Q', '3QE', '3BQ', '3QS', '3BQS')
   af = 4.0_dp/3.0_dp; return
case ('YE', 'Y', 'A', 'BA', 'AS', 'YS', 'BAS')
   af = 1.0_dp; return
end select
u = to_upper(s)
if (index(u, 'SM') > 0 .and. verify(u, '0123456789SMEM-') == 0) then
   af = 24.0_dp; return
end if
if (len(u) >= 4) then
   if (u(1:4) == 'WOM-') then
      af = 12.0_dp; return
   end if
end if
if (len(u) >= 5) then
   if (u(1:5) == 'LWOM-') then
      af = 12.0_dp; return
   end if
end if
! generic: optional multiplier, base, optional -ANCHOR
i = 0
do while (i < len(u))
   if (index('0123456789', u(i + 1:i + 1)) == 0) exit
   i = i + 1
end do
mult = 1
if (i > 0) read (u(1:i), *) mult
base = u(i + 1:)
ipos = index(base, '-')
if (ipos > 0) base = base(1:ipos - 1)
select case (base)
case ('D')
   af = 365.0_dp
case ('B')
   af = an_days
case ('W', 'WE')
   af = 52.0_dp
case ('ME', 'M', 'MS', 'BM', 'BMS', 'BME')
   af = 12.0_dp
case ('QE', 'Q', 'QS', 'BQ', 'BQS', 'BQE')
   af = 4.0_dp
case ('YE', 'Y', 'A', 'YS', 'AS', 'BA', 'BAS', 'BYE')
   af = 1.0_dp
case ('H')
   af = an_days*24.0_dp
case ('T', 'MIN')
   af = an_days*24.0_dp*60.0_dp
case default
   call qis_warn("Unknown frequency '"//s//"'. Using annualization factor of 1.0.")
   af = 1.0_dp
   return
end select
af = af/mult
end function get_annualization_factor

real(dp) function infer_annualisation_factor(dates) result(af)
! translation of infer_annualisation_factor_from_df: periods per year implied by the index
integer, intent(in) :: dates(:)
character(len=:), allocatable :: freq
freq = infer_freq(dates)
if (len(freq) == 0) then
   call qis_warn("infer_annualisation_factor: cannot infer frequency - using 252")
   af = BUS_DAYS_PER_YEAR
else
   af = get_annualization_factor(freq)
end if
end function infer_annualisation_factor

real(dp) function get_annualisation_conversion_factor(from_freq, to_freq) result(r)
character(len=*), intent(in) :: from_freq, to_freq
r = get_annualization_factor(from_freq)/get_annualization_factor(to_freq)
end function get_annualisation_conversion_factor

real(dp) function infer_data_periods_per_year(dates) result(ppy)
! median-spacing tiers 260 / 52 / 12 / 4 / 1
integer, intent(in) :: dates(:)
real(dp), allocatable :: d(:)
real(dp) :: med
integer :: n, i, j
real(dp) :: tmp
n = size(dates)
if (n < 3) call qis_error("need at least 3 observations to infer the data sampling frequency")
d = real(dates(2:n) - dates(1:n - 1), dp)
do i = 2, size(d)  ! insertion sort
   tmp = d(i); j = i - 1
   do while (j >= 1)
      if (d(j) <= tmp) exit
      d(j + 1) = d(j); j = j - 1
   end do
   d(j + 1) = tmp
end do
if (mod(size(d), 2) == 1) then
   med = d((size(d) + 1)/2)
else
   med = 0.5_dp*(d(size(d)/2) + d(size(d)/2 + 1))
end if
if (med <= 3.0_dp) then
   ppy = 260.0_dp
else if (med <= 10.0_dp) then
   ppy = 52.0_dp
else if (med <= 45.0_dp) then
   ppy = 12.0_dp
else if (med <= 135.0_dp) then
   ppy = 4.0_dp
else
   ppy = 1.0_dp
end if
end function infer_data_periods_per_year

! ---------------------------------------------------------------- rebalancing schedules

function set_rebalancing_on_given_index(given, schedule) result(flags)
! place scheduled dates on the given index: dates on the grid are flagged, dates off the
! grid are moved to the next available given date (set_rebalancing_timeindex_on_given_timeindex)
integer, intent(in) :: given(:), schedule(:)
logical, allocatable :: flags(:)
integer :: i, j
allocate (flags(size(given)))
flags = .false.
do i = 1, size(schedule)
   j = searchsorted_left(given, schedule(i))
   if (j <= size(given)) flags(j) = .true.
end do
end function set_rebalancing_on_given_index

function generate_rebalancing_indicators(dates, freq, include_start_date, include_end_date, &
   num_warmup_periods) result(flags)
! translation of qis.utils.dates.generate_rebalancing_indicators
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: freq
logical, intent(in), optional :: include_start_date, include_end_date
integer, intent(in), optional :: num_warmup_periods
logical, allocatable :: flags(:)
integer, allocatable :: schedule(:)
schedule = generate_dates_schedule(dates(1), dates(size(dates)), freq, &
   include_start_date, include_end_date)
flags = set_rebalancing_on_given_index(dates, schedule)
if (present(num_warmup_periods)) flags(1:min(num_warmup_periods, size(flags))) = .false.
end function generate_rebalancing_indicators

subroutine generate_sample_dates(start, end, freq, starts, ends, include_start_date, &
   include_end_date, overlap_years)
! consecutive windows [start_k, end_k] at freq; with overlap_years = n, rolling n-year windows
integer, intent(in) :: start, end
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: starts(:), ends(:)
logical, intent(in), optional :: include_start_date, include_end_date
integer, intent(in), optional :: overlap_years
integer, allocatable :: sched(:), st(:)
integer :: n, i
sched = generate_dates_schedule(start, end, freq, include_start_date, include_end_date)
n = size(sched)
if (.not. present(overlap_years)) then
   if (n < 2) then
      allocate (starts(0), ends(0))
   else
      starts = sched(1:n - 1)
      ends = sched(2:n)
   end if
else
   allocate (st(n))
   do i = 1, n
      st(i) = shift_date_by_years(sched(i), -overlap_years)
   end do
   starts = pack(st, st > start)
   ends = pack(sched, st > start)
end if
end subroutine generate_sample_dates

end module qis_dates
