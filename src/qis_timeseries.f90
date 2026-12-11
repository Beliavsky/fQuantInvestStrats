! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! A minimal DataFrame stand-in: a dated panel x(t, n) with column names, CSV input/output,
! and the calendar resampling of qis/utils/df_freq.py (df_asfreq) used by prices_at_freq.
module qis_timeseries
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: parse_date, date_str, generate_dates_schedule, infer_freq, &
   searchsorted_right
use qis_np_ops, only: ffill
implicit none
private
public :: tseries, read_csv, write_csv, df_asfreq, reindex_ffill, ts_new, ts_column, &
   ts_select_rows, print_table, write_matrix_csv

integer, parameter :: name_len = 64

type :: tseries
   integer, allocatable :: dates(:)            ! serial dates (days since 1970-01-01)
   real(dp), allocatable :: x(:, :)            ! values (dates x columns), NaN = missing
   character(len=name_len), allocatable :: names(:)
contains
   procedure :: nrows => ts_nrows
   procedure :: ncols => ts_ncols
end type tseries

contains

pure integer function ts_nrows(self)
class(tseries), intent(in) :: self
ts_nrows = size(self%dates)
end function ts_nrows

pure integer function ts_ncols(self)
class(tseries), intent(in) :: self
ts_ncols = size(self%x, 2)
end function ts_ncols

function ts_new(dates, x, names) result(ts)
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in), optional :: names(:)
type(tseries) :: ts
integer :: j
ts%dates = dates
ts%x = x
allocate (ts%names(size(x, 2)))
if (present(names)) then
   ts%names = names
else
   do j = 1, size(x, 2)
      write (ts%names(j), "('x',i0)") j
   end do
end if
end function ts_new

function ts_column(ts, j) result(c)
type(tseries), intent(in) :: ts
integer, intent(in) :: j
type(tseries) :: c
c = ts_new(ts%dates, ts%x(:, j:j), ts%names(j:j))
end function ts_column

function ts_select_rows(ts, mask) result(c)
type(tseries), intent(in) :: ts
logical, intent(in) :: mask(:)
type(tseries) :: c
integer :: j
c%dates = pack(ts%dates, mask)
allocate (c%x(size(c%dates), size(ts%x, 2)))
do j = 1, size(ts%x, 2)
   c%x(:, j) = pack(ts%x(:, j), mask)
end do
c%names = ts%names
end function ts_select_rows

! ------------------------------------------------------------ CSV

function read_csv(filename) result(ts)
! read a CSV whose first column is a date and whose header row names the columns;
! empty fields and 'nan' / 'NaN' / 'NA' are missing values
character(len=*), intent(in) :: filename
type(tseries) :: ts
integer :: iu, ios, nrows, ncols, i, j
character(len=:), allocatable :: line
character(len=name_len), allocatable :: fields(:)
open (newunit=iu, file=filename, status='old', action='read', iostat=ios)
if (ios /= 0) call qis_error("read_csv: cannot open "//trim(filename))
call read_line(iu, line, ios)
call split_csv(line, fields)
ncols = size(fields) - 1
allocate (ts%names(ncols))
ts%names = fields(2:)
nrows = 0
do
   call read_line(iu, line, ios)
   if (ios /= 0) exit
   if (len_trim(line) > 0) nrows = nrows + 1
end do
rewind (iu)
call read_line(iu, line, ios)
allocate (ts%dates(nrows), ts%x(nrows, ncols))
i = 0
do
   call read_line(iu, line, ios)
   if (ios /= 0) exit
   if (len_trim(line) == 0) cycle
   i = i + 1
   call split_csv(line, fields)
   ts%dates(i) = parse_date(fields(1))
   do j = 1, ncols
      if (j + 1 > size(fields)) then
         ts%x(i, j) = nan()
      else
         ts%x(i, j) = to_real(fields(j + 1))
      end if
   end do
end do
close (iu)
end function read_csv

real(dp) function to_real(s) result(x)
character(len=*), intent(in) :: s
integer :: ios
character(len=:), allocatable :: t
t = trim(adjustl(s))
if (len(t) == 0 .or. t == 'nan' .or. t == 'NaN' .or. t == 'NA' .or. t == '<NA>' &
    .or. t == 'NAN') then
   x = nan()
   return
end if
read (t, *, iostat=ios) x
if (ios /= 0) x = nan()
end function to_real

subroutine read_line(iu, line, ios)
integer, intent(in) :: iu
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: ios
character(len=1024) :: buf
integer :: sz
line = ''
do
   read (iu, "(a)", advance='no', iostat=ios, size=sz) buf
   line = line//buf(1:sz)
   if (is_iostat_eor(ios)) then
      ios = 0
      exit
   end if
   if (ios /= 0) exit
end do
! strip a trailing carriage return from Windows files
if (len(line) > 0) then
   if (line(len(line):len(line)) == achar(13)) line = line(1:len(line) - 1)
end if
end subroutine read_line

subroutine split_csv(line, fields)
character(len=*), intent(in) :: line
character(len=name_len), allocatable, intent(out) :: fields(:)
integer :: n, i, start
n = 1
do i = 1, len(line)
   if (line(i:i) == ',') n = n + 1
end do
allocate (fields(n))
n = 0
start = 1
do i = 1, len(line) + 1
   if (i > len(line)) then
      n = n + 1
      fields(n) = line(start:)
   else if (line(i:i) == ',') then
      n = n + 1
      fields(n) = line(start:i - 1)
      start = i + 1
   end if
end do
end subroutine split_csv

subroutine write_csv(ts, filename, fmt)
type(tseries), intent(in) :: ts
character(len=*), intent(in) :: filename
character(len=*), intent(in), optional :: fmt
integer :: iu, i, j
character(len=40) :: buf
character(len=:), allocatable :: f
f = '(es24.16e3)'
if (present(fmt)) f = fmt
open (newunit=iu, file=filename, status='replace', action='write')
write (iu, "(a)", advance='no') 'date'
do j = 1, size(ts%names)
   write (iu, "(',',a)", advance='no') trim(ts%names(j))
end do
write (iu, *)
do i = 1, size(ts%dates)
   write (iu, "(a)", advance='no') date_str(ts%dates(i))
   do j = 1, size(ts%x, 2)
      if (is_nan(ts%x(i, j))) then
         write (iu, "(',')", advance='no')
      else
         write (buf, f) ts%x(i, j)
         write (iu, "(',',a)", advance='no') trim(adjustl(buf))
      end if
   end do
   write (iu, *)
end do
close (iu)
end subroutine write_csv

subroutine write_matrix_csv(x, row_names, col_names, filename)
! write a labelled table (e.g. a performance table: assets x statistics)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: row_names(:), col_names(:), filename
integer :: iu, i, j
character(len=40) :: buf
open (newunit=iu, file=filename, status='replace', action='write')
write (iu, "(a)", advance='no') ''
do j = 1, size(col_names)
   write (iu, "(',',a)", advance='no') trim(col_names(j))
end do
write (iu, *)
do i = 1, size(x, 1)
   write (iu, "(a)", advance='no') trim(row_names(i))
   do j = 1, size(x, 2)
      if (is_nan(x(i, j))) then
         write (iu, "(',')", advance='no')
      else
         write (buf, "(es24.16e3)") x(i, j)
         write (iu, "(',',a)", advance='no') trim(adjustl(buf))
      end if
   end do
   write (iu, *)
end do
close (iu)
end subroutine write_matrix_csv

subroutine print_table(x, row_names, col_names, unit, fmt)
! pretty-print a labelled table to the terminal (columns 14 characters wide)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: row_names(:), col_names(:)
integer, intent(in), optional :: unit
character(len=*), intent(in), optional :: fmt
integer :: u, i, j, w, w2
character(len=:), allocatable :: f
character(len=14) :: cell
u = 6
if (present(unit)) u = unit
f = '(f14.4)'
if (present(fmt)) f = fmt
w = 12
do i = 1, size(row_names)
   w = max(w, len_trim(row_names(i)))
end do
write (u, "(a)", advance='no') repeat(' ', w)
do j = 1, size(col_names)
   w2 = min(13, len_trim(col_names(j)))
   cell = repeat(' ', 14 - w2)//col_names(j)(1:w2)
   write (u, "(a14)", advance='no') cell
end do
write (u, *)
do i = 1, size(x, 1)
   write (u, "(a)", advance='no') row_names(i)(1:len_trim(row_names(i)))// &
      repeat(' ', w - len_trim(row_names(i)))
   do j = 1, size(x, 2)
      if (is_nan(x(i, j))) then
         write (u, "(a14)", advance='no') 'NaN'
      else
         write (cell, f) x(i, j)
         write (u, "(a14)", advance='no') adjustr(cell)
      end if
   end do
   write (u, *)
end do
end subroutine print_table

! ------------------------------------------------------------ resampling

function reindex_ffill(dates, x, new_dates) result(y)
! DataFrame.reindex(new_dates, method='ffill'): value at the last date <= each new date
integer, intent(in) :: dates(:), new_dates(:)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(new_dates), size(x, 2))
integer :: i, j, kidx(size(new_dates))
real(dp) :: qnan
! source rows first, then a column-by-column copy (contiguous in column-major storage)
do i = 1, size(new_dates)
   kidx(i) = searchsorted_right(dates, new_dates(i))
end do
qnan = nan()
do j = 1, size(x, 2)
   do i = 1, size(new_dates)
      if (kidx(i) >= 1) then
         y(i, j) = x(kidx(i), j)
      else
         y(i, j) = qnan
      end if
   end do
end do
end function reindex_ffill

function df_asfreq(ts, freq, include_start_date, include_end_date, ffill_nans) result(out)
! translation of qis.utils.df_freq.df_asfreq: sample a panel on completed calendar boundaries
! at freq. An input already at freq is returned unchanged (missing values kept).
type(tseries), intent(in) :: ts
character(len=*), intent(in) :: freq
logical, intent(in), optional :: include_start_date, include_end_date, ffill_nans
type(tseries) :: out
integer, allocatable :: sched(:)
real(dp), allocatable :: filled(:, :)
logical :: do_fill
character(len=:), allocatable :: inferred
do_fill = .true.
if (present(ffill_nans)) do_fill = ffill_nans
if (len_trim(freq) == 0 .or. size(ts%dates) == 0) then
   out = ts
   return
end if
if (size(ts%dates) >= 3) then
   inferred = infer_freq(ts%dates)
   if (inferred == trim(freq)) then
      out = ts
      return
   end if
end if
if (do_fill) then
   filled = ffill(ts%x)
else
   filled = ts%x
end if
sched = generate_dates_schedule(ts%dates(1), ts%dates(size(ts%dates)), freq, &
   include_start_date, include_end_date)
out%names = ts%names
out%dates = sched
out%x = reindex_ffill(ts%dates, filled, sched)
if (do_fill) out%x = ffill(out%x)
end function df_asfreq

end module qis_timeseries
