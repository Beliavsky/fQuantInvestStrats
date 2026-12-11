! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the numeric functions of qis/plots/derived/returns_heatmap.py: periodic returns
! with partial first and last periods (compute_periodic_returns) and the calendar-year by
! month / quarter return table with a YTD column (compute_periodic_returns_table).
module qis_periodic_returns
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_dates, only: date_to_ymd
use qis_np_ops, only: ffill, bfill
use qis_timeseries, only: tseries, ts_new
use qis_returns, only: to_returns, compute_total_return
implicit none
private
public :: compute_periodic_returns, compute_periodic_returns_table

contains

subroutine compute_periodic_returns(prices, out_dates, returns, total, freq)
! compute_periodic_returns: returns at freq including the partial first and last periods;
! total holds the add_total row (to_total_returns of each column with two or more prices)
type(tseries), intent(in) :: prices
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: returns(:, :), total(:)
character(len=*), intent(in), optional :: freq
type(tseries) :: p, r
logical :: support(size(prices%x, 2))
real(dp), allocatable :: t(:)
character(len=:), allocatable :: f
integer :: j
f = 'ME'
if (present(freq)) f = freq
do j = 1, size(prices%x, 2)
   support(j) = count(.not. is_nan(prices%x(:, j))) >= 2
end do
p = prices
p%x = ffill(prices%x)
r = to_returns(p, freq=f, include_start_date=.true., include_end_date=.true., &
   ffill_nans=.false., drop_first=.true.)
do j = 1, size(prices%x, 2)
   if (.not. support(j)) r%x(:, j) = nan()
end do
out_dates = r%dates
returns = r%x
allocate (total(size(prices%x, 2)))
total = nan()
do j = 1, size(prices%x, 2)
   if (support(j)) then
      t = compute_total_return(p%dates, bfill(p%x(:, j:j)))
      total(j) = t(1)
   end if
end do
end subroutine compute_periodic_returns

subroutine compute_periodic_returns_table(dates, prices, years, table, column_period, &
   is_add_annual_column)
! compute_periodic_returns_table with heatmap_freq='YE': one row per calendar year, columns
! Jan..Dec (column_period='ME') or Q1..Q4 ('QE'), plus the YTD column when requested
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:)
integer, allocatable, intent(out) :: years(:)
real(dp), allocatable, intent(out) :: table(:, :)
character(len=*), intent(in), optional :: column_period
logical, intent(in), optional :: is_add_annual_column
type(tseries) :: p, r, ry
character(len=:), allocatable :: cp
integer :: ncol, i, y, m, d, k, y0, y1, c
logical :: add_ytd
cp = 'ME'
if (present(column_period)) cp = column_period
add_ytd = .true.
if (present(is_add_annual_column)) add_ytd = is_add_annual_column
if (cp == 'ME') then
   ncol = 12
else if (cp == 'QE') then
   ncol = 4
else
   call qis_error('compute_periodic_returns_table: column_period must be ME or QE')
end if
p = ts_new(dates, reshape(prices, [size(prices), 1]))
r = to_returns(p, freq=cp, include_start_date=.true., include_end_date=.true., drop_first=.true.)
call date_to_ymd(r%dates(1), y0, m, d)
call date_to_ymd(r%dates(size(r%dates)), y1, m, d)
years = [(y, y=y0, y1)]
allocate (table(size(years), ncol + merge(1, 0, add_ytd)))
table = nan()
do i = 1, size(r%dates)
   call date_to_ymd(r%dates(i), y, m, d)
   if (cp == 'ME') then
      c = m
   else
      c = (m - 1)/3 + 1
   end if
   table(y - y0 + 1, c) = r%x(i, 1)
end do
if (add_ytd) then
   ry = to_returns(p, freq='YE', include_start_date=.true., include_end_date=.true., &
      drop_first=.true.)
   do k = 1, size(ry%dates)
      call date_to_ymd(ry%dates(k), y, m, d)
      if (y >= y0 .and. y <= y1) table(y - y0 + 1, ncol + 1) = ry%x(k, 1)
   end do
end if
end subroutine compute_periodic_returns_table

end module qis_periodic_returns
