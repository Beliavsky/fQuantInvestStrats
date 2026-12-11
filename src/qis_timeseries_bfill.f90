! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/timeseries_bfill.py: Brownian-bridge interpolation of infrequently
! reported returns onto a frequent pivot grid, backfilling a newer history with an older
! provider (bfill_timeseries) and appending histories (append_time_series).
module qis_timeseries_bfill
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: searchsorted_right, searchsorted_left, infer_freq, date_range
use qis_np_ops, only: ffill, first_nonnan_index, last_nonnan_index, last_nonnan_values
use qis_returns, only: to_returns_arr, returns_to_nav, RT_RELATIVE
implicit none
private
public :: interpolate_infrequent_returns, bfill_timeseries, append_time_series, &
   df_ffill_negatives, FILL_NONE, FILL_TO_ZERO, FILL_FFILL

integer, parameter :: FILL_NONE = 0, FILL_TO_ZERO = 1, FILL_FFILL = 2

contains

pure function df_ffill_negatives(x) result(y)
! qis.utils.df_ops.df_ffill_negatives: non-positive prices are replaced by the last positive
! price; missing values stay missing
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(x, 1), size(x, 2))
y = merge(x, nan(), x > 0.0_dp)
y = ffill(y)
where (is_nan(x)) y = nan()
end function df_ffill_negatives

function interpolate_infrequent_returns(report_dates, infrequent_returns, pivot_dates, &
   pivot_returns, span, is_to_log_returns, vol_adjustment) result(increments)
! interpolate_infrequent_returns: Brownian bridge between reports with increments timed by the
! pivot returns; output on the pivot grid (NaN up to the first placed report and after the last)
integer, intent(in) :: report_dates(:), pivot_dates(:)
real(dp), intent(in) :: infrequent_returns(:), pivot_returns(:)
integer, intent(in), optional :: span
logical, intent(in), optional :: is_to_log_returns
real(dp), intent(in), optional :: vol_adjustment
real(dp) :: increments(size(pivot_dates))
real(dp) :: log_levels(size(report_dates)), lam, ppv, interval_return, variance, ss, va, m
real(dp), allocatable :: dev(:), seg(:)
logical, allocatable :: obs(:)
integer :: anchors(size(report_dates) + 1), na, i, pos, s, e, np, sp
real(dp) :: levels(size(report_dates) + 1)
logical :: is_log
if (any(is_nan(infrequent_returns))) call qis_error('infrequent_returns contains nans')
sp = 12
if (present(span)) sp = span
is_log = .false.
if (present(is_to_log_returns)) is_log = is_to_log_returns
va = 1.0_dp
if (present(vol_adjustment)) va = vol_adjustment
if (is_log) then
   log_levels(1) = infrequent_returns(1)
else
   log_levels(1) = log(1.0_dp + infrequent_returns(1))
end if
do i = 2, size(report_dates)
   if (is_log) then
      log_levels(i) = log_levels(i - 1) + infrequent_returns(i)
   else
      log_levels(i) = log_levels(i - 1) + log(1.0_dp + infrequent_returns(i))
   end if
end do
na = 0
do i = 1, size(report_dates)
   pos = searchsorted_right(pivot_dates, report_dates(i))   ! 0 = before the pivot grid
   if (pos < 1) then
      if (na > 0) then
         anchors(na) = 0; levels(na) = log_levels(i)
      else
         na = 1; anchors(1) = 0; levels(1) = log_levels(i)
      end if
   else if (na == 0) then
      na = 1; anchors(1) = pos; levels(1) = log_levels(i)
   else if (pos > anchors(na)) then
      na = na + 1; anchors(na) = pos; levels(na) = log_levels(i)
   end if
end do
increments = nan()
lam = 1.0_dp - 2.0_dp/(sp + 1.0_dp)
ppv = nan()
do i = 1, na - 1
   s = anchors(i); e = anchors(i + 1)
   np = e - s
   interval_return = levels(i + 1) - levels(i)
   variance = interval_return**2/np
   if (is_nan(ppv)) then
      ppv = variance
   else
      ppv = lam*ppv + (1.0_dp - lam)*variance
   end if
   seg = pivot_returns(s + 1:e)
   obs = is_finite(seg)
   allocate (dev(np))
   dev = 0.0_dp
   if (any(obs)) then
      m = sum(seg, mask=obs)/count(obs)
      where (obs) dev = seg - m
   end if
   ss = sum(dev**2)
   if (np > 1 .and. ss > 0.0_dp) then
      dev = dev*sqrt((np - 1)/ss)
   else
      dev = 0.0_dp
   end if
   increments(s + 1:e) = interval_return/np + va*sqrt(ppv)*dev
   deallocate (dev)
end do
if (.not. is_log) increments = exp(increments) - 1.0_dp
end function interpolate_infrequent_returns

subroutine bfill_timeseries(newer_dates, newer, older_dates, older, out_dates, out, freq, &
   fill_method, is_prices)
! bfill_timeseries: extend the newer history backward with the older provider's history,
! column by column (column j of older matches column j of newer); output on the freq grid
integer, intent(in) :: newer_dates(:), older_dates(:)
real(dp), intent(in) :: newer(:, :), older(:, :)
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: out(:, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: fill_method
logical, intent(in), optional :: is_prices
integer, allocatable :: idx(:)
real(dp), allocatable :: nw(:, :), od(:, :), res(:, :), terminal(:), tv_old(:), tmp(:, :), &
   po(:, :), pn(:, :)
logical, allocatable :: present_row(:), fallback(:), colmask(:)
real(dp), allocatable :: col(:)
character(len=:), allocatable :: f
integer :: n, k, j, i, fm, os, ns, start
logical :: prices
f = 'B'
if (present(freq)) f = freq
fm = FILL_NONE
if (present(fill_method)) fm = fill_method
prices = .false.
if (present(is_prices)) prices = is_prices
k = size(newer, 2)
! union provider index
idx = union_sorted(newer_dates, older_dates)
n = size(idx)
nw = on_grid(newer_dates, newer, idx)
od = on_grid(older_dates, older, idx)
allocate (fallback(k))
fallback = .false.
if (prices) then
   nw = df_ffill_negatives(nw)
   od = df_ffill_negatives(od)
   do j = 1, k
      fallback(j) = all(is_nan(nw(:, j))) .and. any(.not. is_nan(od(:, j)))
   end do
   terminal = last_nonnan_values(nw)
   tv_old = last_nonnan_values(od)
   where (is_nan(terminal)) terminal = tv_old
   ! to_returns on each provider's own grid (prices are forward filled first)
   tmp = returns_on_own_grid(newer_dates, nw, idx)
   od = returns_on_own_grid(older_dates, od, idx)
   ! anchors: first observed price of a provider gives a zero return, unless (for the newer)
   ! an earlier older return already anchors it
   po = on_grid(older_dates, df_ffill_negatives(older), idx)
   pn = on_grid(newer_dates, df_ffill_negatives(newer), idx)
   do j = 1, k
      i = first_nonnan_index(po(:, j))
      if (i > 0) od(i, j) = 0.0_dp
   end do
   do j = 1, k
      i = first_nonnan_index(pn(:, j))
      if (i > 0) then
         if (.not. any(.not. is_nan(od(1:i, j)))) tmp(i, j) = 0.0_dp
      end if
   end do
   nw = tmp
end if
allocate (res(n, k), present_row(n), colmask(n))
res = nan()
present_row = .false.
do j = 1, k
   colmask = .false.
   if (all(is_nan(nw(:, j)))) then
      res(:, j) = od(:, j)
      call mark(older_dates, 1, n)
   else
      os = first_nonnan_index(od(:, j))
      if (os == 0) os = n   ! all-NaN column: pandas returns the last index
      ns = first_nonnan_index(nw(:, j))
      if (idx(os) < idx(ns)) then
         res(1:ns - 1, j) = od(1:ns - 1, j)
         res(ns:, j) = nw(ns:, j)
         call mark(older_dates, 1, ns - 1)
         call mark(newer_dates, ns, n)
      else
         res(:, j) = nw(:, j)
         call mark(newer_dates, 1, n)
      end if
   end if
   present_row = present_row .or. colmask
   if (fm /= FILL_NONE .and. prices) then
      ! the fill runs over this column's own rows only
      col = pack(res(:, j), colmask)
      start = first_nonnan_index(col)
      if (start > 0) call fill_from(col(start:))
      res(:, j) = unpack(col, colmask, res(:, j))
   end if
end do
if (prices) then
   res = returns_to_nav(res, init_period=-1, terminal_value=terminal)
   do j = 1, k
      if (fallback(j)) then
         tmp = ffill(res(:, j:j))
         res(:, j) = tmp(:, 1)
      end if
   end do
   present_row = .true.
end if
out_dates = pack(idx, present_row)
allocate (out(size(out_dates), k))
do j = 1, k
   out(:, j) = pack(res(:, j), present_row)
end do
if (infer_freq(out_dates) /= f) then
   idx = date_range(out_dates(1), out_dates(size(out_dates)), f)
   if (prices) then
      tmp = ffill(as_of(out_dates, out, idx))
   else
      tmp = on_grid(out_dates, out, idx)
   end if
   out_dates = idx
   out = tmp
end if
if (fm /= FILL_NONE .and. .not. prices) then
   do j = 1, k
      start = first_nonnan_index(out(:, j))
      if (start > 0) call fill_from(out(start:, j))
   end do
end if
contains
subroutine mark(dates, i0, i1)
   integer, intent(in) :: dates(:), i0, i1
   integer :: ii
   do ii = i0, i1
      if (in_set(dates, idx(ii))) colmask(ii) = .true.
   end do
end subroutine mark
subroutine fill_from(v)
   real(dp), intent(inout) :: v(:)
   integer :: ii
   do ii = 1, size(v)
      if (is_nan(v(ii))) then
         if (fm == FILL_TO_ZERO) then
            v(ii) = 0.0_dp
         else if (ii > 1) then
            v(ii) = v(ii - 1)
         end if
      end if
   end do
end subroutine fill_from
end subroutine bfill_timeseries

function returns_on_own_grid(dates, x_on_union, idx) result(r)
! relative returns computed on a provider's own dates (forward filled), placed on the union grid
integer, intent(in) :: dates(:), idx(:)
real(dp), intent(in) :: x_on_union(:, :)
real(dp) :: r(size(idx), size(x_on_union, 2))
real(dp), allocatable :: own(:, :), ro(:, :)
integer :: i, k
allocate (own(size(dates), size(x_on_union, 2)))
do i = 1, size(dates)
   k = searchsorted_left(idx, dates(i))
   own(i, :) = x_on_union(k, :)
end do
own = ffill(own)
ro = to_returns_arr(own, RT_RELATIVE)
r = on_grid(dates, ro, idx)
end function returns_on_own_grid

pure logical function in_set(sorted, v)
integer, intent(in) :: sorted(:), v
integer :: k
k = searchsorted_left(sorted, v)
in_set = .false.
if (k <= size(sorted)) in_set = sorted(k) == v
end function in_set

function union_sorted(a, b) result(u)
integer, intent(in) :: a(:), b(:)
integer, allocatable :: u(:)
integer :: i, j, n
allocate (u(size(a) + size(b)))
i = 1; j = 1; n = 0
do while (i <= size(a) .or. j <= size(b))
   n = n + 1
   if (j > size(b)) then
      u(n) = a(i); i = i + 1
   else if (i > size(a)) then
      u(n) = b(j); j = j + 1
   else if (a(i) < b(j)) then
      u(n) = a(i); i = i + 1
   else if (b(j) < a(i)) then
      u(n) = b(j); j = j + 1
   else
      u(n) = a(i); i = i + 1; j = j + 1
   end if
end do
u = u(1:n)
end function union_sorted

function on_grid(dates, x, grid) result(y)
! exact-date reindex of x onto grid (NaN where the date is absent)
integer, intent(in) :: dates(:), grid(:)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(grid), size(x, 2))
integer :: i, k
y = nan()
do i = 1, size(grid)
   k = searchsorted_left(dates, grid(i))
   if (k <= size(dates)) then
      if (dates(k) == grid(i)) y(i, :) = x(k, :)
   end if
end do
end function on_grid

function as_of(dates, x, grid) result(y)
! reindex(method='ffill')
integer, intent(in) :: dates(:), grid(:)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(grid), size(x, 2))
integer :: i, k
do i = 1, size(grid)
   k = searchsorted_right(dates, grid(i))
   if (k >= 1) then
      y(i, :) = x(k, :)
   else
      y(i, :) = nan()
   end if
end do
end function as_of

subroutine append_time_series(newer_dates, newer, older_dates, older, out_dates, out, diff, &
   check_columns)
! append_time_series: older history before the newer data, newer values win on shared dates;
! diff holds the mean absolute overlap difference of the check_columns
integer, intent(in) :: newer_dates(:), older_dates(:)
real(dp), intent(in) :: newer(:, :), older(:, :)
integer, allocatable, intent(out) :: out_dates(:)
real(dp), allocatable, intent(out) :: out(:, :)
real(dp), allocatable, intent(out), optional :: diff(:)
integer, intent(in), optional :: check_columns(:)
integer :: t0, t1, k, i0, i1, j0, j1, c
real(dp) :: s
integer :: cnt
if (size(older_dates) == 0) then
   out_dates = newer_dates; out = newer
   return
end if
if (size(newer_dates) == 0) then
   out_dates = older_dates; out = older
   return
end if
if (older_dates(1) >= newer_dates(1)) then
   out_dates = newer_dates; out = newer
else if (older_dates(size(older_dates)) >= newer_dates(1)) then
   t0 = newer_dates(1)
   t1 = older_dates(size(older_dates))
   if (present(diff) .and. present(check_columns)) then
      allocate (diff(size(check_columns)))
      i0 = searchsorted_left(older_dates, t0); i1 = searchsorted_right(older_dates, t1)
      j0 = searchsorted_left(newer_dates, t0); j1 = searchsorted_right(newer_dates, t1)
      do c = 1, size(check_columns)
         s = 0.0_dp; cnt = 0
         do k = i0, i1
            ! align on dates
            j0 = searchsorted_left(newer_dates, older_dates(k))
            if (j0 <= size(newer_dates)) then
               if (newer_dates(j0) == older_dates(k)) then
                  if (.not. (is_nan(older(k, check_columns(c))) .or. &
                             is_nan(newer(j0, check_columns(c))))) then
                     s = s + abs(older(k, check_columns(c)) - newer(j0, check_columns(c)))
                     cnt = cnt + 1
                  end if
               end if
            end if
         end do
         if (cnt > 0) then
            diff(c) = s/cnt
         else
            diff(c) = nan()
         end if
      end do
   end if
   ! older rows up to and including t0, then newer (newer wins duplicates: keep='last')
   k = searchsorted_right(older_dates, t0)
   if (k >= 1) then
      if (older_dates(k) == t0) k = k - 1
   end if
   out_dates = [older_dates(1:k), newer_dates]
   call stack_rows(older(1:k, :), newer, out)
else
   out_dates = [older_dates, newer_dates]
   call stack_rows(older, newer, out)
end if
contains
subroutine stack_rows(a, b, c)
   real(dp), intent(in) :: a(:, :), b(:, :)
   real(dp), allocatable, intent(out) :: c(:, :)
   allocate (c(size(a, 1) + size(b, 1), size(b, 2)))
   if (size(a, 1) > 0) c(1:size(a, 1), :) = a
   c(size(a, 1) + 1:, :) = b
end subroutine stack_rows
end subroutine append_time_series

end module qis_timeseries_bfill
