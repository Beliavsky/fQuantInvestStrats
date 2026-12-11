! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! A dependency-free counterpart of the core of qis/plots (matplotlib is not available in
! Fortran): each routine writes a standalone SVG file viewable in any browser.
!   plot_time_series   <- qis/plots/time_series.py plot_time_series
!   plot_prices        <- qis/plots/derived/prices.py plot_prices (navs rebased to 1, with
!                         P.a. return / vol / Sharpe legend labels)
!   plot_rolling_drawdowns <- qis/plots/derived/drawdowns.py plot_rolling_drawdowns
!   plot_bars          <- qis/plots/bars.py plot_bars (grouped bars)
!   plot_heatmap       <- qis/plots/heatmap.py plot_heatmap (also used for the returns heatmap of
!                         qis/plots/derived/returns_heatmap.py and correlation matrices)
!   plot_scatter       <- qis/plots/scatter.py plot_scatter (with OLS fit line)
!   plot_histogram     <- qis/plots/histogram.py plot_histogram
module qis_plots
use qis_kinds, only: dp, nan, is_nan, is_finite
use qis_dates, only: date_str, date_to_ymd
use qis_returns, only: compute_pa_return
use qis_np_ops, only: nanstd, nanmean, first_nonnan_values
use qis_perf_stats, only: compute_rolling_drawdowns
implicit none
private
public :: plot_time_series, plot_prices, plot_rolling_drawdowns, plot_bars, plot_heatmap, &
   plot_scatter, plot_histogram

integer, parameter :: w_svg = 900, h_svg = 520, ml = 80, mr = 200, mt = 50, mb = 60
character(len=7), parameter :: palette(10) = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', &
   '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']

contains

! ------------------------------------------------------------ svg helpers

function r2s(x, fmt) result(s)
real(dp), intent(in) :: x
character(len=*), intent(in), optional :: fmt
character(len=:), allocatable :: s
character(len=40) :: buf
if (present(fmt)) then
   write (buf, fmt) x
else
   write (buf, "(f0.2)") x
end if
s = trim(adjustl(buf))
! leading zero as in '0.9' / '-0.9' (Fortran f0.d omits it)
if (len(s) >= 1) then
   if (s(1:1) == '.') s = '0'//s
end if
if (len(s) >= 2) then
   if (s(1:2) == '-.') s = '-0'//s(2:)
end if
if (s == '-0' .or. s == '-0.0' .or. s == '-0.00') s = s(2:)
end function r2s

function i2s(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: buf
write (buf, "(i0)") i
s = trim(buf)
end function i2s

function esc(s) result(e)
! XML escape
character(len=*), intent(in) :: s
character(len=:), allocatable :: e
integer :: i
e = ''
do i = 1, len_trim(s)
   select case (s(i:i))
   case ('<'); e = e//'&lt;'
   case ('>'); e = e//'&gt;'
   case ('&'); e = e//'&amp;'
   case default; e = e//s(i:i)
   end select
end do
end function esc

subroutine svg_open(iu, file, title, width, height)
integer, intent(out) :: iu
character(len=*), intent(in) :: file, title
integer, intent(in), optional :: width, height
integer :: w, h
w = w_svg; h = h_svg
if (present(width)) w = width
if (present(height)) h = height
open (newunit=iu, file=file, status='replace', action='write')
write (iu, '(a)') '<svg xmlns="http://www.w3.org/2000/svg" width="'//i2s(w)//'" height="'// &
   i2s(h)//'" font-family="sans-serif" font-size="12">'
write (iu, '(a)') '<rect width="100%" height="100%" fill="white"/>'
write (iu, '(a)') '<text x="'//i2s(w/2)//'" y="25" text-anchor="middle" font-size="16">'// &
   esc(title)//'</text>'
end subroutine svg_open

subroutine svg_close(iu)
integer, intent(in) :: iu
write (iu, '(a)') '</svg>'
close (iu)
end subroutine svg_close

subroutine nice_range(lo, hi, tlo, thi, step)
! rounded axis limits and tick step
real(dp), intent(in) :: lo, hi
real(dp), intent(out) :: tlo, thi, step
real(dp) :: span, mag, f
span = hi - lo
if (span <= 0.0_dp) span = max(abs(hi), 1.0_dp)
mag = 10.0_dp**floor(log10(span/5.0_dp))
f = span/5.0_dp/mag
if (f < 1.5_dp) then
   step = mag
else if (f < 3.5_dp) then
   step = 2.0_dp*mag
else if (f < 7.5_dp) then
   step = 5.0_dp*mag
else
   step = 10.0_dp*mag
end if
tlo = floor(lo/step)*step
thi = ceiling(hi/step)*step
if (thi <= tlo) thi = tlo + step
end subroutine nice_range

subroutine y_axis(iu, ylo, yhi, step, pw, ph, fmt)
integer, intent(in) :: iu, pw, ph
real(dp), intent(in) :: ylo, yhi, step
character(len=*), intent(in), optional :: fmt
real(dp) :: y
integer :: py
y = ylo
do while (y <= yhi + 1.0e-9_dp*step)
   py = mt + nint(ph*(yhi - y)/(yhi - ylo))
   write (iu, '(a)') '<line x1="'//i2s(ml)//'" y1="'//i2s(py)//'" x2="'//i2s(ml + pw)//'" y2="'// &
      i2s(py)//'" stroke="#dddddd"/>'
   write (iu, '(a)') '<text x="'//i2s(ml - 6)//'" y="'//i2s(py + 4)//'" text-anchor="end">'// &
      r2s(y, fmt)//'</text>'
   y = y + step
end do
write (iu, '(a)') '<rect x="'//i2s(ml)//'" y="'//i2s(mt)//'" width="'//i2s(pw)//'" height="'// &
   i2s(ph)//'" fill="none" stroke="black"/>'
end subroutine y_axis

subroutine legend(iu, names, x0)
integer, intent(in) :: iu, x0
character(len=*), intent(in) :: names(:)
integer :: j
do j = 1, size(names)
   write (iu, '(a)') '<rect x="'//i2s(x0)//'" y="'//i2s(mt + 18*(j - 1))// &
      '" width="12" height="12" fill="'//palette(mod(j - 1, 10) + 1)//'"/>'
   write (iu, '(a)') '<text x="'//i2s(x0 + 18)//'" y="'//i2s(mt + 18*(j - 1) + 11)//'">'// &
      esc(names(j))//'</text>'
end do
end subroutine legend

! ------------------------------------------------------------ plots

subroutine plot_time_series(file, dates, x, names, title, ylabel, fmt)
! plot_time_series: one line per column, NaN gaps break the line, yearly date ticks
character(len=*), intent(in) :: file
integer, intent(in) :: dates(:)
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: names(:)
character(len=*), intent(in), optional :: title, ylabel, fmt
integer :: iu, pw, ph, i, j, px, py, y, m, d, ylast
real(dp) :: lo, hi, ylo, yhi, step
character(len=:), allocatable :: path
logical :: pen
pw = w_svg - ml - mr; ph = h_svg - mt - mb
call svg_open(iu, file, opt(title, ''), ml + pw + 40 + 7*maxval(len_trim(names)))
lo = minval(x, mask=is_finite(x)); hi = maxval(x, mask=is_finite(x))
call nice_range(lo, hi, ylo, yhi, step)
call y_axis(iu, ylo, yhi, step, pw, ph, fmt)
ylast = -huge(1)
do i = 1, size(dates)
   call date_to_ymd(dates(i), y, m, d)
   if (y /= ylast) then
      px = xpos(i)
      if (i > 1) write (iu, '(a)') '<text x="'//i2s(px)//'" y="'//i2s(mt + ph + 18)// &
         '" text-anchor="middle">'//i2s(y)//'</text>'
      ylast = y
   end if
end do
do j = 1, size(x, 2)
   path = ''
   pen = .false.
   do i = 1, size(dates)
      if (.not. is_finite(x(i, j))) then
         pen = .false.
         cycle
      end if
      px = xpos(i)
      py = mt + nint(ph*(yhi - x(i, j))/(yhi - ylo))
      if (pen) then
         path = path//' L'//i2s(px)//' '//i2s(py)
      else
         path = path//' M'//i2s(px)//' '//i2s(py)
         pen = .true.
      end if
   end do
   write (iu, '(a)') '<path d="'//path//'" fill="none" stroke="'//palette(mod(j - 1, 10) + 1)// &
      '" stroke-width="1.2"/>'
end do
call legend(iu, names, ml + pw + 15)
if (present(ylabel)) write (iu, '(a)') '<text x="15" y="'//i2s(mt + ph/2)// &
   '" transform="rotate(-90 15 '//i2s(mt + ph/2)//')" text-anchor="middle">'//esc(ylabel)//'</text>'
write (iu, '(a)') '<text x="'//i2s(ml)//'" y="'//i2s(h_svg - 10)//'">'//date_str(dates(1))// &
   ' to '//date_str(dates(size(dates)))//'</text>'
call svg_close(iu)
contains
integer function xpos(ii)
   integer, intent(in) :: ii
   xpos = ml + nint(pw*real(dates(ii) - dates(1), dp)/max(1, dates(size(dates)) - dates(1)))
end function xpos
end subroutine plot_time_series

subroutine plot_prices(file, dates, prices, names, title, af)
! plot_prices: navs rebased to one at each column's first price; legend labels carry the
! p.a. return, annualised vol of log returns (af periods per year) and their ratio
character(len=*), intent(in) :: file
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :), af
character(len=*), intent(in) :: names(:)
character(len=*), intent(in), optional :: title
real(dp) :: nav(size(prices, 1), size(prices, 2)), p0(size(prices, 2)), pa(1), vol
real(dp), allocatable :: lr(:)
character(len=96) :: labels(size(prices, 2))
logical, allocatable :: ok(:)
integer :: j, n
p0 = first_nonnan_values(prices)
do j = 1, size(prices, 2)
   nav(:, j) = prices(:, j)/p0(j)
   ok = is_finite(prices(:, j))
   n = count(ok)
   pa = compute_pa_return(pack(dates, ok), reshape(pack(prices(:, j), ok), [n, 1]))
   lr = log(pack(prices(:, j), ok))
   lr = lr(2:) - lr(:n - 1)
   vol = nanstd(lr, 1)*sqrt(af)
   labels(j) = trim(names(j))//': p.a.='//r2s(100*pa(1), '(f0.1)')//'%, vol='// &
      r2s(100*vol, '(f0.1)')//'%, Sharpe='//r2s(pa(1)/vol)
end do
call plot_time_series(file, dates, nav, labels, opt(title, 'NAVs'), ylabel='NAV', fmt='(f0.2)')
end subroutine plot_prices

subroutine plot_rolling_drawdowns(file, dates, prices, names, title)
! plot_rolling_drawdowns: running drawdowns in percent
character(len=*), intent(in) :: file
integer, intent(in) :: dates(:)
real(dp), intent(in) :: prices(:, :)
character(len=*), intent(in) :: names(:)
character(len=*), intent(in), optional :: title
real(dp) :: dd(size(prices, 1), size(prices, 2))
integer :: j
do j = 1, size(prices, 2)
   dd(:, j) = 100.0_dp*compute_rolling_drawdowns(prices(:, j))
end do
call plot_time_series(file, dates, dd, names, opt(title, 'Running drawdowns'), &
   ylabel='drawdown, %', fmt='(f0.0)')
end subroutine plot_rolling_drawdowns

subroutine plot_bars(file, values, categories, series, title, fmt)
! plot_bars: grouped bars, one group per category (row) and one colour per series (column)
character(len=*), intent(in) :: file
real(dp), intent(in) :: values(:, :)
character(len=*), intent(in) :: categories(:), series(:)
character(len=*), intent(in), optional :: title, fmt
integer :: iu, pw, ph, i, j, gw, bw, x0, y0, y1
real(dp) :: lo, hi, ylo, yhi, step
pw = w_svg - ml - mr; ph = h_svg - mt - mb
call svg_open(iu, file, opt(title, ''))
lo = min(0.0_dp, minval(values, mask=is_finite(values)))
hi = max(0.0_dp, maxval(values, mask=is_finite(values)))
call nice_range(lo, hi, ylo, yhi, step)
call y_axis(iu, ylo, yhi, step, pw, ph, fmt)
gw = pw/size(values, 1)
bw = max(1, (gw*8/10)/size(values, 2))
y0 = mt + nint(ph*yhi/(yhi - ylo))
do i = 1, size(values, 1)
   do j = 1, size(values, 2)
      if (.not. is_finite(values(i, j))) cycle
      x0 = ml + (i - 1)*gw + gw/10 + (j - 1)*bw
      y1 = mt + nint(ph*(yhi - values(i, j))/(yhi - ylo))
      write (iu, '(a)') '<rect x="'//i2s(x0)//'" y="'//i2s(min(y0, y1))//'" width="'//i2s(bw)// &
         '" height="'//i2s(max(1, abs(y1 - y0)))//'" fill="'//palette(mod(j - 1, 10) + 1)//'"/>'
   end do
   write (iu, '(a)') '<text x="'//i2s(ml + (i - 1)*gw + gw/2)//'" y="'//i2s(mt + ph + 18)// &
      '" text-anchor="middle">'//esc(categories(i))//'</text>'
end do
call legend(iu, series, ml + pw + 15)
call svg_close(iu)
end subroutine plot_bars

subroutine plot_heatmap(file, values, row_labels, col_labels, title, fmt, symmetric)
! plot_heatmap: red (negative) to green (positive) cells with values printed; NaN cells blank
character(len=*), intent(in) :: file
real(dp), intent(in) :: values(:, :)
character(len=*), intent(in) :: row_labels(:), col_labels(:)
character(len=*), intent(in), optional :: title, fmt
logical, intent(in), optional :: symmetric
integer :: iu, i, j, cw, ch, w, h, lw, r, g, b
real(dp) :: amax, t
character(len=7) :: col
lw = 90
cw = 64; ch = 24
w = lw + cw*size(values, 2) + 20
h = mt + ch*(size(values, 1) + 1) + 20
call svg_open(iu, file, opt(title, ''), w, h)
amax = maxval(abs(values), mask=is_finite(values))
if (amax <= 0.0_dp) amax = 1.0_dp
do j = 1, size(values, 2)
   write (iu, '(a)') '<text x="'//i2s(lw + (j - 1)*cw + cw/2)//'" y="'//i2s(mt + ch - 8)// &
      '" text-anchor="middle">'//esc(col_labels(j))//'</text>'
end do
do i = 1, size(values, 1)
   write (iu, '(a)') '<text x="'//i2s(lw - 6)//'" y="'//i2s(mt + ch*(i + 1) - 8)// &
      '" text-anchor="end">'//esc(row_labels(i))//'</text>'
   do j = 1, size(values, 2)
      if (.not. is_finite(values(i, j))) cycle
      t = max(-1.0_dp, min(1.0_dp, values(i, j)/amax))
      if (t >= 0.0_dp) then
         r = nint(255*(1 - 0.6_dp*t)); g = 255; b = nint(255*(1 - 0.6_dp*t))
      else
         r = 255; g = nint(255*(1 + 0.6_dp*t)); b = nint(255*(1 + 0.6_dp*t))
      end if
      write (col, "('#',3z2.2)") r, g, b
      write (iu, '(a)') '<rect x="'//i2s(lw + (j - 1)*cw)//'" y="'//i2s(mt + ch*i)//'" width="'// &
         i2s(cw)//'" height="'//i2s(ch)//'" fill="'//col//'" stroke="white"/>'
      write (iu, '(a)') '<text x="'//i2s(lw + (j - 1)*cw + cw/2)//'" y="'//i2s(mt + ch*(i + 1) - 8)// &
         '" text-anchor="middle" font-size="11">'//r2s(values(i, j), fmt)//'</text>'
   end do
end do
if (present(symmetric)) continue
call svg_close(iu)
end subroutine plot_heatmap

subroutine plot_scatter(file, x, y, xlabel, ylabel, title, add_fit)
! plot_scatter: points with an OLS fit line (default) and its equation and R2
character(len=*), intent(in) :: file
real(dp), intent(in) :: x(:), y(:)
character(len=*), intent(in), optional :: xlabel, ylabel, title
logical, intent(in), optional :: add_fit
integer :: iu, pw, ph, i, px, py
real(dp) :: xlo, xhi, ylo, yhi, sx, sy, mx, my, beta, alpha, r2, sxx, syy, sxy
logical :: ok(size(x)), fit
pw = w_svg - ml - mr; ph = h_svg - mt - mb
ok = is_finite(x) .and. is_finite(y)
fit = .true.
if (present(add_fit)) fit = add_fit
call svg_open(iu, file, opt(title, ''))
call nice_range(minval(x, mask=ok), maxval(x, mask=ok), xlo, xhi, sx)
call nice_range(minval(y, mask=ok), maxval(y, mask=ok), ylo, yhi, sy)
call y_axis(iu, ylo, yhi, sy, pw, ph, '(g0.3)')
write (iu, '(a)') '<text x="'//i2s(ml)//'" y="'//i2s(mt + ph + 18)//'">'//r2s(xlo, '(g0.3)')// &
   '</text><text x="'//i2s(ml + pw)//'" y="'//i2s(mt + ph + 18)//'" text-anchor="end">'// &
   r2s(xhi, '(g0.3)')//'</text>'
do i = 1, size(x)
   if (.not. ok(i)) cycle
   px = ml + nint(pw*(x(i) - xlo)/(xhi - xlo))
   py = mt + nint(ph*(yhi - y(i))/(yhi - ylo))
   write (iu, '(a)') '<circle cx="'//i2s(px)//'" cy="'//i2s(py)//'" r="2.5" fill="'//palette(1)// &
      '" fill-opacity="0.6"/>'
end do
if (fit .and. count(ok) > 2) then
   mx = sum(x, mask=ok)/count(ok); my = sum(y, mask=ok)/count(ok)
   sxx = sum((x - mx)**2, mask=ok); syy = sum((y - my)**2, mask=ok)
   sxy = sum((x - mx)*(y - my), mask=ok)
   beta = sxy/sxx; alpha = my - beta*mx; r2 = sxy*sxy/(sxx*syy)
   write (iu, '(a)') '<line x1="'//i2s(ml)//'" y1="'//i2s(mt + nint(ph*(yhi - alpha - beta*xlo)/ &
      (yhi - ylo)))//'" x2="'//i2s(ml + pw)//'" y2="'//i2s(mt + nint(ph*(yhi - alpha - beta*xhi)/ &
      (yhi - ylo)))//'" stroke="'//palette(4)//'" stroke-width="1.5"/>'
   write (iu, '(a)') '<text x="'//i2s(ml + pw + 10)//'" y="'//i2s(mt + 12)//'">y = '// &
      r2s(alpha, '(es10.3)')//' + '//r2s(beta, '(f0.3)')//' x</text>'
   write (iu, '(a)') '<text x="'//i2s(ml + pw + 10)//'" y="'//i2s(mt + 30)//'">R2 = '// &
      r2s(100*r2, '(f0.1)')//'%</text>'
end if
if (present(xlabel)) write (iu, '(a)') '<text x="'//i2s(ml + pw/2)//'" y="'//i2s(h_svg - 15)// &
   '" text-anchor="middle">'//esc(xlabel)//'</text>'
if (present(ylabel)) write (iu, '(a)') '<text x="15" y="'//i2s(mt + ph/2)// &
   '" transform="rotate(-90 15 '//i2s(mt + ph/2)//')" text-anchor="middle">'//esc(ylabel)//'</text>'
call svg_close(iu)
end subroutine plot_scatter

subroutine plot_histogram(file, x, names, nbins, title)
! plot_histogram: overlaid frequency histograms of each column on common bins
character(len=*), intent(in) :: file
real(dp), intent(in) :: x(:, :)
character(len=*), intent(in) :: names(:)
integer, intent(in), optional :: nbins
character(len=*), intent(in), optional :: title
integer :: iu, pw, ph, nb, i, j, k, px, py
real(dp) :: lo, hi, ylo, yhi, step
real(dp), allocatable :: freq(:, :)
character(len=:), allocatable :: path
nb = 40
if (present(nbins)) nb = nbins
pw = w_svg - ml - mr; ph = h_svg - mt - mb
lo = minval(x, mask=is_finite(x)); hi = maxval(x, mask=is_finite(x))
allocate (freq(nb, size(x, 2)))
freq = 0.0_dp
do j = 1, size(x, 2)
   do i = 1, size(x, 1)
      if (.not. is_finite(x(i, j))) cycle
      k = min(nb, 1 + int(nb*(x(i, j) - lo)/(hi - lo)))
      freq(k, j) = freq(k, j) + 1.0_dp
   end do
   freq(:, j) = freq(:, j)/max(1.0_dp, sum(freq(:, j)))
end do
call svg_open(iu, file, opt(title, 'Histogram'))
call nice_range(0.0_dp, maxval(freq), ylo, yhi, step)
call y_axis(iu, ylo, yhi, step, pw, ph, '(f0.3)')
do j = 1, size(x, 2)
   path = ''
   do k = 1, nb
      px = ml + nint(pw*(k - 0.5_dp)/nb)
      py = mt + nint(ph*(yhi - freq(k, j))/(yhi - ylo))
      path = path//merge(' M', ' L', k == 1)//i2s(px)//' '//i2s(py)
   end do
   write (iu, '(a)') '<path d="'//path//'" fill="none" stroke="'//palette(mod(j - 1, 10) + 1)// &
      '" stroke-width="1.5"/>'
end do
write (iu, '(a)') '<text x="'//i2s(ml)//'" y="'//i2s(mt + ph + 18)//'">'//r2s(lo, '(g0.3)')// &
   '</text><text x="'//i2s(ml + pw)//'" y="'//i2s(mt + ph + 18)//'" text-anchor="end">'// &
   r2s(hi, '(g0.3)')//'</text>'
call legend(iu, names, ml + pw + 15)
call svg_close(iu)
end subroutine plot_histogram

function opt(s, default) result(r)
character(len=*), intent(in), optional :: s
character(len=*), intent(in) :: default
character(len=:), allocatable :: r
if (present(s)) then
   r = s
else
   r = default
end if
end function opt

end module qis_plots
