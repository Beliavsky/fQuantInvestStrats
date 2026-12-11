! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! The chart layer of the factsheets of qis/portfolio/reports: a drawing canvas that records
! every primitive twice - as SVG (inlined in the HTML reports or written as a standalone .svg)
! and as PDF content-stream operators (placed on a page by qis_pdf) - and the derived charts
! drawn on it:
!   chart_lines        <- qis/plots/time_series.py plot_time_series (legend labels, y limits,
!                         x_date_freq ticks) with qis/plots/derived/regime_data.py
!                         add_bnb_regime_shadows (regime background shading, transparent at alpha 0.3); used for
!                         derived/prices.py plot_prices, derived/drawdowns.py
!                         plot_rolling_drawdowns / plot_rolling_time_under_water,
!                         prices.py plot_rolling_perf_stat and the beta / alpha / turnover panels
!   chart_bands        <- the fill_between + line panels of reports/_performance_inference.py
!   chart_hbars        <- qis/plots/bars.py plot_vbars (one horizontal bar per category, used by
!                         derived/perf_table.py plot_ra_perf_bars and the drawdown event bars)
!   chart_stacked_bars <- qis/plots/bars.py plot_bars (stacked vertical bars with totals, used by
!                         derived/regime_data.py plot_regime_data and the attribution bars)
!   chart_stack_ts     <- qis/plots/stackplot.py / portfolio/reports plot_asset_stack (exposures
!                         as stacked bars over time)
!   chart_boxplot      <- qis/plots/boxplot.py df_boxplot_by_hue_var (derived/regime_data.py
!                         plot_regime_boxplot, the weights boxplots of the tre factsheet)
!   chart_scatter      <- qis/plots/scatter.py plot_scatter with polynomial fits per hue
!                         (derived/returns_scatter.py plot_returns_scatter)
!   chart_pie          <- qis/plots/pie.py plot_pie
! plus the number / date formatting of qis (python format specs such as '{:.1%}', strftime
! patterns, utils/df_str.py) and the RdYlGn heatmap colours of qis/plots/utils.py.
module qis_plots_ext
use qis_kinds, only: dp, nan, is_nan, is_finite
use qis_dates, only: date_to_ymd, ymd_to_date, month_end
use qis_pdf, only: sbuf_t, text_width, pdf_escape, pdf_num
use qis_stats, only: t_ppf
implicit none
private
public :: canvas_t, canvas_new, cv_line, cv_polyline, cv_rect, cv_polygon, cv_text, &
   canvas_svg, canvas_pdf, canvas_write_svg, fmt_py, fmt_date, fmt_int, xml_escape, &
   heat_color, blend, palette_color, chart_title, chart_message, chart_lines, chart_bands, &
   chart_hbars, chart_stacked_bars, chart_stack_ts, chart_boxplot, chart_scatter, chart_pie, &
   PALETTE, REGIME_COLORS, polyfit_eval, poly_r2, poly_ci

integer, parameter :: NPAL = 10
character(len=7), parameter :: PALETTE(NPAL) = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', &
   '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']
! qis BenchmarkReturnsQuantilesRegime colours: salmon, yellowgreen, darkgreen
character(len=7), parameter :: REGIME_COLORS(3) = ['#fa8072', '#9acd32', '#006400']
character(len=3), parameter :: MONTHS(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', &
   'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
character(len=*), parameter :: FONT = 'Helvetica, Arial, sans-serif'

type :: canvas_t
   ! a drawing surface of w x h points, origin top-left, recorded as SVG and PDF
   real(dp) :: w = 0.0_dp, h = 0.0_dp
   type(sbuf_t) :: svg, pdf
   ! for testing: the chart title as passed to chart_title (newlines kept) and the legend labels
   ! drawn by draw_legend, in order (unallocated when no legend was drawn); fixed-length
   ! character components so that canvases copy safely with gfortran
   character(len=256) :: title = ''
   character(len=256), allocatable :: legend(:)
   ! for testing: the frame of a chart_stacked_bars panel (categories x series) and its value
   ! format (unallocated for other charts)
   character(len=64), allocatable :: bar_categories(:), bar_series(:)
   real(dp), allocatable :: bar_data(:, :)
   character(len=16) :: bar_format = ''
end type canvas_t

type :: axes_t
   ! plot area (canvas points) and data limits
   real(dp) :: x0, y0, x1, y1, xmin, xmax, ymin, ymax
end type axes_t

contains

! ================================================================ canvas primitives

subroutine canvas_new(c, w, h)
! empty canvas of w x h points
type(canvas_t), intent(out) :: c
real(dp), intent(in) :: w, h
c%w = w
c%h = h
call c%svg%add('')
call c%pdf%add('')
end subroutine canvas_new

function rgb_pdf(color) result(s)
! '#rrggbb' -> 'r g b' in [0, 1]
character(len=*), intent(in) :: color
character(len=:), allocatable :: s
integer :: r, g, b
call hex_rgb(color, r, g, b)
s = pdf_num(r/255.0_dp)//' '//pdf_num(g/255.0_dp)//' '//pdf_num(b/255.0_dp)
end function rgb_pdf

subroutine hex_rgb(color, r, g, b)
character(len=*), intent(in) :: color
integer, intent(out) :: r, g, b
if (len(color) < 7) then
   r = 0; g = 0; b = 0
   return
end if
read (color(2:3), '(z2)') r
read (color(4:5), '(z2)') g
read (color(6:7), '(z2)') b
end subroutine hex_rgb

function rgb_hex(r, g, b) result(s)
integer, intent(in) :: r, g, b
character(len=7) :: s
write (s, "('#',3z2.2)") max(0, min(255, r)), max(0, min(255, g)), max(0, min(255, b))
s = lower(s)
end function rgb_hex

function lower(s) result(t)
character(len=*), intent(in) :: s
character(len=len(s)) :: t
integer :: i
t = s
do i = 1, len(s)
   if (s(i:i) >= 'A' .and. s(i:i) <= 'Z') t(i:i) = achar(iachar(s(i:i)) + 32)
end do
end function lower

function blend(color, alpha) result(s)
! colour drawn with opacity alpha over white (pre-blended, so both renderers agree)
character(len=*), intent(in) :: color
real(dp), intent(in) :: alpha
character(len=7) :: s
integer :: r, g, b
call hex_rgb(color, r, g, b)
s = rgb_hex(nint(255 - alpha*(255 - r)), nint(255 - alpha*(255 - g)), nint(255 - alpha*(255 - b)))
end function blend

function palette_color(i) result(s)
! matplotlib tab10 colour of the i-th series (1-based)
integer, intent(in) :: i
character(len=7) :: s
s = PALETTE(mod(i - 1, NPAL) + 1)
end function palette_color

subroutine cv_line(c, x1, y1, x2, y2, color, width, dash)
! straight line; dash = True draws it dashed
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: x1, y1, x2, y2
character(len=*), intent(in), optional :: color
real(dp), intent(in), optional :: width
logical, intent(in), optional :: dash
character(len=:), allocatable :: col
real(dp) :: lw
logical :: dsh
col = '#000000'; if (present(color)) col = color
lw = 0.5_dp; if (present(width)) lw = width
dsh = .false.; if (present(dash)) dsh = dash
if (dsh) then
   call c%svg%add('<line x1="'//pdf_num(x1)//'" y1="'//pdf_num(y1)//'" x2="'//pdf_num(x2)// &
      '" y2="'//pdf_num(y2)//'" stroke="'//col//'" stroke-width="'//pdf_num(lw)// &
      '" stroke-dasharray="2,1.5"/>'//achar(10))
   call c%pdf%add('[2 1.5] 0 d ')
else
   call c%svg%add('<line x1="'//pdf_num(x1)//'" y1="'//pdf_num(y1)//'" x2="'//pdf_num(x2)// &
      '" y2="'//pdf_num(y2)//'" stroke="'//col//'" stroke-width="'//pdf_num(lw)//'"/>'//achar(10))
end if
call c%pdf%add(rgb_pdf(col)//' RG '//pdf_num(lw)//' w '//pdf_num(x1)//' '//pdf_num(y1)//' m '// &
   pdf_num(x2)//' '//pdf_num(y2)//' l S'//achar(10))
if (dsh) call c%pdf%add('[] 0 d'//achar(10))
end subroutine cv_line

subroutine cv_polyline(c, x, y, color, width, dash)
! open polyline through (x, y)
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: x(:), y(:)
character(len=*), intent(in), optional :: color
real(dp), intent(in), optional :: width
logical, intent(in), optional :: dash
character(len=:), allocatable :: col
real(dp) :: lw
integer :: i
logical :: dsh
if (size(x) < 2) return
col = '#000000'; if (present(color)) col = color
lw = 0.5_dp; if (present(width)) lw = width
dsh = .false.; if (present(dash)) dsh = dash
call c%svg%add('<polyline fill="none" stroke="'//col//'" stroke-width="'//pdf_num(lw)// &
   '" stroke-linejoin="round"')
if (dsh) call c%svg%add(' stroke-dasharray="2,1.5"')
call c%svg%add(' points="')
do i = 1, size(x)
   call c%svg%add(pdf_num(x(i))//','//pdf_num(y(i))//' ')
end do
call c%svg%add('"/>'//achar(10))
if (dsh) call c%pdf%add('[2 1.5] 0 d ')
call c%pdf%add(rgb_pdf(col)//' RG '//pdf_num(lw)//' w 1 j '//pdf_num(x(1))//' '//pdf_num(y(1))//' m')
do i = 2, size(x)
   call c%pdf%add(' '//pdf_num(x(i))//' '//pdf_num(y(i))//' l')
   if (mod(i, 12) == 0) call c%pdf%add(achar(10))
end do
call c%pdf%add(' S'//achar(10))
if (dsh) call c%pdf%add('[] 0 d'//achar(10))
end subroutine cv_polyline

integer function alpha_code(alpha) result(k)
! opacity in percent (0..100) of an optional alpha; 100 = opaque (absent or >= 0.995)
real(dp), intent(in), optional :: alpha
k = 100
if (present(alpha)) then
   if (.not. is_nan(alpha)) k = max(0, min(100, nint(100.0_dp*alpha)))
end if
end function alpha_code

function alpha_gs(k) result(s)
! PDF operators selecting the ExtGState /GA<k> (fill and stroke alpha k/100); qis_pdf adds the
! ExtGState resources of every /GA<k> name used on a page
integer, intent(in) :: k
character(len=:), allocatable :: s
s = 'q /GA'//fmt_int(k)//' gs '
end function alpha_gs

subroutine cv_polygon(c, x, y, fill, alpha)
! filled closed polygon; alpha in [0, 1] draws it transparent (SVG fill-opacity, PDF ExtGState)
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: x(:), y(:)
character(len=*), intent(in) :: fill
real(dp), intent(in), optional :: alpha
integer :: i, ak
if (size(x) < 3) return
ak = alpha_code(alpha)
call c%svg%add('<polygon fill="'//fill//'"')
if (ak < 100) call c%svg%add(' fill-opacity="'//pdf_num(ak/100.0_dp)//'"')
call c%svg%add(' stroke="none" points="')
do i = 1, size(x)
   call c%svg%add(pdf_num(x(i))//','//pdf_num(y(i))//' ')
end do
call c%svg%add('"/>'//achar(10))
if (ak < 100) call c%pdf%add(alpha_gs(ak))
call c%pdf%add(rgb_pdf(fill)//' rg '//pdf_num(x(1))//' '//pdf_num(y(1))//' m')
do i = 2, size(x)
   call c%pdf%add(' '//pdf_num(x(i))//' '//pdf_num(y(i))//' l')
   if (mod(i, 12) == 0) call c%pdf%add(achar(10))
end do
if (ak < 100) then
   call c%pdf%add(' h f Q'//achar(10))
else
   call c%pdf%add(' h f'//achar(10))
end if
end subroutine cv_polygon

subroutine cv_rect(c, x, y, w, h, fill, stroke, width, alpha)
! rectangle with optional fill and stroke colours ('' or absent = none); alpha in [0, 1] makes
! fill and stroke transparent (matplotlib alpha: SVG fill-/stroke-opacity, PDF ExtGState ca/CA)
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: x, y, w, h
character(len=*), intent(in), optional :: fill, stroke
real(dp), intent(in), optional :: width, alpha
character(len=:), allocatable :: f, s
real(dp) :: lw, xx, yy, ww, hh
integer :: ak
ak = alpha_code(alpha)
f = ''; if (present(fill)) f = fill
s = ''; if (present(stroke)) s = stroke
lw = 0.5_dp; if (present(width)) lw = width
xx = x; yy = y; ww = w; hh = h
if (ww < 0) then
   xx = x + w; ww = -w
end if
if (hh < 0) then
   yy = y + h; hh = -h
end if
call c%svg%add('<rect x="'//pdf_num(xx)//'" y="'//pdf_num(yy)//'" width="'//pdf_num(ww)// &
   '" height="'//pdf_num(hh)//'"')
if (len(f) > 0) then
   call c%svg%add(' fill="'//f//'"')
   if (ak < 100) call c%svg%add(' fill-opacity="'//pdf_num(ak/100.0_dp)//'"')
else
   call c%svg%add(' fill="none"')
end if
if (len(s) > 0) call c%svg%add(' stroke="'//s//'" stroke-width="'//pdf_num(lw)//'"')
if (len(s) > 0 .and. ak < 100) call c%svg%add(' stroke-opacity="'//pdf_num(ak/100.0_dp)//'"')
call c%svg%add('/>'//achar(10))
if (ak < 100) call c%pdf%add(alpha_gs(ak))
if (len(f) > 0) call c%pdf%add(rgb_pdf(f)//' rg ')
if (len(s) > 0) call c%pdf%add(rgb_pdf(s)//' RG '//pdf_num(lw)//' w ')
call c%pdf%add(pdf_num(xx)//' '//pdf_num(yy)//' '//pdf_num(ww)//' '//pdf_num(hh)//' re ')
if (len(f) > 0 .and. len(s) > 0) then
   call c%pdf%add('B')
else if (len(f) > 0) then
   call c%pdf%add('f')
else if (len(s) > 0) then
   call c%pdf%add('S')
else
   call c%pdf%add('n')
end if
if (ak < 100) call c%pdf%add(' Q')
call c%pdf%add(achar(10))
end subroutine cv_rect

subroutine cv_text(c, x, y, s, size, anchor, color, bold, rotate)
! text with its baseline at (x, y); anchor 'start' | 'middle' | 'end'; rotate = True turns it
! 90 degrees counter-clockwise (reading upwards)
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: x, y
character(len=*), intent(in) :: s
real(dp), intent(in) :: size
character(len=*), intent(in), optional :: anchor, color
logical, intent(in), optional :: bold, rotate
character(len=:), allocatable :: anc, col
logical :: b, rot
real(dp) :: tw, dx
if (len_trim(s) == 0) return
anc = 'start'; if (present(anchor)) anc = anchor
col = '#000000'; if (present(color)) col = color
b = .false.; if (present(bold)) b = bold
rot = .false.; if (present(rotate)) rot = rotate
call c%svg%add('<text x="'//pdf_num(x)//'" y="'//pdf_num(y)//'" font-size="'//pdf_num(size)//'"')
if (anc /= 'start') call c%svg%add(' text-anchor="'//anc//'"')
if (col /= '#000000') call c%svg%add(' fill="'//col//'"')
if (b) call c%svg%add(' font-weight="bold"')
if (rot) call c%svg%add(' transform="rotate(-90 '//pdf_num(x)//' '//pdf_num(y)//')"')
call c%svg%add('>'//xml_escape(trim(s))//'</text>'//achar(10))
tw = text_width(trim(s), size, b)
dx = 0.0_dp
if (anc == 'middle') dx = -0.5_dp*tw
if (anc == 'end') dx = -tw
call c%pdf%add('BT /F'//merge('2', '1', b)//' '//pdf_num(size)//' Tf '//rgb_pdf(col)//' rg ')
if (rot) then
   call c%pdf%add('0 -1 -1 0 '//pdf_num(x)//' '//pdf_num(y - dx)//' Tm (')
else
   call c%pdf%add('1 0 0 -1 '//pdf_num(x + dx)//' '//pdf_num(y)//' Tm (')
end if
call c%pdf%add(pdf_escape(trim(s))//') Tj ET'//achar(10))
end subroutine cv_text

function canvas_svg(c, css_class) result(s)
! the canvas as an inline <svg> element (viewBox in points, scales with its container)
type(canvas_t), intent(in) :: c
character(len=*), intent(in), optional :: css_class
character(len=:), allocatable :: s
character(len=:), allocatable :: cls
cls = ''
if (present(css_class)) cls = ' class="'//css_class//'"'
s = '<svg xmlns="http://www.w3.org/2000/svg"'//cls//' viewBox="0 0 '//pdf_num(c%w)//' '// &
   pdf_num(c%h)//'" width="'//pdf_num(c%w)//'pt" height="'//pdf_num(c%h)//'pt" font-family="'// &
   FONT//'">'//achar(10)//c%svg%str()//'</svg>'
end function canvas_svg

function canvas_pdf(c, ox, oy, page_h) result(s)
! the canvas as PDF operators placed with its top-left corner at (ox, oy) points from the
! top-left of a page of height page_h (the canvas y axis points down: the CTM flips it)
type(canvas_t), intent(in) :: c
real(dp), intent(in) :: ox, oy, page_h
character(len=:), allocatable :: s
s = 'q 1 0 0 -1 '//pdf_num(ox)//' '//pdf_num(page_h - oy)//' cm'//achar(10)//c%pdf%str()// &
   'Q'//achar(10)
end function canvas_pdf

subroutine canvas_write_svg(c, file)
! write the canvas as a standalone SVG file
type(canvas_t), intent(in) :: c
character(len=*), intent(in) :: file
integer :: iu
open (newunit=iu, file=file, access='stream', form='unformatted', status='replace', action='write')
write (iu) '<?xml version="1.0" encoding="UTF-8"?>'//achar(10)//canvas_svg(c)//achar(10)
close (iu)
end subroutine canvas_write_svg

function xml_escape(s) result(e)
! XML / HTML escape of & < > "
character(len=*), intent(in) :: s
character(len=:), allocatable :: e
type(sbuf_t) :: b
integer :: i
call b%add('')
do i = 1, len(s)
   select case (s(i:i))
   case ('&'); call b%add('&amp;')
   case ('<'); call b%add('&lt;')
   case ('>'); call b%add('&gt;')
   case ('"'); call b%add('&quot;')
   case default; call b%add(s(i:i))
   end select
end do
e = b%str()
end function xml_escape

! ================================================================ formatting

function fmt_py(x, spec) result(s)
! python str.format of a float with a spec such as '{:.1%}', '{:,.0%}', '{:.2f}', '{0:+0.2f}',
! '{:,.0f}' (sign, thousands separator, precision, type f or %); NaN gives 'nan' ('nan%')
real(dp), intent(in) :: x
character(len=*), intent(in) :: spec
character(len=:), allocatable :: s
character(len=:), allocatable :: sp
character(len=64) :: buf
character(len=16) :: f
logical :: plus, comma, pct
integer :: i, prec, k
real(dp) :: v
sp = trim(spec)
i = index(sp, ':')
if (i > 0) sp = sp(i + 1:)
k = index(sp, '}')
if (k > 0) sp = sp(1:k - 1)
plus = .false.; comma = .false.; pct = .false.; prec = 6
i = 1
if (len(sp) >= 1) then
   if (sp(1:1) == '+') then
      plus = .true.; i = 2
   end if
end if
do while (i <= len(sp))
   select case (sp(i:i))
   case (',')
      comma = .true.
   case ('.')
      prec = 0
      i = i + 1
      do while (i <= len(sp))
         if (sp(i:i) < '0' .or. sp(i:i) > '9') exit
         prec = 10*prec + iachar(sp(i:i)) - 48
         i = i + 1
      end do
      cycle
   case ('%')
      pct = .true.
   case default
   end select
   i = i + 1
end do
v = x
if (pct) v = 100.0_dp*x
if (is_nan(v)) then
   s = 'nan'
   if (pct) s = 'nan%'
   return
end if
if (abs(v) > 1.0e30_dp) then
   s = merge('-inf', 'inf ', v < 0)
   s = trim(s)
   return
end if
write (f, "('(f60.',i0,')')") prec
write (buf, f, round='nearest') v
s = trim(adjustl(buf))
if (prec == 0 .and. s(len(s):len(s)) == '.') s = s(1:len(s) - 1)
if (s == '-0' .and. prec == 0 .and. v > -0.5_dp) s = '-0'
if (comma) s = group_thousands(s)
if (plus .and. s(1:1) /= '-') s = '+'//s
if (pct) s = s//'%'
end function fmt_py

function group_thousands(s) result(t)
! insert ',' every three digits of the integer part
character(len=*), intent(in) :: s
character(len=:), allocatable :: t
integer :: idot, istart, n, i
character(len=:), allocatable :: ip
idot = index(s, '.')
if (idot == 0) idot = len(s) + 1
istart = 1
if (s(1:1) == '-') istart = 2
ip = s(istart:idot - 1)
n = len(ip)
t = ''
do i = 1, n
   t = t//ip(i:i)
   if (mod(n - i, 3) == 0 .and. i < n) t = t//','
end do
t = s(1:istart - 1)//t//s(idot:)
end function group_thousands

function fmt_int(i) result(s)
! integer as text
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: buf
write (buf, "(i0)") i
s = trim(buf)
end function fmt_int

function fmt_date(d, fmt) result(s)
! strftime of a serial date with %Y %y %m %d %b %B %H (=00) and %%
integer, intent(in) :: d
character(len=*), intent(in) :: fmt
character(len=:), allocatable :: s
integer :: y, m, dd, i
character(len=8) :: buf
call date_to_ymd(d, y, m, dd)
s = ''
i = 1
do while (i <= len(fmt))
   if (fmt(i:i) == '%' .and. i < len(fmt)) then
      select case (fmt(i + 1:i + 1))
      case ('Y'); write (buf, "(i4.4)") y; s = s//trim(buf)
      case ('y'); write (buf, "(i2.2)") mod(y, 100); s = s//trim(buf)
      case ('m'); write (buf, "(i2.2)") m; s = s//trim(buf)
      case ('d'); write (buf, "(i2.2)") dd; s = s//trim(buf)
      case ('b'); s = s//MONTHS(m)
      case ('H', 'M', 'S'); s = s//'00'
      case ('%'); s = s//'%'
      case default; s = s//fmt(i:i + 1)
      end select
      i = i + 2
   else
      s = s//fmt(i:i)
      i = i + 1
   end if
end do
end function fmt_date

function heat_color(v, vmin, vmax, reverse) result(col)
! matplotlib 'RdYlGn' colour of v on [vmin, vmax] (reverse = 'RdYlGn_r'); NaN -> white.
! As matplotlib: Normalize(vmin, vmax) (vmin == vmax maps to 0), clipped, the 256-entry lookup
! table of the LinearSegmentedColormap (index int(256 t) capped at 255, entry i at i / 255
! interpolated linearly between the 11 ColorBrewer anchors) and to_hex rounding
real(dp), intent(in) :: v, vmin, vmax
logical, intent(in), optional :: reverse
character(len=7) :: col
character(len=7), parameter :: keys(11) = ['#a50026', '#d73027', '#f46d43', '#fdae61', &
   '#fee08b', '#ffffbf', '#d9ef8b', '#a6d96a', '#66bd63', '#1a9850', '#006837']
real(dp) :: t, u
integer :: k, r1, g1, b1, r2, g2, b2
if (is_nan(v)) then
   col = '#ffffff'
   return
end if
if (vmax > vmin) then
   t = (v - vmin)/(vmax - vmin)
else
   t = 0.0_dp
end if
t = max(0.0_dp, min(1.0_dp, t))
! lookup-table index of Colormap.__call__ and the position of that entry
k = min(255, int(t*256.0_dp))
t = k/255.0_dp
! the _r colormap reverses the segment data: entry i of RdYlGn_r is entry 255 - i of RdYlGn
if (present(reverse)) then
   if (reverse) t = 1.0_dp - t
end if
u = t*10.0_dp
k = min(10, int(u) + 1)
u = u - (k - 1)
call hex_rgb(keys(k), r1, g1, b1)
call hex_rgb(keys(k + 1), r2, g2, b2)
col = rgb_hex(nint(r1 + u*(r2 - r1)), nint(g1 + u*(g2 - g1)), nint(b1 + u*(b2 - b1)))
end function heat_color

! ================================================================ axes helpers

subroutine nice_ticks(lo, hi, nmax, ticks)
! rounded tick positions covering [lo, hi] with at most about nmax intervals
real(dp), intent(in) :: lo, hi
integer, intent(in) :: nmax
real(dp), allocatable, intent(out) :: ticks(:)
real(dp) :: span, mag, f, step, t0
integer :: n, i
span = hi - lo
if (span <= 0.0_dp) span = max(abs(hi), 1.0e-6_dp)
mag = 10.0_dp**floor(log10(span/nmax))
f = span/nmax/mag
if (f <= 1.0_dp) then
   step = mag
else if (f <= 2.0_dp) then
   step = 2.0_dp*mag
else if (f <= 2.5_dp) then
   step = 2.5_dp*mag
else if (f <= 5.0_dp) then
   step = 5.0_dp*mag
else
   step = 10.0_dp*mag
end if
t0 = ceiling(lo/step - 1.0e-9_dp)*step
n = floor((hi - t0)/step + 1.0e-9_dp) + 1
n = max(n, 1)
allocate (ticks(n))
do i = 1, n
   ticks(i) = t0 + (i - 1)*step
   if (abs(ticks(i)) < 1.0e-12_dp*step) ticks(i) = 0.0_dp
end do
end subroutine nice_ticks

real(dp) function ax_x(a, v)
type(axes_t), intent(in) :: a
real(dp), intent(in) :: v
if (a%xmax > a%xmin) then
   ax_x = a%x0 + (v - a%xmin)/(a%xmax - a%xmin)*(a%x1 - a%x0)
else
   ax_x = 0.5_dp*(a%x0 + a%x1)
end if
end function ax_x

real(dp) function ax_y(a, v)
type(axes_t), intent(in) :: a
real(dp), intent(in) :: v
real(dp) :: vv
vv = max(a%ymin, min(a%ymax, v))
if (a%ymax > a%ymin) then
   ax_y = a%y1 - (vv - a%ymin)/(a%ymax - a%ymin)*(a%y1 - a%y0)
else
   ax_y = 0.5_dp*(a%y0 + a%y1)
end if
end function ax_y

subroutine split_lines(s, lines, n)
! split on newline characters
character(len=*), intent(in) :: s
character(len=512), intent(out) :: lines(:)
integer, intent(out) :: n
integer :: i, k
n = 0
k = 1
do i = 1, len(s) + 1
   if (i > len(s)) then
      n = min(n + 1, size(lines)); lines(n) = s(k:)
   else if (s(i:i) == achar(10)) then
      n = min(n + 1, size(lines)); lines(n) = s(k:i - 1)
      k = i + 1
   end if
end do
if (len_trim(s) == 0) n = 0
end subroutine split_lines

subroutine chart_title(c, title, fs, ytop)
! centred (possibly multi-line) panel title; ytop returns the y below it
type(canvas_t), intent(inout) :: c
character(len=*), intent(in) :: title
real(dp), intent(in) :: fs
real(dp), intent(out) :: ytop
character(len=512) :: lines(6)
integer :: n, i
real(dp) :: tfs
c%title = title
call split_lines(title, lines, n)
ytop = 2.0_dp
do i = 1, n
   tfs = fs
   do while (text_width(trim(lines(i)), tfs) > c%w - 4.0_dp .and. tfs > 3.0_dp)
      tfs = tfs - 0.25_dp
   end do
   ytop = ytop + tfs*1.2_dp
   call cv_text(c, 0.5_dp*c%w, ytop - 0.25_dp*tfs, trim(lines(i)), tfs, 'middle')
end do
ytop = ytop + 2.0_dp
end subroutine chart_title

subroutine chart_message(c, title, message, fs)
! a panel that only shows its title and a centred message (insufficient data)
type(canvas_t), intent(inout) :: c
character(len=*), intent(in) :: title, message
real(dp), intent(in) :: fs
real(dp) :: ytop
call chart_title(c, title, fs, ytop)
call cv_text(c, 0.5_dp*c%w, 0.5_dp*(ytop + c%h), message, fs, 'middle', '#555555')
end subroutine chart_message

subroutine y_axis_layout(ymin, ymax, yfmt, fs, ticks, labw)
! ticks and the width of their labels
real(dp), intent(in) :: ymin, ymax, fs
character(len=*), intent(in) :: yfmt
real(dp), allocatable, intent(out) :: ticks(:)
real(dp), intent(out) :: labw
integer :: i
call nice_ticks(ymin, ymax, 5, ticks)
labw = 0.0_dp
do i = 1, size(ticks)
   labw = max(labw, text_width(fmt_py(ticks(i), yfmt), fs))
end do
end subroutine y_axis_layout

subroutine draw_y_axis(c, a, ticks, yfmt, fs)
type(canvas_t), intent(inout) :: c
type(axes_t), intent(in) :: a
real(dp), intent(in) :: ticks(:), fs
character(len=*), intent(in) :: yfmt
integer :: i
real(dp) :: py
do i = 1, size(ticks)
   if (ticks(i) < a%ymin - 1.0e-12_dp .or. ticks(i) > a%ymax + 1.0e-12_dp) cycle
   py = ax_y(a, ticks(i))
   call cv_line(c, a%x0, py, a%x1, py, '#e5e5e5', 0.3_dp)
   call cv_text(c, a%x0 - 2.0_dp, py + 0.35_dp*fs, fmt_py(ticks(i), yfmt), fs, 'end')
end do
end subroutine draw_y_axis

subroutine date_ticks(d0, d1, freq, ticks)
! period-end dates in [d0, d1] at 'YE' (year ends), 'QE' or 'ME'
integer, intent(in) :: d0, d1
character(len=*), intent(in) :: freq
integer, allocatable, intent(out) :: ticks(:)
integer :: y0, m0, dd, y, m, step, n, d
integer :: buf(2000)
call date_to_ymd(d0, y0, m0, dd)
step = 12
if (freq == 'QE') step = 3
if (freq == 'ME') step = 1
n = 0
y = y0
m = m0
if (step == 12) then
   m = 12
else
   m = ((m0 - 1)/step + 1)*step
end if
do
   d = month_end(y, m)
   if (d > d1) exit
   if (d >= d0 .and. n < size(buf)) then
      n = n + 1; buf(n) = d
   end if
   m = m + step
   if (m > 12) then
      m = m - 12; y = y + 1
   end if
end do
ticks = buf(1:n)
end subroutine date_ticks

subroutine draw_date_axis(c, a, d0, d1, x_date_freq, date_format, fs)
! period-end ticks and labels, thinned so that the labels do not overlap
type(canvas_t), intent(inout) :: c
type(axes_t), intent(in) :: a
integer, intent(in) :: d0, d1
character(len=*), intent(in) :: x_date_freq, date_format
real(dp), intent(in) :: fs
integer, allocatable :: ticks(:)
character(len=:), allocatable :: f
integer :: i, k, every
real(dp) :: px, lw, lastx
f = x_date_freq
call date_ticks(d0, d1, f, ticks)
if (size(ticks) < 2 .and. f == 'YE') then
   f = 'QE'
   call date_ticks(d0, d1, f, ticks)
end if
if (size(ticks) < 2 .and. f == 'QE') then
   f = 'ME'
   call date_ticks(d0, d1, f, ticks)
end if
if (size(ticks) == 0) return
lw = text_width(fmt_date(ticks(1), date_format), fs) + 3.0_dp
every = max(1, ceiling(size(ticks)*lw/max(1.0_dp, a%x1 - a%x0)))
lastx = -1.0e9_dp
k = 0
do i = size(ticks), 1, -every
   k = k + 1
   px = ax_x(a, real(ticks(i), dp))
   if (px + 0.5_dp*lw > c%w .or. px - 0.5_dp*lw < 0.0_dp) cycle
   call cv_line(c, px, a%y1, px, a%y1 + 1.5_dp, '#555555', 0.3_dp)
   call cv_line(c, px, a%y0, px, a%y1, '#eeeeee', 0.25_dp)
   call cv_text(c, px, a%y1 + 1.5_dp + fs, fmt_date(ticks(i), date_format), fs, 'middle')
end do
end subroutine draw_date_axis

subroutine draw_num_axis(c, a, fs)
! numeric x axis (e.g. observations from a peak)
type(canvas_t), intent(inout) :: c
type(axes_t), intent(in) :: a
real(dp), intent(in) :: fs
real(dp), allocatable :: xt(:)
integer :: i
call nice_ticks(a%xmin, a%xmax, 7, xt)
do i = 1, size(xt)
   if (xt(i) < a%xmin .or. xt(i) > a%xmax) cycle
   call cv_line(c, ax_x(a, xt(i)), a%y0, ax_x(a, xt(i)), a%y1, '#eeeeee', 0.25_dp)
   call cv_text(c, ax_x(a, xt(i)), a%y1 + 1.5_dp + fs, fmt_py(xt(i), '{:.0f}'), fs, 'middle')
end do
end subroutine draw_num_axis

subroutine draw_legend(c, a, labels, colors, fs, loc, kinds, ncols, framealpha, bbox_to_anchor, &
   px, py)
! matplotlib ax.legend: a box of labels with line samples (kinds(j) = 1) or filled squares
! (kinds(j) = 2) placed at loc in the plot area: 'upper left', 'upper right', 'lower left',
! 'lower right', 'upper center', 'lower center', 'center left', 'center right' (= 'right'),
! 'center', 'best' or 'none' (other strings: 'lower left'). 'best' picks, as matplotlib's
! _find_best_position, the first location in matplotlib's order (upper right, upper left, lower
! left, lower right, right, center left, center right, lower center, upper center, center) with
! the fewest data vertices (px, py: canvas points, NaN-separated polylines) inside the box plus
! polylines crossing it (no data: upper right). ncols lays the entries out in columns (the
! first mod(n, ncols) columns one entry longer, filled column by column), framealpha < 1 makes
! the white box translucent (qis framealpha=0.75), bbox_to_anchor = (fx, fy) in axes fractions
! anchors the box at that point instead of the axes ('upper center' with (0.5, 1.05) as
! plot_asset_stack); the box is kept on the canvas. Sets c%legend to the labels drawn.
type(canvas_t), intent(inout) :: c
type(axes_t), intent(in) :: a
character(len=*), intent(in) :: labels(:), colors(:)
real(dp), intent(in) :: fs
character(len=*), intent(in) :: loc
integer, intent(in), optional :: kinds(:), ncols
real(dp), intent(in), optional :: framealpha, bbox_to_anchor(2), px(:), py(:)
character(len=12), parameter :: BEST_ORDER(10) = ['upper right ', 'upper left  ', 'lower left  ', &
   'lower right ', 'center right', 'center left ', 'center right', 'lower center', &
   'upper center', 'center      ']
real(dp) :: lfs, rowh, bw, bh, bx, by, ty, gap, xc, bad, best_bad, bx0, by0, bx1, by1
real(dp), allocatable :: colw(:), colx(:)
integer, allocatable :: jcol(:), jrow(:)
integer :: j, n, kind, nc, nr, k, base, extra, r
character(len=:), allocatable :: lc0
n = size(labels)
if (n == 0 .or. loc == 'none') return
if (allocated(c%legend)) deallocate (c%legend)
allocate (c%legend(n))
do j = 1, n
   c%legend(j) = labels(j)
end do
nc = 1
if (present(ncols)) nc = max(1, min(ncols, n))
! column-major layout: the first mod(n, nc) columns hold one extra entry (np.array_split)
allocate (jcol(n), jrow(n), colw(nc), colx(nc))
base = n/nc
extra = mod(n, nc)
j = 0
do k = 1, nc
   do r = 1, base + merge(1, 0, k <= extra)
      j = j + 1
      jcol(j) = k; jrow(j) = r
   end do
end do
nr = base + merge(1, 0, extra > 0)
lfs = fs
do
   colw = 0.0_dp
   do j = 1, n
      colw(jcol(j)) = max(colw(jcol(j)), text_width(trim(labels(j)), lfs))
   end do
   gap = lfs
   bw = sum(colw) + 13.0_dp*nc + gap*(nc - 1)
   if (bw + 1.0_dp <= (a%x1 - a%x0) .or. lfs <= 2.5_dp) exit
   lfs = lfs - 0.25_dp
end do
rowh = lfs*1.25_dp
bh = nr*rowh + 2.0_dp
! the box the legend is placed in: the axes, or the anchor point
if (present(bbox_to_anchor)) then
   bx0 = a%x0 + bbox_to_anchor(1)*(a%x1 - a%x0); bx1 = bx0
   by0 = a%y1 - bbox_to_anchor(2)*(a%y1 - a%y0); by1 = by0
else
   bx0 = a%x0; bx1 = a%x1; by0 = a%y0; by1 = a%y1
end if
lc0 = trim(loc)
if (lc0 == 'best') then
   lc0 = 'upper right'
   if (present(px) .and. present(py)) then
      best_bad = huge(1.0_dp)
      do k = 1, size(BEST_ORDER)
         call legend_xy(trim(BEST_ORDER(k)), bx, by)
         bad = legend_badness(bx, by, bw, bh, px, py)
         if (bad < best_bad) then
            best_bad = bad
            lc0 = trim(BEST_ORDER(k))
         end if
         if (bad == 0.0_dp) exit
      end do
   end if
end if
call legend_xy(lc0, bx, by)
if (present(framealpha)) then
   call cv_rect(c, bx, by, bw, bh, '#ffffff', '#cccccc', 0.3_dp, framealpha)
else
   call cv_rect(c, bx, by, bw, bh, '#ffffff', '#cccccc', 0.3_dp)
end if
colx(1) = bx
do k = 2, nc
   colx(k) = colx(k - 1) + colw(k - 1) + 13.0_dp + gap
end do
do j = 1, n
   xc = colx(jcol(j))
   ty = by + 1.0_dp + (jrow(j) - 0.5_dp)*rowh
   kind = 1
   if (present(kinds)) kind = kinds(j)
   if (kind == 2) then
      call cv_rect(c, xc + 2.5_dp, ty - 0.3_dp*lfs, 6.0_dp, 0.75_dp*lfs, trim(colors(j)))
   else
      call cv_line(c, xc + 2.0_dp, ty, xc + 9.0_dp, ty, trim(colors(j)), 1.0_dp)
   end if
   call cv_text(c, xc + 11.0_dp, ty + 0.35_dp*lfs, trim(labels(j)), lfs)
end do
contains
subroutine legend_xy(lc, x, y)
! top-left corner of the box at location lc inside [bx0, bx1] x [by0, by1] (2 pt padding),
! kept on the canvas
character(len=*), intent(in) :: lc
real(dp), intent(out) :: x, y
select case (lc)
case ('upper left', 'upper right', 'upper center')
   y = by0 + 2.0_dp
case ('center left', 'center right', 'right', 'center')
   y = 0.5_dp*(by0 + by1 - bh)
case default
   y = by1 - bh - 2.0_dp
end select
select case (lc)
case ('upper right', 'lower right', 'center right', 'right')
   x = bx1 - bw - 2.0_dp
case ('upper center', 'lower center', 'center')
   x = 0.5_dp*(bx0 + bx1 - bw)
case default
   x = bx0 + 2.0_dp
end select
if (x + bw > c%w) x = c%w - bw
if (x < 0.0_dp) x = 0.0_dp
if (y + bh > c%h) y = c%h - bh
if (y < 0.0_dp) y = 0.0_dp
end subroutine legend_xy
end subroutine draw_legend

real(dp) function legend_badness(bx, by, bw, bh, px, py) result(bad)
! matplotlib legend 'best' badness of the box [bx, bx + bw] x [by, by + bh]: the vertices inside
! plus the polylines (runs of two or more points of px, py between NaNs) that cross it
real(dp), intent(in) :: bx, by, bw, bh, px(:), py(:)
integer :: i, run
logical :: hit
bad = 0.0_dp
hit = .false.
run = 0
do i = 1, size(px) + 1
   if (i > size(px)) then
      if (hit .and. run >= 2) bad = bad + 1.0_dp
      exit
   end if
   if (is_nan(px(i)) .or. is_nan(py(i))) then
      if (hit .and. run >= 2) bad = bad + 1.0_dp
      hit = .false.; run = 0
      cycle
   end if
   if (px(i) >= bx .and. px(i) <= bx + bw .and. py(i) >= by .and. py(i) <= by + bh) then
      bad = bad + 1.0_dp
      hit = .true.
   else if (run >= 1 .and. .not. hit) then
      hit = seg_hits_box(px(i - 1), py(i - 1), px(i), py(i), bx, by, bx + bw, by + bh)
   end if
   run = run + 1
end do
end function legend_badness

logical function seg_hits_box(xa, ya, xb, yb, x0, y0, x1, y1) result(hit)
! Liang-Barsky test of the segment (xa, ya)-(xb, yb) against the box [x0, x1] x [y0, y1]
real(dp), intent(in) :: xa, ya, xb, yb, x0, y0, x1, y1
real(dp) :: t0, t1, p(4), q(4), r
integer :: k
t0 = 0.0_dp; t1 = 1.0_dp
p(1) = -(xb - xa); p(2) = xb - xa; p(3) = -(yb - ya); p(4) = yb - ya
q(1) = xa - x0; q(2) = x1 - xa; q(3) = ya - y0; q(4) = y1 - ya
hit = .false.
do k = 1, 4
   if (p(k) == 0.0_dp) then
      if (q(k) < 0.0_dp) return
   else
      r = q(k)/p(k)
      if (p(k) < 0.0_dp) then
         t0 = max(t0, r)
      else
         t1 = min(t1, r)
      end if
      if (t0 > t1) return
   end if
end do
hit = .true.
end function seg_hits_box

subroutine pt_add(px, py, np, x, y)
! append the point (x, y) (NaN = polyline break) to the growable arrays px(1:np), py(1:np)
real(dp), allocatable, intent(inout) :: px(:), py(:)
integer, intent(inout) :: np
real(dp), intent(in) :: x, y
real(dp), allocatable :: tx(:), ty(:)
if (.not. allocated(px)) then
   allocate (px(256), py(256))
   np = 0
end if
if (np == size(px)) then
   allocate (tx(2*np), ty(2*np))
   tx(1:np) = px(1:np); ty(1:np) = py(1:np)
   call move_alloc(tx, px); call move_alloc(ty, py)
end if
np = np + 1
px(np) = x; py(np) = y
end subroutine pt_add

subroutine pt_add_rect(px, py, np, x, y, w, h)
! the corners and the centre of a rectangle (a patch, for the legend 'best' search), unconnected
real(dp), allocatable, intent(inout) :: px(:), py(:)
integer, intent(inout) :: np
real(dp), intent(in) :: x, y, w, h
call pt_add(px, py, np, x, y); call pt_add(px, py, np, nan(), nan())
call pt_add(px, py, np, x + w, y); call pt_add(px, py, np, nan(), nan())
call pt_add(px, py, np, x, y + h); call pt_add(px, py, np, nan(), nan())
call pt_add(px, py, np, x + w, y + h); call pt_add(px, py, np, nan(), nan())
call pt_add(px, py, np, x + 0.5_dp*w, y + 0.5_dp*h); call pt_add(px, py, np, nan(), nan())
end subroutine pt_add_rect

subroutine emit_series(c, a, xs, ys, color, lw, dash)
! one data series as polylines, broken at NaNs and decimated to first / min / max / last per
! horizontal quarter-point bucket when it is much denser than the plot width
type(canvas_t), intent(inout) :: c
type(axes_t), intent(in) :: a
real(dp), intent(in) :: xs(:), ys(:)
character(len=*), intent(in) :: color
real(dp), intent(in) :: lw
logical, intent(in), optional :: dash
real(dp), allocatable :: px(:), py(:)
integer :: i, n, k, kb, imin, imax, ifirst
real(dp) :: bucket, cur, x
logical :: dense
n = size(xs)
allocate (px(4*n + 4), py(4*n + 4))
dense = n > 4*nint(a%x1 - a%x0)
k = 0
i = 1
do while (i <= n)
   if (is_nan(ys(i))) then
      if (k >= 2) call cv_polyline(c, px(1:k), py(1:k), color, lw, dash)
      if (k == 1) call cv_rect(c, px(1) - 0.3_dp*lw, py(1) - 0.3_dp*lw, 0.6_dp*lw, 0.6_dp*lw, color)
      k = 0
      i = i + 1
      cycle
   end if
   if (.not. dense) then
      k = k + 1
      px(k) = ax_x(a, xs(i)); py(k) = ax_y(a, ys(i))
      i = i + 1
   else
      x = ax_x(a, xs(i))
      cur = floor(x*4.0_dp)
      ifirst = i; imin = i; imax = i
      kb = i
      do while (kb + 1 <= n)
         if (is_nan(ys(kb + 1))) exit
         bucket = floor(ax_x(a, xs(kb + 1))*4.0_dp)
         if (bucket /= cur) exit
         kb = kb + 1
         if (ys(kb) < ys(imin)) imin = kb
         if (ys(kb) > ys(imax)) imax = kb
      end do
      k = k + 1; px(k) = ax_x(a, xs(ifirst)); py(k) = ax_y(a, ys(ifirst))
      if (imin < imax) then
         if (imin /= ifirst) then
            k = k + 1; px(k) = ax_x(a, xs(imin)); py(k) = ax_y(a, ys(imin))
         end if
         if (imax /= ifirst .and. imax /= kb) then
            k = k + 1; px(k) = ax_x(a, xs(imax)); py(k) = ax_y(a, ys(imax))
         end if
      else
         if (imax /= ifirst) then
            k = k + 1; px(k) = ax_x(a, xs(imax)); py(k) = ax_y(a, ys(imax))
         end if
         if (imin /= ifirst .and. imin /= kb) then
            k = k + 1; px(k) = ax_x(a, xs(imin)); py(k) = ax_y(a, ys(imin))
         end if
      end if
      if (kb /= ifirst) then
         k = k + 1; px(k) = ax_x(a, xs(kb)); py(k) = ax_y(a, ys(kb))
      end if
      i = kb + 1
   end if
end do
if (k >= 2) call cv_polyline(c, px(1:k), py(1:k), color, lw, dash)
if (k == 1) call cv_rect(c, px(1) - 0.6_dp, py(1) - 0.6_dp, 1.2_dp, 1.2_dp, color)
end subroutine emit_series

subroutine data_range(y, lo, hi)
real(dp), intent(in) :: y(:, :)
real(dp), intent(out) :: lo, hi
logical, allocatable :: ok(:, :)
ok = is_finite(y)
if (any(ok)) then
   lo = minval(y, mask=ok)
   hi = maxval(y, mask=ok)
else
   lo = 0.0_dp; hi = 1.0_dp
end if
if (hi <= lo) then
   if (lo == 0.0_dp) then
      lo = -1.0_dp; hi = 1.0_dp
   else
      lo = lo - 0.05_dp*abs(lo); hi = hi + 0.05_dp*abs(hi)
   end if
end if
end subroutine data_range

! ================================================================ charts

subroutine chart_lines(c, dates, y, labels, title, yfmt, fs, legend_loc, y_min, y_max, &
   shade_start, shade_end, shade_colors, zero_line, colors, x_date_freq, date_format, &
   line_widths, dashed, d_min, d_max, legend_ncols, legend_framealpha, legend_bbox, shade_alpha)
! plot_time_series: one line per column of y(t, n) on dates, legend labels, optional y limits
! (y_min / y_max, NaN = free), regime shading rectangles [shade_start(k), shade_end(k)] in
! shade_colors(k) drawn transparent at shade_alpha (default 0.3, the alpha of
! add_bnb_regime_shadows' axvspan), a dashed zero line, x ticks at x_date_freq ('YE', 'QE',
! 'ME'); legend_loc (default 'upper left', 'best' searches the data), legend_ncols,
! legend_framealpha and legend_bbox (bbox_to_anchor in axes fractions) as draw_legend
type(canvas_t), intent(inout) :: c
integer, intent(in) :: dates(:)
real(dp), intent(in) :: y(:, :)
character(len=*), intent(in) :: labels(:), title, yfmt
real(dp), intent(in) :: fs
character(len=*), intent(in), optional :: legend_loc, x_date_freq, date_format
real(dp), intent(in), optional :: y_min, y_max
integer, intent(in), optional :: shade_start(:), shade_end(:), d_min, d_max
character(len=*), intent(in), optional :: shade_colors(:), colors(:)
logical, intent(in), optional :: zero_line
real(dp), intent(in), optional :: line_widths(:)
logical, intent(in), optional :: dashed(:)
integer, intent(in), optional :: legend_ncols
real(dp), intent(in), optional :: legend_framealpha, legend_bbox(2), shade_alpha
type(axes_t) :: a
real(dp) :: ytop, lo, hi, labw, xs(size(dates)), lw, salpha
real(dp), allocatable :: ticks(:), ppx(:), ppy(:)
character(len=7), allocatable :: cols(:)
character(len=:), allocatable :: loc, xf, df
integer :: j, k, n, dlo, dhi, np, i
logical :: dsh
n = size(y, 2)
loc = 'upper left'; if (present(legend_loc)) loc = legend_loc
xf = 'YE'; if (present(x_date_freq)) xf = x_date_freq
df = '%b-%y'; if (present(date_format)) df = date_format
allocate (cols(n))
do j = 1, n
   cols(j) = palette_color(j)
   if (present(colors)) cols(j) = colors(j)
end do
call chart_title(c, title, fs, ytop)
if (size(dates) == 0) then
   call cv_text(c, 0.5_dp*c%w, 0.5_dp*(ytop + c%h), 'no data', fs, 'middle')
   return
end if
call data_range(y, lo, hi)
if (present(y_min)) then
   if (.not. is_nan(y_min)) lo = min(y_min, hi - 1.0e-9_dp)
end if
if (present(y_max)) then
   if (.not. is_nan(y_max)) hi = max(y_max, lo + 1.0e-9_dp)
end if
if (present(zero_line)) then
   if (zero_line) then
      lo = min(lo, 0.0_dp); hi = max(hi, 0.0_dp)
   end if
end if
if (hi - lo < 1.0e-12_dp) hi = lo + 1.0_dp
! headroom of 5% at the free ends, as matplotlib's margins
if (.not. present(y_min)) then
   lo = lo - 0.05_dp*(hi - lo)
else if (is_nan(y_min)) then
   lo = lo - 0.05_dp*(hi - lo)
end if
if (.not. present(y_max)) then
   hi = hi + 0.05_dp*(hi - lo)
else if (is_nan(y_max)) then
   hi = hi + 0.05_dp*(hi - lo)
end if
call y_axis_layout(lo, hi, yfmt, fs, ticks, labw)
dlo = dates(1); dhi = dates(size(dates))
if (present(d_min)) dlo = d_min
if (present(d_max)) dhi = d_max
a%x0 = labw + 4.0_dp; a%x1 = c%w - 3.0_dp
a%y0 = ytop + 1.0_dp; a%y1 = c%h - fs - 4.0_dp
a%xmin = real(dlo, dp); a%xmax = real(max(dhi, dlo + 1), dp)
a%ymin = lo; a%ymax = hi
salpha = 0.3_dp
if (present(shade_alpha)) salpha = shade_alpha
if (present(shade_start) .and. present(shade_end) .and. present(shade_colors)) then
   do k = 1, size(shade_start)
      if (shade_end(k) < dlo .or. shade_start(k) > dhi) cycle
      call cv_rect(c, ax_x(a, real(max(shade_start(k), dlo), dp)), a%y0, &
         ax_x(a, real(min(shade_end(k), dhi), dp)) - ax_x(a, real(max(shade_start(k), dlo), dp)), &
         a%y1 - a%y0, trim(shade_colors(k)), alpha=salpha)
   end do
end if
call draw_y_axis(c, a, ticks, yfmt, fs)
if (xf == 'none') then
   call draw_num_axis(c, a, fs)
else
   call draw_date_axis(c, a, dlo, dhi, xf, df, fs)
end if
if (present(zero_line)) then
   if (zero_line .and. lo < 0.0_dp .and. hi > 0.0_dp) &
      call cv_line(c, a%x0, ax_y(a, 0.0_dp), a%x1, ax_y(a, 0.0_dp), '#555555', 0.4_dp, .true.)
end if
xs = real(dates, dp)
do j = 1, n
   lw = 0.6_dp
   if (present(line_widths)) lw = line_widths(j)
   dsh = .false.
   if (present(dashed)) dsh = dashed(j)
   call emit_series(c, a, xs, y(:, j), cols(j), lw, dsh)
end do
call cv_rect(c, a%x0, a%y0, a%x1 - a%x0, a%y1 - a%y0, stroke='#999999', width=0.3_dp)
if (loc == 'best') then
   np = 0
   do j = 1, n
      do i = 1, size(dates)
         if (is_finite(y(i, j))) then
            call pt_add(ppx, ppy, np, ax_x(a, xs(i)), ax_y(a, y(i, j)))
         else
            call pt_add(ppx, ppy, np, nan(), nan())
         end if
      end do
      call pt_add(ppx, ppy, np, nan(), nan())
   end do
   call draw_legend(c, a, labels, cols, fs - 0.5_dp, loc, ncols=legend_ncols, &
      framealpha=legend_framealpha, bbox_to_anchor=legend_bbox, px=ppx(1:np), py=ppy(1:np))
else
   call draw_legend(c, a, labels, cols, fs - 0.5_dp, loc, ncols=legend_ncols, &
      framealpha=legend_framealpha, bbox_to_anchor=legend_bbox)
end if
end subroutine chart_lines

subroutine chart_bands(c, dates, est, lower, upper, title, ylabel, yfmt, fs, est_label, &
   band_label, cmp_lower, cmp_upper, cmp_label, legend_loc, legend_ncols, legend_framealpha, &
   legend_bbox)
! expanding / rolling inference panel: fill_between(ci_lower, ci_upper) (opaque '#c8dff1' as
! qis, which passes no alpha), the estimate line, optional dashed comparison bounds and a dashed
! zero line; legend at legend_loc (default 'upper left') with the draw_legend options
type(canvas_t), intent(inout) :: c
integer, intent(in) :: dates(:)
real(dp), intent(in) :: est(:), lower(:), upper(:)
character(len=*), intent(in) :: title, ylabel, yfmt, est_label, band_label
real(dp), intent(in) :: fs
real(dp), intent(in), optional :: cmp_lower(:), cmp_upper(:)
character(len=*), intent(in), optional :: cmp_label
character(len=*), intent(in), optional :: legend_loc
integer, intent(in), optional :: legend_ncols
real(dp), intent(in), optional :: legend_framealpha, legend_bbox(2)
type(axes_t) :: a
real(dp) :: ytop, lo, hi, labw
real(dp), allocatable :: ticks(:), all(:, :), px(:), py(:), ppx(:), ppy(:)
character(len=64) :: labs(3)
character(len=7) :: cols(3)
character(len=:), allocatable :: loc
integer :: i, n, k, nl, i0, np, j
loc = 'upper left'; if (present(legend_loc)) loc = legend_loc
n = size(dates)
call chart_title(c, title, fs, ytop)
if (n == 0 .or. .not. any(is_finite(est))) then
   call cv_text(c, 0.5_dp*c%w, 0.5_dp*(ytop + c%h), 'Insufficient eligible history', fs, 'middle')
   return
end if
if (present(cmp_lower)) then
   allocate (all(n, 6))
   all(:, 4) = cmp_lower; all(:, 5) = cmp_upper; all(:, 6) = est
else
   allocate (all(n, 3))
end if
all(:, 1) = est; all(:, 2) = lower; all(:, 3) = upper
call data_range(all, lo, hi)
lo = min(lo, 0.0_dp); hi = max(hi, 0.0_dp)
lo = lo - 0.05_dp*(hi - lo); hi = hi + 0.05_dp*(hi - lo)
call y_axis_layout(lo, hi, yfmt, fs, ticks, labw)
a%x0 = labw + 4.0_dp + fs*1.3_dp; a%x1 = c%w - 3.0_dp
a%y0 = ytop + 1.0_dp; a%y1 = c%h - fs - 4.0_dp
a%xmin = real(dates(1), dp); a%xmax = real(max(dates(n), dates(1) + 1), dp)
a%ymin = lo; a%ymax = hi
call draw_y_axis(c, a, ticks, yfmt, fs)
call draw_date_axis(c, a, dates(1), dates(n), 'YE', '%Y', fs)
call cv_text(c, 1.0_dp + fs, 0.5_dp*(a%y0 + a%y1), ylabel, fs, 'middle', rotate=.true.)
! band polygons over runs of finite bounds
allocate (px(2*n), py(2*n))
i = 1
do while (i <= n)
   if (.not. (is_finite(lower(i)) .and. is_finite(upper(i)))) then
      i = i + 1
      cycle
   end if
   i0 = i
   do while (i <= n)
      if (.not. (is_finite(lower(i)) .and. is_finite(upper(i)))) exit
      i = i + 1
   end do
   k = 0
   do nl = i0, i - 1
      k = k + 1; px(k) = ax_x(a, real(dates(nl), dp)); py(k) = ax_y(a, upper(nl))
   end do
   do nl = i - 1, i0, -1
      k = k + 1; px(k) = ax_x(a, real(dates(nl), dp)); py(k) = ax_y(a, lower(nl))
   end do
   if (k >= 3) call cv_polygon(c, px(1:k), py(1:k), '#c8dff1')
end do
call cv_line(c, a%x0, ax_y(a, 0.0_dp), a%x1, ax_y(a, 0.0_dp), '#666666', 0.5_dp, .true.)
nl = 1
labs(1) = band_label; cols(1) = '#c8dff1'
if (present(cmp_lower)) then
   call emit_series(c, a, real(dates, dp), cmp_lower, '#ba7539', 0.6_dp, .true.)
   call emit_series(c, a, real(dates, dp), cmp_upper, '#ba7539', 0.6_dp, .true.)
   nl = nl + 1; labs(nl) = cmp_label; cols(nl) = '#ba7539'
end if
call emit_series(c, a, real(dates, dp), est, '#1764a0', 0.9_dp)
nl = nl + 1; labs(nl) = est_label; cols(nl) = '#1764a0'
call cv_rect(c, a%x0, a%y0, a%x1 - a%x0, a%y1 - a%y0, stroke='#999999', width=0.3_dp)
if (loc == 'best') then
   np = 0
   do j = 1, size(all, 2)
      do i = 1, n
         if (is_finite(all(i, j))) then
            call pt_add(ppx, ppy, np, ax_x(a, real(dates(i), dp)), ax_y(a, all(i, j)))
         else
            call pt_add(ppx, ppy, np, nan(), nan())
         end if
      end do
      call pt_add(ppx, ppy, np, nan(), nan())
   end do
   call draw_legend(c, a, labs(1:nl), cols(1:nl), fs - 0.5_dp, loc, [2, (1, i = 2, nl)], &
      ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox, px=ppx(1:np), py=ppy(1:np))
else
   call draw_legend(c, a, labs(1:nl), cols(1:nl), fs - 0.5_dp, loc, [2, (1, i = 2, nl)], &
      ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox)
end if
end subroutine chart_bands

subroutine chart_hbars(c, values, categories, title, vfmt, fs, colors, series, series_colors, &
   legend_loc, legend_ncols, legend_framealpha, legend_bbox)
! plot_vbars: horizontal bars, one row per category, value labels at the bar ends; values may
! have several columns (series side by side within a row, series_colors / series names, legend
! at legend_loc, default 'lower right', with the draw_legend options)
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: values(:, :)
character(len=*), intent(in) :: categories(:), title, vfmt
real(dp), intent(in) :: fs
character(len=*), intent(in), optional :: colors(:), series(:), series_colors(:)
character(len=*), intent(in), optional :: legend_loc
integer, intent(in), optional :: legend_ncols
real(dp), intent(in), optional :: legend_framealpha, legend_bbox(2)
type(axes_t) :: a
real(dp) :: ytop, lo, hi, labw, catw, rowh, bh, yc, x0b, x1b, vw
real(dp), allocatable :: ticks(:), ppx(:), ppy(:)
character(len=7) :: col
integer :: i, j, n, m, np
character(len=:), allocatable :: s, loc
loc = 'lower right'; if (present(legend_loc)) loc = legend_loc
np = 0
n = size(values, 1)
m = size(values, 2)
call chart_title(c, title, fs, ytop)
if (n == 0) return
call data_range(values, lo, hi)
lo = min(lo, 0.0_dp); hi = max(hi, 0.0_dp)
if (hi - lo < 1.0e-12_dp) hi = lo + 1.0_dp
vw = 0.0_dp
do i = 1, n
   do j = 1, m
      if (is_finite(values(i, j))) vw = max(vw, text_width(fmt_py(values(i, j), vfmt), fs - 0.5_dp))
   end do
end do
catw = 0.0_dp
do i = 1, n
   catw = max(catw, text_width(trim(categories(i)), fs))
end do
a%x0 = catw + 4.0_dp; a%x1 = c%w - 3.0_dp
a%y0 = ytop + 1.0_dp; a%y1 = c%h - fs - 4.0_dp
! leave room for the value labels on both sides
lo = lo - (hi - lo)*vw/max(10.0_dp, a%x1 - a%x0 - 2*vw)*merge(1.0_dp, 0.0_dp, lo < 0)
hi = hi + (hi - lo)*vw/max(10.0_dp, a%x1 - a%x0 - 2*vw)*merge(1.0_dp, 0.0_dp, hi > 0)
a%xmin = lo; a%xmax = hi; a%ymin = 0.0_dp; a%ymax = real(n, dp)
call nice_ticks(lo, hi, 4, ticks)
labw = 0.0_dp
do i = 1, size(ticks)
   if (ticks(i) < lo .or. ticks(i) > hi) cycle
   call cv_line(c, ax_x(a, ticks(i)), a%y0, ax_x(a, ticks(i)), a%y1, '#e5e5e5', 0.3_dp)
   call cv_text(c, ax_x(a, ticks(i)), a%y1 + fs + 1.0_dp, fmt_py(ticks(i), vfmt), fs - 0.5_dp, 'middle')
end do
rowh = (a%y1 - a%y0)/n
bh = 0.6_dp*rowh/m
do i = 1, n
   yc = a%y0 + (i - 0.5_dp)*rowh
   call cv_text(c, a%x0 - 2.0_dp, yc + 0.35_dp*fs, trim(categories(i)), fs, 'end')
   do j = 1, m
      if (.not. is_finite(values(i, j))) cycle
      col = palette_color(j)
      if (present(colors)) col = colors(i)
      if (present(series_colors)) col = series_colors(j)
      x0b = ax_x(a, 0.0_dp); x1b = ax_x(a, values(i, j))
      call cv_rect(c, min(x0b, x1b), yc - 0.3_dp*rowh + (j - 1)*bh, abs(x1b - x0b), bh, col)
      if (loc == 'best') call pt_add_rect(ppx, ppy, np, min(x0b, x1b), yc - 0.3_dp*rowh + (j - 1)*bh, &
         abs(x1b - x0b), bh)
      s = fmt_py(values(i, j), vfmt)
      if (values(i, j) >= 0) then
         call cv_text(c, x1b + 1.0_dp, yc - 0.3_dp*rowh + (j - 0.5_dp)*bh + 0.35_dp*(fs - 0.5_dp), &
            s, fs - 0.5_dp)
      else
         call cv_text(c, x1b - 1.0_dp, yc - 0.3_dp*rowh + (j - 0.5_dp)*bh + 0.35_dp*(fs - 0.5_dp), &
            s, fs - 0.5_dp, 'end')
      end if
   end do
end do
call cv_line(c, ax_x(a, 0.0_dp), a%y0, ax_x(a, 0.0_dp), a%y1, '#555555', 0.4_dp)
call cv_rect(c, a%x0, a%y0, a%x1 - a%x0, a%y1 - a%y0, stroke='#999999', width=0.3_dp)
if (present(series) .and. present(series_colors)) then
   if (np > 0) then
      call draw_legend(c, a, series, series_colors, fs - 0.5_dp, loc, [(2, i = 1, m)], &
         ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox, px=ppx(1:np), py=ppy(1:np))
   else
      call draw_legend(c, a, series, series_colors, fs - 0.5_dp, loc, [(2, i = 1, m)], &
         ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox)
   end if
end if
end subroutine chart_hbars

subroutine chart_stacked_bars(c, data, categories, series, colors, title, vfmt, fs, add_totals, &
   add_values, legend_loc, stacked, legend_ncols, legend_framealpha, legend_bbox, reverse_legend, &
   total_lines, y_min, y_max)
! plot_bars: vertical bars per category with the series stacked (positives up, negatives down)
! or side by side (stacked = False), value labels in the segments, totals above the bars
! (total_lines: plot_bars(totals=..., annotate_totals=False), a black line at each total);
! y_min / y_max fix the y limits (set_y_limits; bars are clipped to them); legend at legend_loc
! (default 'upper right') with the draw_legend options
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: data(:, :)
character(len=*), intent(in) :: categories(:), series(:), colors(:), title, vfmt
real(dp), intent(in) :: fs
logical, intent(in), optional :: add_totals, add_values, stacked, reverse_legend, total_lines
character(len=*), intent(in), optional :: legend_loc
integer, intent(in), optional :: legend_ncols
real(dp), intent(in), optional :: legend_framealpha, legend_bbox(2), y_min, y_max
type(axes_t) :: a
real(dp) :: ytop, lo, hi, labw, colw, bw, pos, neg, v, xc, ybase, ytopb, maxcat, catfs, yb, yt
real(dp), allocatable :: ticks(:), tot(:), ppx(:), ppy(:)
integer :: i, j, n, m, np
logical :: tots, vals, stk, tlines
character(len=:), allocatable :: loc
n = size(data, 1)
m = size(data, 2)
c%bar_data = data
if (allocated(c%bar_categories)) deallocate (c%bar_categories)
if (allocated(c%bar_series)) deallocate (c%bar_series)
allocate (c%bar_categories(n), c%bar_series(m))
do i = 1, n
   c%bar_categories(i) = categories(i)
end do
do j = 1, m
   c%bar_series(j) = series(j)
end do
c%bar_format = vfmt
tlines = .false.; if (present(total_lines)) tlines = total_lines
tots = .true.; if (present(add_totals)) tots = add_totals
vals = .true.; if (present(add_values)) vals = add_values
stk = .true.; if (present(stacked)) stk = stacked
loc = 'upper right'; if (present(legend_loc)) loc = legend_loc
np = 0
call chart_title(c, title, fs, ytop)
if (n == 0) return
allocate (tot(n))
lo = 0.0_dp; hi = 0.0_dp
do i = 1, n
   pos = 0.0_dp; neg = 0.0_dp
   do j = 1, m
      v = data(i, j)
      if (.not. is_finite(v)) cycle
      if (stk) then
         if (v > 0) then
            pos = pos + v
         else
            neg = neg + v
         end if
      else
         pos = max(pos, v); neg = min(neg, v)
      end if
   end do
   tot(i) = sum(data(i, :), mask=is_finite(data(i, :)))
   lo = min(lo, neg, tot(i)); hi = max(hi, pos, tot(i))
end do
if (hi - lo < 1.0e-12_dp) hi = lo + 1.0_dp
hi = hi + 0.12_dp*(hi - lo)
if (lo < 0) lo = lo - 0.05_dp*(hi - lo)
if (present(y_min)) lo = y_min
if (present(y_max)) hi = y_max
if (hi - lo < 1.0e-12_dp) hi = lo + 1.0_dp
call y_axis_layout(lo, hi, vfmt, fs, ticks, labw)
maxcat = 0.0_dp
do i = 1, n
   maxcat = max(maxcat, text_width(trim(categories(i)), fs))
end do
a%x0 = labw + 4.0_dp; a%x1 = c%w - 3.0_dp
colw = (a%x1 - a%x0)/n
! rotate the category labels when they do not fit horizontally (x_rotation=90)
catfs = fs
a%y0 = ytop + 1.0_dp
if (maxcat > 0.95_dp*colw) then
   a%y1 = c%h - min(maxcat, 0.4_dp*c%h) - 3.0_dp
else
   a%y1 = c%h - fs - 4.0_dp
end if
a%xmin = 0.0_dp; a%xmax = real(n, dp); a%ymin = lo; a%ymax = hi
call draw_y_axis(c, a, ticks, vfmt, fs)
bw = 0.7_dp*colw
do i = 1, n
   xc = a%x0 + (i - 0.5_dp)*colw
   if (maxcat > 0.95_dp*colw) then
      call cv_text(c, xc + 0.35_dp*catfs, a%y1 + 2.0_dp, trim(categories(i)), catfs, 'end', rotate=.true.)
   else
      call cv_text(c, xc, a%y1 + catfs + 1.0_dp, trim(categories(i)), catfs, 'middle')
   end if
   pos = 0.0_dp; neg = 0.0_dp
   do j = 1, m
      v = data(i, j)
      if (.not. is_finite(v)) cycle
      if (stk) then
         if (v >= 0) then
            ybase = pos; pos = pos + v
         else
            ybase = neg; neg = neg + v
         end if
         ytopb = ybase + v
         yb = min(max(ybase, lo), hi); yt = min(max(ytopb, lo), hi)
         call cv_rect(c, xc - 0.5_dp*bw, ax_y(a, max(yb, yt)), bw, &
            abs(ax_y(a, yb) - ax_y(a, yt)), trim(colors(j)), '#ffffff', 0.2_dp)
         if (loc == 'best') call pt_add_rect(ppx, ppy, np, xc - 0.5_dp*bw, ax_y(a, max(yb, yt)), &
            bw, abs(ax_y(a, yb) - ax_y(a, yt)))
         if (vals .and. abs(ax_y(a, yb) - ax_y(a, yt)) > fs) &
            call cv_text(c, xc, 0.5_dp*(ax_y(a, yb) + ax_y(a, yt)) + 0.35_dp*(fs - 1), &
               fmt_py(v, vfmt), fs - 1.0_dp, 'middle', merge('#ffffff', '#000000', j == m .and. m == 3))
      else
         yb = min(max(0.0_dp, lo), hi); yt = min(max(v, lo), hi)
         call cv_rect(c, xc - 0.5_dp*bw + (j - 1)*bw/m, ax_y(a, max(yb, yt)), bw/m, &
            abs(ax_y(a, yb) - ax_y(a, yt)), trim(colors(j)))
         if (loc == 'best') call pt_add_rect(ppx, ppy, np, xc - 0.5_dp*bw + (j - 1)*bw/m, &
            ax_y(a, max(yb, yt)), bw/m, abs(ax_y(a, yb) - ax_y(a, yt)))
         if (vals) call cv_text(c, xc - 0.5_dp*bw + (j - 0.5_dp)*bw/m, &
            merge(ax_y(a, v) - 1.0_dp, ax_y(a, v) + fs, v >= 0), fmt_py(v, vfmt), fs - 1.0_dp, 'middle')
      end if
   end do
   if (tots .and. stk) call cv_text(c, xc, ax_y(a, max(pos, tot(i))) - 1.5_dp, fmt_py(tot(i), vfmt), &
      fs - 0.5_dp, 'middle', bold=.true.)
   if (tlines .and. tot(i) >= lo .and. tot(i) <= hi) call cv_line(c, xc - 0.5_dp*bw, ax_y(a, tot(i)), &
      xc + 0.5_dp*bw, ax_y(a, tot(i)), '#000000', 0.5_dp)
end do
if (lo < 0.0_dp) call cv_line(c, a%x0, ax_y(a, 0.0_dp), a%x1, ax_y(a, 0.0_dp), '#555555', 0.4_dp)
call cv_rect(c, a%x0, a%y0, a%x1 - a%x0, a%y1 - a%y0, stroke='#999999', width=0.3_dp)
if (m > 1 .or. loc /= 'none') then
   block
      ! plot_bars(reverse_columns=True): the legend lists the top of the stack first
      character(len=len(series)) :: ser(size(series))
      character(len=len(colors)) :: col(size(series))
      integer :: jj
      do jj = 1, size(series)
         ser(jj) = series(jj)
         col(jj) = colors(min(jj, size(colors)))
      end do
      if (present(reverse_legend)) then
         if (reverse_legend) then
            ser = ser(size(ser):1:-1)
            col = col(size(col):1:-1)
         end if
      end if
      if (np > 0) then
         call draw_legend(c, a, ser, col, fs - 0.5_dp, loc, [(2, i = 1, m)], &
            ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox, px=ppx(1:np), py=ppy(1:np))
      else
         call draw_legend(c, a, ser, col, fs - 0.5_dp, loc, [(2, i = 1, m)], &
            ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox)
      end if
   end block
end if
end subroutine chart_stacked_bars

subroutine chart_stack_ts(c, dates, w, names, labels, title, yfmt, fs, x_date_freq, legend_loc, &
   legend_ncols, legend_framealpha, legend_bbox)
! plot_asset_stack(use_bar_plot=True): exposures w(t, n) as stacked bars per date, positive
! weights stacked upwards and negative weights downwards; legend at legend_loc (default 'upper
! left'; qis plot_asset_stack uses 'upper center' with legend_bbox = (0.5, 1.05)) with the
! draw_legend options
type(canvas_t), intent(inout) :: c
integer, intent(in) :: dates(:)
real(dp), intent(in) :: w(:, :)
character(len=*), intent(in) :: names(:), labels(:), title, yfmt
real(dp), intent(in) :: fs
character(len=*), intent(in), optional :: x_date_freq
character(len=*), intent(in), optional :: legend_loc
integer, intent(in), optional :: legend_ncols
real(dp), intent(in), optional :: legend_framealpha, legend_bbox(2)
type(axes_t) :: a
real(dp) :: ytop, lo, hi, labw, pos, neg, v, bw, xc, ybase
real(dp), allocatable :: ticks(:), ppx(:), ppy(:)
character(len=7), allocatable :: cols(:)
integer :: i, j, nt, n, np
character(len=:), allocatable :: xf, loc
loc = 'upper left'; if (present(legend_loc)) loc = legend_loc
np = 0
nt = size(dates)
n = size(w, 2)
xf = 'YE'; if (present(x_date_freq)) xf = x_date_freq
call chart_title(c, title, fs, ytop)
if (nt == 0) return
allocate (cols(n))
do j = 1, n
   cols(j) = palette_color(j)
end do
lo = 0.0_dp; hi = 0.0_dp
do i = 1, nt
   pos = sum(w(i, :), mask=is_finite(w(i, :)) .and. w(i, :) > 0)
   neg = sum(w(i, :), mask=is_finite(w(i, :)) .and. w(i, :) < 0)
   lo = min(lo, neg); hi = max(hi, pos)
end do
if (hi - lo < 1.0e-12_dp) hi = lo + 1.0_dp
hi = hi + 0.05_dp*(hi - lo)
call y_axis_layout(lo, hi, yfmt, fs, ticks, labw)
a%x0 = labw + 4.0_dp; a%x1 = c%w - 3.0_dp
a%y0 = ytop + 1.0_dp; a%y1 = c%h - fs - 4.0_dp
a%xmin = real(dates(1), dp); a%xmax = real(max(dates(nt), dates(1) + 1), dp)
a%ymin = lo; a%ymax = hi
call draw_y_axis(c, a, ticks, yfmt, fs)
call draw_date_axis(c, a, dates(1), dates(nt), xf, '%b-%y', fs)
bw = max(0.2_dp, 0.8_dp*(a%x1 - a%x0)/max(1, nt))
do i = 1, nt
   xc = ax_x(a, real(dates(i), dp))
   pos = 0.0_dp; neg = 0.0_dp
   do j = 1, n
      v = w(i, j)
      if (.not. is_finite(v) .or. v == 0.0_dp) cycle
      if (v > 0) then
         ybase = pos; pos = pos + v
      else
         ybase = neg; neg = neg + v
      end if
      call cv_rect(c, xc - 0.5_dp*bw, ax_y(a, max(ybase, ybase + v)), bw, &
         abs(ax_y(a, ybase) - ax_y(a, ybase + v)), cols(j))
      if (loc == 'best') call pt_add_rect(ppx, ppy, np, xc - 0.5_dp*bw, ax_y(a, max(ybase, ybase + v)), &
         bw, abs(ax_y(a, ybase) - ax_y(a, ybase + v)))
   end do
end do
call cv_rect(c, a%x0, a%y0, a%x1 - a%x0, a%y1 - a%y0, stroke='#999999', width=0.3_dp)
if (np > 0) then
   call draw_legend(c, a, labels, cols, fs - 0.5_dp, loc, [(2, i = 1, n)], &
      ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox, px=ppx(1:np), py=ppy(1:np))
else
   call draw_legend(c, a, labels, cols, fs - 0.5_dp, loc, [(2, i = 1, n)], &
      ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox)
end if
end subroutine chart_stack_ts

subroutine box_stats(x, q1, med, q3, wlo, whi)
! quartiles (linear interpolation, numpy default) and 1.5 IQR whiskers clipped to the data
real(dp), intent(in) :: x(:)
real(dp), intent(out) :: q1, med, q3, wlo, whi
real(dp), allocatable :: s(:)
real(dp) :: iqr
integer :: n
s = pack(x, is_finite(x))
n = size(s)
if (n == 0) then
   q1 = nan(); med = nan(); q3 = nan(); wlo = nan(); whi = nan()
   return
end if
call sort_real(s)
q1 = quant(s, 0.25_dp); med = quant(s, 0.5_dp); q3 = quant(s, 0.75_dp)
iqr = q3 - q1
wlo = minval(s, mask=s >= q1 - 1.5_dp*iqr)
whi = maxval(s, mask=s <= q3 + 1.5_dp*iqr)
contains
real(dp) function quant(v, p)
real(dp), intent(in) :: v(:), p
real(dp) :: h
integer :: k
h = (size(v) - 1)*p
k = floor(h)
if (k + 1 >= size(v)) then
   quant = v(size(v))
else
   quant = v(k + 1) + (h - k)*(v(k + 2) - v(k + 1))
end if
end function quant
end subroutine box_stats

subroutine sort_real(v)
real(dp), intent(inout) :: v(:)
integer :: i, j
real(dp) :: t
do i = 2, size(v)
   t = v(i)
   j = i - 1
   do while (j >= 1)
      if (v(j) <= t) exit
      v(j + 1) = v(j)
      j = j - 1
   end do
   v(j + 1) = t
end do
end subroutine sort_real

subroutine chart_boxplot(c, values, group_id, groups, hues, title, yfmt, fs, ylabel, hue_colors, &
   legend_loc, legend_ncols, legend_framealpha, legend_bbox)
! df_boxplot_by_hue_var: for each group (x category, e.g. regime) one box per hue (column of
! values, e.g. asset) of the rows with group_id == group (1-based); zero line, legend of hues at
! legend_loc (default 'upper left') with the draw_legend options
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: values(:, :)
integer, intent(in) :: group_id(:)
character(len=*), intent(in) :: groups(:), hues(:), title, yfmt
real(dp), intent(in) :: fs
character(len=*), intent(in), optional :: ylabel, hue_colors(:)
character(len=*), intent(in), optional :: legend_loc
integer, intent(in), optional :: legend_ncols
real(dp), intent(in), optional :: legend_framealpha, legend_bbox(2)
type(axes_t) :: a
real(dp) :: ytop, lo, hi, labw, colw, bw, xc, q1, med, q3, wlo, whi, xb
real(dp), allocatable :: ticks(:), sel(:), ppx(:), ppy(:)
character(len=7), allocatable :: cols(:)
character(len=:), allocatable :: loc
integer :: g, h, ng, nh, np
loc = 'upper left'; if (present(legend_loc)) loc = legend_loc
np = 0
ng = size(groups)
nh = size(values, 2)
call chart_title(c, title, fs, ytop)
if (size(values, 1) == 0) return
allocate (cols(nh))
do h = 1, nh
   cols(h) = palette_color(h)
   if (present(hue_colors)) cols(h) = hue_colors(h)
end do
call data_range(values, lo, hi)
lo = min(lo, 0.0_dp); hi = max(hi, 0.0_dp)
lo = lo - 0.05_dp*(hi - lo); hi = hi + 0.05_dp*(hi - lo)
call y_axis_layout(lo, hi, yfmt, fs, ticks, labw)
a%x0 = labw + 4.0_dp
if (present(ylabel)) a%x0 = a%x0 + fs*1.3_dp
a%x1 = c%w - 3.0_dp
a%y0 = ytop + 1.0_dp; a%y1 = c%h - fs - 4.0_dp
a%xmin = 0.0_dp; a%xmax = real(ng, dp); a%ymin = lo; a%ymax = hi
call draw_y_axis(c, a, ticks, yfmt, fs)
if (present(ylabel)) call cv_text(c, 1.0_dp + fs, 0.5_dp*(a%y0 + a%y1), ylabel, fs, 'middle', rotate=.true.)
call cv_line(c, a%x0, ax_y(a, 0.0_dp), a%x1, ax_y(a, 0.0_dp), '#555555', 0.4_dp, .true.)
colw = (a%x1 - a%x0)/ng
bw = 0.8_dp*colw/nh
do g = 1, ng
   xc = a%x0 + (g - 0.5_dp)*colw
   call cv_text(c, xc, a%y1 + fs + 1.0_dp, trim(groups(g)), fs, 'middle')
   do h = 1, nh
      sel = pack(values(:, h), group_id == g)
      if (size(sel) == 0) cycle
      call box_stats(sel, q1, med, q3, wlo, whi)
      if (is_nan(med)) cycle
      xb = xc - 0.4_dp*colw + (h - 0.5_dp)*bw
      call cv_line(c, xb, ax_y(a, wlo), xb, ax_y(a, q1), '#333333', 0.4_dp)
      call cv_line(c, xb, ax_y(a, q3), xb, ax_y(a, whi), '#333333', 0.4_dp)
      call cv_line(c, xb - 0.25_dp*bw, ax_y(a, wlo), xb + 0.25_dp*bw, ax_y(a, wlo), '#333333', 0.4_dp)
      call cv_line(c, xb - 0.25_dp*bw, ax_y(a, whi), xb + 0.25_dp*bw, ax_y(a, whi), '#333333', 0.4_dp)
      call cv_rect(c, xb - 0.4_dp*bw, ax_y(a, q3), 0.8_dp*bw, ax_y(a, q1) - ax_y(a, q3), &
         blend(cols(h), 0.8_dp), '#333333', 0.3_dp)
      if (loc == 'best') then
         call pt_add_rect(ppx, ppy, np, xb - 0.4_dp*bw, ax_y(a, q3), 0.8_dp*bw, ax_y(a, q1) - ax_y(a, q3))
         call pt_add(ppx, ppy, np, xb, ax_y(a, wlo)); call pt_add(ppx, ppy, np, xb, ax_y(a, whi))
         call pt_add(ppx, ppy, np, nan(), nan())
      end if
      call cv_line(c, xb - 0.4_dp*bw, ax_y(a, med), xb + 0.4_dp*bw, ax_y(a, med), '#000000', 0.6_dp)
   end do
end do
call cv_rect(c, a%x0, a%y0, a%x1 - a%x0, a%y1 - a%y0, stroke='#999999', width=0.3_dp)
if (np > 0) then
   call draw_legend(c, a, hues, cols, fs - 0.5_dp, loc, [(2, h = 1, nh)], &
      ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox, px=ppx(1:np), py=ppy(1:np))
else
   call draw_legend(c, a, hues, cols, fs - 0.5_dp, loc, [(2, h = 1, nh)], &
      ncols=legend_ncols, framealpha=legend_framealpha, bbox_to_anchor=legend_bbox)
end if
end subroutine chart_boxplot

subroutine polyfit_eval(x, y, order, coef)
! OLS polynomial fit y = c0 + c1 x + ... + c_order x^order over the finite pairs (normal
! equations solved by Gaussian elimination with partial pivoting; coef(0:order))
real(dp), intent(in) :: x(:), y(:)
integer, intent(in) :: order
real(dp), intent(out) :: coef(0:)
real(dp) :: m(0:order, 0:order + 1), t, xs, scale
integer :: i, j, k, p, piv
logical :: ok(size(x))
ok = is_finite(x) .and. is_finite(y)
m = 0.0_dp
do i = 1, size(x)
   if (.not. ok(i)) cycle
   do j = 0, order
      do k = 0, order
         m(j, k) = m(j, k) + x(i)**(j + k)
      end do
      m(j, order + 1) = m(j, order + 1) + y(i)*x(i)**j
   end do
end do
do p = 0, order
   piv = p
   do i = p + 1, order
      if (abs(m(i, p)) > abs(m(piv, p))) piv = i
   end do
   if (piv /= p) then
      do k = 0, order + 1
         t = m(p, k); m(p, k) = m(piv, k); m(piv, k) = t
      end do
   end if
   scale = m(p, p)
   if (abs(scale) < tiny(1.0_dp)) then
      coef = nan()
      return
   end if
   do i = 0, order
      if (i == p) cycle
      xs = m(i, p)/scale
      m(i, :) = m(i, :) - xs*m(p, :)
   end do
end do
do p = 0, order
   coef(p) = m(p, order + 1)/m(p, p)
end do
end subroutine polyfit_eval

real(dp) function poly_r2(x, y, coef) result(r2)
! R^2 of a polynomial fit over the finite pairs
real(dp), intent(in) :: x(:), y(:), coef(0:)
real(dp) :: ybar, sst, sse, f
integer :: i, k, n
logical :: ok(size(x))
ok = is_finite(x) .and. is_finite(y)
n = count(ok)
if (n < 2) then
   r2 = nan()
   return
end if
ybar = sum(y, mask=ok)/n
sst = 0.0_dp; sse = 0.0_dp
do i = 1, size(x)
   if (.not. ok(i)) cycle
   f = 0.0_dp
   do k = 0, size(coef) - 1
      f = f + coef(k)*x(i)**k
   end do
   sse = sse + (y(i) - f)**2
   sst = sst + (y(i) - ybar)**2
end do
r2 = 1.0_dp - sse/sst
end function poly_r2

subroutine poly_ci(x, y, order, xv, yhat, half, level)
! pointwise confidence interval of the fitted mean of the OLS polynomial regression of y on
! x (intercept and powers 1..order, finite pairs) at the points xv: yhat(i) +/- half(i) with
! half = t_{(1+level)/2, n-p} sqrt(s^2 x0' (X'X)^-1 x0), s^2 = SSE / (n - p) (the analytic
! counterpart of the bootstrap band of seaborn regplot(ci=100 level)); x is standardised
! internally for conditioning; NaN when n <= p or X'X is singular
real(dp), intent(in) :: x(:), y(:), xv(:)
integer, intent(in) :: order
real(dp), intent(out) :: yhat(:), half(:)
real(dp), intent(in), optional :: level
real(dp) :: xtx(0:order, 0:order), inv(0:order, 0:order), xty(0:order), b(0:order), &
   z(0:order), mu, sd, s2, lev, tq, f, piv
logical :: ok(size(x))
integer :: i, j, k, n, p, ip
ok = is_finite(x) .and. is_finite(y)
n = count(ok)
p = order + 1
yhat = nan(); half = nan()
if (n <= p) return
lev = 0.95_dp
if (present(level)) lev = level
mu = sum(x, mask=ok)/n
sd = sqrt(sum((x - mu)**2, mask=ok)/n)
if (.not. (sd > 0.0_dp)) return
xtx = 0.0_dp; xty = 0.0_dp
do i = 1, size(x)
   if (.not. ok(i)) cycle
   call powers((x(i) - mu)/sd, z)
   do j = 0, order
      xtx(j, :) = xtx(j, :) + z(j)*z
      xty(j) = xty(j) + z(j)*y(i)
   end do
end do
! Gauss-Jordan inverse with partial pivoting
inv = 0.0_dp
do j = 0, order
   inv(j, j) = 1.0_dp
end do
do j = 0, order
   ip = j
   do i = j + 1, order
      if (abs(xtx(i, j)) > abs(xtx(ip, j))) ip = i
   end do
   if (abs(xtx(ip, j)) < 1.0e-300_dp) return
   if (ip /= j) then
      z = xtx(j, :); xtx(j, :) = xtx(ip, :); xtx(ip, :) = z
      z = inv(j, :); inv(j, :) = inv(ip, :); inv(ip, :) = z
   end if
   piv = xtx(j, j)
   xtx(j, :) = xtx(j, :)/piv; inv(j, :) = inv(j, :)/piv
   do i = 0, order
      if (i == j) cycle
      f = xtx(i, j)
      xtx(i, :) = xtx(i, :) - f*xtx(j, :)
      inv(i, :) = inv(i, :) - f*inv(j, :)
   end do
end do
b = matmul(inv, xty)
s2 = 0.0_dp
do i = 1, size(x)
   if (.not. ok(i)) cycle
   call powers((x(i) - mu)/sd, z)
   s2 = s2 + (y(i) - dot_product(b, z))**2
end do
s2 = s2/(n - p)
tq = t_ppf(0.5_dp*(1.0_dp + lev), real(n - p, dp))
do k = 1, size(xv)
   call powers((xv(k) - mu)/sd, z)
   yhat(k) = dot_product(b, z)
   half(k) = tq*sqrt(max(0.0_dp, s2*dot_product(z, matmul(inv, z))))
end do
contains
subroutine powers(t, zz)
real(dp), intent(in) :: t
real(dp), intent(out) :: zz(0:)
integer :: m
zz(0) = 1.0_dp
do m = 1, ubound(zz, 1)
   zz(m) = zz(m - 1)*t
end do
end subroutine powers
end subroutine poly_ci

subroutine chart_scatter(c, x, y, hues, title, xlabel, ylabel, vfmt, fs, order, labels, ci_band, &
   legend_loc, legend_ncols, legend_framealpha, legend_bbox, ci_level)
! plot_scatter with hue: points of y(:, h) against x for each hue h, its polynomial fit of the
! given order drawn over the hue's x range and (labels) the fitted equation in the legend.
! ci_band = True adds the band of seaborn regplot(ci=95, truncate=True) around each fit: the
! analytic pointwise confidence interval (level ci_level, default 0.95) of the fitted mean,
! filled in the hue colour at seaborn's alpha 0.15. Default False: plot_returns_scatter defaults
! to ci=95, but every factsheet caller (MultiPortfolioData / PortfolioData /
! MultiAssetsReport.plot_returns_scatter) passes ci=None. Legend at legend_loc (default 'upper
! left') with the draw_legend options.
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: x(:), y(:, :)
character(len=*), intent(in) :: hues(:), title, xlabel, ylabel, vfmt
real(dp), intent(in) :: fs
integer, intent(in) :: order
character(len=*), intent(in), optional :: labels(:)
logical, intent(in), optional :: ci_band
character(len=*), intent(in), optional :: legend_loc
integer, intent(in), optional :: legend_ncols
real(dp), intent(in), optional :: legend_framealpha, legend_bbox(2), ci_level
integer, parameter :: NGRID = 41
type(axes_t) :: a
real(dp) :: ytop, lo, hi, xlo, xhi, labw, coef(0:3), xv, yv, xmn, xmx
real(dp) :: gx(NGRID), gy(NGRID), gh(NGRID), bx(2*NGRID), by(2*NGRID)
real(dp), allocatable :: ticks(:), xt(:), px(:), py(:), xx(:, :), ppx(:), ppy(:)
character(len=7), allocatable :: cols(:)
character(len=:), allocatable :: loc
integer :: h, i, nh, k, np
logical :: ok, band
nh = size(y, 2)
band = .false.; if (present(ci_band)) band = ci_band
loc = 'upper left'; if (present(legend_loc)) loc = legend_loc
np = 0
call chart_title(c, title, fs, ytop)
if (size(x) == 0) return
allocate (cols(nh))
do h = 1, nh
   cols(h) = palette_color(h)
end do
call data_range(y, lo, hi)
allocate (xx(size(x), 1))
xx(:, 1) = x
call data_range(xx, xlo, xhi)
lo = lo - 0.05_dp*(hi - lo); hi = hi + 0.05_dp*(hi - lo)
xlo = xlo - 0.05_dp*(xhi - xlo); xhi = xhi + 0.05_dp*(xhi - xlo)
call y_axis_layout(lo, hi, vfmt, fs, ticks, labw)
a%x0 = labw + 4.0_dp + fs*1.3_dp; a%x1 = c%w - 3.0_dp
a%y0 = ytop + 1.0_dp; a%y1 = c%h - 2.0_dp*fs - 5.0_dp
a%xmin = xlo; a%xmax = xhi; a%ymin = lo; a%ymax = hi
call draw_y_axis(c, a, ticks, vfmt, fs)
call nice_ticks(xlo, xhi, 6, xt)
do i = 1, size(xt)
   if (xt(i) < xlo .or. xt(i) > xhi) cycle
   call cv_line(c, ax_x(a, xt(i)), a%y0, ax_x(a, xt(i)), a%y1, '#e5e5e5', 0.3_dp)
   call cv_text(c, ax_x(a, xt(i)), a%y1 + fs + 1.0_dp, fmt_py(xt(i), vfmt), fs, 'middle')
end do
call cv_text(c, 0.5_dp*(a%x0 + a%x1), c%h - 2.0_dp, xlabel, fs, 'middle')
call cv_text(c, 1.0_dp + fs, 0.5_dp*(a%y0 + a%y1), ylabel, fs, 'middle', rotate=.true.)
if (lo < 0 .and. hi > 0) call cv_line(c, a%x0, ax_y(a, 0.0_dp), a%x1, ax_y(a, 0.0_dp), '#bbbbbb', 0.3_dp)
if (xlo < 0 .and. xhi > 0) call cv_line(c, ax_x(a, 0.0_dp), a%y0, ax_x(a, 0.0_dp), a%y1, '#bbbbbb', 0.3_dp)
allocate (px(NGRID), py(NGRID))
do h = 1, nh
   do i = 1, size(x)
      ok = is_finite(x(i)) .and. is_finite(y(i, h))
      if (.not. ok) cycle
      call cv_rect(c, ax_x(a, x(i)) - 0.8_dp, ax_y(a, y(i, h)) - 0.8_dp, 1.6_dp, 1.6_dp, cols(h))
      if (loc == 'best') then
         call pt_add(ppx, ppy, np, ax_x(a, x(i)), ax_y(a, y(i, h)))
         call pt_add(ppx, ppy, np, nan(), nan())
      end if
   end do
   if (order > 0 .and. count(is_finite(x) .and. is_finite(y(:, h))) > order + 1) then
      call polyfit_eval(x, y(:, h), order, coef(0:order))
      xmn = minval(x, mask=is_finite(x) .and. is_finite(y(:, h)))
      xmx = maxval(x, mask=is_finite(x) .and. is_finite(y(:, h)))
      do i = 1, NGRID
         gx(i) = xmn + (i - 1)*(xmx - xmn)/real(NGRID - 1, dp)
      end do
      if (band) then
         call poly_ci(x, y(:, h), order, gx, gy, gh, ci_level)
         if (all(is_finite(gh))) then
            do i = 1, NGRID
               bx(i) = ax_x(a, gx(i)); by(i) = ax_y(a, gy(i) + gh(i))
               bx(2*NGRID + 1 - i) = ax_x(a, gx(i)); by(2*NGRID + 1 - i) = ax_y(a, gy(i) - gh(i))
            end do
            call cv_polygon(c, bx, by, cols(h), alpha=0.15_dp)
         end if
      end if
      do i = 1, NGRID
         xv = gx(i)
         yv = 0.0_dp
         do k = 0, order
            yv = yv + coef(k)*xv**k
         end do
         px(i) = ax_x(a, xv); py(i) = ax_y(a, yv)
         if (loc == 'best') call pt_add(ppx, ppy, np, px(i), py(i))
      end do
      if (loc == 'best') call pt_add(ppx, ppy, np, nan(), nan())
      call cv_polyline(c, px, py, cols(h), 0.8_dp)
   end if
end do
call cv_rect(c, a%x0, a%y0, a%x1 - a%x0, a%y1 - a%y0, stroke='#999999', width=0.3_dp)
if (np > 0) then
   if (present(labels)) then
      call draw_legend(c, a, labels, cols, fs - 0.5_dp, loc, ncols=legend_ncols, &
         framealpha=legend_framealpha, bbox_to_anchor=legend_bbox, px=ppx(1:np), py=ppy(1:np))
   else
      call draw_legend(c, a, hues, cols, fs - 0.5_dp, loc, ncols=legend_ncols, &
         framealpha=legend_framealpha, bbox_to_anchor=legend_bbox, px=ppx(1:np), py=ppy(1:np))
   end if
else
   if (present(labels)) then
      call draw_legend(c, a, labels, cols, fs - 0.5_dp, loc, ncols=legend_ncols, &
         framealpha=legend_framealpha, bbox_to_anchor=legend_bbox)
   else
      call draw_legend(c, a, hues, cols, fs - 0.5_dp, loc, ncols=legend_ncols, &
         framealpha=legend_framealpha, bbox_to_anchor=legend_bbox)
   end if
end if
end subroutine chart_scatter

subroutine chart_pie(c, values, labels, title, vfmt, fs)
! plot_pie: wedges of the positive values with percentage labels and a legend
type(canvas_t), intent(inout) :: c
real(dp), intent(in) :: values(:)
character(len=*), intent(in) :: labels(:), title, vfmt
real(dp), intent(in) :: fs
real(dp) :: ytop, cx, cy, r, tot, a0, a1, am
real(dp), allocatable :: px(:), py(:)
character(len=7), allocatable :: cols(:)
type(axes_t) :: ax
integer :: i, k, nseg, j
real(dp), parameter :: pi = acos(-1.0_dp)
call chart_title(c, title, fs, ytop)
tot = sum(values, mask=is_finite(values) .and. values > 0)
if (tot <= 0) return
allocate (cols(size(values)))
do i = 1, size(values)
   cols(i) = palette_color(i)
end do
r = 0.42_dp*min(c%w*0.6_dp, c%h - ytop)
cx = 0.35_dp*c%w; cy = 0.5_dp*(ytop + c%h)
a0 = -0.5_dp*pi
do i = 1, size(values)
   if (.not. is_finite(values(i)) .or. values(i) <= 0) cycle
   a1 = a0 + 2*pi*values(i)/tot
   nseg = max(2, ceiling(40*(a1 - a0)/(2*pi)))
   allocate (px(nseg + 2), py(nseg + 2))
   px(1) = cx; py(1) = cy
   do k = 0, nseg
      px(k + 2) = cx + r*cos(a0 + (a1 - a0)*k/nseg)
      py(k + 2) = cy + r*sin(a0 + (a1 - a0)*k/nseg)
   end do
   call cv_polygon(c, px, py, cols(i))
   deallocate (px, py)
   am = 0.5_dp*(a0 + a1)
   call cv_text(c, cx + 0.65_dp*r*cos(am), cy + 0.65_dp*r*sin(am) + 0.35_dp*fs, &
      fmt_py(values(i)/tot, vfmt), fs - 0.5_dp, 'middle', '#ffffff')
   a0 = a1
end do
ax%x0 = 0.72_dp*c%w; ax%x1 = c%w; ax%y0 = ytop; ax%y1 = c%h
call draw_legend(c, ax, labels, cols, fs - 0.5_dp, 'upper left', [(2, j = 1, size(values))])
end subroutine chart_pie

end module qis_plots_ext
