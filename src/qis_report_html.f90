! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! The page model and the two renderers of the reports of qis/portfolio/reports:
!   - qis/plots/table.py plot_df_table: a table of formatted strings with the qis styling (header
!     '#40466e' with white text, banded rows '#f1f1f2' / white, light-grey edges, special
!     column / row colours, row edge lines, per-cell heatmap colours) -> table_t, rendered as an
!     HTML <table> or drawn into a PDF page
!   - the matplotlib figure / gridspec layout of the factsheets (fig.add_gridspec(nrows, ncols)
!     and fig.add_subplot(gs[r0:r1, c0:c1])) -> report_t pages of absolutely positioned panels
!     (charts from qis_plots_ext canvases, tables, text blocks) with a blue bold suptitle
!   - qis.save_figs_to_pdf / the PyBloqs HTML output (multi_strategy_factsheet_pybloqs.py,
!     strategy_benchmark_factsheet_pybloqs.py: a VStack of titled blocks) -> write_report:
!     a self-contained multi-page HTML file (inline SVG, CSS page breaks so that printing from a
!     browser gives one PDF page per factsheet page) or a direct PDF (qis_pdf); report_flow_slot
!     provides the vertical block flow of the PyBloqs variants.
module qis_report_html
use qis_kinds, only: dp
use qis_pdf, only: sbuf_t, pdf_doc_t, pdf_new_page, pdf_add, pdf_write, text_width
use qis_plots_ext, only: canvas_t, canvas_new, cv_rect, cv_text, cv_line, canvas_svg, &
   canvas_pdf, xml_escape
implicit none
private
public :: table_t, panel_t, page_t, report_t, table_new, report_new, report_add_page, &
   report_cell, report_canvas, report_add_chart, report_add_table, report_add_text, &
   report_flow_slot, write_report, write_report_html, write_report_pdf, table_fontsize, &
   A4_PORTRAIT_W, A4_PORTRAIT_H, CELL_LEN, PANEL_CHART, PANEL_TABLE, PANEL_TEXT

integer, parameter :: CELL_LEN = 128
integer, parameter :: PANEL_CHART = 1, PANEL_TABLE = 2, PANEL_TEXT = 3
! qis figsize (8.3, 11.7) inches = A4 portrait in points
real(dp), parameter :: A4_PORTRAIT_W = 8.3_dp*72.0_dp, A4_PORTRAIT_H = 11.7_dp*72.0_dp
real(dp), parameter :: MARGIN = 12.0_dp, GAP = 3.0_dp

type :: table_t
   ! plot_df_table input: header (first entry is the index column), cells(nrow, ncol)
   character(len=256) :: title = ''
   character(len=CELL_LEN), allocatable :: header(:)
   character(len=CELL_LEN), allocatable :: cells(:, :)
   character(len=7), allocatable :: cell_colors(:, :)   ! '' = banding
   character(len=7), allocatable :: col_colors(:)       ! special_columns_colors
   character(len=7), allocatable :: row_colors(:)       ! special_rows_colors
   logical, allocatable :: line_after(:)                ! rows_edge_lines
   character(len=7) :: header_color = '#40466e'
   real(dp) :: fontsize = 6.0_dp
end type table_t

type :: panel_t
   integer :: kind = PANEL_CHART
   real(dp) :: x = 0, y = 0, w = 0, h = 0
   type(canvas_t) :: canvas
   type(table_t) :: table
   character(len=4096) :: text = ''
   real(dp) :: fs = 6.0_dp
   character(len=7) :: color = '#000000'
end type panel_t

type :: page_t
   real(dp) :: w = A4_PORTRAIT_W, h = A4_PORTRAIT_H
   character(len=512) :: title = ''
   integer :: nrows = 14, ncols = 4
   real(dp) :: top = 0
   real(dp) :: flow_y = 0            ! next free y of a flow (PyBloqs-style) page
   type(panel_t), allocatable :: panels(:)
   integer :: n = 0
end type page_t

type :: report_t
   character(len=512) :: title = ''
   type(page_t), allocatable :: pages(:)
   integer :: npages = 0
end type report_t

contains

! ================================================================ tables

subroutine table_new(t, nrow, ncol, title, fontsize)
! empty table of nrow data rows and ncol columns (index column included)
type(table_t), intent(out) :: t
integer, intent(in) :: nrow, ncol
character(len=*), intent(in), optional :: title
real(dp), intent(in), optional :: fontsize
allocate (t%header(ncol), t%cells(nrow, ncol), t%cell_colors(nrow, ncol), t%col_colors(ncol), &
   t%row_colors(nrow), t%line_after(nrow))
t%header = ''
t%cells = ''
t%cell_colors = ''
t%col_colors = ''
t%row_colors = ''
t%line_after = .false.
if (present(title)) t%title = title
if (present(fontsize)) t%fontsize = fontsize
end subroutine table_new

integer function header_lines(t) result(n)
type(table_t), intent(in) :: t
integer :: j, k, i
n = 1
do j = 1, size(t%header)
   k = 1
   do i = 1, len_trim(t%header(j))
      if (t%header(j)(i:i) == achar(10)) k = k + 1
   end do
   n = max(n, k)
end do
end function header_lines

integer function row_lines(t) result(n)
! the largest number of lines of a data cell
type(table_t), intent(in) :: t
integer :: i, j, k, m
n = 1
do j = 1, size(t%cells, 2)
   do i = 1, size(t%cells, 1)
      m = 1
      do k = 1, len_trim(t%cells(i, j))
         if (t%cells(i, j)(k:k) == achar(10)) m = m + 1
      end do
      n = max(n, m)
   end do
end do
end function row_lines

real(dp) function line_width_max(s, fs, bold) result(w)
! widest line of a newline-separated cell
character(len=*), intent(in) :: s
real(dp), intent(in) :: fs
logical, intent(in) :: bold
integer :: i, k
w = 0.0_dp
k = 1
do i = 1, len(s) + 1
   if (i > len(s)) then
      w = max(w, text_width(trim(s(k:)), fs, bold))
   else if (s(i:i) == achar(10)) then
      w = max(w, text_width(s(k:i - 1), fs, bold))
      k = i + 1
   end if
end do
end function line_width_max

subroutine table_geometry(t, w, h, fs, colw, rowh, headh, titleh)
! font size, column widths and row heights so that the table fits a w x h panel
type(table_t), intent(in) :: t
real(dp), intent(in) :: w, h
real(dp), intent(out) :: fs, rowh, headh, titleh
real(dp), allocatable, intent(out) :: colw(:)
integer :: i, j, nr, nc, nh
real(dp) :: tot, pad, avail
nr = size(t%cells, 1)
nc = size(t%cells, 2)
nh = header_lines(t)
fs = t%fontsize
allocate (colw(nc))
do
   titleh = 0.0_dp
   if (len_trim(t%title) > 0) titleh = 1.4_dp*(fs + 0.5_dp)
   pad = 0.6_dp*fs
   do j = 1, nc
      colw(j) = line_width_max(trim(t%header(j)), fs, .true.)
      do i = 1, nr
         colw(j) = max(colw(j), line_width_max(trim(t%cells(i, j)), fs, .false.))
      end do
      colw(j) = colw(j) + 2*pad
   end do
   tot = sum(colw)
   rowh = (row_lines(t) - 1)*1.1_dp*fs + 1.3_dp*fs
   headh = nh*1.15_dp*fs + 0.4_dp*fs
   avail = h - titleh
   if ((tot <= 0.98_dp*w .and. headh + nr*rowh <= avail) .or. fs <= 2.5_dp) exit
   fs = fs - 0.25_dp
end do
! stretch to the panel: columns proportionally, rows up to 1.9 fs
if (tot < w) colw = colw*w/tot
if (nr > 0) rowh = max(rowh, min(rowh + 0.6_dp*fs, (h - titleh - headh)/nr))
end subroutine table_geometry

real(dp) function title_fs(t, w, fs) result(tfs)
! title font size: fs + 0.5, reduced until the title fits the panel width
type(table_t), intent(in) :: t
real(dp), intent(in) :: w, fs
tfs = fs + 0.5_dp
do while (text_width(trim(t%title), tfs) > 0.97_dp*w .and. tfs > 3.0_dp)
   tfs = tfs - 0.25_dp
end do
end function title_fs

real(dp) function table_fontsize(t, w, h) result(fs)
! the font size at which table t fits a w x h panel
type(table_t), intent(in) :: t
real(dp), intent(in) :: w, h
real(dp), allocatable :: colw(:)
real(dp) :: rowh, headh, titleh
call table_geometry(t, w, h, fs, colw, rowh, headh, titleh)
end function table_fontsize

function cell_fill(t, i, j) result(col)
! background of data cell (i, j): heatmap colour, special row, special column, banding
type(table_t), intent(in) :: t
integer, intent(in) :: i, j
character(len=7) :: col
col = merge('#f1f1f2', '#ffffff', mod(i, 2) == 1)
if (len_trim(t%col_colors(j)) > 0) col = t%col_colors(j)
if (len_trim(t%row_colors(i)) > 0) col = t%row_colors(i)
if (len_trim(t%cell_colors(i, j)) > 0) col = t%cell_colors(i, j)
end function cell_fill

subroutine draw_table(c, t)
! plot_df_table drawn on a canvas of the panel size (used for the PDF pages)
type(canvas_t), intent(inout) :: c
type(table_t), intent(in) :: t
real(dp), allocatable :: colw(:)
real(dp) :: fs, rowh, headh, titleh, x, y, tw
integer :: i, j, nr, nc, k, nl, ii
character(len=CELL_LEN) :: lines(8)
nr = size(t%cells, 1)
nc = size(t%cells, 2)
call table_geometry(t, c%w, c%h, fs, colw, rowh, headh, titleh)
tw = sum(colw)
y = 0.0_dp
if (titleh > 0) then
   call cv_text(c, 0.5_dp*c%w, 0.95_dp*(fs + 0.5_dp), trim(t%title), title_fs(t, c%w, fs), 'middle')
   y = titleh
end if
x = 0.5_dp*(c%w - tw)
! header
do j = 1, nc
   call cv_rect(c, x, y, colw(j), headh, t%header_color, '#d3d3d3', 0.3_dp)
   call split(trim(t%header(j)), lines, nl)
   do k = 1, nl
      call cv_text(c, x + 0.5_dp*colw(j), y + 0.2_dp*fs + k*1.15_dp*fs - 0.25_dp*fs, &
         trim(lines(k)), fs, 'middle', '#ffffff', .true.)
   end do
   x = x + colw(j)
end do
y = y + headh
do i = 1, nr
   x = 0.5_dp*(c%w - tw)
   do j = 1, nc
      call cv_rect(c, x, y, colw(j), rowh, cell_fill(t, i, j), '#d3d3d3', 0.3_dp)
      call split(trim(t%cells(i, j)), lines, nl)
      do ii = 1, nl
         call cv_text(c, x + 0.5_dp*colw(j), y + 0.5_dp*rowh + 0.35_dp*fs + (ii - 0.5_dp*(nl + 1))*1.1_dp*fs, &
            trim(lines(ii)), fs, 'middle')
      end do
      x = x + colw(j)
   end do
   y = y + rowh
   if (t%line_after(i)) call cv_line(c, 0.5_dp*(c%w - tw), y, 0.5_dp*(c%w + tw), y, '#0000ff', 0.8_dp)
end do
end subroutine draw_table

subroutine split(s, lines, n)
character(len=*), intent(in) :: s
character(len=CELL_LEN), intent(out) :: lines(:)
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
end subroutine split

function html_lines(s) result(h)
! escaped text with newlines as <br>
character(len=*), intent(in) :: s
character(len=:), allocatable :: h
integer :: i
h = ''
do i = 1, len(s)
   if (s(i:i) == achar(10)) then
      h = h//'<br>'
   else
      h = h//xml_escape(s(i:i))
   end if
end do
end function html_lines

subroutine table_html(b, t, w, h)
! plot_df_table as an HTML table sized like its PDF rendering
type(sbuf_t), intent(inout) :: b
type(table_t), intent(in) :: t
real(dp), intent(in) :: w, h
real(dp), allocatable :: colw(:)
real(dp) :: fs, rowh, headh, titleh
integer :: i, j
call table_geometry(t, w, h, fs, colw, rowh, headh, titleh)
if (len_trim(t%title) > 0) call b%add('<div class="ttl" style="font-size:'//f2(title_fs(t, w, fs))// &
   'pt;height:'//f2(titleh)//'pt">'//html_lines(trim(t%title))//'</div>')
! browser glyphs run slightly wider than the Helvetica metrics: 0.93 of the PDF font size
call b%add('<table class="qt" style="font-size:'//f2(0.93_dp*fs)//'pt;width:'// &
   f2(min(100.0_dp, 100.0_dp*sum(colw)/w))//'%">'//achar(10)//'<tr style="height:'//f2(headh)//'pt">')
do j = 1, size(t%header)
   call b%add('<th style="background:'//t%header_color//';width:'//f2(100.0_dp*colw(j)/sum(colw))//'%">'// &
      html_lines(trim(t%header(j)))//'</th>')
end do
call b%add('</tr>'//achar(10))
do i = 1, size(t%cells, 1)
   call b%add('<tr style="height:'//f2(rowh)//'pt')
   if (t%line_after(i)) call b%add(';border-bottom:0.8pt solid #0000ff')
   call b%add('">')
   do j = 1, size(t%cells, 2)
      call b%add('<td style="background:'//cell_fill(t, i, j)//'">'//html_lines(trim(t%cells(i, j)))//'</td>')
   end do
   call b%add('</tr>'//achar(10))
end do
call b%add('</table>')
end subroutine table_html

function f2(x) result(s)
real(dp), intent(in) :: x
character(len=:), allocatable :: s
character(len=24) :: buf
write (buf, "(f0.2)") x
s = trim(adjustl(buf))
if (s(1:1) == '.') s = '0'//s
end function f2

! ================================================================ report model

subroutine report_new(r, title)
! empty report
type(report_t), intent(out) :: r
character(len=*), intent(in) :: title
r%title = title
allocate (r%pages(4))
r%npages = 0
end subroutine report_new

subroutine report_add_page(r, title, nrows, ncols, landscape)
! new page with a suptitle and a gridspec of nrows x ncols (figsize (8.3, 11.7), or
! (11.7, 8.3) when landscape)
type(report_t), intent(inout) :: r
character(len=*), intent(in) :: title
integer, intent(in), optional :: nrows, ncols
logical, intent(in), optional :: landscape
type(page_t), allocatable :: tmp(:)
integer :: n, k, nl
n = r%npages
if (n == size(r%pages)) then
   allocate (tmp(2*n))
   tmp(1:n) = r%pages(1:n)
   call move_alloc(tmp, r%pages)
end if
n = n + 1
r%npages = n
r%pages(n)%title = title
if (present(nrows)) r%pages(n)%nrows = nrows
if (present(ncols)) r%pages(n)%ncols = ncols
if (present(landscape)) then
   if (landscape) then
      r%pages(n)%w = A4_PORTRAIT_H
      r%pages(n)%h = A4_PORTRAIT_W
   end if
end if
nl = 0
if (len_trim(title) > 0) then
   nl = 1
   do k = 1, len(title)
      if (title(k:k) == achar(10)) nl = nl + 1
   end do
end if
r%pages(n)%top = MARGIN + nl*11.0_dp
r%pages(n)%flow_y = r%pages(n)%top
allocate (r%pages(n)%panels(32))
r%pages(n)%n = 0
end subroutine report_add_page

subroutine report_cell(r, r0, r1, c0, c1, x, y, w, h)
! geometry of gs[r0:r1, c0:c1] (python slicing: 0-based, end exclusive) on the current page
type(report_t), intent(in) :: r
integer, intent(in) :: r0, r1, c0, c1
real(dp), intent(out) :: x, y, w, h
real(dp) :: cw, ch
associate (p => r%pages(r%npages))
   cw = (p%w - 2*MARGIN)/p%ncols
   ch = (p%h - p%top - MARGIN)/p%nrows
   x = MARGIN + c0*cw + 0.5_dp*GAP
   y = p%top + r0*ch + 0.5_dp*GAP
   w = (c1 - c0)*cw - GAP
   h = (r1 - r0)*ch - GAP
end associate
end subroutine report_cell

subroutine report_canvas(r, r0, r1, c0, c1, c)
! empty canvas sized to gs[r0:r1, c0:c1]
type(report_t), intent(in) :: r
integer, intent(in) :: r0, r1, c0, c1
type(canvas_t), intent(out) :: c
real(dp) :: x, y, w, h
call report_cell(r, r0, r1, c0, c1, x, y, w, h)
call canvas_new(c, w, h)
end subroutine report_canvas

subroutine push_panel(r, pnl)
type(report_t), intent(inout) :: r
type(panel_t), intent(in) :: pnl
type(panel_t), allocatable :: tmp(:)
integer :: n
associate (p => r%pages(r%npages))
   n = p%n
   if (n == size(p%panels)) then
      allocate (tmp(2*n))
      tmp(1:n) = p%panels(1:n)
      call move_alloc(tmp, p%panels)
   end if
   p%n = n + 1
   p%panels(n + 1) = pnl
end associate
end subroutine push_panel

subroutine report_add_chart(r, c, r0, r1, c0, c1, x, y)
! place a drawn canvas at gs[r0:r1, c0:c1] (or at explicit x, y)
type(report_t), intent(inout) :: r
type(canvas_t), intent(in) :: c
integer, intent(in), optional :: r0, r1, c0, c1
real(dp), intent(in), optional :: x, y
type(panel_t) :: pnl
real(dp) :: w, h
pnl%kind = PANEL_CHART
if (present(r0)) then
   call report_cell(r, r0, r1, c0, c1, pnl%x, pnl%y, w, h)
else
   pnl%x = x; pnl%y = y
end if
pnl%w = c%w
pnl%h = c%h
pnl%canvas = c
call push_panel(r, pnl)
end subroutine report_add_chart

subroutine report_add_table(r, t, r0, r1, c0, c1, x, y, w, h)
! place a table at gs[r0:r1, c0:c1] (or in the explicit box x, y, w, h)
type(report_t), intent(inout) :: r
type(table_t), intent(in) :: t
integer, intent(in), optional :: r0, r1, c0, c1
real(dp), intent(in), optional :: x, y, w, h
type(panel_t) :: pnl
pnl%kind = PANEL_TABLE
if (present(r0)) then
   call report_cell(r, r0, r1, c0, c1, pnl%x, pnl%y, pnl%w, pnl%h)
else
   pnl%x = x; pnl%y = y; pnl%w = w; pnl%h = h
end if
pnl%table = t
call push_panel(r, pnl)
end subroutine report_add_table

subroutine report_add_text(r, text, fs, r0, r1, c0, c1, x, y, w, h, color)
! place a text block (newline-separated lines) at gs[r0:r1, c0:c1] or in a box
type(report_t), intent(inout) :: r
character(len=*), intent(in) :: text
real(dp), intent(in) :: fs
integer, intent(in), optional :: r0, r1, c0, c1
real(dp), intent(in), optional :: x, y, w, h
character(len=*), intent(in), optional :: color
type(panel_t) :: pnl
pnl%kind = PANEL_TEXT
if (present(r0)) then
   call report_cell(r, r0, r1, c0, c1, pnl%x, pnl%y, pnl%w, pnl%h)
else
   pnl%x = x; pnl%y = y; pnl%w = w; pnl%h = h
end if
pnl%text = text
pnl%fs = fs
if (present(color)) pnl%color = color
call push_panel(r, pnl)
end subroutine report_add_text

subroutine report_flow_slot(r, height, title, x, y, w)
! next full-width block of the given height on a flow (PyBloqs VStack) page; starts a new page
! (with the given title) when the block does not fit
type(report_t), intent(inout) :: r
real(dp), intent(in) :: height
character(len=*), intent(in) :: title
real(dp), intent(out) :: x, y, w
if (r%npages == 0) call report_add_page(r, title)
if (r%pages(r%npages)%flow_y + height > r%pages(r%npages)%h - MARGIN .and. &
   r%pages(r%npages)%flow_y > r%pages(r%npages)%top + 1.0_dp) call report_add_page(r, title)
x = MARGIN
y = r%pages(r%npages)%flow_y
w = r%pages(r%npages)%w - 2*MARGIN
r%pages(r%npages)%flow_y = y + height + GAP
end subroutine report_flow_slot

! ================================================================ renderers

subroutine write_report(r, file)
! write the report as HTML (.html / .htm) or PDF (.pdf), chosen by the file extension
type(report_t), intent(in) :: r
character(len=*), intent(in) :: file
integer :: k
k = index(file, '.', back=.true.)
if (k > 0) then
   select case (file(k:))
   case ('.pdf', '.PDF')
      call write_report_pdf(r, file)
      return
   end select
end if
call write_report_html(r, file)
end subroutine write_report

subroutine write_report_html(r, file)
! self-contained HTML: one fixed-size div per page (CSS page breaks for printing), inline
! SVG charts, HTML tables, the suptitle in blue bold as fig.suptitle(..., color='blue')
type(report_t), intent(in) :: r
character(len=*), intent(in) :: file
type(sbuf_t) :: b
integer :: ip, k, iu
character(len=1), parameter :: lf = achar(10)
call b%add('<!DOCTYPE html>'//lf//'<html lang="en">'//lf//'<head>'//lf//'<meta charset="utf-8">'//lf)
call b%add('<title>'//xml_escape(trim(r%title))//'</title>'//lf//'<style>'//lf)
call b%add('@page { size: 8.3in 11.7in; margin: 0 }'//lf)
call b%add('@page landscape { size: 11.7in 8.3in; margin: 0 }'//lf)
call b%add('body { margin: 0; background: #d0d0d0; font-family: Helvetica, Arial, sans-serif; }'//lf)
call b%add('.page { position: relative; background: white; margin: 12px auto; overflow: hidden; '// &
   'box-shadow: 0 0 4px #888; break-after: page; page-break-after: always; }'//lf)
call b%add('.page.land { page: landscape; }'//lf)
call b%add('.page:last-child { break-after: auto; page-break-after: auto; }'//lf)
call b%add('.suptitle { position: absolute; left: 0; right: 0; text-align: center; color: blue; '// &
   'font-weight: bold; font-size: 8pt; line-height: 11pt; }'//lf)
call b%add('.panel { position: absolute; overflow: hidden; }'//lf)
call b%add('.panel svg { display: block; width: 100%; height: 100%; }'//lf)
call b%add('.ttl { text-align: center; white-space: nowrap; overflow: hidden; line-height: 1.3; }'//lf)
call b%add('table.qt { border-collapse: collapse; margin: 0 auto; table-layout: fixed; }'//lf)
call b%add('table.qt th { color: white; font-weight: bold; border: 0.3pt solid #d3d3d3; padding: 0; '// &
   'text-align: center; line-height: 1.15; overflow: hidden; white-space: nowrap; }'//lf)
call b%add('table.qt td { border: 0.3pt solid #d3d3d3; padding: 0; text-align: center; '// &
   'white-space: nowrap; overflow: hidden; line-height: 1.1; }'//lf)
call b%add('.txt { white-space: pre-wrap; line-height: 1.3; }'//lf)
call b%add('@media print { body { background: white; } .page { margin: 0; box-shadow: none; } }'//lf)
call b%add('</style>'//lf//'</head>'//lf//'<body>'//lf)
do ip = 1, r%npages
   associate (p => r%pages(ip))
      if (p%w > p%h) then
         call b%add('<div class="page land" style="width:'//f2(p%w)//'pt;height:'//f2(p%h)//'pt">'//lf)
      else
         call b%add('<div class="page" style="width:'//f2(p%w)//'pt;height:'//f2(p%h)//'pt">'//lf)
      end if
      if (len_trim(p%title) > 0) call b%add('<div class="suptitle" style="top:'//f2(MARGIN - 8.0_dp)// &
         'pt">'//html_lines(trim(p%title))//'</div>'//lf)
      do k = 1, p%n
         associate (q => p%panels(k))
            call b%add('<div class="panel" style="left:'//f2(q%x)//'pt;top:'//f2(q%y)//'pt;width:'// &
               f2(q%w)//'pt;height:'//f2(q%h)//'pt">')
            select case (q%kind)
            case (PANEL_CHART)
               call b%add(canvas_svg(q%canvas))
            case (PANEL_TABLE)
               call table_html(b, q%table, q%w, q%h)
            case (PANEL_TEXT)
               call b%add('<div class="txt" style="font-size:'//f2(q%fs)//'pt;color:'//q%color//'">'// &
                  html_lines(trim(q%text))//'</div>')
            end select
            call b%add('</div>'//lf)
         end associate
      end do
      call b%add('</div>'//lf)
   end associate
end do
call b%add('</body>'//lf//'</html>'//lf)
open (newunit=iu, file=file, access='stream', form='unformatted', status='replace', action='write')
write (iu) b%str()
close (iu)
end subroutine write_report_html

subroutine write_report_pdf(r, file)
! direct PDF: one page per report page, charts placed from their canvases, tables and text
! blocks drawn with Helvetica
type(report_t), intent(in) :: r
character(len=*), intent(in) :: file
type(pdf_doc_t) :: doc
type(canvas_t) :: c
integer :: ip, k, nl, i
character(len=CELL_LEN) :: lines(64)
do ip = 1, r%npages
   associate (p => r%pages(ip))
      call pdf_new_page(doc, p%w, p%h)
      if (len_trim(p%title) > 0) then
         call canvas_new(c, p%w, p%top)
         call split(trim(p%title), lines, nl)
         do i = 1, nl
            call cv_text(c, 0.5_dp*p%w, MARGIN - 8.0_dp + 8.5_dp + (i - 1)*11.0_dp, trim(lines(i)), &
               8.0_dp, 'middle', '#0000ff', .true.)
         end do
         call pdf_add(doc, canvas_pdf(c, 0.0_dp, 0.0_dp, p%h))
      end if
      do k = 1, p%n
         associate (q => p%panels(k))
            select case (q%kind)
            case (PANEL_CHART)
               call pdf_add(doc, canvas_pdf(q%canvas, q%x, q%y, p%h))
            case (PANEL_TABLE)
               call canvas_new(c, q%w, q%h)
               call draw_table(c, q%table)
               call pdf_add(doc, canvas_pdf(c, q%x, q%y, p%h))
            case (PANEL_TEXT)
               call canvas_new(c, q%w, q%h)
               call split(trim(q%text), lines, nl)
               do i = 1, nl
                  call cv_text(c, 0.0_dp, i*1.3_dp*q%fs, trim(lines(i)), q%fs, color=q%color)
               end do
               call pdf_add(doc, canvas_pdf(c, q%x, q%y, p%h))
            end select
         end associate
      end do
   end associate
end do
call pdf_write(doc, file, trim(r%title))
end subroutine write_report_pdf

end module qis_report_html
