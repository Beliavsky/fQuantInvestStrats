! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Office Open XML workbooks (.xlsx) for the Excel functions of qis/file_utils.py
! (save_df_to_excel, load_df_from_excel and their dict variants), without external libraries.
! A sheet holds one dated panel laid out as DataFrame.to_excel writes it: the header row has the
! index name then the column names, the first column has the dates and empty cells are NaN.
! Writing: one worksheet per panel in a STORED zip; dates are Excel serial numbers with a
! yyyy-mm-dd number format, values use the shortest round-trip decimal text.
! Reading: STORED or DEFLATE zips (openpyxl / Excel output), shared or inline strings, dates
! as serial numbers (1900 or 1904 system) or ISO text, numbers in any decimal notation.
! Not supported: formulas without cached values, namespace-prefixed SpreadsheetML (x:c),
! multi-row headers and MultiIndex columns.
module qis_xlsx
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_bytes, only: int8, byte_buffer, bb_put_str, read_file_bytes, bytes_to_str, &
   str_to_bytes, real_repr
use qis_zip, only: zip_entry, zip_writer, zip_list, zip_find, zip_extract, zip_add, zip_save
use qis_dates, only: parse_date
use qis_timeseries, only: tseries
implicit none
private
public :: xlsx_book, xlsx_write, xlsx_open, xlsx_read_sheet, xlsx_sheet_index, &
   EXCEL_EPOCH_1900

integer, parameter :: EXCEL_EPOCH_1900 = 25569   ! serial of 1970-01-01 in the 1900 system
integer, parameter :: EXCEL_EPOCH_1904 = 24107   ! serial of 1970-01-01 in the 1904 system
integer, parameter :: slen = 256

type :: xlsx_book
   integer(int8), allocatable :: bytes(:)
   type(zip_entry), allocatable :: entries(:)
   character(len=slen), allocatable :: sheet_names(:)
   character(len=slen), allocatable :: sheet_paths(:)
   character(len=slen), allocatable :: shared(:)
   logical :: date1904 = .false.
end type xlsx_book

type :: cell_rec
   integer :: row = 0, col = 0
   logical :: isnum = .false.
   real(dp) :: v = 0
   character(len=slen) :: s = ''
end type cell_rec

character(len=*), parameter :: ns_main = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'
character(len=*), parameter :: ns_rel = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
character(len=*), parameter :: ns_pkg = 'http://schemas.openxmlformats.org/package/2006/relationships'
character(len=*), parameter :: xml_decl = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'//achar(10)

contains

! ------------------------------------------------------------------ writing

subroutine xlsx_write(path, panels, sheet_names, index_name)
! write the panels to one workbook, panel k on sheet sheet_names(k)
character(len=*), intent(in) :: path
type(tseries), intent(in) :: panels(:)
character(len=*), intent(in) :: sheet_names(:)
character(len=*), intent(in), optional :: index_name
type(zip_writer) :: zw
type(byte_buffer) :: bb
character(len=:), allocatable :: iname
integer :: k, n
character(len=12) :: ks
iname = 'date'
if (present(index_name)) iname = trim(index_name)
n = size(panels)
! [Content_Types].xml
call bb_put_str(bb, xml_decl//'<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'// &
   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'// &
   '<Default Extension="xml" ContentType="application/xml"/>'// &
   '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'// &
   '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>')
do k = 1, n
   write (ks, "(i0)") k
   call bb_put_str(bb, '<Override PartName="/xl/worksheets/sheet'//trim(ks)// &
      '.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>')
end do
call bb_put_str(bb, '</Types>')
call add_part('[Content_Types].xml')
call bb_put_str(bb, xml_decl//'<Relationships xmlns="'//ns_pkg//'">'// &
   '<Relationship Id="rId1" Type="'//ns_rel//'/officeDocument" Target="xl/workbook.xml"/></Relationships>')
call add_part('_rels/.rels')
call bb_put_str(bb, xml_decl//'<workbook xmlns="'//ns_main//'" xmlns:r="'//ns_rel//'"><sheets>')
do k = 1, n
   write (ks, "(i0)") k
   call bb_put_str(bb, '<sheet name="'//xml_escape(trim(sheet_names(k)))//'" sheetId="'//trim(ks)// &
      '" r:id="rId'//trim(ks)//'"/>')
end do
call bb_put_str(bb, '</sheets></workbook>')
call add_part('xl/workbook.xml')
call bb_put_str(bb, xml_decl//'<Relationships xmlns="'//ns_pkg//'">')
do k = 1, n
   write (ks, "(i0)") k
   call bb_put_str(bb, '<Relationship Id="rId'//trim(ks)//'" Type="'//ns_rel// &
      '/worksheet" Target="worksheets/sheet'//trim(ks)//'.xml"/>')
end do
write (ks, "(i0)") n + 1
call bb_put_str(bb, '<Relationship Id="rId'//trim(ks)//'" Type="'//ns_rel// &
   '/styles" Target="styles.xml"/></Relationships>')
call add_part('xl/_rels/workbook.xml.rels')
call bb_put_str(bb, xml_decl//'<styleSheet xmlns="'//ns_main//'">'// &
   '<numFmts count="1"><numFmt numFmtId="164" formatCode="yyyy-mm-dd"/></numFmts>'// &
   '<fonts count="2"><font><sz val="11"/><name val="Calibri"/><family val="2"/></font>'// &
   '<font><b/><sz val="11"/><name val="Calibri"/><family val="2"/></font></fonts>'// &
   '<fills count="2"><fill><patternFill patternType="none"/></fill>'// &
   '<fill><patternFill patternType="gray125"/></fill></fills>'// &
   '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'// &
   '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'// &
   '<cellXfs count="3"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'// &
   '<xf numFmtId="164" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>'// &
   '<xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/></cellXfs>'// &
   '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'// &
   '</styleSheet>')
call add_part('xl/styles.xml')
do k = 1, n
   call sheet_xml(bb, panels(k), iname)
   write (ks, "(i0)") k
   call add_part('xl/worksheets/sheet'//trim(ks)//'.xml')
end do
call zip_save(zw, path)
contains
subroutine add_part(name)
   character(len=*), intent(in) :: name
   call zip_add(zw, name, bb%b(1:bb%n))
   bb%n = 0
end subroutine add_part
end subroutine xlsx_write

subroutine sheet_xml(bb, ts, iname)
type(byte_buffer), intent(inout) :: bb
type(tseries), intent(in) :: ts
character(len=*), intent(in) :: iname
integer :: i, j, nr, nc
character(len=12) :: rs
nr = size(ts%dates)
nc = size(ts%x, 2)
write (rs, "(i0)") nr + 1
call bb_put_str(bb, xml_decl//'<worksheet xmlns="'//ns_main//'"><dimension ref="A1:'// &
   col_name(nc + 1)//trim(rs)//'"/><cols><col min="1" max="1" width="12" customWidth="1"/></cols>'// &
   '<sheetData><row r="1">')
call put_str_cell('A1', iname)
do j = 1, nc
   call put_str_cell(col_name(j + 1)//'1', trim(ts%names(j)))
end do
call bb_put_str(bb, '</row>')
do i = 1, nr
   write (rs, "(i0)") i + 1
   call bb_put_str(bb, '<row r="'//trim(rs)//'"><c r="A'//trim(rs)//'" s="1"><v>')
   write (rs, "(i0)") ts%dates(i) + EXCEL_EPOCH_1900
   call bb_put_str(bb, trim(rs)//'</v></c>')
   write (rs, "(i0)") i + 1
   do j = 1, nc
      if (is_nan(ts%x(i, j))) cycle
      call bb_put_str(bb, '<c r="'//col_name(j + 1)//trim(rs)//'"><v>'//real_repr(ts%x(i, j))//'</v></c>')
   end do
   call bb_put_str(bb, '</row>')
end do
call bb_put_str(bb, '</sheetData></worksheet>')
contains
subroutine put_str_cell(ref, s)
   character(len=*), intent(in) :: ref, s
   call bb_put_str(bb, '<c r="'//ref//'" t="inlineStr" s="2"><is><t>'//xml_escape(s)//'</t></is></c>')
end subroutine put_str_cell
end subroutine sheet_xml

function col_name(j) result(s)
! spreadsheet column letters: 1 -> A, 26 -> Z, 27 -> AA
integer, intent(in) :: j
character(len=:), allocatable :: s
integer :: k
s = ''
k = j
do while (k > 0)
   s = achar(iachar('A') + mod(k - 1, 26))//s
   k = (k - 1)/26
end do
end function col_name

function xml_escape(s) result(r)
character(len=*), intent(in) :: s
character(len=:), allocatable :: r
integer :: i
r = ''
do i = 1, len(s)
   select case (s(i:i))
   case ('&')
      r = r//'&amp;'
   case ('<')
      r = r//'&lt;'
   case ('>')
      r = r//'&gt;'
   case ('"')
      r = r//'&quot;'
   case default
      r = r//s(i:i)
   end select
end do
end function xml_escape

! ------------------------------------------------------------------ reading

function xml_unescape(s) result(r)
! decode the predefined entities and numeric character references (ASCII range kept,
! other code points become '?')
character(len=*), intent(in) :: s
character(len=:), allocatable :: r
integer :: i, k, code, ios
character(len=:), allocatable :: ent
r = ''
i = 1
do while (i <= len(s))
   if (s(i:i) == '&') then
      k = index(s(i:), ';')
      if (k > 0) then
         ent = s(i + 1:i + k - 2)
         select case (ent)
         case ('amp')
            r = r//'&'
         case ('lt')
            r = r//'<'
         case ('gt')
            r = r//'>'
         case ('quot')
            r = r//'"'
         case ('apos')
            r = r//"'"
         case default
            code = 63
            if (len(ent) > 1) then
               if (ent(1:1) == '#') then
                  if (ent(2:2) == 'x' .or. ent(2:2) == 'X') then
                     read (ent(3:), '(z8)', iostat=ios) code
                  else
                     read (ent(2:), *, iostat=ios) code
                  end if
                  if (ios /= 0 .or. code > 127) code = 63
               end if
            end if
            r = r//achar(code)
         end select
         i = i + k
         cycle
      end if
   end if
   r = r//s(i:i)
   i = i + 1
end do
end function xml_unescape

function attr(tag, name) result(v)
! value of attribute name in an XML start tag ('' when absent)
character(len=*), intent(in) :: tag, name
character(len=:), allocatable :: v
integer :: p, k, q
character(len=1) :: quote, prev
v = ''
p = 1
do
   k = index(tag(p:), name//'=')
   if (k == 0) return
   k = p + k - 1
   prev = ' '
   if (k > 1) prev = tag(k - 1:k - 1)
   if (prev == ' ' .or. prev == achar(9) .or. prev == achar(10) .or. prev == achar(13)) exit
   p = k + 1
end do
q = k + len(name) + 1
quote = tag(q:q)
p = index(tag(q + 1:), quote)
if (p == 0) return
v = xml_unescape(tag(q + 1:q + p - 1))
end function attr

function text_runs(s) result(r)
! concatenation of the <t> elements of an inline string or shared-string item
character(len=*), intent(in) :: s
character(len=:), allocatable :: r
integer :: p, k, e, c
r = ''
p = 1
do
   k = index(s(p:), '<t')
   if (k == 0) exit
   k = p + k - 1
   if (k + 2 > len(s)) exit
   if (s(k + 2:k + 2) /= '>' .and. s(k + 2:k + 2) /= ' ') then
      p = k + 2
      cycle
   end if
   e = index(s(k:), '>') + k - 1
   if (s(e - 1:e - 1) == '/') then
      p = e + 1
      cycle
   end if
   c = index(s(e + 1:), '</t>')
   if (c == 0) exit
   r = r//xml_unescape(s(e + 1:e + c - 1))
   p = e + c + 4
end do
end function text_runs

function part_text(wb, name, ok) result(s)
type(xlsx_book), intent(in) :: wb
character(len=*), intent(in) :: name
logical, intent(out) :: ok
character(len=:), allocatable :: s
integer(int8), allocatable :: raw(:)
integer :: k
s = ''
k = zip_find(wb%entries, name)
ok = k > 0
if (.not. ok) return
call zip_extract(wb%bytes, wb%entries(k), raw, ok)
if (ok) s = bytes_to_str(raw)
end function part_text

subroutine xlsx_open(path, wb)
! read the archive, the sheet list (workbook.xml and its relationships) and the shared strings
character(len=*), intent(in) :: path
type(xlsx_book), intent(out) :: wb
character(len=:), allocatable :: wbx, rels, sst, tag, rid, target
logical :: ok
integer :: p, k, e, n, q
call read_file_bytes(path, wb%bytes, ok)
if (.not. ok) call qis_error('xlsx: cannot read '//trim(path))
call zip_list(wb%bytes, wb%entries, ok)
if (.not. ok) call qis_error('xlsx: not a zip archive: '//trim(path))
wbx = part_text(wb, 'xl/workbook.xml', ok)
if (.not. ok) call qis_error('xlsx: missing or corrupt xl/workbook.xml in '//trim(path))
rels = part_text(wb, 'xl/_rels/workbook.xml.rels', ok)
if (.not. ok) call qis_error('xlsx: missing xl/_rels/workbook.xml.rels in '//trim(path))
k = index(wbx, '<workbookPr')
if (k > 0) then
   e = index(wbx(k:), '>') + k - 1
   tag = attr(wbx(k:e), 'date1904')
   wb%date1904 = tag == '1' .or. tag == 'true'
end if
n = count_tags(wbx, '<sheet ')
allocate (wb%sheet_names(n), wb%sheet_paths(n))
p = 1
do k = 1, n
   q = index(wbx(p:), '<sheet ') + p - 1
   e = index(wbx(q:), '>') + q - 1
   tag = wbx(q:e)
   wb%sheet_names(k) = attr(tag, 'name')
   rid = attr(tag, 'r:id')
   target = rel_target(rels, rid)
   if (len(target) > 0) then
      if (target(1:1) == '/') then
         target = target(2:)
      else
         target = 'xl/'//target
      end if
   end if
   wb%sheet_paths(k) = target
   p = e + 1
end do
allocate (wb%shared(0))
sst = part_text(wb, 'xl/sharedStrings.xml', ok)
if (ok) call parse_shared(sst, wb%shared)
end subroutine xlsx_open

integer function count_tags(s, t)
character(len=*), intent(in) :: s, t
integer :: p, k
count_tags = 0
p = 1
do
   k = index(s(p:), t)
   if (k == 0) exit
   count_tags = count_tags + 1
   p = p + k + len(t) - 1
end do
end function count_tags

function rel_target(rels, rid) result(target)
character(len=*), intent(in) :: rels, rid
character(len=:), allocatable :: target
integer :: p, k, e
target = ''
p = 1
do
   k = index(rels(p:), '<Relationship ')
   if (k == 0) return
   k = p + k - 1
   e = index(rels(k:), '>') + k - 1
   if (attr(rels(k:e), 'Id') == rid) then
      target = attr(rels(k:e), 'Target')
      return
   end if
   p = e + 1
end do
end function rel_target

subroutine parse_shared(sst, shared)
character(len=*), intent(in) :: sst
character(len=slen), allocatable, intent(inout) :: shared(:)
integer :: p, k, e, c, n
n = count_tags(sst, '<si>') + count_tags(sst, '<si ')
deallocate (shared)
allocate (shared(n))
p = 1
do k = 1, n
   c = index(sst(p:), '<si')
   if (c == 0) exit
   c = p + c - 1
   e = index(sst(c:), '</si>')
   if (e == 0) then
      ! self-closing <si/>: empty string
      shared(k) = ''
      p = c + 3
      cycle
   end if
   e = c + e - 1
   shared(k) = text_runs(sst(c:e - 1))
   p = e + 5
end do
end subroutine parse_shared

integer function xlsx_sheet_index(wb, sheet_name)
! position of a sheet by name, 0 when absent
type(xlsx_book), intent(in) :: wb
character(len=*), intent(in) :: sheet_name
integer :: k
xlsx_sheet_index = 0
do k = 1, size(wb%sheet_names)
   if (trim(wb%sheet_names(k)) == trim(sheet_name)) then
      xlsx_sheet_index = k
      return
   end if
end do
end function xlsx_sheet_index

subroutine xlsx_read_sheet(wb, k, ts)
! sheet k as a dated panel: header row = index name and column names, first column = dates
type(xlsx_book), intent(in) :: wb
integer, intent(in) :: k
type(tseries), intent(out) :: ts
character(len=:), allocatable :: s, tag, inner, t, r, v
type(cell_rec), allocatable :: cells(:)
logical :: ok
integer :: p, q, e, ce, ncell, row, col, hdr, maxrow, maxcol, i, j, nr, nc, ios
logical, allocatable :: has_date(:)
integer, allocatable :: rdate(:)
real(dp), allocatable :: x(:, :)
s = part_text(wb, trim(wb%sheet_paths(k)), ok)
if (.not. ok) call qis_error('xlsx: cannot extract '//trim(wb%sheet_paths(k)))
allocate (cells(1024))
ncell = 0
row = 0
col = 0
p = 1
do
   q = index(s(p:), '<')
   if (q == 0) exit
   q = p + q - 1
   if (q + 4 > len(s)) exit
   if (s(q + 1:q + 4) == 'row ' .or. s(q + 1:q + 4) == 'row>') then
      e = index(s(q:), '>') + q - 1
      r = attr(s(q:e), 'r')
      if (len(r) > 0) then
         read (r, *, iostat=ios) row
      else
         row = row + 1
      end if
      col = 0
      p = e + 1
   else if (s(q + 1:q + 2) == 'c ' .or. s(q + 1:q + 2) == 'c>' .or. s(q + 1:q + 2) == 'c/') then
      e = index(s(q:), '>') + q - 1
      tag = s(q:e)
      r = attr(tag, 'r')
      if (len(r) > 0) then
         call parse_ref(r, row, col)
      else
         col = col + 1
      end if
      t = attr(tag, 't')
      if (s(e - 1:e - 1) == '/') then
         p = e + 1
         cycle
      end if
      ce = index(s(e:), '</c>') + e - 1
      inner = s(e + 1:ce - 1)
      p = ce + 4
      call add_cell()
   else
      p = q + 1
   end if
end do
if (ncell == 0) then
   allocate (ts%dates(0), ts%x(0, 0), ts%names(0))
   return
end if
hdr = minval(cells(1:ncell)%row)
maxrow = maxval(cells(1:ncell)%row)
maxcol = maxval(cells(1:ncell)%col)
nc = maxcol - 1
nr = maxrow - hdr
allocate (ts%names(nc), x(nr, nc), rdate(nr), has_date(nr))
ts%names = ''
x = nan()
rdate = 0
has_date = .false.
do i = 1, ncell
   row = cells(i)%row - hdr
   col = cells(i)%col
   if (row == 0) then
      if (col >= 2) then
         if (cells(i)%isnum) then
            ts%names(col - 1) = real_repr(cells(i)%v)
         else
            ts%names(col - 1) = cells(i)%s(1:len(ts%names))
         end if
      end if
   else if (col == 1) then
      if (cells(i)%isnum) then
         if (wb%date1904) then
            rdate(row) = floor(cells(i)%v) - EXCEL_EPOCH_1904
         else
            rdate(row) = floor(cells(i)%v) - EXCEL_EPOCH_1900
         end if
         has_date(row) = .true.
      else if (len_trim(cells(i)%s) >= 8) then
         rdate(row) = parse_date(cells(i)%s)
         has_date(row) = .true.
      end if
   else if (cells(i)%isnum) then
      x(row, col - 1) = cells(i)%v
   end if
end do
ts%dates = pack(rdate, has_date)
allocate (ts%x(size(ts%dates), nc))
do j = 1, nc
   ts%x(:, j) = pack(x(:, j), has_date)
end do
contains
subroutine add_cell()
   type(cell_rec), allocatable :: tmp(:)
   type(cell_rec) :: c
   integer :: si
   c%row = row
   c%col = col
   select case (t)
   case ('inlineStr')
      c%s = text_runs(inner)
   case ('s')
      v = value_text(inner)
      read (v, *, iostat=ios) si
      if (ios /= 0 .or. si < 0 .or. si >= size(wb%shared)) return
      c%s = wb%shared(si + 1)
   case ('str', 'd')
      c%s = value_text(inner)
   case ('b', 'e')
      return
   case default
      v = value_text(inner)
      if (len_trim(v) == 0) return
      read (v, *, iostat=ios) c%v
      if (ios /= 0) return
      c%isnum = .true.
   end select
   if (ncell == size(cells)) then
      allocate (tmp(2*size(cells)))
      tmp(1:ncell) = cells(1:ncell)
      call move_alloc(tmp, cells)
   end if
   ncell = ncell + 1
   cells(ncell) = c
end subroutine add_cell
end subroutine xlsx_read_sheet

function value_text(inner) result(v)
character(len=*), intent(in) :: inner
character(len=:), allocatable :: v
integer :: k, e, c
v = ''
k = index(inner, '<v')
if (k == 0) return
e = index(inner(k:), '>') + k - 1
if (inner(e - 1:e - 1) == '/') return
c = index(inner(e + 1:), '</v>')
if (c == 0) return
v = xml_unescape(inner(e + 1:e + c - 1))
end function value_text

subroutine parse_ref(r, row, col)
! 'AB12' -> row 12, column 28
character(len=*), intent(in) :: r
integer, intent(inout) :: row, col
integer :: i, ic, c, rr
c = 0
rr = 0
do i = 1, len(r)
   ic = iachar(r(i:i))
   if (ic >= iachar('A') .and. ic <= iachar('Z')) then
      c = 26*c + ic - iachar('A') + 1
   else if (ic >= iachar('a') .and. ic <= iachar('z')) then
      c = 26*c + ic - iachar('a') + 1
   else if (ic >= iachar('0') .and. ic <= iachar('9')) then
      rr = 10*rr + ic - iachar('0')
   end if
end do
if (c > 0) col = c
if (rr > 0) row = rr
end subroutine parse_ref

end module qis_xlsx
