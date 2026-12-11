! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! A minimal direct PDF writer standing in for matplotlib's PdfPages backend, which qis uses to
! save the figures of qis/portfolio/reports (generate_*_factsheet(...) -> qis.save_figs_to_pdf):
! PDF 1.4, one uncompressed content stream per page, the standard Type1 fonts Helvetica and
! Helvetica-Bold with WinAnsiEncoding (no embedding needed), vector paths and text only, and
! constant-alpha transparency: a content stream selects '/GA<k> gs' (k = alpha in percent) and
! pdf_write adds the ExtGState << /ca /CA >> resources of the names used on each page.
! Also provides the growable string buffer used by the SVG / HTML writers and the Helvetica
! advance widths (from the Adobe core-14 AFM files) used to align text identically in the
! SVG and PDF renderings.
module qis_pdf
use qis_kinds, only: dp
implicit none
private
public :: sbuf_t, pdf_doc_t, pdf_new_page, pdf_add, pdf_write, text_width, pdf_escape, pdf_num, &
   SUPERSCRIPT_TWO

character(len=2), parameter :: SUPERSCRIPT_TWO = char(194)//char(178)   ! UTF-8 for U+00B2

type :: sbuf_t
   ! growable character buffer (amortised O(1) appends); stored as a character(len=1) array
   ! because gfortran 15 corrupts the heap when copying arrays of derived types with
   ! deferred-length character components
   character(len=1), allocatable :: c(:)
   integer :: n = 0
contains
   procedure :: add => sbuf_add
   procedure :: str => sbuf_str
   procedure :: clear => sbuf_clear
end type sbuf_t

type :: pdf_doc_t
   ! pages of a PDF document: one content stream and one media box per page
   type(sbuf_t), allocatable :: pages(:)
   real(dp), allocatable :: width(:), height(:)
   integer :: npages = 0
end type pdf_doc_t

! Helvetica / Helvetica-Bold advance widths (1/1000 em) of the characters 32..126
integer, parameter :: hv(95) = [278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, &
   278, 333, 278, 278, 556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, &
   584, 556, 1015, 667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, &
   667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556, 333, 556, &
   556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, &
   278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584]
integer, parameter :: hvb(95) = [278, 333, 474, 556, 556, 889, 722, 238, 333, 333, 389, 584, &
   278, 333, 278, 278, 556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 333, 333, 584, 584, &
   584, 611, 975, 722, 722, 722, 722, 667, 611, 778, 722, 278, 556, 722, 611, 833, 722, 778, &
   667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 333, 278, 333, 584, 556, 333, 556, &
   611, 556, 611, 556, 333, 611, 611, 278, 278, 556, 278, 889, 611, 611, 611, 611, 389, 556, &
   333, 611, 556, 778, 556, 556, 500, 389, 280, 389, 584]

contains

! ---------------------------------------------------------------- string buffer

subroutine sbuf_add(b, s)
! append s to the buffer, doubling the capacity when needed
class(sbuf_t), intent(inout) :: b
character(len=*), intent(in) :: s
character(len=1), allocatable :: tmp(:)
integer :: cap, ls, i
ls = len(s)
if (.not. allocated(b%c)) then
   allocate (b%c(max(4096, 2*ls)))
   b%n = 0
end if
cap = size(b%c)
if (b%n + ls > cap) then
   do while (b%n + ls > cap)
      cap = 2*cap
   end do
   allocate (tmp(cap))
   tmp(1:b%n) = b%c(1:b%n)
   call move_alloc(tmp, b%c)
end if
do i = 1, ls
   b%c(b%n + i) = s(i:i)
end do
b%n = b%n + ls
end subroutine sbuf_add

function sbuf_str(b) result(s)
! the buffer contents
class(sbuf_t), intent(in) :: b
character(len=:), allocatable :: s
integer :: i
allocate (character(len=b%n) :: s)
do i = 1, b%n
   s(i:i) = b%c(i)
end do
end function sbuf_str

subroutine sbuf_clear(b)
class(sbuf_t), intent(inout) :: b
b%n = 0
end subroutine sbuf_clear

! ---------------------------------------------------------------- text helpers

real(dp) function text_width(s, size, bold) result(w)
! advance width in points of the (UTF-8) string s in Helvetica(-Bold) at the given size;
! a multi-byte character counts as one average glyph
character(len=*), intent(in) :: s
real(dp), intent(in) :: size
logical, intent(in), optional :: bold
integer :: i, c, tot
logical :: b
b = .false.
if (present(bold)) b = bold
tot = 0
i = 1
do while (i <= len(s))
   c = iachar(s(i:i))
   if (c >= 32 .and. c <= 126) then
      if (b) then
         tot = tot + hvb(c - 31)
      else
         tot = tot + hv(c - 31)
      end if
      i = i + 1
   else if (c >= 192) then      ! UTF-8 lead byte
      tot = tot + 556
      i = i + 1
      do while (i <= len(s))
         if (iachar(s(i:i)) < 128 .or. iachar(s(i:i)) >= 192) exit
         i = i + 1
      end do
   else
      i = i + 1
   end if
end do
w = tot*size/1000.0_dp
end function text_width

function pdf_escape(s) result(e)
! PDF literal-string escape of a UTF-8 string in WinAnsiEncoding: \ ( ) escaped, the
! Latin-1 range mapped to its octal code, en dash / minus / Greek capital delta approximated
character(len=*), intent(in) :: s
character(len=:), allocatable :: e
type(sbuf_t) :: b
integer :: i, c, c2, cp
character(len=4) :: oct
i = 1
call b%add('')
do while (i <= len(s))
   c = iachar(s(i:i))
   if (c == 92 .or. c == 40 .or. c == 41) then
      call b%add(achar(92)//s(i:i))
      i = i + 1
   else if (c >= 32 .and. c <= 126) then
      call b%add(s(i:i))
      i = i + 1
   else if (c >= 194 .and. c <= 223 .and. i < len(s)) then
      c2 = iachar(s(i + 1:i + 1))
      cp = (c - 192)*64 + (c2 - 128)
      if (cp >= 160 .and. cp <= 255) then
         write (oct, "(a1,o3.3)") achar(92), cp
         call b%add(oct)
      else if (cp == 916) then           ! Greek capital delta
         call b%add('D')
      else
         call b%add('?')
      end if
      i = i + 2
   else if (c >= 224 .and. c <= 239 .and. i + 2 <= len(s)) then
      cp = (c - 224)*4096 + (iachar(s(i + 1:i + 1)) - 128)*64 + (iachar(s(i + 2:i + 2)) - 128)
      select case (cp)
      case (8211)                         ! en dash -> WinAnsi 0x96
         call b%add(achar(92)//'226')
      case (8212)                         ! em dash
         call b%add(achar(92)//'227')
      case (8722)                         ! minus sign
         call b%add('-')
      case (8805)                         ! >=
         call b%add('>=')
      case (8594)                         ! right arrow
         call b%add('->')
      case default
         call b%add('?')
      end select
      i = i + 3
   else
      i = i + 1
   end if
end do
e = b%str()
end function pdf_escape

function pdf_num(x) result(s)
! compact decimal number for content streams (2 decimals, no exponent)
real(dp), intent(in) :: x
character(len=:), allocatable :: s
character(len=32) :: buf
integer :: k
if (abs(x) < 0.005_dp) then
   s = '0'
   return
end if
write (buf, "(f0.2)") x
s = trim(adjustl(buf))
k = len(s)
do while (k > 1 .and. s(k:k) == '0')
   k = k - 1
end do
if (s(k:k) == '.') k = k - 1
s = s(1:k)
if (s(1:1) == '.') then
   s = '0'//s
else if (len(s) >= 2) then
   if (s(1:2) == '-.') s = '-0'//s(2:)
end if
end function pdf_num

! ---------------------------------------------------------------- document

subroutine pdf_new_page(doc, width, height)
! start a new page of the given size in points (default A4 portrait 595.28 x 841.89)
type(pdf_doc_t), intent(inout) :: doc
real(dp), intent(in), optional :: width, height
type(sbuf_t), allocatable :: tmp(:)
real(dp), allocatable :: tw(:), th(:)
integer :: n
n = doc%npages
if (.not. allocated(doc%pages)) then
   allocate (doc%pages(8), doc%width(8), doc%height(8))
else if (n == size(doc%pages)) then
   allocate (tmp(2*n), tw(2*n), th(2*n))
   tmp(1:n) = doc%pages(1:n)
   tw(1:n) = doc%width(1:n)
   th(1:n) = doc%height(1:n)
   call move_alloc(tmp, doc%pages)
   call move_alloc(tw, doc%width)
   call move_alloc(th, doc%height)
end if
n = n + 1
doc%npages = n
doc%width(n) = 595.28_dp
doc%height(n) = 841.89_dp
if (present(width)) doc%width(n) = width
if (present(height)) doc%height(n) = height
call doc%pages(n)%clear()
call doc%pages(n)%add('')
end subroutine pdf_new_page

subroutine pdf_add(doc, content)
! append content-stream operators to the current page
type(pdf_doc_t), intent(inout) :: doc
character(len=*), intent(in) :: content
if (doc%npages == 0) call pdf_new_page(doc)
call doc%pages(doc%npages)%add(content)
end subroutine pdf_add

subroutine pdf_write(doc, file, title)
! write the document: catalog, page tree, two font resources, one page object and one
! uncompressed content stream per page, cross-reference table and trailer
type(pdf_doc_t), intent(in) :: doc
character(len=*), intent(in) :: file
character(len=*), intent(in), optional :: title
type(sbuf_t) :: out
integer, allocatable :: offs(:)
integer :: nobj, k, iu, p
character(len=:), allocatable :: kids
character(len=32) :: buf
character(len=1), parameter :: lf = achar(10)
! objects: 1 catalog, 2 pages, 3 F1, 4 F2, 5 info, then (page, content) pairs
nobj = 5 + 2*doc%npages
allocate (offs(nobj))
call out%add('%PDF-1.4'//lf//'%'//char(226)//char(227)//char(207)//char(211)//lf)
offs(1) = out%n
call out%add('1 0 obj'//lf//'<< /Type /Catalog /Pages 2 0 R >>'//lf//'endobj'//lf)
kids = ''
do p = 1, doc%npages
   kids = kids//itoa(5 + 2*p - 1)//' 0 R '
end do
offs(2) = out%n
call out%add('2 0 obj'//lf//'<< /Type /Pages /Kids [ '//kids//'] /Count '//itoa(doc%npages)// &
   ' >>'//lf//'endobj'//lf)
offs(3) = out%n
call out%add('3 0 obj'//lf//'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica '// &
   '/Encoding /WinAnsiEncoding >>'//lf//'endobj'//lf)
offs(4) = out%n
call out%add('4 0 obj'//lf//'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold '// &
   '/Encoding /WinAnsiEncoding >>'//lf//'endobj'//lf)
offs(5) = out%n
if (present(title)) then
   call out%add('5 0 obj'//lf//'<< /Title ('//pdf_escape(title)//') /Producer (fqis qis_pdf) >>'// &
      lf//'endobj'//lf)
else
   call out%add('5 0 obj'//lf//'<< /Producer (fqis qis_pdf) >>'//lf//'endobj'//lf)
end if
do p = 1, doc%npages
   k = 5 + 2*p - 1
   offs(k) = out%n
   call out%add(itoa(k)//' 0 obj'//lf//'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 '// &
      pdf_num(doc%width(p))//' '//pdf_num(doc%height(p))//'] /Resources << /Font << /F1 3 0 R '// &
      '/F2 4 0 R >>'//page_extgstates(doc%pages(p))//' >> /Contents '//itoa(k + 1)//' 0 R >>'//lf// &
      'endobj'//lf)
   offs(k + 1) = out%n
   call out%add(itoa(k + 1)//' 0 obj'//lf//'<< /Length '//itoa(doc%pages(p)%n)//' >>'//lf// &
      'stream'//lf)
   call out%add(doc%pages(p)%str())
   call out%add(lf//'endstream'//lf//'endobj'//lf)
end do
k = out%n
call out%add('xref'//lf//'0 '//itoa(nobj + 1)//lf//'0000000000 65535 f '//lf)
do p = 1, nobj
   write (buf, "(i10.10,a)") offs(p), ' 00000 n '
   call out%add(trim(buf)//' '//lf)
end do
call out%add('trailer'//lf//'<< /Size '//itoa(nobj + 1)//' /Root 1 0 R /Info 5 0 R >>'//lf// &
   'startxref'//lf//itoa(k)//lf//'%%EOF'//lf)
open (newunit=iu, file=file, access='stream', form='unformatted', status='replace', action='write')
write (iu) out%str()
close (iu)
end subroutine pdf_write

function page_extgstates(b) result(s)
! ' /ExtGState << /GA<k> << /Type /ExtGState /ca a /CA a >> ... >>' for every transparency
! state '/GA<k> gs' (alpha a = k / 100, k = 0..100) used in the content stream b ('' if none)
type(sbuf_t), intent(in) :: b
character(len=:), allocatable :: s
logical :: used(0:100)
integer :: i, j, k
used = .false.
do i = 1, b%n - 6
   if (b%c(i) /= '/' .or. b%c(i + 1) /= 'G' .or. b%c(i + 2) /= 'A') cycle
   k = 0
   j = i + 3
   do while (j <= b%n .and. j <= i + 5)
      if (b%c(j) < '0' .or. b%c(j) > '9') exit
      k = 10*k + iachar(b%c(j)) - 48
      j = j + 1
   end do
   if (j == i + 3 .or. j + 2 > b%n) cycle
   if (b%c(j) == ' ' .and. b%c(j + 1) == 'g' .and. b%c(j + 2) == 's' .and. k <= 100) used(k) = .true.
end do
s = ''
if (.not. any(used)) return
s = ' /ExtGState <<'
do k = 0, 100
   if (used(k)) s = s//' /GA'//itoa(k)//' << /Type /ExtGState /ca '//pdf_num(k/100.0_dp)// &
      ' /CA '//pdf_num(k/100.0_dp)//' >>'
end do
s = s//' >>'
end function page_extgstates

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: buf
write (buf, "(i0)") i
s = trim(buf)
end function itoa

end module qis_pdf
