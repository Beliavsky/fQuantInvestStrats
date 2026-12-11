! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Support for the storage functions of qis/file_utils.py without external libraries:
! CRC-32 (ZIP, gzip) and a DEFLATE decoder (RFC 1951 inflate, with the gzip RFC 1952 and
! zlib RFC 1950 wrappers), needed to read .xlsx files written by openpyxl / Excel and
! GZIP-compressed parquet pages. The decoder follows the canonical-Huffman scheme of
! Mark Adler's puff.c.
module qis_deflate
use qis_bytes, only: int8, int64, byte_buffer, bb_reserve, get_u8, get_u16
implicit none
private
public :: crc32, inflate, gunzip, zlib_inflate

type :: huffman
   integer :: count(0:15) = 0
   integer, allocatable :: symbol(:)
end type huffman

type :: bit_reader
   integer :: pos = 0          ! next byte (0-based)
   integer(int64) :: buf = 0   ! bit accumulator
   integer :: cnt = 0          ! bits in buf
   logical :: err = .false.
end type bit_reader

integer, parameter :: lbase(0:28) = [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, &
   35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258]
integer, parameter :: lext(0:28) = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, &
   4, 4, 4, 4, 5, 5, 5, 5, 0]
integer, parameter :: dbase(0:29) = [1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, &
   257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577]
integer, parameter :: dext(0:29) = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, &
   9, 9, 10, 10, 11, 11, 12, 12, 13, 13]
integer, parameter :: clorder(19) = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15]

contains

function crc32(b, crc_in) result(crc)
! CRC-32 (IEEE 802.3, reflected polynomial 0xEDB88320) of the bytes b, optionally continuing
! from a previous value crc_in; the result is in the low 32 bits
integer(int8), intent(in) :: b(:)
integer(int64), intent(in), optional :: crc_in
integer(int64) :: crc
integer(int64), save :: table(0:255)
logical, save :: init = .false.
integer(int64), parameter :: mask32 = 4294967295_int64, poly = 3988292384_int64
integer(int64) :: c
integer :: i, k
if (.not. init) then
   do i = 0, 255
      c = i
      do k = 1, 8
         if (iand(c, 1_int64) /= 0) then
            c = ieor(poly, shiftr(c, 1))
         else
            c = shiftr(c, 1)
         end if
      end do
      table(i) = c
   end do
   init = .true.
end if
crc = mask32
if (present(crc_in)) crc = ieor(crc_in, mask32)
do i = 1, size(b)
   crc = ieor(table(iand(ieor(crc, int(b(i), int64)), 255_int64)), shiftr(crc, 8))
end do
crc = ieor(crc, mask32)
end function crc32

integer function bits(br, inp, need)
! need bits from the input, least significant bit first
type(bit_reader), intent(inout) :: br
integer(int8), intent(in) :: inp(0:)
integer, intent(in) :: need
do while (br%cnt < need)
   if (br%pos > ubound(inp, 1)) then
      br%err = .true.
      bits = 0
      return
   end if
   br%buf = ior(br%buf, shiftl(int(iand(int(inp(br%pos)), 255), int64), br%cnt))
   br%pos = br%pos + 1
   br%cnt = br%cnt + 8
end do
bits = int(iand(br%buf, shiftl(1_int64, need) - 1))
br%buf = shiftr(br%buf, need)
br%cnt = br%cnt - need
end function bits

subroutine construct(h, length)
! canonical Huffman table from code lengths
type(huffman), intent(inout) :: h
integer, intent(in) :: length(0:)
integer :: offs(15), len_, sym, n
n = size(length)
h%count = 0
do sym = 0, n - 1
   h%count(length(sym)) = h%count(length(sym)) + 1
end do
offs(1) = 0
do len_ = 1, 14
   offs(len_ + 1) = offs(len_) + h%count(len_)
end do
if (allocated(h%symbol)) deallocate (h%symbol)
allocate (h%symbol(0:n - 1))
h%symbol = 0
do sym = 0, n - 1
   if (length(sym) /= 0) then
      h%symbol(offs(length(sym))) = sym
      offs(length(sym)) = offs(length(sym)) + 1
   end if
end do
end subroutine construct

integer function decode(br, inp, h)
type(bit_reader), intent(inout) :: br
integer(int8), intent(in) :: inp(0:)
type(huffman), intent(in) :: h
integer :: code, first, cnt, idx, len_
code = 0
first = 0
idx = 0
do len_ = 1, 15
   code = ior(code, bits(br, inp, 1))
   cnt = h%count(len_)
   if (code - cnt < first) then
      decode = h%symbol(idx + (code - first))
      return
   end if
   idx = idx + cnt
   first = first + cnt
   first = shiftl(first, 1)
   code = shiftl(code, 1)
   if (br%err) exit
end do
decode = -1
br%err = .true.
end function decode

subroutine put_out(out, v)
type(byte_buffer), intent(inout) :: out
integer(int8), intent(in) :: v
if (out%n + 1 > size(out%b)) call bb_reserve(out, 1)
out%n = out%n + 1
out%b(out%n) = v
end subroutine put_out

subroutine codes(br, inp, out, lencode, distcode)
type(bit_reader), intent(inout) :: br
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
type(huffman), intent(in) :: lencode, distcode
integer :: sym, len_, dist, k, src
do
   sym = decode(br, inp, lencode)
   if (br%err .or. sym < 0) then
      br%err = .true.
      return
   end if
   if (sym < 256) then
      call put_out(out, int(merge(sym - 256, sym, sym > 127), int8))
   else if (sym == 256) then
      return
   else
      sym = sym - 257
      if (sym >= 29) then
         br%err = .true.
         return
      end if
      len_ = lbase(sym) + bits(br, inp, lext(sym))
      sym = decode(br, inp, distcode)
      if (sym < 0 .or. sym >= 30) then
         br%err = .true.
         return
      end if
      dist = dbase(sym) + bits(br, inp, dext(sym))
      if (dist > out%n) then
         br%err = .true.
         return
      end if
      call bb_reserve(out, len_)
      src = out%n - dist
      do k = 1, len_
         out%b(out%n + k) = out%b(src + k)
      end do
      out%n = out%n + len_
   end if
end do
end subroutine codes

subroutine inflate(inp, out, ok, start, consumed)
! decompress a raw DEFLATE stream (RFC 1951) beginning at 0-based byte start of inp,
! appending to out; consumed returns the number of input bytes used
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
integer, intent(in), optional :: start
integer, intent(out), optional :: consumed
type(bit_reader) :: br
type(huffman) :: lencode, distcode
integer :: last, btype, n, nlen, ndist, ncode, idx, sym, rep, k, length(0:319)
br%pos = 0
if (present(start)) br%pos = start
call bb_reserve(out, max(1024, 3*size(inp)))
do
   last = bits(br, inp, 1)
   btype = bits(br, inp, 2)
   if (br%err) exit
   select case (btype)
   case (0)
      br%buf = 0
      br%cnt = 0
      if (br%pos + 4 > size(inp)) then
         br%err = .true.
         exit
      end if
      n = get_u16(inp, br%pos)
      if (ieor(n, get_u16(inp, br%pos + 2)) /= 65535) then
         br%err = .true.
         exit
      end if
      br%pos = br%pos + 4
      if (br%pos + n > size(inp)) then
         br%err = .true.
         exit
      end if
      call bb_reserve(out, n)
      out%b(out%n + 1:out%n + n) = inp(br%pos:br%pos + n - 1)
      out%n = out%n + n
      br%pos = br%pos + n
   case (1)
      length(0:143) = 8
      length(144:255) = 9
      length(256:279) = 7
      length(280:287) = 8
      call construct(lencode, length(0:287))
      length(0:29) = 5
      call construct(distcode, length(0:29))
      call codes(br, inp, out, lencode, distcode)
   case (2)
      nlen = bits(br, inp, 5) + 257
      ndist = bits(br, inp, 5) + 1
      ncode = bits(br, inp, 4) + 4
      if (nlen > 286 .or. ndist > 30) then
         br%err = .true.
         exit
      end if
      length(0:18) = 0
      do k = 1, ncode
         length(clorder(k)) = bits(br, inp, 3)
      end do
      call construct(lencode, length(0:18))
      idx = 0
      do while (idx < nlen + ndist)
         sym = decode(br, inp, lencode)
         if (br%err) exit
         if (sym < 16) then
            length(idx) = sym
            idx = idx + 1
         else
            rep = 0
            if (sym == 16) then
               if (idx == 0) then
                  br%err = .true.
                  exit
               end if
               rep = length(idx - 1)
               n = 3 + bits(br, inp, 2)
            else if (sym == 17) then
               n = 3 + bits(br, inp, 3)
            else
               n = 11 + bits(br, inp, 7)
            end if
            if (idx + n > nlen + ndist) then
               br%err = .true.
               exit
            end if
            length(idx:idx + n - 1) = rep
            idx = idx + n
         end if
      end do
      if (br%err) exit
      call construct(lencode, length(0:nlen - 1))
      call construct(distcode, length(nlen:nlen + ndist - 1))
      call codes(br, inp, out, lencode, distcode)
   case default
      br%err = .true.
   end select
   if (br%err .or. last == 1) exit
end do
ok = .not. br%err
if (present(consumed)) then
   consumed = br%pos - br%cnt/8
   if (present(start)) consumed = consumed - start
end if
end subroutine inflate

subroutine gunzip(inp, out, ok)
! decompress a gzip member (RFC 1952): header, DEFLATE data, CRC-32 and size trailer
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
integer :: p, flg
ok = .false.
if (size(inp) < 18) return
if (get_u8(inp, 0) /= 31 .or. get_u8(inp, 1) /= 139 .or. get_u8(inp, 2) /= 8) return
flg = get_u8(inp, 3)
p = 10
if (iand(flg, 4) /= 0) p = p + 2 + get_u16(inp, p)
if (iand(flg, 8) /= 0) then
   do while (inp(p) /= 0)
      p = p + 1
   end do
   p = p + 1
end if
if (iand(flg, 16) /= 0) then
   do while (inp(p) /= 0)
      p = p + 1
   end do
   p = p + 1
end if
if (iand(flg, 2) /= 0) p = p + 2
call inflate(inp, out, ok, start=p)
end subroutine gunzip

subroutine zlib_inflate(inp, out, ok)
! decompress a zlib stream (RFC 1950): 2-byte header, DEFLATE data, Adler-32 trailer
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
ok = .false.
if (size(inp) < 6) return
if (iand(get_u8(inp, 0), 15) /= 8 .or. mod(256*get_u8(inp, 0) + get_u8(inp, 1), 31) /= 0) return
call inflate(inp, out, ok, start=2)
end subroutine zlib_inflate

end module qis_deflate
