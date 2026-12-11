! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Decompressors for the default codecs of the pandas writers used by qis/file_utils.py:
! Snappy (pandas DataFrame.to_parquet default) and LZ4 (block format, and the LZ4 frame format
! used by DataFrame.to_feather by default), and the Hadoop framing of LZ4 blocks used by the
! deprecated parquet LZ4 codec (pyarrow compression='lz4'). ZSTD is in qis_zstd; Brotli is not
! implemented.
module qis_codecs
use qis_bytes, only: int8, int64, byte_buffer, bb_reserve, get_u8, get_u16, get_i32, get_u32
implicit none
private
public :: snappy_decompress, lz4_block_decompress, lz4_frame_decompress, lz4_hadoop_decompress

contains

subroutine copy_match(out, offset, length, ok)
type(byte_buffer), intent(inout) :: out
integer, intent(in) :: offset, length
logical, intent(inout) :: ok
integer :: k, src
if (offset <= 0 .or. offset > out%n) then
   ok = .false.
   return
end if
call bb_reserve(out, length)
src = out%n - offset
do k = 1, length
   out%b(out%n + k) = out%b(src + k)
end do
out%n = out%n + length
end subroutine copy_match

subroutine copy_lit(out, inp, p, length, ok)
type(byte_buffer), intent(inout) :: out
integer(int8), intent(in) :: inp(0:)
integer, intent(in) :: p, length
logical, intent(inout) :: ok
if (p + length > size(inp)) then
   ok = .false.
   return
end if
call bb_reserve(out, length)
out%b(out%n + 1:out%n + length) = inp(p:p + length - 1)
out%n = out%n + length
end subroutine copy_lit

subroutine snappy_decompress(inp, out, ok)
! raw Snappy block: varint uncompressed length, then literal / copy elements
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
integer :: p, tag, length, offset, sh, c, n, total, start_n
ok = .true.
p = 0
total = 0
sh = 0
do
   c = get_u8(inp, p)
   p = p + 1
   total = ior(total, shiftl(iand(c, 127), sh))
   if (c < 128) exit
   sh = sh + 7
end do
call bb_reserve(out, max(total, 1))
start_n = out%n
do while (p < size(inp) .and. ok)
   tag = get_u8(inp, p)
   p = p + 1
   select case (iand(tag, 3))
   case (0)
      length = shiftr(tag, 2)
      if (length >= 60) then
         n = length - 59
         length = 0
         do c = 0, n - 1
            length = ior(length, shiftl(get_u8(inp, p + c), 8*c))
         end do
         p = p + n
      end if
      length = length + 1
      call copy_lit(out, inp, p, length, ok)
      p = p + length
   case (1)
      length = iand(shiftr(tag, 2), 7) + 4
      offset = ior(shiftl(shiftr(tag, 5), 8), get_u8(inp, p))
      p = p + 1
      call copy_match(out, offset, length, ok)
   case (2)
      length = shiftr(tag, 2) + 1
      offset = get_u16(inp, p)
      p = p + 2
      call copy_match(out, offset, length, ok)
   case (3)
      length = shiftr(tag, 2) + 1
      offset = get_i32(inp, p)
      p = p + 4
      call copy_match(out, offset, length, ok)
   end select
end do
if (out%n - start_n /= total) ok = .false.
end subroutine snappy_decompress

subroutine lz4_block_decompress(inp, start, length, out, ok)
! LZ4 block format: sequences of (token, literals, 2-byte offset, match); matches may reach
! back into earlier output already in out (linked blocks of a frame)
integer(int8), intent(in) :: inp(0:)
integer, intent(in) :: start, length
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
integer :: p, pend, token, lit, mlen, c, offset
ok = .true.
p = start
pend = start + length
do while (p < pend .and. ok)
   token = get_u8(inp, p)
   p = p + 1
   lit = shiftr(token, 4)
   if (lit == 15) then
      do
         c = get_u8(inp, p)
         p = p + 1
         lit = lit + c
         if (c /= 255) exit
      end do
   end if
   if (lit > 0) then
      call copy_lit(out, inp, p, lit, ok)
      p = p + lit
   end if
   if (p >= pend) exit
   offset = get_u16(inp, p)
   p = p + 2
   mlen = iand(token, 15)
   if (mlen == 15) then
      do
         c = get_u8(inp, p)
         p = p + 1
         mlen = mlen + c
         if (c /= 255) exit
      end do
   end if
   call copy_match(out, offset, mlen + 4, ok)
end do
end subroutine lz4_block_decompress

subroutine lz4_frame_decompress(inp, out, ok)
! LZ4 frame format (magic 0x184D2204): frame descriptor, data blocks (compressed or stored),
! optional block / content checksums (not verified); concatenated and skippable frames handled
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
integer :: p, flg, bsize
integer(int64) :: magic, word
ok = .true.
p = 0
do while (p + 4 <= size(inp))
   magic = get_u32(inp, p)
   if (iand(magic, -16_int64) == int(z'184D2A50', int64)) then   ! skippable frame
      p = p + 8 + int(get_u32(inp, p + 4))
      cycle
   end if
   if (magic /= int(z'184D2204', int64)) then
      ok = .false.
      return
   end if
   flg = get_u8(inp, p + 4)
   p = p + 6
   if (iand(flg, 8) /= 0) p = p + 8      ! content size
   if (iand(flg, 1) /= 0) p = p + 4      ! dictionary id
   p = p + 1                             ! header checksum
   do
      word = get_u32(inp, p)
      p = p + 4
      if (word == 0) exit
      bsize = int(iand(word, 2147483647_int64))
      if (iand(word, 2147483648_int64) /= 0) then
         call copy_stored(bsize)
      else
         call lz4_block_decompress(inp, p, bsize, out, ok)
      end if
      if (.not. ok) return
      p = p + bsize
      if (iand(flg, 16) /= 0) p = p + 4  ! block checksum
   end do
   if (iand(flg, 4) /= 0) p = p + 4      ! content checksum
end do
contains
subroutine copy_stored(n)
   integer, intent(in) :: n
   call bb_reserve(out, n)
   out%b(out%n + 1:out%n + n) = inp(p:p + n - 1)
   out%n = out%n + n
end subroutine copy_stored
end subroutine lz4_frame_decompress

subroutine lz4_hadoop_decompress(inp, out, ok)
! parquet codec LZ4 (id 5): blocks of [big-endian uncompressed size, big-endian compressed size,
! LZ4 block]; like Arrow, falls back to a single raw LZ4 block when the framing does not fit
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
integer :: p, n0, start_n
integer(int64) :: ulen, clen
start_n = out%n
ok = size(inp) >= 8
p = 0
do while (ok .and. p + 8 <= size(inp))
   ulen = be32(p)
   clen = be32(p + 4)
   p = p + 8
   if (clen > size(inp) - p) then
      ok = .false.
      exit
   end if
   n0 = out%n
   call lz4_block_decompress(inp, p, int(clen), out, ok)
   if (ok) ok = out%n - n0 == ulen
   p = p + int(clen)
end do
if (ok) ok = p == size(inp)
if (.not. ok) then
   out%n = start_n
   call lz4_block_decompress(inp, 0, size(inp), out, ok)
end if
contains
integer(int64) function be32(q)
   integer, intent(in) :: q
   be32 = ior(ior(shiftl(int(get_u8(inp, q), int64), 24), shiftl(int(get_u8(inp, q + 1), int64), 16)), &
      ior(shiftl(int(get_u8(inp, q + 2), int64), 8), int(get_u8(inp, q + 3), int64)))
end function be32
end subroutine lz4_hadoop_decompress

end module qis_codecs
