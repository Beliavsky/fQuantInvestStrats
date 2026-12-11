! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Zstandard (RFC 8878) for the zstd-compressed files of the pandas / pyarrow writers used by
! qis/file_utils.py (DataFrame.to_feather(compression='zstd'), DataFrame.to_parquet(
! compression='zstd')), without external libraries.
! Decompression: any number of (concatenated / skippable) frames; raw, RLE and compressed blocks;
! literals raw, RLE, Huffman-compressed (1 or 4 streams, FSE-compressed or direct weights) and
! treeless (previous table); sequences with predefined, RLE, FSE-compressed and repeat tables;
! repeat offsets; frame content size checked; the optional content checksum (XXH64) verified.
! Dictionaries are not supported (frames with a dictionary id are rejected).
! Compression: valid frames made of raw and RLE blocks (no entropy coding), with the content size
! and optionally the content checksum, which any zstd decoder (pyarrow included) reads.
module qis_zstd
use qis_bytes, only: int8, int64, byte_buffer, bb_reserve, bb_put_u8, bb_put_i32, bb_put_i64, &
   bb_put_bytes, get_u8, get_u16, get_u32
implicit none
private
public :: zstd_decompress, zstd_compress, xxh64

integer, parameter :: block_max = 131072
integer, parameter :: did_bytes(0:3) = [0, 1, 2, 4], fcs_bytes(0:3) = [0, 2, 4, 8]

type :: fse_table
   integer :: al = -1                     ! accuracy log; -1 = undefined
   integer, allocatable :: sym(:), nb(:), base(:)   ! indexed by state 0 .. 2**al - 1
end type fse_table

type :: huf_table
   integer :: maxbits = 0                 ! 0 = undefined
   integer, allocatable :: sym(:), nb(:)
end type huf_table

type :: bitrev                            ! backward bit stream over inp(s : s + len - 1)
   integer :: s = 0, len = 0, pos = 0     ! pos = bits not yet consumed (negative = overread)
end type bitrev

! predefined distributions and the code tables of RFC 8878 section 3.1.1.3.2
integer, parameter :: ll_def(0:35) = [4, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 2, 2, 2, 2, &
   2, 2, 2, 2, 2, 3, 2, 1, 1, 1, 1, 1, -1, -1, -1, -1]
integer, parameter :: ml_def(0:52) = [1, 4, 3, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, &
   1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, -1, -1, -1, &
   -1, -1, -1]
integer, parameter :: of_def(0:28) = [1, 1, 1, 1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, &
   1, 1, 1, 1, -1, -1, -1, -1, -1]
integer, parameter :: ll_base(0:35) = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, &
   18, 20, 22, 24, 28, 32, 40, 48, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536]
integer, parameter :: ll_bits(0:35) = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, &
   1, 2, 2, 3, 3, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16]
integer, parameter :: ml_base(0:52) = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, &
   19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 37, 39, 41, 43, 47, 51, &
   59, 67, 83, 99, 131, 259, 515, 1027, 2051, 4099, 8195, 16387, 32771, 65539]
integer, parameter :: ml_bits(0:52) = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 3, 4, 4, 5, 7, 8, 9, 10, 11, 12, &
   13, 14, 15, 16]

contains

! ================================================================ bit access

pure integer function highbit(v)
! index of the highest set bit of v > 0
integer, intent(in) :: v
highbit = bit_size(v) - 1 - leadz(v)
end function highbit

pure integer(int64) function peek_bits(inp, s, len, p, n) result(v)
! n (<= 32) bits starting at bit p of the little-endian bit string inp(s : s + len - 1);
! bits outside the segment read as zero
integer(int8), intent(in) :: inp(0:)
integer, intent(in) :: s, len, p, n
integer :: k0, k1, k
v = 0
if (n <= 0) return
k0 = p/8
if (p < 0 .and. 8*k0 /= p) k0 = k0 - 1          ! floor division
k1 = (p + n - 1)/8
if (p + n - 1 < 0 .and. 8*k1 /= p + n - 1) k1 = k1 - 1
do k = max(k0, 0), min(k1, len - 1)
   v = ior(v, shiftl(int(iand(int(inp(s + k)), 255), int64), 8*(k - k0)))
end do
v = iand(shiftr(v, p - 8*k0), shiftl(1_int64, n) - 1)
end function peek_bits

integer function rd(inp, br, n)
! next n bits of a backward stream
integer(int8), intent(in) :: inp(0:)
type(bitrev), intent(inout) :: br
integer, intent(in) :: n
if (n <= 0) then
   rd = 0
   return
end if
br%pos = br%pos - n
rd = int(peek_bits(inp, br%s, br%len, br%pos, n))
end function rd

subroutine br_init(inp, br, s, len, ok)
! backward stream: the highest set bit of the last byte marks the end of the data
integer(int8), intent(in) :: inp(0:)
type(bitrev), intent(out) :: br
integer, intent(in) :: s, len
logical, intent(inout) :: ok
integer :: last
br%s = s
br%len = len
br%pos = 0
if (len <= 0) then
   ok = .false.
   return
end if
last = iand(int(inp(s + len - 1)), 255)
if (last == 0) then
   ok = .false.
   return
end if
br%pos = 8*(len - 1) + highbit(last)
end subroutine br_init

! ================================================================ FSE

subroutine fse_read_header(inp, p, pend, maxsym, maxal, norm, nsym, al, ok)
! FSE table description at byte p (advanced past it): accuracy log and normalized counts
integer(int8), intent(in) :: inp(0:)
integer, intent(inout) :: p
integer, intent(in) :: pend, maxsym, maxal
integer, intent(out) :: norm(0:), nsym, al
logical, intent(inout) :: ok
integer :: bitpos, remaining, threshold, nbbits, sym, mx, cnt, v, r, len
logical :: prev0
len = pend - p
norm = 0
nsym = 0
al = 0
if (len <= 0) then
   ok = .false.
   return
end if
al = int(peek_bits(inp, p, len, 0, 4)) + 5
bitpos = 4
if (al > maxal) then
   ok = .false.
   return
end if
remaining = 2**al + 1
threshold = 2**al
nbbits = al + 1
sym = 0
prev0 = .false.
do while (remaining > 1 .and. sym <= maxsym)
   if (prev0) then
      do
         r = int(peek_bits(inp, p, len, bitpos, 2))
         bitpos = bitpos + 2
         sym = sym + r
         if (r /= 3) exit
      end do
      if (sym > maxsym) exit
   end if
   mx = 2*threshold - 1 - remaining
   v = int(peek_bits(inp, p, len, bitpos, nbbits))
   if (iand(v, threshold - 1) < mx) then
      cnt = iand(v, threshold - 1)
      bitpos = bitpos + nbbits - 1
   else
      cnt = iand(v, 2*threshold - 1)
      if (cnt >= threshold) cnt = cnt - mx
      bitpos = bitpos + nbbits
   end if
   cnt = cnt - 1
   remaining = remaining - abs(cnt)
   norm(sym) = cnt
   sym = sym + 1
   prev0 = cnt == 0
   do while (remaining < threshold)
      nbbits = nbbits - 1
      threshold = threshold/2
   end do
end do
if (remaining /= 1 .or. bitpos > 8*len) ok = .false.
nsym = sym
p = p + (bitpos + 7)/8
end subroutine fse_read_header

subroutine fse_build(norm, nsym, al, t)
! decoding table from normalized counts (-1 = "less than one" probability)
integer, intent(in) :: norm(0:), nsym, al
type(fse_table), intent(inout) :: t
integer :: tsize, high, s, i, pos, step, mask, u, ns
integer :: nxt(0:max(nsym - 1, 0))
tsize = 2**al
if (allocated(t%sym)) deallocate (t%sym, t%nb, t%base)
allocate (t%sym(0:tsize - 1), t%nb(0:tsize - 1), t%base(0:tsize - 1))
t%al = al
t%sym = 0
high = tsize - 1
do s = 0, nsym - 1
   if (norm(s) == -1) then
      t%sym(high) = s
      high = high - 1
      nxt(s) = 1
   else
      nxt(s) = norm(s)
   end if
end do
pos = 0
step = shiftr(tsize, 1) + shiftr(tsize, 3) + 3
mask = tsize - 1
do s = 0, nsym - 1
   do i = 1, norm(s)
      t%sym(pos) = s
      do
         pos = iand(pos + step, mask)
         if (pos <= high) exit
      end do
   end do
end do
do u = 0, tsize - 1
   s = t%sym(u)
   ns = nxt(s)
   nxt(s) = nxt(s) + 1
   t%nb(u) = al - highbit(ns)
   t%base(u) = shiftl(ns, t%nb(u)) - tsize
end do
end subroutine fse_build

subroutine fse_rle(sym, t)
integer, intent(in) :: sym
type(fse_table), intent(inout) :: t
if (allocated(t%sym)) deallocate (t%sym, t%nb, t%base)
allocate (t%sym(0:0), t%nb(0:0), t%base(0:0))
t%al = 0
t%sym = sym
t%nb = 0
t%base = 0
end subroutine fse_rle

! ================================================================ Huffman

subroutine huf_read(inp, p, pend, ht, ok)
! Huffman tree description at byte p (advanced past it)
integer(int8), intent(in) :: inp(0:)
integer, intent(inout) :: p
integer, intent(in) :: pend
type(huf_table), intent(inout) :: ht
logical, intent(inout) :: ok
integer :: hb, w(0:255), nw, norm(0:255), nsym, al, q, st1, st2, i, total, maxbits, left, s
integer :: rank_count(0:12), rank_idx(0:12), bits(0:255), code, length
type(fse_table) :: t
type(bitrev) :: br
if (p >= pend) then
   ok = .false.
   return
end if
hb = get_u8(inp, p)
p = p + 1
w = 0
nw = 0
if (hb < 128) then
   if (p + hb > pend) then
      ok = .false.
      return
   end if
   q = p
   call fse_read_header(inp, q, p + hb, 255, 6, norm, nsym, al, ok)
   if (.not. ok) return
   call fse_build(norm, nsym, al, t)
   call br_init(inp, br, q, p + hb - q, ok)
   if (.not. ok) return
   st1 = rd(inp, br, al)
   st2 = rd(inp, br, al)
   do
      if (nw > 253) then
         ok = .false.
         return
      end if
      w(nw) = t%sym(st1)
      nw = nw + 1
      st1 = t%base(st1) + rd(inp, br, t%nb(st1))
      if (br%pos < 0) then
         w(nw) = t%sym(st2)
         nw = nw + 1
         exit
      end if
      w(nw) = t%sym(st2)
      nw = nw + 1
      st2 = t%base(st2) + rd(inp, br, t%nb(st2))
      if (br%pos < 0) then
         w(nw) = t%sym(st1)
         nw = nw + 1
         exit
      end if
   end do
   p = p + hb
else
   nw = hb - 127
   if (p + (nw + 1)/2 > pend) then
      ok = .false.
      return
   end if
   do i = 0, nw - 1
      if (mod(i, 2) == 0) then
         w(i) = shiftr(get_u8(inp, p + i/2), 4)
      else
         w(i) = iand(get_u8(inp, p + i/2), 15)
      end if
   end do
   p = p + (nw + 1)/2
end if
! the last weight is implied: the weights sum (as 2**(w-1)) to a power of two
total = 0
do i = 0, nw - 1
   if (w(i) > 12) then
      ok = .false.
      return
   end if
   if (w(i) > 0) total = total + 2**(w(i) - 1)
end do
if (total == 0) then
   ok = .false.
   return
end if
maxbits = highbit(total) + 1
left = 2**maxbits - total
if (maxbits > 11 .or. iand(left, left - 1) /= 0) then
   ok = .false.
   return
end if
w(nw) = highbit(left) + 1
nsym = nw + 1
! canonical decoding table (as the RFC 8878 educational decoder)
bits = 0
rank_count = 0
do s = 0, nsym - 1
   if (w(s) > 0) bits(s) = maxbits + 1 - w(s)
   rank_count(bits(s)) = rank_count(bits(s)) + 1
end do
ht%maxbits = maxbits
if (allocated(ht%sym)) deallocate (ht%sym, ht%nb)
allocate (ht%sym(0:2**maxbits - 1), ht%nb(0:2**maxbits - 1))
ht%sym = 0
ht%nb = 0
rank_idx(maxbits) = 0
do i = maxbits, 1, -1
   rank_idx(i - 1) = rank_idx(i) + rank_count(i)*2**(maxbits - i)
   ht%nb(rank_idx(i):rank_idx(i - 1) - 1) = i
end do
if (rank_idx(0) /= 2**maxbits) then
   ok = .false.
   return
end if
do s = 0, nsym - 1
   if (bits(s) == 0) cycle
   code = rank_idx(bits(s))
   length = 2**(maxbits - bits(s))
   ht%sym(code:code + length - 1) = s
   rank_idx(bits(s)) = code + length
end do
end subroutine huf_read

subroutine huf_stream(inp, s, len, ht, lit, l0, n, ok)
! decode n literals of one Huffman stream inp(s : s + len - 1) into lit(l0 + 1 : l0 + n)
integer(int8), intent(in) :: inp(0:)
integer, intent(in) :: s, len, l0, n
type(huf_table), intent(in) :: ht
integer(int8), intent(inout) :: lit(:)
logical, intent(inout) :: ok
type(bitrev) :: br
integer :: state, i, nb, mask, mb
call br_init(inp, br, s, len, ok)
if (.not. ok) return
mb = ht%maxbits
mask = 2**mb - 1
state = rd(inp, br, mb)
do i = 1, n
   lit(l0 + i) = int(ht%sym(state) - merge(256, 0, ht%sym(state) > 127), int8)
   nb = ht%nb(state)
   state = iand(shiftl(state, nb) + rd(inp, br, nb), mask)
end do
if (br%pos /= -mb) ok = .false.
end subroutine huf_stream

! ================================================================ blocks

subroutine decode_literals(inp, p, pend, ht, lit, nlit, ok)
! literals section at byte p (advanced past it) into lit(1:nlit)
integer(int8), intent(in) :: inp(0:)
integer, intent(inout) :: p
integer, intent(in) :: pend
type(huf_table), intent(inout) :: ht
integer(int8), allocatable, intent(inout) :: lit(:)
integer, intent(out) :: nlit
logical, intent(inout) :: ok
integer :: b0, ltype, sf, hs, ns, nbits, csize, q, total, s1, s2, s3, s4, per
integer(int64) :: h
integer :: k
b0 = get_u8(inp, p)
ltype = iand(b0, 3)
sf = iand(shiftr(b0, 2), 3)
nlit = 0
if (ltype <= 1) then
   select case (sf)
   case (0, 2)
      nlit = shiftr(b0, 3)
      hs = 1
   case (1)
      nlit = shiftr(b0, 4) + shiftl(get_u8(inp, p + 1), 4)
      hs = 2
   case default
      nlit = shiftr(b0, 4) + shiftl(get_u8(inp, p + 1), 4) + shiftl(get_u8(inp, p + 2), 12)
      hs = 3
   end select
   p = p + hs
   if (nlit > block_max .or. p + merge(nlit, 1, ltype == 0) > pend) then
      ok = .false.
      return
   end if
   if (size(lit) < nlit) then
      deallocate (lit)
      allocate (lit(nlit))
   end if
   if (ltype == 0) then
      lit(1:nlit) = inp(p:p + nlit - 1)
      p = p + nlit
   else
      lit(1:nlit) = inp(p)
      p = p + 1
   end if
   return
end if
select case (sf)
case (0)
   ns = 1
   hs = 3
   nbits = 10
case (1)
   ns = 4
   hs = 3
   nbits = 10
case (2)
   ns = 4
   hs = 4
   nbits = 14
case default
   ns = 4
   hs = 5
   nbits = 18
end select
if (p + hs > pend) then
   ok = .false.
   return
end if
h = 0
do k = 0, hs - 1
   h = ior(h, shiftl(int(get_u8(inp, p + k), int64), 8*k))
end do
nlit = int(iand(shiftr(h, 4), shiftl(1_int64, nbits) - 1))
csize = int(iand(shiftr(h, 4 + nbits), shiftl(1_int64, nbits) - 1))
p = p + hs
if (nlit > block_max .or. p + csize > pend) then
   ok = .false.
   return
end if
if (size(lit) < nlit) then
   deallocate (lit)
   allocate (lit(nlit))
end if
q = p
if (ltype == 2) then
   call huf_read(inp, q, p + csize, ht, ok)
   if (.not. ok) return
else if (ht%maxbits == 0) then
   ok = .false.                      ! treeless literals without a previous table
   return
end if
total = csize - (q - p)
if (ns == 1) then
   call huf_stream(inp, q, total, ht, lit, 0, nlit, ok)
else
   if (total < 6) then
      ok = .false.
      return
   end if
   s1 = get_u16(inp, q)
   s2 = get_u16(inp, q + 2)
   s3 = get_u16(inp, q + 4)
   s4 = total - 6 - s1 - s2 - s3
   if (s4 < 1) then
      ok = .false.
      return
   end if
   per = (nlit + 3)/4
   q = q + 6
   call huf_stream(inp, q, s1, ht, lit, 0, per, ok)
   if (ok) call huf_stream(inp, q + s1, s2, ht, lit, per, per, ok)
   if (ok) call huf_stream(inp, q + s1 + s2, s3, ht, lit, 2*per, per, ok)
   if (ok) call huf_stream(inp, q + s1 + s2 + s3, s4, ht, lit, 3*per, nlit - 3*per, ok)
end if
p = p + csize
end subroutine decode_literals

subroutine setup_table(inp, p, pend, mode, def, defal, maxsym, maxal, t, ok)
integer(int8), intent(in) :: inp(0:)
integer, intent(inout) :: p
integer, intent(in) :: pend, mode, def(0:), defal, maxsym, maxal
type(fse_table), intent(inout) :: t
logical, intent(inout) :: ok
integer :: norm(0:255), nsym, al
select case (mode)
case (0)
   call fse_build(def, size(def), defal, t)
case (1)
   if (p >= pend) then
      ok = .false.
      return
   end if
   call fse_rle(get_u8(inp, p), t)
   p = p + 1
   if (t%sym(0) > maxsym) ok = .false.
case (2)
   call fse_read_header(inp, p, pend, maxsym, maxal, norm, nsym, al, ok)
   if (ok) call fse_build(norm, nsym, al, t)
case default
   if (t%al < 0) ok = .false.        ! repeat mode without a previous table
end select
end subroutine setup_table

subroutine decode_block(inp, p, pend, out, fstart, ht, tll, tof, tml, rep, lit, ok)
! compressed block inp(p : pend - 1)
integer(int8), intent(in) :: inp(0:)
integer, intent(in) :: p, pend, fstart
type(byte_buffer), intent(inout) :: out
type(huf_table), intent(inout) :: ht
type(fse_table), intent(inout) :: tll, tof, tml
integer, intent(inout) :: rep(3)
integer(int8), allocatable, intent(inout) :: lit(:)
logical, intent(inout) :: ok
integer :: q, nlit, nseq, b0, modes, sll, sof, sml, i, llc, ofc, mlc, llv, mlv, lp, offset, idx, k, src
integer(int64) :: ofv
type(bitrev) :: br
q = p
call decode_literals(inp, q, pend, ht, lit, nlit, ok)
if (.not. ok) return
nseq = 0
if (q < pend) then
   b0 = get_u8(inp, q)
   if (b0 < 128) then
      nseq = b0
      q = q + 1
   else if (b0 < 255) then
      nseq = shiftl(b0 - 128, 8) + get_u8(inp, q + 1)
      q = q + 2
   else
      nseq = get_u8(inp, q + 1) + shiftl(get_u8(inp, q + 2), 8) + 32512
      q = q + 3
   end if
end if
lp = 0
if (nseq > 0) then
   if (q >= pend) then
      ok = .false.
      return
   end if
   modes = get_u8(inp, q)
   q = q + 1
   if (iand(modes, 3) /= 0) then
      ok = .false.
      return
   end if
   call setup_table(inp, q, pend, shiftr(modes, 6), ll_def, 6, 35, 9, tll, ok)
   if (ok) call setup_table(inp, q, pend, iand(shiftr(modes, 4), 3), of_def, 5, 31, 8, tof, ok)
   if (ok) call setup_table(inp, q, pend, iand(shiftr(modes, 2), 3), ml_def, 6, 52, 9, tml, ok)
   if (.not. ok) return
   call br_init(inp, br, q, pend - q, ok)
   if (.not. ok) return
   sll = rd(inp, br, tll%al)
   sof = rd(inp, br, tof%al)
   sml = rd(inp, br, tml%al)
   call bb_reserve(out, nlit + 1024)
   do i = 1, nseq
      llc = tll%sym(sll)
      ofc = tof%sym(sof)
      mlc = tml%sym(sml)
      if (ofc > 31 .or. llc > 35 .or. mlc > 52) then
         ok = .false.
         return
      end if
      ofv = shiftl(1_int64, ofc) + rd(inp, br, ofc)
      mlv = ml_base(mlc) + rd(inp, br, ml_bits(mlc))
      llv = ll_base(llc) + rd(inp, br, ll_bits(llc))
      ! repeat offsets
      if (ofv > 3) then
         if (ofv - 3 > huge(offset)) then
            ok = .false.
            return
         end if
         offset = int(ofv - 3)
         rep(3) = rep(2)
         rep(2) = rep(1)
         rep(1) = offset
      else
         idx = int(ofv) - 1
         if (llv == 0) idx = idx + 1
         if (idx == 0) then
            offset = rep(1)
         else
            if (idx == 3) then
               offset = rep(1) - 1
            else
               offset = rep(idx + 1)
            end if
            if (idx > 1) rep(3) = rep(2)
            rep(2) = rep(1)
            rep(1) = offset
         end if
      end if
      if (i < nseq) then
         sll = tll%base(sll) + rd(inp, br, tll%nb(sll))
         sml = tml%base(sml) + rd(inp, br, tml%nb(sml))
         sof = tof%base(sof) + rd(inp, br, tof%nb(sof))
      end if
      ! execute the sequence
      if (lp + llv > nlit .or. offset <= 0 .or. offset > out%n + llv - fstart) then
         ok = .false.
         return
      end if
      call bb_reserve(out, llv + mlv)
      out%b(out%n + 1:out%n + llv) = lit(lp + 1:lp + llv)
      out%n = out%n + llv
      lp = lp + llv
      src = out%n - offset
      if (offset >= mlv) then
         out%b(out%n + 1:out%n + mlv) = out%b(src + 1:src + mlv)
      else
         do k = 1, mlv
            out%b(out%n + k) = out%b(src + k)
         end do
      end if
      out%n = out%n + mlv
   end do
   if (br%pos /= 0) then
      ok = .false.
      return
   end if
end if
if (nlit > lp) then
   call bb_reserve(out, nlit - lp)
   out%b(out%n + 1:out%n + nlit - lp) = lit(lp + 1:nlit)
   out%n = out%n + nlit - lp
end if
end subroutine decode_block

! ================================================================ frames

subroutine zstd_decompress(inp, out, ok)
! decompress all frames of inp, appending to out
integer(int8), intent(in) :: inp(0:)
type(byte_buffer), intent(inout) :: out
logical, intent(out) :: ok
integer :: p, fhd, fcsf, didf, bh, bt, bs, fstart, rep(3), k, n
integer(int64) :: magic, fcs, did
logical :: single, chk, has_fcs, last
type(huf_table) :: ht
type(fse_table) :: tll, tof, tml
integer(int8), allocatable :: lit(:)
ok = .true.
n = size(inp)
p = 0
allocate (lit(block_max))
if (.not. allocated(out%b)) call bb_reserve(out, 1024)
do while (p + 4 <= n)
   magic = get_u32(inp, p)
   if (iand(magic, int(z'FFFFFFF0', int64)) == int(z'184D2A50', int64)) then   ! skippable frame
      if (p + 8 > n) exit
      p = p + 8 + int(get_u32(inp, p + 4))
      cycle
   end if
   if (magic /= int(z'FD2FB528', int64) .or. p + 5 > n) then
      ok = .false.
      return
   end if
   fhd = get_u8(inp, p + 4)
   p = p + 5
   fcsf = shiftr(fhd, 6)
   single = btest(fhd, 5)
   chk = btest(fhd, 2)
   didf = iand(fhd, 3)
   if (btest(fhd, 3)) then
      ok = .false.
      return
   end if
   if (.not. single) p = p + 1                  ! window descriptor (the whole output is kept)
   did = 0
   k = did_bytes(didf)
   if (p + k > n) then
      ok = .false.
      return
   end if
   do bh = 0, k - 1
      did = ior(did, shiftl(int(get_u8(inp, p + bh), int64), 8*bh))
   end do
   p = p + k
   if (did /= 0) then
      ok = .false.                               ! dictionaries are not supported
      return
   end if
   k = fcs_bytes(fcsf)
   if (fcsf == 0 .and. single) k = 1
   has_fcs = k > 0
   fcs = 0
   if (p + k > n) then
      ok = .false.
      return
   end if
   do bh = 0, k - 1
      fcs = ior(fcs, shiftl(int(get_u8(inp, p + bh), int64), 8*bh))
   end do
   if (k == 2) fcs = fcs + 256
   p = p + k
   fstart = out%n
   if (has_fcs) then
      if (fcs < 0 .or. fcs > huge(1) - out%n) then
         ok = .false.
         return
      end if
      call bb_reserve(out, int(fcs))
   end if
   rep = [1, 4, 8]
   ht%maxbits = 0
   tll%al = -1
   tof%al = -1
   tml%al = -1
   do
      if (p + 3 > n) then
         ok = .false.
         return
      end if
      bh = get_u8(inp, p) + shiftl(get_u8(inp, p + 1), 8) + shiftl(get_u8(inp, p + 2), 16)
      p = p + 3
      last = btest(bh, 0)
      bt = iand(shiftr(bh, 1), 3)
      bs = shiftr(bh, 3)
      select case (bt)
      case (0)
         if (p + bs > n) then
            ok = .false.
            return
         end if
         call bb_reserve(out, bs)
         out%b(out%n + 1:out%n + bs) = inp(p:p + bs - 1)
         out%n = out%n + bs
         p = p + bs
      case (1)
         if (p + 1 > n .or. bs > block_max) then
            ok = .false.
            return
         end if
         call bb_reserve(out, bs)
         out%b(out%n + 1:out%n + bs) = inp(p)
         out%n = out%n + bs
         p = p + 1
      case (2)
         if (p + bs > n .or. bs > block_max) then
            ok = .false.
            return
         end if
         call decode_block(inp, p, p + bs, out, fstart, ht, tll, tof, tml, rep, lit, ok)
         if (.not. ok) return
         p = p + bs
      case default
         ok = .false.
         return
      end select
      if (last) exit
   end do
   if (has_fcs) then
      if (out%n - fstart /= fcs) then
         ok = .false.
         return
      end if
   end if
   if (chk) then
      if (p + 4 > n) then
         ok = .false.
         return
      end if
      if (iand(xxh64(out%b(fstart + 1:out%n)), int(z'FFFFFFFF', int64)) /= get_u32(inp, p)) then
         ok = .false.
         return
      end if
      p = p + 4
   end if
end do
end subroutine zstd_decompress

subroutine zstd_compress(inp, out, checksum)
! append to out one zstd frame holding inp, made of raw blocks and RLE blocks (runs of at least
! 32 equal bytes), with the content size and, when checksum (default false), the XXH64 checksum
integer(int8), intent(in) :: inp(:)
type(byte_buffer), intent(inout) :: out
logical, intent(in), optional :: checksum
integer, parameter :: min_run = 32
integer :: n, i, j, raw0, r
logical :: chk
chk = .false.
if (present(checksum)) chk = checksum
n = size(inp)
call bb_reserve(out, n + 32 + 3*(n/block_max))
call bb_put_i32(out, int(z'FD2FB528', int64))
call bb_put_u8(out, merge(228, 224, chk))   ! 8-byte content size, single segment
call bb_put_i64(out, int(n, int64))
if (n == 0) then
   call put_block(0, 0, 0)
else
   raw0 = 1                                 ! start of the pending raw bytes
   i = 1
   do while (i <= n)
      j = i
      do while (j < n)
         if (inp(j + 1) /= inp(i)) exit
         j = j + 1
      end do
      r = j - i + 1
      if (r >= min_run) then
         call flush_raw(i - 1)
         do while (r > 0)
            call put_block(1, i, min(r, block_max))
            i = i + min(r, block_max)
            r = r - min(r, block_max)
         end do
         raw0 = i
      else
         i = j + 1
      end if
   end do
   call flush_raw(n)
end if
if (chk) call bb_put_i32(out, iand(xxh64(inp), int(z'FFFFFFFF', int64)))
contains
subroutine flush_raw(upto)
   integer, intent(in) :: upto
   integer :: m
   do while (raw0 <= upto)
      m = min(upto - raw0 + 1, block_max)
      call put_block(0, raw0, m)
      raw0 = raw0 + m
   end do
end subroutine flush_raw
subroutine put_block(btype, start, size_)
   ! the block is the last one when it ends the input
   integer, intent(in) :: btype, start, size_
   integer :: hdr
   logical :: is_last
   is_last = start + size_ - 1 >= n .or. n == 0
   if (btype == 1 .and. size_ < 1) return
   hdr = merge(1, 0, is_last) + 2*btype + 8*size_
   call bb_put_u8(out, iand(hdr, 255))
   call bb_put_u8(out, iand(shiftr(hdr, 8), 255))
   call bb_put_u8(out, iand(shiftr(hdr, 16), 255))
   if (btype == 0) then
      if (size_ > 0) call bb_put_bytes(out, inp(start:start + size_ - 1))
   else
      call bb_put_u8(out, iand(int(inp(start)), 255))
   end if
end subroutine put_block
end subroutine zstd_compress

! ================================================================ XXH64
! 64-bit arithmetic modulo 2**64 built from products of at most 48 bits, so that no signed
! overflow happens

pure integer(int64) function add64(a, b)
integer(int64), intent(in) :: a, b
integer(int64), parameter :: m32 = 4294967295_int64
integer(int64) :: lo, hi
lo = iand(a, m32) + iand(b, m32)
hi = shiftr(a, 32) + shiftr(b, 32) + shiftr(lo, 32)
add64 = ior(shiftl(iand(hi, m32), 32), iand(lo, m32))
end function add64

pure integer(int64) function mul32(x, y)
! full 64-bit product of two unsigned 32-bit values
integer(int64), intent(in) :: x, y
mul32 = add64(iand(x, 65535_int64)*y, shiftl(shiftr(x, 16)*y, 16))
end function mul32

pure integer(int64) function mul64(a, b)
integer(int64), intent(in) :: a, b
integer(int64), parameter :: m32 = 4294967295_int64
integer(int64) :: al, ah, bl, bh
al = iand(a, m32)
ah = shiftr(a, 32)
bl = iand(b, m32)
bh = shiftr(b, 32)
mul64 = add64(mul32(al, bl), shiftl(add64(mul32(ah, bl), mul32(al, bh)), 32))
end function mul64

pure integer(int64) function xround(acc, lane)
integer(int64), intent(in) :: acc, lane
integer(int64), parameter :: p1 = int(z'9E3779B185EBCA87', int64), p2 = int(z'C2B2AE3D27D4EB4F', int64)
xround = mul64(ishftc(add64(acc, mul64(lane, p2)), 31), p1)
end function xround

pure integer(int64) function le64(b, p)
integer(int8), intent(in) :: b(:)
integer, intent(in) :: p      ! 1-based start
integer :: k
le64 = 0
do k = 0, 7
   le64 = ior(le64, shiftl(int(iand(int(b(p + k)), 255), int64), 8*k))
end do
end function le64

function xxh64(b, seed) result(h)
! XXH64 hash of the bytes b (seed default 0), as used for the zstd content checksum
integer(int8), intent(in) :: b(:)
integer(int64), intent(in), optional :: seed
integer(int64) :: h
integer(int64), parameter :: p1 = int(z'9E3779B185EBCA87', int64), p2 = int(z'C2B2AE3D27D4EB4F', int64), &
   p3 = int(z'165667B19E3779F9', int64), p4 = int(z'85EBCA77C2B2AE63', int64), &
   p5 = int(z'27D4EB2F165667C5', int64)
integer(int64) :: s, v1, v2, v3, v4, k1
integer :: n, p, k
s = 0
if (present(seed)) s = seed
n = size(b)
p = 1
if (n >= 32) then
   v1 = add64(add64(s, p1), p2)
   v2 = add64(s, p2)
   v3 = s
   v4 = add64(s, -p1)
   do while (p + 31 <= n)
      v1 = xround(v1, le64(b, p))
      v2 = xround(v2, le64(b, p + 8))
      v3 = xround(v3, le64(b, p + 16))
      v4 = xround(v4, le64(b, p + 24))
      p = p + 32
   end do
   h = add64(add64(ishftc(v1, 1), ishftc(v2, 7)), add64(ishftc(v3, 12), ishftc(v4, 18)))
   h = add64(mul64(ieor(h, xround(0_int64, v1)), p1), p4)
   h = add64(mul64(ieor(h, xround(0_int64, v2)), p1), p4)
   h = add64(mul64(ieor(h, xround(0_int64, v3)), p1), p4)
   h = add64(mul64(ieor(h, xround(0_int64, v4)), p1), p4)
else
   h = add64(s, p5)
end if
h = add64(h, int(n, int64))
do while (p + 7 <= n)
   k1 = xround(0_int64, le64(b, p))
   h = add64(mul64(ishftc(ieor(h, k1), 27), p1), p4)
   p = p + 8
end do
if (p + 3 <= n) then
   k1 = 0
   do k = 0, 3
      k1 = ior(k1, shiftl(int(iand(int(b(p + k)), 255), int64), 8*k))
   end do
   h = add64(mul64(ishftc(ieor(h, mul64(k1, p1)), 23), p2), p3)
   p = p + 4
end if
do while (p <= n)
   h = mul64(ishftc(ieor(h, mul64(int(iand(int(b(p)), 255), int64), p5)), 11), p1)
   p = p + 1
end do
h = ieor(h, shiftr(h, 33))
h = mul64(h, p2)
h = ieor(h, shiftr(h, 29))
h = mul64(h, p3)
h = ieor(h, shiftr(h, 32))
end function xxh64

end module qis_zstd
