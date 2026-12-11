! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Feather v2 (= Arrow IPC file format) storage for the feather functions of qis/file_utils.py
! (save_df_to_feather, load_df_from_feather, ...), without external libraries.
! qis stores the index as a column (df.reset_index(names=index_col), INDEX_COLUMN = 'timestamp')
! and sets it back on loading.
! Writing: one record batch with a timestamp[us] index column followed by float64 columns (NaN
! written as null with a validity bitmap, as pyarrow does for pandas NaN), uncompressed or with
! ZSTD buffer compression (frames of raw / RLE blocks, see qis_zstd).
! Reading: uncompressed, LZ4_FRAME-compressed (pandas default compression='lz4') or
! ZSTD-compressed record batches, any number of batches; column types float64/float32, signed or
! unsigned integers, bool, timestamp (s/ms/us/ns, timezone ignored), date32/date64, and utf8 date
! text for the index column. Feather v1, dictionary-encoded and nested columns are not supported
! (unsupported value columns are skipped).
module qis_feather
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_bytes, only: int8, int32, int64, byte_buffer, bb_put_u8, bb_put_i16, bb_put_i32, &
   bb_put_i64, bb_put_f64, bb_put_bytes, bb_put_str, bb_align, bb_patch_i32, get_u8, get_u16, &
   get_i32, get_u32, get_i64, get_f64, get_f32, read_file_bytes, write_file_bytes, bytes_to_str
use qis_codecs, only: lz4_frame_decompress
use qis_zstd, only: zstd_decompress, zstd_compress
use qis_dates, only: parse_date
use qis_timeseries, only: tseries
implicit none
private
public :: feather_write, feather_read

integer, parameter :: TT_INT = 2, TT_FLOAT = 3, TT_UTF8 = 5, TT_BOOL = 6, TT_DATE = 8, &
   TT_TIMESTAMP = 10, TT_LARGE_UTF8 = 20
integer(int64), parameter :: us_per_day = 86400000000_int64

contains

! ================================================================ flatbuffer builder
! The buffer is written front to back: a table is preceded by its vtable and followed by its
! children, so every uoffset points forward (positive) as flatbuffers requires.

subroutine poke(fb, pos, v, nbytes)
type(byte_buffer), intent(inout) :: fb
integer, intent(in) :: pos, nbytes
integer(int64), intent(in) :: v
integer(int8) :: tmp(8)
tmp = transfer(v, tmp)
fb%b(pos + 1:pos + nbytes) = tmp(1:nbytes)
end subroutine poke

subroutine fb_table(fb, sizes, vals, tpos, fpos)
! sizes(i): 0 = absent, 1/2/4/8 = scalar of that size, -4 = uoffset patched later (fb_patch);
! fpos(i) returns the absolute position of field i
type(byte_buffer), intent(inout) :: fb
integer, intent(in) :: sizes(:)
integer(int64), intent(in) :: vals(:)
integer, intent(out) :: tpos
integer, intent(out) :: fpos(:)
integer :: foff(size(sizes)), off, i, sz, vt, k, tsize
foff = 0
off = 4
do k = 3, 0, -1
   sz = 2**k
   do i = 1, size(sizes)
      if (abs(sizes(i)) /= sz) cycle
      off = (off + sz - 1)/sz*sz
      foff(i) = off
      off = off + sz
   end do
end do
tsize = off
call bb_align(fb, 2)
vt = fb%n
call bb_put_i16(fb, 4 + 2*size(sizes))
call bb_put_i16(fb, tsize)
do i = 1, size(sizes)
   call bb_put_i16(fb, foff(i))
end do
call bb_align(fb, 8)
tpos = fb%n
call bb_put_i32(fb, int(tpos - vt, int64))
do while (fb%n < tpos + tsize)
   call bb_put_u8(fb, 0)
end do
fpos = -1
do i = 1, size(sizes)
   if (sizes(i) == 0) cycle
   fpos(i) = tpos + foff(i)
   if (sizes(i) > 0) call poke(fb, fpos(i), vals(i), sizes(i))
end do
end subroutine fb_table

subroutine fb_patch(fb, at, target)
type(byte_buffer), intent(inout) :: fb
integer, intent(in) :: at, target
call bb_patch_i32(fb, at, int(target - at, int64))
end subroutine fb_patch

integer function fb_string(fb, s) result(pos)
type(byte_buffer), intent(inout) :: fb
character(len=*), intent(in) :: s
call bb_align(fb, 4)
pos = fb%n
call bb_put_i32(fb, int(len(s), int64))
call bb_put_str(fb, s)
call bb_put_u8(fb, 0)
end function fb_string

integer function fb_offset_vector(fb, n, epos) result(pos)
! vector of n uoffsets; epos(i) = position of element i, to patch
type(byte_buffer), intent(inout) :: fb
integer, intent(in) :: n
integer, intent(out) :: epos(:)
integer :: i
call bb_align(fb, 4)
pos = fb%n
call bb_put_i32(fb, int(n, int64))
do i = 1, n
   epos(i) = fb%n
   call bb_put_i32(fb, 0_int64)
end do
end function fb_offset_vector

integer function fb_struct_vector(fb, n, data) result(pos)
! vector of n structs with 8-byte alignment, given as raw bytes
type(byte_buffer), intent(inout) :: fb
integer, intent(in) :: n
integer(int8), intent(in) :: data(:)
do while (mod(fb%n + 4, 8) /= 0)
   call bb_put_u8(fb, 0)
end do
pos = fb%n
call bb_put_i32(fb, int(n, int64))
if (size(data) > 0) call bb_put_bytes(fb, data)
end function fb_struct_vector

subroutine write_schema(fb, names, is_ts, spos)
! Schema { endianness = Little, fields = [Field { name, nullable, type, children = [] }] }
type(byte_buffer), intent(inout) :: fb
character(len=*), intent(in) :: names(:)
logical, intent(in) :: is_ts(:)
integer, intent(out) :: spos
integer :: fp(2), ep(size(names)), ff(6), tp(1), vpos, tpos, i, p, ttpos
call fb_table(fb, [2, -4], [0_int64, 0_int64], spos, fp)
vpos = fb_offset_vector(fb, size(names), ep)
call fb_patch(fb, fp(2), vpos)
do i = 1, size(names)
   call fb_table(fb, [-4, 1, 1, -4, 0, -4], [0_int64, 1_int64, &
      merge(int(TT_TIMESTAMP, int64), int(TT_FLOAT, int64), is_ts(i)), 0_int64, 0_int64, 0_int64], &
      tpos, ff)
   call fb_patch(fb, ep(i), tpos)
   p = fb_string(fb, trim(names(i)))
   call fb_patch(fb, ff(1), p)
   ! Timestamp { unit = MICROSECOND (2) } or FloatingPoint { precision = DOUBLE (2) }
   call fb_table(fb, [2], [2_int64], ttpos, tp)
   call fb_patch(fb, ff(4), ttpos)
   p = fb_offset_vector(fb, 0, ep(1:0))
   call fb_patch(fb, ff(6), p)
end do
end subroutine write_schema

subroutine message_begin(fb, header_type, body_len, hfield)
! Message { version = V5, header_type, header (patched by the caller), bodyLength }
type(byte_buffer), intent(inout) :: fb
integer, intent(in) :: header_type
integer(int64), intent(in) :: body_len
integer, intent(out) :: hfield
integer :: mpos, fp(4)
fb%n = 0
call bb_put_i32(fb, 0_int64)
call fb_table(fb, [2, 1, -4, 8], [4_int64, int(header_type, int64), 0_int64, body_len], mpos, fp)
call fb_patch(fb, 0, mpos)
hfield = fp(3)
end subroutine message_begin

subroutine put_message(file, fb, mdlen)
! encapsulated message: 0xFFFFFFFF, metadata size, flatbuffer padded to 8 bytes
type(byte_buffer), intent(inout) :: file, fb
integer, intent(out) :: mdlen
call bb_align(fb, 8)
call bb_put_i32(file, -1_int64)
call bb_put_i32(file, int(fb%n, int64))
call bb_put_bytes(file, fb%b(1:fb%n))
mdlen = 8 + fb%n
end subroutine put_message

subroutine feather_write(path, ts, index_col, compression)
! write ts as an Arrow IPC file; the dates become column index_col (timestamp[us]) first,
! as df.reset_index(names=index_col).to_feather(path, compression='uncompressed');
! index_col = '' drops the dates (reset_index(drop=True)); compression = 'zstd' compresses each
! buffer (to_feather(compression='zstd'))
character(len=*), intent(in) :: path
type(tseries), intent(in) :: ts
character(len=*), intent(in) :: index_col
character(len=*), intent(in), optional :: compression
type(byte_buffer) :: file, fb, body, cbody
logical :: zstd
integer :: k, cpos, cf(2)
integer(int64) :: blen0
character(len=64), allocatable :: names(:)
logical, allocatable :: is_ts(:)
integer(int64), allocatable :: nodes(:), bufs(:)
integer :: nr, nc, ncol, j, i, c, hf, spos, rpos, fp(4), p, mdlen, nb
integer(int64) :: off_batch, body_len
integer :: md_batch, ff(4), fpos
integer(int8), allocatable :: bitmap(:)
logical :: with_index
zstd = .false.
if (present(compression)) then
   select case (trim(compression))
   case ('zstd', 'ZSTD')
      zstd = .true.
   case ('', 'uncompressed', 'none', 'None')
      continue
   case default
      call qis_error('feather_write: compression must be "uncompressed" or "zstd", not '//trim(compression))
   end select
end if
nr = size(ts%dates)
nc = size(ts%x, 2)
with_index = len_trim(index_col) > 0
ncol = nc + merge(1, 0, with_index)
allocate (names(ncol), is_ts(ncol), nodes(2*ncol), bufs(4*ncol))
is_ts = .false.
c = 0
if (with_index) then
   names(1) = index_col
   is_ts(1) = .true.
   c = 1
end if
names(c + 1:) = ts%names
! body: per column a validity buffer (empty when no nulls) and the 8-byte values, 8-aligned
c = 0
if (with_index) then
   c = 1
   nodes(1:2) = [int(nr, int64), 0_int64]
   bufs(1:4) = [0_int64, 0_int64, 0_int64, 8_int64*nr]
   do i = 1, nr
      call bb_put_i64(body, int(ts%dates(i), int64)*us_per_day)
   end do
   call bb_align(body, 8)
end if
do j = 1, nc
   c = c + 1
   nb = count(is_nan(ts%x(:, j)))
   nodes(2*c - 1:2*c) = [int(nr, int64), int(nb, int64)]
   if (nb > 0) then
      allocate (bitmap((nr + 7)/8))
      bitmap = 0
      do i = 1, nr
         if (.not. is_nan(ts%x(i, j))) bitmap((i - 1)/8 + 1) = ibset(bitmap((i - 1)/8 + 1), mod(i - 1, 8))
      end do
      bufs(4*c - 3:4*c - 2) = [int(body%n, int64), int(size(bitmap), int64)]
      call bb_put_bytes(body, bitmap)
      call bb_align(body, 8)
      deallocate (bitmap)
   else
      bufs(4*c - 3:4*c - 2) = [int(body%n, int64), 0_int64]
   end if
   bufs(4*c - 1:4*c) = [int(body%n, int64), 8_int64*nr]
   do i = 1, nr
      if (is_nan(ts%x(i, j))) then
         call bb_put_f64(body, 0.0_dp)
      else
         call bb_put_f64(body, ts%x(i, j))
      end if
   end do
   call bb_align(body, 8)
end do
if (zstd) then
   ! each non-empty buffer: int64 uncompressed length, then a zstd frame; 8-byte aligned
   do k = 1, 2*ncol
      blen0 = bufs(2*k)
      if (blen0 == 0) then
         bufs(2*k - 1) = cbody%n
         cycle
      end if
      i = cbody%n
      call bb_put_i64(cbody, blen0)
      call zstd_compress(body%b(bufs(2*k - 1) + 1:bufs(2*k - 1) + blen0), cbody)
      bufs(2*k - 1:2*k) = [int(i, int64), int(cbody%n - i, int64)]
      call bb_align(cbody, 8)
   end do
   body%n = 0
   if (cbody%n > 0) call bb_put_bytes(body, cbody%b(1:cbody%n))
end if
call bb_put_i64(body, 0_int64)   ! makes sure the buffer exists for an empty frame
body%n = body%n - 8
body_len = body%n
! file
call bb_put_str(file, 'ARROW1')
call bb_put_i16(file, 0)
call message_begin(fb, 1, 0_int64, hf)
call write_schema(fb, names, is_ts, spos)
call fb_patch(fb, hf, spos)
call put_message(file, fb, mdlen)
off_batch = file%n
call message_begin(fb, 3, body_len, hf)
if (zstd) then
   call fb_table(fb, [8, -4, -4, -4], [int(nr, int64), 0_int64, 0_int64, 0_int64], rpos, fp)
else
   call fb_table(fb, [8, -4, -4], [int(nr, int64), 0_int64, 0_int64], rpos, fp(1:3))
end if
call fb_patch(fb, hf, rpos)
p = fb_struct_vector(fb, ncol, transfer(nodes, [0_int8]))
call fb_patch(fb, fp(2), p)
p = fb_struct_vector(fb, 2*ncol, transfer(bufs, [0_int8]))
call fb_patch(fb, fp(3), p)
if (zstd) then
   ! BodyCompression { codec = ZSTD (1), method = BUFFER (0) }
   call fb_table(fb, [1, 1], [1_int64, 0_int64], cpos, cf)
   call fb_patch(fb, fp(4), cpos)
end if
call put_message(file, fb, md_batch)
if (body%n > 0) call bb_put_bytes(file, body%b(1:body%n))
! end-of-stream marker
call bb_put_i32(file, -1_int64)
call bb_put_i32(file, 0_int64)
! footer { version, schema, dictionaries = [], recordBatches = [Block] }
fb%n = 0
call bb_put_i32(fb, 0_int64)
call fb_table(fb, [2, -4, -4, -4], [4_int64, 0_int64, 0_int64, 0_int64], fpos, ff)
call fb_patch(fb, 0, fpos)
call write_schema(fb, names, is_ts, spos)
call fb_patch(fb, ff(2), spos)
p = fb_struct_vector(fb, 0, [integer(int8) ::])
call fb_patch(fb, ff(3), p)
p = fb_struct_vector(fb, 1, [transfer(off_batch, [0_int8]), transfer([int(md_batch, int32), 0_int32], [0_int8]), &
   transfer(body_len, [0_int8])])
call fb_patch(fb, ff(4), p)
call bb_put_bytes(file, fb%b(1:fb%n))
call bb_put_i32(file, int(fb%n, int64))
call bb_put_str(file, 'ARROW1')
call write_file_bytes(path, file%b(1:file%n))
end subroutine feather_write

! ================================================================ flatbuffer reader

integer function fbt_field(b, t, i) result(p)
! absolute position of field i (0-based) of the table at t, -1 when absent
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: t, i
integer :: vt, o
vt = t - get_i32(b, t)
p = -1
if (4 + 2*i >= get_u16(b, vt)) return
o = get_u16(b, vt + 4 + 2*i)
if (o /= 0) p = t + o
end function fbt_field

integer function fb_ref(b, p)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p
fb_ref = p + int(get_u32(b, p))
end function fb_ref

function fb_str(b, p) result(s)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p      ! position of the string (after dereferencing)
character(len=:), allocatable :: s
integer :: n
n = int(get_u32(b, p))
s = bytes_to_str(b(p + 4:p + 3 + n))
end function fb_str

integer function field_int(b, t, i, def, nbytes)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: t, i, def, nbytes
integer :: p
p = fbt_field(b, t, i)
field_int = def
if (p < 0) return
select case (nbytes)
case (1)
   field_int = get_u8(b, p)
   if (field_int > 127) field_int = field_int - 256
case (2)
   field_int = get_u16(b, p)
   if (field_int > 32767) field_int = field_int - 65536
case default
   field_int = get_i32(b, p)
end select
end function field_int

subroutine feather_read(path, ts, index_col)
! read an Arrow IPC (feather v2) file; column index_col (if present, else the first
! timestamp / date column, else none) gives the dates, numeric columns give the values
character(len=*), intent(in) :: path
type(tseries), intent(out) :: ts
character(len=*), intent(in) :: index_col
integer(int8), allocatable :: b(:), buf(:)
character(len=64), allocatable :: fname(:)
integer, allocatable :: tt(:), unit(:), bitw(:), nbuf(:), days(:, :)
logical, allocatable :: signed(:), dict(:), is_num(:), has_days(:)
real(dp), allocatable :: vals(:, :)
integer :: n, flen, froot, root, schema, fvec, nf, i, ft, tp, rbv, nblk, k, e, fbs, msg, hdr
integer :: nodes, bufs, comp, codec, body, bi, r0, nrow, total, idx, j, nv, p
integer(int64) :: off
logical :: ok, compressed
call read_file_bytes(path, b, ok)
if (.not. ok) call qis_error('feather: cannot read '//trim(path))
n = size(b)
if (n < 12) call qis_error('feather: file too short '//trim(path))
if (bytes_to_str(b(1:4)) == 'FEA1') call qis_error('feather: Feather v1 files are not supported')
if (bytes_to_str(b(1:6)) /= 'ARROW1' .or. bytes_to_str(b(n - 5:n)) /= 'ARROW1') &
   call qis_error('feather: not an Arrow IPC file '//trim(path))
flen = get_i32(b, n - 10)
froot = n - 10 - flen
root = fb_ref(b, froot)
schema = fb_ref(b, fbt_field(b, root, 1))
fvec = fb_ref(b, fbt_field(b, schema, 1))
nf = int(get_u32(b, fvec))
allocate (fname(nf), tt(nf), unit(nf), bitw(nf), nbuf(nf), signed(nf), dict(nf), is_num(nf), &
   has_days(nf))
do i = 1, nf
   ft = fb_ref(b, fvec + 4 + 4*(i - 1))
   p = fbt_field(b, ft, 0)
   fname(i) = ''
   if (p >= 0) fname(i) = fb_str(b, fb_ref(b, p))
   tt(i) = field_int(b, ft, 2, 0, 1)
   dict(i) = fbt_field(b, ft, 4) >= 0
   tp = -1
   p = fbt_field(b, ft, 3)
   if (p >= 0) tp = fb_ref(b, p)
   unit(i) = 0
   bitw(i) = 0
   signed(i) = .false.
   if (tp >= 0) then
      select case (tt(i))
      case (TT_INT)
         bitw(i) = field_int(b, tp, 0, 0, 4)
         signed(i) = field_int(b, tp, 1, 0, 1) /= 0
      case (TT_FLOAT)
         unit(i) = field_int(b, tp, 0, 0, 2)
      case (TT_DATE)
         unit(i) = field_int(b, tp, 0, 1, 2)
      case (TT_TIMESTAMP)
         unit(i) = field_int(b, tp, 0, 0, 2)
      end select
   end if
   select case (tt(i))
   case (1)
      nbuf(i) = 0
   case (TT_UTF8, TT_LARGE_UTF8, 4, 19)
      nbuf(i) = 3
   case (TT_INT, TT_FLOAT, TT_BOOL, TT_DATE, TT_TIMESTAMP, 7, 9, 11, 15, 18)
      nbuf(i) = 2
   case default
      call qis_error('feather: nested column types are not supported ('//trim(fname(i))//')')
   end select
   is_num(i) = .not. dict(i) .and. (tt(i) == TT_INT .or. (tt(i) == TT_FLOAT .and. unit(i) >= 1) &
      .or. tt(i) == TT_BOOL)
   has_days(i) = .not. dict(i) .and. (tt(i) == TT_DATE .or. tt(i) == TT_TIMESTAMP .or. &
      ((tt(i) == TT_UTF8 .or. tt(i) == TT_LARGE_UTF8) .and. trim(fname(i)) == trim(index_col)))
end do
rbv = fb_ref(b, fbt_field(b, root, 3))
nblk = int(get_u32(b, rbv))
! first pass: rows per batch
total = 0
do k = 1, nblk
   call batch_header(k)
   total = total + int(get_i64(b, fbt_field(b, hdr, 0)))
end do
allocate (vals(total, nf), days(total, nf))
vals = nan()
days = 0
r0 = 0
do k = 1, nblk
   call batch_header(k)
   nrow = int(get_i64(b, fbt_field(b, hdr, 0)))
   nodes = fb_ref(b, fbt_field(b, hdr, 1))
   bufs = fb_ref(b, fbt_field(b, hdr, 2))
   comp = fbt_field(b, hdr, 3)
   compressed = comp >= 0
   if (compressed) then
      codec = field_int(b, fb_ref(b, comp), 0, 0, 1)
      if (codec /= 0 .and. codec /= 1) call qis_error('feather: unknown buffer compression codec')
   end if
   bi = 0
   do i = 1, nf
      if (is_num(i) .or. has_days(i)) call decode_column(i)
      bi = bi + nbuf(i)
   end do
   r0 = r0 + nrow
end do
! assemble the panel
idx = 0
do i = 1, nf
   if (has_days(i) .and. trim(fname(i)) == trim(index_col) .and. len_trim(index_col) > 0) idx = i
end do
if (idx == 0) then
   do i = 1, nf
      if (has_days(i) .and. (tt(i) == TT_DATE .or. tt(i) == TT_TIMESTAMP)) then
         idx = i
         exit
      end if
   end do
end if
if (idx > 0) then
   ts%dates = days(:, idx)
else
   ts%dates = [(i - 1, i = 1, total)]
end if
nv = count(is_num) - merge(1, 0, idx > 0 .and. is_num(max(idx, 1)))
allocate (ts%x(total, nv), ts%names(nv))
j = 0
do i = 1, nf
   if (.not. is_num(i) .or. i == idx) cycle
   j = j + 1
   ts%x(:, j) = vals(:, i)
   ts%names(j) = fname(i)
end do
contains
subroutine batch_header(kb)
   integer, intent(in) :: kb
   e = rbv + 4 + 24*(kb - 1)
   off = get_i64(b, e)
   if (get_i32(b, int(off)) == -1) then
      fbs = int(off) + 8
   else
      fbs = int(off) + 4
   end if
   msg = fb_ref(b, fbs)
   if (field_int(b, msg, 1, 0, 1) /= 3) call qis_error('feather: block is not a record batch')
   hdr = fb_ref(b, fbt_field(b, msg, 2))
   body = int(off) + get_i32(b, e + 8)
end subroutine batch_header

subroutine get_buffer(ib)
   ! buffer ib (0-based) of the current batch into buf, decompressed when needed
   integer, intent(in) :: ib
   integer :: boff, blen
   integer(int64) :: ulen
   type(byte_buffer) :: out
   logical :: okc
   boff = int(get_i64(b, bufs + 4 + 16*ib))
   blen = int(get_i64(b, bufs + 4 + 16*ib + 8))
   if (blen == 0) then
      allocate (buf(0))
      return
   end if
   if (.not. compressed) then
      buf = b(body + boff + 1:body + boff + blen)
      return
   end if
   ulen = get_i64(b, body + boff)
   if (ulen == -1) then
      buf = b(body + boff + 9:body + boff + blen)
      return
   end if
   allocate (out%b(max(int(ulen), 16)))
   out%n = 0
   if (codec == 1) then
      call zstd_decompress(b(body + boff + 9:body + boff + blen), out, okc)
      if (.not. okc .or. out%n /= ulen) call qis_error('feather: corrupt ZSTD buffer')
   else
      call lz4_frame_decompress(b(body + boff + 9:body + boff + blen), out, okc)
      if (.not. okc .or. out%n /= ulen) call qis_error('feather: corrupt LZ4 buffer')
   end if
   buf = out%b(1:out%n)
end subroutine get_buffer

subroutine decode_column(ic)
   integer, intent(in) :: ic
   integer(int8), allocatable :: valid(:), offs(:)
   integer :: r, w, q0, q1
   integer(int64) :: v, per
   integer(int64) :: nnull
   logical :: has_valid
   nnull = get_i64(b, nodes + 4 + 16*(i - 1) + 8)
   call get_buffer(bi)
   call move_alloc(buf, valid)
   has_valid = nnull > 0 .and. size(valid) > 0
   call get_buffer(bi + 1)
   if (nbuf(ic) == 3) then
      call move_alloc(buf, offs)
      call get_buffer(bi + 2)
   end if
   do r = 0, nrow - 1
      if (has_valid) then
         if (.not. btest(valid(r/8 + 1), mod(r, 8))) cycle
      end if
      select case (tt(ic))
      case (TT_FLOAT)
         if (unit(ic) == 2) then
            vals(r0 + r + 1, ic) = get_f64(buf, 8*r)
         else
            vals(r0 + r + 1, ic) = get_f32(buf, 4*r)
         end if
      case (TT_INT)
         w = bitw(ic)/8
         select case (w)
         case (1)
            v = get_u8(buf, r)
            if (signed(ic) .and. v > 127) v = v - 256
         case (2)
            v = get_u16(buf, 2*r)
            if (signed(ic) .and. v > 32767) v = v - 65536
         case (4)
            if (signed(ic)) then
               v = get_i32(buf, 4*r)
            else
               v = get_u32(buf, 4*r)
            end if
         case default
            v = get_i64(buf, 8*r)
         end select
         vals(r0 + r + 1, ic) = real(v, dp)
      case (TT_BOOL)
         vals(r0 + r + 1, ic) = merge(1.0_dp, 0.0_dp, btest(buf(r/8 + 1), mod(r, 8)))
      case (TT_DATE)
         if (unit(ic) == 0) then
            days(r0 + r + 1, ic) = get_i32(buf, 4*r)
         else
            days(r0 + r + 1, ic) = floor_div(get_i64(buf, 8*r), 86400000_int64)
         end if
      case (TT_TIMESTAMP)
         per = 86400_int64*10_int64**(3*unit(ic))
         days(r0 + r + 1, ic) = floor_div(get_i64(buf, 8*r), per)
      case (TT_UTF8, TT_LARGE_UTF8)
         if (tt(ic) == TT_UTF8) then
            q0 = get_i32(offs, 4*r)
            q1 = get_i32(offs, 4*r + 4)
         else
            q0 = int(get_i64(offs, 8*r))
            q1 = int(get_i64(offs, 8*r + 8))
         end if
         days(r0 + r + 1, ic) = parse_date(bytes_to_str(buf(q0 + 1:q1)))
      end select
   end do
   if (allocated(buf)) deallocate (buf)
end subroutine decode_column
end subroutine feather_read

integer function floor_div(v, per)
integer(int64), intent(in) :: v, per
integer(int64) :: q
q = v/per
if (v < 0 .and. q*per /= v) q = q - 1
floor_div = int(q)
end function floor_div

end module qis_feather
