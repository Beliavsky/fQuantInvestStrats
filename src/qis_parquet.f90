! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Apache Parquet storage for the parquet functions of qis/file_utils.py (save_df_to_parquet,
! load_df_from_parquet and the dict variants), without external libraries. The file metadata and
! page headers use the Thrift compact protocol.
! Writing (as DataFrame.to_parquet(compression=None or 'zstd') lays out a frame): one row group, the value
! columns as optional DOUBLE then the index as an optional INT64 timestamp[us] column, one PLAIN
! data page (v1) per column with RLE definition levels (NaN written as null, as pyarrow does), and
! the 'pandas' key-value metadata naming the index column so pandas restores the DatetimeIndex.
! Reading: any number of row groups; flat schemas; data pages v1 and v2 and dictionary pages;
! PLAIN, PLAIN_DICTIONARY and RLE_DICTIONARY encodings; physical types DOUBLE, FLOAT, INT32,
! INT64 (timestamp millis/micros/nanos, DATE, plain integers) and BOOLEAN; codecs UNCOMPRESSED,
! SNAPPY (the pandas default), GZIP, LZ4 (hadoop framing), LZ4_RAW, ZSTD and BROTLI (qis_brotli,
! which reads the static dictionary file data/brotli_dictionary.bin or $QIS_BROTLI_DICT when a
! page refers to it). Nested columns, DELTA_* and BYTE_STREAM_SPLIT encodings are not supported
! (unsupported columns are skipped; an unsupported codec on a needed column is an error).
module qis_parquet
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_bytes, only: int8, int32, int64, byte_buffer, bb_put_u8, bb_put_i32, bb_put_i64, &
   bb_put_f64, bb_put_bytes, bb_put_str, put_varint, get_varint, get_u8, get_i32, get_i64, &
   get_f64, get_f32, read_file_bytes, write_file_bytes, bytes_to_str
use qis_codecs, only: snappy_decompress, lz4_block_decompress, lz4_hadoop_decompress
use qis_zstd, only: zstd_decompress, zstd_compress
use qis_brotli, only: brotli_decompress
use qis_deflate, only: gunzip
use qis_timeseries, only: tseries
implicit none
private
public :: parquet_write, parquet_read

! thrift compact types
integer, parameter :: CT_TRUE = 1, CT_FALSE = 2, CT_BYTE = 3, CT_I16 = 4, CT_I32 = 5, &
   CT_I64 = 6, CT_DOUBLE = 7, CT_BINARY = 8, CT_LIST = 9, CT_SET = 10, CT_MAP = 11, CT_STRUCT = 12
! parquet physical types
integer, parameter :: PT_BOOLEAN = 0, PT_INT32 = 1, PT_INT64 = 2, PT_INT96 = 3, PT_FLOAT = 4, &
   PT_DOUBLE = 5, PT_BYTE_ARRAY = 6, PT_FIXED = 7
integer(int64), parameter :: us_per_day = 86400000000_int64

type :: thrift_writer
   type(byte_buffer) :: bb
   integer :: last(0:32) = 0
   integer :: depth = 0
end type thrift_writer

type :: thrift_reader
   integer :: pos = 0
   integer :: last(0:32) = 0
   integer :: depth = 0
end type thrift_reader

type :: leaf_info
   character(len=64) :: name = ''
   integer :: ptype = -1
   integer :: rep = 0             ! 0 required, 1 optional, 2 repeated
   integer :: converted = -1
   integer :: tunit = -1          ! timestamp unit: 0 ms, 1 us, 2 ns
   logical :: is_date = .false.
end type leaf_info

type :: chunk_info
   integer :: ptype = -1, codec = 0
   integer(int64) :: num_values = 0, data_off = -1, dict_off = -1, total = 0
   character(len=64) :: path = ''
end type chunk_info

contains

! ================================================================ thrift compact writer

subroutine tw_begin(tw)
type(thrift_writer), intent(inout) :: tw
tw%depth = tw%depth + 1
tw%last(tw%depth) = 0
end subroutine tw_begin

subroutine tw_end(tw)
type(thrift_writer), intent(inout) :: tw
call bb_put_u8(tw%bb, 0)
tw%depth = tw%depth - 1
end subroutine tw_end

subroutine tw_header(tw, id, ctype)
type(thrift_writer), intent(inout) :: tw
integer, intent(in) :: id, ctype
integer :: delta
delta = id - tw%last(tw%depth)
if (delta > 0 .and. delta <= 15) then
   call bb_put_u8(tw%bb, delta*16 + ctype)
else
   call bb_put_u8(tw%bb, ctype)
   call put_varint(tw%bb, zigzag(int(id, int64)))
end if
tw%last(tw%depth) = id
end subroutine tw_header

pure integer(int64) function zigzag(v)
integer(int64), intent(in) :: v
zigzag = ieor(shiftl(v, 1), shifta(v, 63))
end function zigzag

pure integer(int64) function unzigzag(u)
integer(int64), intent(in) :: u
unzigzag = ieor(shiftr(u, 1), -iand(u, 1_int64))
end function unzigzag

subroutine tw_i32(tw, id, v)
type(thrift_writer), intent(inout) :: tw
integer, intent(in) :: id
integer, intent(in) :: v
call tw_header(tw, id, CT_I32)
call put_varint(tw%bb, zigzag(int(v, int64)))
end subroutine tw_i32

subroutine tw_i64(tw, id, v)
type(thrift_writer), intent(inout) :: tw
integer, intent(in) :: id
integer(int64), intent(in) :: v
call tw_header(tw, id, CT_I64)
call put_varint(tw%bb, zigzag(v))
end subroutine tw_i64

subroutine tw_bool(tw, id, v)
type(thrift_writer), intent(inout) :: tw
integer, intent(in) :: id
logical, intent(in) :: v
call tw_header(tw, id, merge(CT_TRUE, CT_FALSE, v))
end subroutine tw_bool

subroutine tw_bin_raw(tw, s)
type(thrift_writer), intent(inout) :: tw
character(len=*), intent(in) :: s
call put_varint(tw%bb, int(len(s), int64))
call bb_put_str(tw%bb, s)
end subroutine tw_bin_raw

subroutine tw_bin(tw, id, s)
type(thrift_writer), intent(inout) :: tw
integer, intent(in) :: id
character(len=*), intent(in) :: s
call tw_header(tw, id, CT_BINARY)
call tw_bin_raw(tw, s)
end subroutine tw_bin

subroutine tw_list(tw, id, etype, n)
! list field header; the n elements follow
type(thrift_writer), intent(inout) :: tw
integer, intent(in) :: id, etype, n
call tw_header(tw, id, CT_LIST)
if (n < 15) then
   call bb_put_u8(tw%bb, n*16 + etype)
else
   call bb_put_u8(tw%bb, 240 + etype)
   call put_varint(tw%bb, int(n, int64))
end if
end subroutine tw_list

subroutine tw_struct(tw, id)
! struct field header, then the nested fields; close with tw_end
type(thrift_writer), intent(inout) :: tw
integer, intent(in) :: id
call tw_header(tw, id, CT_STRUCT)
call tw_begin(tw)
end subroutine tw_struct

! ================================================================ writer

subroutine parquet_write(path, ts, index_name, compression)
! write ts as DataFrame.to_parquet(path, compression=None) does for a date-indexed frame;
! compression = 'zstd' stores the pages as zstd frames (raw / RLE blocks, see qis_zstd)
character(len=*), intent(in) :: path
type(tseries), intent(in) :: ts
character(len=*), intent(in), optional :: index_name, compression
type(byte_buffer) :: file, body, cbody
logical :: zstd
integer :: codec
type(thrift_writer) :: ph, fm
character(len=:), allocatable :: iname, meta
integer :: nr, nc, ncol, j, i, c
integer(int64), allocatable :: chunk_off(:), chunk_size(:), chunk_usize(:)
logical :: is_index
real(dp) :: v
iname = 'date'
if (present(index_name)) iname = trim(index_name)
zstd = .false.
if (present(compression)) then
   select case (trim(compression))
   case ('zstd', 'ZSTD')
      zstd = .true.
   case ('', 'none', 'None', 'uncompressed', 'UNCOMPRESSED')
      continue
   case default
      call qis_error('parquet_write: compression must be "uncompressed" or "zstd", not '//trim(compression))
   end select
end if
codec = merge(6, 0, zstd)
nr = size(ts%dates)
nc = size(ts%x, 2)
ncol = nc + 1
allocate (chunk_off(ncol), chunk_size(ncol), chunk_usize(ncol))
call bb_put_str(file, 'PAR1')
do c = 1, ncol
   is_index = c == ncol
   body%n = 0
   ! definition levels: RLE/bit-packed hybrid, bit width 1, with a 4-byte length prefix
   call put_def_levels(body)
   do i = 1, nr
      if (is_index) then
         call bb_put_i64(body, int(ts%dates(i), int64)*us_per_day)
      else
         v = ts%x(i, c)
         if (.not. is_nan(v)) call bb_put_f64(body, v)
      end if
   end do
   cbody%n = 0
   if (zstd) then
      call zstd_compress(body%b(1:body%n), cbody)
   else if (body%n > 0) then
      call bb_put_bytes(cbody, body%b(1:body%n))
   end if
   ph%bb%n = 0
   ph%depth = 0
   call tw_begin(ph)
   call tw_i32(ph, 1, 0)                 ! DATA_PAGE
   call tw_i32(ph, 2, body%n)
   call tw_i32(ph, 3, cbody%n)
   call tw_struct(ph, 5)                 ! DataPageHeader
   call tw_i32(ph, 1, nr)
   call tw_i32(ph, 2, 0)                 ! PLAIN
   call tw_i32(ph, 3, 3)                 ! RLE definition levels
   call tw_i32(ph, 4, 3)                 ! RLE repetition levels
   call tw_end(ph)
   call tw_end(ph)
   chunk_off(c) = file%n
   call bb_put_bytes(file, ph%bb%b(1:ph%bb%n))
   if (cbody%n > 0) call bb_put_bytes(file, cbody%b(1:cbody%n))
   chunk_size(c) = file%n - chunk_off(c)
   chunk_usize(c) = chunk_size(c) - cbody%n + body%n
end do
! FileMetaData
call tw_begin(fm)
call tw_i32(fm, 1, 2)
call tw_list(fm, 2, CT_STRUCT, ncol + 1)
call tw_begin(fm)                          ! root SchemaElement
call tw_bin(fm, 4, 'schema')
call tw_i32(fm, 5, ncol)
call tw_end(fm)
do c = 1, ncol
   call tw_begin(fm)
   if (c == ncol) then
      call tw_i32(fm, 1, PT_INT64)
      call tw_i32(fm, 3, 1)
      call tw_bin(fm, 4, iname)
      call tw_struct(fm, 10)               ! LogicalType
      call tw_struct(fm, 8)                ! TIMESTAMP
      call tw_bool(fm, 1, .false.)         ! isAdjustedToUTC
      call tw_struct(fm, 2)                ! TimeUnit
      call tw_struct(fm, 2)                ! MICROS
      call tw_end(fm)
      call tw_end(fm)
      call tw_end(fm)
      call tw_end(fm)
   else
      call tw_i32(fm, 1, PT_DOUBLE)
      call tw_i32(fm, 3, 1)
      call tw_bin(fm, 4, trim(ts%names(c)))
   end if
   call tw_end(fm)
end do
call tw_i64(fm, 3, int(nr, int64))
call tw_list(fm, 4, CT_STRUCT, 1)
call tw_begin(fm)                          ! RowGroup
call tw_list(fm, 1, CT_STRUCT, ncol)
do c = 1, ncol
   call tw_begin(fm)                       ! ColumnChunk
   call tw_i64(fm, 2, chunk_off(c))
   call tw_struct(fm, 3)                   ! ColumnMetaData
   call tw_i32(fm, 1, merge(PT_INT64, PT_DOUBLE, c == ncol))
   call tw_list(fm, 2, CT_I32, 2)
   call put_varint(fm%bb, zigzag(0_int64))
   call put_varint(fm%bb, zigzag(3_int64))
   call tw_list(fm, 3, CT_BINARY, 1)
   if (c == ncol) then
      call tw_bin_raw(fm, iname)
   else
      call tw_bin_raw(fm, trim(ts%names(c)))
   end if
   call tw_i32(fm, 4, codec)               ! UNCOMPRESSED or ZSTD
   call tw_i64(fm, 5, int(nr, int64))
   call tw_i64(fm, 6, chunk_usize(c))
   call tw_i64(fm, 7, chunk_size(c))
   call tw_i64(fm, 9, chunk_off(c))
   call tw_end(fm)
   call tw_end(fm)
end do
call tw_i64(fm, 2, sum(chunk_usize))
call tw_i64(fm, 3, int(nr, int64))
call tw_i64(fm, 5, chunk_off(1))
call tw_i64(fm, 6, sum(chunk_size))
call tw_end(fm)
! pandas metadata so that pandas.read_parquet restores the index
meta = '{"index_columns": ["'//json_escape(iname)//'"], "column_indexes": [{"name": null, '// &
   '"field_name": null, "pandas_type": "unicode", "numpy_type": "object", "metadata": '// &
   '{"encoding": "UTF-8"}}], "columns": ['
do j = 1, nc
   meta = meta//'{"name": "'//json_escape(trim(ts%names(j)))//'", "field_name": "'// &
      json_escape(trim(ts%names(j)))//'", "pandas_type": "float64", "numpy_type": "float64", '// &
      '"metadata": null}, '
end do
meta = meta//'{"name": "'//json_escape(iname)//'", "field_name": "'//json_escape(iname)// &
   '", "pandas_type": "datetime", "numpy_type": "datetime64[us]", "metadata": null}], '// &
   '"attributes": {}, "creator": {"library": "fqis", "version": "0.1.0"}, "pandas_version": "2.2.0"}'
call tw_list(fm, 5, CT_STRUCT, 1)
call tw_begin(fm)
call tw_bin(fm, 1, 'pandas')
call tw_bin(fm, 2, meta)
call tw_end(fm)
call tw_bin(fm, 6, 'fqis version 0.1.0')
call tw_end(fm)
call bb_put_bytes(file, fm%bb%b(1:fm%bb%n))
call bb_put_i32(file, int(fm%bb%n, int64))
call bb_put_str(file, 'PAR1')
call write_file_bytes(path, file%b(1:file%n))
contains
subroutine put_def_levels(bb)
   ! runs of equal levels as RLE runs: header = run_length << 1, then the value in one byte
   type(byte_buffer), intent(inout) :: bb
   integer :: start, r, lvl, k, lenpos
   lenpos = bb%n
   call bb_put_i32(bb, 0_int64)
   r = 1
   do while (r <= nr)
      lvl = level(r)
      start = r
      do while (r <= nr)
         if (level(r) /= lvl) exit
         r = r + 1
      end do
      call put_varint(bb, int(shiftl(r - start, 1), int64))
      call bb_put_u8(bb, lvl)
   end do
   k = bb%n - lenpos - 4
   bb%b(lenpos + 1:lenpos + 4) = transfer(int(k, int32), [0_int8])
end subroutine put_def_levels
integer function level(row)
   integer, intent(in) :: row
   level = 1
   if (c <= nc) then
      if (is_nan(ts%x(row, c))) level = 0
   end if
end function level
end subroutine parquet_write

function json_escape(s) result(r)
character(len=*), intent(in) :: s
character(len=:), allocatable :: r
integer :: i
r = ''
do i = 1, len(s)
   if (s(i:i) == '"' .or. s(i:i) == '\') then
      r = r//'\'//s(i:i)
   else
      r = r//s(i:i)
   end if
end do
end function json_escape

! ================================================================ thrift compact reader

subroutine tr_field(b, tr, ctype, id)
! next field header of the current struct; ctype = 0 at the stop field
integer(int8), intent(in) :: b(0:)
type(thrift_reader), intent(inout) :: tr
integer, intent(out) :: ctype, id
integer :: h, delta
h = get_u8(b, tr%pos)
tr%pos = tr%pos + 1
ctype = iand(h, 15)
id = 0
if (ctype == 0) return
delta = shiftr(h, 4)
if (delta == 0) then
   id = int(unzigzag(get_varint(b, tr%pos)))
else
   id = tr%last(tr%depth) + delta
end if
tr%last(tr%depth) = id
end subroutine tr_field

subroutine tr_begin(tr)
type(thrift_reader), intent(inout) :: tr
tr%depth = tr%depth + 1
tr%last(tr%depth) = 0
end subroutine tr_begin

subroutine tr_end(tr)
type(thrift_reader), intent(inout) :: tr
tr%depth = tr%depth - 1
end subroutine tr_end

integer(int64) function tr_int(b, tr)
integer(int8), intent(in) :: b(0:)
type(thrift_reader), intent(inout) :: tr
tr_int = unzigzag(get_varint(b, tr%pos))
end function tr_int

function tr_bin(b, tr) result(s)
integer(int8), intent(in) :: b(0:)
type(thrift_reader), intent(inout) :: tr
character(len=:), allocatable :: s
integer :: n
n = int(get_varint(b, tr%pos))
s = bytes_to_str(b(tr%pos:tr%pos + n - 1))
tr%pos = tr%pos + n
end function tr_bin

subroutine tr_list(b, tr, etype, n)
integer(int8), intent(in) :: b(0:)
type(thrift_reader), intent(inout) :: tr
integer, intent(out) :: etype, n
integer :: h
h = get_u8(b, tr%pos)
tr%pos = tr%pos + 1
etype = iand(h, 15)
n = shiftr(h, 4)
if (n == 15) n = int(get_varint(b, tr%pos))
end subroutine tr_list

recursive subroutine tr_skip(b, tr, ctype, in_list)
! skip a value of compact type ctype (in_list: booleans take one byte inside containers)
integer(int8), intent(in) :: b(0:)
type(thrift_reader), intent(inout) :: tr
integer, intent(in) :: ctype
logical, intent(in) :: in_list
integer :: et, n, k, ft, id, kt, vt
integer(int64) :: dummy
select case (ctype)
case (CT_TRUE, CT_FALSE)
   if (in_list) tr%pos = tr%pos + 1
case (CT_BYTE)
   tr%pos = tr%pos + 1
case (CT_I16, CT_I32, CT_I64)
   dummy = get_varint(b, tr%pos)
case (CT_DOUBLE)
   tr%pos = tr%pos + 8
case (CT_BINARY)
   n = int(get_varint(b, tr%pos))
   tr%pos = tr%pos + n
case (CT_LIST, CT_SET)
   call tr_list(b, tr, et, n)
   do k = 1, n
      call tr_skip(b, tr, et, .true.)
   end do
case (CT_MAP)
   n = int(get_varint(b, tr%pos))
   if (n > 0) then
      kt = shiftr(get_u8(b, tr%pos), 4)
      vt = iand(get_u8(b, tr%pos), 15)
      tr%pos = tr%pos + 1
      do k = 1, n
         call tr_skip(b, tr, kt, .true.)
         call tr_skip(b, tr, vt, .true.)
      end do
   end if
case (CT_STRUCT)
   call tr_begin(tr)
   do
      call tr_field(b, tr, ft, id)
      if (ft == 0) exit
      call tr_skip(b, tr, ft, .false.)
   end do
   call tr_end(tr)
case default
   call qis_error('parquet: corrupt thrift data')
end select
end subroutine tr_skip

! ================================================================ reader

subroutine parse_schema_element(b, tr, leaf, nchild)
integer(int8), intent(in) :: b(0:)
type(thrift_reader), intent(inout) :: tr
type(leaf_info), intent(out) :: leaf
integer, intent(out) :: nchild
integer :: ft, id, ft2, id2, ft3, id3, ft4, id4
nchild = 0
call tr_begin(tr)
do
   call tr_field(b, tr, ft, id)
   if (ft == 0) exit
   select case (id)
   case (1)
      leaf%ptype = int(tr_int(b, tr))
   case (3)
      leaf%rep = int(tr_int(b, tr))
   case (4)
      leaf%name = tr_bin(b, tr)
   case (5)
      nchild = int(tr_int(b, tr))
   case (6)
      leaf%converted = int(tr_int(b, tr))
      if (leaf%converted == 9) leaf%tunit = 0       ! TIMESTAMP_MILLIS
      if (leaf%converted == 10) leaf%tunit = 1      ! TIMESTAMP_MICROS
      if (leaf%converted == 6) leaf%is_date = .true.
   case (10)                                       ! LogicalType union
      call tr_begin(tr)
      do
         call tr_field(b, tr, ft2, id2)
         if (ft2 == 0) exit
         if (id2 == 8) then                        ! TimestampType
            call tr_begin(tr)
            do
               call tr_field(b, tr, ft3, id3)
               if (ft3 == 0) exit
               if (id3 == 2) then                  ! TimeUnit union
                  call tr_begin(tr)
                  do
                     call tr_field(b, tr, ft4, id4)
                     if (ft4 == 0) exit
                     leaf%tunit = id4 - 1
                     call tr_skip(b, tr, ft4, .false.)
                  end do
                  call tr_end(tr)
               else
                  call tr_skip(b, tr, ft3, .false.)
               end if
            end do
            call tr_end(tr)
         else
            if (id2 == 6) leaf%is_date = .true.
            call tr_skip(b, tr, ft2, .false.)
         end if
      end do
      call tr_end(tr)
   case default
      call tr_skip(b, tr, ft, .false.)
   end select
end do
call tr_end(tr)
end subroutine parse_schema_element

subroutine parse_column_meta(b, tr, ch)
integer(int8), intent(in) :: b(0:)
type(thrift_reader), intent(inout) :: tr
type(chunk_info), intent(inout) :: ch
integer :: ft, id, et, n, k
call tr_begin(tr)
do
   call tr_field(b, tr, ft, id)
   if (ft == 0) exit
   select case (id)
   case (1)
      ch%ptype = int(tr_int(b, tr))
   case (3)
      call tr_list(b, tr, et, n)
      do k = 1, n
         ch%path = tr_bin(b, tr)
      end do
   case (4)
      ch%codec = int(tr_int(b, tr))
   case (5)
      ch%num_values = tr_int(b, tr)
   case (7)
      ch%total = tr_int(b, tr)
   case (9)
      ch%data_off = tr_int(b, tr)
   case (11)
      ch%dict_off = tr_int(b, tr)
   case default
      call tr_skip(b, tr, ft, .false.)
   end select
end do
call tr_end(tr)
end subroutine parse_column_meta

subroutine parquet_read(path, ts, index_col)
! read a parquet file into a dated panel: the index column is the one named by the pandas
! metadata (else index_col if given, else the first timestamp / date column, else row numbers);
! the other numeric columns are the values
character(len=*), intent(in) :: path
type(tseries), intent(out) :: ts
character(len=*), intent(in), optional :: index_col
integer(int8), allocatable :: b(:)
type(thrift_reader) :: tr
type(leaf_info), allocatable :: leaves(:)
type(chunk_info), allocatable :: chunks(:, :)
integer(int64), allocatable :: rg_rows(:)
character(len=:), allocatable :: pandas_meta, iname
integer :: n, mlen, ft, id, et, nel, k, nchild, nleaf, nrg, g, ncc, c, idx, total, r0, j, nv, i
integer :: ft2, id2, ft3, id3
real(dp), allocatable :: vals(:, :)
integer, allocatable :: days(:, :)
logical, allocatable :: is_num(:), is_day(:)
logical :: ok
type(leaf_info) :: el
character(len=:), allocatable :: kv_key, kv_val
call read_file_bytes(path, b, ok)
if (.not. ok) call qis_error('parquet: cannot read '//trim(path))
n = size(b)
if (n < 12 .or. bytes_to_str(b(1:4)) /= 'PAR1' .or. bytes_to_str(b(n - 3:n)) /= 'PAR1') &
   call qis_error('parquet: not a parquet file '//trim(path))
mlen = get_i32(b, n - 8)
tr%pos = n - 8 - mlen
pandas_meta = ''
nleaf = 0
nrg = 0
call tr_begin(tr)
do
   call tr_field(b, tr, ft, id)
   if (ft == 0) exit
   select case (id)
   case (2)
      call tr_list(b, tr, et, nel)
      allocate (leaves(nel))
      do k = 1, nel
         call parse_schema_element(b, tr, el, nchild)
         if (k == 1) cycle
         if (nchild > 0) call qis_error('parquet: nested schemas are not supported')
         nleaf = nleaf + 1
         leaves(nleaf) = el
      end do
   case (4)
      call tr_list(b, tr, et, nrg)
      allocate (chunks(max(nleaf, 1), nrg), rg_rows(nrg))
      rg_rows = 0
      do g = 1, nrg
         call tr_begin(tr)
         do
            call tr_field(b, tr, ft2, id2)
            if (ft2 == 0) exit
            if (id2 == 1) then
               call tr_list(b, tr, et, ncc)
               do c = 1, ncc
                  call tr_begin(tr)
                  do
                     call tr_field(b, tr, ft3, id3)
                     if (ft3 == 0) exit
                     if (id3 == 3) then
                        call parse_column_meta(b, tr, chunks(c, g))
                     else
                        call tr_skip(b, tr, ft3, .false.)
                     end if
                  end do
                  call tr_end(tr)
               end do
            else if (id2 == 3) then
               rg_rows(g) = tr_int(b, tr)
            else
               call tr_skip(b, tr, ft2, .false.)
            end if
         end do
         call tr_end(tr)
      end do
   case (5)
      call tr_list(b, tr, et, nel)
      do k = 1, nel
         kv_key = ''
         kv_val = ''
         call tr_begin(tr)
         do
            call tr_field(b, tr, ft2, id2)
            if (ft2 == 0) exit
            if (id2 == 1) then
               kv_key = tr_bin(b, tr)
            else if (id2 == 2) then
               kv_val = tr_bin(b, tr)
            else
               call tr_skip(b, tr, ft2, .false.)
            end if
         end do
         call tr_end(tr)
         if (kv_key == 'pandas') pandas_meta = kv_val
      end do
   case default
      call tr_skip(b, tr, ft, .false.)
   end select
end do
if (.not. allocated(leaves)) call qis_error('parquet: missing schema')
if (.not. allocated(chunks)) then
   allocate (chunks(max(nleaf, 1), 0), rg_rows(0))
end if
total = int(sum(rg_rows))
allocate (is_num(nleaf), is_day(nleaf), vals(total, nleaf), days(total, nleaf))
vals = nan()
days = 0
do c = 1, nleaf
   associate (lf => leaves(c))
      is_day(c) = (lf%ptype == PT_INT64 .and. lf%tunit >= 0) .or. (lf%ptype == PT_INT32 .and. lf%is_date)
      is_num(c) = .not. is_day(c) .and. any(lf%ptype == [PT_BOOLEAN, PT_INT32, PT_INT64, PT_FLOAT, PT_DOUBLE])
   end associate
end do
! index column
iname = json_index_name(pandas_meta)
if (len(iname) == 0 .and. present(index_col)) iname = trim(index_col)
idx = 0
do c = 1, nleaf
   if (len(iname) > 0 .and. trim(leaves(c)%name) == iname .and. (is_day(c) .or. is_num(c))) idx = c
end do
if (idx == 0) then
   do c = 1, nleaf
      if (is_day(c)) then
         idx = c
         exit
      end if
   end do
end if
r0 = 0
do g = 1, nrg
   do c = 1, nleaf
      if (is_num(c) .or. c == idx) call read_chunk(b, chunks(c, g), leaves(c), int(rg_rows(g)), &
         vals(r0 + 1:, c), days(r0 + 1:, c))
   end do
   r0 = r0 + int(rg_rows(g))
end do
if (idx > 0) then
   if (is_day(idx)) then
      ts%dates = days(:, idx)
   else
      ts%dates = nint(vals(:, idx))
   end if
else
   ts%dates = [(i - 1, i = 1, total)]
end if
nv = count(is_num) - merge(1, 0, idx > 0 .and. is_num(max(idx, 1)))
allocate (ts%x(total, nv), ts%names(nv))
j = 0
do c = 1, nleaf
   if (.not. is_num(c) .or. c == idx) cycle
   j = j + 1
   ts%x(:, j) = vals(:, c)
   ts%names(j) = leaves(c)%name
end do
end subroutine parquet_read

function json_index_name(meta) result(s)
! first string of "index_columns": [...] in the pandas metadata ('' for a RangeIndex)
character(len=*), intent(in) :: meta
character(len=:), allocatable :: s
integer :: k, p, q, e
s = ''
k = index(meta, '"index_columns"')
if (k == 0) return
p = index(meta(k:), '[') + k - 1
e = index(meta(p:), ']') + p - 1
q = index(meta(p:e), '"')
if (q == 0) return
q = p + q - 1
k = index(meta(q + 1:e), '"')
if (k == 0) return
s = meta(q + 1:q + k - 1)
end function json_index_name

subroutine read_chunk(b, ch, leaf, nrows, vals, days)
! decode one column chunk into vals (numbers) or days (timestamps / dates); nulls stay NaN
integer(int8), intent(in) :: b(0:)
type(chunk_info), intent(in) :: ch
type(leaf_info), intent(in) :: leaf
integer, intent(in) :: nrows
real(dp), intent(inout) :: vals(:)
integer, intent(inout) :: days(:)
type(thrift_reader) :: tr
integer(int64), allocatable :: dict(:), raw(:)
integer, allocatable :: defl(:), ids(:)
integer(int8), allocatable :: page(:)
integer :: pos, ptype, usize, csize, ft, id, ft2, id2, nvals, enc, maxdef, row, nnn
integer :: v2_nnull, v2_dlen, v2_rlen, dnum, k, q, bw, nonnull, hdr_end
logical :: v2_comp
integer(int64) :: done
if (ch%dict_off > 0 .and. ch%dict_off < ch%data_off) then
   pos = int(ch%dict_off)
else
   pos = int(ch%data_off)
end if
maxdef = merge(1, 0, leaf%rep == 1)
if (leaf%rep == 2) call qis_error('parquet: repeated columns are not supported')
done = 0
row = 0
allocate (dict(0))
do while (done < ch%num_values)
   tr%pos = pos
   tr%depth = 0
   ptype = -1
   usize = 0
   csize = 0
   nvals = 0
   enc = 0
   dnum = 0
   v2_nnull = 0
   v2_dlen = 0
   v2_rlen = 0
   v2_comp = .true.
   call tr_begin(tr)
   do
      call tr_field(b, tr, ft, id)
      if (ft == 0) exit
      select case (id)
      case (1)
         ptype = int(tr_int(b, tr))
      case (2)
         usize = int(tr_int(b, tr))
      case (3)
         csize = int(tr_int(b, tr))
      case (5, 7, 8)
         call tr_begin(tr)
         do
            call tr_field(b, tr, ft2, id2)
            if (ft2 == 0) exit
            if (id == 5) then                          ! DataPageHeader
               select case (id2)
               case (1)
                  nvals = int(tr_int(b, tr))
               case (2)
                  enc = int(tr_int(b, tr))
               case default
                  call tr_skip(b, tr, ft2, .false.)
               end select
            else if (id == 7) then                     ! DictionaryPageHeader
               if (id2 == 1) then
                  dnum = int(tr_int(b, tr))
               else
                  call tr_skip(b, tr, ft2, .false.)
               end if
            else                                       ! DataPageHeaderV2
               select case (id2)
               case (1)
                  nvals = int(tr_int(b, tr))
               case (2)
                  v2_nnull = int(tr_int(b, tr))
               case (4)
                  enc = int(tr_int(b, tr))
               case (5)
                  v2_dlen = int(tr_int(b, tr))
               case (6)
                  v2_rlen = int(tr_int(b, tr))
               case (7)
                  v2_comp = ft2 == CT_TRUE
               case default
                  call tr_skip(b, tr, ft2, .false.)
               end select
            end if
         end do
         call tr_end(tr)
      case default
         call tr_skip(b, tr, ft, .false.)
      end select
   end do
   hdr_end = tr%pos
   pos = hdr_end + csize
   select case (ptype)
   case (2)                                            ! dictionary page
      call page_bytes(hdr_end, csize, usize, 0, .true., page)
      deallocate (dict)
      allocate (dict(dnum))
      q = 0
      call plain_values(page, q, dnum, dict)
   case (0, 3)                                         ! data page v1 / v2
      if (ptype == 0) then
         call page_bytes(hdr_end, csize, usize, 0, .true., page)
         q = 0
         allocate (defl(nvals))
         if (maxdef > 0) then
            k = get_i32(page, q)
            q = q + 4
            call rle_hybrid(page, q, q + k, 1, nvals, defl)
            q = q + k
         else
            defl = 1
         end if
      else
         call page_bytes(hdr_end, csize, usize, v2_rlen + v2_dlen, v2_comp, page)
         allocate (defl(nvals))
         if (maxdef > 0 .and. v2_dlen > 0) then
            q = v2_rlen
            call rle_hybrid(page, q, v2_rlen + v2_dlen, 1, nvals, defl)
         else
            defl = 1
         end if
         q = v2_rlen + v2_dlen
      end if
      nonnull = count(defl == maxdef)
      allocate (raw(nonnull))
      select case (enc)
      case (0)
         call plain_values(page, q, nonnull, raw)
      case (2, 8)
         bw = get_u8(page, q)
         q = q + 1
         allocate (ids(nonnull))
         call rle_hybrid(page, q, size(page), bw, nonnull, ids)
         do k = 1, nonnull
            raw(k) = dict(ids(k) + 1)
         end do
         deallocate (ids)
      case default
         call qis_error('parquet: unsupported encoding in column '//trim(leaf%name))
      end select
      nnn = 0
      do k = 1, nvals
         if (row + k > nrows) exit
         if (defl(k) /= maxdef) cycle
         nnn = nnn + 1
         call store(row + k, raw(nnn))
      end do
      row = row + nvals
      done = done + nvals
      deallocate (defl, raw)
   case default
      continue                                         ! index pages are skipped
   end select
end do
contains
subroutine page_bytes(start, clen, ulen, nplain, compressed, page)
   ! page body, decompressed after its first nplain bytes (v2 levels are never compressed)
   integer, intent(in) :: start, clen, ulen, nplain
   logical, intent(in) :: compressed
   integer(int8), allocatable, intent(out) :: page(:)
   type(byte_buffer) :: out
   logical :: okc
   character(len=:), allocatable :: msg
   if (ch%codec == 0 .or. .not. compressed) then
      page = b(start:start + clen - 1)
      return
   end if
   allocate (out%b(max(ulen, 16)))
   out%n = 0
   if (nplain > 0) call bb_put_bytes(out, b(start:start + nplain - 1))
   select case (ch%codec)
   case (1)
      call snappy_decompress(b(start + nplain:start + clen - 1), out, okc)
   case (2)
      call gunzip(b(start + nplain:start + clen - 1), out, okc)
   case (5)
      call lz4_hadoop_decompress(b(start + nplain:start + clen - 1), out, okc)
   case (6)
      call zstd_decompress(b(start + nplain:start + clen - 1), out, okc)
   case (7)
      call lz4_block_decompress(b(start + nplain:start + clen - 1), 0, clen - nplain, out, okc)
   case (4)
      call brotli_decompress(b(start + nplain:start + clen - 1), out, okc, msg)
      if (.not. okc .and. index(msg, 'dictionary') > 0) call qis_error('parquet: '//msg//' (column '// &
         trim(leaf%name)//')')
   case default
      call qis_error('parquet: unsupported compression codec (only uncompressed, snappy, gzip, '// &
         'lz4, lz4_raw, zstd, brotli) in column '//trim(leaf%name))
   end select
   if (okc) okc = out%n == ulen
   if (.not. okc) call qis_error('parquet: corrupt compressed page in column '//trim(leaf%name))
   page = out%b(1:out%n)
end subroutine page_bytes

subroutine plain_values(page, q, cnt, out)
   ! PLAIN values as raw 64-bit patterns (booleans bit-packed, int32/float widened)
   integer(int8), intent(in) :: page(0:)
   integer, intent(inout) :: q
   integer, intent(in) :: cnt
   integer(int64), intent(out) :: out(:)
   integer :: k
   do k = 1, cnt
      select case (ch%ptype)
      case (PT_DOUBLE, PT_INT64)
         out(k) = get_i64(page, q)
         q = q + 8
      case (PT_INT32)
         out(k) = get_i32(page, q)
         q = q + 4
      case (PT_FLOAT)
         out(k) = transfer(get_f32(page, q), 0_int64)
         q = q + 4
      case (PT_BOOLEAN)
         out(k) = merge(1, 0, btest(page(q + (k - 1)/8), mod(k - 1, 8)))
      case default
         call qis_error('parquet: unsupported physical type in column '//trim(leaf%name))
      end select
   end do
   if (ch%ptype == PT_BOOLEAN) q = q + (cnt + 7)/8
end subroutine plain_values

subroutine store(r, v)
   integer, intent(in) :: r
   integer(int64), intent(in) :: v
   integer(int64) :: per, qd
   if (leaf%ptype == PT_INT64 .and. leaf%tunit >= 0) then
      per = 86400000_int64*1000_int64**leaf%tunit
      qd = v/per
      if (v < 0 .and. qd*per /= v) qd = qd - 1
      days(r) = int(qd)
   else if (leaf%ptype == PT_INT32 .and. leaf%is_date) then
      days(r) = int(v)
   else if (ch%ptype == PT_DOUBLE .or. ch%ptype == PT_FLOAT) then
      vals(r) = transfer(v, 0.0_dp)
   else
      vals(r) = real(v, dp)
   end if
end subroutine store
end subroutine read_chunk

subroutine rle_hybrid(p, q, qend, bw, cnt, out)
! RLE / bit-packed hybrid decoding of cnt values of bit width bw from p(q:qend-1)
integer(int8), intent(in) :: p(0:)
integer, intent(in) :: q, qend, bw, cnt
integer, intent(out) :: out(:)
integer :: pos, got, run, v, k, nb, ngroups, nvals, bitpos, j
integer(int64) :: hdr
pos = q
got = 0
out = 0
do while (got < cnt .and. pos < qend)
   hdr = get_varint(p, pos)
   if (iand(hdr, 1_int64) == 0) then
      run = int(shiftr(hdr, 1))
      nb = (bw + 7)/8
      v = 0
      do k = 0, nb - 1
         v = ior(v, shiftl(get_u8(p, pos + k), 8*k))
      end do
      pos = pos + nb
      do k = 1, min(run, cnt - got)
         out(got + k) = v
      end do
      got = got + min(run, cnt - got)
   else
      ngroups = int(shiftr(hdr, 1))
      nvals = ngroups*8
      do k = 0, nvals - 1
         if (got >= cnt) exit
         v = 0
         do j = 0, bw - 1
            bitpos = k*bw + j
            if (btest(p(pos + bitpos/8), mod(bitpos, 8))) v = ibset(v, j)
         end do
         got = got + 1
         out(got) = v
      end do
      pos = pos + ngroups*bw
   end if
end do
end subroutine rle_hybrid

end module qis_parquet
