! tests of qis_storage (Excel / feather / parquet / SQL storage of qis.file_utils and
! qis.sql_engine) and of the codecs behind it (inflate, zstd, xxh64, LZ4, Snappy, brotli):
!  1. files written by pandas / pyarrow / openpyxl / sqlite3 (python/ref_storage.py, in
!     data/ref/storage) are read and compared exactly with data/prices.csv
!  2. Fortran-written files are read back (round trips), left in storage_out/ for
!     python/check_storage.py, which checks them with pandas / pyarrow / openpyxl / sqlite3
program test_storage
use qis_kinds, only: dp, nan, is_nan
use qis_bytes, only: int8, int64, byte_buffer, real_repr, str_to_bytes, to_byte, read_file_bytes, &
   write_file_bytes
use qis_deflate, only: crc32, inflate
use qis_zstd, only: zstd_decompress, zstd_compress, xxh64
use qis_brotli, only: brotli_decompress, brotli_dictionary_stats, set_brotli_dictionary_path, &
   brotli_dictionary_path
use qis_timeseries, only: tseries, read_csv, ts_new
use qis_storage
use qis_sql_script, only: sqlite_available, set_sqlite3_command, sqlite3_command
use test_utils
implicit none
character(len=*), parameter :: ref = 'data/ref/storage', out = 'storage_out'
type(tseries) :: p, h, q, d(2), small, a1, a2, big
type(tseries), allocatable :: got(:)
character(len=64), allocatable :: keys(:)
logical, allocatable :: found(:)
character(len=:), allocatable :: path
type(sql_engine) :: eng
logical :: found1
p = read_csv('data/prices.csv')
h = p
h%dates = p%dates(1:100)
h%x = p%x(1:100, :)
inquire (file=out//'/.', exist=found1)
if (.not. found1) call execute_command_line('mkdir '//out, wait=.true.)

! ---------------------------------------------------------------- helpers / codecs
call check_true('crc32', crc32(str_to_bytes('123456789')) == int(z'CBF43926', int64))
call check_true('repr 0.1', real_repr(0.1_dp) == '0.1')
call check_true('repr 100', real_repr(100.0_dp) == '100.0')
call check_true('repr 1e16', real_repr(1.0e16_dp) == '1e+16')
call check_true('repr 1.5e-5', real_repr(1.5e-5_dp) == '1.5e-05')
call check_true('repr -2.5e-300', real_repr(-2.5e-300_dp) == '-2.5e-300')
call check_true('repr 1/3', real_repr(1.0_dp/3) == '0.3333333333333333')
call check_true('repr 123.456', real_repr(123.456_dp) == '123.456')
call test_inflate_fixed()
call check_true('xxh64 empty', xxh64([integer(int8) ::]) == int(z'EF46DB3751D8E999', int64))
call check_true('xxh64 abc', xxh64(str_to_bytes('abc')) == int(z'44BC2CF5AD770999', int64))
call test_zstd_frames()
call test_brotli_streams()

! ---------------------------------------------------------------- Excel written by pandas/openpyxl
q = load_df_from_excel('px', sheet_name='prices', local_path=ref)
call same('xlsx pandas prices', q, p)
call load_df_dict_from_excel('px', got, keys, local_path=ref)
call check_true('xlsx dict sheets', size(got) == 2 .and. keys(1) == 'prices' .and. keys(2) == 'head')
call same('xlsx dict head', got(2), h)
keys = get_excel_sheet_names('px', local_path=ref)
call check_true('xlsx sheet names', size(keys) == 2)
q = load_df_from_excel('px_shared', sheet_name='prices', local_path=ref)
call same('xlsx shared strings + iso dates', q, p)

! ---------------------------------------------------------------- feather written by pyarrow
q = load_df_from_feather('px', local_path=ref)
call same('feather uncompressed', q, p)
q = load_df_from_feather('px_lz4', local_path=ref)
call same('feather lz4', q, p)
q = load_df_from_feather('px_lz4_chunks', local_path=ref)
call same('feather lz4 3 batches', q, p)
q = load_df_from_feather('px_ns', local_path=ref)
call same('feather timestamp[ns]', q, p)
q = load_df_from_feather('px_zstd', local_path=ref)
call same('feather zstd', q, p)
big = load_df_from_feather('big', local_path=ref)
call check_true('feather big shape', size(big%dates) == 20000 .and. size(big%x, 2) == 6)
q = load_df_from_feather('big_zstd', local_path=ref)
call same('feather big zstd level 1', q, big)
q = load_df_from_feather('big_zstd9', local_path=ref)
call same('feather big zstd level 9', q, big)
q = load_df_from_feather('big_zstd19', local_path=ref)
call same('feather big zstd level 19, 3 batches', q, big)

! ---------------------------------------------------------------- parquet written by pyarrow
q = load_df_from_parquet('px', local_path=ref)
call same('parquet dictionary', q, p)
q = load_df_from_parquet('px_plain', local_path=ref)
call same('parquet plain', q, p)
q = load_df_from_parquet('px_snappy', local_path=ref)
call same('parquet snappy', q, p)
q = load_df_from_parquet('px_gzip', local_path=ref)
call same('parquet gzip 3 row groups', q, p)
q = load_df_from_parquet('px_v2', local_path=ref)
call same('parquet data page v2', q, p)
q = load_df_from_parquet('px_ns', local_path=ref)
call same('parquet timestamp[ns]', q, p)
q = load_df_from_parquet('px_zstd', local_path=ref)
call same('parquet zstd', q, p)
q = load_df_from_parquet('px_lz4', local_path=ref)
call same('parquet lz4 (hadoop)', q, p)
q = load_df_from_parquet('big_zstd', local_path=ref)
call same('parquet big zstd dictionary', q, big)
q = load_df_from_parquet('big_zstd19', local_path=ref)
call same('parquet big zstd level 19 plain', q, big)
q = load_df_from_parquet('big_zstd_v2', local_path=ref)
call same('parquet big zstd level -5 page v2', q, big)
q = load_df_from_parquet('px_brotli', local_path=ref)
call same('parquet brotli', q, p)
q = load_df_from_parquet('big_brotli', local_path=ref)
call same('parquet big brotli dictionary, 16 KB pages', q, big)
q = load_df_from_parquet('big_brotli1', local_path=ref)
call same('parquet big brotli level 1 plain, 8 KB pages', q, big)
q = load_df_from_parquet('big_brotli11', local_path=ref)
call same('parquet big brotli level 11, 3 row groups', q, big)
q = load_df_from_parquet('big_brotli_v2', local_path=ref)
call same('parquet big brotli level 5 page v2', q, big)
q = load_df_from_parquet('big_lz4', local_path=ref)
call same('parquet big lz4 (hadoop)', q, big)

! ---------------------------------------------------------------- SQL dumped by sqlite3
eng = sql_engine(script=ref//'/px_sqlite.sql')
call load_df_dict_from_sql(eng, 'px', ['prices', 'head  '], got)
call same('sql sqlite dump prices', got(1), p)
call same('sql sqlite dump head', got(2), h)
call load_df_dict_from_sql(eng, 'px', ['head'], got, columns=['SPY', 'EEM'])
call check_true('sql columns', size(got(1)%names) == 2 .and. got(1)%names(2) == 'EEM')
call check_close_arr('sql columns values', got(1)%x(:, 2), h%x(:, 5), 0.0_dp)

! ---------------------------------------------------------------- Fortran round trips
small = ts_new(p%dates(1:5), p%x(1:5, 1:2), [character(len=64) :: 'A&B <x>', 'q"t'])
small%x(2, 1) = nan()
d(1) = p
d(2) = h
! Excel
path = save_df_to_excel([p], 'px_f', local_path=out, sheet_names=['prices'])
call check_true('xlsx path', path == out//'/px_f.xlsx')
q = load_df_from_excel('px_f', 'prices', local_path=out)
call same('xlsx roundtrip', q, p)
path = save_df_dict_to_excel(d, ['prices', 'head  '], 'px_fdict', local_path=out)
call load_df_dict_from_excel('px_fdict', got, keys, local_path=out)
call same('xlsx dict roundtrip 1', got(1), p)
call same('xlsx dict roundtrip 2', got(2), h)
path = save_df_to_excel([small], 'px_fdict', local_path=out, mode='a', sheet_names=['bad/name:*'])
path = save_df_to_excel([small], 'px_fdict', local_path=out, mode='a', sheet_names=['head'])
call load_df_dict_from_excel('px_fdict', got, keys, local_path=out)
call check_true('xlsx append sheets', size(got) == 3 .and. keys(3) == 'bad_name__')
call same('xlsx append replaced', got(2), small)
call same('xlsx escaped names', got(3), small)
path = save_df_to_excel([small, h], 'px_fdef', local_path=out)
keys = get_excel_sheet_names('px_fdef', local_path=out)
call check_true('xlsx default sheet names', keys(1) == 'Sheet 1' .and. keys(2) == 'Sheet 2')
! feather
call save_df_to_feather(p, 'px_f', local_path=out)
q = load_df_from_feather('px_f', local_path=out)
call same('feather roundtrip', q, p)
call save_df_dict_to_feather(d, ['prices', 'head  '], 'px_fd', local_path=out)
call load_df_dict_from_feather(['prices', 'head  ', 'none  '], got, found, 'px_fd', local_path=out)
call check_true('feather dict found', found(1) .and. found(2) .and. .not. found(3))
call same('feather dict 2', got(2), h)
a1 = h
a1%dates = p%dates(1:60)
a1%x = p%x(1:60, :)
a2 = h
a2%dates = p%dates(41:100)
a2%x = p%x(41:100, :) + 1
call execute_command_line('rm -f '//out//'/px_fapp.feather', wait=.true.)
q = append_df_to_feather(a1, 'px_fapp', local_path=out)
q = append_df_to_feather(a2, 'px_fapp', local_path=out, keep=KEEP_FIRST)
q = load_df_from_feather('px_fapp', local_path=out)
call check_true('feather append rows', size(q%dates) == 100 .and. all(q%dates == h%dates))
call check_close_arr('feather append keep first', q%x(41:60, 1), p%x(41:60, 1), 0.0_dp)
call check_close_arr('feather append new rows', q%x(61:100, 1), p%x(61:100, 1) + 1, 0.0_dp)
q = append_df_to_feather(a2, 'px_fapp', local_path=out, keep=KEEP_LAST)
call check_close_arr('feather append keep last', q%x(41:60, 1), p%x(41:60, 1) + 1, 0.0_dp)
call save_df_to_feather(small, 'px_fsmall', local_path=out)
q = load_df_from_feather('px_fsmall', local_path=out)
call same('feather names and nulls', q, small)
call save_df_to_feather(p, 'px_fzstd', local_path=out, compression='zstd')
q = load_df_from_feather('px_fzstd', local_path=out)
call same('feather zstd roundtrip', q, p)
call save_df_to_feather(big, 'big_fzstd', local_path=out, compression='zstd')
q = load_df_from_feather('big_fzstd', local_path=out)
call same('feather big zstd roundtrip', q, big)
! parquet
call save_df_to_parquet(p, 'px_f', local_path=out)
q = load_df_from_parquet('px_f', local_path=out)
call same('parquet roundtrip', q, p)
call save_df_dict_to_parquet(d, ['prices', 'head  '], 'px_fd', local_path=out)
call load_df_dict_from_parquet(['prices', 'head  '], got, found, 'px_fd', local_path=out)
call same('parquet dict 2', got(2), h)
call save_df_to_parquet(small, 'px_fsmall', local_path=out)
q = load_df_from_parquet('px_fsmall', local_path=out)
call same('parquet names and nulls', q, small)
call save_df_to_parquet(p, 'px_fzstd', local_path=out, compression='zstd')
q = load_df_from_parquet('px_fzstd', local_path=out)
call same('parquet zstd roundtrip', q, p)
call save_df_to_parquet(big, 'big_fzstd', local_path=out, compression='zstd')
q = load_df_from_parquet('big_fzstd', local_path=out)
call same('parquet big zstd roundtrip', q, big)
! SQL script
call execute_command_line('rm -f '//out//'/px_f.sql', wait=.true.)
eng = sql_engine(script=out//'/px_f.sql')
call save_df_dict_to_sql(eng, 'px', d, ['prices', 'head  '])
call load_df_dict_from_sql(eng, 'px', ['prices', 'head  '], got)
call same('sql roundtrip prices', got(1), p)
call same('sql roundtrip head', got(2), h)
a1 = h
a1%dates = h%dates(1:5)
a1%x = h%x(1:5, :)
call save_df_dict_to_sql(eng, 'px', [a1], ['head'], if_exists='append')
call load_df_dict_from_sql(eng, 'px', ['head'], got)
call check_true('sql append rows', size(got(1)%dates) == 105)
call save_df_dict_to_sql(eng, 'px', [h], ['head'], if_exists='replace')
call load_df_dict_from_sql(eng, 'px', ['head'], got)
call same('sql replace', got(1), h)
call save_df_dict_to_sql(eng, 'px', [a1], ['head'], if_exists='truncate-append')
call load_df_dict_from_sql(eng, 'px', ['head'], got)
call same('sql truncate-append', got(1), a1)
call save_df_dict_to_sql(eng, 'px', [small], ['small'])
call load_df_dict_from_sql(eng, 'px', ['small'], got, drop_sql_index=.false.)
call check_true('sql keep index column', got(1)%names(1) == 'index' .and. got(1)%x(5, 1) == 4)
call load_df_dict_from_sql(eng, 'px', ['small'], got)
call same('sql quoted names and nulls', got(1), small)
! a real SQLite database through the sqlite3 shell: the official tool when on PATH (or named by
! QIS_SQLITE3), else the emulator python/sqlite3_cli.py on Python's sqlite3 module
if (.not. sqlite_available()) then
   call set_sqlite3_command('python python/sqlite3_cli.py')
   if (.not. sqlite_available()) call set_sqlite3_command('')
end if
if (sqlite_available()) then
   write (*, '(a)') 'SQLite database test with the shell command: '//sqlite3_command()
   call execute_command_line('rm -f '//out//'/px_db.sqlite '//out//'/px_db.sqlite.sql', wait=.true.)
   eng = sql_engine(script=out//'/px_db.sqlite.sql', sqlite_db=out//'/px_db.sqlite')
   call save_df_dict_to_sql(eng, 'px', d, ['prices', 'head  '])
   call load_df_dict_from_sql(eng, 'px', ['prices', 'head  '], got)
   call same('sqlite3 db prices', got(1), p)
   call same('sqlite3 db head', got(2), h)
   call save_df_dict_to_sql(eng, 'px', [a1], ['head'], if_exists='append')
   call load_df_dict_from_sql(eng, 'px', ['head'], got)
   call check_true('sqlite3 db append rows', size(got(1)%dates) == 105)
   call save_df_dict_to_sql(eng, 'px', [h], ['head'], if_exists='replace')
   call load_df_dict_from_sql(eng, 'px', ['head'], got, columns=['SPY', 'EEM'])
   call check_true('sqlite3 db columns', size(got(1)%names) == 2 .and. got(1)%names(2) == 'EEM')
   call check_close_arr('sqlite3 db replace + columns', got(1)%x(:, 2), h%x(:, 5), 0.0_dp)
   call save_df_dict_to_sql(eng, 'px', [small], ['small'])
   call load_df_dict_from_sql(eng, 'px', ['small'], got)
   call same('sqlite3 db quoted names and nulls', got(1), small)
   call set_sqlite3_command('')
else
   write (*, '(a)') 'neither sqlite3 nor python on PATH: SQLite database test skipped'
end if
write (*, '(a)') 'Fortran-written files are in '//out//'/; check them with: python python/check_storage.py'
call report('test_storage')

contains

subroutine same(name, a, b)
! identical dates, names and values (NaN where NaN)
character(len=*), intent(in) :: name
type(tseries), intent(in) :: a, b
integer :: j
if (size(a%dates) /= size(b%dates) .or. size(a%x, 2) /= size(b%x, 2)) then
   call check_true(name//' shape', .false.)
   write (*, '(a,4i8)') '   shapes: ', size(a%dates), size(a%x, 2), size(b%dates), size(b%x, 2)
   return
end if
call check_true(name//' dates', all(a%dates == b%dates))
call check_true(name//' names', all(a%names == b%names))
do j = 1, size(a%x, 2)
   call check_close_arr(name//' '//trim(b%names(j)), a%x(:, j), b%x(:, j), 0.0_dp)
end do
end subroutine same

subroutine test_zstd_frames()
! frames written by pyarrow's zstd codec (levels -5 .. 22; data/ref/storage/zstd_manifest.txt)
! decompressed byte-exactly; the originals compressed by zstd_compress (raw / RLE blocks with a
! checksum) and decompressed again, and left in storage_out/ for check_storage.py
character(len=128) :: zf, bf
integer(int8), allocatable :: z(:), o(:)
type(byte_buffer) :: dec, enc
logical :: ok
integer :: iu, ios, nf
nf = 0
open (newunit=iu, file=ref//'/zstd_manifest.txt', status='old', action='read')
do
   read (iu, *, iostat=ios) zf, bf
   if (ios /= 0) exit
   nf = nf + 1
   call read_file_bytes(ref//'/'//trim(zf), z, ok)
   call read_file_bytes(ref//'/'//trim(bf), o, ok)
   dec%n = 0
   call zstd_decompress(z, dec, ok)
   if (ok) ok = dec%n == size(o)
   if (ok) ok = all(dec%b(1:dec%n) == o)
   call check_true('zstd '//trim(zf), ok)
   if (index(zf, '_3.zst') == 0) cycle
   enc%n = 0
   call zstd_compress(o, enc, checksum=.true.)
   dec%n = 0
   call zstd_decompress(enc%b(1:enc%n), dec, ok)
   if (ok) ok = dec%n == size(o)
   if (ok) ok = all(dec%b(1:dec%n) == o)
   call check_true('zstd writer roundtrip '//trim(bf), ok)
   call write_file_bytes(out//'/f_'//trim(bf)//'.zst', enc%b(1:enc%n))
end do
close (iu)
call check_true('zstd frames tested', nf >= 30)
! a corrupted checksum is detected
o = str_to_bytes('checksum test')
enc%n = 0
call zstd_compress(o, enc, checksum=.true.)
enc%b(enc%n) = not(enc%b(enc%n))
dec%n = 0
call zstd_decompress(enc%b(1:enc%n), dec, ok)
call check_true('zstd bad checksum rejected', .not. ok)
end subroutine test_zstd_frames

subroutine test_brotli_streams()
! brotli streams of python's brotli module (qualities 0 .. 11, text / font modes, windows
! 2**10 .. 2**24; data/ref/storage/brotli_manifest.txt) decompressed byte-exactly; the text-like
! inputs make static dictionary references with many of the 121 transforms; truncated and
! corrupted streams are rejected, and a missing dictionary file is reported
character(len=128) :: bf, of
integer(int8), allocatable :: z(:), o(:)
type(byte_buffer) :: dec
character(len=:), allocatable :: msg, path
logical :: ok
integer :: iu, ios, nf, nrefs, ntr, nfail
character(len=16) :: buf
nf = 0
nfail = 0
call brotli_dictionary_stats(nrefs, ntr, reset=.true.)
open (newunit=iu, file=ref//'/brotli_manifest.txt', status='old', action='read')
do
   read (iu, *, iostat=ios) bf, of
   if (ios /= 0) exit
   nf = nf + 1
   call read_file_bytes(ref//'/'//trim(bf), z, ok)
   call read_file_bytes(ref//'/'//trim(of), o, ok)
   dec%n = 0
   call brotli_decompress(z, dec, ok, msg)
   if (ok) ok = dec%n == size(o)
   if (ok) ok = all(dec%b(1:dec%n) == o)
   if (.not. ok) then
      nfail = nfail + 1
      print '(a)', '   brotli failed: '//trim(bf)//' '//msg
   end if
end do
close (iu)
call check_true('brotli streams decompressed byte-exactly', nf >= 120 .and. nfail == 0)
call brotli_dictionary_stats(nrefs, ntr)
write (buf, '(i0,a,i0)') nrefs, '/', ntr
print '(a)', '   brotli: '//int_to_str(nf)//' streams, static dictionary references / transforms used: '//trim(buf)
call check_true('brotli static dictionary references', nrefs > 1000)
call check_true('brotli transforms exercised (at least 100 of 121)', ntr >= 100)
! truncated and corrupted streams are rejected
call read_file_bytes(ref//'/brotli_english_q11.br', z, ok)
dec%n = 0
call brotli_decompress(z(1:size(z)/2), dec, ok)
call check_true('brotli truncated stream rejected', .not. ok)
z(size(z)/3) = not(z(size(z)/3))
z(size(z)/3 + 7) = not(z(size(z)/3 + 7))
call read_file_bytes(ref//'/brotli_english.bin', o, ok)
dec%n = 0
call brotli_decompress(z, dec, ok)
if (ok) ok = dec%n == size(o)
if (ok) ok = all(dec%b(1:dec%n) == o)
call check_true('brotli corrupted stream not accepted as the original', .not. ok)
! a missing dictionary file: an error message naming QIS_BROTLI_DICT
path = brotli_dictionary_path()
call set_brotli_dictionary_path('no_such_dir/brotli_dictionary.bin')
call read_file_bytes(ref//'/brotli_words_q11.br', z, ok)
dec%n = 0
call brotli_decompress(z, dec, ok, msg)
call check_true('brotli missing dictionary reported', .not. ok .and. index(msg, 'QIS_BROTLI_DICT') > 0)
call set_brotli_dictionary_path(path)
dec%n = 0
call brotli_decompress(z, dec, ok)
call check_true('brotli dictionary path restored', ok)
end subroutine test_brotli_streams

function int_to_str(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: b
write (b, '(i0)') i
s = trim(b)
end function int_to_str

subroutine test_inflate_fixed()
! zlib.compress(b'hello hello hello hello', 9)[2:-4]: a fixed-Huffman block with a match
integer, parameter :: z(*) = [203, 72, 205, 201, 201, 87, 200, 64, 39, 1]
type(byte_buffer) :: o
logical :: ok
call inflate(to_byte(z), o, ok)
call check_true('inflate fixed', ok .and. o%n == 23)
if (ok .and. o%n == 23) call check_true('inflate text', all(o%b(1:23) == str_to_bytes('hello hello hello hello')))
end subroutine test_inflate_fixed

end program test_storage
