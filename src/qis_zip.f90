! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! ZIP archives for the .xlsx storage of qis/file_utils.py (save_df_to_excel, load_df_from_excel):
! a writer using the STORED method with CRC-32, and a reader of STORED and DEFLATE entries
! through the central directory. ZIP64, encryption and multi-disk archives are not supported.
module qis_zip
use qis_bytes, only: int8, int64, byte_buffer, bb_put_i16, bb_put_i32, bb_put_str, bb_put_bytes, &
   get_u16, get_u32, write_file_bytes
use qis_deflate, only: crc32, inflate
implicit none
private
public :: zip_entry, zip_writer, zip_list, zip_find, zip_extract, zip_add, zip_save

type :: zip_entry
   character(len=256) :: name = ''
   integer :: method = 0             ! 0 = stored, 8 = deflate
   integer :: csize = 0, usize = 0   ! compressed / uncompressed sizes
   integer :: offset = 0             ! local header offset
   integer(int64) :: crc = 0
end type zip_entry

type :: zip_writer
   type(byte_buffer) :: data         ! local headers and file data
   type(byte_buffer) :: central      ! central directory records
   integer :: count = 0
end type zip_writer

contains

subroutine zip_list(b, entries, ok)
! entries of the central directory of the archive bytes b(0:)
integer(int8), intent(in) :: b(0:)
type(zip_entry), allocatable, intent(out) :: entries(:)
logical, intent(out) :: ok
integer :: p, eocd, n, k, cd, nlen, xlen, clen
ok = .false.
allocate (entries(0))
eocd = -1
do p = size(b) - 22, max(0, size(b) - 22 - 65535), -1
   if (get_u32(b, p) == int(z'06054b50', int64)) then
      eocd = p
      exit
   end if
end do
if (eocd < 0) return
n = get_u16(b, eocd + 10)
cd = int(get_u32(b, eocd + 16))
deallocate (entries)
allocate (entries(n))
p = cd
do k = 1, n
   if (get_u32(b, p) /= int(z'02014b50', int64)) return
   entries(k)%method = get_u16(b, p + 10)
   entries(k)%crc = get_u32(b, p + 16)
   entries(k)%csize = int(get_u32(b, p + 20))
   entries(k)%usize = int(get_u32(b, p + 24))
   nlen = get_u16(b, p + 28)
   xlen = get_u16(b, p + 30)
   clen = get_u16(b, p + 32)
   entries(k)%offset = int(get_u32(b, p + 42))
   entries(k)%name = chars(b(p + 46:p + 45 + nlen))
   p = p + 46 + nlen + xlen + clen
end do
ok = .true.
contains
function chars(v) result(s)
   integer(int8), intent(in) :: v(:)
   character(len=size(v)) :: s
   integer :: i
   do i = 1, size(v)
      s(i:i) = achar(iand(int(v(i)), 255))
   end do
end function chars
end subroutine zip_list

integer function zip_find(entries, name)
! index of the entry called name (case-sensitive), 0 when absent
type(zip_entry), intent(in) :: entries(:)
character(len=*), intent(in) :: name
integer :: k
zip_find = 0
do k = 1, size(entries)
   if (trim(entries(k)%name) == trim(name)) then
      zip_find = k
      return
   end if
end do
end function zip_find

subroutine zip_extract(b, e, out, ok)
! uncompressed bytes of entry e (stored or deflate), checked against its CRC-32
integer(int8), intent(in) :: b(0:)
type(zip_entry), intent(in) :: e
integer(int8), allocatable, intent(out) :: out(:)
logical, intent(out) :: ok
type(byte_buffer) :: bb
integer :: p
ok = .false.
p = e%offset
if (get_u32(b, p) /= int(z'04034b50', int64)) then
   allocate (out(0))
   return
end if
p = p + 30 + get_u16(b, p + 26) + get_u16(b, p + 28)
select case (e%method)
case (0)
   out = b(p:p + e%csize - 1)
   ok = .true.
case (8)
   allocate (bb%b(max(e%usize, 16)))
   bb%n = 0
   call inflate(b(p:p + e%csize - 1), bb, ok)
   out = bb%b(1:bb%n)
case default
   allocate (out(0))
   return
end select
if (ok) ok = size(out) == e%usize .and. crc32(out) == e%crc
end subroutine zip_extract

subroutine zip_add(zw, name, content)
! append a STORED entry
type(zip_writer), intent(inout) :: zw
character(len=*), intent(in) :: name
integer(int8), intent(in) :: content(:)
integer(int64) :: crc
integer :: offset, dtime, ddate
call dos_now(dtime, ddate)
crc = crc32(content)
offset = zw%data%n
call bb_put_i32(zw%data, int(z'04034b50', int64))
call bb_put_i16(zw%data, 20)          ! version needed
call bb_put_i16(zw%data, 0)           ! flags
call bb_put_i16(zw%data, 0)           ! method: stored
call bb_put_i16(zw%data, dtime)
call bb_put_i16(zw%data, ddate)
call bb_put_i32(zw%data, crc)
call bb_put_i32(zw%data, int(size(content), int64))
call bb_put_i32(zw%data, int(size(content), int64))
call bb_put_i16(zw%data, len(name))
call bb_put_i16(zw%data, 0)
call bb_put_str(zw%data, name)
call bb_put_bytes(zw%data, content)
call bb_put_i32(zw%central, int(z'02014b50', int64))
call bb_put_i16(zw%central, 20)       ! version made by
call bb_put_i16(zw%central, 20)       ! version needed
call bb_put_i16(zw%central, 0)
call bb_put_i16(zw%central, 0)
call bb_put_i16(zw%central, dtime)
call bb_put_i16(zw%central, ddate)
call bb_put_i32(zw%central, crc)
call bb_put_i32(zw%central, int(size(content), int64))
call bb_put_i32(zw%central, int(size(content), int64))
call bb_put_i16(zw%central, len(name))
call bb_put_i16(zw%central, 0)        ! extra length
call bb_put_i16(zw%central, 0)        ! comment length
call bb_put_i16(zw%central, 0)        ! disk number
call bb_put_i16(zw%central, 0)        ! internal attributes
call bb_put_i32(zw%central, 0_int64)  ! external attributes
call bb_put_i32(zw%central, int(offset, int64))
call bb_put_str(zw%central, name)
zw%count = zw%count + 1
end subroutine zip_add

subroutine zip_save(zw, path)
! write the archive: entries, central directory and end-of-central-directory record
type(zip_writer), intent(inout) :: zw
character(len=*), intent(in) :: path
integer :: cd_offset, cd_size
cd_offset = zw%data%n
cd_size = zw%central%n
call bb_put_bytes(zw%data, zw%central%b(1:zw%central%n))
call bb_put_i32(zw%data, int(z'06054b50', int64))
call bb_put_i16(zw%data, 0)
call bb_put_i16(zw%data, 0)
call bb_put_i16(zw%data, zw%count)
call bb_put_i16(zw%data, zw%count)
call bb_put_i32(zw%data, int(cd_size, int64))
call bb_put_i32(zw%data, int(cd_offset, int64))
call bb_put_i16(zw%data, 0)
call write_file_bytes(path, zw%data%b(1:zw%data%n))
end subroutine zip_save

subroutine dos_now(dtime, ddate)
integer, intent(out) :: dtime, ddate
integer :: v(8)
call date_and_time(values=v)
dtime = v(5)*2048 + v(6)*32 + v(7)/2
ddate = max(v(1) - 1980, 0)*512 + v(2)*32 + v(3)
end subroutine dos_now

end module qis_zip
