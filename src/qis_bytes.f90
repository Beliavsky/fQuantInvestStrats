! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Byte-level helpers behind the binary storage formats of qis/file_utils.py (xlsx = zip of XML,
! feather = Arrow IPC, parquet): a growable byte buffer with little-endian writers, little-endian
! readers on 0-based byte arrays, whole-file stream input/output and the shortest round-trip
! decimal text of a double (Python repr), used for the text formats (xlsx XML, SQL scripts).
! Little-endian hardware is assumed (x86-64, ARM64).
module qis_bytes
use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64, real32, real64
implicit none
private
public :: int8, int16, int32, int64, real32, real64, byte_buffer, bb_put_u8, bb_put_i16, &
   bb_put_i32, bb_put_i64, bb_put_f64, bb_put_bytes, bb_put_str, bb_align, bb_patch_i32, &
   bb_reserve, get_u8, get_u16, get_i32, get_u32, get_i64, get_f64, get_f32, to_byte, &
   read_file_bytes, write_file_bytes, bytes_to_str, str_to_bytes, real_repr, put_varint, &
   get_varint, int_str

type :: byte_buffer
   integer(int8), allocatable :: b(:)   ! byte at 0-based position p is b(p + 1)
   integer :: n = 0                     ! bytes in use
end type byte_buffer

contains

pure elemental function to_byte(i) result(b)
! low 8 bits of i as a (signed) byte
integer, intent(in) :: i
integer(int8) :: b
integer :: u
u = iand(i, 255)
if (u > 127) u = u - 256
b = int(u, int8)
end function to_byte

subroutine bb_reserve(bb, extra)
type(byte_buffer), intent(inout) :: bb
integer, intent(in) :: extra
integer(int8), allocatable :: tmp(:)
integer :: cap
if (.not. allocated(bb%b)) then
   allocate (bb%b(max(1024, extra)))
   bb%n = 0
   return
end if
if (bb%n + extra <= size(bb%b)) return
cap = max(2*size(bb%b), bb%n + extra)
allocate (tmp(cap))
tmp(1:bb%n) = bb%b(1:bb%n)
call move_alloc(tmp, bb%b)
end subroutine bb_reserve

subroutine bb_put_u8(bb, v)
type(byte_buffer), intent(inout) :: bb
integer, intent(in) :: v
call bb_reserve(bb, 1)
bb%n = bb%n + 1
bb%b(bb%n) = to_byte(v)
end subroutine bb_put_u8

subroutine bb_put_bytes(bb, v)
type(byte_buffer), intent(inout) :: bb
integer(int8), intent(in) :: v(:)
call bb_reserve(bb, size(v))
bb%b(bb%n + 1:bb%n + size(v)) = v
bb%n = bb%n + size(v)
end subroutine bb_put_bytes

subroutine bb_put_i16(bb, v)
type(byte_buffer), intent(inout) :: bb
integer, intent(in) :: v
call bb_put_u8(bb, v)
call bb_put_u8(bb, ishft(v, -8))
end subroutine bb_put_i16

subroutine bb_put_i32(bb, v)
type(byte_buffer), intent(inout) :: bb
integer(int64), intent(in) :: v      ! low 32 bits are written (signed or unsigned values)
integer :: k
call bb_reserve(bb, 4)
do k = 0, 3
   bb%b(bb%n + 1 + k) = to_byte(int(iand(shifta(v, 8*k), 255_int64)))
end do
bb%n = bb%n + 4
end subroutine bb_put_i32

subroutine bb_put_i64(bb, v)
type(byte_buffer), intent(inout) :: bb
integer(int64), intent(in) :: v
call bb_put_bytes(bb, transfer(v, [0_int8]))
end subroutine bb_put_i64

subroutine bb_put_f64(bb, v)
type(byte_buffer), intent(inout) :: bb
real(real64), intent(in) :: v
call bb_put_bytes(bb, transfer(v, [0_int8]))
end subroutine bb_put_f64

subroutine bb_put_str(bb, s)
type(byte_buffer), intent(inout) :: bb
character(len=*), intent(in) :: s
integer :: i
call bb_reserve(bb, len(s))
do i = 1, len(s)
   bb%b(bb%n + i) = to_byte(iachar(s(i:i)))
end do
bb%n = bb%n + len(s)
end subroutine bb_put_str

subroutine bb_align(bb, a)
! pad with zero bytes until the length is a multiple of a
type(byte_buffer), intent(inout) :: bb
integer, intent(in) :: a
do while (mod(bb%n, a) /= 0)
   call bb_put_u8(bb, 0)
end do
end subroutine bb_align

subroutine bb_patch_i32(bb, pos, v)
! overwrite the 4 bytes at 0-based position pos
type(byte_buffer), intent(inout) :: bb
integer, intent(in) :: pos
integer(int64), intent(in) :: v
integer :: k
do k = 0, 3
   bb%b(pos + 1 + k) = to_byte(int(iand(shifta(v, 8*k), 255_int64)))
end do
end subroutine bb_patch_i32

subroutine put_varint(bb, v)
! unsigned LEB128 varint (protobuf / thrift compact)
type(byte_buffer), intent(inout) :: bb
integer(int64), intent(in) :: v
integer(int64) :: u
u = v
do
   if (iand(u, not(127_int64)) == 0) then
      call bb_put_u8(bb, int(u))
      exit
   end if
   call bb_put_u8(bb, int(ior(iand(u, 127_int64), 128_int64)))
   u = shiftr(u, 7)
end do
end subroutine put_varint

integer(int64) function get_varint(b, pos) result(v)
! read an unsigned LEB128 varint at 0-based pos, advancing pos
integer(int8), intent(in) :: b(0:)
integer, intent(inout) :: pos
integer :: sh, c
v = 0
sh = 0
do
   c = iand(int(b(pos)), 255)
   pos = pos + 1
   v = ior(v, shiftl(int(iand(c, 127), int64), sh))
   if (c < 128) exit
   sh = sh + 7
end do
end function get_varint

pure integer function get_u8(b, p)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p
get_u8 = iand(int(b(p)), 255)
end function get_u8

pure integer function get_u16(b, p)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p
get_u16 = iand(int(b(p)), 255) + 256*iand(int(b(p + 1)), 255)
end function get_u16

pure integer function get_i32(b, p)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p
get_i32 = transfer(b(p:p + 3), 0_int32)
end function get_i32

pure integer(int64) function get_u32(b, p)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p
get_u32 = iand(int(transfer(b(p:p + 3), 0_int32), int64), 4294967295_int64)
end function get_u32

pure integer(int64) function get_i64(b, p)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p
get_i64 = transfer(b(p:p + 7), 0_int64)
end function get_i64

pure real(real64) function get_f64(b, p)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p
get_f64 = transfer(b(p:p + 7), 0.0_real64)
end function get_f64

pure real(real64) function get_f32(b, p)
integer(int8), intent(in) :: b(0:)
integer, intent(in) :: p
get_f32 = real(transfer(b(p:p + 3), 0.0_real32), real64)
end function get_f32

subroutine read_file_bytes(path, bytes, ok)
! whole file as bytes; ok = .false. when it cannot be opened
character(len=*), intent(in) :: path
integer(int8), allocatable, intent(out) :: bytes(:)
logical, intent(out) :: ok
integer :: iu, ios, sz
ok = .false.
open (newunit=iu, file=path, access='stream', form='unformatted', status='old', &
   action='read', iostat=ios)
if (ios /= 0) then
   allocate (bytes(0))
   return
end if
inquire (unit=iu, size=sz)
allocate (bytes(max(sz, 0)))
if (sz > 0) read (iu, iostat=ios) bytes
close (iu)
ok = ios == 0
end subroutine read_file_bytes

subroutine write_file_bytes(path, bytes)
character(len=*), intent(in) :: path
integer(int8), intent(in) :: bytes(:)
integer :: iu, ios
open (newunit=iu, file=path, access='stream', form='unformatted', status='replace', &
   action='write', iostat=ios)
if (ios /= 0) then
   write (*, "('qis error: cannot write ',a)") trim(path)
   error stop 1
end if
write (iu) bytes
close (iu)
end subroutine write_file_bytes

function bytes_to_str(b) result(s)
integer(int8), intent(in) :: b(:)
character(len=:), allocatable :: s
integer :: i
allocate (character(len=size(b)) :: s)
do i = 1, size(b)
   s(i:i) = achar(iand(int(b(i)), 255))
end do
end function bytes_to_str

function str_to_bytes(s) result(b)
character(len=*), intent(in) :: s
integer(int8), allocatable :: b(:)
integer :: i
allocate (b(len(s)))
do i = 1, len(s)
   b(i) = to_byte(iachar(s(i:i)))
end do
end function str_to_bytes

function int_str(i) result(s)
integer(int64), intent(in) :: i
character(len=:), allocatable :: s
character(len=24) :: buf
write (buf, "(i0)") i
s = trim(buf)
end function int_str

function real_repr(x) result(s)
! shortest decimal text that reads back to exactly x, laid out as Python repr(float):
! positional for 1e-4 <= |x| < 1e16 (with '.0' for integral values), else d.ddde+XX;
! 'nan', 'inf', '-inf' for non-finite values
real(real64), intent(in) :: x
character(len=:), allocatable :: s
character(len=40) :: buf
character(len=20) :: fmt
character(len=:), allocatable :: digits, sgn
real(real64) :: y
integer :: d, ios, e, epos, nd
if (x /= x) then
   s = 'nan'
   return
end if
if (abs(x) > huge(x)) then
   s = merge('inf ', '-inf', x > 0)
   s = trim(s)
   return
end if
if (x == 0) then
   s = merge('-0.0', '0.0 ', sign(1.0_real64, x) < 0)
   s = trim(s)
   return
end if
do d = 1, 17
   write (fmt, "('(es30.',i0,'e3)')") d - 1
   write (buf, fmt) x
   read (buf, *, iostat=ios) y
   if (ios == 0 .and. y == x) exit
end do
buf = adjustl(buf)
sgn = ''
if (buf(1:1) == '-') then
   sgn = '-'
   buf = buf(2:)
end if
epos = index(buf, 'E')
read (buf(epos + 1:), *) e
if (d == 1) then
   digits = buf(1:1)
else
   digits = buf(1:1)//buf(3:epos - 1)
end if
nd = len(digits)
do while (nd > 1 .and. digits(nd:nd) == '0')
   nd = nd - 1
end do
digits = digits(1:nd)
if (e >= -4 .and. e < 16) then
   if (e >= 0) then
      if (nd <= e + 1) then
         s = sgn//digits//repeat('0', e + 1 - nd)//'.0'
      else
         s = sgn//digits(1:e + 1)//'.'//digits(e + 2:)
      end if
   else
      s = sgn//'0.'//repeat('0', -e - 1)//digits
   end if
else
   if (nd == 1) then
      s = sgn//digits
   else
      s = sgn//digits(1:1)//'.'//digits(2:)
   end if
   write (buf, "(i2.2)") abs(e)
   if (abs(e) >= 100) write (buf, "(i3)") abs(e)
   s = s//'e'//merge('-', '+', e < 0)//trim(buf)
end if
end function real_repr

end module qis_bytes
