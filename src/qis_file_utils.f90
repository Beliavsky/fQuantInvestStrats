! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the CSV and path parts of qis/file_utils.py and qis/local_path.py: file-name
! construction, saving / loading / updating dated panels and dictionaries of panels as CSV,
! and the flat settings.yaml lookup of RESOURCE_PATH / OUTPUT_PATH.
! The Excel, feather and parquet functions of file_utils.py and qis/sql_engine.py are in
! qis_storage.
module qis_file_utils
use qis_kinds, only: qis_error, qis_warn
use qis_timeseries, only: tseries, read_csv, write_csv
implicit none
private
public :: join_file_name_parts, get_local_file_path, save_df_to_csv, load_df_from_csv, &
   update_df_in_csv, save_df_dict_to_csv, load_df_dict_from_csv, get_setting, &
   get_resource_path, get_output_path, file_exists, KEEP_NONE, KEEP_FIRST, KEEP_LAST

integer, parameter :: KEEP_NONE = 0, KEEP_FIRST = 1, KEEP_LAST = 2

contains

function join_file_name_parts(parts) result(s)
! join_file_name_parts: parts joined by '_'
character(len=*), intent(in) :: parts(:)
character(len=:), allocatable :: s
integer :: i
s = trim(parts(1))
do i = 2, size(parts)
   s = s//'_'//trim(parts(i))
end do
end function join_file_name_parts

function path_join(a, b) result(s)
character(len=*), intent(in) :: a, b
character(len=:), allocatable :: s
if (len_trim(a) == 0) then
   s = trim(b)
else if (a(len_trim(a):len_trim(a)) == '/' .or. a(len_trim(a):len_trim(a)) == '\') then
   s = trim(a)//trim(b)
else
   s = trim(a)//'/'//trim(b)
end if
end function path_join

function get_local_file_path(file_name, extension, local_path, folder_name, key) result(path)
! get_local_file_path: local_path[/folder_name]/file_name[_key][extension]
character(len=*), intent(in), optional :: file_name, extension, local_path, folder_name, key
character(len=:), allocatable :: path, lp, fn
lp = ''
if (present(local_path)) lp = trim(local_path)
if (present(folder_name)) lp = path_join(lp, folder_name)
fn = ''
if (present(file_name)) then
   fn = trim(file_name)
   if (present(key)) fn = fn//'_'//trim(key)   ! join_file_name_parts([file_name, key])
else if (present(key)) then
   fn = trim(key)
end if
if (len(fn) == 0) then
   path = lp
   return
end if
if (present(extension)) fn = fn//trim(extension)
path = path_join(lp, fn)
end function get_local_file_path

logical function file_exists(path)
character(len=*), intent(in) :: path
inquire (file=path, exist=file_exists)
end function file_exists

subroutine save_df_to_csv(df, file_name, folder_name, key, local_path)
! save_df_to_csv
type(tseries), intent(in) :: df
character(len=*), intent(in), optional :: file_name, folder_name, key, local_path
call write_csv(df, get_local_file_path(file_name, '.csv', local_path, folder_name, key))
end subroutine save_df_to_csv

function load_df_from_csv(file_name, local_path, folder_name, key, drop_duplicated) result(df)
! load_df_from_csv: date-indexed panel; drop_duplicated keeps the first row of a repeated date
character(len=*), intent(in), optional :: file_name, local_path, folder_name, key
logical, intent(in), optional :: drop_duplicated
type(tseries) :: df
character(len=:), allocatable :: path
path = get_local_file_path(file_name, '.csv', local_path, folder_name, key)
if (.not. file_exists(path)) call qis_error('not found file_path='//path)
df = read_csv(path)
if (present(drop_duplicated)) then
   if (drop_duplicated) df = drop_duplicate_dates(df, KEEP_FIRST)
end if
end function load_df_from_csv

function drop_duplicate_dates(df, keep) result(out)
! keep the first or last row of each repeated date (pandas index.duplicated)
type(tseries), intent(in) :: df
integer, intent(in) :: keep
type(tseries) :: out
logical :: mask(size(df%dates))
integer :: i, j
mask = .true.
do i = 1, size(df%dates)
   do j = 1, size(df%dates)
      if (j == i .or. df%dates(j) /= df%dates(i)) cycle
      if (keep == KEEP_FIRST .and. j < i) mask(i) = .false.
      if (keep == KEEP_LAST .and. j > i) mask(i) = .false.
   end do
end do
out%names = df%names
out%dates = pack(df%dates, mask)
allocate (out%x(size(out%dates), size(df%x, 2)))
do j = 1, size(df%x, 2)
   out%x(:, j) = pack(df%x(:, j), mask)
end do
end function drop_duplicate_dates

subroutine update_df_in_csv(df, file_name, folder_name, key, local_path, keep)
! update_df_in_csv: append df to the stored panel (same columns), optionally dropping
! duplicated dates with keep = KEEP_FIRST / KEEP_LAST
type(tseries), intent(in) :: df
character(len=*), intent(in), optional :: file_name, folder_name, key, local_path
integer, intent(in), optional :: keep
type(tseries) :: old, new
character(len=:), allocatable :: path
path = get_local_file_path(file_name, '.csv', local_path, folder_name, key)
if (file_exists(path)) then
   old = read_csv(path)
   if (size(old%x, 2) /= size(df%x, 2)) call qis_error('update_df_in_csv: column mismatch')
   new%names = df%names
   new%dates = [old%dates, df%dates]
   allocate (new%x(size(new%dates), size(df%x, 2)))
   new%x(1:size(old%dates), :) = old%x
   new%x(size(old%dates) + 1:, :) = df%x
   if (present(keep)) then
      if (keep /= KEEP_NONE) new = drop_duplicate_dates(new, keep)
   end if
   call write_csv(new, path)
else
   call write_csv(df, path)
end if
end subroutine update_df_in_csv

subroutine save_df_dict_to_csv(datasets, keys, file_name, local_path, folder_name)
! save_df_dict_to_csv: one file per key, named file_name_key.csv
type(tseries), intent(in) :: datasets(:)
character(len=*), intent(in) :: keys(:)
character(len=*), intent(in), optional :: file_name, local_path, folder_name
integer :: k
do k = 1, size(datasets)
   call write_csv(datasets(k), get_local_file_path(file_name, '.csv', local_path, folder_name, &
      trim(keys(k))))
end do
end subroutine save_df_dict_to_csv

subroutine load_df_dict_from_csv(keys, datasets, found, file_name, local_path, folder_name, &
   force_not_found_error)
! load_df_dict_from_csv: found(k) is false when file_name_key.csv does not exist
character(len=*), intent(in) :: keys(:)
type(tseries), allocatable, intent(out) :: datasets(:)
logical, allocatable, intent(out) :: found(:)
character(len=*), intent(in), optional :: file_name, local_path, folder_name
logical, intent(in), optional :: force_not_found_error
character(len=:), allocatable :: path
logical :: force
integer :: k
force = .false.
if (present(force_not_found_error)) force = force_not_found_error
allocate (datasets(size(keys)), found(size(keys)))
do k = 1, size(keys)
   path = get_local_file_path(file_name, '.csv', local_path, folder_name, trim(keys(k)))
   found(k) = file_exists(path)
   if (found(k)) then
      datasets(k) = read_csv(path)
   else if (force) then
      call qis_error('file data '//path//' not found')
   else
      call qis_warn('file data '//path//' not found')
   end if
end do
end subroutine load_df_dict_from_csv

function get_setting(key, settings_path) result(value)
! local_path.get_paths()[key] for a flat 'KEY: value' settings.yaml; '' when absent.
! Relative *_PATH values are resolved against the folder of the settings file.
character(len=*), intent(in) :: key
character(len=*), intent(in), optional :: settings_path
character(len=:), allocatable :: value, sp, k, v, folder
character(len=2048) :: line
integer :: iu, ios, p
sp = 'settings.yaml'
if (present(settings_path)) sp = trim(settings_path)
value = ''
open (newunit=iu, file=sp, status='old', action='read', iostat=ios)
if (ios /= 0) call qis_error('settings_path YAML file does not exist: '//sp)
do
   read (iu, "(a)", iostat=ios) line
   if (ios /= 0) exit
   if (len_trim(line) == 0 .or. adjustl(line(1:1)) == '#') cycle
   p = index(line, ':')
   if (p == 0) cycle
   k = trim(adjustl(line(1:p - 1)))
   v = trim(adjustl(line(p + 1:)))
   if (len(v) >= 2) then
      if ((v(1:1) == '"' .or. v(1:1) == "'") .and. v(len(v):len(v)) == v(1:1)) v = v(2:len(v) - 1)
   end if
   if (k == trim(key)) value = v
end do
close (iu)
if (len(value) > 0 .and. len(trim(key)) > 5) then
   if (key(len_trim(key) - 4:len_trim(key)) == '_PATH' .and. .not. is_absolute(value)) then
      p = max(index(sp, '/', back=.true.), index(sp, '\', back=.true.))
      folder = sp(1:max(p - 1, 0))
      if (len(folder) > 0) value = path_join(folder, value)
   end if
end if
contains
logical function is_absolute(s)
   character(len=*), intent(in) :: s
   is_absolute = .false.
   if (len(s) >= 1) is_absolute = s(1:1) == '/' .or. s(1:1) == '\'
   if (len(s) >= 2) is_absolute = is_absolute .or. s(2:2) == ':'
end function is_absolute
end function get_setting

function directory(key, local_path, settings_path, create) result(path)
character(len=*), intent(in) :: key
character(len=*), intent(in), optional :: local_path, settings_path
logical, intent(in) :: create
character(len=:), allocatable :: path
if (present(local_path)) then
   path = trim(local_path)
else
   path = get_setting(key, settings_path)
end if
if (len(path) == 0 .or. index(path, '...') > 0) call qis_error(key// &
   ' is missing, empty or a placeholder; configure settings.yaml or pass local_path')
if (create) call execute_command_line('mkdir "'//path//'"', wait=.true.)
end function directory

function get_resource_path(local_path, settings_path) result(path)
! get_resource_path
character(len=*), intent(in), optional :: local_path, settings_path
character(len=:), allocatable :: path
path = directory('RESOURCE_PATH', local_path, settings_path, .false.)
end function get_resource_path

function get_output_path(local_path, settings_path, create) result(path)
! get_output_path (create the folder when it does not exist, as the Python default)
character(len=*), intent(in), optional :: local_path, settings_path
logical, intent(in), optional :: create
character(len=:), allocatable :: path
logical :: c
c = .false.
if (present(create)) c = create
path = directory('OUTPUT_PATH', local_path, settings_path, .false.)
if (c) then
   if (.not. file_exists(path//'/.')) call execute_command_line('mkdir "'//path//'"', wait=.true.)
end if
end function get_output_path

end module qis_file_utils
