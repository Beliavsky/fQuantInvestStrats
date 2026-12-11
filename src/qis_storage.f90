! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the Excel, feather and parquet functions of qis/file_utils.py and the functions of
! qis/sql_engine.py, without external libraries (the CSV functions are in qis_file_utils):
!   Excel   -> .xlsx written / read by qis_xlsx (zip + XML, inflate for compressed workbooks)
!   feather -> Arrow IPC files written / read by qis_feather
!   parquet -> parquet files written / read by qis_parquet
!   SQL     -> an "engine" is an SQL script file (portable CREATE TABLE / INSERT statements, see
!              qis_sql_script), optionally mirrored into an SQLite database when the sqlite3
!              shell is available (sqlite3 on PATH, or the command in $QIS_SQLITE3)
! A DataFrame is a dated panel (type tseries); a dict of DataFrames is an array of panels with
! an array of keys. File paths follow get_local_file_path (local_path/folder_name/file_name_key.ext).
module qis_storage
use qis_kinds, only: dp, nan, qis_error, qis_warn
use qis_timeseries, only: tseries
use qis_file_utils, only: get_local_file_path, file_exists, get_setting, KEEP_NONE, KEEP_FIRST, &
   KEEP_LAST
use qis_xlsx, only: xlsx_book, xlsx_write, xlsx_open, xlsx_read_sheet, xlsx_sheet_index
use qis_feather, only: feather_write, feather_read
use qis_parquet, only: parquet_write, parquet_read
use qis_sql_script, only: sql_append_to_script, sql_read_table, sql_table_exists, &
   sqlite_available, sqlite_run_script, sqlite_dump_table
implicit none
private
public :: INDEX_COLUMN, sanitize_sheet_name, save_df_to_excel, load_df_from_excel, &
   save_df_dict_to_excel, load_df_dict_from_excel, get_excel_sheet_names, save_df_to_feather, &
   append_df_to_feather, load_df_from_feather, save_df_dict_to_feather, &
   load_df_dict_from_feather, save_df_to_parquet, load_df_from_parquet, save_df_dict_to_parquet, &
   load_df_dict_from_parquet, sql_engine, get_engine, save_df_dict_to_sql, load_df_dict_from_sql, &
   KEEP_NONE, KEEP_FIRST, KEEP_LAST

character(len=*), parameter :: INDEX_COLUMN = 'timestamp'   ! file_utils.INDEX_COLUMN
integer, parameter :: SHEET_NAME_MAX = 31
character(len=*), parameter :: SHEET_NAME_BAD = '[]:*?/\'
integer, parameter :: nlen = 64

type :: sql_engine
   ! stands for sqlalchemy.Engine: the SQL script holding the tables, and optionally an SQLite
   ! database file kept in step through the sqlite3 shell
   character(len=512) :: script = ''
   character(len=512) :: sqlite_db = ''
end type sql_engine

contains

! ================================================================ helpers

function file_path_of(file_name, extension, local_path, folder_name, key, add_current_date) result(path)
character(len=*), intent(in), optional :: file_name, local_path, folder_name, key
character(len=*), intent(in) :: extension
logical, intent(in), optional :: add_current_date
character(len=:), allocatable :: path, fn
integer :: v(8)
character(len=16) :: stamp
logical :: add
add = .false.
if (present(add_current_date)) add = add_current_date
if (add .and. present(file_name)) then
   call date_and_time(values=v)
   write (stamp, "(i4.4,i2.2,i2.2,'_',i2.2,i2.2)") v(1), v(2), v(3), v(5), v(6)   ! DATE_FORMAT
   fn = trim(file_name)//'_'//trim(stamp)
   path = get_local_file_path(fn, extension, local_path, folder_name, key)
else
   path = get_local_file_path(file_name, extension, local_path, folder_name, key)
end if
end function file_path_of

function sanitize_sheet_name(name, taken, ntaken) result(s)
! _sanitize_sheet_name: valid Excel sheet name (<= 31 characters, none of []:*?/\, unique among
! taken(1:ntaken)); the result is added to taken
character(len=*), intent(in) :: name
character(len=nlen), intent(inout) :: taken(:)
integer, intent(inout) :: ntaken
character(len=:), allocatable :: s, base
character(len=12) :: buf
integer :: i
s = trim(name)
do i = 1, len(s)
   if (index(SHEET_NAME_BAD, s(i:i)) > 0) s(i:i) = '_'
end do
if (len(s) > SHEET_NAME_MAX) s = s(1:SHEET_NAME_MAX)
if (s /= trim(name)) call qis_warn('Sheet name '//trim(name)//' sanitized to '//s)
if (any(taken(1:ntaken) == s)) then
   base = s(1:min(len(s), SHEET_NAME_MAX - 4))
   i = 2
   do
      write (buf, "(i0)") i
      if (.not. any(taken(1:ntaken) == base//'_'//trim(buf))) exit
      i = i + 1
   end do
   call qis_warn('Duplicate sheet name '//s//'; using '//base//'_'//trim(buf))
   s = base//'_'//trim(buf)
end if
ntaken = ntaken + 1
taken(ntaken) = s
end function sanitize_sheet_name

function drop_duplicated_index(df, keep) result(out)
! df.loc[~df.index.duplicated(keep=keep)]
type(tseries), intent(in) :: df
integer, intent(in) :: keep
type(tseries) :: out
logical :: mask(size(df%dates))
integer :: i, j, n
n = size(df%dates)
mask = .true.
do i = 1, n
   if (keep == KEEP_FIRST) then
      do j = 1, i - 1
         if (df%dates(j) == df%dates(i)) then
            mask(i) = .false.
            exit
         end if
      end do
   else if (keep == KEEP_LAST) then
      do j = i + 1, n
         if (df%dates(j) == df%dates(i)) then
            mask(i) = .false.
            exit
         end if
      end do
   end if
end do
out%names = df%names
out%dates = pack(df%dates, mask)
allocate (out%x(size(out%dates), size(df%x, 2)))
do j = 1, size(df%x, 2)
   out%x(:, j) = pack(df%x(:, j), mask)
end do
end function drop_duplicated_index

function concat_rows(a, b) result(c)
! pd.concat([a, b], axis=0): columns aligned by name (union, a's order first), NaN where absent
type(tseries), intent(in) :: a, b
type(tseries) :: c
character(len=nlen), allocatable :: names(:)
integer :: j, k, na, nb
names = a%names
do j = 1, size(b%names)
   if (.not. any(names == b%names(j))) names = [character(len=len(names)) :: names, b%names(j)]
end do
na = size(a%dates)
nb = size(b%dates)
c%names = names
c%dates = [a%dates, b%dates]
allocate (c%x(na + nb, size(names)))
c%x = nan()
do k = 1, size(names)
   do j = 1, size(a%names)
      if (a%names(j) == names(k)) c%x(1:na, k) = a%x(:, j)
   end do
   do j = 1, size(b%names)
      if (b%names(j) == names(k)) c%x(na + 1:, k) = b%x(:, j)
   end do
end do
end function concat_rows

! ================================================================ Excel

function save_df_to_excel(data, file_name, local_path, mode, folder_name, key, &
   add_current_date, sheet_names, if_sheet_exists) result(file_path)
! save_df_to_excel: one or more panels to one workbook, one sheet each. Sheet names default to
! 'Sheet1' for one panel and 'Sheet 1', 'Sheet 2', ... for several. mode = 'w' writes a new file,
! 'a' adds the sheets to an existing workbook with if_sheet_exists = 'replace' (default,
! also used for 'overlay'), 'new' (suffix 1, 2, ...) or 'error'. Returns the file path.
type(tseries), intent(in) :: data(:)
character(len=*), intent(in) :: file_name
character(len=*), intent(in), optional :: local_path, mode, folder_name, key, if_sheet_exists
logical, intent(in), optional :: add_current_date
character(len=*), intent(in), optional :: sheet_names(:)
character(len=:), allocatable :: file_path
character(len=nlen), allocatable :: raw(:)
character(len=12) :: buf
integer :: k
if (size(data) == 0) call qis_error('No DataFrames to write')
allocate (raw(size(data)))
if (present(sheet_names)) then
   if (size(sheet_names) < size(data)) call qis_error('sheet_names has fewer entries than data')
   raw = sheet_names(1:size(data))
else if (size(data) == 1) then
   raw(1) = 'Sheet1'
else
   do k = 1, size(data)
      write (buf, "(i0)") k
      raw(k) = 'Sheet '//trim(buf)
   end do
end if
file_path = file_path_of(file_name, '.xlsx', local_path, folder_name, key, add_current_date)
call write_book(file_path, data, raw, mode, if_sheet_exists)
end function save_df_to_excel

subroutine write_book(file_path, data, raw, mode, if_sheet_exists)
character(len=*), intent(in) :: file_path
type(tseries), intent(in) :: data(:)
character(len=nlen), intent(in) :: raw(:)
character(len=*), intent(in), optional :: mode, if_sheet_exists
character(len=nlen), allocatable :: taken(:), names(:), old_names(:)
type(tseries), allocatable :: panels(:), old(:)
character(len=:), allocatable :: md, ise, s
character(len=12) :: buf
integer :: k, ntaken, j, i
md = 'w'
if (present(mode)) md = trim(mode)
ise = 'replace'
if (present(if_sheet_exists)) ise = trim(if_sheet_exists)
allocate (taken(size(data)))
ntaken = 0
allocate (names(size(data)))
do k = 1, size(data)
   names(k) = sanitize_sheet_name(raw(k), taken, ntaken)
end do
if (md == 'a' .and. file_exists(file_path)) then
   call read_book(file_path, old, old_names)
   panels = old
   do k = 1, size(data)
      j = 0
      do i = 1, size(old_names)
         if (old_names(i) == names(k)) j = i
      end do
      if (j == 0) then
         panels = [panels, data(k)]
         old_names = [character(len=len(old_names)) :: old_names, names(k)]
      else
         select case (ise)
         case ('error')
            call qis_error("Sheet '"//trim(names(k))//"' already exists and if_sheet_exists is set to 'error'.")
         case ('new')
            i = 1
            do
               write (buf, "(i0)") i
               s = trim(names(k))//trim(buf)
               if (.not. any(old_names == s)) exit
               i = i + 1
            end do
            panels = [panels, data(k)]
            old_names = [character(len=nlen) :: old_names, s]
         case default
            panels(j) = data(k)
         end select
      end if
   end do
   call xlsx_write(file_path, panels, old_names)
else
   call xlsx_write(file_path, data, names)
end if
end subroutine write_book

subroutine read_book(path, panels, names)
character(len=*), intent(in) :: path
type(tseries), allocatable, intent(out) :: panels(:)
character(len=nlen), allocatable, intent(out) :: names(:)
type(xlsx_book) :: wb
integer :: k
call xlsx_open(path, wb)
allocate (panels(size(wb%sheet_names)), names(size(wb%sheet_names)))
do k = 1, size(wb%sheet_names)
   names(k) = trim(wb%sheet_names(k))
   call xlsx_read_sheet(wb, k, panels(k))
end do
end subroutine read_book

function load_df_from_excel(file_name, sheet_name, local_path, folder_name, key) result(df)
! load_df_from_excel: one sheet (default 'Sheet1') with the first column as the date index
character(len=*), intent(in) :: file_name
character(len=*), intent(in), optional :: sheet_name, local_path, folder_name, key
type(tseries) :: df
type(xlsx_book) :: wb
character(len=:), allocatable :: path, sn
integer :: k
sn = 'Sheet1'
if (present(sheet_name)) sn = trim(sheet_name)
path = get_local_file_path(file_name, '.xlsx', local_path, folder_name, key)
if (.not. file_exists(path)) call qis_error('file data '//path//' nor found')
call xlsx_open(path, wb)
k = xlsx_sheet_index(wb, sn)
if (k == 0) call qis_error('Worksheet named '''//sn//''' not found in '//path)
call xlsx_read_sheet(wb, k, df)
end function load_df_from_excel

function save_df_dict_to_excel(datasets, keys, file_name, local_path, mode, folder_name, key, &
   add_current_date) result(file_path)
! save_df_dict_to_excel: datasets(k) on sheet keys(k) (sanitized); mode 'w' new file or 'a' add
! to / replace sheets of an existing workbook. Returns the file path.
type(tseries), intent(in) :: datasets(:)
character(len=*), intent(in) :: keys(:)
character(len=*), intent(in) :: file_name
character(len=*), intent(in), optional :: local_path, mode, folder_name, key
logical, intent(in), optional :: add_current_date
character(len=:), allocatable :: file_path
character(len=nlen), allocatable :: raw(:)
if (size(datasets) == 0) call qis_error('No DataFrames to write')
allocate (raw(size(datasets)))
raw = keys(1:size(datasets))
file_path = file_path_of(file_name, '.xlsx', local_path, folder_name, key, add_current_date)
call write_book(file_path, datasets, raw, mode)
end function save_df_dict_to_excel

subroutine load_df_dict_from_excel(file_name, datasets, keys, dataset_keys, local_path, &
   folder_name, key)
! load_df_dict_from_excel: the sheets dataset_keys (default all sheets, in workbook order);
! keys returns the sheet names read
character(len=*), intent(in) :: file_name
type(tseries), allocatable, intent(out) :: datasets(:)
character(len=nlen), allocatable, intent(out) :: keys(:)
character(len=*), intent(in), optional :: dataset_keys(:), local_path, folder_name, key
type(xlsx_book) :: wb
character(len=:), allocatable :: path
integer :: k, j
path = get_local_file_path(file_name, '.xlsx', local_path, folder_name, key)
if (.not. file_exists(path)) call qis_error('file data '//path//' not found')
call xlsx_open(path, wb)
if (present(dataset_keys)) then
   allocate (keys(size(dataset_keys)))
   keys = dataset_keys
else
   allocate (keys(size(wb%sheet_names)))
   do k = 1, size(keys)
      keys(k) = trim(wb%sheet_names(k))
   end do
end if
allocate (datasets(size(keys)))
do k = 1, size(keys)
   j = xlsx_sheet_index(wb, keys(k))
   if (j == 0) call qis_error('sheet_name data '//trim(keys(k))//' nor found')
   call xlsx_read_sheet(wb, j, datasets(k))
end do
end subroutine load_df_dict_from_excel

function get_excel_sheet_names(file_name, local_path, folder_name, key) result(names)
! pd.ExcelFile(file_path).sheet_names
character(len=*), intent(in) :: file_name
character(len=*), intent(in), optional :: local_path, folder_name, key
character(len=nlen), allocatable :: names(:)
type(xlsx_book) :: wb
character(len=:), allocatable :: path
integer :: k
path = get_local_file_path(file_name, '.xlsx', local_path, folder_name, key)
if (.not. file_exists(path)) call qis_error('file data '//path//' not found')
call xlsx_open(path, wb)
allocate (names(size(wb%sheet_names)))
do k = 1, size(names)
   names(k) = trim(wb%sheet_names(k))
end do
end function get_excel_sheet_names

! ================================================================ feather

subroutine save_df_to_feather(df, file_name, local_path, folder_name, key, index_col, compression)
! save_df_to_feather: the index is stored as column index_col (default INDEX_COLUMN) unless
! index_col is '' (None) or already a column name, in which case the dates are dropped;
! compression = 'uncompressed' (default) or 'zstd'
type(tseries), intent(in) :: df
character(len=*), intent(in), optional :: file_name, local_path, folder_name, key, index_col, compression
character(len=:), allocatable :: ic
ic = INDEX_COLUMN
if (present(index_col)) ic = trim(index_col)
if (len(ic) > 0) then
   if (any(df%names == ic)) ic = ''
end if
call feather_write(get_local_file_path(file_name, '.feather', local_path, folder_name, key), df, ic, &
   compression)
end subroutine save_df_to_feather

function append_df_to_feather(df, file_name, folder_name, key, local_path, keep, index_col) result(out)
! append_df_to_feather: concatenate df below the stored panel (if any), optionally dropping
! duplicated dates (keep = KEEP_FIRST / KEEP_LAST), save and return the result
type(tseries), intent(in) :: df
character(len=*), intent(in), optional :: file_name, folder_name, key, local_path, index_col
integer, intent(in), optional :: keep
type(tseries) :: out
type(tseries) :: old
character(len=:), allocatable :: path
path = get_local_file_path(file_name, '.feather', local_path, folder_name, key)
if (file_exists(path)) then
   old = load_df_from_feather(file_name, local_path, folder_name, key, index_col)
   out = concat_rows(old, df)
   if (present(keep)) then
      if (keep /= KEEP_NONE) out = drop_duplicated_index(out, keep)
   end if
else
   out = df
end if
call save_df_to_feather(out, file_name, local_path, folder_name, key, index_col)
end function append_df_to_feather

function load_df_from_feather(file_name, local_path, folder_name, key, index_col) result(df)
! load_df_from_feather: column index_col (default INDEX_COLUMN) becomes the date index
character(len=*), intent(in), optional :: file_name, local_path, folder_name, key, index_col
type(tseries) :: df
character(len=:), allocatable :: path, ic
ic = INDEX_COLUMN
if (present(index_col)) ic = trim(index_col)
path = get_local_file_path(file_name, '.feather', local_path, folder_name, key)
if (.not. file_exists(path)) call qis_error('not found '//path)
call feather_read(path, df, ic)
end function load_df_from_feather

subroutine save_df_dict_to_feather(dfs, keys, file_name, local_path, folder_name, index_col, compression)
! save_df_dict_to_feather: dfs(k) to file_name_keys(k).feather
type(tseries), intent(in) :: dfs(:)
character(len=*), intent(in) :: keys(:)
character(len=*), intent(in), optional :: file_name, local_path, folder_name, index_col, compression
integer :: k
do k = 1, size(dfs)
   call save_df_to_feather(dfs(k), file_name, local_path, folder_name, trim(keys(k)), index_col, &
      compression)
end do
end subroutine save_df_dict_to_feather

subroutine load_df_dict_from_feather(dataset_keys, datasets, found, file_name, local_path, &
   folder_name, force_not_found_error, index_col)
! load_df_dict_from_feather: found(k) is false when file_name_key.feather does not exist
character(len=*), intent(in) :: dataset_keys(:)
type(tseries), allocatable, intent(out) :: datasets(:)
logical, allocatable, intent(out) :: found(:)
character(len=*), intent(in), optional :: file_name, local_path, folder_name, index_col
logical, intent(in), optional :: force_not_found_error
character(len=:), allocatable :: path
logical :: force
integer :: k
force = .false.
if (present(force_not_found_error)) force = force_not_found_error
allocate (datasets(size(dataset_keys)), found(size(dataset_keys)))
do k = 1, size(dataset_keys)
   path = get_local_file_path(file_name, '.feather', local_path, folder_name, trim(dataset_keys(k)))
   found(k) = file_exists(path)
   if (found(k)) then
      datasets(k) = load_df_from_feather(file_name, local_path, folder_name, trim(dataset_keys(k)), index_col)
   else if (force) then
      call qis_error('file data '//path//', '//trim(dataset_keys(k))//' not found')
   else
      call qis_warn('file data '//path//', '//trim(dataset_keys(k))//' not found')
   end if
end do
end subroutine load_df_dict_from_feather

! ================================================================ parquet

subroutine save_df_to_parquet(df, file_name, folder_name, key, local_path, compression)
! save_df_to_parquet (df.to_parquet with compression=None, or 'zstd'; the index is stored as
! column 'date')
type(tseries), intent(in) :: df
character(len=*), intent(in), optional :: file_name, folder_name, key, local_path, compression
call parquet_write(get_local_file_path(file_name, '.parquet', local_path, folder_name, key), df, &
   compression=compression)
end subroutine save_df_to_parquet

function load_df_from_parquet(file_name, folder_name, key, local_path) result(df)
! load_df_from_parquet
character(len=*), intent(in), optional :: file_name, folder_name, key, local_path
type(tseries) :: df
character(len=:), allocatable :: path
path = get_local_file_path(file_name, '.parquet', local_path, folder_name, key)
if (.not. file_exists(path)) call qis_error('not found with path='//path)
call parquet_read(path, df)
end function load_df_from_parquet

subroutine save_df_dict_to_parquet(datasets, keys, file_name, folder_name, local_path, compression)
! save_df_dict_to_parquet: datasets(k) to file_name_keys(k).parquet
type(tseries), intent(in) :: datasets(:)
character(len=*), intent(in) :: keys(:)
character(len=*), intent(in), optional :: file_name, folder_name, local_path, compression
integer :: k
do k = 1, size(datasets)
   call save_df_to_parquet(datasets(k), file_name, folder_name, trim(keys(k)), local_path, compression)
end do
end subroutine save_df_dict_to_parquet

subroutine load_df_dict_from_parquet(dataset_keys, datasets, found, file_name, folder_name, &
   local_path, force_not_found_error)
! load_df_dict_from_parquet: found(k) is false when file_name_key.parquet does not exist
character(len=*), intent(in) :: dataset_keys(:)
type(tseries), allocatable, intent(out) :: datasets(:)
logical, allocatable, intent(out) :: found(:)
character(len=*), intent(in), optional :: file_name, folder_name, local_path
logical, intent(in), optional :: force_not_found_error
character(len=:), allocatable :: path
logical :: force
integer :: k
force = .false.
if (present(force_not_found_error)) force = force_not_found_error
allocate (datasets(size(dataset_keys)), found(size(dataset_keys)))
do k = 1, size(dataset_keys)
   path = get_local_file_path(file_name, '.parquet', local_path, folder_name, trim(dataset_keys(k)))
   found(k) = file_exists(path)
   if (found(k)) then
      call parquet_read(path, datasets(k))
   else if (force) then
      call qis_error('file data '//path//', '//trim(dataset_keys(k))//' not found')
   else
      call qis_warn('file data '//path//', '//trim(dataset_keys(k))//' not found')
   end if
end do
end subroutine load_df_dict_from_parquet

! ================================================================ SQL (qis/sql_engine.py)

function get_engine(path, settings_path) result(engine)
! get_engine: the connection string settings[path] (default 'AWS_POSTGRES') of settings.yaml.
! 'sqlite:///file.db' gives an engine on that database with the script file.db.sql; a value
! ending in '.sql' is a script engine; other drivers (postgresql://, ...) are not available
character(len=*), intent(in), optional :: path, settings_path
type(sql_engine) :: engine
character(len=:), allocatable :: key, conn
key = 'AWS_POSTGRES'
if (present(path)) key = trim(path)
conn = get_setting(key, settings_path)
if (len(conn) > 10) then
   if (conn(1:10) == 'sqlite:///') then
      engine%sqlite_db = conn(11:)
      engine%script = conn(11:)//'.sql'
      return
   end if
end if
if (len(conn) > 4) then
   if (conn(len(conn) - 3:) == '.sql') then
      engine%script = conn
      return
   end if
end if
call qis_error('get_engine: no database driver for '''//conn//'''; use an .sql script or sqlite:///')
end function get_engine

function table_of(table_name, key) result(t)
character(len=*), intent(in) :: table_name, key
character(len=:), allocatable :: t
t = trim(table_name)//'_'//trim(key)
end function table_of

subroutine save_df_dict_to_sql(engine, table_name, dfs, keys, schema, index_col, if_exists)
! save_df_dict_to_sql: dfs(k) to table table_name_keys(k), with the index as column index_col
! (default INDEX_COLUMN) and the pandas row-number column "index"; if_exists = 'fail' (default,
! error when the table exists), 'replace', 'append' or 'truncate-append'
type(sql_engine), intent(in) :: engine
character(len=*), intent(in) :: table_name
type(tseries), intent(in) :: dfs(:)
character(len=*), intent(in) :: keys(:)
character(len=*), intent(in), optional :: schema, index_col, if_exists
character(len=:), allocatable :: ic, ie, part
character(len=256), allocatable :: tables(:)
logical :: ok, use_db
integer :: k
ic = INDEX_COLUMN
if (present(index_col)) ic = trim(index_col)
ie = 'fail'
if (present(if_exists)) ie = trim(if_exists)
allocate (tables(size(dfs)))
do k = 1, size(dfs)
   tables(k) = table_of(table_name, keys(k))
   if (ie == 'fail' .or. ie == 'truncate-append') then
      ok = .false.
      if (file_exists(trim(engine%script))) ok = sql_table_exists(trim(engine%script), trim(tables(k)))
      if (ie == 'fail' .and. ok) call qis_error("Table '"//trim(tables(k))//"' already exists.")
      if (ie == 'truncate-append' .and. .not. ok) call qis_error("Table '"//trim(tables(k))//"' does not exist.")
   end if
end do
use_db = len_trim(engine%sqlite_db) > 0
if (use_db) use_db = sqlite_available()
if (use_db) then
   part = trim(engine%script)//'.part.sql'
   if (present(schema)) then
      call sql_append_to_script(trim(engine%script), tables, dfs, ic, ie, schema, new_part=part)
   else
      call sql_append_to_script(trim(engine%script), tables, dfs, ic, ie, new_part=part)
   end if
   call sqlite_run_script(trim(engine%sqlite_db), part, ok)
   if (.not. ok) call qis_error('sqlite3 failed on '//part)
else
   if (present(schema)) then
      call sql_append_to_script(trim(engine%script), tables, dfs, ic, ie, schema)
   else
      call sql_append_to_script(trim(engine%script), tables, dfs, ic, ie)
   end if
end if
end subroutine save_df_dict_to_sql

subroutine load_df_dict_from_sql(engine, table_name, dataset_keys, datasets, schema, index_col, &
   columns, drop_sql_index)
! load_df_dict_from_sql: table table_name_key for each key, date index from column index_col,
! the "index" column dropped when drop_sql_index (default true), optionally only columns.
! Reads the SQLite database when the engine has one and sqlite3 is available, else the script.
type(sql_engine), intent(in) :: engine
character(len=*), intent(in) :: table_name
character(len=*), intent(in) :: dataset_keys(:)
type(tseries), allocatable, intent(out) :: datasets(:)
character(len=*), intent(in), optional :: schema, index_col
character(len=*), intent(in), optional :: columns(:)
logical, intent(in), optional :: drop_sql_index
character(len=:), allocatable :: ic, table, src, qual
logical :: found, ok, use_db
integer :: k, iu
ic = INDEX_COLUMN
if (present(index_col)) ic = trim(index_col)
use_db = len_trim(engine%sqlite_db) > 0
if (use_db) use_db = sqlite_available()
allocate (datasets(size(dataset_keys)))
do k = 1, size(dataset_keys)
   table = table_of(table_name, dataset_keys(k))
   qual = table
   if (present(schema)) then
      if (len_trim(schema) > 0) qual = trim(schema)//'.'//table
   end if
   if (use_db) then
      src = trim(engine%script)//'.dump.sql'
      call sqlite_dump_table(trim(engine%sqlite_db), table, src, ok)
      if (.not. ok) call qis_error('sqlite3 failed to read table '//table)
   else
      src = trim(engine%script)
   end if
   if (present(columns)) then
      call sql_read_table(src, qual, datasets(k), found, ic, drop_sql_index, columns)
   else
      call sql_read_table(src, qual, datasets(k), found, ic, drop_sql_index)
   end if
   if (use_db) then
      open (newunit=iu, file=src, status='old')
      close (iu, status='delete')
   end if
   if (.not. found) call qis_error('Table '//qual//' not found')
end do
end subroutine load_df_dict_from_sql

end module qis_storage
