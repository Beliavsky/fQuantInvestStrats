! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! SQL storage behind the translation of qis/sql_engine.py (save_df_dict_to_sql,
! load_df_dict_from_sql) without a database driver: tables are written as a portable SQL script
! (CREATE TABLE / INSERT statements, valid for SQLite and PostgreSQL) and read back by replaying
! such a script for one table. The reader understands the statements this module writes and the
! output of SQLite's .dump / Python sqlite3 iterdump(): CREATE TABLE [IF NOT EXISTS],
! DROP TABLE [IF EXISTS], DELETE FROM / TRUNCATE TABLE, INSERT INTO t [(cols)] VALUES (...),...;
! other statements (BEGIN, COMMIT, CREATE INDEX, ...) are ignored.
! When the sqlite3 command-line shell is available, the script can also be executed into a real
! SQLite database and tables read back from it (via the shell's '.mode insert' output). The shell
! command is 'sqlite3' (on PATH), or the value of the environment variable QIS_SQLITE3 when set
! (e.g. a full path, or 'python python/sqlite3_cli.py', the emulator built on Python's sqlite3
! module), or what set_sqlite3_command was given.
module qis_sql_script
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_bytes, only: int8, read_file_bytes, bytes_to_str, real_repr
use qis_dates, only: parse_date, date_str
use qis_timeseries, only: tseries
implicit none
private
public :: sql_table_statements, sql_append_to_script, sql_read_table, sql_table_exists, &
   sqlite_available, sqlite_run_script, sqlite_dump_table, sql_quote_ident, set_sqlite3_command, &
   sqlite3_command

integer, parameter :: rows_per_insert = 100
character(len=:), allocatable, save :: sqlite3_cmd   ! set by set_sqlite3_command ('' = default)

contains

function sql_quote_ident(name) result(s)
! "name" with embedded double quotes doubled
character(len=*), intent(in) :: name
character(len=:), allocatable :: s
integer :: i
s = '"'
do i = 1, len_trim(name)
   if (name(i:i) == '"') then
      s = s//'""'
   else
      s = s//name(i:i)
   end if
end do
s = s//'"'
end function sql_quote_ident

subroutine sql_table_statements(iu, table, ts, index_col, if_exists, row_index, schema)
! write the statements storing ts as table (pandas df.reset_index(names=index_col).to_sql(table)):
! columns "index" (row number, when row_index), index_col (TIMESTAMP text 'YYYY-MM-DD 00:00:00')
! and one DOUBLE PRECISION column per panel column, NULL for NaN. if_exists: 'fail' (plain
! CREATE TABLE), 'replace' (DROP TABLE IF EXISTS first), 'append' (CREATE TABLE IF NOT EXISTS),
! 'truncate-append' (DELETE FROM the existing table)
integer, intent(in) :: iu
character(len=*), intent(in) :: table, index_col, if_exists
type(tseries), intent(in) :: ts
logical, intent(in) :: row_index
character(len=*), intent(in), optional :: schema
character(len=:), allocatable :: qt, line, ic, collist
integer :: i, j, nr, nc
nr = size(ts%dates)
nc = size(ts%x, 2)
qt = sql_quote_ident(table)
if (present(schema)) then
   if (len_trim(schema) > 0) qt = sql_quote_ident(schema)//'.'//qt
end if
ic = trim(index_col)
if (len(ic) == 0) ic = 'index'
collist = ' ('
if (row_index .and. len_trim(index_col) > 0) collist = collist//'"index", '
collist = collist//sql_quote_ident(ic)
do j = 1, nc
   collist = collist//', '//sql_quote_ident(trim(ts%names(j)))
end do
collist = collist//')'
select case (trim(if_exists))
case ('replace')
   write (iu, '(a)') 'DROP TABLE IF EXISTS '//qt//';'
   call create('CREATE TABLE ')
case ('append')
   call create('CREATE TABLE IF NOT EXISTS ')
case ('truncate-append')
   write (iu, '(a)') 'DELETE FROM '//qt//';'
case default
   call create('CREATE TABLE ')
end select
do i = 1, nr
   if (mod(i - 1, rows_per_insert) == 0) write (iu, '(a)') 'INSERT INTO '//qt//collist//' VALUES'
   line = '('
   if (row_index .and. len_trim(index_col) > 0) line = line//itoa(i - 1)//','
   line = line//"'"//date_str(ts%dates(i))//" 00:00:00'"
   do j = 1, nc
      if (is_nan(ts%x(i, j))) then
         line = line//',NULL'
      else
         line = line//','//real_repr(ts%x(i, j))
      end if
   end do
   if (mod(i, rows_per_insert) == 0 .or. i == nr) then
      write (iu, '(a)') line//');'
   else
      write (iu, '(a)') line//'),'
   end if
end do
contains
subroutine create(head)
   character(len=*), intent(in) :: head
   character(len=:), allocatable :: s
   integer :: k
   s = head//qt//' ('
   if (row_index .and. len_trim(index_col) > 0) s = s//'"index" BIGINT, '
   s = s//sql_quote_ident(ic)//' TIMESTAMP'
   do k = 1, nc
      s = s//', '//sql_quote_ident(trim(ts%names(k)))//' DOUBLE PRECISION'
   end do
   write (iu, '(a)') s//');'
end subroutine create
end subroutine sql_table_statements

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=16) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

subroutine sql_append_to_script(path, tables, panels, index_col, if_exists, schema, new_part)
! append one transaction storing panels(k) as tables(k) to the script at path (created if
! absent); new_part, when given, also receives just these statements (for sqlite3)
character(len=*), intent(in) :: path
character(len=*), intent(in) :: tables(:)
type(tseries), intent(in) :: panels(:)
character(len=*), intent(in) :: index_col, if_exists
character(len=*), intent(in), optional :: schema, new_part
integer :: iu, k, pass, npass
character(len=:), allocatable :: target
npass = 1
if (present(new_part)) npass = 2
do pass = 1, npass
   if (pass == 1) then
      target = trim(path)
      open (newunit=iu, file=target, status='unknown', position='append', action='write')
   else
      target = trim(new_part)
      open (newunit=iu, file=target, status='replace', action='write')
   end if
   write (iu, '(a)') 'BEGIN TRANSACTION;'
   do k = 1, size(panels)
      call sql_table_statements(iu, trim(tables(k)), panels(k), index_col, if_exists, .true., schema)
   end do
   write (iu, '(a)') 'COMMIT;'
   close (iu)
end do
end subroutine sql_append_to_script

! ------------------------------------------------------------------ script reader

function read_text(path) result(s)
character(len=*), intent(in) :: path
character(len=:), allocatable :: s
integer(int8), allocatable :: b(:)
logical :: ok
call read_file_bytes(path, b, ok)
if (.not. ok) then
   s = ''
   return
end if
s = bytes_to_str(b)
end function read_text

function upper(s) result(u)
character(len=*), intent(in) :: s
character(len=len(s)) :: u
integer :: i, c
u = s
do i = 1, len(s)
   c = iachar(s(i:i))
   if (c >= 97 .and. c <= 122) u(i:i) = achar(c - 32)
end do
end function upper

logical function is_space(c)
character(len=1), intent(in) :: c
is_space = c == ' ' .or. c == achar(9) .or. c == achar(10) .or. c == achar(13)
end function is_space

subroutine skip_space(s, p)
! skip white space and -- comments
character(len=*), intent(in) :: s
integer, intent(inout) :: p
integer :: k
do while (p <= len(s))
   if (is_space(s(p:p))) then
      p = p + 1
   else if (p < len(s) .and. s(p:min(p + 1, len(s))) == '--') then
      k = index(s(p:), achar(10))
      if (k == 0) then
         p = len(s) + 1
      else
         p = p + k
      end if
   else
      exit
   end if
end do
end subroutine skip_space

logical function keyword(s, p, kw)
! match keyword kw (case-insensitive) at p, advancing past it and following space
character(len=*), intent(in) :: s, kw
integer, intent(inout) :: p
integer :: q
keyword = .false.
call skip_space(s, p)
q = p + len(kw) - 1
if (q > len(s)) return
if (upper(s(p:q)) /= kw) return
if (q < len(s)) then
   if (.not. (is_space(s(q + 1:q + 1)) .or. s(q + 1:q + 1) == '(' .or. s(q + 1:q + 1) == ';')) return
end if
keyword = .true.
p = q + 1
call skip_space(s, p)
end function keyword

function identifier(s, p) result(name)
! a possibly qualified identifier ("a"."b", [a], `a`, a); qualifiers are joined with '.'
character(len=*), intent(in) :: s
integer, intent(inout) :: p
character(len=:), allocatable :: name
name = ''
do
   call skip_space(s, p)
   if (p > len(s)) return
   name = name//one()
   if (p <= len(s)) then
      if (s(p:p) == '.') then
         name = name//'.'
         p = p + 1
         cycle
      end if
   end if
   exit
end do
contains
function one() result(t)
   character(len=:), allocatable :: t
   character(len=1) :: q, close_
   t = ''
   q = s(p:p)
   if (q == '"' .or. q == '`' .or. q == '[') then
      close_ = q
      if (q == '[') close_ = ']'
      p = p + 1
      do while (p <= len(s))
         if (s(p:p) == close_) then
            if (p < len(s) .and. close_ /= ']') then
               if (s(p + 1:p + 1) == close_) then
                  t = t//close_
                  p = p + 2
                  cycle
               end if
            end if
            p = p + 1
            exit
         end if
         t = t//s(p:p)
         p = p + 1
      end do
   else
      do while (p <= len(s))
         if (is_space(s(p:p)) .or. index('(),;.', s(p:p)) > 0) exit
         t = t//s(p:p)
         p = p + 1
      end do
   end if
end function one
end function identifier

integer function statement_end(s, p)
! position of the ';' ending the statement starting at p (outside quotes), len(s)+1 if none
character(len=*), intent(in) :: s
integer, intent(in) :: p
integer :: i
character(len=1) :: q
q = ' '
i = p
do while (i <= len(s))
   if (q /= ' ') then
      if (s(i:i) == q) q = ' '
   else if (s(i:i) == "'" .or. s(i:i) == '"' .or. s(i:i) == '`') then
      q = s(i:i)
   else if (s(i:i) == '[') then
      q = ']'
   else if (s(i:i) == ';') then
      exit
   end if
   i = i + 1
end do
statement_end = i
end function statement_end

logical function same_table(a, b)
character(len=*), intent(in) :: a, b
same_table = trim(a) == trim(b)
if (.not. same_table) then
   ! a schema-qualified name matches its unqualified form in a single-schema script
   if (index(a, '.', back=.true.) > 0) same_table = a(index(a, '.', back=.true.) + 1:) == trim(b)
end if
end function same_table

logical function sql_table_exists(path, table)
! whether the script at path defines table (after replaying CREATE / DROP statements)
character(len=*), intent(in) :: path, table
type(tseries) :: ts
logical :: found
call replay(read_text(path), table, 'timestamp', .true., ts, found, .false.)
sql_table_exists = found
end function sql_table_exists

subroutine sql_read_table(path, table, ts, found, index_col, drop_sql_index, columns)
! replay the script at path for table and return its content as a dated panel: column index_col
! (default 'timestamp') gives the dates, column "index" is dropped when drop_sql_index (default
! true), the other columns (or only columns, when given) give the values
character(len=*), intent(in) :: path, table
type(tseries), intent(out) :: ts
logical, intent(out) :: found
character(len=*), intent(in), optional :: index_col
logical, intent(in), optional :: drop_sql_index
character(len=*), intent(in), optional :: columns(:)
character(len=:), allocatable :: ic
logical :: drop
ic = 'timestamp'
if (present(index_col)) ic = trim(index_col)
drop = .true.
if (present(drop_sql_index)) drop = drop_sql_index
if (present(columns)) then
   call replay(read_text(path), table, ic, drop, ts, found, .true., columns)
else
   call replay(read_text(path), table, ic, drop, ts, found, .true.)
end if
end subroutine sql_read_table

subroutine replay(s, table, index_col, drop, ts, found, want_rows, columns)
character(len=*), intent(in) :: s, table, index_col
logical, intent(in) :: drop, want_rows
type(tseries), intent(out) :: ts
logical, intent(out) :: found
character(len=*), intent(in), optional :: columns(:)
character(len=64), allocatable :: cols(:)
integer, allocatable :: days(:)
real(dp), allocatable :: vals(:, :)
integer :: p, e, q, nrow, ncol, idate, j, k, nkeep
logical :: if_not_exists, if_exists_kw
character(len=:), allocatable :: name
logical, allocatable :: keep(:)
found = .false.
nrow = 0
ncol = 0
allocate (cols(0), days(0), vals(0, 0))
p = 1
do
   call skip_space(s, p)
   if (p > len(s)) exit
   e = statement_end(s, p)
   q = p
   if (keyword(s, q, 'CREATE')) then
      if (keyword(s, q, 'TABLE')) then
         if_not_exists = .false.
         if (keyword(s, q, 'IF')) then
            if (keyword(s, q, 'NOT')) if_not_exists = keyword(s, q, 'EXISTS')
         end if
         name = identifier(s(1:e - 1), q)
         if (same_table(name, table)) then
            if (.not. (if_not_exists .and. found)) then
               call parse_columns(s(1:e - 1), q)
               found = .true.
               nrow = 0
            end if
         end if
      end if
   else if (keyword(s, q, 'DROP')) then
      if (keyword(s, q, 'TABLE')) then
         if_exists_kw = keyword(s, q, 'IF')
         if (if_exists_kw) if_exists_kw = keyword(s, q, 'EXISTS')
         name = identifier(s(1:e - 1), q)
         if (same_table(name, table)) then
            found = .false.
            nrow = 0
         end if
      end if
   else if (keyword(s, q, 'DELETE')) then
      if (keyword(s, q, 'FROM')) then
         name = identifier(s(1:e - 1), q)
         if (same_table(name, table)) nrow = 0
      end if
   else if (keyword(s, q, 'TRUNCATE')) then
      if (keyword(s, q, 'TABLE')) continue
      name = identifier(s(1:e - 1), q)
      if (same_table(name, table)) nrow = 0
   else if (keyword(s, q, 'INSERT')) then
      if (keyword(s, q, 'INTO') .and. want_rows) then
         name = identifier(s(1:e - 1), q)
         if (same_table(name, table) .and. found) call parse_insert(s(1:e - 1), q)
      end if
   end if
   p = e + 1
end do
if (.not. found) then
   allocate (ts%dates(0), ts%x(0, 0), ts%names(0))
   return
end if
idate = 0
do j = 1, ncol
   if (trim(cols(j)) == trim(index_col) .and. len_trim(index_col) > 0) idate = j
end do
allocate (keep(ncol))
do j = 1, ncol
   keep(j) = j /= idate .and. .not. (drop .and. trim(cols(j)) == 'index')
   if (present(columns)) keep(j) = keep(j) .and. any(columns == cols(j))
end do
nkeep = count(keep)
if (idate > 0) then
   ts%dates = days(1:nrow)
else
   ts%dates = [(k - 1, k = 1, nrow)]
end if
allocate (ts%x(nrow, nkeep), ts%names(nkeep))
k = 0
do j = 1, ncol
   if (.not. keep(j)) cycle
   k = k + 1
   ts%x(:, k) = vals(1:nrow, j)
   ts%names(k) = cols(j)
end do
contains
subroutine parse_columns(t, pos)
   ! column definitions in parentheses; table constraints are skipped
   character(len=*), intent(in) :: t
   integer, intent(inout) :: pos
   integer :: depth, start, i
   character(len=64), allocatable :: tmp(:)
   character(len=:), allocatable :: def, w
   integer :: dq, jj
   allocate (tmp(0))
   pos = index(t(pos:), '(') + pos - 1
   depth = 0
   start = pos + 1
   dq = 0
   do i = pos, len(t)
      if (dq /= 0) then
         if (iachar(t(i:i)) == dq) dq = 0
         cycle
      end if
      if (t(i:i) == '"' .or. t(i:i) == '`' .or. t(i:i) == "'") then
         dq = iachar(t(i:i))
      else if (t(i:i) == '[') then
         dq = iachar(']')
      else if (t(i:i) == '(') then
         depth = depth + 1
      else if (t(i:i) == ')' .or. t(i:i) == ',') then
         if (t(i:i) == ')') depth = depth - 1
         if (depth == 1 .and. t(i:i) == ',' .or. depth == 0) then
            def = t(start:i - 1)
            start = i + 1
            jj = 1
            w = upper(identifier(def, jj))
            if (len(w) > 0 .and. w /= 'PRIMARY' .and. w /= 'UNIQUE' .and. w /= 'CONSTRAINT' &
                .and. w /= 'FOREIGN' .and. w /= 'CHECK') then
               jj = 1
               tmp = [character(len=64) :: tmp, identifier(def, jj)]
            end if
            if (depth == 0) exit
         end if
      end if
   end do
   call move_alloc(tmp, cols)
   ncol = size(cols)
   deallocate (days, vals)
   allocate (days(256), vals(256, ncol))
end subroutine parse_columns

subroutine parse_insert(t, pos)
   ! [(col, ...)] VALUES (v, ...), (v, ...)
   character(len=*), intent(in) :: t
   integer, intent(inout) :: pos
   integer, allocatable :: map(:)
   integer :: k2, c, kk
   character(len=:), allocatable :: tok
   logical :: isstr
   allocate (map(ncol))
   map = [(kk, kk = 1, ncol)]
   call skip_space(t, pos)
   if (t(pos:pos) == '(') then
      pos = pos + 1
      k2 = 0
      do
         tok = identifier(t, pos)
         k2 = k2 + 1
         map(k2) = 0
         do c = 1, ncol
            if (trim(cols(c)) == tok) map(k2) = c
         end do
         call skip_space(t, pos)
         if (t(pos:pos) == ',') then
            pos = pos + 1
         else
            pos = pos + 1
            exit
         end if
      end do
   end if
   if (.not. keyword(t, pos, 'VALUES')) return
   do
      call skip_space(t, pos)
      if (pos > len(t)) exit
      if (t(pos:pos) /= '(') exit
      pos = pos + 1
      call add_row()
      c = 0
      do
         c = c + 1
         call value_token(t, pos, tok, isstr)
         if (c <= size(map)) then
            if (map(c) > 0) call set_value(map(c), tok, isstr)
         end if
         call skip_space(t, pos)
         if (pos > len(t)) exit
         if (t(pos:pos) == ',') then
            pos = pos + 1
         else
            pos = pos + 1   ! ')'
            exit
         end if
      end do
      call skip_space(t, pos)
      if (pos > len(t)) exit
      if (t(pos:pos) == ',') then
         pos = pos + 1
      else
         exit
      end if
   end do
end subroutine parse_insert

subroutine add_row()
   integer, allocatable :: dtmp(:)
   real(dp), allocatable :: vtmp(:, :)
   if (nrow == size(days)) then
      allocate (dtmp(2*nrow), vtmp(2*nrow, ncol))
      dtmp(1:nrow) = days(1:nrow)
      vtmp(1:nrow, :) = vals(1:nrow, :)
      call move_alloc(dtmp, days)
      call move_alloc(vtmp, vals)
   end if
   nrow = nrow + 1
   days(nrow) = 0
   vals(nrow, :) = nan()
end subroutine add_row

subroutine set_value(c, tok, isstr)
   integer, intent(in) :: c
   character(len=*), intent(in) :: tok
   logical, intent(in) :: isstr
   integer :: ios
   real(dp) :: v
   if (trim(cols(c)) == trim(index_col)) then
      if (isstr .and. len(tok) >= 8) days(nrow) = parse_date(tok)
      return
   end if
   if (isstr .or. upper(tok) == 'NULL' .or. len(tok) == 0) return
   read (tok, *, iostat=ios) v
   if (ios == 0) vals(nrow, c) = v
end subroutine set_value
end subroutine replay

subroutine value_token(t, pos, tok, isstr)
! one literal of a VALUES list: 'text' (with '' escapes), NULL, or a number
character(len=*), intent(in) :: t
integer, intent(inout) :: pos
character(len=:), allocatable, intent(out) :: tok
logical, intent(out) :: isstr
integer :: start
call skip_space(t, pos)
isstr = .false.
tok = ''
if (pos > len(t)) return
if (t(pos:pos) == "'") then
   isstr = .true.
   pos = pos + 1
   start = pos
   do while (pos <= len(t))
      if (t(pos:pos) == "'") then
         if (pos < len(t)) then
            if (t(pos + 1:pos + 1) == "'") then
               tok = tok//t(start:pos)
               pos = pos + 2
               start = pos
               cycle
            end if
         end if
         tok = tok//t(start:pos - 1)
         pos = pos + 1
         exit
      end if
      pos = pos + 1
   end do
else
   start = pos
   do while (pos <= len(t))
      if (t(pos:pos) == ',' .or. t(pos:pos) == ')' .or. is_space(t(pos:pos))) exit
      pos = pos + 1
   end do
   tok = t(start:pos - 1)
end if
end subroutine value_token

! ------------------------------------------------------------------ sqlite3 shell

function null_device() result(s)
character(len=:), allocatable :: s
character(len=32) :: os
integer :: st
call get_environment_variable('OS', os, status=st)
if (st == 0 .and. index(os, 'Windows') > 0) then
   s = 'NUL'
else
   s = '/dev/null'
end if
end function null_device

subroutine set_sqlite3_command(cmd)
! command that runs the sqlite3 shell (arguments: database path, script on standard input);
! '' restores the default (QIS_SQLITE3 when set, else sqlite3)
character(len=*), intent(in) :: cmd
sqlite3_cmd = trim(cmd)
end subroutine set_sqlite3_command

function sqlite3_command() result(cmd)
! the sqlite3 shell command: set_sqlite3_command value, else $QIS_SQLITE3, else 'sqlite3'
character(len=:), allocatable :: cmd
integer :: n, st
cmd = 'sqlite3'
if (allocated(sqlite3_cmd)) then
   if (len(sqlite3_cmd) > 0) then
      cmd = sqlite3_cmd
      return
   end if
end if
call get_environment_variable('QIS_SQLITE3', length=n, status=st)
if (st == 0 .and. n > 0) then
   deallocate (cmd)
   allocate (character(len=n) :: cmd)
   call get_environment_variable('QIS_SQLITE3', cmd)
   cmd = trim(cmd)
end if
end function sqlite3_command

logical function sqlite_available()
! whether the sqlite3 command-line shell (sqlite3_command) can be run
integer :: es, cs
es = 1
call execute_command_line(sqlite3_command()//' -version > '//null_device()//' 2>&1', exitstat=es, cmdstat=cs)
sqlite_available = cs == 0 .and. es == 0
end function sqlite_available

subroutine sqlite_run_script(db, script, ok)
! execute an SQL script into the SQLite database db (created if absent)
character(len=*), intent(in) :: db, script
logical, intent(out) :: ok
integer :: es, cs
call execute_command_line(sqlite3_command()//' "'//trim(db)//'" < "'//trim(script)//'"', exitstat=es, cmdstat=cs)
ok = cs == 0 .and. es == 0
end subroutine sqlite_run_script

subroutine sqlite_dump_table(db, table, out_script, ok)
! write table of db as an SQL script (schema and INSERT statements) readable by sql_read_table
character(len=*), intent(in) :: db, table, out_script
logical, intent(out) :: ok
integer :: iu, es, cs
character(len=:), allocatable :: cmd
cmd = trim(out_script)//'.cmd'
open (newunit=iu, file=cmd, status='replace', action='write')
write (iu, '(a)') '.output '//trim(out_script)
write (iu, '(a)') '.schema '//sql_quote_ident(table)
write (iu, '(a)') '.mode insert '//sql_quote_ident(table)
write (iu, '(a)') 'SELECT * FROM '//sql_quote_ident(table)//';'
write (iu, '(a)') '.output stdout'
close (iu)
call execute_command_line(sqlite3_command()//' "'//trim(db)//'" < "'//cmd//'"', exitstat=es, cmdstat=cs)
ok = cs == 0 .and. es == 0
open (newunit=iu, file=cmd, status='old')
close (iu, status='delete')
end subroutine sqlite_dump_table

end module qis_sql_script
