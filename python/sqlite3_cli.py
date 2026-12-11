"""Minimal stand-in for the sqlite3 command-line shell, built on Python's bundled sqlite3 module,
for machines without the official sqlite3 tool. It covers what qis_sql_script (the Fortran SQL
storage of qis.sql_engine) asks of the shell:
    sqlite3_cli.py -version
    sqlite3_cli.py DATABASE < script        (SQL statements and dot commands on standard input)
Dot commands: .output [FILE|stdout], .schema [TABLE], .mode insert [TABLE] | list | csv,
.headers on|off, .bail on|off, .quit / .exit. SQL statements are executed one at a time; rows of
queries are printed in the current mode (insert mode: INSERT INTO t VALUES(...); with values
that read back exactly). As the real shell, errors go to stderr, the input continues (unless
.bail on) and the exit status is 1 when any statement failed.
Use it from Fortran by setting the environment variable QIS_SQLITE3, e.g.
    set QIS_SQLITE3=python c:/path/to/python/sqlite3_cli.py
or call set_sqlite3_command('python python/sqlite3_cli.py') (qis_sql_script)."""
import re
import sqlite3
import sys

IDENT = re.compile(r'[A-Za-z_][A-Za-z0-9_]*$')


def unquote(name):
    name = name.strip()
    for q1, q2 in ('""', "''", '[]', '``'):
        if len(name) >= 2 and name[0] == q1 and name[-1] == q2:
            return name[1:-1].replace(q2 + q2, q2)
    return name


def quote_ident(name):
    return name if IDENT.match(name) else '"' + name.replace('"', '""') + '"'


def sql_literal(v):
    if v is None:
        return 'NULL'
    if isinstance(v, bool):
        return str(int(v))
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if v != v:
            return 'NULL'
        if v in (float('inf'), float('-inf')):
            return '1e999' if v > 0 else '-1e999'
        r = repr(v)
        return r if ('.' in r or 'e' in r or 'n' in r) else r + '.0'
    if isinstance(v, bytes):
        return "X'" + v.hex().upper() + "'"
    return "'" + str(v).replace("'", "''") + "'"


class Shell:
    def __init__(self, db):
        self.con = sqlite3.connect(db, isolation_level=None)   # autocommit, as the shell
        self.out = sys.stdout
        self.mode, self.table, self.headers, self.bail = 'list', 'table', False, False
        self.errors = 0

    def write(self, line):
        self.out.write(line + '\n')

    def error(self, msg):
        sys.stderr.write(f'Error: {msg}\n')
        self.errors += 1

    def set_output(self, arg):
        if self.out is not sys.stdout:
            self.out.close()
        if not arg or arg == 'stdout':
            self.out = sys.stdout
        else:
            self.out = open(unquote(arg), 'w', encoding='utf-8', newline='\n')

    def dot(self, line):
        parts = line.split(None, 2)
        cmd, args = parts[0], parts[1:]
        if cmd in ('.quit', '.exit'):
            return False
        if cmd == '.output':
            self.set_output(args[0] if args else '')
        elif cmd == '.mode':
            if not args:
                self.write(f'current output mode: {self.mode}')
            else:
                self.mode = args[0]
                if self.mode not in ('insert', 'list', 'csv'):
                    self.error(f'unsupported mode: {self.mode}')
                    self.mode = 'list'
                self.table = unquote(args[1]) if len(args) > 1 else 'table'
        elif cmd == '.schema':
            sql = "SELECT sql FROM sqlite_master WHERE sql IS NOT NULL"
            par = ()
            if args:
                sql += " AND tbl_name LIKE ?"
                par = (unquote(args[0]),)
            for (s,) in self.con.execute(sql + " ORDER BY rowid", par):
                self.write(s + ';')
        elif cmd == '.headers':
            self.headers = bool(args) and args[0].lower() in ('on', '1', 'yes')
        elif cmd == '.bail':
            self.bail = bool(args) and args[0].lower() in ('on', '1', 'yes')
        else:
            self.error(f'unknown command or invalid arguments: "{cmd[1:]}"')
        return True

    def rows(self, cur):
        names = [d[0] for d in cur.description]
        if self.headers and self.mode != 'insert':
            self.write(('|' if self.mode == 'list' else ',').join(names))
        for row in cur:
            if self.mode == 'insert':
                self.write(f'INSERT INTO {quote_ident(self.table)} VALUES('
                           + ','.join(sql_literal(v) for v in row) + ');')
            elif self.mode == 'csv':
                self.write(','.join('' if v is None else (f'"{v}"' if isinstance(v, str) and ',' in v else
                                                          (repr(v) if isinstance(v, float) else str(v))) for v in row))
            else:
                self.write('|'.join('' if v is None else (repr(v) if isinstance(v, float) else str(v)) for v in row))

    def sql(self, text):
        try:
            cur = self.con.execute(text)
        except sqlite3.ProgrammingError:          # several statements: no result rows expected
            try:
                self.con.executescript(text)
            except sqlite3.Error as err:
                self.error(str(err))
            return
        except sqlite3.Error as err:
            self.error(str(err))
            return
        if cur.description is not None:
            self.rows(cur)

    def run(self, stream):
        buf = ''
        for line in stream:
            if not buf and line.lstrip().startswith('.'):
                if not self.dot(line.strip()):
                    break
            else:
                buf += line
                if sqlite3.complete_statement(buf):
                    self.sql(buf)
                    buf = ''
            if self.errors and self.bail:
                break
        if buf.strip() and not (self.errors and self.bail):
            self.sql(buf)
        self.set_output('stdout')
        self.con.close()
        return 1 if self.errors else 0


def main(argv):
    args = [a for a in argv if not a.startswith('-')]
    if '-version' in argv or '--version' in argv:
        print(f'{sqlite3.sqlite_version} (Python sqlite3 module, qis sqlite3_cli.py)')
        return 0
    db = args[0] if args else ':memory:'
    return Shell(db).run(sys.stdin)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
