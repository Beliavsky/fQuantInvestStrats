! round-trip tests of qis_file_utils (CSV storage and paths of qis.file_utils / local_path)
program test_file_utils
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv
use qis_file_utils
use test_utils
implicit none
type(tseries) :: p, q, d(2)
type(tseries), allocatable :: got(:)
logical, allocatable :: found(:)
integer :: iu
call check_true('join', join_file_name_parts(['a', 'b', 'c']) == 'a_b_c')
call check_true('path', get_local_file_path('prices', '.csv', 'out', 'f', 'k') == 'out/f/prices_k.csv')
call check_true('path key only', get_local_file_path(key='k', extension='.csv', local_path='o') == 'o/k.csv')
p = read_csv('data/prices.csv')
call save_df_to_csv(p, 'fu_tmp', key='x')
q = load_df_from_csv('fu_tmp', key='x')
call check_true('roundtrip dates', all(q%dates == p%dates))
call check_close_arr('roundtrip values', reshape(q%x, [size(q%x)]), reshape(p%x, [size(p%x)]), 1.0e-14_dp)
d(1) = p; d(2) = p
d(1)%dates = p%dates(1:10); d(1)%x = p%x(1:10, :)
d(2)%dates = p%dates(5:20); d(2)%x = p%x(5:20, :)
call save_df_to_csv(d(1), 'fu_upd')
call update_df_in_csv(d(2), 'fu_upd', keep=KEEP_LAST)
q = load_df_from_csv('fu_upd')
call check_true('update rows', size(q%dates) == 20 .and. all(q%dates == p%dates(1:20)))
call save_df_dict_to_csv(d, ['aa', 'bb'], 'fu_dict')
call load_df_dict_from_csv(['aa', 'bb', 'cc'], got, found, 'fu_dict')
call check_true('dict found', found(1) .and. found(2) .and. .not. found(3))
call check_true('dict rows', size(got(2)%dates) == 16)
open (newunit=iu, file='fu_settings.yaml', status='replace')
write (iu, '(a)') '# test', 'RESOURCE_PATH: "res"', 'OUTPUT_PATH: c:/tmp/out', 'OTHER: 5'
close (iu)
call check_true('setting rel', get_setting('RESOURCE_PATH', 'fu_settings.yaml') == 'res')
call check_true('setting abs', get_output_path(settings_path='fu_settings.yaml') == 'c:/tmp/out')
call check_true('setting other', get_setting('OTHER', 'fu_settings.yaml') == '5')
! remove the scratch files portably (no shell command, which differs between cmd and sh)
call delete_file('fu_tmp_x.csv')
call delete_file('fu_upd.csv')
call delete_file('fu_dict_aa.csv')
call delete_file('fu_dict_bb.csv')
call delete_file('fu_settings.yaml')
call report('test_file_utils')

contains

subroutine delete_file(path)
character(len=*), intent(in) :: path
integer :: u, ios
open (newunit=u, file=path, status='old', iostat=ios)
if (ios == 0) close (u, status='delete')
end subroutine delete_file

end program test_file_utils
