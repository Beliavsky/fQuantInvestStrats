! compares qis_multiple_testing, qis_sharpe_inference, qis_tail_risk and
! qis_paired_signal_inference with the reference output of python/ref_inference.py
program test_inference
use qis_kinds, only: dp, is_finite, nan
use qis_timeseries, only: tseries, read_csv
use qis_multiple_testing
use qis_sharpe_inference
use qis_tail_risk, only: compute_cvar
use qis_paired_signal_inference
use test_utils
implicit none
real(dp), parameter :: tol = 1.0e-9_dp
type(tseries) :: rd, rm
real(dp), allocatable :: p(:), adj(:), spy_m(:), hyg_d(:)
logical, allocatable :: rej(:)
real(dp) :: lvl(2) = [0.05_dp, 0.1_dp]
integer :: methods(4) = [multiple_testing_holm, multiple_testing_bhy, multiple_testing_bonferroni, &
   multiple_testing_bh]
character(len=10) :: mnames(4) = [character(len=10) :: 'holm', 'bhy', 'bonferroni', 'fdr_bh']
character(len=4) :: lnames(2) = ['0.05', '0.1 ']
character(len=4) :: ctl
character(len=64) :: key
integer :: i, j

rd = read_csv('data/ref/inference_returns_d.csv')
rm = read_csv('data/ref/inference_returns_m.csv')

! ---------------------------------------------------------------- multiple testing
p = ref('data/ref/inference_tests.txt', 'mt_p')
allocate (adj(size(p)), rej(size(p)))
do i = 1, 2
   do j = 1, 4
      key = 'mt_'//trim(mnames(j))//'_'//trim(lnames(i))
      call adjust_pvalues(p, adj, rej, methods(j), lvl(i), ctl)
      call check_close_arr(trim(key)//'_adj', adj, ref('data/ref/inference_tests.txt', trim(key)//'_adj'), 1.0e-14_dp)
      call check_close_arr(trim(key)//'_rej', merge(1.0_dp, 0.0_dp, rej), &
         ref('data/ref/inference_tests.txt', trim(key)//'_rej'))
   end do
end do
call adjust_pvalues(p, adj, method=multiple_testing_bhy, error_control=ctl)
call check_true('error_control FDR', ctl == 'FDR ')

! ---------------------------------------------------------------- Sharpe inference
spy_m = pack(rm%x(:, 1), is_finite(rm%x(:, 1)))
hyg_d = pack(rd%x(:, 4), is_finite(rd%x(:, 4)))
call check_srt('srt1', sharpe_ratio_test(spy_m, sharpe_inference_iid_normal, 12.0_dp))
call check_srt('srt2', sharpe_ratio_test(spy_m, sharpe_inference_hac, 12.0_dp))
call check_srt('srt3', sharpe_ratio_test(spy_m, sharpe_inference_hac, 12.0_dp, n_lags=3, &
   confidence_level=0.9_dp, null_sharpe=0.5_dp))
call check_srt('srt4', sharpe_ratio_test(hyg_d, sharpe_inference_hac, 252.0_dp))
call check_srt('srt5', sharpe_ratio_test(hyg_d, sharpe_inference_iid_normal, 252.0_dp, n_lags=0, &
   null_sharpe=-0.2_dp))
call check_sdt('sdt1', sharpe_difference_test(rm%x(:, 1), rm%x(:, 5)))
call check_sdt('sdt2', sharpe_difference_test(rm%x(:, 1), rm%x(:, 5), n_lags=-1))
call check_sdt('sdt3', sharpe_difference_test(rm%x(:, 1), rm%x(:, 5), n_lags=0, af=4.0_dp))
call check_sdt('sdt4', sharpe_difference_test(rd%x(:, 1), rd%x(:, 3), n_lags=5, af=252.0_dp))
call check_sdt('sdt5', sharpe_difference_test(rm%x(:, 1), 2.0_dp*rm%x(:, 1)))

! ---------------------------------------------------------------- CVaR
call check_close_arr('cvar_0.95', compute_cvar(rd%x, 0.95_dp), ref('data/ref/inference_tests.txt', 'cvar_0.95'), tol)
call check_close_arr('cvar_0.99', compute_cvar(rd%x, 0.99_dp), ref('data/ref/inference_tests.txt', 'cvar_0.99'), tol)
call check_close_arr('cvar_0.5', compute_cvar(rd%x, 0.5_dp), ref('data/ref/inference_tests.txt', 'cvar_0.5'), tol)
block
   real(dp) :: t(11)
   t(1:5) = -0.01_dp; t(6:10) = 0.02_dp; t(11) = nan()
   call check_close('cvar_ties', compute_cvar(t, 0.75_dp), ref1('data/ref/inference_tests.txt', 'cvar_ties'), tol)
end block

! ---------------------------------------------------------------- paired signal inference
call test_paired()

call report('test_inference')

contains

subroutine check_srt(k, r)
character(len=*), intent(in) :: k
type(sharpe_ratio_test_result), intent(in) :: r
call check_close_arr(k, [r%sr_an, r%se_an, r%ci_lower, r%ci_upper, r%t_stat, r%p_value, &
   real(r%n_obs, dp), real(r%n_lags, dp)], ref('data/ref/inference_tests.txt', k), tol)
end subroutine check_srt

subroutine check_sdt(k, r)
character(len=*), intent(in) :: k
type(sharpe_diff_test_result), intent(in) :: r
call check_close_arr(k, [r%sr1_an, r%sr2_an, r%diff_an, r%se_an, r%t_stat, r%p_value, &
   real(r%n_obs, dp), real(r%n_lags, dp)], ref('data/ref/inference_tests.txt', k), tol)
end subroutine check_sdt

subroutine test_paired()
character(len=*), parameter :: f = 'data/ref/inference_paired.txt'
integer :: iu, nrow, nd, i, c, nw, kb, metric
integer, allocatable :: dates(:), asset(:), fd(:), rdt(:), elig(:), grp(:), hor(:)
real(dp), allocatable :: cand(:), refs(:), tgt(:), w(:, :), fam(:), ing(:)
logical, allocatable :: sel(:)
type(paired_lag_test_row), allocatable :: rows(:), all_rows(:), sub(:)
type(paired_all_lags_row), allocatable :: joint(:)
integer :: horizon(3) = [1, 3, 1], offs(3) = [1, 3, 1], mind(3) = [12, 8, 12], minb(3) = [6, 6, 100]
integer :: ndraws(3) = [199, 149, 99]
character(len=3) :: pc
character(len=*), parameter :: mtag(2) = ['ic                ', 'beta_per_signal_sd']
open (newunit=iu, file='data/ref/inference_paired_panel.txt', status='old', action='read')
read (iu, *) nrow, nd
allocate (dates(nd), asset(nrow), fd(nrow), rdt(nrow), elig(nrow), grp(nrow), hor(nrow), &
   cand(nrow), refs(nrow), tgt(nrow))
read (iu, *) dates
do i = 1, nrow
   read (iu, *) asset(i), fd(i), rdt(i), elig(i), cand(i), refs(i), tgt(i), grp(i), hor(i)
end do
close (iu)
allocate (all_rows(0))
do c = 1, 3
   write (pc, "('pc',i0)") c
   block
      character(len=64) :: wf
      write (wf, "('data/ref/inference_paired_weights',i0,'.txt')") c
      open (newunit=iu, file=trim(wf), status='old', action='read')
      read (iu, *) nw, kb
      if (allocated(w)) deallocate (w)
      allocate (w(nw, kb))
      do i = 1, nw
         read (iu, *) w(i, :)
      end do
      close (iu)
   end block
   sel = hor == horizon(c)
   if (nw > 0) then
      rows = compute_paired_lag_tests(pack(asset, sel), pack(fd, sel), pack(rdt, sel), &
         pack(elig, sel) == 1, pack(cand, sel), pack(refs, sel), pack(tgt, sel), pack(grp, sel), &
         dates, horizon(c), label=horizon(c), offsets=offs(c), min_dates=mind(c), &
         min_block_rows=minb(c), draws=ndraws(c), seed=11, groups=[1, 2], block_weights=w)
   else
      rows = compute_paired_lag_tests(pack(asset, sel), pack(fd, sel), pack(rdt, sel), &
         pack(elig, sel) == 1, pack(cand, sel), pack(refs, sel), pack(tgt, sel), pack(grp, sel), &
         dates, horizon(c), label=horizon(c), offsets=offs(c), min_dates=mind(c), &
         min_block_rows=minb(c), draws=ndraws(c), seed=11, groups=[1, 2])
   end if
   call check_close_arr(pc//'_n_assets', real(rows%n_assets, dp), ref(f, pc//'_n_assets'))
   call check_close_arr(pc//'_candidate_median', rows%candidate_median, ref(f, pc//'_candidate_median'), tol)
   call check_close_arr(pc//'_reference_median', rows%reference_median, ref(f, pc//'_reference_median'), tol)
   call check_close_arr(pc//'_effect', rows%effect, ref(f, pc//'_effect'), tol)
   call check_close_arr(pc//'_time_blocks', real(rows%time_blocks, dp), ref(f, pc//'_time_blocks'))
   call check_close_arr(pc//'_min_block_rows', rows%min_block_rows, ref(f, pc//'_min_block_rows'))
   call check_close_arr(pc//'_max_block_rows', rows%max_block_rows, ref(f, pc//'_max_block_rows'))
   call check_close_arr(pc//'_draws', real(rows%draws, dp), ref(f, pc//'_draws'))
   call check_close_arr(pc//'_undefined_draws', real(rows%undefined_draws, dp), ref(f, pc//'_undefined_draws'))
   call check_close_arr(pc//'_ci95_low', rows%ci95_low, ref(f, pc//'_ci95_low'), tol)
   call check_close_arr(pc//'_ci95_high', rows%ci95_high, ref(f, pc//'_ci95_high'), tol)
   call check_close_arr(pc//'_p_one_sided', rows%p_one_sided, ref(f, pc//'_p_one_sided'), tol)
   call check_close_arr(pc//'_group', real(rows%group, dp), ref(f, pc//'_group'))
   call check_close_arr(pc//'_metric', real(rows%metric, dp), ref(f, pc//'_metric'))
   call check_close_arr(pc//'_status', real(rows%status, dp), ref(f, pc//'_status'))
   if (c <= 2) all_rows = [all_rows, rows]
end do
! the internal generator path (no recorded weights) runs and gives valid p-values
sel = hor == 1
rows = compute_paired_lag_tests(pack(asset, sel), pack(fd, sel), pack(rdt, sel), &
   pack(elig, sel) == 1, pack(cand, sel), pack(refs, sel), pack(tgt, sel), pack(grp, sel), &
   dates, 1, draws=199, seed=11)
call check_true('paired internal rng p-values in (0, 1]', &
   all(rows%p_one_sided > 0.0_dp .and. rows%p_one_sided <= 1.0_dp))
! adjust_paired_tests per metric over the two horizons
do metric = 1, 2
   sub = pack(all_rows, all_rows%metric == metric)
   call adjust_paired_tests(sub, fam, ing, joint)
   call check_close_arr('adj_'//trim(mtag(metric))//'_family', fam, &
      ref(f, 'adj_'//trim(mtag(metric))//'_family'), tol)
   call check_close_arr('adj_'//trim(mtag(metric))//'_in_group', ing, &
      ref(f, 'adj_'//trim(mtag(metric))//'_in_group'), tol)
   call check_close_arr('adj_'//trim(mtag(metric))//'_joint', [real(joint%group, dp), &
      real(joint%n_lags, dp), real(joint%n_tested, dp), real(joint%positive_lags, dp), &
      joint%p_all_lags, joint%p_all_lags_holm], ref(f, 'adj_'//trim(mtag(metric))//'_joint'), tol)
end do
end subroutine test_paired

real(dp) function ref1(file, k)
character(len=*), intent(in) :: file, k
real(dp), allocatable :: v(:)
v = ref(file, k)
ref1 = v(1)
end function ref1

function ref(file, k) result(v)
! values of the line 'k n v1 ... vn' of a reference file
character(len=*), intent(in) :: file, k
real(dp), allocatable :: v(:)
character(len=:), allocatable :: line
integer :: iu, ios, n
open (newunit=iu, file=file, status='old', action='read')
do
   call read_long_line(iu, line, ios)
   if (ios /= 0) exit
   if (len(line) > len(k)) then
      if (line(1:len(k) + 1) == k//' ') then
         read (line(len(k) + 2:), *) n
         allocate (v(n))
         read (line(len(k) + 2:), *) n, v
         close (iu)
         return
      end if
   end if
end do
close (iu)
print *, 'missing reference key ', k
allocate (v(0))
end function ref

subroutine read_long_line(iu, line, ios)
integer, intent(in) :: iu
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: ios
character(len=4096) :: buf
integer :: sz
line = ''
do
   read (iu, "(a)", advance='no', iostat=ios, size=sz) buf
   line = line//buf(1:sz)
   if (ios /= 0) exit
end do
if (is_iostat_eor(ios)) ios = 0
end subroutine read_long_line

end program test_inference
