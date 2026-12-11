program bench
! Speed benchmark of the Fortran translation, the counterpart of python/bench_qis.py (which
! writes the data sets data/bench/prices_{M,L}.csv and boot_idx_{S,M,L}.txt; S is
! data/prices.csv). The same cases are timed in the same way: one warm-up call (first_ms),
! then repeated calls until at least min_reps calls and min_sec seconds (at most max_reps),
! reporting the median; a checksum of each result is written for comparison with Python.
! Run from the project root:  bench [sets=S,M,L] [min_sec=1.0]
! Output: data/bench/fortran_times.csv and data/bench/fortran_env.txt
use, intrinsic :: iso_fortran_env, only: int64, compiler_version, compiler_options
use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv
use qis_returns, only: to_returns
use qis_ewm, only: compute_ewm, compute_ewm_vol, compute_ewm_covar_tensor
use qis_perf_stats, only: perf_table_t, compute_ra_perf_table, perf_stat_names
use qis_backtester, only: portfolio_data_t, backtest_model_portfolio
use qis_corr_cov_matrix, only: estimate_rolling_ewma_covar
use qis_bootstrap, only: bootstrap_price_data
implicit none
integer, parameter :: ncase = 8, tensor_max_n = 25, min_reps = 3, max_reps = 200
character(len=*), parameter :: bdir = 'data/bench'
character(len=40) :: case_names(ncase)
character(len=24), parameter :: perf_cols(4) = [character(len=24) :: 'Sharpe (rf=0)', 'Vol', &
   'Max DD', 'Skewness']
character(len=64) :: arg
character(len=:), allocatable :: sets, key
type(tseries) :: prices, rt
type(perf_table_t) :: pt
type(portfolio_data_t) :: pdat
real(dp), allocatable :: r(:, :), w(:), a2(:, :), a3(:, :, :), cv(:, :, :)
integer, allocatable :: idx(:, :), cdates(:)
real(dp) :: min_sec, chk, first, med
integer :: ou, ic, nrep, p, n
logical :: ran

sets = 'S,M,L'
min_sec = 1.0_dp
if (command_argument_count() >= 1) then
   call get_command_argument(1, arg)
   sets = trim(arg)
end if
if (command_argument_count() >= 2) then
   call get_command_argument(2, arg)
   read (arg, *) min_sec
end if

open (newunit=ou, file=bdir//'/fortran_env.txt', status='replace', action='write')
write (ou, '(a)') compiler_version()
write (ou, '(a)') compiler_options()
close (ou)

open (newunit=ou, file=bdir//'/fortran_times.csv', status='replace', action='write')
write (ou, '(a)') 'set,t,n,case,median_ms,first_ms,reps,checksum'
do while (len(sets) > 0)
   p = index(sets, ',')
   if (p == 0) then
      key = sets
      sets = ''
   else
      key = sets(1:p - 1)
      sets = sets(p + 1:)
   end if
   if (key == 'S') then
      prices = read_csv('data/prices.csv')
   else
      prices = read_csv(bdir//'/prices_'//key//'.csv')
   end if
   call read_indices(bdir//'/boot_idx_'//key//'.txt', idx)
   n = size(prices%x, 2)
   rt = to_returns(prices)
   r = rt%x
   w = [(1.0_dp/n, ic = 1, n)]
   call set_case_names(size(idx, 2))
   print '(a,i0,a,i0)', '--- set '//key//': ', size(prices%x, 1), ' x ', n
   do ic = 1, ncase
      call time_case(ic, ran, first, med, nrep, chk)
      if (.not. ran) cycle
      print '(a36,f13.3,a,f11.3,a,i0,a,es20.12)', case_names(ic), 1.0e3_dp*med, ' ms  (first ', &
         1.0e3_dp*first, ' ms, ', nrep, ' reps)  checksum ', chk
      write (ou, '(a,",",i0,",",i0,",",a,",",es14.7,",",es14.7,",",i0,",",es25.17)') key, &
         size(prices%x, 1), n, trim(case_names(ic)), 1.0e3_dp*med, 1.0e3_dp*first, nrep, chk
      flush (ou)
   end do
end do
close (ou)

contains

subroutine set_case_names(nboot)
integer, intent(in) :: nboot
write (case_names(8), '(a,i0,a)') 'bootstrap_price_data ', nboot, ' paths'
case_names(1:7) = [character(len=40) :: 'to_returns', 'compute_ewm span=30', 'compute_ewm_vol', &
   'compute_ewm_covar_tensor', 'compute_ra_perf_table', 'backtest_model_portfolio QE', &
   'estimate_rolling_ewma_covar ME']
end subroutine set_case_names

subroutine run_case(ic, chk)
! one call of case ic; chk is the checksum of its result
integer, intent(in) :: ic
real(dp), intent(out) :: chk
integer :: j
select case (ic)
case (1)
   rt = to_returns(prices)
   chk = nsum2(rt%x)
case (2)
   a2 = compute_ewm(r, span=30.0_dp)
   chk = nsum2(a2)
case (3)
   a2 = compute_ewm_vol(r)
   chk = nsum2(a2)
case (4)
   a3 = compute_ewm_covar_tensor(r, span=30.0_dp)
   chk = nsum3(a3)
case (5)
   pt = compute_ra_perf_table(prices)
   chk = 0.0_dp
   do j = 1, size(perf_cols)
      chk = chk + nsum1(pt%values(:, findloc(perf_stat_names, perf_cols(j), 1)))
   end do
case (6)
   pdat = backtest_model_portfolio(prices%dates, prices%x, w, rebalancing_freq='QE')
   chk = nsum1(pdat%nav)
case (7)
   call estimate_rolling_ewma_covar(prices, cdates, cv, rebalancing_freq='ME')
   chk = nsum3(cv)
case (8)
   a3 = bootstrap_price_data(prices%x, bootstrapped_indices=idx)
   chk = nsum3(a3)
end select
end subroutine run_case

subroutine time_case(ic, ran, first, med, nrep, chk)
integer, intent(in) :: ic
logical, intent(out) :: ran
real(dp), intent(out) :: first, med, chk
integer, intent(out) :: nrep
real(dp) :: times(max_reps)
integer(int64) :: c0, c1, cs, rate
ran = .not. (ic == 4 .and. size(prices%x, 2) > tensor_max_n)
first = 0.0_dp; med = 0.0_dp; chk = 0.0_dp; nrep = 0
if (.not. ran) return
call system_clock(c0, rate)
call run_case(ic, chk)
call system_clock(c1)
first = real(c1 - c0, dp)/rate
call system_clock(cs)
do
   call system_clock(c0)
   call run_case(ic, chk)
   call system_clock(c1)
   nrep = nrep + 1
   times(nrep) = real(c1 - c0, dp)/rate
   if (nrep >= max_reps) exit
   if (nrep >= min_reps .and. real(c1 - cs, dp)/rate >= min_sec) exit
end do
med = median(times(1:nrep))
end subroutine time_case

real(dp) function median(x)
real(dp), intent(in) :: x(:)
real(dp) :: s(size(x)), v
integer :: i, j, m
s = x
do i = 2, size(s)
   v = s(i)
   j = i - 1
   do while (j >= 1)
      if (s(j) <= v) exit
      s(j + 1) = s(j)
      j = j - 1
   end do
   s(j + 1) = v
end do
m = size(s)
if (mod(m, 2) == 1) then
   median = s((m + 1)/2)
else
   median = 0.5_dp*(s(m/2) + s(m/2 + 1))
end if
end function median

real(dp) function nsum1(x)
real(dp), intent(in) :: x(:)
nsum1 = sum(x, mask=.not. ieee_is_nan(x))
end function nsum1

real(dp) function nsum2(x)
real(dp), intent(in) :: x(:, :)
nsum2 = sum(x, mask=.not. ieee_is_nan(x))
end function nsum2

real(dp) function nsum3(x)
real(dp), intent(in) :: x(:, :, :)
nsum3 = sum(x, mask=.not. ieee_is_nan(x))
end function nsum3

subroutine read_indices(path, idx)
! 'nrows ncols' then the rows of 1-based bootstrap indices
character(len=*), intent(in) :: path
integer, allocatable, intent(out) :: idx(:, :)
integer :: iu, nr, nc, i
open (newunit=iu, file=path, status='old', action='read')
read (iu, *) nr, nc
allocate (idx(nr, nc))
do i = 1, nr
   read (iu, *) idx(i, :)
end do
close (iu)
end subroutine read_indices

end program bench
