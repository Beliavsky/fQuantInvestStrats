! compares qis_signal_ic_model with qis.perfstats.signal_ic_model
program test_signal_ic_model
use qis_kinds, only: dp
use qis_signal_ic_model
use test_utils
implicit none
type(signal_portfolio_model_t) :: r
type(signal_moments_t) :: g
real(dp) :: v(15), x, vr(5), gm(2), inp(4*3 + 64), joint(8, 8)
integer :: iu, k
integer, parameter :: na(3) = [10, 1, 50]
real(dp), parameter :: args(6, 3) = reshape([0.3_dp, 0.4_dp, 0.05_dp, 0.01_dp, 0.2_dp, 0.1_dp, &
   0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.01_dp, 0.2_dp, 0.03_dp, -0.002_dp, -0.5_dp, 0.3_dp], [6, 3])
open (newunit=iu, file='data/ref/signal_ic_model.txt', status='old')
do k = 1, 3
   read (iu, *) v
   r = compute_signal_portfolio(na(k), args(1, k), args(2, k), args(3, k), args(4, k), &
      signal_mean=args(5, k), return_mean=args(6, k))
   call check_close_arr('signal portfolio', [r%portfolio%mean, r%portfolio%variance, &
      moments_sharpe(r%portfolio, 12.0_dp), r%timing%mean, r%timing%variance, &
      moments_sharpe(r%timing, 12.0_dp), r%selection%mean, r%selection%variance, &
      moments_sharpe(r%selection, 12.0_dp), r%active%mean, r%active%variance, &
      moments_sharpe(r%active, 12.0_dp), r%effective_breadth, r%timing_correlation, &
      r%selection_correlation], v, 1.0e-12_dp)
end do
read (iu, *) x
call check_close('sharpe limit', compute_signal_sharpe_limit(0.3_dp, 0.4_dp, 0.05_dp, 0.01_dp, &
   periods_per_year=12.0_dp), x, 1.0e-13_dp)
read (iu, *) x
call check_close('breadth', compute_signal_effective_breadth(20, 0.12_dp), x, 1.0e-13_dp)
read (iu, *) x
call check_close('rank ic', compute_expected_dated_rank_ic(30, 0.2_dp), x, 1.0e-13_dp)
read (iu, *) x
call check_close('pnl autocorr', compute_signal_pnl_autocorrelation(0.1_dp, 0.8_dp, 0.3_dp, 3), &
   x, 1.0e-13_dp)
read (iu, *) vr
call check_close_arr('variance ratio', [compute_signal_variance_ratio(0.1_dp, 0.8_dp, 0.3_dp, 12), &
   compute_signal_variance_ratio(0.1_dp, 0.8_dp, 0.3_dp), &
   compute_signal_variance_ratio(0.1_dp, 0.9995_dp, 0.3_dp, 2), &
   compute_signal_variance_ratio(0.1_dp, 0.5_dp, 0.3_dp, 1), &
   compute_signal_variance_ratio(0.1_dp, 0.99_dp, 0.3_dp, 24)], vr, 1.0e-12_dp)
read (iu, *) gm
read (iu, *) inp
close (iu)
joint = reshape(inp(13:), [8, 8])
g = compute_gaussian_signal_moments(inp(1:4), joint(1:4, 1:4), joint(5:8, 5:8), joint(1:4, 5:8), &
   signal_mean=inp(5:8), return_mean=inp(9:12))
call check_close_arr('gaussian moments', [g%mean, g%variance], gm, 1.0e-12_dp)
call report('test_signal_ic_model')
end program test_signal_ic_model
