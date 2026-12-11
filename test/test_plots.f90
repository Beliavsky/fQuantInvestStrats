! checks that the qis_plots SVG writers produce complete files
program test_plots
use qis_kinds, only: dp
use qis_timeseries, only: tseries, read_csv
use qis_returns, only: to_returns
use qis_plots
use test_utils
implicit none
type(tseries) :: p, r
p = read_csv('data/prices.csv')
r = to_returns(p)
call plot_prices('tp_navs.svg', p%dates, p%x, p%names, af=252.0_dp)
call plot_rolling_drawdowns('tp_dd.svg', p%dates, p%x, p%names)
call plot_bars('tp_bars.svg', reshape([1.0_dp, -2.0_dp, 3.0_dp, 0.5_dp], [2, 2]), ['a', 'b'], ['x', 'y'])
call plot_heatmap('tp_heat.svg', reshape([1.0_dp, -2.0_dp, 3.0_dp, 0.5_dp], [2, 2]), ['r1', 'r2'], ['c1', 'c2'])
call plot_scatter('tp_scatter.svg', r%x(:, 1), r%x(:, 2))
call plot_histogram('tp_hist.svg', r%x, p%names)
call check_svg('tp_navs.svg'); call check_svg('tp_dd.svg'); call check_svg('tp_bars.svg')
call check_svg('tp_heat.svg'); call check_svg('tp_scatter.svg'); call check_svg('tp_hist.svg')
call execute_command_line('rm -f tp_*.svg')
call report('test_plots')
contains
subroutine check_svg(f)
character(len=*), intent(in) :: f
character(len=4096) :: line, last
integer :: u, ios, n
open (newunit=u, file=f, status='old', iostat=ios)
call check_true(f//' exists', ios == 0)
if (ios /= 0) return
n = 0
do
   read (u, '(a)', iostat=ios) line
   if (ios /= 0) exit
   n = n + 1
   last = line
end do
close (u)
call check_true(f//' complete', n > 3 .and. trim(last) == '</svg>')
end subroutine check_svg
end program test_plots
