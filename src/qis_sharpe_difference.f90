! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/reports/sharpe_difference.py (compute_sharpe_difference_table):
! paired HAC tests of each portfolio's Sharpe ratio against a base portfolio.
module qis_sharpe_difference
use qis_kinds, only: dp, is_nan, is_finite, qis_error
use qis_dates, only: get_annualization_factor
use qis_timeseries, only: tseries
use qis_returns, only: to_returns
use qis_sharpe_inference, only: sharpe_difference_test, sharpe_diff_test_result
implicit none
private
public :: compute_sharpe_difference_table, sharpe_difference_columns

! columns of the table: Base Sharpe, Portfolio Sharpe, Sharpe difference, HAC SE, HAC z,
! p-value, Observations, HAC lags
character(len=17), parameter :: sharpe_difference_columns(8) = [character(len=17) :: &
   'Base Sharpe', 'Portfolio Sharpe', 'Sharpe difference', 'HAC SE', 'HAC z', 'p-value', &
   'Observations', 'HAC lags']

contains

subroutine compute_sharpe_difference_table(navs, table, rows, base_portfolio_id, freq, af, &
   n_lags, sample_start, sample_end)
! compute_sharpe_difference_table: base_portfolio_id is zero-based as in Python; rows lists the
! (one-based) columns of navs compared with the base, one table row each
type(tseries), intent(in) :: navs
real(dp), allocatable, intent(out) :: table(:, :)
integer, allocatable, intent(out) :: rows(:)
integer, intent(in), optional :: base_portfolio_id, n_lags
character(len=*), intent(in), optional :: freq
real(dp), intent(in), optional :: af
integer, intent(out), optional :: sample_start, sample_end
type(tseries) :: r
type(sharpe_diff_test_result) :: res
character(len=:), allocatable :: f
real(dp) :: a
real(dp), allocatable :: x(:, :)
logical, allocatable :: complete(:)
integer :: b, n, j, k, lags
b = 0
if (present(base_portfolio_id)) b = base_portfolio_id
n = size(navs%x, 2)
if (n < 2) call qis_error('at least two portfolio NAV columns are required')
if (b < 0 .or. b >= n) call qis_error('base_portfolio_id must be a valid zero-based portfolio position')
if (any(.not. is_finite(navs%x) .and. .not. is_nan(navs%x)) .or. &
    any(navs%x <= 0.0_dp .and. .not. is_nan(navs%x))) &
   call qis_error('observed NAVs must be positive and finite')
f = 'ME'
if (present(freq)) f = freq
if (present(af)) then
   a = af
else
   if (len_trim(f) == 0) call qis_error('af is required when freq is empty')
   a = get_annualization_factor(f)
end if
lags = 3
if (present(n_lags)) lags = n_lags
r = to_returns(navs, freq=f, ffill_nans=.false., drop_first=.true.)
complete = all(.not. is_nan(r%x), dim=2)
if (count(complete) < 24) call qis_error('at least 24 common returns are required')
allocate (x(count(complete), n))
do j = 1, n
   x(:, j) = pack(r%x(:, j), complete)
end do
if (present(sample_start)) sample_start = minval(pack(r%dates, complete))
if (present(sample_end)) sample_end = maxval(pack(r%dates, complete))
allocate (table(n - 1, 8), rows(n - 1))
k = 0
do j = 1, n
   if (j == b + 1) cycle
   k = k + 1
   res = sharpe_difference_test(x(:, j), x(:, b + 1), n_lags=lags, af=a)
   rows(k) = j
   table(k, :) = [res%sr2_an, res%sr1_an, res%diff_an, res%se_an, res%t_stat, res%p_value, &
      real(res%n_obs, dp), real(res%n_lags, dp)]
end do
end subroutine compute_sharpe_difference_table

end module qis_sharpe_difference
