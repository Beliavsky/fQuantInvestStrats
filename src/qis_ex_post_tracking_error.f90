! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/risk/ex_post_tracking_error.py: realised EWMA tracking error of a
! portfolio against its benchmark, and tracking-error / information-ratio tables.
module qis_ex_post_tracking_error
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: get_annualization_factor, infer_annualisation_factor
use qis_timeseries, only: tseries, ts_new
use qis_returns, only: to_returns
use qis_np_ops, only: ffill
use qis_ewm, only: compute_ewm_vol
implicit none
private
public :: compute_ewma_realised_tracking_error, compute_te_ir_errors, compute_te_ir_errors_af, &
   compute_info_ratio_table

contains

subroutine compute_ewma_realised_tracking_error(dates, portfolio_nav, benchmark_nav, te_dates, &
   tracking_error, ewma_span, freq, is_log_returns)
! compute_ewma_realised_tracking_error: annualised EWM vol (span ewma_span, default 36, masked
! for the first ewma_span values) of the portfolio-minus-benchmark returns at freq
! (default 'ME'; '' = None). Both navs are on the grid dates
integer, intent(in) :: dates(:)
real(dp), intent(in) :: portfolio_nav(:), benchmark_nav(:)
integer, allocatable, intent(out) :: te_dates(:)
real(dp), allocatable, intent(out) :: tracking_error(:)
integer, intent(in), optional :: ewma_span
character(len=*), intent(in), optional :: freq
logical, intent(in), optional :: is_log_returns
type(tseries) :: navs, returns
real(dp), allocatable :: diff(:)
logical, allocatable :: keep(:), ok(:)
character(len=:), allocatable :: fr
real(dp) :: af
integer :: span
logical :: has_af
span = 36
if (present(ewma_span)) span = ewma_span
fr = 'ME'
if (present(freq)) fr = freq
! concat, dropna(how='all'), ffill
keep = .not. (is_nan(portfolio_nav) .and. is_nan(benchmark_nav))
navs = ts_new(pack(dates, keep), reshape([pack(portfolio_nav, keep), pack(benchmark_nav, keep)], &
   [count(keep), 2]))
navs%x = ffill(navs%x)
returns = to_returns(navs, freq=fr, is_log_returns=is_log_returns, drop_first=.true.)
diff = returns%x(:, 1) - returns%x(:, 2)
ok = .not. is_nan(diff)
te_dates = pack(returns%dates, ok)
diff = pack(diff, ok)
has_af = len_trim(fr) > 0
if (has_af) then
   af = get_annualization_factor(fr)
   tracking_error = compute_ewm_vol(diff, span=real(span, dp), annualize=.true., &
      annualization_factor=af, warmup_period=span)
else
   tracking_error = compute_ewm_vol(diff, span=real(span, dp), annualize=.true., &
      warmup_period=span, dates=te_dates)
end if
end subroutine compute_ewma_realised_tracking_error

subroutine compute_te_ir_errors_af(return_diffs, annualisation_factor, te, ir)
! _compute_te_ir_errors: te = sqrt(af) nanstd (ddof=1), ir = sqrt(af) nanmean / nanstd
real(dp), intent(in) :: return_diffs(:, :), annualisation_factor
real(dp), intent(out) :: te(:), ir(:)
real(dp) :: vol_dt, avg, vol
integer :: j, c
logical :: ok(size(return_diffs, 1))
vol_dt = sqrt(annualisation_factor)
do j = 1, size(return_diffs, 2)
   ok = .not. is_nan(return_diffs(:, j))
   c = count(ok)
   if (c > 0) then
      avg = sum(return_diffs(:, j), mask=ok)/c
   else
      avg = nan()
   end if
   if (c > 1) then
      vol = sqrt(sum((return_diffs(:, j) - avg)**2, mask=ok)/(c - 1))
   else
      vol = nan()
   end if
   if (vol > 0.0_dp) then
      ir(j) = vol_dt*avg/vol
   else
      ir(j) = nan()
   end if
   te(j) = vol_dt*vol
end do
end subroutine compute_te_ir_errors_af

subroutine compute_te_ir_errors(dates, return_diffs, te, ir)
! compute_te_ir_errors: tracking error and information ratio per column, annualised with the
! factor inferred from dates
integer, intent(in) :: dates(:)
real(dp), intent(in) :: return_diffs(:, :)
real(dp), intent(out) :: te(:), ir(:)
call compute_te_ir_errors_af(return_diffs, infer_annualisation_factor(dates), te, ir)
end subroutine compute_te_ir_errors

subroutine compute_info_ratio_table(return_diffs_dict, te_table, ir_table)
! compute_info_ratio_table: te and ir of each asset-class panel as columns (n, n_classes);
! the dictionary values are tseries panels with the same columns
type(tseries), intent(in) :: return_diffs_dict(:)
real(dp), allocatable, intent(out) :: te_table(:, :), ir_table(:, :)
integer :: k, n
n = size(return_diffs_dict(1)%x, 2)
allocate (te_table(n, size(return_diffs_dict)), ir_table(n, size(return_diffs_dict)))
do k = 1, size(return_diffs_dict)
   call compute_te_ir_errors(return_diffs_dict(k)%dates, return_diffs_dict(k)%x, &
      te_table(:, k), ir_table(:, k))
end do
end subroutine compute_info_ratio_table

end module qis_ex_post_tracking_error
