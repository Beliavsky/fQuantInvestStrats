! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/regimes/ewma.py: regime-time EWMA moments, conditional means and betas whose
! EWMA recursion runs over each regime's own return stream (seeded at the stream mean,
! InitType.MEAN), so past crises keep their weight in the Bear moments.
!
! Inputs follow qis_regime_partition (x(t, n), regime_id 0-based with -1 unclassified,
! num_regimes, benchmark column index); the EWMA engine is qis_ewm.
module qis_regime_ewma
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_ewm, only: compute_ewm, compute_ewm_covar, INIT_MEAN
use qis_regime_partition, only: regime_rows, count_unique
implicit none
private
public :: compute_regime_ewm_avg, compute_regime_ewm_betas

contains

function compute_regime_ewm_avg(x, regime_id, num_regimes, span) result(avg)
! compute_regime_ewm_avg: (num_regimes, n) last EWMA value of each regime's stream of every
! column (span default 40, in regime-time periods); a regime without periods gives NaN
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: regime_id(:), num_regimes
real(dp), intent(in), optional :: span
real(dp), allocatable :: avg(:, :)
real(dp), allocatable :: e(:, :)
integer, allocatable :: rows(:)
real(dp) :: sp
integer :: s
sp = 40.0_dp
if (present(span)) sp = span
allocate (avg(num_regimes, size(x, 2)))
avg = nan()
do s = 1, num_regimes
   rows = regime_rows(regime_id, s - 1)
   if (size(rows) == 0) cycle
   e = compute_ewm(x(rows, :), span=sp, init_type=INIT_MEAN)
   avg(s, :) = e(size(rows), :)
end do
end function compute_regime_ewm_avg

subroutine compute_regime_ewm_betas(x, regime_id, num_regimes, benchmark, betas, idio_vars, &
   span, asset_index)
! compute_regime_ewm_betas: per-regime betas cov(x, y)/var(x) of the regime-time EWMA
! covariance of the demeaned pair (seeded at the sample covariance, means at their EWMA), and
! the calendar-time EWMA of the squared pooled residuals (per period, not annualised).
! betas(n_assets, num_regimes), idio_vars(n_assets) for the non-benchmark columns in panel
! order (asset_index). NaN betas for a constant benchmark within a regime, a non-positive EWMA
! benchmark variance or an asset without observations in the regime
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: regime_id(:), num_regimes, benchmark
real(dp), allocatable, intent(out) :: betas(:, :), idio_vars(:)
real(dp), intent(in), optional :: span
integer, allocatable, intent(out), optional :: asset_index(:)
real(dp), allocatable :: xb(:), y(:), xy(:, :), resid(:, :), r(:), e(:), covar0(:, :)
real(dp) :: covar(2, 2), sp, xm, ym, beta
integer, allocatable :: rows(:), assets(:), crow(:)
integer :: s, k, j, nr, i
sp = 40.0_dp
if (present(span)) sp = span
assets = pack([(j, j=1, size(x, 2))], [(j /= benchmark, j=1, size(x, 2))])
if (present(asset_index)) asset_index = assets
crow = pack([(i, i=1, size(x, 1))], regime_id >= 0)   ! classified rows, calendar order
allocate (betas(size(assets), num_regimes), idio_vars(size(assets)))
betas = nan()
allocate (resid(size(x, 1), size(assets)))
resid = nan()
do s = 1, num_regimes
   rows = regime_rows(regime_id, s - 1)
   nr = size(rows)
   if (nr == 0) cycle
   xb = x(rows, benchmark)
   e = compute_ewm(xb, span=sp, init_type=INIT_MEAN)
   xm = e(nr)
   if (count_unique(xb) < 2) cycle
   do k = 1, size(assets)
      j = assets(k)
      y = x(rows, j)
      if (all(is_nan(y))) cycle
      e = compute_ewm(y, span=sp, init_type=INIT_MEAN)
      ym = e(nr)
      allocate (xy(nr, 2))
      xy(:, 1) = xb - xm
      xy(:, 2) = y - ym
      covar0 = matmul(transpose(xy), xy)/real(nr, dp)
      covar = compute_ewm_covar(xy, span=sp, covar0=covar0)
      if (covar(1, 1) > 0.0_dp) then
         beta = covar(1, 2)/covar(1, 1)
      else
         beta = nan()
      end if
      betas(k, s) = beta
      resid(rows, k) = y - (ym - beta*xm) - beta*xb
      deallocate (xy)
   end do
end do
do k = 1, size(assets)
   r = resid(crow, k)
   r = pack(r, .not. is_nan(r))
   if (size(r) == 0) then
      idio_vars(k) = nan()
   else
      e = compute_ewm(r**2, span=sp, init_type=INIT_MEAN)
      idio_vars(k) = e(size(r))
   end if
end do
end subroutine compute_regime_ewm_betas

end module qis_regime_ewma
