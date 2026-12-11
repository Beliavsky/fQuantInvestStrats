! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/forward_return_targets.py: realised forward returns over windows of
! a decision calendar, with the factor payoff at frozen formation exposures deducted.
! One call handles one native cadence and at most one adjustment; the Python mapping of
! several cadences / adjustments corresponds to several calls.
module qis_forward_return_targets
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, qis_warn
use qis_dates, only: date_range, searchsorted_left, searchsorted_right
implicit none
private
public :: fwd_target_t, compute_forward_return_targets, FTS_NATIVE_ENDPOINTS, &
   FTS_MISSING_RETURN, FTS_MISSING_SNAPSHOT, FTS_MISSING_FACTOR_RETURN, FTS_MISSING_LOADING, &
   FTS_OK, NO_DATE

! ForwardTargetStatus
integer, parameter :: FTS_NATIVE_ENDPOINTS = 1, FTS_MISSING_RETURN = 2, &
   FTS_MISSING_SNAPSHOT = 3, FTS_MISSING_FACTOR_RETURN = 4, FTS_MISSING_LOADING = 5, FTS_OK = 6
integer, parameter :: NO_DATE = -huge(1)   ! NaT

type :: fwd_target_t
   integer :: horizon = 0, formation_date = 0, realisation_date = 0, asset = 0
   real(dp) :: raw = 0.0_dp
   integer :: raw_status = FTS_OK
   ! adjustment columns (k, k_explained, k_snapshot_date, k_status)
   real(dp) :: residual = 0.0_dp, explained = 0.0_dp
   integer :: snapshot_date = NO_DATE, status = FTS_OK
end type fwd_target_t

contains

function compute_forward_return_targets(decision_dates, freq, inc_dates, increments, horizons, &
   factor_dates, factor_increments, snapshot_dates, loadings) result(rows)
! compute_forward_return_targets: one row per scheduled window and asset.
! increments(t, n) are end-labelled additive asset increments on the native grid freq;
! factor_increments(t, K) the factor increments of the adjustment and loadings(n, K, s) the
! asset-by-factor exposures available from snapshot_dates(s)
integer, intent(in) :: decision_dates(:), inc_dates(:)
character(len=*), intent(in) :: freq
real(dp), intent(in) :: increments(:, :)
integer, intent(in), optional :: horizons(:)
integer, intent(in), optional :: factor_dates(:), snapshot_dates(:)
real(dp), intent(in), optional :: factor_increments(:, :), loadings(:, :, :)
type(fwd_target_t), allocatable :: rows(:)
type(fwd_target_t), allocatable :: buf(:)
integer, allocatable :: h(:), grid(:)
integer :: ih, j, a, n, nrow, opening, closing, s, k
real(dp), allocatable :: raw(:), payoff(:)
real(dp) :: expl
logical :: aligned, adjust, any_aligned, payoff_ok
if (present(horizons)) then
   h = horizons
else
   h = [1, 2, 3, 6]
end if
if (any(h < 1)) call qis_error('horizons must be distinct positive integers')
if (any(decision_dates(2:) <= decision_dates(:size(decision_dates) - 1))) &
   call qis_error('decision_dates must be ordered, unique and without NaT')
adjust = present(factor_dates) .and. present(factor_increments) .and. &
   present(snapshot_dates) .and. present(loadings)
n = size(increments, 2)
allocate (buf(max(1, n*size(decision_dates)*size(h))))
nrow = 0
do ih = 1, size(h)
   any_aligned = .false.
   do j = 1, size(decision_dates) - h(ih), h(ih)
      opening = decision_dates(j)
      closing = decision_dates(j + h(ih))
      grid = date_range(opening, closing, freq)
      aligned = .false.
      if (size(grid) >= 2) aligned = grid(1) == opening .and. grid(size(grid)) == closing &
         .and. has_date(inc_dates, opening) .and. has_date(inc_dates, closing)
      allocate (raw(n))
      if (aligned) then
         any_aligned = .true.
         raw = window_total(inc_dates, increments, grid(2:))
      else
         raw = nan()
      end if
      ! adjustment: latest snapshot at or before formation, held across the window
      s = 0
      payoff_ok = .false.
      if (adjust) then
         s = searchsorted_right(snapshot_dates, opening)
         if (s >= 1 .and. aligned) then
            payoff = window_total(factor_dates, factor_increments, grid(2:))
            payoff_ok = all(is_finite(payoff))
         end if
      end if
      do a = 1, n
         nrow = nrow + 1
         buf(nrow)%horizon = h(ih)
         buf(nrow)%formation_date = opening
         buf(nrow)%realisation_date = closing
         buf(nrow)%asset = a
         buf(nrow)%raw = raw(a)
         if (.not. aligned) then
            buf(nrow)%raw_status = FTS_NATIVE_ENDPOINTS
         else if (is_finite(raw(a))) then
            buf(nrow)%raw_status = FTS_OK
         else
            buf(nrow)%raw_status = FTS_MISSING_RETURN
         end if
         if (adjust) then
            expl = nan()
            if (s >= 1) then
               buf(nrow)%snapshot_date = snapshot_dates(s)
               if (payoff_ok) then
                  expl = 0.0_dp
                  do k = 1, size(payoff)
                     expl = expl + loadings(a, k, s)*payoff(k)
                  end do
                  if (is_finite(expl)) then
                     buf(nrow)%status = FTS_OK
                  else
                     buf(nrow)%status = FTS_MISSING_LOADING
                     expl = nan()
                  end if
               else
                  buf(nrow)%status = FTS_MISSING_FACTOR_RETURN
               end if
            else
               buf(nrow)%snapshot_date = NO_DATE
               buf(nrow)%status = FTS_MISSING_SNAPSHOT
            end if
            buf(nrow)%explained = expl
            buf(nrow)%residual = raw(a) - expl
            if (buf(nrow)%raw_status /= FTS_OK) buf(nrow)%status = buf(nrow)%raw_status
         end if
      end do
      deallocate (raw)
   end do
   if (.not. any_aligned .and. n > 0) call qis_warn('No aligned native window for cadence '// &
      trim(freq))
end do
rows = buf(1:nrow)
contains
logical function has_date(dates, d)
   integer, intent(in) :: dates(:), d
   integer :: kk
   kk = searchsorted_left(dates, d)
   has_date = .false.
   if (kk <= size(dates)) has_date = dates(kk) == d
end function has_date
function window_total(dates, x, ends) result(tot)
   ! sum of increments at the window end dates; a missing date or value gives NaN
   integer, intent(in) :: dates(:), ends(:)
   real(dp), intent(in) :: x(:, :)
   real(dp) :: tot(size(x, 2))
   integer :: ii, kk
   tot = 0.0_dp
   do ii = 1, size(ends)
      kk = searchsorted_left(dates, ends(ii))
      if (kk <= size(dates)) then
         if (dates(kk) == ends(ii)) then
            tot = tot + x(kk, :)
            cycle
         end if
      end if
      tot = nan()
   end do
end function window_total
end function compute_forward_return_targets

end module qis_forward_return_targets
