! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/regimes/nulls.py: the Gaussian and Student-t nulls of the regime Sharpe
! decomposition. Under a joint Gaussian (or Student-t) null every regime contribution is
! sr_s = p_s SR + rho k_s with k_s = sqrt(af) E[Z 1{Z in bucket s}]; the convexity premium is
! the realised lowest-bucket contribution less its null, CP = sr_Bear - (p SR - kappa rho).
!
! Python's nu: Optional[float] is the optional argument nu (absent = Gaussian null);
! calibrate_student_t_nu returns NaN where Python returns None. Series indexed by regime id
! are arrays in bucket order (ids from get_regime_ids of qis_regime_partition).
module qis_regime_nulls
use qis_kinds, only: dp, nan, is_nan, qis_error, str
use qis_stats, only: norm_ppf, norm_pdf, t_ppf, student_t_pdf
use qis_regime_partition, only: get_partition_quantiles, get_regime_probabilities, is_symmetric
implicit none
private
public :: edge_densities, compute_regime_null_loadings, compute_regime_kappa, &
   calibrate_student_t_nu, compute_null_regime_contributions, compute_convexity_premium, &
   compute_portfolio_bear_sharpe, overlay_blend_frontier_t, compute_overlay_blend_frontier

! result of compute_overlay_blend_frontier: one entry per overlay weight
type :: overlay_blend_frontier_t
   real(dp), allocatable :: overlay_weight(:), portfolio_vol(:), sharpe(:), benchmark_corr(:), &
      bear_sharpe(:)
end type overlay_blend_frontier_t

contains

function edge_densities(q, nu) result(g)
! _edge_densities: truncated first-moment kernel at each partition edge, zero at the two
! infinite ends: phi(z) for the Gaussian, (nu + t^2)/(nu - 1) f_nu(t) for Student-t; a
! symmetric partition takes its upper half as the mirror image of the lower half
real(dp), intent(in) :: q(:)
real(dp), intent(in), optional :: nu
real(dp) :: g(size(q))
real(dp) :: z, t_q
integer :: i, n
n = size(q)
g = 0.0_dp
do i = 2, n - 1
   if (.not. present(nu)) then
      if (q(i) >= 0.5_dp) then
         z = norm_ppf(q(i))
      else
         z = -norm_ppf(1.0_dp - q(i))
      end if
      g(i) = norm_pdf(z)
   else
      t_q = t_ppf(q(i), nu)
      g(i) = (nu + t_q**2)/(nu - 1.0_dp)*student_t_pdf(t_q, nu)
   end if
end do
if (is_symmetric(q)) then
   do i = 2, n - 1
      if (q(i) > 0.5_dp) g(i) = g(n + 1 - i)
   end do
end if
end function edge_densities

function compute_regime_null_loadings(af, q, nu) result(loadings)
! compute_regime_null_loadings: correlation loading k_s of each regime contribution under the
! Gaussian (nu absent) or unit-variance Student-t null; the loadings sum to zero
real(dp), intent(in) :: af
real(dp), intent(in), optional :: q(:), nu
real(dp), allocatable :: loadings(:), qq(:), g(:)
integer :: n
if (.not. (af > 0.0_dp)) call qis_error('af must be positive')
if (present(nu)) then
   if (.not. (nu > 2.0_dp)) call qis_error('nu must exceed 2 for a finite-variance t null')
end if
qq = get_partition_quantiles(q)
n = size(qq)
g = edge_densities(qq, nu)
loadings = sqrt(af)*(g(1:n - 1) - g(2:n))
if (present(nu)) loadings = loadings/sqrt(nu/(nu - 2.0_dp))
end function compute_regime_null_loadings

real(dp) function compute_regime_kappa(af, tail_prob, nu) result(kappa)
! compute_regime_kappa: kappa of the symmetric three-bucket partition (tail_prob default 0.16),
! minus the Bear loading
real(dp), intent(in) :: af
real(dp), intent(in), optional :: tail_prob, nu
real(dp) :: tp, l(3)
tp = 0.16_dp
if (present(tail_prob)) tp = tail_prob
if (.not. (tp > 0.0_dp .and. tp < 0.5_dp)) call qis_error('tail_prob must be in (0, 0.5)')
l = compute_regime_null_loadings(af, [0.0_dp, tp, 1.0_dp - tp, 1.0_dp], nu)
kappa = -l(1)
end function compute_regime_kappa

real(dp) function calibrate_student_t_nu(excess_kurtosis, min_nu) result(nu)
! calibrate_student_t_nu: nu = max(4 + 6/kurt, min_nu) (min_nu default 4.5); NaN (Python None)
! when the excess kurtosis is not positive
real(dp), intent(in) :: excess_kurtosis
real(dp), intent(in), optional :: min_nu
real(dp) :: mn
mn = 4.5_dp
if (present(min_nu)) mn = min_nu
if (.not. (excess_kurtosis > 0.0_dp)) then
   nu = nan()
else
   nu = max(4.0_dp + 6.0_dp/excess_kurtosis, mn)
end if
end function calibrate_student_t_nu

function compute_null_regime_contributions(sr, rho, af, q, nu) result(contrib)
! compute_null_regime_contributions: p_s SR + rho k_s, which sum to SR
real(dp), intent(in) :: sr, rho, af
real(dp), intent(in), optional :: q(:), nu
real(dp), allocatable :: contrib(:)
if (.not. (rho >= -1.0_dp .and. rho <= 1.0_dp)) call qis_error('rho must be in [-1, 1]')
contrib = get_regime_probabilities(q)*sr + compute_regime_null_loadings(af, q, nu)*rho
end function compute_null_regime_contributions

real(dp) function compute_convexity_premium(sr_bear, sr, rho, af, tail_prob, nu) result(cp)
! compute_convexity_premium: sr_bear - (tail_prob SR - kappa rho)
real(dp), intent(in) :: sr_bear, sr, rho, af
real(dp), intent(in), optional :: tail_prob, nu
real(dp) :: tp, kappa
tp = 0.16_dp
if (present(tail_prob)) tp = tail_prob
kappa = compute_regime_kappa(af, tp, nu)
cp = sr_bear - (tp*sr - kappa*rho)
end function compute_convexity_premium

real(dp) function compute_portfolio_bear_sharpe(weights, vols, srs, rhos, premia, &
   portfolio_vol, af, tail_prob) result(bear)
! compute_portfolio_bear_sharpe: aggregation identity
! p SR_p - kappa rho_p + sum_i (w_i sigma_i / sigma_p) CP_i
real(dp), intent(in) :: weights(:), vols(:), srs(:), rhos(:), premia(:), portfolio_vol, af
real(dp), intent(in), optional :: tail_prob
real(dp) :: tp, kappa, sr_p, rho_p, premium_p
real(dp) :: rw(size(weights))
integer :: n
n = size(weights)
if (size(vols) /= n .or. size(srs) /= n .or. size(rhos) /= n .or. size(premia) /= n) &
   call qis_error('compute_portfolio_bear_sharpe: inputs must share one shape')
if (.not. (portfolio_vol > 0.0_dp)) call qis_error('portfolio_vol must be positive')
tp = 0.16_dp
if (present(tail_prob)) tp = tail_prob
kappa = compute_regime_kappa(af, tp)
rw = weights*vols/portfolio_vol
sr_p = sum(rw*srs)
rho_p = sum(rw*rhos)
premium_p = sum(rw*premia)
bear = tp*sr_p - kappa*rho_p + premium_p
end function compute_portfolio_bear_sharpe

function compute_overlay_blend_frontier(sr_b, vol_b, sr_a, vol_a, rho, af, premium_a, &
   overlay_weights, tail_prob) result(f)
! compute_overlay_blend_frontier: closed-form frontier of the funded blends (1 - x) benchmark
! + x overlay; overlay_weights default 0, 0.05, ..., 1 (np.linspace(0, 1, 21))
real(dp), intent(in) :: sr_b, vol_b, sr_a, vol_a, rho, af
real(dp), intent(in), optional :: premium_a, overlay_weights(:), tail_prob
type(overlay_blend_frontier_t) :: f
real(dp), allocatable :: x(:), mu(:)
real(dp) :: pa, tp, kappa, step
integer :: i
pa = 0.0_dp
if (present(premium_a)) pa = premium_a
tp = 0.16_dp
if (present(tail_prob)) tp = tail_prob
if (present(overlay_weights)) then
   x = overlay_weights
else
   allocate (x(21))
   step = 1.0_dp/20.0_dp
   do i = 1, 21
      x(i) = real(i - 1, dp)*step
   end do
   x(21) = 1.0_dp
end if
kappa = compute_regime_kappa(af, tp)
mu = (1.0_dp - x)*sr_b*vol_b + x*sr_a*vol_a
f%overlay_weight = x
f%portfolio_vol = sqrt(((1.0_dp - x)*vol_b)**2 + (x*vol_a)**2 &
   + 2.0_dp*x*(1.0_dp - x)*rho*vol_a*vol_b)
f%sharpe = mu/f%portfolio_vol
f%benchmark_corr = ((1.0_dp - x)*vol_b + x*rho*vol_a)/f%portfolio_vol
f%bear_sharpe = tp*f%sharpe - kappa*f%benchmark_corr + x*vol_a/f%portfolio_vol*pa
end function compute_overlay_blend_frontier

end module qis_regime_nulls
