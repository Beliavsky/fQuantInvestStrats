! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Probability distributions and moment statistics standing in for the scipy.stats calls of
! the Python code: normal, Student t, chi-square, F, sample skewness / kurtosis, and a
! seedable random number generator for simulations and bootstraps.
module qis_stats
use qis_kinds, only: dp, nan, is_nan, pi, sqrt2, qis_error
implicit none
private
public :: norm_pdf, norm_cdf, norm_sf, norm_ppf, t_cdf, t_sf, t_ppf, t_pvalue_two_sided, &
   chi2_cdf, chi2_sf, f_sf, gammainc_lower, betainc, skew, kurtosis, &
   rng_seed, rng_uniform, rng_normal, rng_normal_vec, rng_int, log_gamma_fn, &
   jarque_bera, norm_logpdf, student_t_pdf

! xorshift128+ style generator state so results do not depend on the compiler's intrinsic RNG
integer, parameter :: i8 = selected_int_kind(18)
integer(i8), save :: s0 = 88172645463325252_i8, s1 = 2463534242_i8
logical, save :: have_spare = .false.
real(dp), save :: spare = 0.0_dp

contains

! ------------------------------------------------------------ normal distribution

elemental real(dp) function norm_pdf(x)
real(dp), intent(in) :: x
norm_pdf = exp(-0.5_dp*x*x)/sqrt(2.0_dp*pi)
end function norm_pdf

elemental real(dp) function norm_logpdf(x)
real(dp), intent(in) :: x
norm_logpdf = -0.5_dp*x*x - 0.5_dp*log(2.0_dp*pi)
end function norm_logpdf

elemental real(dp) function norm_cdf(x)
real(dp), intent(in) :: x
norm_cdf = 0.5_dp*erfc(-x/sqrt2)
end function norm_cdf

elemental real(dp) function norm_sf(x)
real(dp), intent(in) :: x
norm_sf = 0.5_dp*erfc(x/sqrt2)
end function norm_sf

elemental real(dp) function norm_ppf(p) result(x)
! inverse normal cdf: Acklam's rational approximation refined by one Halley step
real(dp), intent(in) :: p
real(dp), parameter :: a(6) = [-3.969683028665376e+01_dp, 2.209460984245205e+02_dp, &
   -2.759285104469687e+02_dp, 1.383577518672690e+02_dp, -3.066479806614716e+01_dp, &
   2.506628277459239e+00_dp]
real(dp), parameter :: b(5) = [-5.447609879822406e+01_dp, 1.615858368580409e+02_dp, &
   -1.556989798598866e+02_dp, 6.680131188771972e+01_dp, -1.328068155288572e+01_dp]
real(dp), parameter :: c(6) = [-7.784894002430293e-03_dp, -3.223964580411365e-01_dp, &
   -2.400758277161838e+00_dp, -2.549732539343734e+00_dp, 4.374664141464968e+00_dp, &
   2.938163982698783e+00_dp]
real(dp), parameter :: d(4) = [7.784695709041462e-03_dp, 3.224671290700398e-01_dp, &
   2.445134137142996e+00_dp, 3.754408661907416e+00_dp]
real(dp), parameter :: plow = 0.02425_dp
real(dp) :: q, r, e, u
if (is_nan(p) .or. p < 0.0_dp .or. p > 1.0_dp) then
   x = nan()
   return
end if
if (p == 0.0_dp) then
   x = -huge(1.0_dp); return
end if
if (p == 1.0_dp) then
   x = huge(1.0_dp); return
end if
if (p < plow) then
   q = sqrt(-2.0_dp*log(p))
   x = (((((c(1)*q + c(2))*q + c(3))*q + c(4))*q + c(5))*q + c(6))/ &
       ((((d(1)*q + d(2))*q + d(3))*q + d(4))*q + 1.0_dp)
else if (p <= 1.0_dp - plow) then
   q = p - 0.5_dp
   r = q*q
   x = (((((a(1)*r + a(2))*r + a(3))*r + a(4))*r + a(5))*r + a(6))*q/ &
       (((((b(1)*r + b(2))*r + b(3))*r + b(4))*r + b(5))*r + 1.0_dp)
else
   q = sqrt(-2.0_dp*log(1.0_dp - p))
   x = -(((((c(1)*q + c(2))*q + c(3))*q + c(4))*q + c(5))*q + c(6))/ &
        ((((d(1)*q + d(2))*q + d(3))*q + d(4))*q + 1.0_dp)
end if
e = norm_cdf(x) - p
u = e*sqrt(2.0_dp*pi)*exp(0.5_dp*x*x)
x = x - u/(1.0_dp + 0.5_dp*x*u)
end function norm_ppf

! ------------------------------------------------------------ special functions

elemental real(dp) function log_gamma_fn(x)
real(dp), intent(in) :: x
log_gamma_fn = log_gamma(x)
end function log_gamma_fn

elemental real(dp) function gammainc_lower(a, x) result(p)
! regularized lower incomplete gamma P(a, x): series for x < a+1, continued fraction otherwise
real(dp), intent(in) :: a, x
real(dp) :: ap, del, s, b, c, d, h, an
integer :: i
real(dp), parameter :: eps = 1.0e-15_dp, fpmin = 1.0e-300_dp
if (x <= 0.0_dp) then
   p = 0.0_dp
   return
end if
if (x < a + 1.0_dp) then
   ap = a; s = 1.0_dp/a; del = s
   do i = 1, 1000
      ap = ap + 1.0_dp
      del = del*x/ap
      s = s + del
      if (abs(del) < abs(s)*eps) exit
   end do
   p = s*exp(-x + a*log(x) - log_gamma(a))
else
   b = x + 1.0_dp - a; c = 1.0_dp/fpmin; d = 1.0_dp/b; h = d
   do i = 1, 1000
      an = -i*(i - a)
      b = b + 2.0_dp
      d = an*d + b
      if (abs(d) < fpmin) d = fpmin
      c = b + an/c
      if (abs(c) < fpmin) c = fpmin
      d = 1.0_dp/d
      del = d*c
      h = h*del
      if (abs(del - 1.0_dp) < eps) exit
   end do
   p = 1.0_dp - exp(-x + a*log(x) - log_gamma(a))*h
end if
end function gammainc_lower

elemental real(dp) function betacf(a, b, x)
! continued fraction for the incomplete beta function (modified Lentz)
real(dp), intent(in) :: a, b, x
real(dp), parameter :: eps = 1.0e-15_dp, fpmin = 1.0e-300_dp
real(dp) :: aa, c, d, del, h, qab, qam, qap
integer :: m, m2
qab = a + b; qap = a + 1.0_dp; qam = a - 1.0_dp
c = 1.0_dp
d = 1.0_dp - qab*x/qap
if (abs(d) < fpmin) d = fpmin
d = 1.0_dp/d
h = d
do m = 1, 10000
   m2 = 2*m
   aa = m*(b - m)*x/((qam + m2)*(a + m2))
   d = 1.0_dp + aa*d
   if (abs(d) < fpmin) d = fpmin
   c = 1.0_dp + aa/c
   if (abs(c) < fpmin) c = fpmin
   d = 1.0_dp/d
   h = h*d*c
   aa = -(a + m)*(qab + m)*x/((a + m2)*(qap + m2))
   d = 1.0_dp + aa*d
   if (abs(d) < fpmin) d = fpmin
   c = 1.0_dp + aa/c
   if (abs(c) < fpmin) c = fpmin
   d = 1.0_dp/d
   del = d*c
   h = h*del
   if (abs(del - 1.0_dp) < eps) exit
end do
betacf = h
end function betacf

elemental real(dp) function betainc(a, b, x) result(ib)
! regularized incomplete beta I_x(a, b)
real(dp), intent(in) :: a, b, x
real(dp) :: bt
if (x <= 0.0_dp) then
   ib = 0.0_dp; return
end if
if (x >= 1.0_dp) then
   ib = 1.0_dp; return
end if
bt = exp(log_gamma(a + b) - log_gamma(a) - log_gamma(b) + a*log(x) + b*log(1.0_dp - x))
if (x < (a + 1.0_dp)/(a + b + 2.0_dp)) then
   ib = bt*betacf(a, b, x)/a
else
   ib = 1.0_dp - bt*betacf(b, a, 1.0_dp - x)/b
end if
end function betainc

! ------------------------------------------------------------ Student t, chi2, F

elemental real(dp) function student_t_pdf(x, df)
real(dp), intent(in) :: x, df
student_t_pdf = exp(log_gamma(0.5_dp*(df + 1.0_dp)) - log_gamma(0.5_dp*df) &
   - 0.5_dp*log(df*pi) - 0.5_dp*(df + 1.0_dp)*log(1.0_dp + x*x/df))
end function student_t_pdf

elemental real(dp) function t_sf(t, df)
! survival function P(T > t) of Student t with df degrees of freedom
real(dp), intent(in) :: t, df
real(dp) :: tail
if (is_nan(t) .or. is_nan(df) .or. df <= 0.0_dp) then
   t_sf = nan(); return
end if
tail = 0.5_dp*betainc(0.5_dp*df, 0.5_dp, df/(df + t*t))
if (t >= 0.0_dp) then
   t_sf = tail
else
   t_sf = 1.0_dp - tail
end if
end function t_sf

elemental real(dp) function t_cdf(t, df)
real(dp), intent(in) :: t, df
t_cdf = 1.0_dp - t_sf(t, df)
end function t_cdf

elemental real(dp) function t_pvalue_two_sided(t, df)
real(dp), intent(in) :: t, df
t_pvalue_two_sided = 2.0_dp*t_sf(abs(t), df)
end function t_pvalue_two_sided

elemental real(dp) function t_ppf(p, df) result(x)
! inverse Student t cdf by bisection-safeguarded Newton iterations
real(dp), intent(in) :: p, df
real(dp) :: lo, hi, f
integer :: i
if (is_nan(p) .or. p <= 0.0_dp .or. p >= 1.0_dp) then
   x = nan(); return
end if
x = norm_ppf(p)
lo = -1.0e6_dp; hi = 1.0e6_dp
do i = 1, 200
   f = t_cdf(x, df) - p
   if (abs(f) < 1.0e-14_dp) exit
   if (f > 0.0_dp) then
      hi = x
   else
      lo = x
   end if
   x = x - f/student_t_pdf(x, df)
   if (x <= lo .or. x >= hi) x = 0.5_dp*(lo + hi)
end do
end function t_ppf

elemental real(dp) function chi2_cdf(x, df)
real(dp), intent(in) :: x, df
chi2_cdf = gammainc_lower(0.5_dp*df, 0.5_dp*x)
end function chi2_cdf

elemental real(dp) function chi2_sf(x, df)
real(dp), intent(in) :: x, df
chi2_sf = 1.0_dp - chi2_cdf(x, df)
end function chi2_sf

elemental real(dp) function f_sf(x, d1, d2)
! survival function of the F distribution
real(dp), intent(in) :: x, d1, d2
if (x <= 0.0_dp) then
   f_sf = 1.0_dp
else
   f_sf = betainc(0.5_dp*d2, 0.5_dp*d1, d2/(d2 + d1*x))
end if
end function f_sf

! ------------------------------------------------------------ sample moments

pure real(dp) function skew(x, bias)
! sample skewness (scipy.stats.skew); bias=.false. applies the adjusted Fisher-Pearson factor
real(dp), intent(in) :: x(:)
logical, intent(in), optional :: bias
real(dp) :: m, m2, m3
integer :: n
logical :: b
b = .true.
if (present(bias)) b = bias
n = size(x)
if (n < 1) then
   skew = nan(); return
end if
m = sum(x)/n
m2 = sum((x - m)**2)/n
m3 = sum((x - m)**3)/n
if (m2 <= (epsilon(1.0_dp)*m)**2) then
   skew = nan(); return
end if
skew = m3/m2**1.5_dp
if (.not. b) then
   if (n > 2) then
      skew = skew*sqrt(real(n*(n - 1), dp))/(n - 2)
   else
      skew = nan()
   end if
end if
end function skew

pure real(dp) function kurtosis(x, bias, fisher)
! sample excess kurtosis (scipy.stats.kurtosis, fisher=.true. by default)
real(dp), intent(in) :: x(:)
logical, intent(in), optional :: bias, fisher
real(dp) :: m, m2, m4
integer :: n
logical :: b, f
b = .true.; f = .true.
if (present(bias)) b = bias
if (present(fisher)) f = fisher
n = size(x)
if (n < 1) then
   kurtosis = nan(); return
end if
m = sum(x)/n
m2 = sum((x - m)**2)/n
m4 = sum((x - m)**4)/n
if (m2 <= (epsilon(1.0_dp)*m)**2) then
   kurtosis = nan(); return
end if
kurtosis = m4/m2**2
if (.not. b) then
   if (n > 3) then
      kurtosis = 3.0_dp + (n - 1.0_dp)/((n - 2.0_dp)*(n - 3.0_dp))* &
         ((n + 1.0_dp)*kurtosis - 3.0_dp*(n - 1.0_dp))
   else
      kurtosis = nan()
   end if
end if
if (f) kurtosis = kurtosis - 3.0_dp
end function kurtosis

pure subroutine jarque_bera(x, stat, pvalue)
real(dp), intent(in) :: x(:)
real(dp), intent(out) :: stat, pvalue
real(dp) :: s, k
integer :: n
n = size(x)
s = skew(x)
k = kurtosis(x)
stat = n/6.0_dp*(s*s + 0.25_dp*k*k)
pvalue = chi2_sf(stat, 2.0_dp)
end subroutine jarque_bera

! ------------------------------------------------------------ random numbers

subroutine rng_seed(seed)
integer, intent(in) :: seed
integer :: i
real(dp) :: u
s0 = 88172645463325252_i8 + 6364136223846793005_i8*int(seed, i8)
s1 = 2463534242_i8 + 1442695040888963407_i8*int(seed + 1, i8)
if (s0 == 0 .and. s1 == 0) s1 = 1
have_spare = .false.
do i = 1, 20
   u = rng_uniform()
end do
end subroutine rng_seed

real(dp) function rng_uniform() result(u)
! uniform deviate in (0, 1) from a xorshift128+ generator
integer(i8) :: x, y, r
x = s0; y = s1
s0 = y
x = ieor(x, shiftl(x, 23))
s1 = ieor(ieor(x, y), ieor(shiftr(x, 17), shiftr(y, 26)))
r = s1 + y
u = (real(shiftr(r, 11), dp) + 0.5_dp)*(1.0_dp/9007199254740992.0_dp)
end function rng_uniform

real(dp) function rng_normal() result(z)
! standard normal deviate (Marsaglia polar method)
real(dp) :: u, v, s
if (have_spare) then
   have_spare = .false.
   z = spare
   return
end if
do
   u = 2.0_dp*rng_uniform() - 1.0_dp
   v = 2.0_dp*rng_uniform() - 1.0_dp
   s = u*u + v*v
   if (s > 0.0_dp .and. s < 1.0_dp) exit
end do
s = sqrt(-2.0_dp*log(s)/s)
spare = v*s
have_spare = .true.
z = u*s
end function rng_normal

function rng_normal_vec(n) result(z)
integer, intent(in) :: n
real(dp) :: z(n)
integer :: i
do i = 1, n
   z(i) = rng_normal()
end do
end function rng_normal_vec

integer function rng_int(lo, hi)
! uniform integer in [lo, hi]
integer, intent(in) :: lo, hi
rng_int = lo + min(hi - lo, int(rng_uniform()*(hi - lo + 1)))
end function rng_int

end module qis_stats
