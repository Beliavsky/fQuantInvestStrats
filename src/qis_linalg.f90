! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Dense linear algebra replacing the numpy.linalg calls of the Python code: Cholesky,
! LU solve and inverse, symmetric eigen-decomposition (cyclic Jacobi), pseudo-inverse and
! least squares. Written for clarity on the small matrices (assets x assets) used by qis.
module qis_linalg
use qis_kinds, only: dp, nan, qis_error, is_finite
implicit none
private
public :: cholesky, solve, inverse, det, sym_eig, pinv_sym, lstsq, eye, outer, &
   is_psd, nearest_psd, diag, sym_sqrt, trace

contains

pure function eye(n) result(a)
integer, intent(in) :: n
real(dp) :: a(n, n)
integer :: i
a = 0.0_dp
do i = 1, n
   a(i, i) = 1.0_dp
end do
end function eye

pure function diag(a) result(d)
real(dp), intent(in) :: a(:, :)
real(dp) :: d(min(size(a, 1), size(a, 2)))
integer :: i
do i = 1, size(d)
   d(i) = a(i, i)
end do
end function diag

pure real(dp) function trace(a)
real(dp), intent(in) :: a(:, :)
trace = sum(diag(a))
end function trace

pure function outer(x, y) result(a)
real(dp), intent(in) :: x(:), y(:)
real(dp) :: a(size(x), size(y))
integer :: j
do j = 1, size(y)
   a(:, j) = x*y(j)
end do
end function outer

subroutine cholesky(a, l, info)
! lower triangular l with a = l l^T; info /= 0 if a is not positive definite
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: l(:, :)
integer, intent(out), optional :: info
integer :: i, j, n
real(dp) :: s
n = size(a, 1)
l = 0.0_dp
if (present(info)) info = 0
do j = 1, n
   s = a(j, j) - sum(l(j, 1:j - 1)**2)
   if (s <= 0.0_dp) then
      if (present(info)) then
         info = j
         return
      else
         call qis_error("cholesky: matrix is not positive definite")
      end if
   end if
   l(j, j) = sqrt(s)
   do i = j + 1, n
      l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
   end do
end do
end subroutine cholesky

subroutine lu_decomp(a, piv, sgn, singular)
! in-place LU with partial pivoting
real(dp), intent(inout) :: a(:, :)
integer, intent(out) :: piv(:)
real(dp), intent(out) :: sgn
logical, intent(out) :: singular
integer :: i, k, n, p
real(dp) :: tmp(size(a, 1))
n = size(a, 1)
sgn = 1.0_dp
singular = .false.
piv = [(i, i=1, n)]
do k = 1, n
   p = k - 1 + maxloc(abs(a(k:n, k)), dim=1)
   if (a(p, k) == 0.0_dp) then
      singular = .true.
      return
   end if
   if (p /= k) then
      tmp = a(k, :); a(k, :) = a(p, :); a(p, :) = tmp
      i = piv(k); piv(k) = piv(p); piv(p) = i
      sgn = -sgn
   end if
   a(k + 1:n, k) = a(k + 1:n, k)/a(k, k)
   do i = k + 1, n
      a(i, k + 1:n) = a(i, k + 1:n) - a(i, k)*a(k, k + 1:n)
   end do
end do
end subroutine lu_decomp

function solve(a, b, ok) result(x)
! solve a x = b for possibly several right-hand sides b(n, m)
real(dp), intent(in) :: a(:, :), b(:, :)
logical, intent(out), optional :: ok
real(dp) :: x(size(b, 1), size(b, 2))
real(dp) :: lu(size(a, 1), size(a, 2)), sgn
integer :: piv(size(a, 1)), i, j, n
logical :: singular
n = size(a, 1)
lu = a
call lu_decomp(lu, piv, sgn, singular)
if (present(ok)) ok = .not. singular
if (singular) then
   if (.not. present(ok)) call qis_error("solve: singular matrix")
   x = nan()
   return
end if
do j = 1, size(b, 2)
   x(:, j) = b(piv, j)
   do i = 2, n
      x(i, j) = x(i, j) - sum(lu(i, 1:i - 1)*x(1:i - 1, j))
   end do
   do i = n, 1, -1
      x(i, j) = (x(i, j) - sum(lu(i, i + 1:n)*x(i + 1:n, j)))/lu(i, i)
   end do
end do
end function solve

function inverse(a, ok) result(ainv)
real(dp), intent(in) :: a(:, :)
logical, intent(out), optional :: ok
real(dp) :: ainv(size(a, 1), size(a, 1))
ainv = solve(a, eye(size(a, 1)), ok)
end function inverse

real(dp) function det(a)
real(dp), intent(in) :: a(:, :)
real(dp) :: lu(size(a, 1), size(a, 2)), sgn
integer :: piv(size(a, 1)), i
logical :: singular
lu = a
call lu_decomp(lu, piv, sgn, singular)
if (singular) then
   det = 0.0_dp
   return
end if
det = sgn
do i = 1, size(a, 1)
   det = det*lu(i, i)
end do
end function det

subroutine sym_eig(a, w, v, ascending)
! eigenvalues w and eigenvectors v (columns) of a symmetric matrix by cyclic Jacobi rotations;
! sorted descending by default (ascending=.true. gives numpy.linalg.eigh order)
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: w(:), v(:, :)
logical, intent(in), optional :: ascending
real(dp) :: b(size(a, 1), size(a, 1)), theta, t, c, s, tau, off, apq, tmpv(size(a, 1))
integer :: n, p, q, sweep, i, k
logical :: asc
n = size(a, 1)
b = 0.5_dp*(a + transpose(a))
v = eye(n)
do sweep = 1, 100
   off = 0.0_dp
   do q = 2, n
      do p = 1, q - 1
         off = off + b(p, q)**2
      end do
   end do
   if (off <= 1.0e-30_dp*max(1.0e-300_dp, sum(diag(b)**2))) exit
   do p = 1, n - 1
      do q = p + 1, n
         apq = b(p, q)
         if (abs(apq) < 1.0e-300_dp) cycle
         theta = (b(q, q) - b(p, p))/(2.0_dp*apq)
         t = sign(1.0_dp, theta)/(abs(theta) + sqrt(theta*theta + 1.0_dp))
         c = 1.0_dp/sqrt(t*t + 1.0_dp)
         s = t*c
         tau = s/(1.0_dp + c)
         do k = 1, n
            if (k /= p .and. k /= q) then
               tmpv(1) = b(k, p)
               b(k, p) = tmpv(1) - s*(b(k, q) + tau*tmpv(1))
               b(k, q) = b(k, q) + s*(tmpv(1) - tau*b(k, q))
               b(p, k) = b(k, p)
               b(q, k) = b(k, q)
            end if
         end do
         b(p, p) = b(p, p) - t*apq
         b(q, q) = b(q, q) + t*apq
         b(p, q) = 0.0_dp
         b(q, p) = 0.0_dp
         do k = 1, n
            tmpv(1) = v(k, p)
            v(k, p) = tmpv(1) - s*(v(k, q) + tau*tmpv(1))
            v(k, q) = v(k, q) + s*(tmpv(1) - tau*v(k, q))
         end do
      end do
   end do
end do
w = diag(b)
asc = .false.
if (present(ascending)) asc = ascending
! selection sort of eigenpairs
do i = 1, n - 1
   if (asc) then
      k = i - 1 + minloc(w(i:n), dim=1)
   else
      k = i - 1 + maxloc(w(i:n), dim=1)
   end if
   if (k /= i) then
      t = w(i); w(i) = w(k); w(k) = t
      tmpv = v(:, i); v(:, i) = v(:, k); v(:, k) = tmpv
   end if
end do
end subroutine sym_eig

function pinv_sym(a, rcond) result(p)
! Moore-Penrose pseudo-inverse of a symmetric matrix via its eigen-decomposition
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: rcond
real(dp) :: p(size(a, 1), size(a, 1))
real(dp) :: w(size(a, 1)), v(size(a, 1), size(a, 1)), tol
integer :: i
call sym_eig(a, w, v)
tol = 1.0e-15_dp
if (present(rcond)) tol = rcond
tol = tol*maxval(abs(w))
p = 0.0_dp
do i = 1, size(w)
   if (abs(w(i)) > tol) p = p + outer(v(:, i), v(:, i))/w(i)
end do
end function pinv_sym

function sym_sqrt(a) result(s)
! symmetric square root of a positive semi-definite matrix
real(dp), intent(in) :: a(:, :)
real(dp) :: s(size(a, 1), size(a, 1))
real(dp) :: w(size(a, 1)), v(size(a, 1), size(a, 1))
integer :: i
call sym_eig(a, w, v)
s = 0.0_dp
do i = 1, size(w)
   s = s + sqrt(max(w(i), 0.0_dp))*outer(v(:, i), v(:, i))
end do
end function sym_sqrt

logical function is_psd(a, tol)
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: tol
real(dp) :: w(size(a, 1)), v(size(a, 1), size(a, 1)), t
t = 1.0e-10_dp
if (present(tol)) t = tol
call sym_eig(a, w, v)
is_psd = minval(w) >= -t*max(1.0_dp, maxval(abs(w)))
end function is_psd

function nearest_psd(a) result(b)
! clip negative eigenvalues to zero
real(dp), intent(in) :: a(:, :)
real(dp) :: b(size(a, 1), size(a, 1))
real(dp) :: w(size(a, 1)), v(size(a, 1), size(a, 1))
integer :: i
call sym_eig(a, w, v)
b = 0.0_dp
do i = 1, size(w)
   b = b + max(w(i), 0.0_dp)*outer(v(:, i), v(:, i))
end do
end function nearest_psd

function lstsq(x, y, ok) result(beta)
! least-squares solution of x beta = y via Householder QR (numpy.linalg.lstsq for full rank);
! falls back to the pseudo-inverse of x^T x when x is rank deficient
real(dp), intent(in) :: x(:, :), y(:)
logical, intent(out), optional :: ok
real(dp) :: beta(size(x, 2))
real(dp) :: r(size(x, 1), size(x, 2)), qty(size(x, 1)), vk(size(x, 1)), nrm, alpha
integer :: m, n, k, j, i
logical :: rank_ok
m = size(x, 1); n = size(x, 2)
r = x
qty = y
rank_ok = m >= n
if (rank_ok) then
   do k = 1, n
      nrm = sqrt(sum(r(k:m, k)**2))
      if (nrm <= 1.0e-13_dp*max(1.0_dp, maxval(abs(x)))) then
         rank_ok = .false.
         exit
      end if
      alpha = -sign(nrm, r(k, k))
      vk = 0.0_dp
      vk(k:m) = r(k:m, k)
      vk(k) = vk(k) - alpha
      nrm = sum(vk(k:m)**2)
      do j = k, n
         r(k:m, j) = r(k:m, j) - 2.0_dp*vk(k:m)*sum(vk(k:m)*r(k:m, j))/nrm
      end do
      qty(k:m) = qty(k:m) - 2.0_dp*vk(k:m)*sum(vk(k:m)*qty(k:m))/nrm
   end do
end if
if (rank_ok) then
   do i = n, 1, -1
      beta(i) = (qty(i) - sum(r(i, i + 1:n)*beta(i + 1:n)))/r(i, i)
   end do
else
   beta = matmul(pinv_sym(matmul(transpose(x), x)), matmul(transpose(x), y))
end if
if (present(ok)) ok = rank_ok
end function lstsq

end module qis_linalg
