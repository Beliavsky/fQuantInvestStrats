! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/desc_table.py: per-column descriptive statistics (mean, std,
! t-stat, positive share, skewness, kurtosis, normality p-value, last value and its
! percentile rank, quantiles). The Python returns display strings; here the numbers are
! returned with their column names, and format_desc_table renders them as strings.
module qis_desc_table
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_np_ops, only: nanmean, nanmin, nanmax, nanquantile, nanmedian
use qis_stats, only: skew, kurtosis, chi2_sf
implicit none
private
public :: DESC_NONE, DESC_SHORT, DESC_AVG_WITH_POSITIVE_PROB, DESC_WITH_POSITIVE_PROB, &
   DESC_WITH_KURTOSIS, DESC_WITH_NORMAL_PVAL, DESC_WITH_SCORE, DESC_EXTENSIVE, &
   DESC_SKEW_KURTOSIS, DESC_WITH_MEDIAN, compute_desc_table, compute_sample_mean_tstat, &
   normaltest, skewtest, kurtosistest, percentileofscore_rank, compute_positive_probability

! DescTableType
integer, parameter :: DESC_NONE = 0, DESC_SHORT = 1, DESC_AVG_WITH_POSITIVE_PROB = 2, &
   DESC_WITH_POSITIVE_PROB = 3, DESC_WITH_KURTOSIS = 4, DESC_WITH_NORMAL_PVAL = 5, &
   DESC_WITH_SCORE = 6, DESC_EXTENSIVE = 7, DESC_SKEW_KURTOSIS = 8, DESC_WITH_MEDIAN = 9

contains

pure function compute_positive_probability(x) result(p)
! _compute_positive_probability: share of positive values among observed values
real(dp), intent(in) :: x(:, :)
real(dp) :: p(size(x, 2))
integer :: j, n
do j = 1, size(x, 2)
   n = count(.not. is_nan(x(:, j)))
   if (n > 0) then
      p(j) = real(count(x(:, j) > 0.0_dp), dp)/n
   else
      p(j) = nan()
   end if
end do
end function compute_positive_probability

pure function compute_sample_mean_tstat(mean, sample_std, observation_counts) result(t)
! compute_sample_mean_tstat: mean * sqrt(n) / std for n >= 2 and positive finite std
real(dp), intent(in) :: mean(:), sample_std(:)
integer, intent(in) :: observation_counts(:)
real(dp) :: t(size(mean))
integer :: j
do j = 1, size(mean)
   if (observation_counts(j) >= 2 .and. sample_std(j) > 0.0_dp .and. is_finite(sample_std(j))) then
      t(j) = mean(j)*sqrt(real(observation_counts(j), dp))/sample_std(j)
   else
      t(j) = nan()
   end if
end do
end function compute_sample_mean_tstat

pure real(dp) function skewtest(a) result(z)
! scipy.stats.skewtest z-score (two-sided test statistic)
real(dp), intent(in) :: a(:)
real(dp) :: b2, n, y, beta2, w2, delta, alpha
n = size(a)
b2 = skew(a)
y = b2*sqrt(((n + 1.0_dp)*(n + 3.0_dp))/(6.0_dp*(n - 2.0_dp)))
beta2 = 3.0_dp*(n*n + 27.0_dp*n - 70.0_dp)*(n + 1.0_dp)*(n + 3.0_dp)/ &
   ((n - 2.0_dp)*(n + 5.0_dp)*(n + 7.0_dp)*(n + 9.0_dp))
w2 = -1.0_dp + sqrt(2.0_dp*(beta2 - 1.0_dp))
delta = 1.0_dp/sqrt(0.5_dp*log(w2))
alpha = sqrt(2.0_dp/(w2 - 1.0_dp))
if (y == 0.0_dp) y = 1.0_dp
z = delta*log(y/alpha + sqrt((y/alpha)**2 + 1.0_dp))
end function skewtest

pure real(dp) function kurtosistest(a) result(z)
! scipy.stats.kurtosistest z-score
real(dp), intent(in) :: a(:)
real(dp) :: n, b2, e, varb2, x, sqrtbeta1, aa, term1, denom, term2
n = size(a)
b2 = kurtosis(a, fisher=.false.)
e = 3.0_dp*(n - 1.0_dp)/(n + 1.0_dp)
varb2 = 24.0_dp*n*(n - 2.0_dp)*(n - 3.0_dp)/((n + 1.0_dp)**2*(n + 3.0_dp)*(n + 5.0_dp))
x = (b2 - e)/sqrt(varb2)
sqrtbeta1 = 6.0_dp*(n*n - 5.0_dp*n + 2.0_dp)/((n + 7.0_dp)*(n + 9.0_dp))* &
   sqrt((6.0_dp*(n + 3.0_dp)*(n + 5.0_dp))/(n*(n - 2.0_dp)*(n - 3.0_dp)))
aa = 6.0_dp + 8.0_dp/sqrtbeta1*(2.0_dp/sqrtbeta1 + sqrt(1.0_dp + 4.0_dp/(sqrtbeta1**2)))
term1 = 1.0_dp - 2.0_dp/(9.0_dp*aa)
denom = 1.0_dp + x*sqrt(2.0_dp/(aa - 4.0_dp))
if (denom == 0.0_dp) then
   z = nan()
   return
end if
term2 = sign(1.0_dp, denom)*((1.0_dp - 2.0_dp/aa)/abs(denom))**(1.0_dp/3.0_dp)
z = (term1 - term2)/sqrt(2.0_dp/(9.0_dp*aa))
end function kurtosistest

pure subroutine normaltest(a, statistic, pvalue)
! scipy.stats.normaltest: D'Agostino and Pearson's K^2 test of normality
real(dp), intent(in) :: a(:)
real(dp), intent(out) :: statistic, pvalue
real(dp) :: s, k
s = skewtest(a)
k = kurtosistest(a)
statistic = s*s + k*k
pvalue = chi2_sf(statistic, 2.0_dp)
end subroutine normaltest

pure real(dp) function percentileofscore_rank(a, score) result(pct)
! scipy.stats.percentileofscore(a, score, kind='rank')
real(dp), intent(in) :: a(:), score
integer :: left, right, n
n = size(a)
left = count(a < score)
right = count(a <= score)
if (right > left) then
   pct = (left + right + 1)*50.0_dp/n
else
   pct = (left + right)*50.0_dp/n
end if
end function percentileofscore_rank

subroutine compute_desc_table(x, values, names, desc_table_type, annualize_vol, an_factor, &
   is_add_tstat)
! compute_desc_table: numeric descriptive statistics per column of x(t, n).
! values(n, k) with column names(k) in the order the Python table uses.
real(dp), intent(in) :: x(:, :)
real(dp), allocatable, intent(out) :: values(:, :)
character(len=16), allocatable, intent(out) :: names(:)
integer, intent(in), optional :: desc_table_type
logical, intent(in), optional :: annualize_vol, is_add_tstat
real(dp), intent(in), optional :: an_factor
real(dp), allocatable :: obs(:)
real(dp) :: mean(size(x, 2)), sd(size(x, 2)), sk(size(x, 2)), ku(size(x, 2)), &
   pv(size(x, 2)), last(size(x, 2)), rank(size(x, 2)), stat
integer :: cnt(size(x, 2)), j, dtype
logical :: ann, tstat, varies(size(x, 2))
character(len=16) :: vol_name
dtype = DESC_SHORT
if (present(desc_table_type)) dtype = desc_table_type
ann = .false.
if (present(annualize_vol)) ann = annualize_vol
tstat = .false.
if (present(is_add_tstat)) tstat = is_add_tstat
if (any(.not. is_finite(x) .and. .not. is_nan(x))) call qis_error('data contains infinite values')
do j = 1, size(x, 2)
   obs = pack(x(:, j), .not. is_nan(x(:, j)))
   cnt(j) = size(obs)
   mean(j) = nanmean(obs)
   if (cnt(j) >= 2) then
      obs = obs - minval(obs)
      sd(j) = sqrt(sum((obs - sum(obs)/cnt(j))**2)/(cnt(j) - 1))
   else
      sd(j) = nan()
   end if
   varies(j) = .false.
   if (cnt(j) >= 1) varies(j) = maxval(obs) /= minval(obs)
   sk(j) = nan(); ku(j) = nan(); pv(j) = nan()
   if (cnt(j) >= 2 .and. varies(j)) then
      sk(j) = skew(obs)
      ku(j) = kurtosis(obs)
   end if
   if (cnt(j) >= 20 .and. varies(j)) call normaltest(obs, stat, pv(j))
   if (cnt(j) > 0) then
      obs = pack(x(:, j), .not. is_nan(x(:, j)))
      last(j) = obs(cnt(j))
      rank(j) = 0.01_dp*percentileofscore_rank(obs, last(j))
   else
      last(j) = nan(); rank(j) = nan()
   end if
end do
vol_name = 'Std'
if (ann) then
   if (.not. present(an_factor)) call qis_error('compute_desc_table: annualize_vol needs an_factor')
   sd = sd*sqrt(an_factor)
   vol_name = 'Std An'
end if
allocate (names(0), values(size(x, 2), 0))
if (dtype == DESC_NONE) return
if (dtype /= DESC_AVG_WITH_POSITIVE_PROB .and. dtype /= DESC_SKEW_KURTOSIS) then
   call add('Avg', mean)
   call add(vol_name, sd)
end if
if (tstat) call add('T-stat', compute_sample_mean_tstat(mean, sd/merge(sqrt(an_factor_or1()), &
   1.0_dp, ann), cnt))
select case (dtype)
case (DESC_SHORT)
case (DESC_AVG_WITH_POSITIVE_PROB, DESC_WITH_POSITIVE_PROB)
   call add('Positive', compute_positive_probability(x))
case (DESC_WITH_KURTOSIS, DESC_SKEW_KURTOSIS)
   call add('Skew', sk)
   call add('Kurt', ku)
case (DESC_WITH_NORMAL_PVAL)
   call add('Skew', sk)
   call add('Kurt', ku)
   call add('P-val', pv)
case (DESC_WITH_SCORE)
   call add('Last', last)
   call add('Rank', rank)
case (DESC_EXTENSIVE)
   call add('Skew', sk)
   call add('Kurt', ku)
   call add('Min', [(nanmin(x(:, j)), j=1, size(x, 2))])
   call add('16-Q', [(nanquantile(x(:, j), 0.16_dp), j=1, size(x, 2))])
   call add('Median', [(nanmedian(x(:, j)), j=1, size(x, 2))])
   call add('84-Q', [(nanquantile(x(:, j), 0.84_dp), j=1, size(x, 2))])
   call add('Max', [(nanmax(x(:, j)), j=1, size(x, 2))])
case (DESC_WITH_MEDIAN)
   call add('Median', [(nanmedian(x(:, j)), j=1, size(x, 2))])
   call add('Skew', sk)
   call add('Kurt', ku)
case default
   call qis_error('desc_table_type is not implemented')
end select
contains
subroutine add(name, col)
   character(len=*), intent(in) :: name
   real(dp), intent(in) :: col(:)
   character(len=16) :: nm
   nm = name
   names = [character(len=len(names)) :: names, nm]
   values = reshape([values, col], [size(x, 2), size(names)])
end subroutine add
real(dp) function an_factor_or1()
   an_factor_or1 = 1.0_dp
   if (present(an_factor)) an_factor_or1 = an_factor
end function an_factor_or1
end subroutine compute_desc_table

end module qis_desc_table
