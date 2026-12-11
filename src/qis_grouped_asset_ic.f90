! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/perfstats/grouped_asset_ic.py: per-asset matched ICs and intercept slopes for
! the Total universe and within formation-time classes, and their box-plot distributions.
!
! Data mapping: the observation panel is qis_signal_ic's ic_panel_t; the formation
! classification is an integer code per observation (0 = null, kept as 'Unclassified'); the
! caller scope is one integer code selecting panel%scope (absent = the panel is one universe).
! Skipped: the page_id / manifest hashes and labels (sha256 of pandas object hashes, JSON).
module qis_grouped_asset_ic
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_np_ops, only: quantile
use qis_signal_ic, only: ic_panel_t, per_asset_ic_t, compute_per_asset_ic, IC_SPEARMAN
implicit none
private
public :: grouped_asset_ic_t, asset_ic_distribution_t, asset_ic_page_t, &
   compute_grouped_asset_ic, grouped_asset_ic_page, METRIC_IC, METRIC_SLOPE

integer, parameter :: METRIC_IC = 1, METRIC_SLOPE = 2
! sort key of a null classification: pandas sorts the NaN label of the object-dtype class
! column first when it refits within classes
integer, parameter :: NULL_CLASS = -huge(1)

type :: grouped_asset_ic_t
   ! GroupedAssetIC: Total rows then class rows, with their classification (0 = null / Total)
   type(per_asset_ic_t), allocatable :: rows(:)
   logical, allocatable :: is_total(:)
   integer, allocatable :: group(:)
   logical :: static = .true.
end type grouped_asset_ic_t

type :: asset_ic_distribution_t
   ! one row of AssetICPage.distributions (_distribution)
   integer :: population_id = 0, label = 0, metric = METRIC_IC
   integer :: n_assets = 0, n_eligible_assets = 0, n_defined = 0, n_excluded = 0
   integer :: n_windows = 0, n_eligible = 0, n_missing_score = 0, n_missing_target = 0, n_dates = 0
   real(dp) :: q1 = 0, median = 0, q3 = 0, whisker_low = 0, whisker_high = 0, &
      positive_fraction = 0, std = 0
end type asset_ic_distribution_t

type :: asset_ic_page_t
   ! AssetICPage without identity hashes: selected rows (indices into grouped%rows), their
   ! population ids (0 Total, k the k-th class of the order, n+1 Unclassified), the class order
   ! and the distributions (label = class code, 0 for Total and Unclassified)
   integer, allocatable :: rows(:), population_id(:), order(:)
   type(asset_ic_distribution_t), allocatable :: distributions(:)
   integer :: n_unclassified_assets = 0
end type asset_ic_page_t

contains

function compute_grouped_asset_ic(obs, group_codes, reference_target, scope, min_dates, method, &
   as_of) result(res)
! compute_grouped_asset_ic: fit the Total once; static assets are partitioned, otherwise the
! assets are refitted within their formation classes
type(ic_panel_t), intent(in) :: obs
integer, intent(in) :: group_codes(:), reference_target
integer, intent(in), optional :: scope, min_dates, method, as_of
type(grouped_asset_ic_t) :: res
type(ic_panel_t) :: panel, realised
type(per_asset_ic_t), allocatable :: total(:), classified(:)
integer, allocatable :: sel(:), codes(:), rsel(:), cls(:), member_asset(:), member_class(:)
integer :: i, j, nm
logical :: found
if (size(group_codes) /= size(obs%asset)) &
   call qis_error('missing formation classification column')
if (present(scope)) then
   sel = pack([(i, i=1, size(obs%asset))], obs%scope == scope)
else
   sel = [(i, i=1, size(obs%asset))]
end if
panel = subset(obs, sel)
if (.not. present(scope)) panel%scope = 0
codes = group_codes(sel)
total = compute_per_asset_ic(panel, reference_target, min_dates=min_dates, method=method, &
   as_of=as_of, slopes=.true.)
if (size(total) == 0) call qis_error('no realised asset windows in the requested scope')
rsel = pack([(i, i=1, size(panel%asset))], panel%realisation_date <= total(1)%as_of)
realised = subset(panel, rsel)
cls = codes(rsel)
! membership: distinct (asset, class) pairs
allocate (member_asset(0), member_class(0))
do i = 1, size(rsel)
   found = .false.
   do j = 1, size(member_asset)
      if (member_asset(j) == realised%asset(i) .and. member_class(j) == cls(i)) found = .true.
   end do
   if (.not. found) then
      member_asset = [member_asset, realised%asset(i)]
      member_class = [member_class, cls(i)]
   end if
end do
nm = size(member_asset)
res%static = .true.
do j = 1, nm
   if (count(member_asset == member_asset(j)) > 1) res%static = .false.
end do
if (res%static) then
   classified = total
   allocate (res%group(size(total) + size(classified)))
   res%group(1:size(total)) = 0
   do i = 1, size(classified)
      do j = 1, nm
         if (member_asset(j) == classified(i)%asset) res%group(size(total) + i) = member_class(j)
      end do
   end do
else
   realised%scope = merge(NULL_CLASS, cls, cls == 0)
   classified = compute_per_asset_ic(realised, reference_target, min_dates=min_dates, &
      method=method, as_of=as_of, slopes=.true.)
   allocate (res%group(size(total) + size(classified)))
   res%group(1:size(total)) = 0
   do i = 1, size(classified)
      res%group(size(total) + i) = merge(0, classified(i)%scope, classified(i)%scope == NULL_CLASS)
      classified(i)%scope = total(1)%scope
   end do
end if
res%rows = [total, classified]
allocate (res%is_total(size(res%rows)))
res%is_total = .false.
res%is_total(1:size(total)) = .true.
contains
function subset(p, idx) result(q)
   type(ic_panel_t), intent(in) :: p
   integer, intent(in) :: idx(:)
   type(ic_panel_t) :: q
   q%scope = p%scope(idx); q%horizon = p%horizon(idx)
   q%formation_date = p%formation_date(idx); q%realisation_date = p%realisation_date(idx)
   q%asset = p%asset(idx); q%eligible = p%eligible(idx)
   q%signals = p%signals(idx, :); q%targets = p%targets(idx, :)
end function subset
end function compute_grouped_asset_ic

function distribution(rows, metric) result(d)
! _distribution: counts, quartiles, Tukey whiskers, positive fraction and SD of a metric
type(per_asset_ic_t), intent(in) :: rows(:)
integer, intent(in) :: metric
type(asset_ic_distribution_t) :: d
real(dp), allocatable :: all_v(:), v(:)
real(dp) :: whisker
if (metric == METRIC_IC) then
   all_v = rows%ic
else
   all_v = rows%slope
end if
v = pack(all_v, .not. is_nan(all_v))
d%metric = metric
d%n_assets = size(rows)
d%n_eligible_assets = count(rows%n_eligible > 0)
d%n_defined = size(v)
d%n_excluded = size(rows) - size(v)
d%n_windows = sum(rows%n_windows); d%n_eligible = sum(rows%n_eligible)
d%n_missing_score = sum(rows%n_missing_score); d%n_missing_target = sum(rows%n_missing_target)
d%n_dates = sum(rows%n_dates)
d%q1 = nan(); d%median = nan(); d%q3 = nan(); d%whisker_low = nan(); d%whisker_high = nan()
d%positive_fraction = nan(); d%std = nan()
if (size(v) > 0) then
   d%q1 = quantile(v, 0.25_dp); d%median = quantile(v, 0.5_dp); d%q3 = quantile(v, 0.75_dp)
   whisker = 1.5_dp*(d%q3 - d%q1)
   d%whisker_low = min(d%q1, minval(v, mask=v >= d%q1 - whisker))
   d%whisker_high = max(d%q3, maxval(v, mask=v <= d%q3 + whisker))
   d%positive_fraction = real(count(v > 0.0_dp), dp)/size(v)
end if
if (size(v) > 1) d%std = sqrt(sum((v - sum(v)/size(v))**2)/(size(v) - 1))
end function distribution

function grouped_asset_ic_page(g, signal, target, horizon, sample, group_order) result(page)
! GroupedAssetIC.page: one signal, target, horizon and sample; Total, each class of the order
! (default: sorted class codes) and Unclassified, with IC and slope distributions
type(grouped_asset_ic_t), intent(in) :: g
integer, intent(in) :: signal, target, horizon
integer, intent(in), optional :: sample, group_order(:)
type(asset_ic_page_t) :: page
integer :: smp, i, k, missing_id, m, p
integer, allocatable :: names(:), pops(:)
smp = 1
if (present(sample)) smp = sample
page%rows = pack([(i, i=1, size(g%rows))], g%rows%signal == signal .and. &
   g%rows%target == target .and. g%rows%horizon == horizon .and. g%rows%sample == smp)
if (size(page%rows) == 0) &
   call qis_error('no asset windows for this signal, target, horizon and sample')
allocate (names(0))
do k = 1, size(page%rows)
   i = page%rows(k)
   if (g%is_total(i) .or. g%group(i) == 0) cycle
   if (.not. any(names == g%group(i))) names = [names, g%group(i)]
end do
if (present(group_order)) then
   page%order = group_order
   do k = 1, size(names)
      if (.not. any(page%order == names(k))) call qis_error('group_order must contain every '// &
         'named class once and no null labels')
   end do
   do k = 1, size(page%order)
      if (count(page%order == page%order(k)) > 1 .or. page%order(k) == 0) &
         call qis_error('group_order must contain every named class once and no null labels')
   end do
else
   page%order = sort_int(names)
end if
missing_id = size(page%order) + 1
allocate (page%population_id(size(page%rows)))
do k = 1, size(page%rows)
   i = page%rows(k)
   if (g%is_total(i)) then
      page%population_id(k) = 0
   else
      page%population_id(k) = missing_id
      do m = 1, size(page%order)
         if (g%group(i) == page%order(m)) page%population_id(k) = m
      end do
   end if
end do
page%n_unclassified_assets = count(page%population_id == missing_id)
pops = [(p, p=0, size(page%order))]
if (page%n_unclassified_assets > 0) pops = [pops, missing_id]
allocate (page%distributions(2*size(pops)))
do p = 1, size(pops)
   do m = 1, 2
      page%distributions(2*(p - 1) + m) = distribution(g%rows(pack(page%rows, &
         page%population_id == pops(p))), m)
      page%distributions(2*(p - 1) + m)%population_id = pops(p)
      if (pops(p) >= 1 .and. pops(p) <= size(page%order)) &
         page%distributions(2*(p - 1) + m)%label = page%order(pops(p))
   end do
end do
contains
function sort_int(v) result(s)
   integer, intent(in) :: v(:)
   integer :: s(size(v)), ii, jj, tmp
   s = v
   do ii = 2, size(s)
      tmp = s(ii)
      jj = ii - 1
      do while (jj >= 1)
         if (s(jj) <= tmp) exit
         s(jj + 1) = s(jj)
         jj = jj - 1
      end do
      s(jj + 1) = tmp
   end do
end function sort_int
end function grouped_asset_ic_page

end module qis_grouped_asset_ic
