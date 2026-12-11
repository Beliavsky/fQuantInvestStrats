! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! The data behind the optional pages of qis/portfolio/reports/strategy_factsheet.py and
! strategy_benchmark_factsheet.py, translated from:
!   qis/portfolio/portfolio_data.py (PortfolioData): get_group_navs, get_total_nav_with_group_navs,
!      get_grouped_long_short_weights, get_grouped_cum_pnls, the data of plot_current_var,
!      plot_var_stack and plot_portfolio_grouped_var (compute_portfolio_vars), plot_best_worst_returns,
!      plot_contributors, get_performance_attribution_data (PNL, PNL_RISK, COSTS, TURNOVER,
!      VOL_ADJUSTED_TURNOVER), plot_portfolio_vols (compute_portfolio_vol), plot_vol_regimes and
!      get_brinson_inputs;
!   qis/portfolio/_asset_display.py: compact_groups;
!   qis/portfolio/multi_portfolio_data.py (MultiPortfolioData): get_aligned_weights,
!      get_aligned_turnover, the data of plot_exposures_diff, compute_brinson_attribution;
!   qis/portfolio/reports/lookthrough_exposures.py: _exposure_tables.
!
! Conventions: a portfolio_data_t from qis_backtester; time_period as optional start_date /
! end_date (serial dates, inclusive, absent = open); grouping as an asset-by-group partition
! matrix partition(n_instruments, n_groups) with group_names(n_groups) in display order (from
! qis_group_exposures.resolve_group_partition). A 0/1 partition with one group per instrument is
! the categorical (group_data Series) path; any other partition is a look-through matrix. Python's
! group order is the portfolio's group_order merged with the sorted labels: with group data set on
! the portfolio it is the first-seen label order (resolve_group_partition without group_order),
! with group_data passed only as a keyword (the factsheets) it is the sorted labels
! (group_order = sorted_labels(labels)). Outputs are plain arrays: dates(t), values(t, k) and
! names(k); per-group frames are values(t, column, group) with a membership mask.
module qis_portfolio_report_data
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_dates, only: date_range, infer_annualisation_factor, date_to_ymd
use qis_timeseries, only: tseries, ts_new, reindex_ffill
use qis_returns, only: to_returns, returns_to_nav, to_total_returns
use qis_ewm, only: compute_ewm_vol
use qis_turnover, only: TURNOVER_EXECUTED_NOTIONAL_NAV, TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS
use qis_backtester, only: portfolio_data_t, get_instruments_pnl, get_costs
use qis_group_exposures, only: group_len, aggregate_grouped_data
use qis_portfolio_analytics, only: pd_get_instruments_performance_attribution, &
   pd_get_instruments_pnl_risk_attribution, pd_compute_portfolio_vol
use qis_portfolio_analytics_ext, only: resample_bins, resample_sum, pd_get_weights_freq, &
   pd_get_turnover_ext, pd_compute_portfolio_vars
use qis_ewm_covar_risk, only: group_name_len
use qis_holdings_alpha, only: locate_rows, reindex_exact_rows
use qis_brinson, only: brinson_t, compute_brinson_attribution_table
use qis_regime_classifier, only: RC_RETURNS_QUANTILES, RC_VOLS_QUANTILES, RC_POSITIVE_NEGATIVE, &
   returns_quantiles_sampled_returns_with_regime_id, vols_quantiles_sampled_returns_with_regime_id, &
   positive_negative_sampled_returns_with_regime_id
implicit none
private

integer, parameter, public :: prd_name_len = 128
! SnapshotPeriod
integer, parameter, public :: SNAPSHOT_LAST = 1, SNAPSHOT_AVG = 2, SNAPSHOT_MAX = 3
! AttributionMetric (INST_PNL is a nav panel: qis_backtester.get_instruments_navs)
integer, parameter, public :: AM_PNL = 1, AM_PNL_RISK = 2, AM_COSTS = 4, AM_TURNOVER = 5, &
   AM_VOL_ADJUSTED_TURNOVER = 6
! the three columns of the grouped long / short frames
character(len=16), parameter, public :: LS_COLUMNS(3) = [character(len=16) :: 'Total', 'Net Long', &
   'Net Short']
integer, parameter, public :: MAX_GROUPS_FOR_DETAIL_PANELS = 10

public :: prd_get_group_navs, prd_get_total_nav_with_group_navs, &
   prd_get_grouped_long_short_weights, prd_get_grouped_cum_pnls, prd_compact_groups, &
   prd_compute_portfolio_vars, prd_current_var, prd_var_stack, prd_best_worst_returns, &
   prd_contributors, prd_get_performance_attribution_data, prd_compute_portfolio_vol, &
   prd_vol_regimes_data, prd_get_aligned_weights, prd_get_aligned_turnover, prd_exposures_diff, &
   prd_exposure_tables, prd_get_brinson_inputs, prd_compute_brinson_attribution, &
   prd_brinson_totals_columns, prd_date_label

contains

! ---------------------------------------------------------------- helpers

function prd_date_label(d) result(s)
! strftime('%d%b%Y'), e.g. '31Dec2024' (the date labels of plot_best_worst_returns / titles)
integer, intent(in) :: d
character(len=9) :: s
character(len=3), parameter :: months(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', &
   'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
integer :: y, m, dd
call date_to_ymd(d, y, m, dd)
write (s, "(i2.2,a3,i4.4)") dd, months(m), y
end function prd_date_label

logical function is_categorical(partition)
! a 0/1 partition with exactly one group per instrument (the group_data Series path)
real(dp), intent(in) :: partition(:, :)
integer :: i
is_categorical = .true.
do i = 1, size(partition, 1)
   if (any(partition(i, :) /= 0.0_dp .and. partition(i, :) /= 1.0_dp) .or. &
       count(partition(i, :) == 1.0_dp) /= 1) then
      is_categorical = .false.
      return
   end if
end do
end function is_categorical

subroutine partition_labels(partition, group_names, labels)
! instrument labels of a categorical partition
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
character(len=group_len), allocatable, intent(out) :: labels(:)
integer :: i
allocate (labels(size(partition, 1)))
do i = 1, size(partition, 1)
   labels(i) = group_names(maxloc(partition(i, :), dim=1))
end do
end subroutine partition_labels

subroutine check_partition(pd, partition, group_names)
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
if (size(partition, 1) /= size(pd%prices, 2)) &
   call qis_error('partition rows must be aligned with the portfolio instruments')
if (size(partition, 2) /= size(group_names)) call qis_error('group_names must name the partition columns')
end subroutine check_partition

pure real(dp) function nansum(x)
real(dp), intent(in) :: x(:)
nansum = sum(x, mask=.not. is_nan(x))
end function nansum

pure real(dp) function nanmean(x)
! pandas mean(skipna): NaN when nothing is observed
real(dp), intent(in) :: x(:)
integer :: k
k = count(.not. is_nan(x))
if (k == 0) then
   nanmean = nan()
else
   nanmean = sum(x, mask=.not. is_nan(x))/real(k, dp)
end if
end function nanmean

pure real(dp) function nanmax(x)
real(dp), intent(in) :: x(:)
if (all(is_nan(x))) then
   nanmax = nan()
else
   nanmax = maxval(x, mask=.not. is_nan(x))
end if
end function nanmax

pure real(dp) function sum_min_count1(x)
real(dp), intent(in) :: x(:)
if (all(is_nan(x))) then
   sum_min_count1 = nan()
else
   sum_min_count1 = sum(x, mask=.not. is_nan(x))
end if
end function sum_min_count1

function sorted_order(x) result(idx)
! stable ascending order of x (pandas sort_values; ties keep input order)
real(dp), intent(in) :: x(:)
integer, allocatable :: idx(:)
integer :: i, j, tmp
idx = [(i, i=1, size(x))]
do i = 2, size(x)
   j = i
   do while (j > 1)
      if (x(idx(j - 1)) <= x(idx(j))) exit
      tmp = idx(j); idx(j) = idx(j - 1); idx(j - 1) = tmp
      j = j - 1
   end do
end do
end function sorted_order

function tails(x, num) result(sel)
! sort_values().dropna() then the num smallest and num largest when there are more than 2 num
! (plot_top_bottom_performers / plot_best_worst_returns); positions into x
real(dp), intent(in) :: x(:)
integer, intent(in) :: num
integer, allocatable :: sel(:), idx(:), fin(:)
integer :: i, n
idx = sorted_order(x)
allocate (fin(0))
fin = pack(idx, [(.not. is_nan(x(idx(i))), i=1, size(idx))])
n = size(fin)
if (num >= 0 .and. n > 2*num) then
   sel = [fin(1:num), fin(n - num + 1:n)]
else
   sel = fin
end if
end function tails

function union_dates(a, b) result(u)
! sorted union of two sorted date vectors
integer, intent(in) :: a(:), b(:)
integer, allocatable :: u(:)
integer :: i, j, k
allocate (u(size(a) + size(b)))
i = 1; j = 1; k = 0
do while (i <= size(a) .or. j <= size(b))
   k = k + 1
   if (j > size(b)) then
      u(k) = a(i); i = i + 1
   else if (i > size(a)) then
      u(k) = b(j); j = j + 1
   else if (a(i) < b(j)) then
      u(k) = a(i); i = i + 1
   else if (b(j) < a(i)) then
      u(k) = b(j); j = j + 1
   else
      u(k) = a(i); i = i + 1; j = j + 1
   end if
end do
u = u(1:k)
end function union_dates

subroutine located_pnl(pd, dates, pnl, start_date, end_date, is_net)
! get_instruments_pnl(time_period=...) on the located rows
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: pnl(:, :)
integer, intent(in), optional :: start_date, end_date
logical, intent(in), optional :: is_net
real(dp), allocatable :: p(:, :)
integer, allocatable :: rows(:)
p = get_instruments_pnl(pd, is_net=is_net)
rows = locate_rows(pd%dates, start_date, end_date)
dates = pd%dates(rows)
pnl = p(rows, :)
end subroutine located_pnl

subroutine with_total_column(partition, group_names, total_column, part, names)
! split_grouped_data with total_column: a leading group holding every instrument
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
character(len=*), intent(in), optional :: total_column
real(dp), allocatable, intent(out) :: part(:, :)
character(len=group_len), allocatable, intent(out) :: names(:)
integer :: off, g
off = 0
if (present(total_column)) then
   if (len_trim(total_column) > 0) off = 1
end if
allocate (part(size(partition, 1), size(partition, 2) + off), names(size(partition, 2) + off))
if (off == 1) then
   part(:, 1) = 1.0_dp
   names(1) = total_column
end if
part(:, off + 1:) = partition
do g = 1, size(group_names)
   names(off + g) = group_names(g)
end do
end subroutine with_total_column

! ---------------------------------------------------------------- 1. group navs

subroutine prd_get_group_navs(pd, partition, group_names, dates, navs, names, &
   constant_trade_level, is_add_group_total, start_date, end_date)
! PortfolioData.get_group_navs: the located instrument pnl summed by group (NaN = 0; with
! is_add_group_total a leading column named pd%ticker summing every instrument) compounded by
! returns_to_nav. The group total excludes trading costs, so it is not the portfolio nav.
! navs(t, [1 +] n_groups), names = [ticker,] group_names
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: navs(:, :)
character(len=group_len), allocatable, intent(out) :: names(:)
logical, intent(in), optional :: constant_trade_level, is_add_group_total
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: pnl(:, :), grouped(:, :)
logical :: tot
integer :: g, off
call check_partition(pd, partition, group_names)
tot = .false.
if (present(is_add_group_total)) tot = is_add_group_total
call located_pnl(pd, dates, pnl, start_date, end_date)
grouped = aggregate_grouped_data(pnl, partition, add_total=tot)
navs = returns_to_nav(grouped, constant_trade_level=constant_trade_level)
off = merge(1, 0, tot)
allocate (names(size(group_names) + off))
if (tot) names(1) = pd%ticker
do g = 1, size(group_names)
   names(g + off) = group_names(g)
end do
end subroutine prd_get_group_navs

subroutine prd_get_total_nav_with_group_navs(pd, partition, group_names, dates, navs, names, &
   start_date, end_date)
! PortfolioData.get_total_nav_with_group_navs: the located portfolio nav (column 1, named
! pd%ticker) followed by the group navs of prd_get_group_navs
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: navs(:, :)
character(len=group_len), allocatable, intent(out) :: names(:)
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: gn(:, :)
character(len=group_len), allocatable :: gnames(:)
integer, allocatable :: rows(:)
integer :: g
call prd_get_group_navs(pd, partition, group_names, dates, gn, gnames, start_date=start_date, &
   end_date=end_date)
rows = locate_rows(pd%dates, start_date, end_date)
allocate (navs(size(dates), size(gn, 2) + 1), names(size(gnames) + 1))
navs(:, 1) = pd%nav(rows)
navs(:, 2:) = gn
names(1) = pd%ticker
do g = 1, size(gnames)
   names(g + 1) = gnames(g)
end do
end subroutine prd_get_total_nav_with_group_navs

! ---------------------------------------------------------------- 2. / 3. grouped frames

subroutine prd_get_grouped_long_short_weights(pd, partition, group_names, dates, agg, by_inst, &
   members, names, weights_freq, total_column, start_date, end_date)
! PortfolioData.get_grouped_long_short_weights: realised weights resampled at weights_freq
! (default 'W-WED' = last value, ffill; '' = None) and located, split by group
! (split_grouped_data; a non-empty total_column adds a leading group of all instruments).
!   agg(t, 3, g): per group the columns LS_COLUMNS = Total (nansum), Net Long (nansum of the
!      positive weights), Net Short (nansum of the negative weights) - "<group> aggregated"
!   by_inst(t, n, g): the instrument weights of the group (times the look-through fraction),
!      NaN for instruments outside the group - "<group> by instrument", columns where members
!   members(n, g): instrument i belongs to group g; names(g): [total_column,] group_names
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: agg(:, :, :), by_inst(:, :, :)
logical, allocatable, intent(out) :: members(:, :)
character(len=group_len), allocatable, intent(out) :: names(:)
character(len=*), intent(in), optional :: weights_freq, total_column
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: w(:, :), part(:, :)
character(len=:), allocatable :: fr
integer :: g, i, t, nt, n, ng
real(dp) :: v
call check_partition(pd, partition, group_names)
fr = 'W-WED'
if (present(weights_freq)) fr = trim(weights_freq)
call pd_get_weights_freq(pd, fr, dates, w, start_date=start_date, end_date=end_date)
call with_total_column(partition, group_names, total_column, part, names)
nt = size(w, 1); n = size(w, 2); ng = size(part, 2)
allocate (agg(nt, 3, ng), by_inst(nt, n, ng), members(n, ng))
members = part /= 0.0_dp
by_inst = nan()
agg = 0.0_dp
do g = 1, ng
   do i = 1, n
      if (.not. members(i, g)) cycle
      by_inst(:, i, g) = w(:, i)*part(i, g)
      do t = 1, nt
         v = by_inst(t, i, g)
         if (is_nan(v)) cycle
         agg(t, 1, g) = agg(t, 1, g) + v
         if (v > 0.0_dp) agg(t, 2, g) = agg(t, 2, g) + v
         if (v < 0.0_dp) agg(t, 3, g) = agg(t, 3, g) + v
      end do
   end do
end do
end subroutine prd_get_grouped_long_short_weights

subroutine prd_get_grouped_cum_pnls(pd, partition, group_names, dates, agg, by_inst, members, &
   names, start_date, end_date)
! PortfolioData.get_grouped_cum_pnls: the located instrument pnl (NaN = 0) split by group.
!   agg(t, 3, g): cumulative sums of LS_COLUMNS = Total (group pnl), Net Long (pnl of the
!      instruments with a positive realised weight on the date), Net Short (negative weight)
!   by_inst(t, n, g): cumulative instrument pnl of the group (times the look-through
!      fraction), NaN outside the group; members(n, g); names = group_names
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: agg(:, :, :), by_inst(:, :, :)
logical, allocatable, intent(out) :: members(:, :)
character(len=group_len), allocatable, intent(out) :: names(:)
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: pnl(:, :), w(:, :)
integer, allocatable :: rows(:)
integer :: g, i, t, nt, n, ng
real(dp) :: v
call check_partition(pd, partition, group_names)
call located_pnl(pd, dates, pnl, start_date, end_date)
where (is_nan(pnl)) pnl = 0.0_dp
rows = locate_rows(pd%dates, start_date, end_date)
w = pd%weights(rows, :)
do t = 2, size(w, 1)      ! reindex(method='ffill').ffill()
   where (is_nan(w(t, :))) w(t, :) = w(t - 1, :)
end do
nt = size(pnl, 1); n = size(pnl, 2); ng = size(partition, 2)
allocate (agg(nt, 3, ng), by_inst(nt, n, ng), members(n, ng), names(ng))
do g = 1, ng
   names(g) = group_names(g)
end do
members = partition /= 0.0_dp
by_inst = nan()
agg = 0.0_dp
do g = 1, ng
   do i = 1, n
      if (.not. members(i, g)) cycle
      by_inst(:, i, g) = pnl(:, i)*partition(i, g)
      do t = 1, nt
         v = by_inst(t, i, g)
         agg(t, 1, g) = agg(t, 1, g) + v
         if (w(t, i) > 0.0_dp) agg(t, 2, g) = agg(t, 2, g) + v
         if (w(t, i) < 0.0_dp) agg(t, 3, g) = agg(t, 3, g) + v
      end do
   end do
   do t = 2, nt
      agg(t, :, g) = agg(t, :, g) + agg(t - 1, :, g)
      by_inst(t, :, g) = by_inst(t, :, g) + by_inst(t - 1, :, g)
   end do
end do
end subroutine prd_get_grouped_cum_pnls

subroutine prd_compact_groups(agg, by_inst, members, names, max_groups)
! _asset_display.compact_groups: with more than max_groups (default 10) groups, not counting a
! group named 'Total', the frames collapse into one group 'All instruments (k groups)': the
! 'Total' group when present, else the sum of the group aggregates and the instrument columns
! (instruments split across groups summed, min_count=1). Unchanged otherwise.
real(dp), allocatable, intent(inout) :: agg(:, :, :), by_inst(:, :, :)
logical, allocatable, intent(inout) :: members(:, :)
character(len=group_len), allocatable, intent(inout) :: names(:)
integer, intent(in), optional :: max_groups
real(dp), allocatable :: a(:, :, :), b(:, :, :)
logical, allocatable :: m(:, :)
integer :: mg, ng, itot, t, i
character(len=16) :: buf
mg = MAX_GROUPS_FOR_DETAIL_PANELS
if (present(max_groups)) mg = max_groups
itot = findloc(names, 'Total', dim=1)
ng = size(names) - merge(1, 0, itot > 0)
if (ng <= mg) return
allocate (a(size(agg, 1), 3, 1), b(size(by_inst, 1), size(by_inst, 2), 1), m(size(members, 1), 1))
if (itot > 0) then
   a(:, :, 1) = agg(:, :, itot)
   b(:, :, 1) = by_inst(:, :, itot)
   m(:, 1) = members(:, itot)
else
   a(:, :, 1) = sum(agg, dim=3)
   do i = 1, size(by_inst, 2)
      m(i, 1) = any(members(i, :))
      do t = 1, size(by_inst, 1)
         b(t, i, 1) = sum_min_count1(pack(by_inst(t, i, :), members(i, :)))
      end do
   end do
end if
call move_alloc(a, agg)
call move_alloc(b, by_inst)
call move_alloc(m, members)
write (buf, "(i0)") ng
deallocate (names)
allocate (names(1))
names(1) = 'All instruments ('//trim(buf)//' groups)'
end subroutine prd_compact_groups

! ---------------------------------------------------------------- 4. VaR

subroutine prd_compute_portfolio_vars(pd, partition, group_names, var_dates, portfolio_vars, &
   var_names, instrument_vars, is_correlated, freq, vol_span, total_column, start_date, end_date)
! PortfolioData.compute_portfolio_vars with the groups of the partition (the data of
! plot_portfolio_grouped_var): 99% VaR by group with the total first (total_column default
! 'Total'; '' = None) of the realised weights resampled to freq (default 'B') - is_correlated
! (default .true.): EWM covariance of each group's sub-portfolio; otherwise the nansum of the
! instrument VaRs 2.3263 sigma_i |w_i| (EWM vols, span vol_span default 33), and instrument_vars
! (t, n) is allocated. portfolio_vars(t, [1 +] g), var_names = [total_column,] group_names
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
integer, allocatable, intent(out) :: var_dates(:)
real(dp), allocatable, intent(out) :: portfolio_vars(:, :), instrument_vars(:, :)
character(len=group_name_len), allocatable, intent(out) :: var_names(:)
logical, intent(in), optional :: is_correlated
character(len=*), intent(in), optional :: freq, total_column
real(dp), intent(in), optional :: vol_span
integer, intent(in), optional :: start_date, end_date
character(len=group_len), allocatable :: labels(:), order(:)
integer :: g
call check_partition(pd, partition, group_names)
if (is_categorical(partition)) then
   call partition_labels(partition, group_names, labels)
   allocate (order(size(group_names)))
   do g = 1, size(group_names)
      order(g) = group_names(g)
   end do
   call pd_compute_portfolio_vars(pd, var_dates, portfolio_vars, var_names, instrument_vars, &
      is_correlated=is_correlated, freq=freq, total_column=total_column, vol_span=vol_span, &
      group_data=labels, group_order=order, start_date=start_date, end_date=end_date)
else
   call pd_compute_portfolio_vars(pd, var_dates, portfolio_vars, var_names, instrument_vars, &
      is_correlated=is_correlated, freq=freq, total_column=total_column, vol_span=vol_span, &
      lookthrough_matrix=partition, lookthrough_groups=group_names, start_date=start_date, &
      end_date=end_date)
end if
end subroutine prd_compute_portfolio_vars

subroutine prd_current_var(pd, partition, group_names, values, names, period, snapshot_period, &
   is_grouped, is_correlated, freq, vol_span, total_column, start_date, end_date)
! the bars of PortfolioData.plot_current_var: with is_grouped (default .false.) the group VaRs
! with the total first (total_column default 'Total'), otherwise the instrument VaRs (only for
! is_correlated = .false.; is_correlated default .true.), at snapshot_period SNAPSHOT_LAST
! (default: the last row, dated period(2)), SNAPSHOT_AVG (mean) or SNAPSHOT_MAX (max) over the
! located VaR dates period(1) .. period(2)
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
real(dp), allocatable, intent(out) :: values(:)
character(len=group_name_len), allocatable, intent(out) :: names(:)
integer, intent(out) :: period(2)
integer, intent(in), optional :: snapshot_period
logical, intent(in), optional :: is_grouped, is_correlated
character(len=*), intent(in), optional :: freq, total_column
real(dp), intent(in), optional :: vol_span
integer, intent(in), optional :: start_date, end_date
integer, allocatable :: vd(:)
real(dp), allocatable :: pv(:, :), iv(:, :), v(:, :)
character(len=group_name_len), allocatable :: vn(:)
logical :: grouped, corr
integer :: snap, j
snap = SNAPSHOT_LAST
if (present(snapshot_period)) snap = snapshot_period
grouped = .false.
if (present(is_grouped)) grouped = is_grouped
corr = .true.
if (present(is_correlated)) corr = is_correlated
if (.not. grouped .and. corr) call qis_error('instrument var is not defined for correlated var')
call prd_compute_portfolio_vars(pd, partition, group_names, vd, pv, vn, iv, is_correlated=corr, &
   freq=freq, vol_span=vol_span, total_column=total_column, start_date=start_date, end_date=end_date)
if (grouped) then
   v = pv
   names = vn
else
   v = iv
   allocate (names(size(iv, 2)))
   do j = 1, size(iv, 2)
      write (names(j), "('instrument ',i0)") j
   end do
end if
if (size(vd) == 0) call qis_error('no VaR observations in the period')
period = [vd(1), vd(size(vd))]
allocate (values(size(v, 2)))
do j = 1, size(v, 2)
   select case (snap)
   case (SNAPSHOT_LAST)
      values(j) = v(size(v, 1), j)
   case (SNAPSHOT_AVG)
      values(j) = nanmean(v(:, j))
   case (SNAPSHOT_MAX)
      values(j) = nanmax(v(:, j))
   case default
      call qis_error('unknown snapshot_period')
   end select
end do
end subroutine prd_current_var

subroutine prd_var_stack(pd, partition, group_names, dates, shares, names, is_grouped, &
   is_correlated, freq, vol_span, stack_freq, start_date, end_date)
! the stack of PortfolioData.plot_var_stack: the group VaRs (is_grouped, default) or the
! instrument VaRs (is_correlated = .false. only; is_correlated default .true.) without total,
! located, sampled by DataFrame.asfreq(stack_freq, method='ffill') (default 'W-WED'; '' = None)
! and divided by their row nansum: shares(t, k) of the VaR, NaN on rows with no VaR
type(portfolio_data_t), intent(in) :: pd
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: shares(:, :)
character(len=group_name_len), allocatable, intent(out) :: names(:)
logical, intent(in), optional :: is_grouped, is_correlated
character(len=*), intent(in), optional :: freq, stack_freq
real(dp), intent(in), optional :: vol_span
integer, intent(in), optional :: start_date, end_date
integer, allocatable :: vd(:)
real(dp), allocatable :: pv(:, :), iv(:, :), v(:, :)
character(len=group_name_len), allocatable :: vn(:)
character(len=:), allocatable :: sf
logical :: grouped, corr
integer :: i, j
real(dp) :: s
grouped = .true.
if (present(is_grouped)) grouped = is_grouped
corr = .true.
if (present(is_correlated)) corr = is_correlated
if (.not. grouped .and. corr) call qis_error('instrument var is not defined for correlated var')
sf = 'W-WED'
if (present(stack_freq)) sf = trim(stack_freq)
call prd_compute_portfolio_vars(pd, partition, group_names, vd, pv, vn, iv, is_correlated=corr, &
   freq=freq, vol_span=vol_span, total_column='', start_date=start_date, end_date=end_date)
if (grouped) then
   v = pv
   names = vn
else
   v = iv
   allocate (names(size(iv, 2)))
   do j = 1, size(iv, 2)
      write (names(j), "('instrument ',i0)") j
   end do
end if
if (len(sf) > 0 .and. size(vd) > 0) then
   dates = date_range(vd(1), vd(size(vd)), sf)
   v = reindex_ffill(vd, v, dates)
else
   dates = vd
end if
allocate (shares(size(v, 1), size(v, 2)))
do i = 1, size(v, 1)
   s = nansum(v(i, :))
   if (s == 0.0_dp) then
      shares(i, :) = nan()
   else
      shares(i, :) = v(i, :)/s
   end if
end do
end subroutine prd_var_stack

! ---------------------------------------------------------------- 5. / 6. tails

subroutine prd_best_worst_returns(pd, num_returns, returns, dates, freq, start_date, end_date)
! the bars of PortfolioData.plot_best_worst_returns: the returns of the located portfolio nav
! (native grid, or sampled at freq) sorted ascending, missing dropped, and when there are more
! than 2 num_returns (default 10) the num_returns worst followed by the num_returns best;
! dates(k) are the return dates (labels via prd_date_label, '%d%b%Y')
type(portfolio_data_t), intent(in) :: pd
integer, intent(in), optional :: num_returns
real(dp), allocatable, intent(out) :: returns(:)
integer, allocatable, intent(out) :: dates(:)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: start_date, end_date
type(tseries) :: r
integer, allocatable :: rows(:), sel(:)
integer :: num
num = 10
if (present(num_returns)) num = num_returns
rows = locate_rows(pd%dates, start_date, end_date)
r = to_returns(ts_new(pd%dates(rows), reshape(pd%nav(rows), [size(rows), 1])), freq=freq)
sel = tails(r%x(:, 1), num)
returns = r%x(sel, 1)
dates = r%dates(sel)
end subroutine prd_best_worst_returns

subroutine prd_contributors(pd, values, inst_idx, num_assets, start_date, end_date)
! the bars of PortfolioData.plot_contributors (plot_top_bottom_performers): total returns of the
! instrument navs compounded from the located instrument pnl (NaN = 0), sorted ascending, missing
! dropped, and with num_assets (absent = None) the num_assets bottom followed by the num_assets
! top when there are more than 2 num_assets; inst_idx(k) are the instrument columns
type(portfolio_data_t), intent(in) :: pd
real(dp), allocatable, intent(out) :: values(:)
integer, allocatable, intent(out) :: inst_idx(:)
integer, intent(in), optional :: num_assets, start_date, end_date
integer, allocatable :: dates(:)
real(dp), allocatable :: pnl(:, :), navs(:, :), tr(:)
integer :: num
num = -1
if (present(num_assets)) num = num_assets
call located_pnl(pd, dates, pnl, start_date, end_date)
where (is_nan(pnl)) pnl = 0.0_dp
navs = returns_to_nav(pnl)
tr = to_total_returns(dates, navs)
inst_idx = tails(tr, num)
values = tr(inst_idx)
end subroutine prd_contributors

! ---------------------------------------------------------------- 7. attribution data

subroutine prd_get_performance_attribution_data(pd, attribution_metric, values, vols, &
   start_date, end_date)
! PortfolioData.get_performance_attribution_data per instrument over the located period:
!   AM_PNL: compounded pnl contributions; AM_PNL_RISK: Euler shares of the pnl variance;
!   AM_COSTS: realised costs divided by nav, summed;
!   AM_TURNOVER: annualised mean (infer_annualisation_factor_from_df of the located turnover
!      dates) of the executed-notional turnover;
!   AM_VOL_ADJUSTED_TURNOVER: the same of the volatility-normalised weight turnover of the dated
!      input weights (portfolios from backtest_model_portfolio_dated); vols(t_w, n) default: the
!      annualised EWM vol (span 33) of the instrument log returns at the input weight dates
type(portfolio_data_t), intent(in) :: pd
integer, intent(in) :: attribution_metric
real(dp), allocatable, intent(out) :: values(:)
real(dp), intent(in), optional :: vols(:, :)
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: c(:, :), t(:, :), v(:, :), iv(:, :)
integer, allocatable :: rows(:), dates(:)
type(tseries) :: rets
real(dp) :: an
integer :: j
select case (attribution_metric)
case (AM_PNL)
   values = pd_get_instruments_performance_attribution(pd, start_date, end_date)
case (AM_PNL_RISK)
   values = pd_get_instruments_pnl_risk_attribution(pd, start_date, end_date)
case (AM_COSTS)
   c = get_costs(pd, add_total=.false., roll_period=0)
   rows = locate_rows(pd%dates, start_date, end_date)
   allocate (values(size(c, 2)))
   do j = 1, size(c, 2)
      values(j) = nansum(c(rows, j))
   end do
case (AM_TURNOVER, AM_VOL_ADJUSTED_TURNOVER)
   if (attribution_metric == AM_TURNOVER) then
      call pd_get_turnover_ext(pd, dates, t, add_total=.false., roll_period=0, vols=vols, &
         start_date=start_date, end_date=end_date)
   else
      if (present(vols)) then
         v = vols
      else
         if (.not. pd%has_dated_input_weights) call qis_error('input_weights must be a pandas '// &
            'DataFrame for volatility-normalized weight turnover')
         rets = to_returns(ts_new(pd%dates, pd%prices), is_log_returns=.true.)
         iv = compute_ewm_vol(rets%x, span=33.0_dp, annualize=.true., dates=pd%dates)
         v = reindex_exact_rows(pd%dates, iv, pd%input_weight_dates)
      end if
      call pd_get_turnover_ext(pd, dates, t, add_total=.false., roll_period=0, &
         computation_type=TURNOVER_VOLATILITY_NORMALIZED_WEIGHTS, vols=v, start_date=start_date, &
         end_date=end_date)
   end if
   an = infer_annualisation_factor(dates)
   allocate (values(size(t, 2)))
   do j = 1, size(t, 2)
      values(j) = an*nanmean(t(:, j))
   end do
case default
   call qis_error('unsupported attribution_metric')
end select
end subroutine prd_get_performance_attribution_data

! ---------------------------------------------------------------- 8. portfolio vols

subroutine prd_compute_portfolio_vol(pd, dates, vols, names, freq, span, start_date, end_date)
! the two series of PortfolioData.plot_portfolio_vols (compute_portfolio_vol, freq default
! 'W-WED', span 13): vols(:, 1) 'instrument weighted vol', vols(:, 2) 'strategy returns vol'
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: vols(:, :)
character(len=group_len), intent(out) :: names(2)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: span, start_date, end_date
call pd_compute_portfolio_vol(pd, dates, vols, freq=freq, span=span, start_date=start_date, &
   end_date=end_date)
names(1) = 'instrument weighted vol'
names(2) = 'strategy returns vol'
end subroutine prd_compute_portfolio_vol

! ---------------------------------------------------------------- 9. vol regimes

subroutine prd_vol_regimes_data(pd, benchmark_dates, benchmark_price, benchmark_name, &
   sampled_returns, regime_id, partition, group_names, is_grouped, regime_classifier, freq, q, &
   q_int, start_date, end_date)
! the data of PortfolioData.plot_vol_regimes (plot_regime_boxplot): the panel [benchmark price
! reindexed (ffill) onto the located nav dates, portfolio nav, group navs (is_grouped, default
! .true., needs partition)] classified by regime_classifier (default RC_RETURNS_QUANTILES with
! freq 'ME', as the factsheets pass it; RC_VOLS_QUANTILES default freq 'QE', q_int buckets;
! RC_POSITIVE_NEGATIVE) without the first row (.iloc[1:]). sampled_returns columns:
! benchmark_name, pd%ticker, group names; regime_id: 0-based regime codes (-1 unclassified)
type(portfolio_data_t), intent(in) :: pd
integer, intent(in) :: benchmark_dates(:)
real(dp), intent(in) :: benchmark_price(:)
character(len=*), intent(in) :: benchmark_name
type(tseries), intent(out) :: sampled_returns
integer, allocatable, intent(out) :: regime_id(:)
real(dp), intent(in), optional :: partition(:, :), q(:)
character(len=*), intent(in), optional :: group_names(:), freq
logical, intent(in), optional :: is_grouped
integer, intent(in), optional :: regime_classifier, q_int, start_date, end_date
type(tseries) :: px, sr
integer, allocatable :: dates(:), rows(:), rid(:)
real(dp), allocatable :: navs(:, :), b(:, :)
character(len=group_len), allocatable :: names(:)
character(len=:), allocatable :: fq
logical :: grouped
integer :: rc, j, n
grouped = .true.
if (present(is_grouped)) grouped = is_grouped
rc = RC_RETURNS_QUANTILES
if (present(regime_classifier)) rc = regime_classifier
if (grouped) then
   if (.not. (present(partition) .and. present(group_names))) &
      call qis_error('is_grouped requires partition and group_names')
   call prd_get_total_nav_with_group_navs(pd, partition, group_names, dates, navs, names, &
      start_date, end_date)
else
   rows = locate_rows(pd%dates, start_date, end_date)
   dates = pd%dates(rows)
   navs = reshape(pd%nav(rows), [size(rows), 1])
   allocate (names(1))
   names(1) = pd%ticker
end if
b = reindex_ffill(benchmark_dates, reshape(benchmark_price, [size(benchmark_price), 1]), dates)
n = size(navs, 2) + 1
px%dates = dates
allocate (px%x(size(dates), n), px%names(n))
px%x(:, 1) = b(:, 1)
px%x(:, 2:) = navs
px%names(1) = benchmark_name
do j = 1, size(names)
   px%names(j + 1) = names(j)
end do
select case (rc)
case (RC_RETURNS_QUANTILES)
   fq = 'ME'
   if (present(freq)) fq = freq
   call returns_quantiles_sampled_returns_with_regime_id(px, benchmark_name, sr, rid, freq=fq, &
      q=q, q_int=q_int)
case (RC_VOLS_QUANTILES)
   fq = 'QE'
   if (present(freq)) fq = freq
   call vols_quantiles_sampled_returns_with_regime_id(px, benchmark_name, sr, rid, freq=fq, q=q_int)
case (RC_POSITIVE_NEGATIVE)
   fq = 'ME'
   if (present(freq)) fq = freq
   call positive_negative_sampled_returns_with_regime_id(px, benchmark_name, sr, rid, freq=fq)
case default
   call qis_error('unknown regime_classifier')
end select
n = size(sr%dates)
sampled_returns%dates = sr%dates(2:n)
sampled_returns%x = sr%x(2:n, :)
sampled_returns%names = sr%names
regime_id = rid(2:n)
end subroutine prd_vol_regimes_data

! ---------------------------------------------------------------- 10. multi-portfolio exposures

subroutine prd_get_aligned_weights(strategy, benchmark, s_dates, s_weights, b_dates, b_weights, &
   freq, is_input_weights, partition, start_date, end_date)
! MultiPortfolioData.get_aligned_weights (is_grouped = partition present): each portfolio's
! weights (dated input weights with is_input_weights, default .true., where the portfolio has
! them, else realised weights) resampled at freq (absent or '' = None: native dates), grouped
! without total, located; each on its own dates. Columns: the shared instruments, or the
! partition groups (Python reindexes grouped columns to the benchmark's group_order, i.e. the
! partition order when the groups are set on the portfolios)
type(portfolio_data_t), intent(in) :: strategy, benchmark
integer, allocatable, intent(out) :: s_dates(:), b_dates(:)
real(dp), allocatable, intent(out) :: s_weights(:, :), b_weights(:, :)
character(len=*), intent(in), optional :: freq
logical, intent(in), optional :: is_input_weights
real(dp), intent(in), optional :: partition(:, :)
integer, intent(in), optional :: start_date, end_date
character(len=:), allocatable :: fr
logical :: inp
fr = ''
if (present(freq)) fr = trim(freq)
inp = .true.
if (present(is_input_weights)) inp = is_input_weights
call pd_get_weights_freq(strategy, fr, s_dates, s_weights, is_input_weights=inp, &
   partition=partition, add_total=.false., start_date=start_date, end_date=end_date)
call pd_get_weights_freq(benchmark, fr, b_dates, b_weights, is_input_weights=inp, &
   partition=partition, add_total=.false., start_date=start_date, end_date=end_date)
end subroutine prd_get_aligned_weights

subroutine prd_get_aligned_turnover(strategy, benchmark, s_dates, s_turnover, b_dates, b_turnover, &
   turnover_rolling_period, freq_turnover, partition, computation_type, vols, start_date, end_date)
! MultiPortfolioData.get_aligned_turnover: each portfolio's turnover (default executed notional
! over nav) without total, grouped by the partition when present (rows with no turnover NaN),
! bin-summed at freq_turnover (default 'B', min_count=1; '' = None), rolling-summed over
! turnover_rolling_period (default 260; <= 0 = None), located; columns as prd_get_aligned_weights
type(portfolio_data_t), intent(in) :: strategy, benchmark
integer, allocatable, intent(out) :: s_dates(:), b_dates(:)
real(dp), allocatable, intent(out) :: s_turnover(:, :), b_turnover(:, :)
integer, intent(in), optional :: turnover_rolling_period, computation_type
character(len=*), intent(in), optional :: freq_turnover
real(dp), intent(in), optional :: partition(:, :), vols(:, :)
integer, intent(in), optional :: start_date, end_date
character(len=:), allocatable :: fr
integer :: roll
fr = 'B'
if (present(freq_turnover)) fr = trim(freq_turnover)
roll = 260
if (present(turnover_rolling_period)) roll = turnover_rolling_period
call pd_get_turnover_ext(strategy, s_dates, s_turnover, add_total=.false., roll_period=roll, &
   computation_type=computation_type, vols=vols, partition=partition, freq=fr, &
   start_date=start_date, end_date=end_date)
call pd_get_turnover_ext(benchmark, b_dates, b_turnover, add_total=.false., roll_period=roll, &
   computation_type=computation_type, vols=vols, partition=partition, freq=fr, &
   start_date=start_date, end_date=end_date)
end subroutine prd_get_aligned_turnover

subroutine prd_exposures_diff(portfolio1, portfolio2, partition, dates, diff, freq, start_date, &
   end_date)
! the series of MultiPortfolioData.plot_exposures_diff: grouped realised weights (no total) of
! portfolio1 minus those of portfolio2, both resampled at freq (default 'W-WED'; last, ffill)
! and located, on the union of their dates (NaN where one side has no row); diff(t, g)
type(portfolio_data_t), intent(in) :: portfolio1, portfolio2
real(dp), intent(in) :: partition(:, :)
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: diff(:, :)
character(len=*), intent(in), optional :: freq
integer, intent(in), optional :: start_date, end_date
integer, allocatable :: d1(:), d2(:)
real(dp), allocatable :: e1(:, :), e2(:, :)
character(len=:), allocatable :: fr
fr = 'W-WED'
if (present(freq)) fr = trim(freq)
call pd_get_weights_freq(portfolio1, fr, d1, e1, partition=partition, add_total=.false., &
   start_date=start_date, end_date=end_date)
call pd_get_weights_freq(portfolio2, fr, d2, e2, partition=partition, add_total=.false., &
   start_date=start_date, end_date=end_date)
dates = union_dates(d1, d2)
diff = reindex_exact_rows(d1, e1, dates) - reindex_exact_rows(d2, e2, dates)
end subroutine prd_exposures_diff

subroutine shared_window(portfolios, baseline, end_date_out, start_date, end_date)
! the NAV dates shared by all portfolios (inner join, dropna), located: first and last date
type(portfolio_data_t), intent(in) :: portfolios(:)
integer, intent(out) :: baseline, end_date_out
integer, intent(in), optional :: start_date, end_date
integer, allocatable :: common(:), rows(:)
logical, allocatable :: keep(:)
integer :: p, i, k
common = pack(portfolios(1)%dates, is_finite(portfolios(1)%nav))
do p = 2, size(portfolios)
   allocate (keep(size(common)))
   do i = 1, size(common)
      k = findloc(portfolios(p)%dates, common(i), dim=1)
      keep(i) = .false.
      if (k > 0) keep(i) = is_finite(portfolios(p)%nav(k))
   end do
   common = pack(common, keep)
   deallocate (keep)
end do
rows = locate_rows(common, start_date, end_date)
if (size(rows) < 2) call qis_error('at least two shared NAV observations are required')
baseline = common(rows(1))
end_date_out = common(rows(size(rows)))
end subroutine shared_window

subroutine prd_exposure_tables(portfolios, partition, average, current, baseline, last_date, &
   start_date, end_date)
! lookthrough_exposures._exposure_tables: on the NAV dates shared by all portfolios within the
! period (baseline = first, last_date = last), average(g, p) is the mean over the return dates
! in (baseline, last_date] of each portfolio's prior realised weights (weights.shift(1), NaN = 0)
! times the partition, current(g, p) the realised weights at last_date times the partition.
! The strategy-vs-benchmark Brinson page plots average(:, 1) - average(:, 2)
type(portfolio_data_t), intent(in) :: portfolios(:)
real(dp), intent(in) :: partition(:, :)
real(dp), allocatable, intent(out) :: average(:, :), current(:, :)
integer, intent(out) :: baseline, last_date
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: pw(:, :), x(:, :)
integer, allocatable :: rows(:)
integer :: p, i, k, nprev
logical :: keep
call shared_window(portfolios, baseline, last_date, start_date, end_date)
allocate (average(size(partition, 2), size(portfolios)), current(size(partition, 2), size(portfolios)))
nprev = -1
do p = 1, size(portfolios)
   associate (pd => portfolios(p))
      if (size(partition, 1) /= size(pd%weights, 2)) &
         call qis_error('partition rows must be aligned with the portfolio instruments')
      allocate (rows(0))
      do i = 2, size(pd%dates)
         keep = pd%dates(i) > baseline .and. pd%dates(i) <= last_date
         if (keep) rows = [rows, i]
      end do
      if (size(rows) == 0) call qis_error('Look-through factsheet has no shared return intervals')
      if (nprev >= 0 .and. size(rows) /= nprev) &
         call qis_error('Look-through comparisons require matching native return dates')
      nprev = size(rows)
      pw = pd%weights(rows - 1, :)
      where (is_nan(pw)) pw = 0.0_dp
      x = matmul(pw, partition)
      average(:, p) = sum(x, dim=1)/real(size(rows), dp)
      k = findloc(pd%dates, last_date, dim=1)
      pw = pd%weights(k:k, :)
      where (is_nan(pw)) pw = 0.0_dp
      x = matmul(pw, partition)
      current(:, p) = x(1, :)
      deallocate (rows)
   end associate
end do
end subroutine prd_exposure_tables

! ---------------------------------------------------------------- 11. Brinson

subroutine prd_get_brinson_inputs(pd, dates, pnl, weights, freq, is_net, start_date, end_date)
! PortfolioData.get_brinson_inputs: the arithmetic instrument pnl (net of realised costs over the
! preceding nav with is_net) from the second observation on, with the prior realised weights
! (weights.shift(1)); located on the return dates; with freq (absent = None) the contributions
! chained on within-bin portfolio wealth and summed (min_count=1), the weights averaged per bin
type(portfolio_data_t), intent(in) :: pd
integer, allocatable, intent(out) :: dates(:)
real(dp), allocatable, intent(out) :: pnl(:, :), weights(:, :)
character(len=*), intent(in), optional :: freq
logical, intent(in), optional :: is_net
integer, intent(in), optional :: start_date, end_date
real(dp), allocatable :: p(:, :), growth(:), prior(:), wsum(:, :), out(:, :)
integer, allocatable :: rows(:), labels(:), bin(:), od(:), cnt(:, :)
integer :: nt, i, n
p = get_instruments_pnl(pd, is_net=is_net)
nt = size(pd%dates)
if (nt < 2) then
   allocate (dates(0), pnl(0, size(p, 2)), weights(0, size(p, 2)))
   return
end if
dates = pd%dates(2:nt)
pnl = p(2:nt, :)
weights = pd%weights(1:nt - 1, :)
rows = locate_rows(dates, start_date, end_date)
dates = dates(rows)
pnl = pnl(rows, :)
weights = weights(rows, :)
if (.not. present(freq)) return
if (len_trim(freq) == 0 .or. size(dates) == 0) return
call resample_bins(dates, trim(freq), labels, bin)
n = size(dates)
allocate (growth(n), prior(n))
do i = 1, n
   growth(i) = 1.0_dp + nansum(pnl(i, :))
   prior(i) = 1.0_dp
   if (i > 1) then
      if (bin(i) == bin(i - 1)) then
         prior(i) = growth(i - 1)
         growth(i) = growth(i)*growth(i - 1)
      end if
   end if
end do
do i = 1, n
   pnl(i, :) = pnl(i, :)*prior(i)
end do
call resample_sum(dates, pnl, trim(freq), od, out, min_count=1)
pnl = out
allocate (wsum(size(labels), size(weights, 2)), cnt(size(labels), size(weights, 2)))
wsum = 0.0_dp
cnt = 0
do i = 1, n
   where (.not. is_nan(weights(i, :)))
      wsum(bin(i), :) = wsum(bin(i), :) + weights(i, :)
      cnt(bin(i), :) = cnt(bin(i), :) + 1
   end where
end do
where (cnt > 0)
   wsum = wsum/real(max(cnt, 1), dp)
elsewhere
   wsum = nan()
end where
weights = wsum
dates = od
end subroutine prd_get_brinson_inputs

subroutine prd_compute_brinson_attribution(strategy, benchmark, partition, group_names, res, &
   dates, freq, is_exclude_interaction_term, is_linked, is_net, start_date, end_date)
! MultiPortfolioData.compute_brinson_attribution: on the NAV dates shared by both portfolios
! within the period, the native Brinson inputs (prd_get_brinson_inputs, freq=None) of the return
! dates after the baseline, passed to qis_brinson.compute_brinson_attribution_table with the
! partition groups (linked by default; is_exclude_interaction_term default .true. folds
! interaction into selection; is_net default .false.). With freq the four effect series are
! bin-summed (min_count=1) on display dates. res%totals(g + 1, 7 | 8): rows group_names then
! the total ('Total Sum'), columns prd_brinson_totals_columns; res%active_total(t, 2 | 3),
! res%allocation / selection / interaction(t, g + 1) with the total last; dates(t)
type(portfolio_data_t), intent(in) :: strategy, benchmark
real(dp), intent(in) :: partition(:, :)
character(len=*), intent(in) :: group_names(:)
type(brinson_t), intent(out) :: res
integer, allocatable, intent(out) :: dates(:)
character(len=*), intent(in), optional :: freq
logical, intent(in), optional :: is_exclude_interaction_term, is_linked, is_net
integer, intent(in), optional :: start_date, end_date
type(portfolio_data_t) :: pair(2)
integer, allocatable :: sd(:), bd(:), od(:)
real(dp), allocatable :: sp(:, :), sw(:, :), bp(:, :), bw(:, :), out(:, :)
character(len=group_len), allocatable :: labels(:), order(:)
integer :: baseline, last, g
logical, allocatable :: keep(:)
call check_partition(strategy, partition, group_names)
call check_partition(benchmark, partition, group_names)
pair(1) = strategy
pair(2) = benchmark
call shared_window(pair, baseline, last, start_date, end_date)
call prd_get_brinson_inputs(strategy, sd, sp, sw, is_net=is_net)
keep = sd > baseline .and. sd <= last
sd = pack(sd, keep); sp = sp(pack([(g, g=1, size(keep))], keep), :)
sw = sw(pack([(g, g=1, size(keep))], keep), :)
call prd_get_brinson_inputs(benchmark, bd, bp, bw, is_net=is_net)
keep = bd > baseline .and. bd <= last
bd = pack(bd, keep); bp = bp(pack([(g, g=1, size(keep))], keep), :)
bw = bw(pack([(g, g=1, size(keep))], keep), :)
if (size(sd) /= size(bd)) call qis_error('Brinson inputs require identical, ordered, unique return dates')
if (any(sd /= bd)) call qis_error('Brinson inputs require identical, ordered, unique return dates')
if (is_categorical(partition)) then
   call partition_labels(partition, group_names, labels)
   allocate (order(size(group_names)))
   do g = 1, size(group_names)
      order(g) = group_names(g)
   end do
   res = compute_brinson_attribution_table(bp, sp, sw, bw, group_data=labels, group_order=order, &
      is_exclude_interaction_term=is_exclude_interaction_term, is_linked=is_linked)
else
   res = compute_brinson_attribution_table(bp, sp, sw, bw, &
      is_exclude_interaction_term=is_exclude_interaction_term, is_linked=is_linked, &
      lookthrough_matrix=partition, lookthrough_groups=group_names)
end if
dates = sd
if (.not. present(freq)) return
if (len_trim(freq) == 0) return
call resample_sum(sd, res%active_total, trim(freq), od, out, min_count=1)
res%active_total = out
call resample_sum(sd, res%allocation, trim(freq), od, out, min_count=1)
res%allocation = out
call resample_sum(sd, res%selection, trim(freq), od, out, min_count=1)
res%selection = out
call resample_sum(sd, res%interaction, trim(freq), od, out, min_count=1)
res%interaction = out
dates = od
end subroutine prd_compute_brinson_attribution

subroutine prd_brinson_totals_columns(strategy_name, benchmark_name, columns, is_linked, &
   is_exclude_interaction_term)
! the column headers of the Brinson totals table (compute_brinson_attribution_table, as
! plot_brinson_totals_table prints them; the line break is new_line('a')): strategy / benchmark
! 'Weight Ave', 'Return Total' (linked, default) or 'Return Sum', 'Asset Allocation',
! 'Instrument Selection', ['Interaction',] 'Total Active'. Equal names get ' (Strategy)' /
! ' (Benchmark)' suffixes. The row headers are the group names and 'Total Sum'
character(len=*), intent(in) :: strategy_name, benchmark_name
character(len=prd_name_len), allocatable, intent(out) :: columns(:)
logical, intent(in), optional :: is_linked, is_exclude_interaction_term
character(len=:), allocatable :: s, b, rl
character(len=1) :: nl
logical :: linked, excl
integer :: k
linked = .true.
if (present(is_linked)) linked = is_linked
excl = .true.
if (present(is_exclude_interaction_term)) excl = is_exclude_interaction_term
nl = new_line('a')
s = trim(strategy_name); b = trim(benchmark_name)
if (s == b) then
   s = s//' (Strategy)'
   b = b//' (Benchmark)'
end if
rl = 'Return Sum'
if (linked) rl = 'Return Total'
allocate (columns(merge(7, 8, excl)))
columns(1) = s//nl//'Weight Ave'
columns(2) = b//nl//'Weight Ave'
columns(3) = s//nl//rl
columns(4) = b//nl//rl
columns(5) = 'Asset'//nl//'Allocation'
columns(6) = 'Instrument'//nl//'Selection'
k = 7
if (.not. excl) then
   columns(7) = 'Interaction'
   k = 8
end if
columns(k) = 'Total'//nl//'Active'
end subroutine prd_brinson_totals_columns

end module qis_portfolio_report_data
