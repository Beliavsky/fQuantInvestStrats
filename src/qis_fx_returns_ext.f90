! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates the dated local_ccys option of qis/fx/fx_returns.py (_asset_result with a dated
! currency-spell DataFrame and FxAssetReturnsRequest.currency_changes): each distinct currency
! spell of an asset is computed by the static kernel of qis_fx_returns.compute_fx_returns and,
! under currency_changes='mask_boundary', masked to the intervals that open and close inside
! that spell; the default 'reject' policy refuses an asset whose spells change currency.
!
! The spell table is spell_ccys(t_s, n_assets) on sorted dates spell_dates ('' = missing,
! forward filled as in Python), columns aligned with the request price columns. The request's
! static local_ccys is ignored.
module qis_fx_returns_ext
use qis_kinds, only: dp, nan, is_nan, qis_error
use qis_dates, only: searchsorted_right
use qis_timeseries, only: tseries, ts_new
use qis_returns, only: to_returns
use qis_fx_rates_data, only: ccy_len, fx_rates_data_t, ccy_index, union_dates, reindex_exact, &
   get_period_cash_returns, get_local_to_reference_fx_rate
use qis_fx_returns, only: fx_asset_returns_request_t, fx_returns_data_t, compute_fx_returns, &
   fx_to_index, excess_cash
implicit none
private
public :: CURRENCY_CHANGES_REJECT, CURRENCY_CHANGES_MASK_BOUNDARY, fx_dated_returns_data_t, &
   compute_fx_returns_dated_ccys

! FxAssetReturnsRequest.currency_changes
integer, parameter :: CURRENCY_CHANGES_REJECT = 1, CURRENCY_CHANGES_MASK_BOUNDARY = 2

type :: fx_dated_returns_data_t
   ! FxReturnsData of a dated-spell request: data%local_ccys holds the as-of currency on the
   ! last result date; local_ccys(t, a) is the as-of currency panel on the result grid
   ! (FxReturnsData.local_ccys, '' where the asset has no result row)
   type(fx_returns_data_t) :: data
   character(len=ccy_len), allocatable :: local_ccys(:, :)
end type fx_dated_returns_data_t

type :: asset_column_t
   ! one asset of _asset_result: combined values / hedges on dates, and the as-of currency of
   ! the first spell piece (spell_currencies[0]) on its own dates cdates
   integer, allocatable :: dates(:), cdates(:)
   real(dp), allocatable :: v(:), h(:)
   character(len=ccy_len), allocatable :: ccy(:)
end type asset_column_t

contains

function asof_ccy(dates, ccys, new_dates) result(y)
! dated currency column ffilled, then reindexed with method='ffill' ('' before the first date)
integer, intent(in) :: dates(:), new_dates(:)
character(len=*), intent(in) :: ccys(:)
character(len=ccy_len) :: y(size(new_dates))
character(len=ccy_len) :: filled(size(dates))
integer :: i, k
filled = ffill_ccy(ccys)
do i = 1, size(new_dates)
   k = searchsorted_right(dates, new_dates(i))
   if (k >= 1) then
      y(i) = filled(k)
   else
      y(i) = ''
   end if
end do
end function asof_ccy

function ffill_ccy(ccys) result(y)
character(len=*), intent(in) :: ccys(:)
character(len=ccy_len) :: y(size(ccys))
integer :: i
y = ccys
do i = 2, size(y)
   if (len_trim(y(i)) == 0) y(i) = y(i - 1)
end do
end function ffill_ccy

function compute_fx_returns_dated_ccys(data, request, spell_dates, spell_ccys, currency_changes) &
   result(results)
! compute_fx_returns for an FxAssetReturnsRequest whose local_ccys is a dated currency-spell
! DataFrame: one result per cadence (sorted cadences when asset_frequencies is given). The
! currency must be known at every price date. currency_changes is CURRENCY_CHANGES_REJECT
! (default: more than one currency in an asset's spells is an error) or
! CURRENCY_CHANGES_MASK_BOUNDARY (an interval is kept only when its closing date lies in the
! spell of that currency and no spell change happened since the previous result date; the
! spell pieces are added with min_count=1). zero_return_to_nan, diagnostics and the synthetic
! index apply to the combined result
type(fx_rates_data_t), intent(in) :: data
type(fx_asset_returns_request_t), intent(in) :: request
integer, intent(in) :: spell_dates(:)
character(len=*), intent(in) :: spell_ccys(:, :)
integer, intent(in), optional :: currency_changes
type(fx_dated_returns_data_t), allocatable :: results(:)
character(len=16), allocatable :: keys(:)
character(len=16) :: tmp
integer, allocatable :: members(:)
integer :: policy, nassets, i, j, k
policy = CURRENCY_CHANGES_REJECT
if (present(currency_changes)) policy = currency_changes
if (policy /= CURRENCY_CHANGES_REJECT .and. policy /= CURRENCY_CHANGES_MASK_BOUNDARY) &
   call qis_error('currency_changes must be reject or mask_boundary')
nassets = size(request%prices%x, 2)
if (size(spell_ccys, 2) /= nassets .or. size(spell_ccys, 1) /= size(spell_dates)) &
   call qis_error('local_ccys must cover every asset exactly once')
do i = 2, size(spell_dates)
   if (spell_dates(i) <= spell_dates(i - 1)) &
      call qis_error('dated metadata requires ordered unique nonmissing timestamps')
end do
if (.not. allocated(request%asset_frequencies)) then
   allocate (results(1))
   results(1) = dated_result(data, request, trim(request%frequency), [(j, j=1, nassets)], &
      spell_dates, spell_ccys, policy)
   return
end if
if (size(request%asset_frequencies) /= nassets) &
   call qis_error('frequency must cover every asset exactly once')
allocate (keys(0))
do j = 1, nassets
   if (.not. any(keys == request%asset_frequencies(j))) keys = [character(len=len(keys)) :: keys, request%asset_frequencies(j)]
end do
do i = 2, size(keys)
   tmp = keys(i)
   k = i - 1
   do while (k >= 1)
      if (llt(keys(k), tmp) .or. keys(k) == tmp) exit
      keys(k + 1) = keys(k)
      k = k - 1
   end do
   keys(k + 1) = tmp
end do
allocate (results(size(keys)))
do i = 1, size(keys)
   members = pack([(j, j=1, nassets)], request%asset_frequencies == keys(i))
   results(i) = dated_result(data, request, trim(keys(i)), members, spell_dates, spell_ccys, policy)
end do
end function compute_fx_returns_dated_ccys

function dated_result(data, request, frequency, assets, spell_dates, spell_ccys, policy) result(res)
! _asset_result for one cadence with dated currency spells
type(fx_rates_data_t), intent(in) :: data
type(fx_asset_returns_request_t), intent(in) :: request
character(len=*), intent(in) :: frequency
integer, intent(in) :: assets(:), spell_dates(:)
character(len=*), intent(in) :: spell_ccys(:, :)
integer, intent(in) :: policy
type(fx_dated_returns_data_t) :: res
type(fx_asset_returns_request_t) :: sub
type(fx_returns_data_t), allocatable :: piece(:)
character(len=ccy_len), allocatable :: spells(:), kinds(:), ccy(:), source(:), ids(:)
real(dp), allocatable :: changes(:), count_d(:), v(:), h(:), vsum(:, :), hsum(:, :)
integer, allocatable :: u(:), pdates(:), adates(:)
type(asset_column_t), allocatable :: cols(:)
logical, allocatable :: valid(:)
type(tseries) :: r
real(dp), allocatable :: rc(:)
integer :: a, j, q, i, n, nk, t
allocate (cols(size(assets)))
! currency_source: known at every supplied price date
do a = 1, size(assets)
   source = asof_ccy(spell_dates, spell_ccys(:, assets(a)), request%prices%dates)
   if (any(len_trim(source) == 0)) call qis_error('local_ccys must be known at every supplied price date')
end do
do a = 1, size(assets)
   j = assets(a)
   spells = ffill_ccy(spell_ccys(:, j))
   allocate (kinds(0))
   do i = 1, size(spells)
      if (len_trim(spells(i)) == 0) cycle
      if (ccy_index(kinds, spells(i)) == 0) kinds = [character(len=len(kinds)) :: kinds, spells(i)]
   end do
   nk = size(kinds)
   if (nk > 1 .and. policy == CURRENCY_CHANGES_REJECT) &
      call qis_error('Currency spell changes require currency_changes=mask_boundary')
   ! spells.ne(spells.shift()).astype(int).cumsum(): a missing spell never equals
   allocate (changes(size(spells)))
   do i = 1, size(spells)
      if (i == 1) then
         changes(i) = 1.0_dp
      else if (len_trim(spells(i)) == 0 .or. spells(i) /= spells(i - 1)) then
         changes(i) = changes(i - 1) + 1.0_dp
      else
         changes(i) = changes(i - 1)
      end if
   end do
   do q = 1, nk
      sub = request
      sub%prices = ts_new(request%prices%dates, request%prices%x(:, j:j), request%prices%names(j:j))
      sub%local_ccys = [kinds(q)]
      if (allocated(request%asset_hedge_ratios)) sub%asset_hedge_ratios = request%asset_hedge_ratios(j:j)
      if (allocated(sub%asset_frequencies)) deallocate (sub%asset_frequencies)
      sub%frequency = frequency
      sub%zero_return_to_nan = .false.
      sub%diagnostics = .false.
      sub%has_normalization = .false.
      piece = compute_fx_returns(data, sub)
      pdates = piece(1)%values%dates
      v = piece(1)%values%x(:, 1)
      h = piece(1)%opening_hedge_ratios%x(:, 1)
      ccy = asof_ccy(spell_dates, spell_ccys(:, j), pdates)
      if (nk > 1) then
         ! count = _asof(changes, dates); valid = ccy == local and count == count.shift(1)
         allocate (count_d(size(pdates)), valid(size(pdates)))
         do t = 1, size(pdates)
            i = searchsorted_right(spell_dates, pdates(t))
            if (i >= 1) then
               count_d(t) = changes(i)
            else
               count_d(t) = nan()
            end if
         end do
         do t = 1, size(pdates)
            valid(t) = ccy(t) == kinds(q)
            if (t == 1) then
               valid(t) = .false.
            else if (is_nan(count_d(t)) .or. is_nan(count_d(t - 1))) then
               valid(t) = .false.
            else if (count_d(t) /= count_d(t - 1)) then
               valid(t) = .false.
            end if
         end do
         where (.not. valid)
            v = nan()
            h = nan()
         end where
         deallocate (count_d, valid)
      end if
      where (ccy /= kinds(q)) h = nan()
      if (q == 1) then
         cols(a)%dates = pdates
         cols(a)%v = v
         cols(a)%h = h
         cols(a)%ccy = ccy
         cols(a)%cdates = pdates
      else
         ! concat(..., sort=True).sum(axis=1, min_count=1) of the spell pieces
         adates = union_dates(cols(a)%dates, pdates)
         cols(a)%v = add_min_count1(reindex_exact(cols(a)%dates, cols(a)%v, adates), &
            reindex_exact(pdates, v, adates))
         cols(a)%h = add_min_count1(reindex_exact(cols(a)%dates, cols(a)%h, adates), &
            reindex_exact(pdates, h, adates))
         cols(a)%dates = adates
      end if
   end do
   deallocate (kinds, changes)
end do
! DataFrame(outputs): union of the per-asset result dates
allocate (u(0))
do a = 1, size(assets)
   u = union_dates(u, cols(a)%dates)
end do
n = size(u)
res%data = piece(1)
allocate (vsum(n, size(assets)), hsum(n, size(assets)), res%local_ccys(n, size(assets)))
res%local_ccys = ''
do a = 1, size(assets)
   vsum(:, a) = reindex_exact(cols(a)%dates, cols(a)%v, u)
   hsum(:, a) = reindex_exact(cols(a)%dates, cols(a)%h, u)
   do t = 1, n
      i = findloc(cols(a)%cdates, u(t), dim=1)
      if (i > 0) res%local_ccys(t, a) = cols(a)%ccy(i)
   end do
end do
res%data%frequency = frequency
res%data%values = ts_new(u, vsum, request%prices%names(assets))
res%data%opening_hedge_ratios = ts_new(u, hsum, request%prices%names(assets))
res%data%local_ccys = res%local_ccys(max(n, 1), :)
if (request%zero_return_to_nan) where (res%data%values%x == 0.0_dp) res%data%values%x = nan()
res%data%has_diagnostics = .false.
if (request%diagnostics) then
   ! pd.unique of the currency panel in row-major order, then the reference currency
   allocate (ids(0))
   do t = 1, n
      do a = 1, size(assets)
         if (len_trim(res%local_ccys(t, a)) == 0) cycle
         if (ccy_index(ids, res%local_ccys(t, a)) == 0) ids = [character(len=len(ids)) :: ids, res%local_ccys(t, a)]
      end do
   end do
   if (len_trim(request%reference_ccy) > 0) then
      if (ccy_index(ids, request%reference_ccy) == 0) ids = [character(len=len(ids)) :: ids, request%reference_ccy]
      call check_coverage(data%spot_ccys, ids, 'fx_spots')
   end if
   call check_coverage(data%rate_ccys, ids, 'domestic_rates')
   res%data%has_diagnostics = .true.
   res%data%diag_cash = nan_panel(u, ids)
   do q = 1, size(ids)
      res%data%diag_cash%x(:, q) = excess_cash(data, u, ids(q), request%cash_policy)
   end do
   if (len_trim(request%reference_ccy) > 0) then
      res%data%diag_spot = nan_panel(u, ids)
      res%data%diag_hedge_cost = nan_panel(u, ids)
      rc = get_period_cash_returns(data, u, request%reference_ccy, quote_lag=1)
      do q = 1, size(ids)
         r = ts_new(data%dates, reshape(get_local_to_reference_fx_rate(data, ids(q), &
            request%reference_ccy), [size(data%dates), 1]))
         r = to_returns(r, freq=frequency)
         res%data%diag_spot%x(:, q) = reindex_exact(r%dates, r%x(:, 1), u)
         res%data%diag_hedge_cost%x(:, q) = 1.0_dp - (1.0_dp + rc)/(1.0_dp + &
            get_period_cash_returns(data, u, ids(q), quote_lag=1))
      end do
   end if
end if
res%data%has_normalization = request%has_normalization
res%data%normalization = request%normalization
res%data%has_synthetic_index = .false.
if (request%has_normalization) then
   res%data%synthetic_index = fx_to_index(res%data, request%normalization)
   res%data%has_synthetic_index = .true.
end if
end function dated_result

elemental real(dp) function add_min_count1(x, y) result(s)
! row sum of two columns with min_count=1
real(dp), intent(in) :: x, y
if (is_nan(x) .and. is_nan(y)) then
   s = nan()
else if (is_nan(x)) then
   s = y
else if (is_nan(y)) then
   s = x
else
   s = x + y
end if
end function add_min_count1

subroutine check_coverage(available, ids, panel_name)
! _validate_currency_coverage for one panel
character(len=*), intent(in) :: available(:), ids(:), panel_name
integer :: i
do i = 1, size(ids)
   if (ccy_index(available, ids(i)) == 0) call qis_error('FxRatesData does not cover the requested ' &
      //'currencies: '//panel_name//' lacks '//trim(ids(i)))
end do
end subroutine check_coverage

function nan_panel(dates, names) result(ts)
integer, intent(in) :: dates(:)
character(len=*), intent(in) :: names(:)
type(tseries) :: ts
real(dp) :: x(size(dates), size(names))
x = nan()
ts = ts_new(dates, x, names)
end function nan_panel

end module qis_fx_returns_ext
