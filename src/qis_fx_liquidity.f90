! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/portfolio/fx_liquidity.py (FxLiquidityResult, compute_fx_liquidity): cash and
! eligible collateral at FX payment cutoffs in each (currency, agreement) bucket, alongside a
! marked FX account from qis_fx_accounting.
!
! Timestamps are integer(int64) nanoseconds since 1970-01-01 (pandas Timestamp.value); a
! ledger date d (serial day) closes at d * NS_PER_DAY + NS_PER_DAY - 1. NaT is NAT_NS.
! Flow kinds are integer codes equal to their column in the reconciliation table.
module qis_fx_liquidity
use, intrinsic :: iso_fortran_env, only: int64
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
use qis_fx_rates_data, only: ccy_len, ccy_index
use qis_fx_accounting, only: fx_account_data_t, id_len
implicit none
private
public :: NS_PER_DAY, NAT_NS, agr_len, LIQ_CASH_INTEREST, LIQ_LOCAL_SETTLEMENT, &
   LIQ_EQUITY_TRADES, KIND_CASH_FLOW, KIND_FUNDING, KIND_INITIAL_MARGIN, &
   KIND_COLLATERALISED_VM, KIND_RECEIVED_VM, KIND_SETTLED_VM, LIQ_GROSS_SETTLEMENT, &
   LIQ_VM_OFFSET, LIQ_DEFERRED_CHANGE, LIQ_ELIGIBLE_CAPACITY, LIQ_PENDING_LEDGER_CASH, &
   LIQ_SEGREGATED_RECEIPTS, LIQ_PLEDGED_CREDIT, LIQ_RESTRICTED_CASH, LIQ_UNUSED_CREDIT, &
   LIQ_NET_SETTLEMENT, LIQ_CASH_MARGIN_TRANSFER, LIQ_CLOSING_FREE_CASH, &
   LIQ_OPENING_FREE_CASH, LIQ_OUTSTANDING_SETTLED_VM, LIQ_SHORTFALL, LIQ_LEDGER_FORWARD_MARK, &
   LIQ_NCOLS, liquidity_columns, fx_liquidity_flows_t, fx_collateral_t, fx_liquidity_result_t, &
   compute_fx_liquidity, close_ns, day_ns

integer(int64), parameter :: NS_PER_DAY = 86400000000000_int64
integer(int64), parameter :: NAT_NS = -huge(1_int64)
integer, parameter :: agr_len = 32

! reconciliation columns; the first twelve are also the record kinds
integer, parameter :: LIQ_CASH_INTEREST = 1, LIQ_LOCAL_SETTLEMENT = 2, LIQ_EQUITY_TRADES = 3, &
   KIND_CASH_FLOW = 4, KIND_FUNDING = 5, KIND_INITIAL_MARGIN = 6, KIND_COLLATERALISED_VM = 7, &
   KIND_RECEIVED_VM = 8, KIND_SETTLED_VM = 9, LIQ_GROSS_SETTLEMENT = 10, LIQ_VM_OFFSET = 11, &
   LIQ_DEFERRED_CHANGE = 12, LIQ_ELIGIBLE_CAPACITY = 13, LIQ_PENDING_LEDGER_CASH = 14, &
   LIQ_SEGREGATED_RECEIPTS = 15, LIQ_PLEDGED_CREDIT = 16, LIQ_RESTRICTED_CASH = 17, &
   LIQ_UNUSED_CREDIT = 18, LIQ_NET_SETTLEMENT = 19, LIQ_CASH_MARGIN_TRANSFER = 20, &
   LIQ_CLOSING_FREE_CASH = 21, LIQ_OPENING_FREE_CASH = 22, LIQ_OUTSTANDING_SETTLED_VM = 23, &
   LIQ_SHORTFALL = 24, LIQ_LEDGER_FORWARD_MARK = 25, LIQ_NCOLS = 25
character(len=24), parameter :: liquidity_columns(LIQ_NCOLS) = [character(len=24) :: &
   'cash_interest', 'local_settlement', 'equity_trades', 'cash_flow', 'funding', &
   'initial_margin', 'collateralised_vm', 'received_vm', 'settled_vm', 'gross_settlement', &
   'vm_offset', 'deferred_change', 'eligible_capacity', 'pending_ledger_cash', &
   'segregated_receipts', 'pledged_credit', 'restricted_cash', 'unused_credit', &
   'net_settlement', 'cash_margin_transfer', 'closing_free_cash', 'opening_free_cash', &
   'outstanding_settled_vm', 'shortfall', 'ledger_forward_mark']

type :: fx_liquidity_flows_t
   ! flows DataFrame: (at, currency, agreement, kind, amount, contract_id)
   integer(int64), allocatable :: at(:)
   character(len=ccy_len), allocatable :: currency(:)
   character(len=agr_len), allocatable :: agreement(:)
   integer, allocatable :: kind(:)                      ! KIND_* codes
   real(dp), allocatable :: amount(:)
   character(len=id_len), allocatable :: contract_id(:) ! blank = None (settled_vm only)
end type fx_liquidity_flows_t

type :: fx_collateral_t
   ! collateral DataFrame: (at, currency, agreement, value, haircut, eligible)
   integer(int64), allocatable :: at(:)
   character(len=ccy_len), allocatable :: currency(:)
   character(len=agr_len), allocatable :: agreement(:)
   real(dp), allocatable :: value(:), haircut(:)
   logical, allocatable :: eligible(:)
end type fx_collateral_t

type :: fx_liquidity_result_t
   ! FxLiquidityResult
   ! reconciliation: rows (at, currency, agreement), time-major, columns liquidity_columns
   integer(int64), allocatable :: at(:)
   character(len=ccy_len), allocatable :: currency(:)
   character(len=agr_len), allocatable :: agreement(:)
   real(dp), allocatable :: reconciliation(:, :)
   ! summary per (currency, agreement): minimum_free_cash, peak_shortfall, binding_cutoff
   character(len=ccy_len), allocatable :: summary_currency(:)
   character(len=agr_len), allocatable :: summary_agreement(:)
   real(dp), allocatable :: summary(:, :)
   integer(int64), allocatable :: summary_binding_cutoff(:)
   ! currency_summary per payment currency (sorted)
   character(len=ccy_len), allocatable :: currency_summary_currency(:)
   real(dp), allocatable :: currency_summary(:, :)
   integer(int64), allocatable :: currency_summary_binding_cutoff(:)
   ! valuation: cash, forward_value, nav of the supplied account
   integer, allocatable :: valuation_dates(:)
   real(dp), allocatable :: valuation(:, :)
end type fx_liquidity_result_t

type :: record_t
   integer(int64) :: at
   character(len=ccy_len) :: currency
   character(len=agr_len) :: agreement
   integer :: kind
   real(dp) :: amount
end type record_t

contains

elemental integer(int64) function close_ns(date)
! _close: end of the ledger valuation day
integer, intent(in) :: date
close_ns = int(date, int64)*NS_PER_DAY + NS_PER_DAY - 1_int64
end function close_ns

elemental integer function day_ns(stamp)
! Timestamp.normalize() as a serial day
integer(int64), intent(in) :: stamp
day_ns = int(floor(real(stamp, dp)/real(NS_PER_DAY, dp)))
if (int(day_ns, int64)*NS_PER_DAY > stamp) day_ns = day_ns - 1
if (int(day_ns + 1, int64)*NS_PER_DAY <= stamp) day_ns = day_ns + 1
end function day_ns

subroutine push(recs, n, at, currency, agreement, kind, amount)
type(record_t), allocatable, intent(inout) :: recs(:)
integer, intent(inout) :: n
integer(int64), intent(in) :: at
character(len=*), intent(in) :: currency, agreement
integer, intent(in) :: kind
real(dp), intent(in) :: amount
type(record_t), allocatable :: tmp(:)
if (.not. allocated(recs)) allocate (recs(16))
if (n == size(recs)) then
   allocate (tmp(2*n))
   tmp(1:n) = recs(1:n)
   call move_alloc(tmp, recs)
end if
n = n + 1
recs(n)%at = at
recs(n)%currency = currency
recs(n)%agreement = agreement
recs(n)%kind = kind
recs(n)%amount = amount
end subroutine push

subroutine add_bucket(bc, ba, nb, c, a)
character(len=ccy_len), intent(inout) :: bc(:)
character(len=agr_len), intent(inout) :: ba(:)
integer, intent(inout) :: nb
character(len=*), intent(in) :: c, a
integer :: i
do i = 1, nb
   if (bc(i) == c .and. ba(i) == a) return
end do
nb = nb + 1
bc(nb) = c
ba(nb) = a
end subroutine add_bucket

integer function find_bucket(bc, ba, nb, c, a) result(k)
character(len=ccy_len), intent(in) :: bc(:)
character(len=agr_len), intent(in) :: ba(:)
integer, intent(in) :: nb
character(len=*), intent(in) :: c, a
integer :: i
k = 0
do i = 1, nb
   if (bc(i) == c .and. ba(i) == a) then
      k = i
      return
   end if
end do
end function find_bucket

function sort_unique_ns(x) result(u)
integer(int64), intent(in) :: x(:)
integer(int64), allocatable :: u(:)
integer(int64), allocatable :: y(:)
integer(int64) :: t
integer :: i, j, n
y = x
do i = 2, size(y)
   t = y(i)
   j = i - 1
   do while (j >= 1)
      if (y(j) <= t) exit
      y(j + 1) = y(j)
      j = j - 1
   end do
   y(j + 1) = t
end do
allocate (u(size(y)))
n = 0
do i = 1, size(y)
   if (n > 0) then
      if (u(n) == y(i)) cycle
   end if
   n = n + 1
   u(n) = y(i)
end do
u = u(1:n)
end function sort_unique_ns

function compute_fx_liquidity(account, flows, collateral, opening_currency, opening_agreement, &
   opening_amount, ledger_agreement, terms_ids, terms_agreement, terms_settlement_at, &
   ledger_flow_dates, ledger_flow_times, payment_cutoffs) result(res)
! compute_fx_liquidity: reconcile FX margin and payment needs in each ring-fenced currency and
! agreement. Optional inputs:
!   flows, collateral: operational events and noncash collateral inventories
!   opening_currency / opening_agreement / opening_amount: opening_cash keyed by bucket
!   ledger_agreement: default pool (default 'Treasury')
!   terms_ids / terms_agreement / terms_settlement_at: contract_terms (settlement_at NAT_NS =
!      end-of-day settlement)
!   ledger_flow_dates, ledger_flow_times(:, 3): timestamp overrides of cash_interest,
!      local_settlement and equity_trades (NAT_NS = none)
!   payment_cutoffs: extra reporting timestamps
type(fx_account_data_t), intent(in) :: account
type(fx_liquidity_flows_t), intent(in), optional :: flows
type(fx_collateral_t), intent(in), optional :: collateral
character(len=*), intent(in), optional :: opening_currency(:), opening_agreement(:)
real(dp), intent(in), optional :: opening_amount(:)
character(len=*), intent(in), optional :: ledger_agreement
character(len=*), intent(in), optional :: terms_ids(:), terms_agreement(:)
integer(int64), intent(in), optional :: terms_settlement_at(:)
integer, intent(in), optional :: ledger_flow_dates(:)
integer(int64), intent(in), optional :: ledger_flow_times(:, :)
integer(int64), intent(in), optional :: payment_cutoffs(:)
type(fx_liquidity_result_t) :: res
character(len=ccy_len) :: reference
character(len=agr_len) :: treasury
real(dp) :: capital, ref_sum, amount, vm_sum, mn
integer, allocatable :: dates(:)
integer(int64), allocatable :: closes(:), times(:), settle_at(:), cutoffs(:), cap_at(:)
character(len=ccy_len), allocatable :: bal_c(:), bc(:), cur_sorted(:)
character(len=agr_len), allocatable :: bal_a(:), ba(:), agr(:)
real(dp), allocatable :: bal_v(:), capacity(:), tab(:, :), cap(:, :), opening(:), extra(:), &
   cash_ref(:), byc(:, :, :)
type(record_t), allocatable :: recs(:)
integer :: nrec, nb, nt, ne, nexec, i, j, k, it, ib, kc, row, nev, nct, ic
character(len=ccy_len) :: tmpc
integer(int64) :: stamp, first_ns, last_ns
real(dp) :: posted, prev_restricted, cum(4), cash_cum, extra_cum, tol
logical :: found

reference = account%spec%reference_ccy
capital = account%spec%initial_capital
treasury = 'Treasury'
if (present(ledger_agreement)) treasury = ledger_agreement
if (len_trim(treasury) == 0) call qis_error('Currencies and agreements must be nonempty strings')
dates = account%dates
closes = close_ns(dates)
first_ns = int(dates(1), int64)*NS_PER_DAY
last_ns = closes(size(closes))
res%valuation_dates = dates
allocate (res%valuation(size(dates), 3))
res%valuation(:, 1) = account%accounts%x(:, 1)
res%valuation(:, 2) = account%accounts%x(:, 4)
res%valuation(:, 3) = account%accounts%x(:, 5)

! _opening_balances
if (present(opening_amount)) then
   if (.not. (present(opening_currency) .and. present(opening_agreement))) &
      call qis_error('Opening cash needs distinct (currency, agreement) keys')
   bal_c = opening_currency
   bal_a = opening_agreement
   bal_v = opening_amount
   do i = 1, size(bal_v)
      if (len_trim(bal_c(i)) == 0 .or. len_trim(bal_a(i)) == 0) &
         call qis_error('Currencies and agreements must be nonempty strings')
      do j = 1, i - 1
         if (bal_c(j) == bal_c(i) .and. bal_a(j) == bal_a(i)) &
            call qis_error('Opening cash needs distinct (currency, agreement) keys')
      end do
   end do
else
   bal_c = [reference]
   bal_a = [treasury]
   bal_v = [capital]
end if
ref_sum = 0.0_dp
do i = 1, size(bal_v)
   if (bal_c(i) == reference) ref_sum = ref_sum + bal_v(i)
end do
if (any(.not. is_finite(bal_v)) .or. abs(ref_sum - capital) > 1.0e-9_dp + 1.0e-12_dp*abs(capital)) &
   call qis_error('Reference opening cash must reconcile to the ledger initial capital')

! operational events
nrec = 0
allocate (recs(16))
nev = 0
if (present(flows)) then
   nev = size(flows%at)
   do i = 1, nev
      if (flows%at(i) == NAT_NS) call qis_error('Cutoffs must be valid timezone-naive timestamps on a common clock')
      if (flows%at(i) < first_ns .or. flows%at(i) > last_ns) &
         call qis_error('Operational events must lie within the ledger valuation span')
      if (len_trim(flows%currency(i)) == 0 .or. len_trim(flows%agreement(i)) == 0) &
         call qis_error('Currencies and agreements must be nonempty strings')
      if (flows%kind(i) < KIND_CASH_FLOW .or. flows%kind(i) > KIND_SETTLED_VM) &
         call qis_error('Unknown liquidity flow kind')
      if (.not. is_finite(flows%amount(i))) call qis_error('Flow amounts must be finite')
      if ((flows%kind(i) == KIND_SETTLED_VM) .neqv. (len_trim(flows%contract_id(i)) > 0)) &
         call qis_error('Only settled_vm requires a contract_id')
      call push(recs, nrec, flows%at(i), flows%currency(i), flows%agreement(i), flows%kind(i), &
         flows%amount(i))
   end do
end if

! collateral inventory
ne = 0
if (present(collateral)) then
   ne = size(collateral%at)
   allocate (capacity(ne))
   do i = 1, ne
      if (collateral%at(i) < first_ns .or. collateral%at(i) > last_ns) &
         call qis_error('Operational events must lie within the ledger valuation span')
      if (len_trim(collateral%currency(i)) == 0 .or. len_trim(collateral%agreement(i)) == 0) &
         call qis_error('Currencies and agreements must be nonempty strings')
      if (.not. is_finite(collateral%value(i)) .or. .not. is_finite(collateral%haircut(i)) .or. &
         collateral%value(i) < 0.0_dp .or. collateral%haircut(i) < 0.0_dp .or. &
         collateral%haircut(i) > 1.0_dp) call qis_error( &
         'Collateral requires finite nonnegative values, [0, 1] haircuts and booleans')
      if (collateral%eligible(i)) then
         capacity(i) = collateral%value(i)*(1.0_dp - collateral%haircut(i))
      else
         capacity(i) = 0.0_dp
      end if
   end do
end if

! _forward_payments: contract agreements and settlement cutoffs
nexec = size(account%contract_ids)
allocate (agr(nexec), settle_at(nexec))
agr = treasury
settle_at = NAT_NS
if (present(terms_ids)) then
   if (size(terms_ids) /= nexec) &
      call qis_error('Provide agreement terms for each executed contract exactly once')
   do i = 1, nexec
      found = .false.
      do j = 1, size(terms_ids)
         if (trim(terms_ids(j)) == trim(account%contract_ids(i))) then
            if (found) call qis_error('Provide agreement terms for each executed contract exactly once')
            found = .true.
            agr(i) = terms_agreement(j)
            if (present(terms_settlement_at)) settle_at(i) = terms_settlement_at(j)
         end if
      end do
      if (.not. found) call qis_error('Provide agreement terms for each executed contract exactly once')
   end do
end if
do i = 1, nexec
   if (len_trim(agr(i)) == 0) call qis_error('Currencies and agreements must be nonempty strings')
   if (settle_at(i) == NAT_NS) settle_at(i) = close_ns(account%contract_settlement_date(i))
   if (day_ns(settle_at(i)) /= account%contract_settlement_date(i)) &
      call qis_error('Settlement cutoff must be on the ledger settlement date')
end do
do i = 1, nev
   if (flows%kind(i) /= KIND_SETTLED_VM) cycle
   k = 0
   do j = 1, nexec
      if (trim(account%contract_ids(j)) == trim(flows%contract_id(i))) k = j
   end do
   if (k == 0) call qis_error('Settled VM must match a live contract, settlement currency and agreement')
   if (flows%currency(i) /= reference .or. flows%agreement(i) /= agr(k) .or. &
      flows%at(i) < int(account%contract_trade_date(k), int64)*NS_PER_DAY .or. &
      flows%at(i) > settle_at(k)) &
      call qis_error('Settled VM must match a live contract, settlement currency and agreement')
end do
do k = 1, nexec
   if (.not. account%paid(k)) cycle
   vm_sum = 0.0_dp
   do i = 1, nev
      if (flows%kind(i) == KIND_SETTLED_VM .and. &
         trim(flows%contract_id(i)) == trim(account%contract_ids(k))) vm_sum = vm_sum + flows%amount(i)
   end do
   call push(recs, nrec, settle_at(k), reference, agr(k), LIQ_GROSS_SETTLEMENT, account%fixed_payoff(k))
   call push(recs, nrec, settle_at(k), reference, agr(k), LIQ_VM_OFFSET, -vm_sum)
end do

! _ledger_payments
if (present(ledger_flow_dates)) then
   do i = 1, size(ledger_flow_dates)
      if (.not. any(dates == ledger_flow_dates(i))) call qis_error( &
         'Cash timing overrides must use ledger flow labels and valuation dates')
      if (count(ledger_flow_dates == ledger_flow_dates(i)) > 1) call qis_error( &
         'Cash timing overrides must use ledger flow labels and valuation dates')
   end do
end if
do kc = 1, 3
   do i = 1, size(dates)
      amount = account%cash_flows%x(i, kc)
      stamp = closes(i)
      if (present(ledger_flow_dates) .and. present(ledger_flow_times)) then
         do j = 1, size(ledger_flow_dates)
            if (ledger_flow_dates(j) /= dates(i)) cycle
            if (ledger_flow_times(j, kc) /= NAT_NS) then
               stamp = ledger_flow_times(j, kc)
               if (day_ns(stamp) < dates(i)) &
                  call qis_error('Ledger cash cannot be available before its posting date')
            end if
         end do
      end if
      if (amount == 0.0_dp) cycle
      if (day_ns(stamp) > dates(i)) then
         call push(recs, nrec, closes(i), reference, treasury, LIQ_DEFERRED_CHANGE, amount)
         if (stamp <= last_ns) call push(recs, nrec, stamp, reference, treasury, &
            LIQ_DEFERRED_CHANGE, -amount)
      end if
      if (stamp <= last_ns) call push(recs, nrec, stamp, reference, treasury, kc, amount)
   end do
end do

! buckets in order of first appearance
allocate (bc(size(bal_v) + 1 + nexec + nrec + ne), ba(size(bal_v) + 1 + nexec + nrec + ne))
nb = 0
do i = 1, size(bal_v)
   call add_bucket(bc, ba, nb, bal_c(i), bal_a(i))
end do
call add_bucket(bc, ba, nb, reference, treasury)
do i = 1, nexec
   call add_bucket(bc, ba, nb, reference, agr(i))
end do
do i = 1, nrec
   call add_bucket(bc, ba, nb, recs(i)%currency, recs(i)%agreement)
end do
do i = 1, ne
   call add_bucket(bc, ba, nb, collateral%currency(i), collateral%agreement(i))
end do

! reporting times
allocate (cutoffs(0))
if (present(payment_cutoffs)) then
   cutoffs = payment_cutoffs
   if (any(cutoffs == NAT_NS)) call qis_error('Cutoffs must be valid timezone-naive timestamps on a common clock')
   if (any(cutoffs < first_ns .or. cutoffs > last_ns)) &
      call qis_error('Payment cutoffs must lie within the ledger valuation span')
end if
allocate (cap_at(ne))
if (ne > 0) cap_at = collateral%at
times = sort_unique_ns([closes, first_ns, cutoffs, recs(1:nrec)%at, cap_at])
nt = size(times)

! the table, rows time-major over buckets
allocate (tab(nt*nb, LIQ_NCOLS), cap(nt, nb))
tab = 0.0_dp
cap = nan()
do i = 1, nrec
   it = locate(times, recs(i)%at)
   ib = find_bucket(bc, ba, nb, recs(i)%currency, recs(i)%agreement)
   row = (it - 1)*nb + ib
   tab(row, recs(i)%kind) = tab(row, recs(i)%kind) + recs(i)%amount
end do
do i = 1, ne
   it = locate(times, collateral%at(i))
   ib = find_bucket(bc, ba, nb, collateral%currency(i), collateral%agreement(i))
   if (is_nan(cap(it, ib))) then
      cap(it, ib) = capacity(i)
   else
      cap(it, ib) = cap(it, ib) + capacity(i)
   end if
end do
allocate (opening(nb))
do ib = 1, nb
   opening(ib) = 0.0_dp
   do i = 1, size(bal_v)
      if (bal_c(i) == bc(ib) .and. bal_a(i) == ba(ib)) opening(ib) = bal_v(i)
   end do
end do
allocate (extra(nt*nb))
do ib = 1, nb
   cum = 0.0_dp
   prev_restricted = 0.0_dp
   cash_cum = opening(ib)
   extra_cum = 0.0_dp
   amount = 0.0_dp   ! running eligible capacity (ffill, then fill 0)
   mn = 0.0_dp       ! running pending ledger cash
   vm_sum = 0.0_dp   ! running outstanding settled VM
   do it = 1, nt
      row = (it - 1)*nb + ib
      if (.not. is_nan(cap(it, ib))) amount = cap(it, ib)
      tab(row, LIQ_ELIGIBLE_CAPACITY) = amount
      cum(1) = cum(1) + tab(row, KIND_INITIAL_MARGIN)
      cum(2) = cum(2) + tab(row, KIND_COLLATERALISED_VM)
      cum(3) = cum(3) + tab(row, KIND_RECEIVED_VM)
      if (any(cum(1:3) < -1.0e-9_dp)) call qis_error( &
         'Collateral release exceeds the posted or received balance in its bucket')
      mn = mn + tab(row, LIQ_DEFERRED_CHANGE)
      tab(row, LIQ_PENDING_LEDGER_CASH) = mn
      tab(row, LIQ_SEGREGATED_RECEIPTS) = cum(3)
      posted = cum(1) + cum(2)
      tab(row, LIQ_PLEDGED_CREDIT) = min(posted, tab(row, LIQ_ELIGIBLE_CAPACITY))
      tab(row, LIQ_RESTRICTED_CASH) = posted - tab(row, LIQ_PLEDGED_CREDIT)
      tab(row, LIQ_UNUSED_CREDIT) = tab(row, LIQ_ELIGIBLE_CAPACITY) - tab(row, LIQ_PLEDGED_CREDIT)
      tab(row, LIQ_NET_SETTLEMENT) = tab(row, LIQ_GROSS_SETTLEMENT) + tab(row, LIQ_VM_OFFSET)
      tab(row, LIQ_CASH_MARGIN_TRANSFER) = tab(row, LIQ_RESTRICTED_CASH) - prev_restricted
      prev_restricted = tab(row, LIQ_RESTRICTED_CASH)
      tab(row, LIQ_OPENING_FREE_CASH) = cash_cum
      cash_cum = cash_cum + ((((((tab(row, LIQ_CASH_INTEREST) + tab(row, LIQ_LOCAL_SETTLEMENT)) &
         + tab(row, LIQ_EQUITY_TRADES)) + tab(row, KIND_FUNDING)) + tab(row, KIND_CASH_FLOW)) &
         + tab(row, KIND_SETTLED_VM)) + tab(row, LIQ_NET_SETTLEMENT) &
         - tab(row, LIQ_CASH_MARGIN_TRANSFER))
      tab(row, LIQ_CLOSING_FREE_CASH) = cash_cum
      vm_sum = vm_sum + (tab(row, KIND_SETTLED_VM) + tab(row, LIQ_VM_OFFSET))
      tab(row, LIQ_OUTSTANDING_SETTLED_VM) = vm_sum
      tab(row, LIQ_SHORTFALL) = max(-tab(row, LIQ_CLOSING_FREE_CASH), 0.0_dp)
      extra_cum = extra_cum + (tab(row, KIND_CASH_FLOW) + tab(row, KIND_FUNDING))
      extra(row) = extra_cum
   end do
end do
! ledger forward marks at day-end rows of reference buckets
tab(:, LIQ_LEDGER_FORWARD_MARK) = nan()
do ib = 1, nb
   if (bc(ib) /= reference) cycle
   do i = 1, size(dates)
      it = locate(times, closes(i))
      row = (it - 1)*nb + ib
      amount = 0.0_dp
      do k = 1, nexec
         if (agr(k) /= ba(ib)) cycle
         j = ccy_index(account%contract_values%names, account%contract_ids(k))
         amount = amount + account%contract_values%x(i, j)
      end do
      tab(row, LIQ_LEDGER_FORWARD_MARK) = amount
   end do
end do
! recover the ledger cash and reconcile it to the account
allocate (cash_ref(size(dates)))
tol = 1.0e-12_dp*max(1.0_dp, capital)
do i = 1, size(dates)
   it = locate(times, closes(i))
   cash_ref(i) = 0.0_dp
   do ib = 1, nb
      if (bc(ib) /= reference) cycle
      row = (it - 1)*nb + ib
      cash_ref(i) = cash_ref(i) + (tab(row, LIQ_CLOSING_FREE_CASH) + tab(row, LIQ_RESTRICTED_CASH) &
         + tab(row, LIQ_PENDING_LEDGER_CASH) - tab(row, LIQ_OUTSTANDING_SETTLED_VM) - extra(row))
   end do
   if (abs(cash_ref(i) - res%valuation(i, 1)) > tol + 1.0e-12_dp*abs(res%valuation(i, 1))) &
      call qis_error('Reference-currency cash does not reconcile to the supplied ledger')
end do

! outputs
allocate (res%at(nt*nb), res%currency(nt*nb), res%agreement(nt*nb))
do it = 1, nt
   do ib = 1, nb
      row = (it - 1)*nb + ib
      res%at(row) = times(it)
      res%currency(row) = bc(ib)
      res%agreement(row) = ba(ib)
   end do
end do
res%reconciliation = tab
! summary per bucket
allocate (res%summary(nb, 2), res%summary_binding_cutoff(nb))
res%summary_currency = bc(1:nb)
res%summary_agreement = ba(1:nb)
do ib = 1, nb
   call summarize([(tab((it - 1)*nb + ib, LIQ_CLOSING_FREE_CASH), it=1, nt)], &
      [(tab((it - 1)*nb + ib, LIQ_SHORTFALL), it=1, nt)], times, res%summary(ib, 1), &
      res%summary(ib, 2), res%summary_binding_cutoff(ib))
end do
! by currency: groupby (at, currency) sums, currencies sorted
allocate (cur_sorted(0))
do ib = 1, nb
   if (ccy_index(cur_sorted, bc(ib)) == 0) cur_sorted = [character(len=len(cur_sorted)) :: cur_sorted, bc(ib)]
end do
nct = size(cur_sorted)
do i = 2, nct
   tmpc = cur_sorted(i)
   j = i - 1
   do while (j >= 1)
      if (lle(cur_sorted(j), tmpc)) exit
      cur_sorted(j + 1) = cur_sorted(j)
      j = j - 1
   end do
   cur_sorted(j + 1) = tmpc
end do
allocate (byc(nt, nct, 2))
byc = 0.0_dp
do it = 1, nt
   do ib = 1, nb
      row = (it - 1)*nb + ib
      ic = ccy_index(cur_sorted, bc(ib))
      byc(it, ic, 1) = byc(it, ic, 1) + tab(row, LIQ_CLOSING_FREE_CASH)
      byc(it, ic, 2) = byc(it, ic, 2) + tab(row, LIQ_SHORTFALL)
   end do
end do
allocate (res%currency_summary(nct, 2), res%currency_summary_binding_cutoff(nct))
res%currency_summary_currency = cur_sorted
do ic = 1, nct
   call summarize(byc(:, ic, 1), byc(:, ic, 2), times, res%currency_summary(ic, 1), &
      res%currency_summary(ic, 2), res%currency_summary_binding_cutoff(ic))
end do

contains

integer function locate(a, x) result(k)
   integer(int64), intent(in) :: a(:), x
   integer :: lo, hi, mid
   lo = 1; hi = size(a)
   k = 0
   do while (lo <= hi)
      mid = (lo + hi)/2
      if (a(mid) == x) then
         k = mid
         return
      else if (a(mid) < x) then
         lo = mid + 1
      else
         hi = mid - 1
      end if
   end do
   call qis_error('compute_fx_liquidity: timestamp not on the cutoff grid')
end function locate

subroutine summarize(free_cash, shortfall, tms, minimum_free_cash, peak_shortfall, binding)
   ! _summarize: lowest free cash, largest shortfall and its first cutoff when positive
   real(dp), intent(in) :: free_cash(:), shortfall(:)
   integer(int64), intent(in) :: tms(:)
   real(dp), intent(out) :: minimum_free_cash, peak_shortfall
   integer(int64), intent(out) :: binding
   integer :: m, best
   minimum_free_cash = nan()
   peak_shortfall = nan()
   best = 0
   do m = 1, size(free_cash)
      if (.not. is_nan(free_cash(m))) then
         if (is_nan(minimum_free_cash) .or. free_cash(m) < minimum_free_cash) &
            minimum_free_cash = free_cash(m)
      end if
      if (.not. is_nan(shortfall(m))) then
         if (best == 0) then
            best = m
         else if (shortfall(m) > shortfall(best)) then
            best = m
         end if
      end if
   end do
   binding = NAT_NS
   if (best > 0) then
      peak_shortfall = shortfall(best)
      if (peak_shortfall > 0.0_dp) binding = tms(best)
   end if
end subroutine summarize

end function compute_fx_liquidity

end module qis_fx_liquidity
