! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! C interface of selected qis functions, for the Python package pyqis/qis_fast (ctypes).
!
! Conventions
! - Every procedure is bind(c) under the name qfi_<function>. The exported entry points
!   qf_<function> are the C wrappers of capi/qis_capi_shim.c, which turn a Fortran qis_error into
!   a return code (see qf_last_error) instead of terminating the calling process.
! - Arrays are column-major (numpy order='F'), float64 / int32, with their sizes passed
!   explicitly; dates are int32 days since 1970-01-01.
! - An optional argument is a flag has_<x> (0 = absent) and a value.
! - Strings are c_char arrays with their length.
! - Results whose size is not known in advance (to_returns with a frequency, the rolling
!   covariance) are kept in a module store: qf_result_dims gives their sizes and
!   qf_result_copy copies them out. The store holds one result at a time (not thread safe).
module qis_capi
use, intrinsic :: iso_c_binding, only: c_int, c_double, c_char, c_funptr, c_f_procpointer
use qis_kinds, only: dp, qis_error_hook
use qis_timeseries, only: tseries, ts_new
use qis_returns, only: to_returns
use qis_ewm, only: compute_ewm, compute_ewm_vol, compute_ewm_covar_tensor
use qis_perf_stats, only: perf_params_t, perf_params, perf_table_t, compute_ra_perf_table, &
   N_PERF_STATS
use qis_backtester, only: portfolio_data_t, backtest_model_portfolio
use qis_corr_cov_matrix, only: estimate_rolling_ewma_covar
use qis_bootstrap, only: bootstrap_price_data
implicit none
private

! the result store
integer, allocatable, save :: res_dates(:)
real(dp), allocatable, save :: res_x(:)
integer, save :: res_dims(3) = 0

contains

! ------------------------------------------------------------------ helpers

function f_str(s, n) result(r)
character(kind=c_char), intent(in) :: s(*)
integer(c_int), intent(in) :: n
character(len=:), allocatable :: r
integer :: i
allocate (character(len=n) :: r)
do i = 1, n
   r(i:i) = s(i)
end do
end function f_str

subroutine store(dates, x, dims)
integer, intent(in) :: dates(:), dims(3)
real(dp), intent(in) :: x(:)
res_dates = dates
res_x = x
res_dims = dims
end subroutine store

subroutine qfi_set_error_hook(hook) bind(c, name='qfi_set_error_hook')
! install (or, with a null pointer, remove) the handler qis_error calls instead of stopping
type(c_funptr), value :: hook
call c_f_procpointer(hook, qis_error_hook)
end subroutine qfi_set_error_hook

subroutine qfi_result_dims(dims, ndates) bind(c, name='qfi_result_dims')
integer(c_int), intent(out) :: dims(3), ndates
dims = res_dims
ndates = 0
if (allocated(res_dates)) ndates = size(res_dates)
end subroutine qfi_result_dims

subroutine qfi_result_copy(dates, x) bind(c, name='qfi_result_copy')
! copy the stored result out (dates first, then the values in column-major order)
integer(c_int), intent(out) :: dates(*)
real(c_double), intent(out) :: x(*)
if (allocated(res_dates)) dates(1:size(res_dates)) = res_dates
if (allocated(res_x)) x(1:size(res_x)) = res_x
end subroutine qfi_result_copy

subroutine qfi_n_perf_stats(n) bind(c, name='qfi_n_perf_stats')
integer(c_int), intent(out) :: n
n = N_PERF_STATS
end subroutine qfi_n_perf_stats

! ------------------------------------------------------------------ returns

subroutine qfi_to_returns(nt, n, dates, prices, return_type, ffill_nans, freq, freq_len, &
   include_start_date, include_end_date, drop_first, is_first_zero) bind(c, name='qfi_to_returns')
! qis.to_returns; the result (dates, returns) goes to the store with dims (nt_out, n, 1)
integer(c_int), value :: nt, n, return_type, ffill_nans, freq_len, include_start_date, &
   include_end_date, drop_first, is_first_zero
integer(c_int), intent(in) :: dates(nt)
real(c_double), intent(in) :: prices(nt, n)
character(kind=c_char), intent(in) :: freq(*)
type(tseries) :: r
r = to_returns(ts_new(dates, prices), return_type=int(return_type), freq=f_str(freq, freq_len), &
   include_start_date=include_start_date /= 0, include_end_date=include_end_date /= 0, &
   ffill_nans=ffill_nans /= 0, drop_first=drop_first /= 0, is_first_zero=is_first_zero /= 0)
call store(r%dates, reshape(r%x, [size(r%x)]), [size(r%x, 1), size(r%x, 2), 1])
end subroutine qfi_to_returns

! ------------------------------------------------------------------ EWM

subroutine qfi_compute_ewm(nt, n, data, has_span, span, nlam, lam, ninit, init_value, init_type, &
   is_unit_vol_scaling, nan_backfill, out) bind(c, name='qfi_compute_ewm')
! qis compute_ewm; span (scalar) or lam (size 1 or n) and init_value (size 0, 1 or n)
integer(c_int), value :: nt, n, has_span, nlam, ninit, init_type, is_unit_vol_scaling, nan_backfill
real(c_double), value :: span
real(c_double), intent(in) :: data(nt, n), lam(*), init_value(*)
real(c_double), intent(out) :: out(nt, n)
logical :: uv
uv = is_unit_vol_scaling /= 0
if (has_span /= 0) then
   if (ninit > 0) then
      out = compute_ewm(data, span=span, init_value=init_value(1:ninit), init_type=int(init_type), &
         is_unit_vol_scaling=uv, nan_backfill=int(nan_backfill))
   else
      out = compute_ewm(data, span=span, init_type=int(init_type), is_unit_vol_scaling=uv, &
         nan_backfill=int(nan_backfill))
   end if
else if (nlam == 1) then
   if (ninit > 0) then
      out = compute_ewm(data, ewm_lambda=lam(1), init_value=init_value(1:ninit), &
         init_type=int(init_type), is_unit_vol_scaling=uv, nan_backfill=int(nan_backfill))
   else
      out = compute_ewm(data, ewm_lambda=lam(1), init_type=int(init_type), is_unit_vol_scaling=uv, &
         nan_backfill=int(nan_backfill))
   end if
else
   if (ninit > 0) then
      out = compute_ewm(data, ewm_lambdas=lam(1:nlam), init_value=init_value(1:ninit), &
         init_type=int(init_type), is_unit_vol_scaling=uv, nan_backfill=int(nan_backfill))
   else
      out = compute_ewm(data, ewm_lambdas=lam(1:nlam), init_type=int(init_type), &
         is_unit_vol_scaling=uv, nan_backfill=int(nan_backfill))
   end if
end if
end subroutine qfi_compute_ewm

subroutine qfi_compute_ewm_vol(nt, n, data, nlam, lam, mean_adj_type, init_type, ninit, init_value, &
   apply_sqrt, annualize, has_af, af, has_floor, floor_q, floor_period, has_warmup, warmup, &
   nan_backfill, ndates, dates, out) bind(c, name='qfi_compute_ewm_vol')
! qis compute_ewm_vol; lam (size 1 or n) is the decay (spans are converted in Python); dates
! (ndates = nt, or 0) give the annualisation factor when annualize and no af is given
integer(c_int), value :: nt, n, nlam, mean_adj_type, init_type, ninit, apply_sqrt, annualize, &
   has_af, has_floor, floor_period, has_warmup, warmup, nan_backfill, ndates
real(c_double), value :: af, floor_q
real(c_double), intent(in) :: data(nt, n), lam(*), init_value(*)
integer(c_int), intent(in) :: dates(*)
real(c_double), intent(out) :: out(nt, n)
real(dp), allocatable :: iv(:), afp, flp
integer, allocatable :: dts(:), wpp
! an unallocated allocatable actual argument is an absent optional argument
if (ninit > 0) iv = init_value(1:ninit)
if (ndates > 0) dts = dates(1:ndates)
if (has_af /= 0) afp = af
if (has_floor /= 0) flp = floor_q
if (has_warmup /= 0) wpp = warmup
out = compute_ewm_vol(data, ewm_lambdas=lam(1:nlam), mean_adj_type=int(mean_adj_type), &
   init_type=int(init_type), init_value=iv, apply_sqrt=apply_sqrt /= 0, annualize=annualize /= 0, &
   annualization_factor=afp, vol_floor_quantile=flp, vol_floor_quantile_roll_period=int(floor_period), &
   warmup_period=wpp, nan_backfill=int(nan_backfill), dates=dts)
end subroutine qfi_compute_ewm_vol

subroutine qfi_compute_ewm_covar_tensor(nt, n, a, has_span, span, lam, has_covar0, covar0, is_corr, &
   nan_backfill, out) bind(c, name='qfi_compute_ewm_covar_tensor')
! qis compute_ewm_covar_tensor: out(t, n, n)
integer(c_int), value :: nt, n, has_span, has_covar0, is_corr, nan_backfill
real(c_double), value :: span, lam
real(c_double), intent(in) :: a(nt, n), covar0(n, n)
real(c_double), intent(out) :: out(nt, n, n)
if (has_span /= 0) then
   if (has_covar0 /= 0) then
      out = compute_ewm_covar_tensor(a, span=span, covar0=covar0, is_corr=is_corr /= 0, &
         nan_backfill=int(nan_backfill))
   else
      out = compute_ewm_covar_tensor(a, span=span, is_corr=is_corr /= 0, nan_backfill=int(nan_backfill))
   end if
else
   if (has_covar0 /= 0) then
      out = compute_ewm_covar_tensor(a, ewm_lambda=lam, covar0=covar0, is_corr=is_corr /= 0, &
         nan_backfill=int(nan_backfill))
   else
      out = compute_ewm_covar_tensor(a, ewm_lambda=lam, is_corr=is_corr /= 0, &
         nan_backfill=int(nan_backfill))
   end if
end if
end subroutine qfi_compute_ewm_covar_tensor

! ------------------------------------------------------------------ performance table

subroutine qfi_compute_ra_perf_table(nt, n, dates, prices, use_default, freq, freq_vol, &
   freq_skewness, freq_drawdown, freq_reg, freq_excess_return, flen, return_type, nrates, &
   rate_dates, rates, values, start_date, end_date) bind(c, name='qfi_compute_ra_perf_table')
! qis compute_ra_perf_table. use_default /= 0: no PerfParams (the frequency is inferred);
! otherwise the six frequencies (each padded to flen characters) and return_type of a
! PerfParams, with rates_data as (rate_dates, rates) when nrates > 0.
! values(n, N_PERF_STATS) in the order of perf_stat_names; start / end dates per asset
integer(c_int), value :: nt, n, use_default, flen, return_type, nrates
integer(c_int), intent(in) :: dates(nt), rate_dates(*)
real(c_double), intent(in) :: prices(nt, n), rates(*)
character(kind=c_char), intent(in) :: freq(*), freq_vol(*), freq_skewness(*), freq_drawdown(*), &
   freq_reg(*), freq_excess_return(*)
real(c_double), intent(out) :: values(n, N_PERF_STATS)
integer(c_int), intent(out) :: start_date(n), end_date(n)
type(perf_params_t) :: p
type(perf_table_t) :: t
if (use_default /= 0) then
   t = compute_ra_perf_table(ts_new(dates, prices))
else
   ! the fields of an already initialised PerfParams, set directly (perf_params() would
   ! re-apply the freq overrides of __post_init__)
   p%freq = trim(f_str(freq, flen))
   p%freq_vol = trim(f_str(freq_vol, flen))
   p%freq_skewness = trim(f_str(freq_skewness, flen))
   p%freq_drawdown = trim(f_str(freq_drawdown, flen))
   p%freq_reg = trim(f_str(freq_reg, flen))
   p%freq_excess_return = trim(f_str(freq_excess_return, flen))
   p%return_type = return_type
   if (nrates > 0) then
      p%has_rates = .true.
      p%rate_dates = rate_dates(1:nrates)
      p%rates = rates(1:nrates)
   end if
   t = compute_ra_perf_table(ts_new(dates, prices), p)
end if
values = t%values
start_date = t%start_date
end_date = t%end_date
end subroutine qfi_compute_ra_perf_table

! ------------------------------------------------------------------ backtester

subroutine qfi_backtest_model_portfolio(nt, n, dates, prices, weights, freq, freq_len, initial_nav, &
   has_fee, management_fee, cost_kind, costs, has_ctl, constant_trade_level, &
   is_rebalanced_at_first_date, nav, units, eff_weights, realized_costs, instrument_pnl, &
   is_rebalancing) bind(c, name='qfi_backtest_model_portfolio')
! qis backtest_model_portfolio with a fixed weight vector (NaN = no position).
! cost_kind: 0 none, 1 scalar costs(1), 2 per-asset costs(1:n)
integer(c_int), value :: nt, n, freq_len, has_fee, cost_kind, has_ctl, is_rebalanced_at_first_date
integer(c_int), intent(in) :: dates(nt)
real(c_double), value :: initial_nav, management_fee, constant_trade_level
real(c_double), intent(in) :: prices(nt, n), weights(n), costs(*)
character(kind=c_char), intent(in) :: freq(*)
real(c_double), intent(out) :: nav(nt), units(nt, n), eff_weights(nt, n), realized_costs(nt, n), &
   instrument_pnl(nt, n)
integer(c_int), intent(out) :: is_rebalancing(nt)
type(portfolio_data_t) :: pd
real(dp), allocatable :: fee, ctl, cost1, costv(:)
if (has_fee /= 0) fee = management_fee
if (has_ctl /= 0) ctl = constant_trade_level
if (cost_kind == 1) cost1 = costs(1)
if (cost_kind == 2) costv = costs(1:n)
pd = backtest_model_portfolio(dates, prices, weights, rebalancing_freq=f_str(freq, freq_len), &
   initial_nav=initial_nav, management_fee=fee, rebalancing_costs=cost1, &
   rebalancing_costs_by_asset=costv, constant_trade_level=ctl, &
   is_rebalanced_at_first_date=is_rebalanced_at_first_date /= 0)
nav = pd%nav
units = pd%units
eff_weights = pd%weights
realized_costs = pd%realized_costs
instrument_pnl = pd%instrument_pnl
is_rebalancing = merge(1, 0, pd%is_rebalancing)
end subroutine qfi_backtest_model_portfolio

! ------------------------------------------------------------------ rolling covariance

subroutine qfi_estimate_rolling_ewma_covar(nt, n, dates, prices, returns_freq, rfreq_len, &
   rebalancing_freq, bfreq_len, span, is_apply_vol_normalised_returns, demean, apply_an_factor, &
   has_warmup, warmup_period, has_start, start_date, has_end, end_date) &
   bind(c, name='qfi_estimate_rolling_ewma_covar')
! qis estimate_rolling_ewma_covar; the result (covar dates, covars as (n, n, nk)) goes to the store
integer(c_int), value :: nt, n, rfreq_len, bfreq_len, is_apply_vol_normalised_returns, demean, &
   apply_an_factor, has_warmup, warmup_period, has_start, start_date, has_end, end_date
real(c_double), value :: span
integer(c_int), intent(in) :: dates(nt)
real(c_double), intent(in) :: prices(nt, n)
character(kind=c_char), intent(in) :: returns_freq(*), rebalancing_freq(*)
integer, allocatable :: cdates(:), wp, sd, ed
real(dp), allocatable :: covars(:, :, :)
if (has_warmup /= 0) wp = warmup_period
if (has_start /= 0) sd = start_date
if (has_end /= 0) ed = end_date
call estimate_rolling_ewma_covar(ts_new(dates, prices), cdates, covars, &
   returns_freq=f_str(returns_freq, rfreq_len), rebalancing_freq=f_str(rebalancing_freq, bfreq_len), &
   span=span, is_apply_vol_normalised_returns=is_apply_vol_normalised_returns /= 0, &
   demean=demean /= 0, apply_an_factor=apply_an_factor /= 0, warmup_period=wp, start_date=sd, &
   end_date=ed)
! stored as (n, n, nk), so that each date's matrix is one contiguous block for Python; written
! straight into the store (no intermediate copies of the result)
block
   integer :: k, i, j, nk, m, pos
   nk = size(covars, 1)
   m = size(covars, 2)
   res_dates = cdates
   if (allocated(res_x)) deallocate (res_x)
   allocate (res_x(m*m*nk))
   pos = 0
   do k = 1, nk
      do j = 1, m
         do i = 1, m
            pos = pos + 1
            res_x(pos) = covars(k, i, j)
         end do
      end do
   end do
   res_dims = [m, m, nk]
end block
end subroutine qfi_estimate_rolling_ewma_covar

! ------------------------------------------------------------------ bootstrap

subroutine qfi_bootstrap_price_data(nt, n, prices, il, ns, indices, is_log_returns, init_to_end, out) &
   bind(c, name='qfi_bootstrap_price_data')
! qis bootstrap_price_data with supplied bootstrapped_indices (1-based, il x ns): out(il, n, ns)
integer(c_int), value :: nt, n, il, ns, is_log_returns, init_to_end
real(c_double), intent(in) :: prices(nt, n)
integer(c_int), intent(in) :: indices(il, ns)
real(c_double), intent(out) :: out(il, n, ns)
out = bootstrap_price_data(prices, bootstrapped_indices=indices, is_log_returns=is_log_returns /= 0, &
   init_to_end=init_to_end /= 0)
end subroutine qfi_bootstrap_price_data

end module qis_capi
