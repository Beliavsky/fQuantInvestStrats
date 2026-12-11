! Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
! Translates qis/models/bootstrap/bootstrap_numba.py: IID, stationary (Politis-Romano) and
! fixed-block circular bootstraps; index generation is separate from mapping indices to data,
! so one index array can resample several aligned panels jointly (paired resampling).
!
! Conventions of this translation:
! - indices are 1-based row numbers (Python: 0-based); the circular wrap (start + k) mod n
!   becomes mod(start - 1 + k, n) + 1
! - a draw set (numba List of arrays / DataFrame of paths) is a 3-d array
!   out(index_length, n_columns, num_samples); SERIES_TO_DF is the n_columns = 1 case
! - Randomness: numba's Mersenne-Twister stream cannot be reproduced bit for bit, so the
!   generators draw from the seedable generator of qis_stats (rng_seed, rng_uniform, rng_int).
!   Each generator also accepts the raw draws (block starts, block lengths, IID batches) as
!   optional arguments: fed with draws recorded from the Python kernels it returns the Python
!   indices exactly. The tests check that path exactly and the statistical properties (means,
!   block lengths) of the internal draws.
! - the bootstrap_* entry points accept bootstrapped_indices, as in Python, which makes the data
!   mapping fully deterministic and comparable with qis.
module qis_bootstrap
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error, str
use qis_np_ops, only: ffill, nanmean, quantile
use qis_stats, only: rng_seed, rng_uniform, rng_int
use qis_returns, only: to_returns_arr
implicit none
private
public :: BT_IID, BT_STATIONARY, BT_FIXED_BLOCK, BO_SERIES_TO_DF, BO_DF_TO_LIST_ARRAYS, &
   bootstrap_indices_iid, bootstrap_indices_stationary, bootstrap_indices_fixed_block, &
   generate_bootstrapped_indices, get_bootstrap_data_list, get_bootstrap_ar_data_list, &
   get_positive_floor, compute_ar_residuals, bootstrap_data, bootstrap_ar_process, &
   get_price_anchor, bootstrap_price_data, bootstrap_price_fundamental_data, &
   returns_to_nav_np, rng_geometric

! qis BootstrapType
integer, parameter :: BT_IID = 1, BT_STATIONARY = 2, BT_FIXED_BLOCK = 3
! qis BootstrapOutput (kept for reference: both shapes are the 3-d array described above)
integer, parameter :: BO_SERIES_TO_DF = 1, BO_DF_TO_LIST_ARRAYS = 2
! a lagged series whose range is at most this fraction of its largest magnitude is constant
real(dp), parameter :: CONSTANT_RELATIVE_RANGE = 1.0e-12_dp

contains

! ------------------------------------------------------------ random draws

integer function rng_geometric(p) result(k)
! numpy.random.geometric(p): number of trials to the first success, support 1, 2, ...
! (inverse transform on the qis_stats uniform)
real(dp), intent(in) :: p
real(dp) :: u
if (p >= 1.0_dp) then
   k = 1
   return
end if
u = rng_uniform()
k = max(1, ceiling(log(u)/log(1.0_dp - p)))
end function rng_geometric

! ------------------------------------------------------------ indices

function bootstrap_indices_iid(num_data_index, num_samples, index_length, seed, draws) &
   result(bootstrapped_indices)
! bootstrap_indices_iid: each sample is filled by batches of num_data_index uniform draws on
! [1, num_data_index], the last batch truncated. draws (optional, 1-based) supplies the batch
! draws as one flat stream in the Python order; otherwise the qis_stats generator seeded by
! seed is used.
integer, intent(in) :: num_data_index
integer, intent(in), optional :: num_samples, index_length, seed
integer, intent(in), optional :: draws(:)
integer, allocatable :: bootstrapped_indices(:, :)
integer :: ns, il, sd, idx, previous_index, next_index, required_fill, k, pos
integer, allocatable :: ran_indices(:)
ns = 10; il = 1000; sd = 1
if (present(num_samples)) ns = num_samples
if (present(index_length)) il = index_length
if (present(seed)) sd = seed
if (num_data_index < 1) call qis_error('bootstrap_indices_iid: num_data_index must be positive')
if (.not. present(draws)) call rng_seed(sd)
allocate (bootstrapped_indices(il, ns), ran_indices(num_data_index))
pos = 0
do idx = 1, ns
   previous_index = 0
   next_index = 0
   do while (next_index < il)
      do k = 1, num_data_index
         if (present(draws)) then
            pos = pos + 1
            if (pos > size(draws)) call qis_error('bootstrap_indices_iid: draws exhausted')
            ran_indices(k) = draws(pos)
         else
            ran_indices(k) = rng_int(1, num_data_index)
         end if
      end do
      next_index = min(previous_index + num_data_index, il)
      required_fill = next_index - previous_index
      bootstrapped_indices(previous_index + 1:next_index, idx) = ran_indices(1:required_fill)
      previous_index = next_index
   end do
end do
end function bootstrap_indices_iid

function bootstrap_indices_stationary(num_data_index, num_samples, num_bootstrap_index, &
   block_size, min_block_size, seed, start_draws, block_draws) result(bootstrapped_indices)
! bootstrap_indices_stationary (Politis-Romano 1994): blocks start at a uniform observation and
! run for a geometric number of periods with mean block_size (floored at min_block_size),
! wrapping circularly at the end of the sample. start_draws (1-based) and block_draws
! (geometric lengths before the floor) optionally supply the per-block draws as flat streams
! in the Python order; otherwise the qis_stats generator seeded by seed is used.
integer, intent(in) :: num_data_index
integer, intent(in), optional :: num_samples, num_bootstrap_index, block_size, &
   min_block_size, seed
integer, intent(in), optional :: start_draws(:), block_draws(:)
integer, allocatable :: bootstrapped_indices(:, :)
integer :: ns, nb, bs, mbs, sd, idx, next_index, start_index, random_block_size, fill, k, pos
logical :: given
ns = 10; nb = 1000; bs = 30; mbs = 1; sd = 1
if (present(num_samples)) ns = num_samples
if (present(num_bootstrap_index)) nb = num_bootstrap_index
if (present(block_size)) bs = block_size
if (present(min_block_size)) mbs = min_block_size
if (present(seed)) sd = seed
given = present(start_draws) .and. present(block_draws)
if (.not. given) call rng_seed(sd)
allocate (bootstrapped_indices(nb, ns))
pos = 0
do idx = 1, ns
   next_index = 0
   do while (next_index < nb)
      if (given) then
         pos = pos + 1
         if (pos > size(start_draws) .or. pos > size(block_draws)) &
            call qis_error('bootstrap_indices_stationary: draws exhausted')
         start_index = start_draws(pos)
         random_block_size = block_draws(pos)
      else
         start_index = rng_int(1, num_data_index)
         random_block_size = rng_geometric(1.0_dp/real(bs, dp))
      end if
      if (random_block_size < mbs) random_block_size = mbs
      fill = min(random_block_size, nb - next_index)
      do k = 0, fill - 1
         bootstrapped_indices(next_index + k + 1, idx) = mod(start_index - 1 + k, &
            num_data_index) + 1
      end do
      next_index = next_index + fill
   end do
end do
end function bootstrap_indices_stationary

function bootstrap_indices_fixed_block(num_data_index, num_samples, num_bootstrap_index, &
   block_size, seed, start_draws) result(bootstrapped_indices)
! bootstrap_indices_fixed_block: circular blocks of exactly block_size periods from uniform
! starts; start_draws (1-based) optionally supplies the starts as one flat stream
integer, intent(in) :: num_data_index
integer, intent(in), optional :: num_samples, num_bootstrap_index, block_size, seed
integer, intent(in), optional :: start_draws(:)
integer, allocatable :: bootstrapped_indices(:, :)
integer :: ns, nb, bs, sd, idx, next_index, start_index, fill, k, pos
ns = 10; nb = 1000; bs = 30; sd = 1
if (present(num_samples)) ns = num_samples
if (present(num_bootstrap_index)) nb = num_bootstrap_index
if (present(block_size)) bs = block_size
if (present(seed)) sd = seed
if (.not. present(start_draws)) call rng_seed(sd)
allocate (bootstrapped_indices(nb, ns))
pos = 0
do idx = 1, ns
   next_index = 0
   do while (next_index < nb)
      if (present(start_draws)) then
         pos = pos + 1
         if (pos > size(start_draws)) call qis_error('bootstrap_indices_fixed_block: draws exhausted')
         start_index = start_draws(pos)
      else
         start_index = rng_int(1, num_data_index)
      end if
      fill = min(bs, nb - next_index)
      do k = 0, fill - 1
         bootstrapped_indices(next_index + k + 1, idx) = mod(start_index - 1 + k, &
            num_data_index) + 1
      end do
      next_index = next_index + fill
   end do
end do
end function bootstrap_indices_fixed_block

function generate_bootstrapped_indices(num_data_index, bootstrap_type, num_samples, &
   index_length, block_size, min_block_size, seed) result(bootstrapped_indices)
! generate_bootstrapped_indices: dispatch on bootstrap_type; result (index_length, num_samples)
! of 1-based rows in [1, num_data_index]
integer, intent(in) :: num_data_index
integer, intent(in), optional :: bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, seed
integer, allocatable :: bootstrapped_indices(:, :)
integer :: bt, il, bs
bt = BT_IID; il = 1000; bs = 30
if (present(bootstrap_type)) bt = bootstrap_type
if (present(index_length)) il = index_length
if (present(block_size)) bs = block_size
select case (bt)
case (BT_IID)
   bootstrapped_indices = bootstrap_indices_iid(num_data_index, num_samples, il, seed)
case (BT_STATIONARY)
   bootstrapped_indices = bootstrap_indices_stationary(num_data_index, num_samples, il, bs, &
      min_block_size, seed)
case (BT_FIXED_BLOCK)
   bootstrapped_indices = bootstrap_indices_fixed_block(num_data_index, num_samples, il, bs, &
      seed)
case default
   call qis_error('generate_bootstrapped_indices: bootstrap_type not implemented, got '// &
      str(bt))
end select
end function generate_bootstrapped_indices

subroutine check_indices(bootstrapped_indices, n, what)
! the range check of bootstrap_data / bootstrap_ar_process on supplied indices
integer, intent(in) :: bootstrapped_indices(:, :), n
character(len=*), intent(in) :: what
if (size(bootstrapped_indices) == 0) return
if (minval(bootstrapped_indices) < 1 .or. maxval(bootstrapped_indices) > n) &
   call qis_error('bootstrapped_indices span ['//str(minval(bootstrapped_indices))//', '// &
   str(maxval(bootstrapped_indices))//'] but '//what//' has '//str(n)//' rows')
end subroutine check_indices

! ------------------------------------------------------------ mapping indices to data

pure function get_bootstrap_data_list(data_np, bootstrapped_indices) result(bootstrap_sample)
! get_bootstrap_data_list: sample(:, :, s) = data_np(bootstrapped_indices(:, s), :)
real(dp), intent(in) :: data_np(:, :)
integer, intent(in) :: bootstrapped_indices(:, :)
real(dp) :: bootstrap_sample(size(bootstrapped_indices, 1), size(data_np, 2), &
   size(bootstrapped_indices, 2))
integer :: s
do s = 1, size(bootstrapped_indices, 2)
   bootstrap_sample(:, :, s) = data_np(bootstrapped_indices(:, s), :)
end do
end function get_bootstrap_data_list

pure function get_bootstrap_ar_data_list(residuals, intercept, beta, data0, &
   bootstrapped_indices, positive_floor) result(bootstrap_sample)
! get_bootstrap_ar_data_list: AR(1) paths y_t = intercept + beta*y_{t-1} + residual_{J_t} from
! y_0 = data0 (not in the output); a column with a finite positive_floor has every
! non-positive step replaced by its floor before it feeds the next step
real(dp), intent(in) :: residuals(:, :), intercept(:), beta(:), data0(:), positive_floor(:)
integer, intent(in) :: bootstrapped_indices(:, :)
real(dp) :: bootstrap_sample(size(bootstrapped_indices, 1), size(residuals, 2), &
   size(bootstrapped_indices, 2))
real(dp) :: y0(size(beta))
logical :: constrained(size(positive_floor))
integer :: s, t
constrained = .not. is_nan(positive_floor)
do s = 1, size(bootstrapped_indices, 2)
   y0 = data0
   do t = 1, size(bootstrapped_indices, 1)
      y0 = intercept + beta*y0 + residuals(bootstrapped_indices(t, s), :)
      where (constrained .and. y0 <= 0.0_dp) y0 = positive_floor
      bootstrap_sample(t, :, s) = y0
   end do
end do
end function get_bootstrap_ar_data_list

function get_positive_floor(data, is_positive) result(floors)
! _get_positive_floor: per column the 25% quantile (linear) of the finite observations when
! they are all strictly positive, else NaN (unconstrained); all NaN when not is_positive
real(dp), intent(in) :: data(:, :)
logical, intent(in) :: is_positive
real(dp) :: floors(size(data, 2))
real(dp), allocatable :: observed(:)
integer :: j
floors = nan()
if (.not. is_positive) return
do j = 1, size(data, 2)
   observed = pack(data(:, j), is_finite(data(:, j)))
   if (size(observed) > 0) then
      if (all(observed > 0.0_dp)) floors(j) = quantile(observed, 0.25_dp)
   end if
end do
end function get_positive_floor

subroutine compute_ar_residuals(data, residuals, intercept, beta)
! compute_ar_residuals: AR(1) per column by OLS on the lag pairs where every column is
! observed at both t and t-1; a (relatively) constant lagged series gets beta = 0 and the mean
! of the target as intercept. residuals(num_pairs, n) has no NaN
real(dp), intent(in) :: data(:, :)
real(dp), allocatable, intent(out) :: residuals(:, :), intercept(:), beta(:)
logical, allocatable :: observed(:), usable(:)
real(dp), allocatable :: target(:), regressor(:)
real(dp) :: my, mx, variance, covariance
integer :: nt, nc, num_pairs, j, m
nt = size(data, 1); nc = size(data, 2)
if (nc == 0) call qis_error('compute_ar_residuals: data has no columns')
allocate (observed(nt))
observed = all(is_finite(data), dim=2)
if (nt >= 2) then
   usable = observed(2:nt) .and. observed(1:nt - 1)
else
   allocate (usable(0))
end if
num_pairs = count(usable)
if (num_pairs < 3) call qis_error('need at least 3 complete lag pairs to identify an AR(1), got '// &
   str(num_pairs)//' from '//str(nt)//' rows')
allocate (residuals(num_pairs, nc), intercept(nc), beta(nc))
do j = 1, nc
   target = pack(data(2:nt, j), usable)
   regressor = pack(data(1:nt - 1, j), usable)
   m = num_pairs
   if (maxval(regressor) - minval(regressor) <= CONSTANT_RELATIVE_RANGE*maxval(abs(regressor))) then
      beta(j) = 0.0_dp
      intercept(j) = sum(target)/m
   else
      my = sum(target)/m
      mx = sum(regressor)/m
      variance = sum((regressor - mx)**2)/(m - 1)
      covariance = sum((target - my)*(regressor - mx))/(m - 1)
      beta(j) = covariance/variance
      intercept(j) = my - beta(j)*mx
   end if
   residuals(:, j) = target - (intercept(j) + beta(j)*regressor)
end do
end subroutine compute_ar_residuals

function bootstrap_data(data, bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, seed, bootstrapped_indices) result(bootstrap_sample)
! bootstrap_data: resample whole rows of data(t, n) (the cross-section stays aligned); with
! bootstrapped_indices (1-based) every sampling argument is ignored (paired resampling)
real(dp), intent(in) :: data(:, :)
integer, intent(in), optional :: bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, seed
integer, intent(in), optional :: bootstrapped_indices(:, :)
real(dp), allocatable :: bootstrap_sample(:, :, :)
integer, allocatable :: idx(:, :)
integer :: bt
bt = BT_STATIONARY
if (present(bootstrap_type)) bt = bootstrap_type
if (present(bootstrapped_indices)) then
   call check_indices(bootstrapped_indices, size(data, 1), 'data')
   idx = bootstrapped_indices
else
   idx = generate_bootstrapped_indices(size(data, 1), bt, num_samples, index_length, &
      block_size, min_block_size, seed)
end if
bootstrap_sample = get_bootstrap_data_list(data, idx)
end function bootstrap_data

function bootstrap_ar_process(data, bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, seed, bootstrapped_indices, is_positive) result(bootstrap_sample)
! bootstrap_ar_process: fit an AR(1) per column (compute_ar_residuals), resample whole residual
! rows and rerun the recursion from y0 = nanmean of each column, with the positivity floor of
! get_positive_floor; indices are drawn over (or must lie within) the residual rows
real(dp), intent(in) :: data(:, :)
integer, intent(in), optional :: bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, seed
integer, intent(in), optional :: bootstrapped_indices(:, :)
logical, intent(in), optional :: is_positive
real(dp), allocatable :: bootstrap_sample(:, :, :)
real(dp), allocatable :: residuals(:, :), intercept(:), beta(:), floors(:), data0(:)
integer, allocatable :: idx(:, :)
integer :: bt, j
logical :: pos
bt = BT_STATIONARY
if (present(bootstrap_type)) bt = bootstrap_type
pos = .true.
if (present(is_positive)) pos = is_positive
call compute_ar_residuals(data, residuals, intercept, beta)
floors = get_positive_floor(data, pos)
if (present(bootstrapped_indices)) then
   call check_indices(bootstrapped_indices, size(residuals, 1), 'residuals')
   idx = bootstrapped_indices
else
   idx = generate_bootstrapped_indices(size(residuals, 1), bt, num_samples, index_length, &
      block_size, min_block_size, seed)
end if
allocate (data0(size(data, 2)))
do j = 1, size(data, 2)
   data0(j) = nanmean(data(:, j))
end do
bootstrap_sample = get_bootstrap_ar_data_list(residuals, intercept, beta, data0, idx, floors)
end function bootstrap_ar_process

function get_price_anchor(prices, init_to_end) result(anchors)
! _get_price_anchor: first physical row when not init_to_end; otherwise each column's last
! positive finite price (NaN if none)
real(dp), intent(in) :: prices(:, :)
logical, intent(in) :: init_to_end
real(dp) :: anchors(size(prices, 2))
integer :: j, i
if (.not. init_to_end) then
   anchors = prices(1, :)
   return
end if
anchors = nan()
do j = 1, size(prices, 2)
   do i = size(prices, 1), 1, -1
      if (is_finite(prices(i, j))) then
         if (prices(i, j) > 0.0_dp) then
            anchors(j) = prices(i, j)
            exit
         end if
      end if
   end do
end do
end function get_price_anchor

function returns_to_nav_np(returns, init_value, is_log_returns) result(nav)
! returns_to_nav on a numpy array (the path bootstrap_price_data takes): log returns are
! converted with expm1, missing returns contribute no growth, the nav is NaN before a column's
! first and after its last observed return, and it is scaled so that the first non-NaN value
! equals init_value
real(dp), intent(in) :: returns(:, :), init_value(:)
logical, intent(in), optional :: is_log_returns
real(dp) :: nav(size(returns, 1), size(returns, 2))
real(dp) :: r(size(returns, 1), size(returns, 2)), acc, first
integer :: i, j, i0, i1
logical :: lg
lg = .false.
if (present(is_log_returns)) lg = is_log_returns
r = returns
if (lg) then
   do j = 1, size(r, 2)
      do i = 1, size(r, 1)
         if (.not. is_nan(r(i, j))) r(i, j) = expm1(r(i, j))
      end do
   end do
end if
do j = 1, size(r, 2)
   acc = 1.0_dp
   i0 = 0; i1 = 0
   do i = 1, size(r, 1)
      if (.not. is_nan(r(i, j))) then
         acc = acc*(1.0_dp + r(i, j))
         if (i0 == 0) i0 = i
         i1 = i
      end if
      nav(i, j) = acc
   end do
   if (i0 == 0) then
      nav(:, j) = nan()
      cycle
   end if
   nav(1:i0 - 1, j) = nan()
   nav(i1 + 1:, j) = nan()
   first = nav(i0, j)
   nav(i0:i1, j) = nav(i0:i1, j)*(init_value(min(j, size(init_value)))/first)
end do
end function returns_to_nav_np

elemental real(dp) function expm1(x)
! exp(x) - 1 accurate near zero (numpy.expm1)
real(dp), intent(in) :: x
real(dp) :: u
u = exp(x)
if (u == 1.0_dp) then
   expm1 = x
else if (u - 1.0_dp == -1.0_dp) then
   expm1 = -1.0_dp
else
   expm1 = (u - 1.0_dp)*x/log(u)
end if
end function expm1

function bootstrap_price_data(prices, bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, is_log_returns, seed, bootstrapped_indices, init_to_end) &
   result(bootstrap_sample)
! bootstrap_price_data: resample the returns of prices(t, n) (forward-filled prices, first
! return row dropped) and recompound them into price paths; row 1 of every path is the anchor
! (get_price_anchor) and row k compounds it with the returns drawn at index rows 2..k.
! Indices index the t-1 return rows. The DF_TO_LIST_ARRAYS output; for one column without
! missing values it is also the SERIES_TO_DF output.
real(dp), intent(in) :: prices(:, :)
integer, intent(in), optional :: bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, seed
logical, intent(in), optional :: is_log_returns, init_to_end
integer, intent(in), optional :: bootstrapped_indices(:, :)
real(dp), allocatable :: bootstrap_sample(:, :, :)
real(dp), allocatable :: returns(:, :), init_value(:)
integer :: bs, s, j, bt
integer, allocatable :: idx(:, :)
logical :: lg, ite
bs = 20
if (present(block_size)) bs = block_size
lg = .false.; ite = .true.
if (present(is_log_returns)) lg = is_log_returns
if (present(init_to_end)) ite = init_to_end
returns = to_returns_arr(ffill(prices), is_log_returns=lg)
returns = returns(2:, :)
! the indices of bootstrap_data, then its row gather fused with returns_to_nav_np: each path
! column is compounded in place in one pass (the same arithmetic as gathering the returns
! and calling returns_to_nav_np on every sample, without the intermediate copies)
if (present(bootstrapped_indices)) then
   call check_indices(bootstrapped_indices, size(returns, 1), 'data')
   idx = bootstrapped_indices
else
   bt = BT_STATIONARY
   if (present(bootstrap_type)) bt = bootstrap_type
   idx = generate_bootstrapped_indices(size(returns, 1), bt, num_samples, index_length, &
      bs, min_block_size, seed)
end if
init_value = get_price_anchor(prices, ite)
allocate (bootstrap_sample(size(idx, 1), size(returns, 2), size(idx, 2)))
do s = 1, size(idx, 2)
   do j = 1, size(returns, 2)
      call compound_path(returns(:, j), idx(:, s), init_value(min(j, size(init_value))), lg, &
         bootstrap_sample(:, j, s))
   end do
end do
end function bootstrap_price_data

subroutine compound_path(r, idx, init_value, lg, nav)
! one column of returns_to_nav_np applied to the resampled returns r(idx): expm1 of log
! returns, missing returns add no growth, NaN outside the first .. last observed return, and
! the path scaled so that its first non-NaN value is init_value
real(dp), intent(in) :: r(:), init_value
integer, intent(in) :: idx(:)
logical, intent(in) :: lg
real(dp), intent(out) :: nav(:)
real(dp) :: acc, v, scale, qnan
integer :: i, i0, i1
acc = 1.0_dp
i0 = 0; i1 = 0
do i = 1, size(idx)
   v = r(idx(i))
   if (v == v) then
      if (lg) v = expm1(v)
      acc = acc*(1.0_dp + v)
      if (i0 == 0) i0 = i
      i1 = i
   end if
   nav(i) = acc
end do
qnan = nan()
if (i0 == 0) then
   nav = qnan
   return
end if
nav(1:i0 - 1) = qnan
nav(i1 + 1:) = qnan
scale = init_value/nav(i0)
nav(i0:i1) = nav(i0:i1)*scale
end subroutine compound_path

subroutine bootstrap_price_fundamental_data(prices, fundamentals, bootstrap_prices, &
   bootstrap_fundamentals, bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, is_log_returns, seed, is_price_weighted_fundamentals, init_to_end, &
   is_positive, bootstrapped_indices)
! bootstrap_price_fundamental_data for one price panel and one aligned fundamental panel
! (Python loops over dicts of panels; with several panels call bootstrap_price_data /
! bootstrap_ar_process with the same indices). One index array over the t-1 return rows drives
! both the price paths and the AR(1) fundamental paths; with is_price_weighted_fundamentals the
! fundamental paths are multiplied by the price paths. bootstrapped_indices (an addition of
! this translation) replaces the internal draw, so the result can be matched with Python.
real(dp), intent(in) :: prices(:, :), fundamentals(:, :)
real(dp), allocatable, intent(out) :: bootstrap_prices(:, :, :), bootstrap_fundamentals(:, :, :)
integer, intent(in), optional :: bootstrap_type, num_samples, index_length, block_size, &
   min_block_size, seed
logical, intent(in), optional :: is_log_returns, is_price_weighted_fundamentals, init_to_end, &
   is_positive
integer, intent(in), optional :: bootstrapped_indices(:, :)
integer, allocatable :: idx(:, :)
logical :: pw
if (size(prices, 1) /= size(fundamentals, 1) .or. size(prices, 2) /= size(fundamentals, 2)) &
   call qis_error('bootstrap_price_fundamental_data: data types not aligned')
if (present(bootstrapped_indices)) then
   idx = bootstrapped_indices
else
   idx = generate_bootstrapped_indices(size(prices, 1) - 1, bootstrap_type, num_samples, &
      index_length, block_size, min_block_size, seed)
end if
bootstrap_prices = bootstrap_price_data(prices, is_log_returns=is_log_returns, &
   bootstrapped_indices=idx, init_to_end=init_to_end)
bootstrap_fundamentals = bootstrap_ar_process(fundamentals, bootstrapped_indices=idx, &
   is_positive=is_positive)
pw = .false.
if (present(is_price_weighted_fundamentals)) pw = is_price_weighted_fundamentals
if (pw) bootstrap_fundamentals = bootstrap_prices*bootstrap_fundamentals
end subroutine bootstrap_price_fundamental_data

end module qis_bootstrap
