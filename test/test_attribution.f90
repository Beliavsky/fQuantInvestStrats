! compares qis_model_layer, qis_model_feature, qis_brinson, qis_portfolio_breadth,
! qis_score_tilt and qis_overlay_curve with the reference output of python/ref_attribution.py
! (data/ref/attrib_*.txt)
program test_attribution
use qis_kinds, only: dp, nan, is_finite
use qis_timeseries, only: tseries, read_csv
use qis_ewm, only: MEAN_ADJ_NONE
use qis_model_layer
use qis_model_feature
use qis_brinson
use qis_asset_class_beta
use qis_portfolio_breadth
use qis_overlay_curve
use qis_component_score_tilt
use qis_score_tilt
use qis_signal_ic, only: IC_INSUFFICIENT_ASSETS, IC_CONSTANT_SCORE
use qis_group_exposures, only: group_len
use test_utils
implicit none
real(dp), parameter :: tol = 1.0e-9_dp
character(len=:), allocatable :: reffile
type(tseries) :: navs

navs = read_csv('data/ref/attrib_navs.csv')
call test_model_layer()
call test_model_feature()
call test_brinson()
call test_breadth()
call test_overlay()
call test_component_score_tilt()
call test_score_tilt()
call report('test_attribution')

contains

subroutine test_model_layer()
type(model_layer_alpha_beta_t) :: ab
type(model_layer_ewma_regression_t) :: ew
type(model_layer_ewma_alpha_t) :: pit
type(model_layer_cumulative_alpha_t) :: ca
type(sharpe_contributions_t) :: sc
integer, allocatable :: pdates(:)
real(dp), allocatable :: path(:, :), x(:, :)
character(len=ML_NAME_LEN), allocatable :: names(:)
character(len=32) :: key, ck
integer :: ik, ic, base
reffile = 'data/ref/attrib_model_layer.txt'
associate (d => navs%dates, b => navs%x(:, 1), r => navs%x(:, 2), s => navs%x(:, 3), &
   f => navs%x(:, 4), n => navs%x(:, 5))
   ab = compute_model_layer_alpha_beta_attribution(d, b, r, s, f, full_model_net_nav=n)
   call check_ab('ab_qe', ab%dates, ab%periodic_returns, ab%regression_table, &
      ab%component_returns, ab%annualised_components)
   sc = compute_model_layer_in_sample_sharpe_contributions(ab)
   call check_close_arr('ab_qe_sharpe', sc%values, ref('ab_qe_sharpe'), tol)
   ab = compute_model_layer_alpha_beta_attribution(d, b, r, s, f, freq='ME', hac_lags=2, &
      confidence_level=0.9_dp)
   call check_ab('ab_me', ab%dates, ab%periodic_returns, ab%regression_table, &
      ab%component_returns, ab%annualised_components)
   sc = compute_model_layer_in_sample_sharpe_contributions(ab)
   call check_close_arr('ab_me_sharpe', sc%values, ref('ab_me_sharpe'), tol)

   do ik = 1, 2
      if (ik == 1) then
         key = 'ew_net'
         ew = compute_model_layer_ewma_regression_attribution(d, b, r, s, f, freq='ME', &
            full_model_net_nav=n, span=36)
      else
         key = 'ew'
         ew = compute_model_layer_ewma_regression_attribution(d, b, r, s, f, freq='ME', span=24)
      end if
      call check_ab(trim(key), ew%dates, ew%periodic_returns, ew%regression_table, &
         ew%component_returns, ew%annualised_components)
      call check_close_arr(trim(key)//'_w', ew%weights, ref(trim(key)//'_w'), tol)
      call check_close_arr(trim(key)//'_acov', reshape(ew%annualised_alpha_covariance, [9]), &
         ref(trim(key)//'_acov'), tol)
      call check_close_arr(trim(key)//'_pcov', pack(ew%parameter_covariance, .true.), &
         ref(trim(key)//'_pcov'), tol)
      call check_close_arr(trim(key)//'_scal', [ew%ewm_lambda, real(ew%nobs, dp), &
         ew%effective_nobs, real(ew%hac_lags, dp), ew%confidence_level], ref(trim(key)//'_scal'), tol)
      x = compute_model_layer_ewma_stage_sharpes(ew)
      call check_close_arr(trim(key)//'_stage2', pack(x, .true.), ref(trim(key)//'_stage2'), tol)
      x = compute_model_layer_ewma_stage_sharpes(ew, span=12, norm_type=1)
      call check_close_arr(trim(key)//'_stage1', pack(x, .true.), ref(trim(key)//'_stage1'), tol)
      call compute_model_layer_rolling_ewma_regression_alpha(ew, pdates, path)
      call check_close_arr(trim(key)//'_roll_dates', real(pdates, dp), ref(trim(key)//'_roll_dates'), 0.0_dp)
      call check_close_arr(trim(key)//'_roll', pack(path, .true.), ref(trim(key)//'_roll'), tol)
      sc = compute_model_layer_ewma_sharpe_contributions(ew)
      call check_close_arr(trim(key)//'_sharpe', sc%values, ref(trim(key)//'_sharpe'), tol)
   end do

   do ik = 1, 2
      if (ik == 1) then
         key = 'pit_net'
         pit = compute_model_layer_ewma_alpha_attribution(d, b, r, s, f, freq='ME', &
            full_model_net_nav=n)
      else
         key = 'pit_lag2'
         pit = compute_model_layer_ewma_alpha_attribution(d, b, r, s, f, freq='ME', &
            beta_span=24, beta_lag=2, beta_init_value=0.5_dp, mean_adj_type=MEAN_ADJ_NONE)
      end if
      call check_close_arr(trim(key)//'_dates', real(pit%dates, dp), ref(trim(key)//'_dates'), 0.0_dp)
      call check_close_arr(trim(key)//'_est', pack(pit%estimated_betas, .true.), ref(trim(key)//'_est'), tol)
      call check_close_arr(trim(key)//'_app', pack(pit%applied_betas, .true.), ref(trim(key)//'_app'), tol)
      call check_close_arr(trim(key)//'_comp', pack(pit%component_returns, .true.), ref(trim(key)//'_comp'), tol)
      call check_close_arr(trim(key)//'_cum', pack(pit%cumulative_alpha, .true.), ref(trim(key)//'_cum'), tol)
      call check_close_arr(trim(key)//'_exp', pack(pit%expanding_annualised_alpha, .true.), &
         ref(trim(key)//'_exp'), tol)
      call check_close_arr(trim(key)//'_ewc', pack(ewma_annualised_components(pit), .true.), &
         ref(trim(key)//'_ewc'), tol)
      call check_close_arr(trim(key)//'_ewa', pack(ewma_annualised_alpha(pit), .true.), &
         ref(trim(key)//'_ewa'), tol)
      call check_close_arr(trim(key)//'_navstart', [real(pit%nav_start_date, dp)], &
         ref(trim(key)//'_navstart'), 0.0_dp)
      do ic = 1, 2
         if (ic == 1) then
            ck = trim(key)//'_w24'
            base = pit%dates(24)
            ca = compute_model_layer_cumulative_alpha_after_warmup(pit, base, 12)
         else
            ck = trim(key)//'_init'
            ca = compute_model_layer_cumulative_alpha_after_warmup(pit, pit%nav_start_date, 0)
         end if
         call check_close_arr(trim(ck)//'_cdates', real(ca%cumulative_dates, dp), &
            ref(trim(ck)//'_cdates'), 0.0_dp)
         call check_close_arr(trim(ck)//'_cum', pack(ca%cumulative_alpha, .true.), ref(trim(ck)//'_cum'), tol)
         call check_close_arr(trim(ck)//'_ret', pack(ca%alpha_returns, .true.), ref(trim(ck)//'_ret'), tol)
         call get_cumulative_alpha(ca, x, names)
         call check_close_arr(trim(ck)//'_get', pack(x, .true.), ref(trim(ck)//'_get'), tol)
         call get_cumulative_alpha(ca, x, names, is_net=.false.)
         call check_close_arr(trim(ck)//'_get_gross', pack(x, .true.), ref(trim(ck)//'_get_gross'), tol)
      end do
   end do
end associate
end subroutine test_model_layer

subroutine test_model_feature()
type(model_feature_attribution_t) :: mf
type(tseries) :: sn
character(len=8) :: key
integer :: ik, nl, k
real(dp), allocatable :: dc(:, :), sc(:, :)
reffile = 'data/ref/attrib_feature.txt'
do ik = 1, 2
   if (ik == 1) then
      key = 'mf3'; nl = 5
      sn = read_csv('data/ref/attrib_mf3_navs.csv')
      mf = compute_model_feature_alpha_beta_attribution(sn%dates, &
         reshape(sn%x, [size(sn%dates), nl, size(sn%x, 2)/nl]))
   else
      key = 'mf2'; nl = 4
      sn = read_csv('data/ref/attrib_mf2_navs.csv')
      mf = compute_model_feature_alpha_beta_attribution(sn%dates, &
         reshape(sn%x, [size(sn%dates), nl, size(sn%x, 2)/nl]), freq='QE', hac_lags=1)
   end if
   call check_close_arr(trim(key)//'_fact_navs', pack(mf%factorial_effect_navs, .true.), &
      ref(trim(key)//'_fact_navs'), tol)
   call check_close_arr(trim(key)//'_shap_navs', pack(mf%shapley_feature_navs, .true.), &
      ref(trim(key)//'_shap_navs'), tol)
   call check_close_arr(trim(key)//'_joint_navs', pack(mf%joint_effect_navs, .true.), &
      ref(trim(key)//'_joint_navs'), tol)
   call check_close_arr(trim(key)//'_fact_masks', real(mf%factorial_coalitions, dp), &
      ref(trim(key)//'_fact_masks'), 0.0_dp)
   call check_close_arr(trim(key)//'_summary', pack(mf%summary, .true.), ref(trim(key)//'_summary'), tol)
   call check_close_arr(trim(key)//'_ident', mf%identity_errors, ref(trim(key)//'_ident'), tol)
   do k = 1, size(mf%factorial_coalitions)
      call check_close_arr(trim(key)//'_fact'//char(48 + k)//'_table', &
         pack(mf%factorial_effect_attributions(k)%regression_table, .true.), &
         ref(trim(key)//'_fact'//char(48 + k)//'_table'), tol)
   end do
   call check_close_arr(trim(key)//'_joint_comp', pack(mf%joint_attribution%component_returns, .true.), &
      ref(trim(key)//'_joint_comp'), tol)
end do
dc = reshape(ref('dc_contrib'), [30, 4])
call check_close_arr('dc_link', link_return_contributions(dc, sum(dc, dim=2)), ref('dc_link'), tol)
sc = reshape(ref('dc_scen'), [5, 8])
call check_close_arr('dc_shapley', pack(shapley_return_contributions(sc), .true.), ref('dc_shapley'), tol)
end subroutine test_model_feature

subroutine test_brinson()
type(brinson_t) :: br
type(asset_class_beta_t) :: acb
type(model_layer_alpha_beta_t) :: bridge
character(len=group_len) :: labels(6), classes(7)
real(dp), allocatable :: sp(:, :), bp(:, :), sw(:, :), bw(:, :), lt(:, :), an(:, :), &
   fw(:, :), rw(:, :), fp(:, :), rp(:, :)
integer, allocatable :: cd(:)
character(len=4) :: key
integer :: ik
reffile = 'data/ref/attrib_brinson.txt'
labels = [character(len=group_len) :: 'Equity', 'Equity', 'Rates', 'Credit', 'Rates', 'Commodity']
sp = reshape(ref('in_sp'), [24, 6]); bp = reshape(ref('in_bp'), [24, 6])
sw = reshape(ref('in_sw'), [24, 6]); bw = reshape(ref('in_bw'), [24, 6])
allocate (lt(6, 2))
lt = nan()
lt(2, :) = [0.5_dp, 0.5_dp]
lt(4, :) = [0.25_dp, 0.75_dp]
do ik = 1, 3
   select case (ik)
   case (1)
      key = 'lin'
      br = compute_brinson_attribution_table(bp, sp, sw, bw, group_data=labels, &
         group_order=[character(len=8) :: 'Rates'])
   case (2)
      key = 'ari'
      br = compute_brinson_attribution_table(bp, sp, sw, bw, group_data=labels, &
         is_linked=.false., is_exclude_interaction_term=.false.)
   case (3)
      key = 'lt'
      br = compute_brinson_attribution_table(bp, sp, sw, bw, group_data=labels, &
         lookthrough_matrix=lt, lookthrough_groups=[character(len=8) :: 'Equity', 'Credit'], &
         group_order=[character(len=8) :: 'Credit', 'Rates'])
   end select
   call check_true(trim(key)//'_groups', join_names(br%group_names) == ref_str(trim(key)//'_groups'))
   call check_close_arr(trim(key)//'_totals', pack(br%totals, .true.), ref(trim(key)//'_totals'), tol)
   call check_close_arr(trim(key)//'_active', pack(br%active_total, .true.), ref(trim(key)//'_active'), tol)
   call check_close_arr(trim(key)//'_alloc', pack(br%allocation, .true.), ref(trim(key)//'_alloc'), tol)
   call check_close_arr(trim(key)//'_sel', pack(br%selection, .true.), ref(trim(key)//'_sel'), tol)
   call check_close_arr(trim(key)//'_inter', pack(br%interaction, .true.), ref(trim(key)//'_inter'), tol)
end do
! asset-class beta
cd = nint(ref('acb_dates'))
an = reshape(ref('acb_navs'), [37, 4])
bridge = compute_model_layer_alpha_beta_attribution(cd, an(:, 1), an(:, 2), an(:, 3), an(:, 4), freq='ME')
fw = reshape(ref('acb_fw'), [36, 7]); rw = reshape(ref('acb_rw'), [36, 7])
fp = reshape(ref('acb_fpnl'), [36, 7]); rp = reshape(ref('acb_rpnl'), [36, 7])
classes = [character(len=group_len) :: 'Equity', 'Rates', 'Equity', '', 'Credit', 'Rates', 'Equity']
acb = compute_asset_class_active_beta(bridge, cd(1:36), fw, rw, fp, rp, classes, &
   group_order=[character(len=8) :: 'Rates', 'Credit'])
call check_true('acb_rows', join_names(acb%rows) == ref_str('acb_rows'))
call check_close_arr('acb_table', pack(acb%table, .true.), ref('acb_table'), tol)
end subroutine test_brinson

subroutine test_breadth()
type(portfolio_breadth_t) :: pb
real(dp), allocatable :: r(:, :), w(:, :), cv(:, :, :)
integer, allocatable :: rd(:), wd(:), cd(:)
logical :: cash(6)
reffile = 'data/ref/attrib_breadth.txt'
r = reshape(ref('in_r'), [48, 6]); w = reshape(ref('in_w'), [16, 6])
rd = nint(ref('in_rdates')); wd = nint(ref('in_wdates'))
cv = reshape(ref('in_cov'), [3, 6, 6]); cd = nint(ref('in_cov_dates'))
cash = [.false., .false., .false., .false., .false., .true.]
pb = compute_portfolio_breadth(rd, r, wd, w, span=12, position_threshold=1.0e-4_dp, is_cash=cash)
call check_close_arr('est_metrics', pack(pb%metrics, .true.), ref('est_metrics'), tol)
call check_close_arr('est_avail', pack(merge(1.0_dp, 0.0_dp, pb%availability), .true.), ref('est_avail'), 0.0_dp)
call check_close_arr('est_ws', pack(pb%absolute_weight_shares, .true.), ref('est_ws'), tol)
call check_close_arr('est_rs', pack(pb%absolute_risk_contribution_shares, .true.), ref('est_rs'), tol)
call check_close_arr('est_cdates', real(pb%covariance_dates, dp), ref('est_cdates'), 0.0_dp)
pb = compute_portfolio_breadth(rd, r, wd, w, covar_dates=cd, covars=cv, position_threshold=0.05_dp, &
   is_cash=cash)
call check_close_arr('prov_metrics', pack(pb%metrics, .true.), ref('prov_metrics'), tol)
call check_close_arr('prov_avail', pack(merge(1.0_dp, 0.0_dp, pb%availability), .true.), ref('prov_avail'), 0.0_dp)
call check_close_arr('prov_ws', pack(pb%absolute_weight_shares, .true.), ref('prov_ws'), tol)
call check_close_arr('prov_rs', pack(pb%absolute_risk_contribution_shares, .true.), ref('prov_rs'), tol)
call check_close_arr('prov_cdates', real(pb%covariance_dates, dp), ref('prov_cdates'), 0.0_dp)
end subroutine test_breadth

subroutine test_overlay()
type(tseries) :: p
real(dp), allocatable :: ov(:), navs(:, :), w(:)
reffile = 'data/ref/attrib_overlay.txt'
p = read_csv('data/prices.csv')
ov = p%x(:, 2)
ov(1:30) = nan()
call check_close_arr('ov_dates', real(p%dates, dp), ref('ov_dates'), 0.0_dp)
call create_overlay_portfolio_curve(p%dates, p%x(:, 1), ov, navs, w)
call check_close_arr('ov_fixed', pack(navs, .true.), ref('ov_fixed'), tol)
call create_overlay_portfolio_curve(p%dates, p%x(:, 1), ov, navs, w, max_overlay_weight=0.6_dp, &
   rebalancing_freq='ME', is_principal_weight_fixed=.false.)
call check_close_arr('ov_funded', pack(navs, .true.), ref('ov_funded'), tol)
end subroutine test_overlay

subroutine test_component_score_tilt()
type(component_score_tilt_t) :: cst
type(model_layer_alpha_beta_t) :: bridge
integer, allocatable :: cd(:)
real(dp), allocatable :: cn(:, :), panels(:, :, :), agg(:, :), pr(:, :), ret(:, :), rw(:, :), fw(:, :)
character(len=8) :: sleeves(22), score_names(3), sleeve_names(2)
reffile = 'data/ref/attrib_cst.txt'
cd = nint(ref('in_dates'))
cn = reshape(ref('in_navs'), [31, 4])
bridge = compute_model_layer_alpha_beta_attribution(cd, cn(:, 1), cn(:, 2), cn(:, 3), cn(:, 4), &
   freq='ME', hac_lags=2)
panels = reshape(ref('in_panels'), [30, 22, 3])
agg = reshape(ref('in_agg'), [30, 22]); pr = reshape(ref('in_priced'), [30, 22])
ret = reshape(ref('in_ret'), [30, 22]); rw = reshape(ref('in_rw'), [30, 22])
fw = reshape(ref('in_fw'), [30, 22])
sleeves(1:10) = 'EQ'; sleeves(11:19) = 'FI'; sleeves(20:21) = 'X'; sleeves(22) = ''
score_names = [character(len=8) :: 'value', 'momentum', 'carry']
sleeve_names = [character(len=8) :: 'EQ', 'FI']
cst = compute_component_score_tilt(cd(1:30), panels, [1, 1, 2], score_names, sleeve_names, &
   agg, pr > 0.5_dp, ret, sleeves, rw, fw, bridge)
call check_close_arr('cst_summary', pack(cst%summary, .true.), ref('summary'), tol)
call check_close_arr('cst_dates', real(cst%dates, dp), ref('dates'), 0.0_dp)
call check_close_arr('cst_contrib', pack(cst%contributions, .true.), ref('contrib'), tol)
call check_close_arr('cst_status', real(cst%status, dp), ref('status'), 0.0_dp)
call check_close_arr('cst_coverage', pack(cst%coverage, .true.), ref('coverage'), tol)
call check_true('cst_coverage_columns', join_names(cst%coverage_columns) == ref_str('coverage_columns'))
call check_close_arr('cst_fits', pack(cst%fits, .true.), ref('fits'), tol)
call check_true('cst_fit_columns', join_names(cst%fit_columns) == ref_str('fit_columns'))
call check_close_arr('cst_bridge', pack(signals_alpha_bridge(cst, bridge), .true.), ref('bridge'), tol)
end subroutine test_component_score_tilt

subroutine test_score_tilt()
type(score_tilt_t) :: st
real(dp), allocatable :: wr(:, :), wf(:, :), nv(:, :)
reffile = 'data/ref/attrib_score_tilt.txt'
wr = reshape(ref('in_wr'), [24, 15]); wf = reshape(ref('in_wf'), [24, 15])
nv = reshape(ref('in_navs'), [25, 3])
st = compute_score_tilt_attribution(nint(ref('in_fd')), nint(ref('in_rd')), nint(ref('in_asset')), &
   ref('in_elig') > 0.5_dp, ref('in_score'), ref('in_ret'), nint(ref('in_wdates')), wr, wf, &
   nint(ref('in_navdates')), nv(:, 1), nv(:, 2), nv(:, 3), freq='ME', min_obs_per_date=5, &
   hac_lags=2, confidence_level=0.9_dp)
call check_close_arr('st_dates', real(st%dates, dp), ref('dates'), 0.0_dp)
call check_close_arr('st_dated', pack(st%dated_terms, .true.), ref('dated'), tol)
call check_close_arr('st_summary', pack(st%summary, .true.), ref('summary'), tol)
call check_close_arr('st_windows', pack(st%window_statistics, .true.), ref('windows'), tol)
call check_close_arr('st_memo', st%memo, ref('memo'), tol)
call check_close_arr('st_excl_dates', real(st%excluded_dates, dp), ref('excl_dates'), 0.0_dp)
call check_close_arr('st_excl_n', st%excluded_n_assets, ref('excl_n'), 0.0_dp)
call check_true('st_excl_status', all(st%excluded_status == [IC_INSUFFICIENT_ASSETS, IC_CONSTANT_SCORE]))
end subroutine test_score_tilt

function join_names(names) result(s)
character(len=*), intent(in) :: names(:)
character(len=:), allocatable :: s
integer :: i
s = ''
do i = 1, size(names)
   if (i > 1) s = s//'|'
   s = s//trim(names(i))
end do
end function join_names

function ref_str(k) result(v)
! text after the key of the line 'k text' of the reference file
character(len=*), intent(in) :: k
character(len=:), allocatable :: v
character(len=:), allocatable :: line
integer :: iu, ios
v = ''
open (newunit=iu, file=reffile, status='old', action='read')
do
   call read_long_line(iu, line, ios)
   if (ios /= 0) exit
   if (len(line) > len(k)) then
      if (line(1:len(k) + 1) == k//' ') then
         v = line(len(k) + 2:)
         exit
      end if
   end if
end do
close (iu)
end function ref_str

subroutine check_ab(key, dates, pr, table, comp, ann)
character(len=*), intent(in) :: key
integer, intent(in) :: dates(:)
real(dp), intent(in) :: pr(:, :), table(:, :), comp(:, :), ann(:)
call check_close_arr(key//'_dates', real(dates, dp), ref(key//'_dates'), 0.0_dp)
call check_close_arr(key//'_pr', pack(pr, .true.), ref(key//'_pr'), tol)
! pandas tables are (row, column): the reference is flattened in Fortran order already
call check_close_arr(key//'_table', pack(table, .true.), ref(key//'_table'), tol)
call check_close_arr(key//'_comp', pack(comp, .true.), ref(key//'_comp'), tol)
call check_close_arr(key//'_ann', ann, ref(key//'_ann'), tol)
end subroutine check_ab

function ref(k) result(v)
! values of the line 'k n v1 ... vn' of the reference file
character(len=*), intent(in) :: k
real(dp), allocatable :: v(:)
character(len=:), allocatable :: line
integer :: iu, ios, n
open (newunit=iu, file=reffile, status='old', action='read')
do
   call read_long_line(iu, line, ios)
   if (ios /= 0) exit
   if (len(line) > len(k)) then
      if (line(1:len(k) + 1) == k//' ') then
         read (line(len(k) + 2:), *) n
         allocate (v(n))
         read (line(len(k) + 2:), *) n, v
         close (iu)
         return
      end if
   end if
end do
close (iu)
print *, 'missing reference key ', k
allocate (v(0))
end function ref

subroutine read_long_line(iu, line, ios)
integer, intent(in) :: iu
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: ios
character(len=4096) :: buf
integer :: sz
line = ''
do
   read (iu, "(a)", advance='no', iostat=ios, size=sz) buf
   line = line//buf(1:sz)
   if (ios /= 0) exit
end do
if (is_iostat_eor(ios)) ios = 0
end subroutine read_long_line

end program test_attribution
