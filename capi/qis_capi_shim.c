/* Fortran translation of qis (QuantInvestStrats) by Artur Sepp, MIT License.
 *
 * Exported entry points of the qis_fast shared library. Each qf_<name> calls the Fortran
 * qfi_<name> of capi/qis_capi.f90 under a guard: a Fortran qis_error calls qf_error_hook, which
 * records the message and jumps back here, so qf_<name> returns -1 (message: qf_last_error)
 * instead of the Fortran error stop terminating the calling process (Python).
 *
 * The jump skips the Fortran frames: memory they allocated is not freed on that error path.
 * The guard is a single static buffer, so calls must not run concurrently (the Python package
 * serialises them with a lock).
 */
#include <string.h>

#if defined(_WIN32)
#define QF_EXPORT __declspec(dllexport)
#else
#define QF_EXPORT __attribute__((visibility("default")))
#endif

static void *qf_env[5];       /* __builtin_setjmp buffer */
static int qf_guard_active = 0;
static int qf_initialised = 0;
static char qf_msg[2048];

static void qf_error_hook(const char *msg, int n)
{
    if (n < 0) n = 0;
    if (n > (int)sizeof(qf_msg) - 1) n = (int)sizeof(qf_msg) - 1;
    memcpy(qf_msg, msg, (size_t)n);
    qf_msg[n] = '\0';
    if (qf_guard_active) __builtin_longjmp(qf_env, 1);
    /* not guarded: return, and qis_error stops as in a Fortran program */
}

/* Fortran implementations (bind(c)) */
extern void qfi_set_error_hook(void (*hook)(const char *, int));
extern void qfi_result_dims(int *dims, int *ndates);
extern void qfi_result_copy(int *dates, double *x);
extern void qfi_n_perf_stats(int *n);
extern void qfi_to_returns(int nt, int n, const int *dates, const double *prices, int return_type,
                           int ffill_nans, const char *freq, int freq_len, int include_start_date,
                           int include_end_date, int drop_first, int is_first_zero);
extern void qfi_compute_ewm(int nt, int n, const double *data, int has_span, double span, int nlam,
                            const double *lam, int ninit, const double *init_value, int init_type,
                            int is_unit_vol_scaling, int nan_backfill, double *out);
extern void qfi_compute_ewm_vol(int nt, int n, const double *data, int nlam, const double *lam,
                                int mean_adj_type, int init_type, int ninit, const double *init_value,
                                int apply_sqrt, int annualize, int has_af, double af, int has_floor,
                                double floor_q, int floor_period, int has_warmup, int warmup,
                                int nan_backfill, int ndates, const int *dates, double *out);
extern void qfi_compute_ewm_covar_tensor(int nt, int n, const double *a, int has_span, double span,
                                         double lam, int has_covar0, const double *covar0,
                                         int is_corr, int nan_backfill, double *out);
extern void qfi_compute_ra_perf_table(int nt, int n, const int *dates, const double *prices,
                                      int use_default, const char *freq, const char *freq_vol,
                                      const char *freq_skewness, const char *freq_drawdown,
                                      const char *freq_reg, const char *freq_excess_return,
                                      int flen, int return_type, int nrates, const int *rate_dates,
                                      const double *rates, double *values, int *start_date,
                                      int *end_date);
extern void qfi_backtest_model_portfolio(int nt, int n, const int *dates, const double *prices,
                                         const double *weights, const char *freq, int freq_len,
                                         double initial_nav, int has_fee, double management_fee,
                                         int cost_kind, const double *costs, int has_ctl,
                                         double constant_trade_level,
                                         int is_rebalanced_at_first_date, double *nav,
                                         double *units, double *eff_weights,
                                         double *realized_costs, double *instrument_pnl,
                                         int *is_rebalancing);
extern void qfi_estimate_rolling_ewma_covar(int nt, int n, const int *dates, const double *prices,
                                            const char *returns_freq, int rfreq_len,
                                            const char *rebalancing_freq, int bfreq_len,
                                            double span, int is_apply_vol_normalised_returns,
                                            int demean, int apply_an_factor, int has_warmup,
                                            int warmup_period, int has_start, int start_date,
                                            int has_end, int end_date);
extern void qfi_bootstrap_price_data(int nt, int n, const double *prices, int il, int ns,
                                     const int *indices, int is_log_returns, int init_to_end,
                                     double *out);

static void qf_init(void)
{
    if (!qf_initialised) {
        qfi_set_error_hook(qf_error_hook);
        qf_initialised = 1;
    }
}

#define QF_GUARD_BEGIN                          \
    qf_init();                                  \
    qf_msg[0] = '\0';                           \
    if (__builtin_setjmp(qf_env)) {             \
        qf_guard_active = 0;                    \
        return -1;                              \
    }                                           \
    qf_guard_active = 1;

#define QF_GUARD_END                            \
    qf_guard_active = 0;                        \
    return 0;

QF_EXPORT const char *qf_last_error(void) { return qf_msg; }

QF_EXPORT int qf_version(void) { return 1; }

QF_EXPORT void qf_result_dims(int *dims, int *ndates) { qfi_result_dims(dims, ndates); }

QF_EXPORT void qf_result_copy(int *dates, double *x) { qfi_result_copy(dates, x); }

QF_EXPORT int qf_n_perf_stats(void)
{
    int n;
    qfi_n_perf_stats(&n);
    return n;
}

QF_EXPORT int qf_to_returns(int nt, int n, const int *dates, const double *prices, int return_type,
                            int ffill_nans, const char *freq, int freq_len, int include_start_date,
                            int include_end_date, int drop_first, int is_first_zero)
{
    QF_GUARD_BEGIN
    qfi_to_returns(nt, n, dates, prices, return_type, ffill_nans, freq, freq_len,
                   include_start_date, include_end_date, drop_first, is_first_zero);
    QF_GUARD_END
}

QF_EXPORT int qf_compute_ewm(int nt, int n, const double *data, int has_span, double span, int nlam,
                             const double *lam, int ninit, const double *init_value, int init_type,
                             int is_unit_vol_scaling, int nan_backfill, double *out)
{
    QF_GUARD_BEGIN
    qfi_compute_ewm(nt, n, data, has_span, span, nlam, lam, ninit, init_value, init_type,
                    is_unit_vol_scaling, nan_backfill, out);
    QF_GUARD_END
}

QF_EXPORT int qf_compute_ewm_vol(int nt, int n, const double *data, int nlam, const double *lam,
                                 int mean_adj_type, int init_type, int ninit,
                                 const double *init_value, int apply_sqrt, int annualize,
                                 int has_af, double af, int has_floor, double floor_q,
                                 int floor_period, int has_warmup, int warmup, int nan_backfill,
                                 int ndates, const int *dates, double *out)
{
    QF_GUARD_BEGIN
    qfi_compute_ewm_vol(nt, n, data, nlam, lam, mean_adj_type, init_type, ninit, init_value,
                        apply_sqrt, annualize, has_af, af, has_floor, floor_q, floor_period,
                        has_warmup, warmup, nan_backfill, ndates, dates, out);
    QF_GUARD_END
}

QF_EXPORT int qf_compute_ewm_covar_tensor(int nt, int n, const double *a, int has_span, double span,
                                          double lam, int has_covar0, const double *covar0,
                                          int is_corr, int nan_backfill, double *out)
{
    QF_GUARD_BEGIN
    qfi_compute_ewm_covar_tensor(nt, n, a, has_span, span, lam, has_covar0, covar0, is_corr,
                                 nan_backfill, out);
    QF_GUARD_END
}

QF_EXPORT int qf_compute_ra_perf_table(int nt, int n, const int *dates, const double *prices,
                                       int use_default, const char *freq, const char *freq_vol,
                                       const char *freq_skewness, const char *freq_drawdown,
                                       const char *freq_reg, const char *freq_excess_return,
                                       int flen, int return_type, int nrates,
                                       const int *rate_dates, const double *rates, double *values,
                                       int *start_date, int *end_date)
{
    QF_GUARD_BEGIN
    qfi_compute_ra_perf_table(nt, n, dates, prices, use_default, freq, freq_vol, freq_skewness,
                              freq_drawdown, freq_reg, freq_excess_return, flen, return_type,
                              nrates, rate_dates, rates, values, start_date, end_date);
    QF_GUARD_END
}

QF_EXPORT int qf_backtest_model_portfolio(int nt, int n, const int *dates, const double *prices,
                                          const double *weights, const char *freq, int freq_len,
                                          double initial_nav, int has_fee, double management_fee,
                                          int cost_kind, const double *costs, int has_ctl,
                                          double constant_trade_level,
                                          int is_rebalanced_at_first_date, double *nav,
                                          double *units, double *eff_weights,
                                          double *realized_costs, double *instrument_pnl,
                                          int *is_rebalancing)
{
    QF_GUARD_BEGIN
    qfi_backtest_model_portfolio(nt, n, dates, prices, weights, freq, freq_len, initial_nav,
                                 has_fee, management_fee, cost_kind, costs, has_ctl,
                                 constant_trade_level, is_rebalanced_at_first_date, nav, units,
                                 eff_weights, realized_costs, instrument_pnl, is_rebalancing);
    QF_GUARD_END
}

QF_EXPORT int qf_estimate_rolling_ewma_covar(int nt, int n, const int *dates, const double *prices,
                                             const char *returns_freq, int rfreq_len,
                                             const char *rebalancing_freq, int bfreq_len,
                                             double span, int is_apply_vol_normalised_returns,
                                             int demean, int apply_an_factor, int has_warmup,
                                             int warmup_period, int has_start, int start_date,
                                             int has_end, int end_date)
{
    QF_GUARD_BEGIN
    qfi_estimate_rolling_ewma_covar(nt, n, dates, prices, returns_freq, rfreq_len,
                                    rebalancing_freq, bfreq_len, span,
                                    is_apply_vol_normalised_returns, demean, apply_an_factor,
                                    has_warmup, warmup_period, has_start, start_date, has_end,
                                    end_date);
    QF_GUARD_END
}

QF_EXPORT int qf_bootstrap_price_data(int nt, int n, const double *prices, int il, int ns,
                                      const int *indices, int is_log_returns, int init_to_end,
                                      double *out)
{
    QF_GUARD_BEGIN
    qfi_bootstrap_price_data(nt, n, prices, il, ns, indices, is_log_returns, init_to_end, out);
    QF_GUARD_END
}
