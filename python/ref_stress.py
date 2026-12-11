"""Reference outputs of qis.portfolio.stress (instruments, valuation, accounting, portfolio,
scenarios, historical, analytics, bands, diagnostics, clusters, inference) for
test/test_stress.f90. The synthetic market follows qis/portfolio/stress/tests/conftest.py.
Every array is written to data/ref/stress_ref.txt as a line 'key n' followed by a line of n values (column-major)."""
import os, sys, math, warnings
from types import SimpleNamespace
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
sys.path.insert(0, r'c:\python3\code\public_domain\github\QuantInvestStrats\src')
from qis.portfolio.risk.risk_model import RiskModel
from qis.portfolio.risk.factor_groups import FactorGroupSpec
from qis.perfstats.config import ReturnTypes
from qis.portfolio.stress import (
    InstrumentLeg, InstrumentType, KinkPolicy, ResponseBasis, Underlying, PortfolioHolding,
    InstrumentPortfolio, ScenarioMode, ShockConvention, StressScenarios, StressTestConfig,
    run_portfolio_stress_test, HistoricalScenarioSelection, PortfolioAccounting, PositionRole,
    ReportingBasis, AccountAssetClass)
from qis.portfolio.stress._clusters import compute_cluster_contributions
from qis.portfolio.stress._diagnostics import _conditional_shock_tables
from qis.portfolio.stress._inference import validate_beta_intervals, portfolio_beta_interval_table

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, '..', 'data', 'ref')
os.makedirs(out, exist_ok=True)
lines = []


def put(key, values):
    a = np.asarray(values, dtype=float)
    flat = a.flatten(order='F')
    lines.append(key + ' ' + str(flat.size))
    lines.append(' '.join('NaN' if np.isnan(v) else repr(float(v)) for v in flat))


# ---------------------------------------------------------------- market (conftest)
date = pd.Timestamp("2026-08-31")
factors = ["Equity", "FX", "Credit", "Credit EM"]
responses = ["stock", "eur", "proxy"]
betas = pd.DataFrame([[1.0, 0.4, 0.2, 0.0], [0.0, 1.0, 0.0, 0.0], [2.0, 0.0, 1.0, 1.0]],
                     index=responses, columns=factors)
cov = pd.DataFrame([[0.04, 0.003, 0.006, 0.002], [0.003, 0.01, 0.0, 0.0],
                    [0.006, 0.0, 0.01, 0.004], [0.002, 0.0, 0.004, 0.01]],
                   index=factors, columns=factors)
residual = pd.Series([0.01, 0.0, 0.0225], index=responses)
asset_cov = betas @ cov @ betas.T + pd.DataFrame(np.diag(residual), index=responses, columns=responses)
groups = {"credit_family": FactorGroupSpec("credit_family", ("Credit", "Credit EM"), (0.6, 0.4))}
model = RiskModel({date: asset_cov}, {date: betas}, {date: cov}, {date: residual}, factor_groups=groups)

R = ResponseBasis
underlyings = {
    "actual": Underlying("actual", 100.0, "EUR", "stock", R.REFERENCE),
    "proxy_quote": Underlying("proxy_quote", 80.0, "USD", "proxy", R.REFERENCE),
    "cash_quote": Underlying("cash_quote", 1.0, "USD", None, R.LOCAL),
    "local_quote": Underlying("local_quote", 50.0, "EUR", "stock", R.LOCAL),
}
fx = {"EUR": Underlying("EURUSD", 1.2, "USD", "eur", R.REFERENCE)}


class Basket:
    """Sum of local quotes, exposed through the public payoff protocol."""
    implementation_id = "test.basket.v1"
    coverage = "deterministic basket sum"
    boundary_policy = "smooth"

    def evaluate(self, context):
        return context.quotes.sum(axis=1)

    def response_jacobian(self, context):
        return context.baseline_quotes @ context.quote_response_jacobian

    def scenario_response_jacobian(self, context):
        return context.quotes.iloc[0] @ context.quote_response_jacobian


T = InstrumentType
holdings = [
    PortfolioHolding("stock", "Stock", 120.0, (InstrumentLeg(T.DELTA_1, "actual", 1.0),)),
    PortfolioHolding("fund", "Fund", 100.0, (InstrumentLeg(T.DELTA_1, "proxy_quote", 1.0),)),
    PortfolioHolding("call", "Call", 15.0, (InstrumentLeg(T.CALL, "actual", 2.0, strike=100.0),)),
    PortfolioHolding("put", "Put", -40.0, (InstrumentLeg(T.PUT, "proxy_quote", -3.0, 2.0, 90.0),),
                     kink_policy=KinkPolicy.LEFT),
    PortfolioHolding("future", "Future", 0.0, (InstrumentLeg(T.FUTURE, "actual", -2.0, 5.0),)),
    PortfolioHolding("spread", "Spread", 8.0, (InstrumentLeg(T.CALL, "actual", 1.0, strike=95.0),
                                               InstrumentLeg(T.CALL, "actual", -1.0, strike=110.0)),
                     kink_policy=KinkPolicy.RIGHT),
    PortfolioHolding("cash", "Cash", 10.0, (InstrumentLeg(T.DELTA_1, "cash_quote", 10.0),)),
    PortfolioHolding("local", "Local", 30.0, (InstrumentLeg(T.DELTA_1, "local_quote", 1.0),)),
    PortfolioHolding("basket", "Basket", 3.0, payoff=Basket()),
]
P = PositionRole
A = AccountAssetClass
ledger = pd.DataFrame({
    "mtm": [120., 100., 15., -40., 0., 8., 10., 30., 3., -50., 25.],
    "role": [P.ASSET, P.ASSET, P.DERIVATIVE, P.DERIVATIVE, P.DERIVATIVE, P.DERIVATIVE, P.CASH,
             P.ASSET, P.OTHER, P.FINANCING, P.ASSET],
    "asset_class": [A.EQUITY, A.ALTERNATIVES, A.EQUITY, A.EQUITY, A.EQUITY, A.EQUITY, A.LIQUIDITY,
                    A.EQUITY, A.ALTERNATIVES, A.LIQUIDITY, A.FIXED_INCOME],
    "currency": ["EUR", "USD", "EUR", "USD", "EUR", "EUR", "USD", "EUR", "USD", "CHF", "GBP"],
}, index=["stock", "fund", "call", "put", "future", "spread", "cash", "local", "basket", "loan",
          "extra"])
account = PortfolioAccounting(ledger, 221.0, ReportingBasis.GROSS_ASSETS)
put('acc_summary', account.summary().to_numpy())
gross = account.gross_asset_allocation()
put('acc_gross', gross.to_numpy())
put('acc_borrow', account.allocation_with_borrowing().to_numpy())


def portfolio(accounting=None, denominator=None):
    return InstrumentPortfolio(
        holdings=tuple(holdings), underlyings=underlyings, risk_model=model, risk_date=date,
        valuation_date=date, reference_currency="USD",
        reporting_denominator=denominator if denominator else account.denominator,
        denominator_label="Gross assets", fx_rates=fx, accounting=accounting)


pa = portfolio(account)

# ---------------------------------------------------------------- primitives
spots = pd.Series([90.0, 100.0, 120.0])
for i, leg in enumerate([InstrumentLeg(T.CALL, "x", 2.0, 3.0, 100.0), InstrumentLeg(T.PUT, "x", -1.5, 1.0, 100.0),
                         InstrumentLeg(T.FUTURE, "x", 2.0, 5.0), InstrumentLeg(T.DELTA_1, "x", 3.0)]):
    put(f'leg{i + 1}_payoff', leg.get_payoff(spots, 95.0).to_numpy())
    put(f'leg{i + 1}_delta', [leg.get_quote_delta(s, k) for s in (90.0, 100.0, 120.0)
                              for k in (KinkPolicy.LEFT, KinkPolicy.RIGHT, KinkPolicy.MIDPOINT)])

x = pd.Series([0.12, -0.08, 0.03, -0.02], index=factors)
x2 = pd.Series([-0.25, 0.1, -0.05, 0.04], index=factors)
from qis.portfolio.stress._valuation import build_context
ctx = build_context(pa, pd.DataFrame([x, x2], index=["a", "b"]))
put('ctx_quotes', ctx.quotes.to_numpy())
put('ctx_fx', ctx.fx_rates.to_numpy())
put('ctx_qmap', ctx.quote_response_jacobian.to_numpy())
put('ctx_fxmap', ctx.fx_response_jacobian.to_numpy())
put('ctx_resp', ctx.response_log_shocks.to_numpy())
val = pa.evaluate(pd.DataFrame([x, x2], index=["a", "b"]))
put('val_mtm', val.mtm.to_numpy())
put('val_pnl', val.pnl.to_numpy())
put('val_audit', val.audit[["observed_mtm", "model_baseline", "basis_offset"]].to_numpy())
put('val_port_mtm', val.portfolio_mtm.to_numpy())
put('get_mtm_x', pa.get_mtm(x).to_numpy())
put('get_pnl_x2', pa.get_pnl(x2).to_numpy())
put('jac0', pa.response_jacobian().to_numpy())
put('jac_x', pa.response_jacobian(x).to_numpy())
put('jac_x2', pa.response_jacobian(x2).to_numpy())

# ---------------------------------------------------------------- scenarios
Mo, Co = ScenarioMode, ShockConvention
scen = StressScenarios(
    pd.DataFrame({"Equity": [-0.2, np.nan, -0.1, 0.1], "FX": [np.nan, np.nan, 0.05, -0.05],
                  "credit_family": [np.nan, -0.1, -0.05, 0.08]},
                 index=["eq_down", "credit", "mixed", "full"]),
    Mo.CONDITIONAL, Co.SIMPLE, scenario_modes={"mixed": Mo.INDEPENDENT})
put('scen_expanded', scen.expanded_anchors(model, date).to_numpy())
put('scen_requested', scen.resolve(model, date).to_numpy())
put('scen_independent', scen.resolve(model, date, Mo.INDEPENDENT).to_numpy())
scen_log = StressScenarios(pd.DataFrame({"credit_family": [-0.1, 0.2], "Credit EM": [np.nan, np.nan]},
                                        index=["a", "b"]), Mo.CONDITIONAL, Co.LOG)
put('scen_log', scen_log.resolve(model, date).to_numpy())

ax_eq = [-0.3, -0.15, 0.0, 0.15, 0.3]
ax_cr = [-0.1, 0.0, 0.1]
ax_fx = [-0.1, 0.1]
grids = {
    "equity": StressScenarios(pd.DataFrame({"Equity": ax_eq}, index=ax_eq), Mo.CONDITIONAL, Co.SIMPLE),
    "credit": StressScenarios(pd.DataFrame({"credit_family": ax_cr}, index=ax_cr), Mo.CONDITIONAL, Co.SIMPLE),
    "fx": StressScenarios(pd.DataFrame({"FX": ax_fx}, index=ax_fx), Mo.INDEPENDENT, Co.LOG),
}

# ---------------------------------------------------------------- history
rng = np.random.default_rng(11)
months = pd.date_range("2005-12-31", "2026-09-30", freq="ME")
hist = pd.DataFrame(0.03 * rng.standard_normal((len(months), 4)), index=months, columns=factors)
hist.loc["2005-12-31", "Equity"] = -1.0
hist.loc["2008-10-31", ["Equity", "Credit"]] = [-0.3, -0.1]
hist.loc["2020-03-31", ["Equity", "Credit"]] = [-0.2, -0.03]
hist.loc["2026-07-31", "Equity"] = 0.4
hist.loc["2026-09-30", "Equity"] = -0.5
hist.loc["2015-06-30", "Credit EM"] = np.nan
# store the input history in unsorted order (Fortran sorts it as pandas does)
perm = rng.permutation(len(months))
hshuf = hist.iloc[perm]
put('hist_dates', [(d - pd.Timestamp("1970-01-01")).days for d in hshuf.index])
put('hist_values', hshuf.to_numpy())

sel = HistoricalScenarioSelection(count=3, start_date="2006-01-01")
put('sel_rows', [list(sel.window(hist, date).index).index(d) + 1 for d in sel.select(hist, date).index])
sel_d = HistoricalScenarioSelection(factor="Credit", count=4, start_date="2010-03-15",
                                    end_date="2025-05-20", ascending=False)
w = sel_d.window(hist, date)
put('seld_months', [(d - pd.Timestamp("1970-01-01")).days for d in w.index])
put('seld_rows', [list(w.index).index(d) + 1 for d in sel_d.select(hist, date).index])

# ---------------------------------------------------------------- run A
cfg_a = StressTestConfig(confidence=0.9, historical_selection=sel)
ra = run_portfolio_stress_test(pa, scen, hist, grids, cfg_a)


def dump_result(tag, r):
    for key in r.valuations:
        put(f'{tag}_{key}_pnl', r.valuations[key].pnl.to_numpy())
        put(f'{tag}_{key}_summary', r.summaries[key].to_numpy())
        put(f'{tag}_{key}_attr', r.attribution[key].to_numpy())
    for gi, (key, g) in enumerate(r.grids.items()):
        put(f'{tag}_grid{gi + 1}_pnl', g.pnl.to_numpy())
        s = r.grid_summaries[key]
        put(f'{tag}_grid{gi + 1}_summary', s[["portfolio_mtm", "portfolio_pnl", "portfolio_return"]].to_numpy())
        if "conditional_vol_horizon" in s:
            put(f'{tag}_grid{gi + 1}_bands', s[["portfolio_return", "conditional_vol_horizon",
                "conditional_factor_vol_horizon", "residual_vol_horizon", "lower_1sigma", "upper_1sigma",
                "lower_2sigma", "upper_2sigma", "lower_bound", "upper_bound", "band_half_width"]].to_numpy())
            d = r.report_diagnostics
            put(f'{tag}_grid{gi + 1}_feuler', d["Grid conditional factor Euler"].loc[key].to_numpy())
            put(f'{tag}_grid{gi + 1}_fameuler', d["Grid conditional family Euler"].loc[key].to_numpy())
            put(f'{tag}_grid{gi + 1}_expo', d["Grid scenario response exposures"].loc[key].to_numpy())
        reg = r.report_diagnostics["Grid polynomial regressions"]
        if key in reg.index:
            put(f'{tag}_grid{gi + 1}_reg', reg.loc[key].to_numpy(dtype=float))
            put(f'{tag}_grid{gi + 1}_regbands',
                r.report_diagnostics["Grid regression confidence bands"].loc[key].to_numpy(dtype=float))
    if r.historical is not None:
        put(f'{tag}_hist_pnl', r.historical.pnl.to_numpy())
        put(f'{tag}_hist_dates', [(d - pd.Timestamp("1970-01-01")).days for d in r.historical.pnl.index])
        rk = r.historical_ranking
        put(f'{tag}_rank_dates', [(d - pd.Timestamp("1970-01-01")).days for d in rk.index])
        cols = ["portfolio_mtm", "portfolio_pnl", "portfolio_return", "selection_factor_change",
                "selection_factor_log_return", "selection_factor_simple_return"]
        put(f'{tag}_ranking', rk.reindex(columns=cols).to_numpy(dtype=float))
        cov_status = r.historical_coverage.status.map(
            {"eligible": 1, "incomplete factor vector": 2, "after valuation date": 3})
        put(f'{tag}_cov_status', cov_status.to_numpy())
        put(f'{tag}_cov_dates', [(d - pd.Timestamp("1970-01-01")).days for d in r.historical_coverage.index])
    put(f'{tag}_jac', r.response_jacobian.to_numpy())
    put(f'{tag}_rexpo', r.response_exposures.to_numpy())
    put(f'{tag}_fexpo', r.factor_exposures.to_numpy())
    put(f'{tag}_fbeta', r.factor_betas.to_numpy())
    put(f'{tag}_hfexpo', r.holding_factor_exposures.to_numpy())
    put(f'{tag}_fgexpo', r.factor_group_exposures.to_numpy())
    put(f'{tag}_risk', r.risk.to_numpy())
    put(f'{tag}_rrc', r.response_risk_contributions.to_numpy())
    put(f'{tag}_hrisk', r.holding_risk.to_numpy())
    put(f'{tag}_positions', r.positions[["observed_mtm", "model_baseline", "basis_offset"]].to_numpy())
    put(f'{tag}_legs', r.leg_terms[["spot0", "quantity", "multiplier", "strike"]].to_numpy(dtype=float))
    d = r.report_diagnostics
    put(f'{tag}_d_risk', d["Annualised portfolio risk"].to_numpy())
    put(f'{tag}_d_feuler', d["Factor Euler volatility"].to_numpy())
    put(f'{tag}_d_fameuler', d["Family Euler volatility"].euler_vol.to_numpy(dtype=float))
    put(f'{tag}_d_repbeta', d["Reported factor groups"].factor_beta.to_numpy(dtype=float))
    put(f'{tag}_d_hrep', d["Holding reported factor Euler volatility"].to_numpy())
    put(f'{tag}_d_hfeuler', d["Holding factor Euler volatility"].to_numpy())
    put(f'{tag}_d_unit', d["Unit response risk"].to_numpy())
    put(f'{tag}_d_agg', d["Loading aggregates"].to_numpy(dtype=float))
    for label in ("-10%", "+10%", "-1sigma", "+1sigma"):
        put(f'{tag}_d_cs{label}', d[f"Conditional factor shocks {label}"].to_numpy())
    put(f'{tag}_meta', [r.metadata["historical_count"], float(r.metadata["all_funded"])])
    if "accounting" in r.metadata:
        put(f'{tag}_acc', list(r.metadata["accounting"].values()))
        put(f'{tag}_covered', r.report_diagnostics["Account positions"].valuation_covered.to_numpy(dtype=float))
        put(f'{tag}_eqstress', d["requested equity after stress"].to_numpy())


dump_result('a', ra)

# ---------------------------------------------------------------- run B: no accounting, legacy history
pb = portfolio(None, 1000.0)
cfg_b = StressTestConfig(historical_count=4, horizon_years=0.25, include_conditional_comparison=False)
rb = run_portfolio_stress_test(pb, scen, hist, {"equity": grids["equity"]}, cfg_b)
dump_result('b', rb)

# ---------------------------------------------------------------- clusters
cl1 = compute_cluster_contributions(
    ra, {"ME": pd.Series([1, 1], index=["stock", "eur"]), "QE": pd.Series([2], index=["proxy"])},
    max_groups=3)
code = {"ME-1": 1, "QE-2": 2, "Unassigned modelled": -1, "Multi-cluster holdings": -2, "Other clusters": -3}


def dump_clusters(tag, c):
    put(f'{tag}_hcl', c.holdings.cluster.map(code).to_numpy())
    put(f'{tag}_order', c.summary.index.map(code).to_numpy())
    put(f'{tag}_summary', c.summary.to_numpy(dtype=float))
    put(f'{tag}_fexpo', c.factor_exposures.to_numpy())
    put(f'{tag}_risk', c.risk.to_numpy())
    put(f'{tag}_frisk', c.factor_risk.to_numpy())
    put(f'{tag}_display', c.display_groups.map(code).to_numpy())
    for i, key in enumerate(c.scenario_pnl):
        put(f'{tag}_pnl{i + 1}', c.scenario_pnl[key].to_numpy())


dump_clusters('cl1', cl1)
cl2 = compute_cluster_contributions(rb, {"ME": pd.Series([1, np.nan], index=["stock", "eur"])},
                                    max_groups=8)
code.update({"ME-1.0": 1})
dump_clusters('cl2', cl2)

# ---------------------------------------------------------------- conditional shock tables (native)
native = _conditional_shock_tables(cov, {"FX": ReturnTypes.DIFFERENCE})
put('native_m', native['Conditional model shocks -1sigma'].reindex(columns=factors).to_numpy())
put('native_p', native['Conditional model shocks +1sigma'].reindex(columns=factors).to_numpy())

# ---------------------------------------------------------------- beta intervals
fb = ra.factor_betas
bench = pd.DataFrame({"estimate": [fb.iloc[0] + 0.01, np.nan, fb.iloc[2] - 0.02, fb.iloc[3]],
                      "lower": [fb.iloc[0] - 0.1, np.nan, fb.iloc[2] - 0.2, -np.inf],
                      "upper": [fb.iloc[0] + 0.1, np.nan, fb.iloc[2] + 0.1, fb.iloc[3] + 0.3]},
                     index=factors)
cfg_i = SimpleNamespace(factor_beta_intervals=validate_beta_intervals(bench, 0.9, "WLS-HAC"),
                        beta_interval_target="benchmark", beta_interval_confidence=0.9,
                        beta_interval_label="WLS-HAC", beta_interval_kind="confidence")
tb = portfolio_beta_interval_table(ra, cfg_i)
put('int_b', tb[["production_beta", "benchmark_beta", "lower", "upper", "dollar_production_beta",
                 "dollar_benchmark_beta", "dollar_lower", "dollar_upper"]].to_numpy(dtype=float))
smap = {"approximate_conditional": 1, "Not supplied": 2, "Unbounded": 3, "weak_effective_support": 4}
put('int_b_status', tb.status.map(smap).to_numpy())
prod = pd.DataFrame({"estimate": [fb.iloc[0], fb.iloc[1], np.nan, fb.iloc[3]],
                     "lower": [fb.iloc[0] - 0.1, fb.iloc[1] + 0.01, np.nan, fb.iloc[3] - 0.05],
                     "upper": [fb.iloc[0] + 0.2, fb.iloc[1] + 0.05, np.nan, np.inf],
                     "status": [None, "weak_effective_support", None, None]}, index=factors)
cfg_p = SimpleNamespace(factor_beta_intervals=validate_beta_intervals(prod, 0.8, "Bootstrap", "production"),
                        beta_interval_target="production", beta_interval_confidence=0.8,
                        beta_interval_label="Bootstrap", beta_interval_kind="stability")
tp = portfolio_beta_interval_table(ra, cfg_p)
put('int_p', tp[["production_beta", "interval_estimate", "lower", "upper", "dollar_production_beta",
                 "dollar_interval_estimate", "dollar_lower", "dollar_upper"]].to_numpy(dtype=float))
put('int_p_status', tp.status.map(smap).to_numpy())

with open(os.path.join(out, 'stress_ref.txt'), 'w') as f:
    f.write('\n'.join(lines) + '\n')
print(f'wrote {len(lines) // 2} reference arrays')
