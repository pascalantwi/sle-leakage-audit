"""Paper 2: tax instruments, inequality and household welfare in Ghana.

Welfare (fixed before estimation):
  W1: ln real household consumption per capita ~ DIT + IDT + INF + GEX, ARDL (AIC, max 2 lags), 1985-2022
  W2: same outcome ~ PIT + CIT + GST + TRT + INF, ARDL (AIC, max 1 lag), 1987-2020 (instrument detail ends 2020)
Inequality (SWIID 9.92 disposable-income Gini, 1987-2016, 100 posterior draws):
  I1: Gini ~ DIT + IDT + GDPPC; I2: Gini ~ PIT + CIT + GST + GDPPC   (max 1 lag, 1988-2016)
  The lag structure is chosen on the mean series, then the model is estimated on every draw and the
  estimates are combined with Rubin's (1987) rules, so standard errors include measurement uncertainty.
"""
import sys, json, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, sys.argv[1])
from ardl_core import Spec, select, estimate, _ols
from statsmodels.tsa.stattools import adfuller, zivot_andrews
from arch.unitroot import PhillipsPerron
from scipy import stats

d = pd.read_csv(sys.argv[2], index_col=0)
draws = pd.read_csv(sys.argv[3], index_col=0)
OUT = sys.argv[4]
d["LHCPC"] = np.log(d["HCPC"])
res = {}

ur = {}
for v in ["LHCPC", "HCSH", "GINI_SWIID", "DIT", "IDT", "PIT", "CIT", "GST", "TRT", "INF", "GEX", "GDPPC"]:
    x = d[v].dropna()
    a = adfuller(x.values, maxlag=3, autolag="AIC", regression="ct")
    b = adfuller(x.diff().dropna().values, maxlag=3, autolag="AIC", regression="c")
    za = zivot_andrews(x.values, trim=0.15, maxlag=3, regression="c", autolag="AIC")
    ur[v] = {"adf_l": float(a[0]), "adf_l_p": float(a[1]), "adf_d": float(b[0]), "adf_d_p": float(b[1]),
             "pp_l_p": float(PhillipsPerron(x.values, trend="ct").pvalue), "pp_d_p": float(PhillipsPerron(x.diff().dropna().values, trend="c").pvalue),
             "za": float(za[0]), "za_p": float(za[1]), "za_break": int(x.index[za[4]]), "n": int(len(x)), "first": int(x.index[0]), "last": int(x.index[-1])}
res["unit_roots"] = ur


def show(name, r):
    b = r["bounds"]
    bs = {k: (round(b[k]["stat"], 2), round(b[k]["p_boot"], 3)) for k in ("F_ov", "t_dep", "F_ind")} if b else None
    print(f"\n### {name}: ARDL({r['p']},{','.join(map(str, r['q']))}) n={r['n']} {r['years']} adjR2={r['adjr2']:.3f} ECT={r['ect']['coef']:.3f} (p={r['ect']['p']:.3f})")
    print("   bounds:", bs)
    print("   LR:", {k: (round(v['coef'], 4), round(v['p'], 3)) for k, v in r["longrun"].items()})
    print("   levels p<0.10:", {k: (round(v['coef'], 4), round(v['p'], 3)) for k, v in r["levels"].items() if v["p"] < 0.1 and k != "const"})
    print("   diag:", {k: round(v, 3) for k, v in r["diag"].items() if k.endswith("_p")}, "CUSUM stable:", r["diag"]["CUSUM_stable"])


def run(name, y, X, data, hb, pmax, qmax, ic="aic", B=1000):
    s = Spec(data, y, X, hold_back=hb)
    p, q = select(s, pmax=pmax, qmax=qmax, ic=ic)
    r = estimate(s, p, q, B=B)
    r["name"] = name
    res[name] = r
    show(name, r)
    return s, p, q, r


# ---------------- household welfare ----------------
run("W1_LHCPC", "LHCPC", ["DIT", "IDT", "INF", "GEX"], d, hb=2, pmax=2, qmax=2, B=2000)
sub = d.loc[1986:2020]
run("W2_LHCPC_instr", "LHCPC", ["PIT", "CIT", "GST", "TRT", "INF"], sub, hb=1, pmax=1, qmax=1, B=2000)
run("R_W1_BIC", "LHCPC", ["DIT", "IDT", "INF", "GEX"], d, hb=2, pmax=2, qmax=2, ic="bic")
run("R_W1_pre2020", "LHCPC", ["DIT", "IDT", "INF", "GEX"], d.loc[:2019], hb=2, pmax=2, qmax=2)
run("R_W1_share", "HCSH", ["DIT", "IDT", "INF", "GEX"], d, hb=2, pmax=2, qmax=2)


# ---------------- inequality with SWIID draws ----------------
def rubin(est, se):
    est, se = np.asarray(est), np.asarray(se)
    m = len(est)
    qbar = est.mean()
    W = (se ** 2).mean()
    Bv = est.var(ddof=1)
    T = W + (1 + 1 / m) * Bv
    r = (1 + 1 / m) * Bv / W if W > 0 else np.inf
    df = (m - 1) * (1 + 1 / r) ** 2 if r > 0 else 1e6
    t = qbar / np.sqrt(T)
    return {"coef": float(qbar), "se": float(np.sqrt(T)), "p": float(2 * stats.t.sf(abs(t), df)),
            "within_var": float(W), "between_var": float(Bv), "frac_missing_info": float((1 + 1 / m) * Bv / T)}


def mi_model(name, X, years=(1987, 2016), hb=1):
    data = d.loc[years[0]:years[1]].copy()
    data["GINI"] = data["GINI_SWIID"]
    s = Spec(data, "GINI", X, hold_back=hb)
    p, q = select(s, pmax=1, qmax=1)
    base = estimate(s, p, q, B=1000)           # mean series, with bootstrap bounds
    cols = [c for c in draws.columns]
    per = {"levels": {}, "longrun": {}, "ect": [], "F_ov": [], "t_dep": [], "F_ind": []}
    for c in cols:
        dd = data.copy()
        dd["GINI"] = draws.loc[dd.index, c].values
        sd = Spec(dd, "GINI", X, hold_back=hb)
        r = estimate(sd, p, q, B=0)
        for k, v in r["levels"].items():
            per["levels"].setdefault(k, []).append((v["coef"], v["se"]))
        for k, v in r["longrun"].items():
            per["longrun"].setdefault(k, []).append((v["coef"], v["se"]))
        per["ect"].append((r["ect"]["coef"], r["ect"]["se"]))
        # bounds statistics on each draw (compared with the bootstrap critical values of the mean series)
        from ardl_core import _uecm_stats
        dy, U, lvl = sd.uecm(p, q)
        st, *_ = _uecm_stats(dy.values, U, f"GINI(-1)", lvl)
        for k in ("F_ov", "t_dep", "F_ind"):
            per[k].append(st[k])
    comb = {"levels": {k: rubin(*zip(*v)) for k, v in per["levels"].items()},
            "longrun": {k: rubin(*zip(*v)) for k, v in per["longrun"].items()},
            "ect": rubin(*zip(*per["ect"]))}
    bnd = {}
    for k in ("F_ov", "t_dep", "F_ind"):
        arr = np.array(per[k]); cv = base["bounds"][k]["cv5_boot"]
        share = float(np.mean(arr <= cv)) if k == "t_dep" else float(np.mean(arr >= cv))
        bnd[k] = {"median": float(np.median(arr)), "p10": float(np.quantile(arr, 0.1)), "p90": float(np.quantile(arr, 0.9)),
                  "share_reject_5pct": share, "cv5_boot_mean_series": cv}
    out = {"name": name, "X": X, "p": p, "q": list(q), "n": base["n"], "years": base["years"], "mean_series": base,
           "mi": comb, "mi_bounds": bnd, "m": len(cols)}
    res[name] = out
    show(name + " (mean series)", base)
    print("   MI long-run:", {k: (round(v['coef'], 3), round(v['se'], 3), round(v['p'], 3), round(v['frac_missing_info'], 2)) for k, v in comb["longrun"].items()})
    print("   MI levels p<0.10:", {k: (round(v['coef'], 3), round(v['p'], 3)) for k, v in comb["levels"].items() if v["p"] < 0.1 and k != "const"})
    print("   MI ECT:", {k: round(v, 3) for k, v in comb["ect"].items()})
    print("   MI bounds:", {k: (round(v['median'], 2), round(v['share_reject_5pct'], 2)) for k, v in bnd.items()})


mi_model("I1_GINI_agg", ["DIT", "IDT", "GDPPC"])
mi_model("I2_GINI_instr", ["PIT", "CIT", "GST", "GDPPC"])

# ---------------- robustness: GLSS-interpolated Gini ----------------
g = d.copy()
g["GINI_LIN"] = g["GINI_GLSS"].interpolate(method="linear", limit_area="inside")
run("R_I1_GLSSlinear", "GINI_LIN", ["DIT", "IDT", "GDPPC"], g.loc[1987:2016], hb=1, pmax=1, qmax=1)

json.dump(res, open(OUT, "w"), indent=1)
print("\nsaved", OUT)
