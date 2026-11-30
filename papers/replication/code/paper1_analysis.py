"""Paper 1: tax composition, earmarked levies and human capital in Ghana (1983-2022).

Main specification (fixed before estimation):
  outcome ~ DIT + IDT + GDPPC + GEX, ARDL with AIC lags (max 2), sample 1985-2022 (hold-back 2).
Earmarking: IDT split into pre/post regimes with a step dummy:
  education - GETFund (VAT raised from 10% to 12.5% in 2000, 2.5 points earmarked): post = 2001 onwards
  health    - NHIL (2.5% levy collected from 1 August 2004): post = 2005 onwards (first full year)
"""
import sys, json, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, sys.argv[1])
from ardl_core import Spec, select, estimate, wald_equal
from statsmodels.tsa.stattools import adfuller, zivot_andrews
from statsmodels.tsa.api import VAR
from arch.unitroot import PhillipsPerron
from scipy import stats

d = pd.read_csv(sys.argv[2], index_col=0)
OUT = sys.argv[3]
B_MAIN, B_ROB = 2000, 1000
res = {}

# ---------------- unit roots ----------------
ur = {}
for v in ["SSER", "PSER", "IMU", "DPT", "LEX", "DIT", "IDT", "GDPPC", "GEX", "NTR", "INF"]:
    x = d[v].dropna()
    a = adfuller(x.values, maxlag=4, autolag="AIC", regression="ct")
    b = adfuller(x.diff().dropna().values, maxlag=4, autolag="AIC", regression="c")
    pp_l = PhillipsPerron(x.values, trend="ct").pvalue
    pp_d = PhillipsPerron(x.diff().dropna().values, trend="c").pvalue
    za = zivot_andrews(x.values, trim=0.15, maxlag=4, regression="c", autolag="AIC")
    ur[v] = {"adf_l": float(a[0]), "adf_l_p": float(a[1]), "adf_d": float(b[0]), "adf_d_p": float(b[1]),
             "pp_l_p": float(pp_l), "pp_d_p": float(pp_d), "za": float(za[0]), "za_p": float(za[1]),
             "za_break": int(x.index[za[4]])}
res["unit_roots"] = ur


def run(name, y, X, fixed=(), ic="aic", B=B_ROB, combos=None, data=d):
    s = Spec(data, y, X, fixed=fixed, hold_back=2)
    p, q = select(s, ic=ic)
    r = estimate(s, p, q, B=B, combos=combos)
    r["name"] = name
    res[name] = r
    lr = {k: (round(v["coef"], 3), round(v["p"], 3)) for k, v in r["longrun"].items()}
    b = r["bounds"]
    bs = {k: (round(b[k]["stat"], 2), round(b[k]["p_boot"], 3)) for k in ("F_ov", "t_dep", "F_ind")} if b else None
    print(f"\n### {name}: ARDL({p},{','.join(map(str, q))}) n={r['n']} adjR2={r['adjr2']:.3f} ECT={r['ect']['coef']:.3f} (p={r['ect']['p']:.3f})")
    print("   bounds:", bs)
    print("   LR:", lr)
    sig = {k: (round(v['coef'], 3), round(v['p'], 3)) for k, v in r["levels"].items() if v["p"] < 0.1 and k != "const"}
    print("   SR/levels p<0.10:", sig)
    print("   diag:", {k: round(v, 3) for k, v in r["diag"].items() if k.endswith("_p")}, "CUSUM stable:", r["diag"]["CUSUM_stable"])
    return s, p, q, r


CORE = ["DIT", "IDT", "GDPPC", "GEX"]
# ---------------- main models ----------------
run("E1_SSER", "SSER", CORE, B=B_MAIN)
run("H1_IMU", "IMU", CORE, B=B_MAIN)

# ---------------- earmarking ----------------
def earmark(name, y, start, B=B_MAIN, ic="aic", extra_controls=("GDPPC", "GEX")):
    dd = d.copy()
    dd["D"] = (dd.index >= start).astype(float)
    dd["IDT_pre"] = dd["IDT"] * (1 - dd["D"])
    dd["IDT_post"] = dd["IDT"] * dd["D"]
    s, p, q, r = run(name, y, ["DIT", "IDT_pre", "IDT_post"] + list(extra_controls), fixed=["D"], ic=ic, B=B, data=dd)
    w = wald_equal(s, p, q, "IDT_post", "IDT_pre")
    r["earmark_test"] = w
    print(f"   LR(IDT_post) - LR(IDT_pre) = {w['diff']:.3f} (se {w['se']:.3f}, p={w['p']:.3f})")
    return r

earmark("E2_SSER_GETFund2001", "SSER", 2001)
earmark("H2_IMU_NHIL2005", "IMU", 2005)

# ---------------- robustness ----------------
run("R_E_PSER", "PSER", CORE)
run("R_H_DPT", "DPT", CORE)
run("R_H_LEX", "LEX", CORE)
run("R_E1_BIC", "SSER", CORE, ic="bic")
run("R_H1_BIC", "IMU", CORE, ic="bic")
run("R_E1_altctrl", "SSER", ["DIT", "IDT", "NTR", "INF"])
run("R_H1_altctrl", "IMU", ["DIT", "IDT", "NTR", "INF"])
earmark("R_E2_GETFund2000", "SSER", 2000, B=B_ROB)
earmark("R_H2_NHIL2004", "IMU", 2004, B=B_ROB)
earmark("R_H2_DPT_NHIL2005", "DPT", 2005, B=B_ROB)
earmark("R_E2_PSER_GETFund2001", "PSER", 2001, B=B_ROB)

# ---------------- Toda-Yamamoto causality ----------------
def toda_yamamoto(y, causes, dmax=1, maxlags=3):
    """Lag-augmented VAR (Toda & Yamamoto 1995): fit VAR(k + dmax), Wald-test the first k lags of each cause."""
    data = d[[y] + causes].dropna()
    k = max(1, int(VAR(data).select_order(maxlags=maxlags).aic))
    m = VAR(data).fit(k + dmax, trend="c")
    cov = m.cov_params()
    out = {"k": k, "dmax": dmax}
    for c in causes:
        lab = [(f"L{i}.{c}", y) for i in range(1, k + 1)]
        b = np.array([m.params.loc[a, y] for a, _ in lab])
        W = float(b @ np.linalg.pinv(cov.loc[lab, lab].values) @ b)
        out[c] = {"wald": W, "p": float(stats.chi2.sf(W, k))}
    return out

ty = {}
for y in ["SSER", "IMU"]:
    try:
        ty[y] = toda_yamamoto(y, ["DIT", "IDT"])
        print(f"\nToda-Yamamoto {y}:", ty[y])
    except Exception as e:
        ty[y] = {"error": str(e)}; print("TY error", y, e)
res["toda_yamamoto"] = ty

json.dump(res, open(OUT, "w"), indent=1)
print("\nsaved", OUT)
