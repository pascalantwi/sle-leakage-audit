"""ARDL / bounds-testing engine used for both papers.

- Lag selection: every combination of p in {1..pmax} and q_j in {0..qmax}, all regressors kept, by AIC or BIC.
- Estimation sample is fixed by a hold-back so that every candidate model uses the same observations.
- Conditional ECM (UECM) reparameterisation; regressors with q = 0 enter the levels part at x_t (EViews convention).
- Bounds tests (Pesaran, Shin & Smith 2001, case III) with bootstrap p-values in the spirit of McNown, Sam & Goh (2018):
  F_ov (all lagged levels = 0), t_dep (lagged dependent = 0) and F_ind (lagged regressors = 0), each bootstrapped
  under its own null with the regressors held fixed and residuals resampled.
- Long-run coefficients by the delta method; diagnostics; Brown-Durbin-Evans CUSUM.
"""
import itertools
import numpy as np
import pandas as pd
from scipy import stats


def _ols(y, X):
    XtX_inv = np.linalg.pinv(X.T @ X)
    b = XtX_inv @ X.T @ y
    e = y - X @ b
    n, k = X.shape
    s2 = e @ e / (n - k)
    return b, e, s2 * XtX_inv, s2


def _ic(e, n, k, kind):
    ll = -0.5 * n * (np.log(2 * np.pi) + np.log(e @ e / n) + 1)
    return -2 * ll + (2 * k if kind == "aic" else np.log(n) * k)


class Spec:
    """Holds the data and the variable roles for one ARDL model."""

    def __init__(self, data, y, X, fixed=(), hold_back=2):
        self.d = data[[y] + list(X) + list(fixed)].astype(float)
        assert not self.d.isna().any().any(), self.d.columns[self.d.isna().any()].tolist()
        self.y, self.X, self.fixed, self.hb = y, list(X), list(fixed), hold_back
        self.years = self.d.index.values[hold_back:]

    # ----- design matrices -----
    def levels(self, p, q):
        d, cols = self.d, {}
        for i in range(1, p + 1):
            cols[f"{self.y}(-{i})"] = d[self.y].shift(i)
        for x, qq in zip(self.X, q):
            for l in range(qq + 1):
                cols[x if l == 0 else f"{x}(-{l})"] = d[x].shift(l)
        for f in self.fixed:
            cols[f] = d[f]
        Z = pd.DataFrame(cols).iloc[self.hb:]
        Z.insert(0, "const", 1.0)
        return d[self.y].iloc[self.hb:], Z

    def uecm(self, p, q, ydata=None):
        d = self.d.copy()
        if ydata is not None:
            d[self.y] = ydata
        dy = d[self.y].diff()
        cols = {f"{self.y}(-1)": d[self.y].shift(1)}
        lvl = []
        for x, qq in zip(self.X, q):
            name = f"{x}(-1)" if qq > 0 else x
            cols[name] = d[x].shift(1) if qq > 0 else d[x]
            lvl.append(name)
        for i in range(1, p):
            cols[f"D({self.y}(-{i}))"] = dy.shift(i)
        for x, qq in zip(self.X, q):
            dx = d[x].diff()
            for l in range(qq):
                cols[f"D({x})" if l == 0 else f"D({x}(-{l}))"] = dx.shift(l)
        for f in self.fixed:
            cols[f] = d[f]
        Z = pd.DataFrame(cols).iloc[self.hb:]
        Z.insert(0, "const", 1.0)
        return dy.iloc[self.hb:], Z, lvl


def select(spec, pmax=2, qmax=2, ic="aic"):
    best = None
    for p in range(1, pmax + 1):
        for q in itertools.product(range(qmax + 1), repeat=len(spec.X)):
            yv, Z = spec.levels(p, q)
            b, e, V, s2 = _ols(yv.values, Z.values)
            val = _ic(e, len(yv), Z.shape[1], ic)
            if best is None or val < best[0]:
                best = (val, p, tuple(q))
    return best[1], best[2]


def _wald_F(b, V, idx):
    R = np.zeros((len(idx), len(b)))
    for r, i in enumerate(idx):
        R[r, i] = 1
    rb = R @ b
    return float(rb @ np.linalg.pinv(R @ V @ R.T) @ rb / len(idx))


def _uecm_stats(dy, Z, ycol, lvl):
    cols = list(Z.columns)
    b, e, V, s2 = _ols(dy, Z.values)
    iy = cols.index(ycol)
    ix = [cols.index(c) for c in lvl]
    return {"F_ov": _wald_F(b, V, [iy] + ix), "t_dep": float(b[iy] / np.sqrt(V[iy, iy])), "F_ind": _wald_F(b, V, ix)}, b, e, V


def bootstrap_bounds(spec, p, q, B=2000, seed=12345):
    """Bootstrap p-values for F_ov, t_dep and F_ind (McNown, Sam & Goh 2018 logic).

    For each null, the restricted conditional ECM is estimated, new series of the dependent variable are generated
    recursively from it with resampled (centred) residuals while regressors stay at their observed values, and the
    unrestricted statistics are recomputed on each artificial sample."""
    rng = np.random.default_rng(seed)
    dy, Z, lvl = spec.uecm(p, q)
    ycol = f"{spec.y}(-1)"
    obs, *_ = _uecm_stats(dy.values, Z, ycol, lvl)
    cols = list(Z.columns)
    yfull = spec.d[spec.y].values.copy()
    hb = spec.hb
    out = {}
    for test, drop in (("F_ov", [ycol] + lvl), ("t_dep", [ycol]), ("F_ind", lvl)):
        keep = [c for c in cols if c not in drop]
        br, er, _, _ = _ols(dy.values, Z[keep].values)
        er = er - er.mean()
        sims = np.empty(B)
        for s in range(B):
            ystar = yfull.copy()
            u = rng.choice(er, size=len(er), replace=True)
            for t in range(len(er)):
                ti = hb + t
                row = {}
                for c in keep:
                    if c == "const":
                        row[c] = 1.0
                    elif c == ycol:
                        row[c] = ystar[ti - 1]
                    elif c.startswith(f"D({spec.y}(-"):
                        i = int(c.split("(-")[1].split(")")[0])
                        row[c] = ystar[ti - i] - ystar[ti - i - 1]
                    else:
                        row[c] = Z[c].values[t]
                dyt = sum(br[j] * row[c] for j, c in enumerate(keep)) + u[t]
                ystar[ti] = ystar[ti - 1] + dyt
            dys, Zs, _ = spec.uecm(p, q, ydata=ystar)
            st, *_ = _uecm_stats(dys.values, Zs, ycol, lvl)
            sims[s] = st[test]
        if test == "t_dep":
            pval = float(np.mean(sims <= obs[test]))
        else:
            pval = float(np.mean(sims >= obs[test]))
        crit = (np.quantile(sims, 0.05) if test == "t_dep" else np.quantile(sims, 0.95))
        out[test] = {"stat": obs[test], "p_boot": pval, "cv5_boot": float(crit)}
    out["cointegrated_5pct"] = all(out[t]["p_boot"] < 0.05 for t in ("F_ov", "t_dep", "F_ind"))
    return out


def cusum(Xm, yv, a=0.948):
    n, k = Xm.shape
    w = []
    for t in range(k, n):
        Xt, yt = Xm[:t], yv[:t]
        Xi = np.linalg.pinv(Xt.T @ Xt)
        b = Xi @ Xt.T @ yt
        x = Xm[t]
        w.append((yv[t] - x @ b) / np.sqrt(1 + x @ Xi @ x))
    w = np.array(w)
    W = np.cumsum(w) / w.std(ddof=1)
    m = n - k
    r = np.arange(1, m + 1)
    hi = a * (np.sqrt(m) + 2 * r / np.sqrt(m))
    return W, hi


def diagnostics(yv, Z):
    X = Z.values
    y = yv.values
    b, e, V, s2 = _ols(y, X)
    n, k = X.shape
    # Breusch-Godfrey LM(1): n*R2 of e on X and e(-1)
    el = np.r_[0.0, e[:-1]]
    Xa = np.column_stack([X, el])
    ba, ea, _, _ = _ols(e, Xa)
    r2 = 1 - ea @ ea / ((e - e.mean()) @ (e - e.mean()))
    bg = n * r2
    # Breusch-Pagan (Koenker): n*R2 of e^2 on X
    e2 = e ** 2
    bb, eb, _, _ = _ols(e2, X)
    r2b = 1 - eb @ eb / ((e2 - e2.mean()) @ (e2 - e2.mean()))
    bp = n * r2b
    # Jarque-Bera
    sk = stats.skew(e)
    ku = stats.kurtosis(e, fisher=False)
    jb = n / 6 * (sk ** 2 + (ku - 3) ** 2 / 4)
    # Ramsey RESET (squared fitted values)
    f = X @ b
    Xr = np.column_stack([X, f ** 2])
    br, er, Vr, _ = _ols(y, Xr)
    reset_F = (e @ e - er @ er) / (er @ er / (n - k - 1))
    W, hi = cusum(X, y)
    return {"BG": float(bg), "BG_p": float(stats.chi2.sf(bg, 1)),
            "BP": float(bp), "BP_df": int(k - 1), "BP_p": float(stats.chi2.sf(bp, k - 1)),
            "JB": float(jb), "JB_p": float(stats.chi2.sf(jb, 2)),
            "RESET": float(reset_F), "RESET_p": float(stats.f.sf(reset_F, 1, n - k - 1)),
            "CUSUM_stable": bool(np.all(np.abs(W) <= hi)), "cusum": W.tolist(), "cusum_bound": hi.tolist()}


def estimate(spec, p, q, B=2000, seed=12345, combos=None):
    """Full set of results for one ARDL(p, q) model.

    combos: dict name -> list of regressor names whose long-run coefficients are summed (e.g. regime totals)."""
    yv, Z = spec.levels(p, q)
    b, e, V, s2 = _ols(yv.values, Z.values)
    n, k = Z.shape
    se = np.sqrt(np.diag(V))
    tval = b / se
    pv = 2 * stats.t.sf(np.abs(tval), n - k)
    tss = (yv.values - yv.values.mean()) @ (yv.values - yv.values.mean())
    r2 = 1 - e @ e / tss
    adj = 1 - (1 - r2) * (n - 1) / (n - k)
    levels = {c: {"coef": float(b[i]), "se": float(se[i]), "t": float(tval[i]), "p": float(pv[i])} for i, c in enumerate(Z.columns)}

    dy, U, lvl = spec.uecm(p, q)
    bu, eu, Vu, _ = _ols(dy.values, U.values)
    assert np.allclose(eu, e, atol=1e-6 * (1 + np.abs(e).max())), "UECM must reparameterise the ARDL"
    cols = list(U.columns)
    iy = cols.index(f"{spec.y}(-1)")
    lam0 = bu[iy]
    dfu = len(dy) - U.shape[1]

    def lr(names):
        idx = [cols.index(c) for c in names]
        val = -sum(bu[i] for i in idx) / lam0
        g = np.zeros(len(bu))
        for i in idx:
            g[i] = -1 / lam0
        g[iy] = sum(bu[i] for i in idx) / lam0 ** 2
        s = float(np.sqrt(g @ Vu @ g))
        tt = val / s
        return {"coef": float(val), "se": s, "t": float(tt), "p": float(2 * stats.t.sf(abs(tt), dfu))}

    longrun = {x: lr([c]) for x, c in zip(spec.X, lvl)}
    longrun["Constant"] = lr(["const"])
    for name, xs in (combos or {}).items():
        longrun[name] = lr([lvl[spec.X.index(x)] for x in xs])
    ect = {"coef": float(lam0), "se": float(np.sqrt(Vu[iy, iy])), "t": float(lam0 / np.sqrt(Vu[iy, iy])),
           "p": float(2 * stats.t.sf(abs(lam0 / np.sqrt(Vu[iy, iy])), dfu))}
    shortrun = {c: {"coef": float(bu[i]), "se": float(np.sqrt(Vu[i, i])), "p": float(2 * stats.t.sf(abs(bu[i] / np.sqrt(Vu[i, i])), dfu))}
                for i, c in enumerate(cols) if c.startswith("D(")}
    boot = bootstrap_bounds(spec, p, q, B=B, seed=seed) if B else None
    return {"y": spec.y, "X": spec.X, "fixed": spec.fixed, "p": p, "q": list(q), "n": int(n), "k_params": int(k),
            "years": [int(spec.years[0]), int(spec.years[-1])], "r2": float(r2), "adjr2": float(adj),
            "levels": levels, "longrun": longrun, "ect": ect, "shortrun": shortrun, "bounds": boot,
            "diag": diagnostics(yv, Z)}


def wald_equal(res_spec, p, q, a, b_):
    """t-test that the long-run coefficients of regressors a and b_ are equal (delta method)."""
    dy, U, lvl = res_spec.uecm(p, q)
    bu, eu, Vu, _ = _ols(dy.values, U.values)
    cols = list(U.columns)
    iy = cols.index(f"{res_spec.y}(-1)")
    ia = cols.index(lvl[res_spec.X.index(a)])
    ib = cols.index(lvl[res_spec.X.index(b_)])
    lam0 = bu[iy]
    val = -(bu[ia] - bu[ib]) / lam0
    g = np.zeros(len(bu))
    g[ia] = -1 / lam0
    g[ib] = 1 / lam0
    g[iy] = (bu[ia] - bu[ib]) / lam0 ** 2
    s = float(np.sqrt(g @ Vu @ g))
    dfu = len(dy) - U.shape[1]
    return {"diff": float(val), "se": s, "p": float(2 * stats.t.sf(abs(val / s), dfu))}
