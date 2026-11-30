"""Monte Carlo: does linearly interpolating seven survey-year Gini values create spurious ARDL evidence?

Design. Ghana's actual tax and GDP series (1987-2016) are kept as regressors. A 'true' annual Gini is simulated
independently of them (a random walk, or a stationary AR(1)), with innovation variance matched to the year-to-year
variation in the SWIID draws. Each artificial series is then observed only in the seven GLSS years and filled by linear
interpolation, exactly as is common in applied work. The same ARDL(1,1,1,1) used for the interpolated data in the paper
is estimated on (a) the true annual series and (b) the interpolated series, and the bounds F statistic and the t-ratio of
the long-run direct-tax coefficient are recorded. Critical values come from the true-annual-data distribution, so the
rejection rate in (b) measures how often interpolation alone produces 'evidence' at a nominal 5% level.
"""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, sys.argv[1])
from ardl_core import Spec, estimate, _uecm_stats

d = pd.read_csv(sys.argv[2], index_col=0).loc[1987:2016].copy()
draws = pd.read_csv(sys.argv[3], index_col=0).loc[1987:2016]
OUT = sys.argv[4]
R = int(sys.argv[5]) if len(sys.argv) > 5 else 2000
SURVEY = [1987, 1988, 1991, 1998, 2005, 2012, 2016]
X = ["DIT", "IDT", "GDPPC"]
P, Q = 1, (1, 1, 1)
sd_innov = float(draws.diff().std().mean())          # typical annual change in a SWIID draw
rng = np.random.default_rng(2026)


def stats_for(series):
    dd = d.copy(); dd["G"] = series
    s = Spec(dd, "G", X, hold_back=1)
    dy, U, lvl = s.uecm(P, Q)
    st, *_ = _uecm_stats(dy.values, U, "G(-1)", lvl)
    r = estimate(s, P, Q, B=0)
    return st["F_ov"], r["longrun"]["DIT"]["t"]


out = {}
for process in ("random_walk", "ar1_rho0.8"):
    F_true, F_int, t_true, t_int = [], [], [], []
    for _ in range(R):
        e = rng.normal(0, sd_innov, len(d))
        g = np.empty(len(d)); g[0] = 40.0
        for t in range(1, len(d)):
            g[t] = (g[t - 1] if process == "random_walk" else 40 + 0.8 * (g[t - 1] - 40)) + e[t]
        true = pd.Series(g, index=d.index)
        obs = true.where(true.index.isin(SURVEY))
        interp = obs.interpolate(method="linear", limit_area="inside").ffill().bfill()
        a = stats_for(true.values); b = stats_for(interp.values)
        F_true.append(a[0]); t_true.append(a[1]); F_int.append(b[0]); t_int.append(b[1])
    F_true, F_int, t_true, t_int = map(np.array, (F_true, F_int, t_true, t_int))
    cvF = np.quantile(F_true, 0.95); cvt = np.quantile(np.abs(t_true), 0.95)
    out[process] = {"R": R, "sd_innov": sd_innov,
                    "cv5_F_true": float(cvF), "reject_F_true": float(np.mean(F_true > cvF)), "reject_F_interp": float(np.mean(F_int > cvF)),
                    "median_F_true": float(np.median(F_true)), "median_F_interp": float(np.median(F_int)),
                    "cv5_t_true": float(cvt), "reject_t_true": float(np.mean(np.abs(t_true) > cvt)), "reject_t_interp": float(np.mean(np.abs(t_int) > cvt)),
                    "reject_t_interp_nominal196": float(np.mean(np.abs(t_int) > 1.96)), "reject_t_true_nominal196": float(np.mean(np.abs(t_true) > 1.96))}
    print(process, {k: round(v, 3) if isinstance(v, float) else v for k, v in out[process].items()})
json.dump(out, open(OUT, "w"), indent=1)
