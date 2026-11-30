"""Figures for both papers."""
import sys, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA, DRAWS, R1, R2, OUT1, OUT2 = sys.argv[1:7]
d = pd.read_csv(DATA, index_col=0)
dr = pd.read_csv(DRAWS, index_col=0)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
EVENTS = [(1999, "VAT"), (2000, "GETFund"), (2004.6, "NHIL")]


def mark(ax, events=EVENTS):
    lo, hi = ax.get_ylim()
    for i, (x, lab) in enumerate(events):
        ax.axvline(x, color="grey", ls=":", lw=1)
        ax.text(x + 0.3, hi - (0.03 + 0.08 * (i % 2)) * (hi - lo), lab, fontsize=8, color="grey", va="top")


# ---------------- Paper 1 ----------------
fig, ax = plt.subplots(figsize=(7.5, 3.8))
ax.plot(d.index, d.DIT, color="#1f4e79", lw=2, label="Direct taxes")
ax.plot(d.index, d.IDT, color="#c0392b", lw=2, label="Indirect taxes")
ax.plot(d.index, d.TAX, color="grey", lw=1.2, ls="--", label="Total taxes")
ax.set_ylabel("% of GDP"); ax.set_xlabel("Year"); ax.legend(frameon=False, loc="upper left"); ax.grid(alpha=0.25)
mark(ax); fig.tight_layout(); fig.savefig(f"{OUT1}/fig_taxes.png", dpi=200); plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
ax = axes[0]
o = d["OBS_SSER"].astype(bool)
ax.plot(d.index, d.SSER, color="#1f4e79", lw=2)
ax.scatter(d.index[o], d.SSER[o], color="#1f4e79", s=14, zorder=3, label="Observed")
ax.scatter(d.index[~o], d.SSER[~o], facecolor="white", edgecolor="#1f4e79", s=18, zorder=3, label="Interpolated")
ax.set_title("Secondary school enrollment (% gross)", fontsize=10); ax.legend(frameon=False, fontsize=8); ax.grid(alpha=0.25); mark(ax)
ax = axes[1]
ax.plot(d.index, d.IMU, color="#2e7d32", lw=2, label="Measles")
ax.plot(d.index, d.DPT, color="#2e7d32", lw=1.2, ls="--", label="DPT")
ax.set_title("Immunization coverage (% of children 12-23 months)", fontsize=10); ax.legend(frameon=False, fontsize=8); ax.grid(alpha=0.25); mark(ax)
for a in axes: a.set_xlabel("Year")
fig.tight_layout(); fig.savefig(f"{OUT1}/fig_outcomes.png", dpi=200); plt.close(fig)


def cusum_panels(res, names, titles, path):
    if len(names) == 4:
        fig, axes = plt.subplots(2, 2, figsize=(9, 6.4)); axes = axes.ravel()
    else:
        fig, axes = plt.subplots(1, len(names), figsize=(4.5 * len(names), 3.4))
    for ax, nm, tt in zip(np.atleast_1d(axes), names, titles):
        r = res[nm]; c = np.array(r["diag"]["cusum"]); hi = np.array(r["diag"]["cusum_bound"])
        yrs = np.arange(r["years"][1] - len(c) + 1, r["years"][1] + 1)
        ax.plot(yrs, c, color="#1f4e79", lw=2, label="CUSUM")
        ax.plot(yrs, hi, color="#c0392b", ls="--", lw=1, label="5% bounds"); ax.plot(yrs, -hi, color="#c0392b", ls="--", lw=1)
        ax.axhline(0, color="grey", lw=0.6); ax.set_title(tt, fontsize=10); ax.set_xlabel("Year"); ax.grid(alpha=0.25)
    np.atleast_1d(axes)[0].legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


r1 = json.load(open(R1))
cusum_panels(r1, ["E1_SSER", "H1_IMU", "E2_SSER_GETFund2001", "H2_IMU_NHIL2005"],
             ["Education (baseline)", "Health (baseline)", "Education (GETFund split)", "Health (NHIL split)"], f"{OUT1}/fig_cusum.png")

# ---------------- Paper 2 ----------------
fig, ax = plt.subplots(figsize=(7.5, 3.8))
s = d.loc[1986:2020]
for col, lab, c in (("PIT", "Personal income tax", "#1f4e79"), ("CIT", "Corporate income tax", "#5dade2"),
                    ("GST", "General sales tax / VAT", "#c0392b"), ("TRT", "Trade taxes", "#e67e22")):
    ax.plot(s.index, s[col], lw=2, color=c, label=lab)
ax.set_ylabel("% of GDP"); ax.set_xlabel("Year"); ax.legend(frameon=False, fontsize=8, ncol=2, loc="upper left"); ax.grid(alpha=0.25)
mark(ax, [(1999, "VAT")]); fig.tight_layout(); fig.savefig(f"{OUT2}/fig_instruments.png", dpi=200); plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
ax = axes[0]
ax.plot(d.index, d.HCPC, color="#1f4e79", lw=2)
ax.set_title("Household consumption per capita (constant 2015 US$)", fontsize=10); ax.set_xlabel("Year"); ax.grid(alpha=0.25)
ax = axes[1]
g = dr.loc[1987:2016]
lo, hi, mid = g.quantile(0.025, axis=1), g.quantile(0.975, axis=1), g.mean(axis=1)
ax.fill_between(g.index, lo, hi, color="#c0392b", alpha=0.2, label="95% interval (100 SWIID draws)")
ax.plot(g.index, mid, color="#c0392b", lw=2, label="SWIID mean")
obs = d["GINI_GLSS"].dropna()
ax.scatter(obs.index, obs.values, color="black", s=18, zorder=3, label="GLSS survey Gini (WDI)")
ax.set_title("Disposable-income Gini", fontsize=10); ax.set_xlabel("Year"); ax.legend(frameon=False, fontsize=7.5); ax.grid(alpha=0.25)
fig.tight_layout(); fig.savefig(f"{OUT2}/fig_welfare_gini.png", dpi=200); plt.close(fig)

r2 = json.load(open(R2))
r2["I1_mean"] = r2["I1_GINI_agg"]["mean_series"]
cusum_panels(r2, ["W1_LHCPC", "W2_LHCPC_instr", "I1_mean"],
             ["Welfare (aggregate taxes)", "Welfare (tax instruments)", "Gini (SWIID mean)"], f"{OUT2}/fig_cusum.png")
print("figures done")
