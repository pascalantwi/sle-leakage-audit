"""Build the dataset for both papers from official sources (accessed 2026-11-30).
Sources: UNU-WIDER GRD 2023 (tax ratios), World Bank WDI API, SWIID 9.92 (Solt 2020)."""
import sys, json, os
import numpy as np, pandas as pd

EXT = sys.argv[1]; OUT = sys.argv[2]
YEARS = range(1983, 2023)

def wdi(code):
    j = json.load(open(os.path.join(EXT, f"wdi_{code}.json")))
    return pd.Series({int(r["date"]): r["value"] for r in j[1]}, dtype=float).reindex(YEARS)

# --- tax ratios from the GRD 'Merged' sheet (fractions of GDP -> percent) ---
raw = pd.read_excel(os.path.join(EXT, "grd_gh.xlsx"), sheet_name="Merged", header=None)
hdr = raw.iloc[0].tolist()
g = raw[raw.iloc[:, hdr.index("ISO")] == "GHA"].copy()
g.index = g.iloc[:, hdr.index("Year")].astype(int)
g = g.reindex(YEARS)
GRD_COLS = {"TAX": 23, "DIT": 28, "IDT": 41, "NTR": 52, "PIT": 35, "CIT": 36, "GST": 45, "EXC": 47, "TRT": 48}
d = pd.DataFrame(index=pd.Index(YEARS, name="year"))
for k, j in GRD_COLS.items():
    d[k] = 100 * pd.to_numeric(g.iloc[:, j], errors="coerce")

# --- WDI ---
W = {"SSER": "SE.SEC.ENRR", "PSER": "SE.PRM.ENRR", "IMU": "SH.IMM.MEAS", "DPT": "SH.IMM.IDPT", "LEX": "SP.DYN.LE00.IN",
     "GDPPC": "NY.GDP.PCAP.KD", "GEX": "NE.CON.GOVT.ZS", "INF": "FP.CPI.TOTL.ZG", "FDI": "BX.KLT.DINV.WD.GD.ZS",
     "AG": "NV.AGR.TOTL.ZS", "OPEN": "NE.TRD.GNFS.ZS", "URB": "SP.URB.TOTL.IN.ZS", "HCSH": "NE.CON.PRVT.ZS",
     "POVH_GLSS": "SI.POV.DDAY", "GINI_GLSS": "SI.POV.GINI"}
for k, c in W.items():
    d[k] = wdi(c)
# real household consumption per capita (constant 2015 US$) = consumption share of GDP x real GDP per capita
d["HCPC"] = d["HCSH"] / 100 * d["GDPPC"]

# --- record and fill short gaps by linear interpolation (inside the observed range only) ---
filled = {}
for k in ["SSER", "PSER"]:
    miss = d[k].isna(); filled[k] = [int(y) for y in d.index[miss]]
    d[k] = d[k].interpolate(method="linear", limit_area="inside")
    d["OBS_" + k] = ~miss

# --- SWIID 9.92 Gini (disposable income): mean and 100 draws, 1987-2016 ---
s = pd.read_stata(os.path.join(EXT, "swiid", "x", "swiid9_92", "swiid9_92.dta"))
s = s[s.country == "Ghana"].copy(); s["year"] = s.year.astype(int); s = s.set_index("year").reindex(YEARS)
draws = [c for c in s.columns if c.endswith("_gini_disp") and c[1:].split("_")[0].isdigit()]
d["GINI_SWIID"] = s[draws].mean(axis=1)
s[draws].to_csv(os.path.join(OUT, "swiid_gini_disp_draws.csv"))

d.to_csv(os.path.join(OUT, "paper_data.csv"))
cov = {c: [int(d[c].first_valid_index()) if d[c].notna().any() else None, int(d[c].last_valid_index()) if d[c].notna().any() else None, int(d[c].notna().sum())] for c in d.columns if not c.startswith("OBS_")}
json.dump({"filled_by_linear_interpolation": filled, "coverage": cov, "swiid_draws": len(draws)}, open(os.path.join(OUT, "data_notes.json"), "w"), indent=1)
print(json.dumps({"filled": filled, "n_draws": len(draws)}))
for c, v in cov.items(): print(f"{c:10s} {v}")
