"""Generate LaTeX tables for both papers directly from the saved results."""
import sys, json, re
import numpy as np, pandas as pd

DATA, R1, R2, SIM, OUT1, OUT2 = sys.argv[1:7]
d = pd.read_csv(DATA, index_col=0)
d["LHCPC"] = np.log(d["HCPC"])
r1 = json.load(open(R1)); r2 = json.load(open(R2)); sim = json.load(open(SIM))


def star(p):
    return "^{***}" if p < 0.01 else "^{**}" if p < 0.05 else "^{*}" if p < 0.10 else ""


def _nd(v, nd):
    return nd if max(abs(v["coef"]), abs(v["se"])) >= 0.01 else 5


def cs(v, nd=3):
    return f"${v['coef']:.{_nd(v, nd)}f}{star(v['p'])}$"


def se(v, nd=3):
    return f"({v['se']:.{_nd(v, nd)}f})"


def lab(k):
    k = k.replace("IDT_pre", "IDT\\textsuperscript{pre}").replace("IDT_post", "IDT\\textsuperscript{post}")
    m = re.fullmatch(r"(.+)\(-(\d)\)", k)
    if m:
        return f"{m.group(1)}$_{{t-{m.group(2)}}}$"
    return "Constant" if k == "const" else k


def order(r):
    return f"({r['p']}, {', '.join(map(str, r['q']))})"


def table(caption, label, colspec, header, rows, note, size="\\small", fit=False):
    body = "\n".join(rows)
    tab = f"\\begin{{tabular}}{{{colspec}}}\n\\toprule\n{header} \\\\\n\\midrule\n{body}\n\\bottomrule\n\\end{{tabular}}"
    if fit:
        tab = "\\resizebox{\\linewidth}{!}{%\n" + tab + "}"
    return (f"\\begin{{table}}[!htbp]\n\\centering\n\\caption{{{caption}}}\n\\label{{{label}}}\n{size}\n"
            f"{tab}\n"
            f"\\par\\smallskip\\begin{{minipage}}{{0.95\\linewidth}}\\footnotesize {note}\\end{{minipage}}\n\\end{{table}}\n")


def desc(vars_, labels, path, label, caption):
    rows = []
    for v in vars_:
        x = d[v].dropna()
        rows.append(f"{labels[v]} & {len(x)} & {int(x.index[0])}--{int(x.index[-1])} & {x.mean():.2f} & {x.std():.2f} & {x.min():.2f} & {x.max():.2f} \\\\")
    open(path, "w").write(table(caption, label, "lrcrrrr", "Variable & $N$ & Period & Mean & SD & Min & Max", rows,
                                "Tax variables are percentages of GDP. Source: see Table 1."))


def unitroots(ur, vars_, path, label):
    rows = []
    for v in vars_:
        u = ur[v]
        name = {"LHCPC": "ln HCPC", "GINI_SWIID": "Gini (SWIID)"}.get(v, v)
        rows.append(f"{name} & {u['adf_l_p']:.3f} & {u['adf_d_p']:.3f} & {u['pp_l_p']:.3f} & {u['pp_d_p']:.3f} & {u['za']:.2f} ({u['za_p']:.3f}) & {u['za_break']} \\\\")
    note = ("Entries are p-values unless stated. ADF and PP tests in levels include an intercept and trend; in first differences an intercept. "
            "ADF lag length chosen by AIC (maximum 4). ZA: Zivot--Andrews statistic (p-value) allowing one break in the intercept; "
            "Break: estimated break year. MacKinnon (1996) p-values.")
    open(path, "w").write(table("Unit root tests", label, "lcccccc",
                                "Variable & ADF level & ADF $\\Delta$ & PP level & PP $\\Delta$ & ZA (p) & Break", rows, note))


def bounds(res, names, titles, path, label, extra_note=""):
    rows = []
    for nm, tt in zip(names, titles):
        r = res[nm]; b = r["bounds"]
        verdict = "Cointegration" if b["cointegrated_5pct"] else ("Degenerate case" if b["F_ov"]["p_boot"] < 0.05 else "No cointegration")
        rows.append(f"{tt} & ARDL{order(r)} & {b['F_ov']['stat']:.2f} [{b['F_ov']['p_boot']:.3f}] & {b['t_dep']['stat']:.2f} [{b['t_dep']['p_boot']:.3f}] & {b['F_ind']['stat']:.2f} [{b['F_ind']['p_boot']:.3f}] & {verdict} \\\\")
    note = ("Bootstrap p-values in brackets (residual bootstrap under each null, regressors fixed; McNown, Sam and Goh, 2018). "
            "$F_{ov}$: all lagged levels jointly zero; $t_{dep}$: lagged dependent variable zero; $F_{ind}$: lagged regressors jointly zero. "
            "Cointegration requires rejecting all three. Unrestricted intercept, no trend. " + extra_note)
    open(path, "w").write(table("ARDL bounds tests with bootstrap p-values", label, "llcccl",
                                "Model & Order & $F_{ov}$ & $t_{dep}$ & $F_{ind}$ & Conclusion", rows, note, size="\\footnotesize", fit=True))


def longrun(res, names, titles, keys, labels, path, label, caption, note):
    rows = []
    for k in keys:
        rows.append(f"{labels.get(k, k)} & " + " & ".join(cs(res[n]['longrun'][k]) if k in res[n]['longrun'] else "" for n in names) + " \\\\")
        rows.append(" & " + " & ".join(se(res[n]['longrun'][k]) if k in res[n]['longrun'] else "" for n in names) + " \\\\")
    rows.append("\\midrule")
    rows.append("ECT$_{t-1}$ & " + " & ".join(cs(res[n]["ect"]) for n in names) + " \\\\")
    rows.append(" & " + " & ".join(se(res[n]["ect"]) for n in names) + " \\\\")
    rows.append("ARDL order & " + " & ".join(order(res[n]) for n in names) + " \\\\")
    rows.append("Adj. $R^2$ & " + " & ".join(f"{res[n]['adjr2']:.3f}" for n in names) + " \\\\")
    rows.append("Observations & " + " & ".join(f"{res[n]['n']}" for n in names) + " \\\\")
    open(path, "w").write(table(caption, label, "l" + "c" * len(names), " & " + " & ".join(titles), rows, note))


def levels(res, names, titles, path, label, caption, note, drop_dep=False):
    keys = []
    for n in names:
        for k in res[n]["levels"]:
            if k not in keys:
                keys.append(k)
    keys = [k for k in keys if k != "const"] + ["const"]
    rows = []
    for k in keys:
        rows.append(f"{lab(k)} & " + " & ".join(cs(res[n]['levels'][k]) if k in res[n]['levels'] else "" for n in names) + " \\\\")
        rows.append(" & " + " & ".join(se(res[n]['levels'][k]) if k in res[n]['levels'] else "" for n in names) + " \\\\")
    rows.append("\\midrule")
    rows.append("Adj. $R^2$ & " + " & ".join(f"{res[n]['adjr2']:.3f}" for n in names) + " \\\\")
    open(path, "w").write(table(caption, label, "l" + "c" * len(names), " & " + " & ".join(titles), rows, note, size="\\footnotesize"))


def diag(res, names, titles, path, label):
    rows = []
    for key, nm in (("BG", "Breusch--Godfrey LM(1)"), ("BP", "Breusch--Pagan"), ("JB", "Jarque--Bera"), ("RESET", "Ramsey RESET")):
        rows.append(f"{nm} & " + " & ".join(f"{res[n]['diag'][key]:.2f} [{res[n]['diag'][key + '_p']:.3f}]" for n in names) + " \\\\")
    rows.append("CUSUM within 5\\% bounds & " + " & ".join("Yes" if res[n]["diag"]["CUSUM_stable"] else "No" for n in names) + " \\\\")
    open(path, "w").write(table("Residual diagnostics", label, "l" + "c" * len(names), "Test & " + " & ".join(titles), rows,
                                "Test statistics with p-values in brackets. Null hypotheses: no first-order serial correlation; homoskedasticity; normality; correct functional form."))


# ======================= Paper 1 =======================
L1 = {"SSER": "Secondary enrollment (\\% gross)", "PSER": "Primary enrollment (\\% gross)", "IMU": "Measles immunization (\\%)",
      "DPT": "DPT immunization (\\%)", "LEX": "Life expectancy (years)", "DIT": "Direct taxes", "IDT": "Indirect taxes",
      "TAX": "Total taxes", "GDPPC": "GDP per capita (2015 US\\$)", "GEX": "Gov. consumption (\\% GDP)", "NTR": "Non-tax revenue", "INF": "Inflation (\\%)"}
desc(list(L1), L1, f"{OUT1}/tab_desc.tex", "tab:desc", "Descriptive statistics, 1983--2022")
unitroots(r1["unit_roots"], ["SSER", "PSER", "IMU", "DPT", "LEX", "DIT", "IDT", "GDPPC", "GEX", "NTR", "INF"], f"{OUT1}/tab_ur.tex", "tab:ur")
bounds(r1, ["E1_SSER", "H1_IMU", "E2_SSER_GETFund2001", "H2_IMU_NHIL2005"],
       ["Education: baseline", "Health: baseline", "Education: GETFund split", "Health: NHIL split"], f"{OUT1}/tab_bounds.tex", "tab:bounds",
       "Split models include a step dummy (2001 onwards for GETFund, 2005 onwards for NHIL) as a fixed regressor.")
longrun(r1, ["E1_SSER", "H1_IMU"], ["Education (SSER)", "Health (IMU)"], ["DIT", "IDT", "GDPPC", "GEX", "Constant"], {},
        f"{OUT1}/tab_lr.tex", "tab:lr", "Long-run coefficients and speed of adjustment",
        "Long-run coefficients from the conditional ECM (delta-method standard errors in parentheses). ECT: coefficient on the lagged dependent variable in the ECM. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$. Sample 1985--2022.")
levels(r1, ["E1_SSER", "H1_IMU"], ["Education (SSER)", "Health (IMU)"], f"{OUT1}/tab_sr.tex", "tab:sr",
       "ARDL estimates: short-run and lagged effects",
       "OLS estimates of the ARDL in levels; lag orders selected by AIC (maximum 2), all regressors retained. Standard errors in parentheses. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.")
rows = []
for nm, tt in (("E2_SSER_GETFund2001", "Education, GETFund (2001)"), ("R_E2_GETFund2000", "Education, GETFund (2000)"), ("R_E2_PSER_GETFund2001", "Primary enrollment, GETFund (2001)"),
               ("H2_IMU_NHIL2005", "Measles, NHIL (2005)"), ("R_H2_NHIL2004", "Measles, NHIL (2004)"), ("R_H2_DPT_NHIL2005", "DPT, NHIL (2005)")):
    r = r1[nm]; lr = r["longrun"]; w = r["earmark_test"]
    rows.append(f"{tt} & {cs(lr['IDT_pre'], 2)} & {cs(lr['IDT_post'], 2)} & ${w['diff']:.2f}$ & {w['se']:.2f} & {w['p']:.3f} \\\\")
open(f"{OUT1}/tab_earmark.tex", "w").write(table("Did earmarking strengthen the indirect-tax effect? Long-run coefficients by regime", "tab:earmark", "lccccc",
    "Outcome, break year & IDT\\textsuperscript{pre} & IDT\\textsuperscript{post} & Difference & SE & p-value", rows,
    "IDT\\textsuperscript{pre} and IDT\\textsuperscript{post} are long-run coefficients of indirect taxes before and after the earmarked levy (indirect taxes interacted with regime indicators; a step dummy is included). Difference = post $-$ pre, delta-method standard error. All models also include direct taxes, GDP per capita and government consumption. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$."))
levels(r1, ["E2_SSER_GETFund2001", "H2_IMU_NHIL2005"], ["Education: GETFund split", "Health: NHIL split"], f"{OUT1}/tab_earmark_sr.tex", "tab:earmark_sr",
       "ARDL estimates of the earmarking models", "Step dummy D equals one from 2001 (GETFund) or 2005 (NHIL). Standard errors in parentheses. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.")


def dit_lags(r):
    ks = [k for k in r["levels"] if k == "DIT" or k.startswith("DIT(")]
    parts = [f"{lab(k)}: ${r['levels'][k]['coef']:.2f}{star(r['levels'][k]['p'])}$" for k in ks]
    return "; ".join(parts)


rows = []
for nm, tt in (("E1_SSER", "Secondary enrollment (baseline)"), ("R_E1_BIC", "Secondary, BIC lags"), ("R_E1_altctrl", "Secondary, controls NTR + INF"), ("R_E_PSER", "Primary enrollment"),
               ("H1_IMU", "Measles (baseline)"), ("R_H1_BIC", "Measles, BIC lags"), ("R_H1_altctrl", "Measles, controls NTR + INF"), ("R_H_DPT", "DPT immunization"), ("R_H_LEX", "Life expectancy")):
    r = r1[nm]; b = r["bounds"]
    verdict = "C" if b["cointegrated_5pct"] else ("D" if b["F_ov"]["p_boot"] < 0.05 else "N")
    rows.append(f"{tt} & {order(r)} & {dit_lags(r)} & {cs(r['longrun']['DIT'], 2)} & {cs(r['longrun']['IDT'], 2)} & {verdict} \\\\")
open(f"{OUT1}/tab_robust.tex", "w").write(table("Robustness: alternative outcomes, lag selection and controls", "tab:robust", "llp{4.1cm}ccc",
    "Specification & Order & Direct-tax coefficients (ARDL) & LR DIT & LR IDT & Bounds", rows,
    "Bounds: C = cointegration (all three bootstrap tests reject at 5\\%); D = degenerate case ($F_{ov}$ rejects but not all three); N = no cointegration. Long-run (LR) coefficients are reported for completeness and should be read with caution where the verdict is not C. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.", size="\\scriptsize"))
diag(r1, ["E1_SSER", "H1_IMU", "E2_SSER_GETFund2001", "H2_IMU_NHIL2005"], ["Educ.", "Health", "Educ. split", "Health split"], f"{OUT1}/tab_diag.tex", "tab:diag")
ty = r1["toda_yamamoto"]; rows = []
for y, tt in (("SSER", "Secondary enrollment"), ("IMU", "Measles immunization")):
    for c, ct in (("DIT", "Direct taxes"), ("IDT", "Indirect taxes")):
        rows.append(f"{ct} $\\not\\rightarrow$ {tt} & {ty[y]['k']} & {ty[y]['k'] + ty[y]['dmax']} & {ty[y][c]['wald']:.2f} & {ty[y][c]['p']:.3f} \\\\")
open(f"{OUT1}/tab_ty.tex", "w").write(table("Toda--Yamamoto Granger non-causality tests", "tab:ty", "lcccc",
    "Null hypothesis & $k$ & VAR order & Wald $\\chi^2$ & p-value", rows,
    "Three-variable VAR (outcome, direct taxes, indirect taxes) in levels; $k$ chosen by AIC (maximum 3), augmented by $d_{max}=1$; Wald test on the first $k$ lags (Toda and Yamamoto, 1995)."))

# ======================= Paper 2 =======================
L2 = {"HCPC": "Household consumption p.c. (2015 US\\$)", "GINI_SWIID": "Gini, disposable income (SWIID)", "GINI_GLSS": "Gini, GLSS survey years",
      "DIT": "Direct taxes", "IDT": "Indirect taxes", "PIT": "Personal income tax", "CIT": "Corporate income tax", "GST": "General sales tax / VAT",
      "TRT": "Trade taxes", "INF": "Inflation (\\%)", "GEX": "Gov. consumption (\\% GDP)", "GDPPC": "GDP per capita (2015 US\\$)"}
desc(list(L2), L2, f"{OUT2}/tab_desc.tex", "tab:desc", "Descriptive statistics")
unitroots(r2["unit_roots"], ["LHCPC", "GINI_SWIID", "DIT", "IDT", "PIT", "CIT", "GST", "TRT", "INF", "GEX", "GDPPC"], f"{OUT2}/tab_ur.tex", "tab:ur")
r2b = dict(r2); r2b["I1"] = r2["I1_GINI_agg"]["mean_series"]; r2b["I2"] = r2["I2_GINI_instr"]["mean_series"]
bounds(r2b, ["W1_LHCPC", "W2_LHCPC_instr", "I1", "I2", "R_I1_GLSSlinear"],
       ["Welfare: aggregate taxes", "Welfare: instruments", "Gini (SWIID mean): aggregate", "Gini (SWIID mean): instruments", "Gini (GLSS, linear interp.)"],
       f"{OUT2}/tab_bounds.tex", "tab:bounds")
longrun(r2, ["W1_LHCPC", "W2_LHCPC_instr"], ["Aggregate taxes", "Tax instruments"], ["DIT", "IDT", "PIT", "CIT", "GST", "TRT", "INF", "GEX", "Constant"], {},
        f"{OUT2}/tab_lr.tex", "tab:lr", "Household welfare: long-run coefficients (dependent variable: ln household consumption per capita)",
        "Coefficients are semi-elasticities: $100\\times\\beta$ is the percentage change in consumption per capita for a one-percentage-point increase in the tax-to-GDP ratio. Aggregate model 1985--2022; instrument model 1987--2020. Delta-method standard errors in parentheses. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.")
levels(r2, ["W1_LHCPC", "W2_LHCPC_instr"], ["Aggregate taxes", "Tax instruments"], f"{OUT2}/tab_sr.tex", "tab:sr",
       "Household welfare: ARDL estimates (short-run and lagged effects)",
       "Dependent variable ln household consumption per capita. Lag orders by AIC (maximum 2 for the aggregate model, 1 for the instrument model). Standard errors in parentheses. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.")
rows = []
for nm, tt in (("I1_GINI_agg", "Aggregate taxes"), ("I2_GINI_instr", "Tax instruments")):
    mi = r2[nm]["mi"]; ms = r2[nm]["mean_series"]
    for k in [k for k in mi["levels"] if k not in ("const",) and not k.startswith("GINI")]:
        v = mi["levels"][k]; m = ms["levels"][k]
        rows.append(f"{tt} & {lab(k)} & {cs(m)} & {se(m)} & {cs(v)} & {se(v)} & {v['frac_missing_info']:.2f} \\\\")
    v = mi["ect"]; m = ms["ect"]
    rows.append(f"{tt} & ECT$_{{t-1}}$ & {cs(m)} & {se(m)} & {cs(v)} & {se(v)} & {v['frac_missing_info']:.2f} \\\\")
    rows.append("\\midrule")
rows = rows[:-1]
open(f"{OUT2}/tab_mi.tex", "w").write(table("Inequality: single (mean) series versus multiple-imputation estimates", "tab:mi", "llccccc",
    "Model & Regressor & \\multicolumn{2}{c}{SWIID mean series} & \\multicolumn{2}{c}{100 SWIID draws (Rubin)} & FMI", rows,
    "Dependent variable: disposable-income Gini (SWIID 9.92), 1988--2016. Left: ARDL estimated once on the mean of the 100 SWIID draws. Right: the same ARDL estimated on each draw and combined with Rubin's (1987) rules. FMI: fraction of missing information, the share of total variance due to uncertainty in the Gini itself. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.", size="\\footnotesize"))
rows = []
for nm, tt in (("I1_GINI_agg", "Aggregate taxes"), ("I2_GINI_instr", "Tax instruments")):
    b = r2[nm]["mi_bounds"]
    rows.append(f"{tt} & " + " & ".join(f"{b[k]['median']:.2f} [{b[k]['p10']:.2f}, {b[k]['p90']:.2f}] & {100 * b[k]['share_reject_5pct']:.0f}\\%" for k in ("F_ov", "t_dep", "F_ind")) + " \\\\")
open(f"{OUT2}/tab_mi_bounds.tex", "w").write(table("Inequality: bounds statistics across the 100 SWIID draws", "tab:mi_bounds", "lcccccc",
    "Model & $F_{ov}$ & Reject & $t_{dep}$ & Reject & $F_{ind}$ & Reject", rows,
    "Median of each statistic across draws [10th, 90th percentiles] and share of draws exceeding the 5\\% bootstrap critical value of the mean-series model. Cointegration would require rejection on all three tests in most draws.", size="\\footnotesize"))
rows = []
for proc, tt in (("random_walk", "Random walk"), ("ar1_rho0.8", "AR(1), $\\rho=0.8$")):
    s = sim[proc]
    rows.append(f"{tt} & {s['median_F_true']:.2f} & {s['median_F_interp']:.2f} & {100 * s['reject_F_true']:.1f} & {100 * s['reject_F_interp']:.1f} & {100 * s['reject_t_true']:.1f} & {100 * s['reject_t_interp']:.1f} \\\\")
open(f"{OUT2}/tab_sim.tex", "w").write(table("Monte Carlo: spurious evidence from interpolating survey-year inequality", "tab:sim", "lcccccc",
    "True Gini process & \\multicolumn{2}{c}{Median $F_{ov}$} & \\multicolumn{2}{c}{Reject $F_{ov}$ (\\%)} & \\multicolumn{2}{c}{Reject LR DIT (\\%)} \\\\ & Annual & Interp. & Annual & Interp. & Annual & Interp.", rows,
    f"{sim['random_walk']['R']} replications per process. A true annual Gini unrelated to taxes is simulated (innovation s.d. {sim['random_walk']['sd_innov']:.2f}, the average annual change in the SWIID draws), observed only in the seven GLSS years and linearly interpolated. The ARDL(1,1,1,1) with Ghana's actual direct taxes, indirect taxes and GDP per capita (1988--2016) is estimated on the true and on the interpolated series. Rejection rates use the 5\\% critical values of the true-annual-data distribution, so the nominal rate is 5\\%."))
rows = []
for nm, tt in (("W1_LHCPC", "Baseline (AIC)"), ("R_W1_BIC", "BIC lag selection"), ("R_W1_pre2020", "Sample ends 2019"), ("R_W1_share", "Consumption share of GDP")):
    r = r2[nm]; b = r["bounds"]
    verdict = "C" if b["cointegrated_5pct"] else ("D" if b["F_ov"]["p_boot"] < 0.05 else "N")
    nd = 2 if nm == "R_W1_share" else 3
    rows.append(f"{tt} & {order(r)} & {cs(r['longrun']['DIT'], nd)} & {cs(r['longrun']['IDT'], nd)} & {cs(r['levels']['IDT'], nd)} & ${b['F_ov']['p_boot']:.3f}$ & {verdict} \\\\")
open(f"{OUT2}/tab_robust.tex", "w").write(table("Household welfare: robustness", "tab:robust", "llccccc",
    "Specification & Order & LR DIT & LR IDT & IDT$_t$ & $F_{ov}$ p & Bounds", rows,
    "Dependent variable ln household consumption per capita, except the last row (consumption share of GDP, in percentage points). IDT$_t$: contemporaneous ARDL coefficient of indirect taxes. Bounds: C, D, N as in Table~\\ref{tab:bounds}. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.", size="\\footnotesize"))
diag(r2b, ["W1_LHCPC", "W2_LHCPC_instr", "I1", "R_I1_GLSSlinear"], ["Welfare agg.", "Welfare instr.", "Gini SWIID", "Gini interp."], f"{OUT2}/tab_diag.tex", "tab:diag")
print("tables written")
