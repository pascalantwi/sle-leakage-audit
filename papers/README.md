# Two papers from the thesis "Taxation and Welfare in Ghana"

| File | What it is |
|---|---|
| `paper1_overleaf.zip` | **Paper 1**: *Earmarked Levies, Tax Composition and Human Capital: Evidence from Ghana, 1983–2022*. Upload to Overleaf (New Project → Upload Project). |
| `paper1_preview.pdf` | Compiled preview of Paper 1 (17 pages) |
| `paper2_overleaf.zip` | **Paper 2**: *Taxes, Household Welfare and Inequality in Ghana: Instrument-Level Evidence and the Pitfalls of Interpolated Inequality Data* |
| `paper2_preview.pdf` | Compiled preview of Paper 2 (16 pages) |
| `replication/` | Data, code and saved results behind every number in both papers |

Authors: John Mensah (corresponding; Department of Accounting Education, USTED, Kumasi) and Eric Effah Sarkodie (USTED, Kumasi).

## Data (accessed 30 November 2026)

- **Taxes:** UNU-WIDER Government Revenue Dataset 2023, `Merged` sheet of `../UNUWIDERGRD_2023 - Gh.xlsx`. All tax variables are % of GDP: direct, indirect, total, non-tax revenue, PIT, CIT, general sales tax/VAT, excises, trade taxes.
- **Outcomes and controls:** World Bank WDI API. The raw JSON for each indicator is in `replication/data/wdi/`.
- **Inequality:** SWIID 9.92 (Solt 2020), disposable-income Gini for Ghana with its 100 posterior draws (`replication/data/swiid_gini_disp_draws.csv`). The full SWIID file (`swiid9_92.zip`, 24 MB) is at Harvard Dataverse, doi:10.7910/DVN/LM4OWF.
- **Real household consumption per capita** = WDI household consumption share of GDP (NE.CON.PRVT.ZS) × real GDP per capita (NY.GDP.PCAP.KD). The per-capita WDI series itself starts only in 2006.
- **Interpolation:** secondary enrollment for 1991–1994, 1996–1998 and 2010, and primary enrollment for 1998 and 2010, are linearly interpolated. Nothing else is.

`replication/data/paper_data.csv` is the merged dataset used by both papers. `data_notes.json` lists coverage and the filled years.

## Rerun

```bash
pip install pandas numpy scipy statsmodels arch matplotlib openpyxl
cd replication
python code/paper1_analysis.py code data/paper_data.csv data/paper1_results.json            # ~6 min
python code/paper2_analysis.py code data/paper_data.csv data/swiid_gini_disp_draws.csv data/paper2_results.json
python code/paper2_simulation.py code data/paper_data.csv data/swiid_gini_disp_draws.csv data/paper2_simulation.json 2000
mkdir -p ../out1 ../out2
python code/figures.py data/paper_data.csv data/swiid_gini_disp_draws.csv data/paper1_results.json data/paper2_results.json ../out1 ../out2
python code/tables.py  data/paper_data.csv data/paper1_results.json data/paper2_results.json data/paper2_simulation.json ../out1 ../out2
```

`code/build_data.py` rebuilds `paper_data.csv` from the GRD sheet, the WDI JSON files and the SWIID `.dta` file. Bootstrap and simulation seeds are fixed, so reruns reproduce the saved results.

## Methods in brief

- **`ardl_core.py`**
  - ARDL with AIC lag search (all regressors kept) and a common estimation sample.
  - UECM reparameterisation and delta-method long-run coefficients.
  - **Bootstrap bounds tests** for F_ov, t_dep and F_ind (McNown, Sam & Goh 2018).
  - Breusch–Godfrey, Breusch–Pagan, Jarque–Bera and RESET tests, and CUSUM.
  - Validated against `statsmodels` (coefficients agree to about 1e-11).
- **Paper 1** adds the earmarking test: indirect taxes are split before/after GETFund (2001) and NHIL (2005), with a step dummy. It also adds Toda–Yamamoto causality and Zivot–Andrews unit roots.
- **Paper 2** adds multiple imputation across the 100 SWIID draws (Rubin's rules) and a 2,000-replication Monte Carlo on interpolating the seven GLSS survey years.
