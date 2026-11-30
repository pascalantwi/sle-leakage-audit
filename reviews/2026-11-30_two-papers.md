# Two journal papers from the thesis (2026-11-30)

The supervisor asked for 2 papers instead of 4. The split is **human capital** and **distribution**, so each paper has its own question and contribution and avoids salami-slicing. Files are in `papers/`.

## Paper 1: Earmarked levies, tax composition and human capital (1983–2022)

**Question:** do direct and indirect taxes (% of GDP) relate to secondary enrollment and measles immunization? Did earmarking 2.5% levies to education (GETFund, 2000) and health (NHIL, collected from August 2004) strengthen the indirect-tax link?

**Findings**

- **Direct taxes and education:** direct taxes are followed by higher enrollment one year later (+3.69 points per pp of GDP, p = 0.009). This holds with primary enrollment, BIC lags and alternative controls, and Toda–Yamamoto finds direct taxes Granger-cause enrollment (p = 0.025).
- **Direct taxes and immunization:** a dynamic response (+8.03, −8.26, +4.95), with a long-run effect of 13.8 (p = 0.044). The bootstrap bounds result is a *degenerate case*, so the long-run evidence is indicative.
- **Indirect taxes:** no robust association with either outcome.
- **Earmarking:** no effect. The pre- and post-levy indirect-tax coefficients are indistinguishable in all 6 specifications (p = 0.61–0.92). This is consistent with fungibility and with Ghana's earmarked-funds cap (Act 947, 2017; Act 1088, 2022; lifted for GETFund/NHIF by Act 1132, 2025).

**Novelty**

- A literature search found no time-series test of Ghana's earmarked levies on human-capital outcomes.
- Tax composition is measured as % of GDP from the GRD. Nominal cedis are I(2).
- Small-sample bootstrap bounds tests.

## Paper 2: Taxes, household welfare and inequality

**Findings**

- **Short-run burden of indirect taxes:** a rise lowers household consumption per capita in the same year (−2.5% per pp of GDP). This is robust across BIC lags, the pre-2020 sample and the consumption-share specification.
- **Trade taxes:** −8.5% in the same year.
- **Long run:** higher DIT and IDT are associated with higher consumption, but the bounds test is significant only at 10%.
- **Inequality with measurement uncertainty:** using SWIID with 100 draws and Rubin's rules, no tax effect on the Gini. The fraction of missing information is 0.46–0.71.
- **Interpolated GLSS Gini:** gives strong cointegration (F = 16.25, p < 0.001) and a significant direct-tax effect. This is spurious.
- **Monte Carlo** (2,000 replications, Ghana's 7 GLSS years, true Gini unrelated to taxes): interpolation raises the bounds-test rejection rate from 5% to 41.5% (random walk) or 27% (AR(1)).

**Novelty versus Adu et al. (2023):**

- instrument-level taxes (PIT, CIT, VAT/sales, trade) rather than aggregates;
- an annual welfare measure through 2022 instead of an interpolated headcount;
- measurement uncertainty propagated through the estimates;
- simulation evidence on interpolation bias.

## Important changes from the thesis

- **New dataset:** rebuilt from current official sources (GRD 2023, WDI API, SWIID 9.92), so the numbers differ from the thesis.
- **Enrollment data:** the thesis enrollment series matched an older WDI vintage and no year matched the current WDI. The papers use the current WDI.
- **Immunization:** the thesis IMU variable is **measles** coverage (matches WDI SH.IMM.MEAS in 39/40 years).

## To check before submission (candidate / supervisor)

- Add author names and affiliations; agree authorship order with the supervisor.
- Choose target journals. *Suggestions only:*
  - Paper 1: *Review of Development Economics*, *Journal of African Economies*, *African Development Review*.
  - Paper 2: *Applied Economics*, *Empirical Economics*, *Journal of Economic Inequality* (ambitious).

  Check each journal's scope and formatting.
- **References:** all were confirmed by web search in this session (authors, title, venue). Full texts were not opened, so check page numbers against the publisher before submission.
- **Overlap:** the thesis should be cited, or the papers declared as derived from it, according to the university's and journals' rules on publishing from a thesis.

## Round 2: stronger discussions (supervisor/candidate request)

Both Discussion sections were rewritten with subsections and 14 new external references, each confirmed by web search (authors, title, venue):

| Theme | References added |
|---|---|
| Direct vs consumption taxes and health financing | Reeves et al. (2015, *Lancet*) |
| Fungibility of earmarked revenue | Dye & McGuire (1992); Cashin, Sparkes & Bloom (2017, WHO, includes Ghana) |
| NHIS financial sustainability | Alhassan et al. (2016, *PLoS ONE*) |
| Tax structure, informality and fiscal capacity | Gordon & Li (2009); Besley & Persson (2014) |
| Ghana's fiscal contract and tax bargaining | Prichard (2015, CUP); Aboagye & Hillbom (2020, *African Affairs*) |
| Free secondary education in Ghana | Duflo, Dupas & Kremer (2021, NBER WP) |
| Consumption-tax incidence and informality | Bachas, Gadenne & Jensen (2024, *RES*) |
| Inequality data quality, SWIID critique | Atkinson & Brandolini (2001, *JEL*); Jenkins (2015, *JEI*) |
| Spurious regression, interpolation methods | Granger & Newbold (1974); Chow & Lin (1971) |

Paper 1 now cites 44 references (19 pages) and Paper 2 cites 32 (18 pages). The literature review (Paper 1) and introduction (Paper 2) also cite the new work. Claims were tightened to match what each source says.
