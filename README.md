# Trends in asthma with elevated blood eosinophils by income level among U.S. adults, NHANES 2001–2023

## Protocol amendment — December 30, 2026

Recorded before viewing any weighted results. The primary analysis adds NHANES August 2021–August 2023 as the fourth period (`2021-23`). The 2019–March 2020 sample and the corresponding pre-pandemic P files are excluded. Every model will also be repeated for 2001–2018 as a sensitivity analysis.

The ten-cycle analysis will divide `WTMEC2YR` for historical cycles and `WTPH2YR` from `CBC_L` for 2021–23 by 10. The nine-cycle sensitivity analysis will divide `WTMEC2YR` by 9. Eligibility requires a positive component weight. The time covariate is calendar midpoint centered at 2002 and expressed per two years, with midpoints 2002, 2004, …, 2018, and the protocol-specified 2022.6. An income-by-time interaction will be exploratory. The 300 cells/µL cutoff remains primary, with the 150 and 500 cells/µL cutoffs used for pooled sensitivity models.

The pandemic gap and the end of income-based oversampling limit comparisons across the 2021–23 boundary. CDC cautions about pooling 2021–23 with earlier cycles and interpreting trends across the interruption. [CDC 2021–23 analytic guidelines](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/overviewbrief.aspx?cycle=2021-2023) · [CDC weighting tutorial](https://wwwn.cdc.gov/nchs/nhanes/tutorials/weighting.aspx)

## Run the feasibility checkpoint

From the project root, install the R packages once and run the first stage.

```sh
Rscript -e 'install.packages(c("curl", "xml2", "haven"), repos = "https://cloud.r-project.org")'
Rscript R/01_feasibility.R
```

The script downloads the original CDC XPT files and their codebooks for the ten cycles to `data/cache/`. The local cache is reused on subsequent runs. A failed download, missing variable, or unexpected categorical code stops the script. [CDC 2021–23 complete blood count codebook](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/CBC_L.htm)

- `results/feasibility.csv` gives unweighted denominators and case counts by six-year period, income group and eosinophil cutoff. Counts below 30 are flagged.
- `results/participant_flow.csv` gives sequential exclusions from the pooled demographic files through eligibility and complete covariate data.
- `results/exclusion_reasons.csv` gives both overlapping counts among all adults and sequential exclusions, with 2021–23 reported separately.
- `results/codebook_audit.csv` records the source, CDC codebook entries and local XPT checksums for the variables used.

Feasibility uses adults aged 20 or older with known asthma status, eosinophil count, family income-to-poverty ratio and a positive component weight. The main and extended model eligibility rows in the flow are nested within this cohort. US-born refers to birth in the 50 states or Washington, DC.

## Final analysis plan — December 30, 2026

Approved after the four-period feasibility review and recorded before running weighted estimates or models.

- **Primary population and design.** Analyze adults aged 20 and older from 2001–2023 with known current asthma status, calculated eosinophils, known income and a positive component weight. Construct the survey design over positive-weight participants before taking analytical domains. Use masked strata and PSUs, nested PSU IDs, and the component weights and calendar midpoints defined above. Use the survey package's centered adjustment for singleton PSUs and domains.
- **Primary model and specificity.** Fit survey-weighted quasibinomial models with High income as reference and adjustment for calendar time per two years, age, sex, RIDRETH1, education, and US-born status. The primary endpoint is current asthma with eosinophils ≥300 cells/µL. The key test of specificity compares ≥300 with <300 cells/µL among adults with current asthma.
- **Secondary models.** Fit the same adjustment set for all current asthma and for asthma with eosinophils <300 cells/µL in the eligible adult cohort. Add smoking and BMI to the primary model and refit the base adjustment set on that same sample. For the exploratory income-by-time model, report a joint design-based Wald test, ratios of income odds ratios per two years with 95% CIs, and income odds ratios at the surveyed midpoints with 95% CIs. A non-significant test does not establish equal trends.
- **Sensitivity models.** Repeat all models with 2001–2018 data and nine-cycle weights. Use 150 and 500 cells/µL only in pooled regression models for each analysis window. Report sample and case counts for all models.
- **Missing income sensitivity.** Impute the three-level income group in each window for the primary endpoint. Use adults with observed asthma, eosinophils and main-model covariates and positive weights. Use 20 stochastic imputations with a fixed seed. Fit sequential logistic models for Low versus Middle/High and High versus Middle among the Middle/High group. Predictors include the primary outcome, calendar time, age, sex, race/ethnicity, education, US-born status, smoking, BMI, log survey weight, masked stratum and masked PSU. Stratum fixed effects already span calendar time, so redundant columns will be omitted from the fitted parameterization with time retained in the predictor specification. Use an explicit missing smoking level and a BMI missingness indicator with median-filled BMI as auxiliary predictors. Draw coefficients from their approximate normal distributions and draw missing income categories from the predicted probabilities. Refit the same primary survey model in every completed dataset. Pool log odds ratios and design-based variances with Rubin's rules and Barnard–Rubin degrees of freedom. This sensitivity analysis assumes income is missing at random conditional on the imputation predictors.
- **Prevalence.** Report weighted percentages with design-based logit 95% CIs, unweighted cases and relative standard errors for all current asthma, asthma with eosinophils ≥300, and asthma with eosinophils <300, by income and period. Flag fewer than 30 cases or RSE above 30%. Keep 2021–23 in the table. Omit it from the historical figure because of the pandemic gap and sampling changes.
- **Diagnostics.** Report marginal missingness and sequential exclusions, separately for 2021–23. For missing eosinophils in 2021–23, use interview/exam status and phlebotomy eligibility weights to distinguish absent specimens from missing results after specimen collection. Compare included and excluded adults by period using unweighted characteristics for all adults, including income among those with known income and counts of missing values. Include a weighted Table 1 for the analytic cohort.
- **Equipment and verification.** Estimate weighted mean eosinophils in adults without current asthma and with observed counts, regardless of income, for every cycle. Report adjacent-cycle differences and 95% CIs. Flag a discontinuity at the analyzer transition if the 2011–12 to 2013–14 contrast CI excludes zero and do not interpret the observed time pattern as a real change in that case. Recompute the primary model independently from the cached raw files and compare sample counts, case counts, odds ratios and 95% CIs.
- **Limitations.** Address a single blood test, self-reported asthma, potential effects of steroids, allergies and parasitic infections, and the cross-sectional design. Also address the pandemic gap, the end of income-based oversampling and CDC's caution about analyses spanning the gap.

## Run the approved analysis

From the project root, run these steps after reviewing the feasibility output.

```sh
Rscript -e 'install.packages(c("survey", "ggplot2", "ragg"), repos = "https://cloud.r-project.org")'
Rscript R/02_analysis.R
Rscript R/03_verify_primary.R
Rscript R/04_summary.R
```

If packages are installed in a project-local library, set `R_LIBS` to its path before running these commands. The analysis reproduces and checks the saved feasibility table before fitting models. The verification computes the primary model directly from the raw XPTs without the main cohort or estimation code. The summary reads the CSV outputs.

| Output in `results/` | Contents |
|---|---|
| `results_summary.md` | Findings and limitations |
| `prevalence.csv`, `prevalence_trend.png` | Weighted prevalence, case counts, precision flags and historical plot |
| `odds_ratios.csv`, `model_counts.csv` | Income contrasts, model definitions, people and cases for both windows |
| `interaction_test.csv`, `interaction_term_ratios.csv`, `interaction_cycle_odds_ratios.csv` | Joint interaction tests, per-two-year interaction estimates and midpoint contrasts |
| `imputed_odds_ratios.csv`, `imputation_draws.csv` | Rubin-pooled estimates and per-imputation estimates |
| `equipment_means.csv`, `equipment_differences.csv`, `equipment_check.png` | Cycle means and adjacent contrasts among adults without current asthma |
| `included_excluded_characteristics.csv`, `specimen_flow_2021.csv` | Unweighted inclusion comparison by period and specimen-status breakdown |
| `table1_weighted_characteristics.csv` | Weighted characteristics of the eligible cohort by income |
| `primary_verification.csv`, `session_info.txt` | Independent primary check and R package versions |
