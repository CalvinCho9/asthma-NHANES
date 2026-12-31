# Exploratory NHIS analysis of asthma and allergic conditions by income

## Feasibility

Run from the `nhis` directory.

```sh
Rscript -e 'install.packages(c("curl", "pdftools"), repos = "https://cloud.r-project.org")'
Rscript R/01_feasibility.R
```

The script downloads or reuses cached public NHIS codebooks and Sample Adult CSVs. It screens the 2019–2025 public codebooks and verifies the questionnaire rotation against CDC's content schedule. The 2021 and 2024 samples contain all four conditions. The rotating allergy battery was absent from the other released years and is outside the 2026 questionnaire schedule. [CDC adult questionnaire content schedule](https://www.cdc.gov/nchs/data/nhis/Sample-Adult-Questionnaire.pdf) · [2021 public-use release](https://www.cdc.gov/nchs/nhis/documentation/2021-nhis.html) · [2024 public-use release](https://www.cdc.gov/nchs/nhis/documentation/2024-nhis.html)

- **Current asthma** requires a reported diagnosis and a report of still having asthma (`ASEV_A`, `ASTILL_A`).
- **Diagnosed seasonal allergy, eczema and food allergy** each require both current symptoms or condition and a reported diagnosis by a health professional. The respiratory measure covers hay fever, seasonal and year-round allergies. These definitions follow the CDC adult allergy briefs. [2021 definitions](https://www.cdc.gov/nchs/products/databriefs/db460.htm) · [2024 definitions](https://www.cdc.gov/nchs/products/databriefs/db545.htm)
- **Question skips** are handled according to the gate question. A No at the gate is a noncase. A Yes at the gate followed by a No is also a noncase. Refused, not ascertained, don't know, or a missing required answer leave that outcome missing. Counts use the known denominator for each disease.
- **Reported income only at feasibility.** `IMPINCFLG_A = 0` identifies adults with reported family income. The four poverty-ratio groups use `RATCAT_A` codes 1–3, 4–7, 8–11, and 12–14. Adults with imputed income in the main file, including some with bracket-only reports, are counted separately in the flow. No income imputations are drawn and the separate CDC imputed income files are reserved for the model stage.

| Result file | Contents |
|---|---|
| `exploratory_year_coverage.csv` | Disease question coverage in each public Sample Adult codebook |
| `exploratory_codebook_audit.csv` | Variable definitions, question universes, codebook pages, and data-to-codebook frequency checks |
| `exploratory_income_flow.csv` | Adult records and reported versus imputed income status by year |
| `exploratory_unweighted_counts.csv` | Case counts, available outcome denominators and missing outcomes by year and income group, with pooled rows |

The workflow pauses here for approval. The later exploratory models will use CDC's multiple imputations and survey design. Model A and Model B will use a common analytic sample for each disease, and a joint test will account for diseases reported by the same respondent. Estimates and changes in odds ratios will be described as associations.

## Protocol amendment — December 30, 2026

The reported-income counts were approved. Before fitting models, the exploratory primary question was changed to whether family income relative to the poverty threshold is associated with reporting a clinician diagnosis among adults who report the corresponding current symptoms or condition. This question will be evaluated separately for seasonal allergy, eczema, and food allergy if the analysis is approved after the skip-rule check.

**Step 1 finding.** The 2021 and 2024 Sample Adult codebooks agree on the skip rules. All Sample Adults are eligible for the current symptom or condition question. The respiratory diagnosis question (`DXRESP_A`) is asked only after Yes to `CURRESP_A`; the eczema diagnosis question (`DXSKIN_A`) only after Yes to `CURSKIN_A`; and the food-allergy diagnosis question (`DXFOOD_A`) only after Yes to `CURFOOD_A`. Prior diagnosis is unobserved for adults answering No to the current question. Consequently, the requested four-way table cannot distinguish diagnosis without current symptoms from neither, and the workflow stops at Step 1. The existing codebook audit gives the variable universes and page references. [2021 CDC Sample Adult codebook](https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Dataset_Documentation/NHIS/2021/Adult-codebook.pdf#page=152) · [2024 CDC Sample Adult codebook](https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Dataset_Documentation/NHIS/2024/Adult-codebook.pdf#page=140)

**Pending approval.** Among adults with an affirmative current symptom or condition response, estimate adjusted percentages and odds ratios with 95% CIs by income group, with a reference ratio of at least 4. Model A adjusts for age, sex, race/ethnicity, education, region and year. Model B adds insurance, usual place of care and a doctor visit in the past year. Secondary analyses will fit Models A and B for all four previously defined outcomes and jointly test differences in income associations while accounting for outcomes reported by the same adult. Each A/B pair will use a common sample. Use the CDC Sample Adult survey design, annual weights divided by two for the pooled years, and the CDC multiple income imputations to retain otherwise eligible adults with missing reported income. Combine estimates with Rubin's rules. Report null results and interpret estimates as associations.

## Final analysis plan — December 30, 2026

The four-way table was dropped after confirming the skip rules. The exploratory primary question is whether income is associated with reporting a diagnosis among Sample Adults who answered Yes to the corresponding current seasonal-allergy symptom, eczema symptom or food-allergy condition question. First tabulate diagnosed and not diagnosed using reported income, with refused, don't know, not ascertained and blank responses shown separately. Continue if all diagnosed and not-diagnosed cells have at least 30 adults.

Fit separate survey-weighted logistic models for each symptomatic group. Both models use the same complete covariate and outcome sample and the 10 CDC income imputations. Model A includes income (reference ≥4), age, sex, race/ethnicity, education, region and survey year. Model B adds insurance, usual place of care and time since last doctor or other health professional visit, dichotomized at one year. Report model-standardized diagnosis percentages by income using each condition's weighted analytic population, percentage-point contrasts against ≥4, and odds ratios with 95% CIs. Use Taylor linearization for predictions and contrasts, including the variance of the estimated covariate distribution. Pool percentages on the logit scale, differences on the percentage-point scale and odds ratios on the log scale with Rubin's rules and Barnard–Rubin degrees of freedom.

Secondary analyses fit Model A for reporting each current symptom or condition and Models A and B for current diagnosed seasonal allergy, eczema, food allergy and current asthma among all adults with known outcomes. Test heterogeneity of the three income coefficients across all four conditions using joint survey covariance and a multiply imputed multivariate Wald test. Use a common complete sample for the four outcomes in this joint test. Use the published masked strata and PSU identifiers and halve the annual adult weights. Independently reconstruct the primary models from the cached public files and compare all pooled income odds ratios.

Symptom questions name the condition, so adults without a diagnosis may answer No despite having symptoms. This may understate the income gap. Symptoms and diagnoses are self-reported and cross-sectional. Report null results and describe associations.

### Reproduce the final analysis

Run from the `nhis` directory after installing `curl`, `pdftools`, `survey`, and `mitools`.

```sh
Rscript R/01_feasibility.R
Rscript R/02_symptom_counts.R
Rscript R/03_analysis.R
Rscript R/04_verify_primary.R
Rscript R/05_summary.R
```

The analysis uses `AGEP_A` as years, `HISPALLP_A` for combined race and Hispanic-origin categories, and `EDUCP_A` for education. It uses `NOTCOV_A` for insurance, retains one versus multiple usual places of care in `USUALPL_A`, and uses `LASTDR_A` to identify a visit within twelve months. Observations from both years share the published strata and PSU identifiers because both years use the same survey design period. The cross-condition test uses the covariance of the income coefficients from the four regressions, estimated jointly over shared survey PSUs and combined with the D1 pooled Wald procedure. [CDC survey design and pooling guidance](https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Dataset_Documentation/NHIS/2024/srvydesc-508.pdf) · [D1 pooling procedure](https://rdrr.io/cran/mitml/man/testModels.html)

| Final result file | Contents |
|---|---|
| `exploratory_diagnosis_counts.csv` | Diagnosis responses among symptomatic adults by income and year, plus pooled counts |
| `exploratory_primary.csv` and `exploratory_primary_side_by_side.csv` | Standardized percentages, percentage-point differences and odds ratios with confidence intervals under Models A and B |
| `exploratory_secondary.csv` and `exploratory_secondary_side_by_side.csv` | All-adult symptom models and disease models with confidence intervals and A-to-B changes |
| `exploratory_heterogeneity.csv` | Pooled joint tests of income association differences across conditions |
| `exploratory_imputation_estimates.csv` | Individual estimates and variances by CDC imputation |
| `exploratory_primary_verification.csv` | Independent comparison of primary odds ratios, 95% intervals and sample counts |
| `exploratory_model_codebook_audit.csv` and `exploratory_session_info.txt` | Model covariate audit and software versions |
| `exploratory_results_summary.md` | Findings and limitations generated from the saved outputs |
