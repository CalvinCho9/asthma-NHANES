source("R/02_symptom_counts.R")
source("R/analysis_data.R")
source("R/estimators.R")
if (!requireNamespace("survey", quietly = TRUE) || !requireNamespace("mitools", quietly = TRUE)) {
  stop("Install survey and mitools before running the analysis")
}
counts <- utils::read.csv("results/exploratory_diagnosis_counts.csv")
if (any(counts$below_30)) stop("Diagnosis count checkpoint: a cell is below 30.")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
cohort <- load_analysis_data()
utils::write.csv(cohort$audit, "results/exploratory_model_codebook_audit.csv", row.names = FALSE)
design <- survey::svydesign(ids = ~psu, strata = ~stratum, weights = ~weight,
                            data = cohort$data, nest = TRUE)
results <- lapply(1:10, function(i) {
  message("Fitting exploratory NHIS models for income imputation ", i, " of 10")
  design$variables$income <- ratio_group(cohort$imputations[, i])
  run_imputation(design, i)
})
draws <- do.call(rbind, lapply(results, `[[`, "rows"))
pooled <- pool_rows(draws)
primary <- pooled[pooled$analysis == "Diagnosis among symptomatic adults", ]
secondary <- pooled[pooled$analysis != "Diagnosis among symptomatic adults", ]
tests <- do.call(rbind, lapply(c("A", "B"), function(model) {
  values <- lapply(results, function(result) result$heterogeneity[[model]])
  pool_heterogeneity(values, model, sum(cohort$data$common_secondary))
}))
pair_models <- function(rows) {
  paired <- merge(rows[rows$model == "A", ], rows[rows$model == "B", ],
        by = c("analysis", "condition", "measure", "income"),
        suffixes = c("_a", "_b"), sort = FALSE)
  stopifnot(all(paired$n_a == paired$n_b), all(paired$cases_a == paired$cases_b))
  paired$change_b_minus_a <- paired$estimate_b - paired$estimate_a
  paired$or_ratio_b_over_a <- ifelse(paired$measure == "Odds ratio",
                                     paired$estimate_b / paired$estimate_a, NA_real_)
  paired
}
outputs <- list(exploratory_primary = primary, exploratory_primary_side_by_side = pair_models(primary),
                exploratory_secondary = secondary, exploratory_heterogeneity = tests,
                exploratory_secondary_side_by_side = pair_models(
                  secondary[secondary$analysis == "Disease among all eligible adults", ]),
                exploratory_imputation_estimates = draws)
for (name in names(outputs)) {
  utils::write.csv(outputs[[name]], file.path("results", paste0(name, ".csv")), row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), "results/exploratory_session_info.txt")
