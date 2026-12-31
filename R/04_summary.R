source("R/common.R")
source("R/report.R")

or <- read_result("odds_ratios")
prevalence <- read_result("prevalence")
equipment <- read_result("equipment_means")
differences <- read_result("equipment_differences")
interaction <- read_result("interaction_test")
interaction_terms <- read_result("interaction_term_ratios")
flow <- read_result("participant_flow")
excluded <- read_result("exclusion_reasons")
specimens <- read_result("specimen_flow_2021")
comparison <- read_result("included_excluded_characteristics")
verified <- read_result("primary_verification")

fmt_n <- function(n) formatC(n, format = "d", big.mark = ",")
fmt_or <- function(x) sprintf("%.2f (95%% CI %.2f–%.2f)", x$odds_ratio, x$ci_low, x$ci_high)
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("= %.3f", p))
lookup <- function(model_name, group = "Low", window = "2001-23") {
  row <- or[or$model == model_name & or$income == group & or$scope == window, ]
  stopifnot(nrow(row) == 1L)
  row
}
covers_one <- function(x) x$ci_low <= 1 & x$ci_high >= 1
highlight <- function(x) {
  if (covers_one(x)) "The confidence interval included 1." else
    if (x$odds_ratio > 1) "The estimated odds were higher." else "The estimated odds were lower."
}

primary <- lookup("primary")
middle <- lookup("primary", "Middle")
specificity <- lookup("specificity")
all_asthma <- lookup("all_asthma")
lower <- lookup("lower_eos")
matched <- lookup("primary_matched")
extended <- lookup("smoking_bmi")
imputed <- lookup("imputed_income")
historical <- lookup("primary", window = "2001-18")
historical_specificity <- lookup("specificity", window = "2001-18")
transition <- differences[differences$analyzer_transition, ]
before <- equipment$mean_cells_ul[equipment$cycle == transition$from_cycle]
after <- equipment$mean_cells_ul[equipment$cycle == transition$to_cycle]
equipment_text <- sprintf(
  "Mean eosinophils in adults without current asthma changed from %.1f cells/µL in %s to %.1f in %s, a difference of %+.1f (95%% CI %.1f to %.1f).",
  before, transition$from_cycle, after, transition$to_cycle, transition$difference_cells_ul,
  transition$ci_low, transition$ci_high)
if (transition$ci_excludes_zero) {
  equipment_text <- paste("**A discontinuity coincided with the analyzer change.**", equipment_text,
                          "The observed time pattern cannot establish a real change in asthma with elevated eosinophils.")
} else {
  equipment_text <- paste("**The analyzer transition check was inconclusive.**", equipment_text,
                          "The confidence interval includes zero.")
}
recent <- differences[differences$to_cycle == "2021-23", ]
equipment_text <- paste(equipment_text, sprintf(
  "Across the pandemic gap, the difference was %+.1f cells/µL (95%% CI %.1f to %.1f).",
  recent$difference_cells_ul, recent$ci_low, recent$ci_high))
select_missing <- function(scope, variable) {
  excluded[excluded$scope == scope & excluded$reason == variable, ]
}
age_compare <- comparison[comparison$characteristic == "Age, years", ]
period_age <- vapply(period_labels, function(period) {
  x <- age_compare[age_compare$period == period, ]
  sprintf("%s %.1f versus %.1f years", period, x$estimate[x$group == "Included"],
          x$estimate[x$group == "Excluded"])
}, character(1))
latest <- prevalence[prevalence$outcome == "Asthma with elevated eosinophils" &
                       prevalence$period == "2021-23", ]
latest <- latest[match(rev(income_levels), latest$income), ]
stopifnot(all(verified$matches), all(c("incomeLow:time_2yr", "incomeMiddle:time_2yr") %in%
                                      interaction_terms$term))
low_interaction <- interaction_terms[interaction_terms$scope == "2001-23" &
                                       interaction_terms$term == "incomeLow:time_2yr", ]
mid_interaction <- interaction_terms[interaction_terms$scope == "2001-23" &
                                       interaction_terms$term == "incomeMiddle:time_2yr", ]
missing_asthma <- select_missing("2001-23", "Missing asthma status")$excluded_at_step
missing_eos <- select_missing("2001-23", "Missing eosinophils")$excluded_at_step
missing_income <- select_missing("2001-23", "Missing income")$excluded_at_step
postpandemic_count <- function(status) specimens$n[match(status, specimens$status)]

lines <- c(
  "# NHANES 2001–2023 results",
  "",
  equipment_text,
  "",
  sprintf(paste0("**Primary association.** Among %s adults with complete main-model data, %s had asthma with elevated eosinophils. ",
                 "Adjusted odds ratios versus High income were %s for Low and %s for Middle. %s"),
          fmt_n(primary$n), fmt_n(primary$cases), fmt_or(primary), fmt_or(middle),
          if (covers_one(middle)) "The Middle-income interval included 1." else ""),
  "",
  sprintf(paste0("**Specificity.** Among %s adults with current asthma, %s had elevated eosinophils. ",
                 "The Low-versus-High odds ratio was %s. %s ",
                 "In the full adult cohort, the corresponding odds ratios were %s for all current asthma and %s for asthma with eosinophils below 300 cells/µL."),
          fmt_n(specificity$n), fmt_n(specificity$cases), fmt_or(specificity),
          if (covers_one(specificity)) "The asthma-only comparison did not support specificity." else
            highlight(specificity),
          fmt_or(all_asthma), fmt_or(lower)),
  "",
  sprintf(paste0("**Exploratory time interaction.** The overall income-by-time test gave p %s. ",
                 "The ratios of income odds ratios per two years were %s for Low and %s for Middle versus High. ",
                 "The intervals describe the uncertainty around income-specific changes over calendar time."),
          fmt_p(interaction$p_value[interaction$scope == "2001-23"]), fmt_or(low_interaction),
          fmt_or(mid_interaction)),
  "",
  sprintf(paste0("**Prevalence and precision.** %s of %s prevalence cells were flagged. ",
                 "In 2021–23, observed prevalence of asthma with elevated eosinophils was %s for Low, Middle, and High income, respectively."),
          fmt_n(sum(prevalence$flag)), fmt_n(nrow(prevalence)),
          paste(sprintf("%.2f%%", latest$prevalence_pct), collapse = ", ")),
  "",
  sprintf(paste0("**Sensitivity.** On the shared complete-case sample, the Low-versus-High odds ratio was %s ",
                 "before adding smoking and BMI and %s after adding them. The pooled cutoff models gave %s at 150 and %s at 500 cells/µL. ",
                 "In 2001–2018, the primary odds ratio was %s and the asthma-only odds ratio was %s. ",
                 "With missing income imputed, the primary odds ratio was %s. %s Both primary income odds ratios matched the independent calculation."),
          fmt_or(matched), fmt_or(extended), fmt_or(lookup("sensitivity_150")),
          fmt_or(lookup("sensitivity_500")), fmt_or(historical), fmt_or(historical_specificity),
          fmt_or(imputed), highlight(imputed)),
  "",
  sprintf(paste0("**Exclusions.** Sequentially, %s adults were excluded for missing asthma status, %s for missing eosinophils, and %s for missing income. ",
                 "Among adults missing eosinophils in 2021–23, %s were unexamined, %s were examined but gave no specimen, ",
                 "and %s provided a specimen but had no result. Mean age among included and excluded adults, respectively, was %s. ",
                 "The characteristics table also reports sex, race/ethnicity, education and income by period."),
          fmt_n(missing_asthma), fmt_n(missing_eos), fmt_n(missing_income),
          fmt_n(postpandemic_count("Not MEC examined")),
          fmt_n(postpandemic_count("MEC examined, no blood specimen")),
          fmt_n(postpandemic_count("Blood specimen collected, result missing")),
          paste(period_age, collapse = ", ")),
  "",
  "**Limitations.** A single blood test can misclassify eosinophil status. Asthma was self-reported, and steroid use, allergies and parasitic infections can affect blood eosinophils. The cross-sectional design supports associations only. The pandemic gap, the end of income-based oversampling and the analyzer transition limit comparisons over time. CDC cautions about combining 2021–23 with earlier cycles and interpreting trends across the interruption. [CDC analytic guidelines](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/overviewbrief.aspx?cycle=2021-2023)"
)
writeLines(lines, file.path(results_dir, "results_summary.md"))
