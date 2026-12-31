read_result <- function(name) utils::read.csv(file.path("results", paste0("exploratory_", name, ".csv")))
counts <- read_result("diagnosis_counts")
counts <- counts[counts$year == "Pooled", ]
primary <- read_result("primary_side_by_side")
secondary <- read_result("secondary")
tests <- read_result("heterogeneity")
check <- read_result("primary_verification")
stopifnot(all(check$match), nrow(check) == 18L)

labels <- c("Seasonal allergy", "Eczema", "Food allergy")
groups <- c("<1", "1 to <2", "2 to <4", ">=4")
fmt_ci <- function(point, lower, upper, digits = 2) {
  sprintf("%.*f (%.*f to %.*f)", digits, point, digits, lower, digits, upper)
}
fmt_group <- function(x) sub("^>=4$", "≥4", x)
fmt_count <- function(x) formatC(x, format = "d", big.mark = ",")
table <- function(columns, rows) {
  row <- function(items) paste0("| ", paste(items, collapse = " | "), " |")
  c(row(columns), row(rep("---", length(columns))), apply(rows, 1, row))
}
fmt_primary <- function(row, model, digits) {
  fmt_ci(row[[paste0("estimate_", model)]], row[[paste0("ci_low_", model)]],
         row[[paste0("ci_high_", model)]], digits)
}
primary_rows <- do.call(rbind, lapply(labels, function(condition) {
  do.call(rbind, lapply(groups, function(income) {
    rows <- primary[primary$condition == condition & primary$income == income, ]
    estimates <- lapply(c("Adjusted percent", "Difference, percentage points", "Odds ratio"),
                        function(measure) {
      x <- rows[rows$measure == measure, ]
      if (!nrow(x)) return(c("Reference", "Reference"))
      digits <- if (measure == "Odds ratio") 2 else 1
      c(fmt_primary(x, "a", digits), fmt_primary(x, "b", digits))
    })
    c(condition, fmt_group(income), unlist(estimates))
  }))
}))
count_rows <- cbind(sub("^Diagnosed ", "", counts$condition), fmt_group(counts$income),
                    apply(counts[c("diagnosed", "not_diagnosed", "refused", "dont_know",
                                   "not_ascertained", "missing")], 2, fmt_count))
select <- function(data, condition, income) {
  data[data$condition == condition & data$income == income, ]
}
eczema <- select(primary[primary$measure == "Difference, percentage points", ], "Eczema", "1 to <2")
other_eczema <- select(primary[primary$measure == "Difference, percentage points", ], "Eczema", "2 to <4")
symptoms <- secondary[secondary$analysis == "Symptoms among all eligible adults", ]
lowest <- do.call(rbind, lapply(labels, function(condition) select(symptoms, condition, "<1")))
samples <- primary[primary$measure == "Adjusted percent" & primary$income == ">=4", ]
samples <- samples[match(labels, samples$condition), ]
lines <- c(
  "# Exploratory NHIS results, 2021 and 2024",
  "",
  sprintf(paste0("Among adults reporting eczema symptoms, the Model B diagnosis percentage was %s points lower for income 1 to <2 and %s points lower for income 2 to <4 than for income ≥4. ",
                 "All seasonal- and food-allergy diagnosis odds ratio intervals included 1, as did the eczema contrast for income below 1."),
          fmt_ci(-eczema$estimate_b, -eczema$ci_high_b, -eczema$ci_low_b, 1),
          fmt_ci(-other_eczema$estimate_b, -other_eczema$ci_high_b, -other_eczema$ci_low_b, 1)),
  "",
  "## Unweighted feasibility counts",
  "",
  "These counts use adults with reported income who answered Yes to the current symptom or condition question.",
  "",
  table(c("Condition", "Income ratio", "Diagnosed", "Not diagnosed", "Refused", "Don't know",
          "Not ascertained", "Blank"), count_rows),
  "",
  "## Primary results among adults reporting symptoms or the condition",
  "",
  "Cells show estimates with 95% confidence intervals. Differences and odds ratios compare each category with income ≥4.",
  "",
  table(c("Condition", "Income ratio", "A adjusted %", "B adjusted %", "A difference, pp",
          "B difference, pp", "A odds ratio", "B odds ratio"), primary_rows),
  "",
  paste(sprintf("%s included %s adults and %s diagnoses in both models.",
                samples$condition, fmt_count(samples$n_a), fmt_count(samples$cases_a)), collapse = " "),
  "",
  "## Secondary results",
  "",
  sprintf(paste0("For income below 1 versus ≥4, the Model A odds ratios for reporting the current symptom or condition were %s for seasonal allergy, ",
                 "%s for eczema and %s for food allergy. For the population disease outcomes, the joint test found different income associations ",
                 "across the four conditions (Model A p = %.2g and Model B p = %.2g). See the secondary tables for all contrasts, including intervals that include 1."),
          fmt_ci(lowest$estimate[1], lowest$ci_low[1], lowest$ci_high[1]),
          fmt_ci(lowest$estimate[2], lowest$ci_low[2], lowest$ci_high[2]),
          fmt_ci(lowest$estimate[3], lowest$ci_low[3], lowest$ci_high[3]),
          tests$p_value[tests$model == "A"], tests$p_value[tests$model == "B"]),
  "",
  "## Verification and limitations",
  "",
  sprintf("Independent reconstruction from the public files matched all %d primary odds ratios, confidence limits, and sample and case counts.", nrow(check)),
  "",
  paste("The symptom questions name the condition. Adults without a diagnosis may answer No despite symptoms,",
        "which may understate income gaps in reported diagnosis. Symptoms and diagnoses are self-reported.",
        "The cross-sectional comparisons describe associations.")
)
writeLines(lines, "results/exploratory_results_summary.md")
