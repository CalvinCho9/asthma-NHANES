# Independent raw-file reconstruction. No shared cohort or model functions.
if (!requireNamespace("survey", quietly = TRUE)) stop("Install survey first")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)

read_zip <- function(year, prefix, columns) {
  stem <- sprintf("%s%02d", prefix, year %% 100)
  path <- file.path("data", "cache", year, paste0(stem, "csv.zip"))
  member <- paste0(stem, ".csv")
  header <- names(utils::read.csv(unz(path, member), nrows = 0L))
  stopifnot(all(columns %in% header))
  types <- ifelse(header %in% columns, ifelse(header == "HHX", "character", NA), "NULL")
  result <- utils::read.csv(unz(path, member), colClasses = types)
  result[columns]
}

years <- c(2021, 2024)
condition_questions <- list("Seasonal allergy" = c("CURRESP_A", "DXRESP_A"),
                            "Eczema" = c("CURSKIN_A", "DXSKIN_A"),
                            "Food allergy" = c("CURFOOD_A", "DXFOOD_A"))
adult_columns <- c("HHX", "PSTRAT", "PPSU", "WTFA_A", "SRVY_YR", "AGEP_A", "SEX_A",
                   "HISPALLP_A", "EDUCP_A", "REGION", "NOTCOV_A", "USUALPL_A", "LASTDR_A",
                   unlist(condition_questions, use.names = FALSE))
files <- lapply(years, function(year) {
  adults <- read_zip(year, "adult", adult_columns)
  income <- read_zip(year, "adultinc", c("HHX", "IMPNUM_A", "RATCAT_A"))
  list(adults = adults, income = income)
})
formulas <- list(A = diagnosis ~ pir + age + sex + race + education + region + cycle,
                 B = diagnosis ~ pir + age + sex + race + education + region + cycle +
                   covered + usual + recent_visit)
predictors <- all.vars(formulas$B)[-1]
contrasts <- c("pir2 to <4", "pir1 to <2", "pir<1")
recode <- function(input) {
  data.frame(
    strata = input$PSTRAT, psu = input$PPSU, wt = input$WTFA_A / 2,
    cycle = factor(input$SRVY_YR),
    pir = cut(input$mi_ratio, c(0, 3, 7, 11, 14),
              labels = c("<1", "1 to <2", "2 to <4", ">=4")) |>
      stats::relevel(ref = ">=4"),
    age = replace(input$AGEP_A, input$AGEP_A > 85, NA),
    sex = factor(input$SEX_A, c(1, 2)), race = factor(input$HISPALLP_A, 1:7),
    education = factor(input$EDUCP_A, 0:10), region = factor(input$REGION, 1:4),
    covered = factor(input$NOTCOV_A, c(2, 1)), usual = factor(input$USUALPL_A, c(2, 1, 3)),
    recent_visit = as.integer(ifelse(input$LASTDR_A >= 7, NA, input$LASTDR_A == 1))
  )
}
fits <- lapply(1:10, function(i) {
  raw <- do.call(rbind, lapply(files, function(file) {
    ratios <- file$income[file$income$IMPNUM_A == i, c("HHX", "RATCAT_A")]
    names(ratios)[2] <- "mi_ratio"
    merged <- merge(file$adults, ratios, by = "HHX", sort = FALSE)
    stopifnot(nrow(merged) == nrow(file$adults))
    merged
  }))
  people <- recode(raw)
  stopifnot(!anyNA(people$pir))
  design <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~wt,
                              data = people, nest = TRUE)
  do.call(rbind, lapply(names(condition_questions), function(condition) {
    fields <- condition_questions[[condition]]
    diagnosis <- raw[[fields[2]]]
    design$variables$diagnosis <- ifelse(diagnosis %in% 1:2, as.integer(diagnosis == 1), NA)
    domain <- subset(design, raw[[fields[1]]] %in% 1 &
                       complete.cases(design$variables[c("diagnosis", predictors)]))
    do.call(rbind, lapply(names(formulas), function(model) {
      fit <- survey::svyglm(formulas[[model]], design = domain, family = quasibinomial())
      data.frame(condition = condition, model = model, income = sub("^pir", "", contrasts),
                 log_or = unname(coef(fit)[contrasts]), variance = unname(diag(vcov(fit))[contrasts]),
                 df = fit$df.residual, n = nobs(fit), cases = sum(model.response(model.frame(fit))))
    }))
  }))
})
values <- do.call(rbind, fits)
pooled <- do.call(rbind, lapply(split(values, list(values$condition, values$model, values$income)), function(x) {
  nimp <- nrow(x)
  stopifnot(nimp == 10L, length(unique(x$n)) == 1L, length(unique(x$cases)) == 1L)
  point <- mean(x$log_or)
  within <- mean(x$variance)
  between <- var(x$log_or)
  total <- within + (1 + 1 / nimp) * between
  relative <- (1 + 1 / nimp) * between / within
  complete <- min(x$df)
  imputation_df <- (nimp - 1) * (1 + 1 / relative)^2
  observed_df <- ((complete + 1) / (complete + 3)) * complete * within / (within + between)
  df <- 1 / (1 / imputation_df + 1 / observed_df)
  margin <- qt(0.975, df) * sqrt(total)
  data.frame(x[1, c("condition", "model", "income", "n", "cases")],
             estimate = exp(point), ci_low = exp(point - margin), ci_high = exp(point + margin))
}))
official <- utils::read.csv("results/exploratory_primary.csv")
official <- official[official$measure == "Odds ratio", c(names(pooled))]
comparison <- merge(pooled, official, by = c("condition", "model", "income"), suffixes = c("_raw", "_main"))
comparison$max_absolute_difference <- with(comparison, pmax(abs(estimate_raw - estimate_main),
                                                             abs(ci_low_raw - ci_low_main),
                                                             abs(ci_high_raw - ci_high_main)))
comparison$match <- with(comparison, n_raw == n_main & cases_raw == cases_main & max_absolute_difference < 1e-8)
utils::write.csv(comparison, "results/exploratory_primary_verification.csv", row.names = FALSE)
stopifnot(nrow(comparison) == 18L, all(comparison$match))
message("All 18 primary odds ratios, confidence intervals and sample counts match.")
