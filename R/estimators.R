outcomes <- c(asthma = "All current asthma",
              eos_high_300 = "Asthma with elevated eosinophils",
              eos_low_300 = "Asthma with eosinophils below 300")

prevalence_table <- function(design) {
  groups <- expand.grid(income = income_levels, period = period_labels, outcome = names(outcomes),
                        stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(groups)), function(i) {
    group <- groups[i, ]
    domain <- subset(design, income == group$income & period == group$period)
    variable <- group$outcome
    outcome <- stats::reformulate(variable)
    cases <- sum(domain$variables[[variable]])
    df <- survey::degf(domain)
    estimate <- survey::svymean(outcome, domain)
    proportion <- unname(coef(estimate))
    se <- unname(survey::SE(estimate))
    ci <- stats::confint(survey::svyciprop(outcome, domain, method = "logit", df = df))
    rse <- 100 * se / proportion
    data.frame(period = group$period, income = group$income, outcome = outcomes[[variable]],
               n = nrow(domain$variables), cases = cases, prevalence_pct = 100 * proportion,
               ci_low_pct = 100 * ci[1], ci_high_pct = 100 * ci[2], se_pct = 100 * se,
               rse_pct = rse, design_df = df, fewer_than_30 = cases < 30L,
               rse_over_30 = rse > 30, flag = cases < 30L | rse > 30)
  })
  do.call(rbind, rows)
}

characteristics <- function(data, group, weighting, design = NULL) {
  continuous <- c(age = "Age, years", bmi = "BMI, kg/m²", eos = "Eosinophils, cells/µL")
  categorical <- c(sex = "Sex", race = "Race/ethnicity", education = "Education",
                   us_born = "Birthplace", smoking = "Smoking", asthma = "Current asthma")
  make_row <- function(characteristic, level, measure, denominator, count, estimate) {
    data.frame(group = group, weighting = weighting, characteristic = characteristic,
               level = level, measure = measure, n = denominator,
               unweighted_count = count, estimate = estimate)
  }
  rows <- lapply(names(continuous), function(variable) {
    available <- !is.na(data[[variable]])
    estimate <- if (is.null(design)) mean(data[[variable]][available]) else {
      unname(coef(survey::svymean(stats::reformulate(variable), subset(design, available))))
    }
    rbind(make_row(continuous[[variable]], "", "Mean among observed", sum(available),
                   NA_integer_, estimate),
          make_row(continuous[[variable]], "Missing", "Percent", nrow(data), sum(!available),
                   weighted_percentage(!available, design)))
  })
  for (variable in names(categorical)) {
    values <- data[[variable]]
    if (variable == "asthma") values <- factor(values, 0:1, c("No", "Yes"))
    levels <- c(levels(values), "Missing")
    values <- as.character(values)
    values[is.na(values)] <- "Missing"
    for (level in levels) {
      indicator <- values == level
      rows[[length(rows) + 1L]] <- make_row(categorical[[variable]], level, "Percent",
                                           nrow(data), sum(indicator),
                                           weighted_percentage(indicator, design))
    }
  }
  do.call(rbind, rows)
}

weighted_percentage <- function(indicator, design) {
  if (is.null(design)) return(100 * mean(indicator))
  design$variables$characteristic_indicator <- as.numeric(indicator)
  100 * unname(coef(survey::svymean(~characteristic_indicator, design)))
}

comparison_table <- function(data) {
  variables <- c(sex = "Sex", race = "Race/ethnicity", education = "Education", income = "Income")
  groups <- expand.grid(period = period_labels, group = c("Included", "Excluded"),
                        stringsAsFactors = FALSE)
  do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
    group <- groups[i, ]
    selected <- data[data$adult & data$period == group$period &
                       ((data$eligible & data$positive_weight) == (group$group == "Included")), ]
    n <- nrow(selected)
    rows <- lapply(names(variables), function(variable) {
      values <- selected[[variable]]
      known <- sum(!is.na(values))
      counts <- as.integer(table(values))
      data.frame(characteristic = variables[[variable]], level = c(levels(values), "Missing"),
                 measure = c(rep("Percent among known", length(counts)), "Percent of all"),
                 denominator = c(rep(known, length(counts)), n),
                 count = c(counts, n - known),
                 estimate = 100 * c(counts / known, (n - known) / n))
    })
    age <- data.frame(characteristic = "Age, years", level = "", measure = "Mean",
                      denominator = n, count = NA_integer_, estimate = mean(selected$age))
    cbind(group, n = n, rbind(age, do.call(rbind, rows)))
  }))
}

make_design <- function(data, pooling_years) {
  frame <- data[data$year %in% pooling_years & data$positive_weight, ]
  frame$weight <- frame$cycle_weight / length(pooling_years)
  survey::svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~weight,
                    data = frame, nest = TRUE)
}

main_adjustment <- c("time_2yr", "age", "sex", "race", "education", "us_born")
primary_formula <- reformulate(c("income", main_adjustment), "eos_high_300")

fit_models <- function(eligible, scope) {
  main <- subset(eligible, main_complete)
  second <- subset(eligible, second_complete)
  asthma_only <- subset(main, asthma == 1)
  main_terms <- c("income", main_adjustment)
  formulas <- list(
    primary = primary_formula,
    specificity = primary_formula,
    all_asthma = reformulate(main_terms, "asthma"),
    lower_eos = reformulate(main_terms, "eos_low_300"),
    primary_matched = primary_formula,
    smoking_bmi = reformulate(c(main_terms, "smoking", "bmi"), "eos_high_300"),
    sensitivity_150 = reformulate(main_terms, "eos_high_150"),
    sensitivity_500 = reformulate(main_terms, "eos_high_500"),
    interaction = reformulate(c("income * time_2yr", main_adjustment[-1]), "eos_high_300")
  )
  samples <- list(primary = main, primary_matched = second, smoking_bmi = second,
                  lower_eos = main, all_asthma = main, specificity = asthma_only, sensitivity_150 = main,
                  sensitivity_500 = main, interaction = main)
  fits <- lapply(names(formulas), function(model) {
    fit <- survey::svyglm(formulas[[model]], design = samples[[model]],
                         family = stats::quasibinomial(), na.action = stats::na.fail)
    if (!fit$converged || anyNA(coef(fit)) || fit$df.residual <= 0) {
      stop("Model did not converge with estimable coefficients and positive residual df: ", model)
    }
    fit
  })
  names(fits) <- names(formulas)
  labels <- c(primary = "Primary ≥300",
              primary_matched = "Primary ≥300 on smoking + BMI sample",
              smoking_bmi = "≥300, additionally adjusted for smoking and BMI",
              lower_eos = "Asthma with eosinophils <300",
              all_asthma = "All current asthma",
              specificity = "Among adults with asthma, ≥300 vs <300",
              sensitivity_150 = "Sensitivity ≥150, pooled",
              sensitivity_500 = "Sensitivity ≥500, pooled",
              interaction = "Exploratory income × calendar time interaction")
  model_counts <- do.call(rbind, lapply(names(fits), function(model) {
    fit <- fits[[model]]
    sample <- samples[[model]]$variables
    outcome <- all.vars(formulas[[model]])[1]
    n <- nrow(sample)
    cases <- sum(sample[[outcome]])
    stopifnot(n == stats::nobs(fit), cases == sum(stats::model.response(stats::model.frame(fit))))
    data.frame(model = model, description = labels[[model]], n = n, cases = cases,
               noncases = n - cases, residual_df = fit$df.residual,
               formula = paste(deparse(formulas[[model]]), collapse = " "))
  }))
  ratios <- do.call(rbind, lapply(setdiff(names(fits), "interaction"), function(model) {
    do.call(rbind, lapply(income_levels[-1], function(income) {
      fit <- fits[[model]]
      comparison <- setNames(1, paste0("income", income))
      cbind(model_counts[model_counts$model == model, 1:5],
            income = income, reference = "High", odds_ratio(fit, comparison))
    }))
  }))
  interaction <- fits$interaction
  test <- survey::regTermTest(interaction, ~income:time_2yr, method = "Wald")
  overall <- data.frame(model = "interaction", f_statistic = unname(test$Ftest),
                        numerator_df = test$df, denominator_df = test$ddf,
                        p_value = unname(test$p))
  surveyed_times <- unique(eligible$variables[c("cycle", "midpoint", "time_2yr")])
  cycle_ratios <- do.call(rbind, lapply(seq_len(nrow(surveyed_times)), function(i) {
    time <- surveyed_times[i, ]
    do.call(rbind, lapply(income_levels[-1], function(income) {
      main_term <- paste0("income", income)
      contrast <- setNames(c(1, time$time_2yr), c(main_term, paste0(main_term, ":time_2yr")))
      data.frame(cycle = time$cycle, midpoint = time$midpoint, income = income, reference = "High",
                 odds_ratio(interaction, contrast))
    }))
  }))
  interaction_terms <- do.call(rbind, lapply(grep(":", names(coef(interaction)), value = TRUE),
                                            function(term) {
    data.frame(term = term, odds_ratio(interaction, setNames(1, term)))
  }))
  outputs <- list(odds_ratios = ratios, model_counts = model_counts, interaction_test = overall,
                  interaction_cycle_odds_ratios = cycle_ratios, interaction_term_ratios = interaction_terms)
  lapply(outputs, function(x) cbind(scope = scope, x))
}

odds_ratio <- function(fit, contrast) {
  coefficients <- coef(fit)
  if (!all(names(contrast) %in% names(coefficients))) stop("Unknown model contrast")
  index <- names(contrast)
  estimate <- sum(contrast * coefficients[index])
  se <- sqrt(drop(crossprod(contrast, vcov(fit)[index, index, drop = FALSE] %*% contrast)))
  critical <- stats::qt(0.975, fit$df.residual)
  data.frame(odds_ratio = exp(estimate), ci_low = exp(estimate - critical * se),
             ci_high = exp(estimate + critical * se),
             p_value = 2 * stats::pt(-abs(estimate / se), df = fit$df.residual))
}

equipment_check <- function(design) {
  controls <- subset(design, adult & asthma == 0 & !is.na(eos))
  means <- survey::svyby(~eos, ~cycle, controls, survey::svymean, covmat = TRUE)
  stopifnot(identical(as.character(means$cycle), cycle_labels))
  estimates <- unname(coef(means))
  covariance <- vcov(means)
  errors <- sqrt(diag(covariance))
  cycle_stats <- do.call(rbind, lapply(seq_along(cycle_labels), function(i) {
    cycle_label <- cycle_labels[i]
    domain <- subset(controls, cycle == cycle_label)
    df <- survey::degf(domain)
    margin <- stats::qt(0.975, df) * errors[i]
    data.frame(cycle = cycle_label, n = nrow(domain$variables),
               mean_cells_ul = estimates[i], ci_low = estimates[i] - margin,
               ci_high = estimates[i] + margin, se = errors[i], design_df = df)
  }))
  differences <- do.call(rbind, lapply(seq.int(2L, length(cycle_labels)), function(i) {
    earlier <- cycle_labels[i - 1L]
    later <- cycle_labels[i]
    domain <- subset(controls, cycle %in% c(earlier, later))
    df <- survey::degf(domain)
    difference <- estimates[i] - estimates[i - 1L]
    se <- sqrt(covariance[i, i] + covariance[i - 1L, i - 1L] - 2 * covariance[i, i - 1L])
    margin <- stats::qt(0.975, df) * se
    data.frame(from_cycle = earlier, to_cycle = later, difference_cells_ul = difference,
               ci_low = difference - margin, ci_high = difference + margin,
               design_df = df, p_value = 2 * stats::pt(-abs(difference / se), df),
               analyzer_transition = earlier == "2011-12" & later == "2013-14",
               ci_excludes_zero = abs(difference) > margin)
  }))
  list(equipment_means = cycle_stats, equipment_differences = differences)
}
