income_draw_probabilities <- function(formula, observed, missing, m) {
  fit <- stats::glm(formula, family = stats::binomial(), data = observed,
                    na.action = stats::na.fail, x = TRUE)
  if (!fit$converged || fit$boundary) stop("Income imputation regression did not converge")
  beta <- coef(fit)
  terms <- names(beta)[!is.na(beta)]
  covariance <- stats::vcov(fit)[terms, terms, drop = FALSE]
  x <- stats::model.matrix(stats::delete.response(stats::terms(fit)), missing,
                           contrasts.arg = fit$contrasts, xlev = fit$xlevels)
  if (any(!is.finite(covariance))) stop("Invalid income imputation parameter covariance")
  draws <- beta[terms] + t(chol(covariance)) %*% matrix(rnorm(length(terms) * m), ncol = m)
  stats::plogis(x[, terms, drop = FALSE] %*% draws)
}

impute_income <- function(design, scope, seed) {
  domain <- subset(design, adult & !is.na(asthma) & !is.na(eos) & main_complete)
  data <- domain$variables
  missing <- is.na(data$income)
  m <- 20L
  if (!any(missing)) stop("No income missingness in imputation domain")
  set.seed(seed)

  data$smoking_aux <- addNA(data$smoking)
  levels(data$smoking_aux)[is.na(levels(data$smoking_aux))] <- "Missing"
  data$bmi_missing <- is.na(data$bmi)
  data$bmi_aux <- data$bmi
  data$bmi_aux[data$bmi_missing] <- stats::median(data$bmi, na.rm = TRUE)
  data$log_weight <- log(data$weight)
  data$stratum <- factor(data$SDMVSTRA)
  data$psu <- factor(data$SDMVPSU)
  data$is_low <- as.integer(data$income == "Low")
  data$is_high <- as.integer(data$income == "High")

  predictors <- c("eos_high_300", main_adjustment, "smoking_aux", "bmi_aux", "bmi_missing",
                  "log_weight", "stratum", "psu")
  p_low <- income_draw_probabilities(reformulate(predictors, "is_low"),
                                    data[!missing, ], data[missing, ], m)
  p_high_else <- income_draw_probabilities(reformulate(predictors, "is_high"),
                                          data[!missing & data$income != "Low", ],
                                          data[missing, ], m)
  n <- nrow(data)
  cases <- sum(data$eos_high_300)
  counts <- data.frame(scope = scope, model = "imputed_income",
                       description = "Primary ≥300 with multiply imputed income",
                       n = n, cases = cases, noncases = n - cases,
                       residual_df = NA_real_, formula = paste(deparse(primary_formula), collapse = " "),
                       missing_income_imputed = sum(missing), imputations = m)

  terms <- c("incomeMiddle", "incomeLow")
  results <- lapply(seq_len(m), function(i) {
    draw <- ifelse(runif(sum(missing)) < p_low[, i], "Low",
                   ifelse(runif(sum(missing)) < p_high_else[, i], "High", "Middle"))
    completed <- domain
    completed$variables$income[missing] <- draw
    fit <- survey::svyglm(primary_formula, design = completed, family = stats::quasibinomial(),
                         na.action = stats::na.fail)
    stopifnot(fit$converged, n == stats::nobs(fit), all(is.finite(coef(fit)[terms])))
    data.frame(scope = scope, imputation = i, income = income_levels[-1], n = n, cases = cases,
               log_odds_ratio = unname(coef(fit)[terms]),
               within_variance = unname(diag(vcov(fit))[terms]), residual_df = fit$df.residual,
               imputed_count = as.integer(table(factor(draw, levels = income_levels))[-1]))
  })
  draws <- do.call(rbind, results)
  pooled <- do.call(rbind, lapply(income_levels[-1], function(income) {
    values <- draws[draws$income == income, ]
    estimate <- mean(values$log_odds_ratio)
    within <- mean(values$within_variance)
    between <- stats::var(values$log_odds_ratio)
    total <- within + (1 + 1 / m) * between
    lambda <- (1 + 1 / m) * between / total
    complete_df <- min(values$residual_df)
    old_df <- (m - 1) / lambda^2
    observed_df <- (complete_df + 1) / (complete_df + 3) * complete_df * (1 - lambda)
    df <- 1 / (1 / old_df + 1 / observed_df)
    critical <- stats::qt(0.975, df) * sqrt(total)
    data.frame(counts[1:6], income = income, reference = "High", odds_ratio = exp(estimate),
               ci_low = exp(estimate - critical), ci_high = exp(estimate + critical),
               p_value = 2 * stats::pt(-abs(estimate / sqrt(total)), df),
               rubin_df = df, variance_due_to_missing = lambda)
  }))
  list(odds_ratios = pooled, counts = counts, draws = draws)
}
