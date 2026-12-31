income_order <- rev(income_levels)
income_terms <- paste0("income", income_order[-1])

fit_survey <- function(outcome, terms, design) {
  fit <- survey::svyglm(stats::reformulate(terms, outcome), design, family = quasibinomial(),
                       na.action = stats::na.fail, x = TRUE)
  if (!fit$converged || anyNA(coef(fit))) stop("Non-estimable survey model: ", outcome)
  fit
}

# Unweighted score contributions multiplied by the inverse derivative of the
# normalized survey score. svymean adds weights and aggregates scores by PSU.
coefficient_linearization <- function(fit, design, terms = names(coef(fit))) {
  x <- fit$x
  weight <- design$variables$weight
  p <- fitted(fit)
  bread <- solve(crossprod(x, x * (weight * p * (1 - p))) / sum(weight))
  influence <- x %*% bread[, match(terms, colnames(x)), drop = FALSE]
  influence * (model.response(model.frame(fit)) - p)
}

linearized_covariance <- function(values, design) {
  colnames(values) <- paste0("value", seq_len(ncol(values)))
  design$variables$linearization <- I(values)
  unname(vcov(survey::svymean(~linearization, design)))
}

adjusted_probabilities <- function(fit, design) {
  people <- design$variables
  weights <- people$weight / sum(people$weight)
  influence <- coefficient_linearization(fit, design)
  predictions <- lapply(income_order, function(group) {
    people$income <- factor(group, levels = income_order)
    x <- model.matrix(delete.response(terms(fit)), people, contrasts.arg = fit$contrasts,
                      xlev = fit$xlevels)
    stopifnot(identical(colnames(x), names(coef(fit))))
    p <- plogis(drop(x %*% coef(fit)))
    mean <- sum(weights * p)
    gradient <- crossprod(x, weights * p * (1 - p))
    list(mean = mean, linearized = p - mean + drop(influence %*% gradient))
  })
  estimates <- vapply(predictions, `[[`, numeric(1), "mean")
  variance <- linearized_covariance(do.call(cbind, lapply(predictions, `[[`, "linearized")), design)
  list(prob = estimates, variance = variance)
}

model_metadata <- function(design, outcome) {
  data <- design$variables
  c(n = nrow(data), cases = sum(data[[outcome]]), imputed_income = sum(!data$reported_income))
}

regression_estimates <- function(fit, metadata, adjusted = NULL) {
  rows <- function(measure, income, estimates, variance) {
    data.frame(measure = measure, income = income, estimate = unname(estimates),
               variance = unname(variance), complete_df = fit$df.residual,
               n = metadata[["n"]], cases = metadata[["cases"]],
               adults_with_imputed_income = metadata[["imputed_income"]])
  }
  odds <- rows("Odds ratio", income_order[-1], coef(fit)[income_terms], diag(vcov(fit))[income_terms])
  if (is.null(adjusted)) return(odds)
  p <- adjusted$prob
  covariance <- adjusted$variance
  difference <- p[-1] - p[1]
  difference_variance <- diag(covariance)[-1] + covariance[1, 1] - 2 * covariance[-1, 1]
  rbind(odds,
        rows("Adjusted percent", income_order, qlogis(p), diag(covariance) / (p * (1 - p))^2),
        rows("Difference, percentage points", income_order[-1], 100 * difference, 10000 * difference_variance))
}

pool_rows <- function(results) {
  rows <- split(results, interaction(results$analysis, results$condition, results$model,
                                     results$measure, results$income, drop = TRUE))
  do.call(rbind, lapply(rows, function(x) {
    stopifnot(nrow(x) == 10L, length(unique(x$n)) == 1L, length(unique(x$cases)) == 1L,
              length(unique(x$adults_with_imputed_income)) == 1L)
    pooled <- mitools::MIcombine(as.list(x$estimate), as.list(x$variance), df.complete = min(x$complete_df))
    theta <- unname(coef(pooled))
    se <- sqrt(unname(vcov(pooled)))
    critical <- qt(0.975, pooled$df)
    interval <- c(theta, theta - critical * se, theta + critical * se)
    if (x$measure[1] == "Odds ratio") interval <- exp(interval)
    if (x$measure[1] == "Adjusted percent") interval <- 100 * plogis(interval)
    p_value <- if (x$measure[1] == "Adjusted percent") NA_real_ else {
      2 * pt(-abs(theta / se), pooled$df)
    }
    data.frame(x[1, c("analysis", "condition", "model", "measure", "income", "n", "cases",
                      "adults_with_imputed_income")],
               estimate = interval[1], ci_low = interval[2], ci_high = interval[3],
               p_value = p_value, df = pooled$df, row.names = NULL)
  }))
}

heterogeneity_estimate <- function(fits, design) {
  coefs <- lapply(fits, function(fit) unname(coef(fit)[income_terms]))
  inputs <- lapply(fits, coefficient_linearization, design = design, terms = income_terms)
  reference <- length(fits)
  contrasts <- unlist(lapply(seq_len(reference - 1L), function(i) coefs[[i]] - coefs[[reference]]))
  linearized <- do.call(cbind, lapply(seq_len(reference - 1L), function(i) inputs[[i]] - inputs[[reference]]))
  list(estimate = contrasts, covariance = linearized_covariance(linearized, design))
}

pool_heterogeneity <- function(results, model, adults) {
  # D1 pooled Wald statistic for the joint null. Uses the D1 large-sample
  # denominator degrees of freedom for the multiply imputed vector.
  matrix <- do.call(rbind, lapply(results, `[[`, "estimate"))
  within <- Reduce(`+`, lapply(results, `[[`, "covariance")) / nrow(matrix)
  between <- stats::cov(matrix)
  q <- ncol(matrix)
  m <- nrow(matrix)
  relative_increase <- (1 + 1 / m) * sum(diag(solve(within, between))) / q
  theta <- colMeans(matrix)
  statistic <- drop(crossprod(theta, solve(within, theta))) / (q * (1 + relative_increase))
  t <- q * (m - 1)
  df <- 4 + (t - 4) * (1 + (1 - 2 / t) / relative_increase)^2
  data.frame(model = model, n = adults, f = statistic, numerator_df = q,
             denominator_df = df, p_value = pf(statistic, q, df, lower.tail = FALSE))
}

run_imputation <- function(design, i) {
  rows <- list()
  for (condition in diagnoses) {
    label <- disease_names[[condition]]
    outcome <- paste0(condition, "_diagnosis")
    sample <- subset(design, observed_access & !is.na(get(outcome)))
    for (model in c("A", "B")) {
      terms <- if (model == "A") demographic_terms else c(demographic_terms, access_terms)
      fit <- fit_survey(outcome, terms, sample)
      estimates <- regression_estimates(fit, model_metadata(sample, outcome),
                                        adjusted_probabilities(fit, sample))
      rows[[length(rows) + 1L]] <- cbind(analysis = "Diagnosis among symptomatic adults",
                                        condition = label, model = model, estimates)
    }
    symptom <- paste0(condition, "_symptom")
    sample <- subset(design, observed_base & !is.na(get(symptom)))
    fit <- fit_survey(symptom, demographic_terms, sample)
    rows[[length(rows) + 1L]] <- cbind(analysis = "Symptoms among all eligible adults",
                                      condition = label, model = "A",
                                      regression_estimates(fit, model_metadata(sample, symptom)))
  }
  sample <- subset(design, common_secondary)
  heterogeneity <- list()
  for (model in c("A", "B")) {
    terms <- if (model == "A") demographic_terms else c(demographic_terms, access_terms)
    fits <- lapply(names(disease_names), fit_survey, terms = terms, design = sample)
    for (j in seq_along(fits)) {
      rows[[length(rows) + 1L]] <- cbind(analysis = "Disease among all eligible adults",
                                        condition = unname(disease_names[j]), model = model,
                                        regression_estimates(fits[[j]], model_metadata(sample, names(disease_names)[j])))
    }
    heterogeneity[[model]] <- heterogeneity_estimate(fits, sample)
  }
  list(rows = cbind(imputation = i, do.call(rbind, rows)), heterogeneity = heterogeneity)
}
