# Independent primary calculation from raw CDC XPT files. Run from the project root.
if (!requireNamespace("haven", quietly = TRUE) || !requireNamespace("survey", quietly = TRUE)) {
  stop("Install haven and survey before running verification")
}

read_raw <- function(year, name, columns) {
  data <- as.data.frame(haven::read_xpt(file.path("data", "cache", year, paste0(name, ".xpt"))))
  data[c("SEQN", columns)]
}
start_years <- c(seq(2001, 2017, by = 2), 2021)
suffixes <- c(LETTERS[2:10], "L")
raw <- lapply(seq_along(start_years), function(i) {
  year <- start_years[i]
  suffix <- suffixes[i]
  birth <- if (year <= 2005) "DMDBORN" else if (year <= 2009) "DMDBORN2" else "DMDBORN4"
  lab <- paste0(if (year <= 2003) "L25_" else "CBC_", suffix)
  measures <- c("LBXWBCSI", "LBXEOPCT")
  demo <- c("RIDAGEYR", "RIAGENDR", "RIDRETH1", "DMDEDUC2", birth,
            "INDFMPIR", "SDMVSTRA", "SDMVPSU")
  demographics <- read_raw(year, paste0("DEMO_", suffix), c(demo, if (year < 2021) "WTMEC2YR"))
  medical <- read_raw(year, paste0("MCQ_", suffix), c("MCQ010", "MCQ035"))
  blood <- read_raw(year, lab, c(measures, if (year == 2021) "WTPH2YR"))
  merged <- merge(merge(demographics, medical, by = "SEQN", all.x = TRUE),
                  blood, by = "SEQN", all.x = TRUE)
  born_elsewhere <- if (year <= 2005) c(2, 3) else if (year <= 2009) c(2, 4, 5) else 2
  birthplace <- ifelse(merged[[birth]] == 1, 1,
                        ifelse(merged[[birth]] %in% born_elsewhere, 0, NA))
  rejected <- merged$MCQ010 %in% c(7, 9) | merged$MCQ035 %in% c(7, 9)
  asthma <- ifelse(rejected, NA, ifelse(merged$MCQ010 %in% 2 | merged$MCQ035 %in% 2, FALSE,
                                       ifelse(merged$MCQ010 %in% 1 & merged$MCQ035 %in% 1,
                                              TRUE, NA)))
  eosinophils <- (1000 * merged$LBXWBCSI) * merged$LBXEOPCT / 100
  income <- with(merged, ifelse(INDFMPIR >= 5, "High", ifelse(INDFMPIR <= 1, "Low", "Middle")))
  data.frame(age = merged$RIDAGEYR, sex = factor(merged$RIAGENDR, 1:2),
             race = factor(merged$RIDRETH1, c(3, 4, 1, 2, 5)),
             education = factor(merged$DMDEDUC2, 1:5),
             birthplace = factor(birthplace, c(1, 0)), asthma = asthma,
             eos = eosinophils, income = factor(income, c("High", "Middle", "Low")),
             time = ((if (year == 2021) 2022.6 else year + 1) - 2002) / 2,
             stratum = merged$SDMVSTRA, psu = merged$SDMVPSU,
             weight = (if (year == 2021) merged$WTPH2YR else merged$WTMEC2YR) / 10)
})
raw <- do.call(rbind, raw)
raw <- raw[which(raw$weight > 0), ]
raw$endpoint <- as.integer(raw$asthma & raw$eos >= 300)
raw$eligible <- raw$age >= 20 & complete.cases(raw[c("age", "sex", "race", "education",
                                                     "birthplace", "income", "asthma", "eos")])
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
design <- survey::svydesign(~psu, strata = ~stratum, weights = ~weight, data = raw, nest = TRUE)
fit <- survey::svyglm(endpoint ~ income + time + age + sex + race + education + birthplace,
                     design = subset(design, eligible), family = stats::quasibinomial(),
                     na.action = stats::na.fail)
terms <- c(Middle = "incomeMiddle", Low = "incomeLow")
interval <- exp(confint(fit, parm = unname(terms), ddf = fit$df.residual))
computed <- data.frame(income = names(terms), n = stats::nobs(fit),
                       cases = sum(stats::model.response(stats::model.frame(fit))),
                       odds_ratio = unname(exp(coef(fit)[terms])),
                       ci_low = interval[, 1], ci_high = interval[, 2], row.names = NULL)
official <- utils::read.csv(file.path("results", "odds_ratios.csv"))
official <- official[official$scope == "2001-23" & official$model == "primary", ]
official <- official[match(computed$income, official$income), names(computed)]
difference <- abs(as.matrix(computed[4:6]) - as.matrix(official[4:6]))
computed$max_absolute_difference <- apply(difference, 1, max)
computed$matches <- computed$n == official$n & computed$cases == official$cases &
  computed$max_absolute_difference < 1e-8
utils::write.csv(computed, file.path("results", "primary_verification.csv"), row.names = FALSE)
stopifnot(all(computed$matches))
print(computed, row.names = FALSE)
