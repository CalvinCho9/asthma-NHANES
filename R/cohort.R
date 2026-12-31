birth_variable <- function(year) {
  if (year < 2007) "DMDBORN" else if (year < 2011) "DMDBORN2" else "DMDBORN4"
}

variables_for <- function(year) {
  list(DEMO = c("RIDAGEYR", "RIAGENDR", "RIDRETH1", "DMDEDUC2", birth_variable(year),
                "INDFMPIR", "SDMVSTRA", "SDMVPSU",
                if (year < 2021) "WTMEC2YR" else "RIDSTATR"),
       MCQ = c("MCQ010", "MCQ035"), SMQ = c("SMQ020", "SMQ040"),
       BMX = "BMXBMI", CBC = c("LBXWBCSI", "LBXEOPCT", if (year == 2021) "WTPH2YR"))
}

response_codes <- function(year) {
  yes_no <- c(`1` = "^yes$", `2` = "^no$", `7` = "refused", `9` = "know")
  birth <- c(`1` = "50 u\\.?s|united states", `2` = "mexico|other",
             `7` = "refused", `9` = "know")
  if (year < 2007) birth <- c(birth, `3` = "elsewhere")
  if (year == 2005) birth <- birth[names(birth) != "9"]
  if (year >= 2007 && year < 2011) {
    birth <- c(birth, `4` = "other spanish", `5` = "other non.spanish")
  }
  if (year >= 2011) birth <- c(birth[c("1", "2")], `77` = "refused", `99` = "know")
  codes <- list(
    RIAGENDR = c(`1` = "^male$", `2` = "^female$"),
    RIDSTATR = c(`1` = "interviewed only", `2` = "interviewed and mec examined"),
    RIDRETH1 = c(`1` = "^mexican american", `2` = "^other hispanic",
                 `3` = "non.hispanic white", `4` = "non.hispanic black", `5` = "other race"),
    DMDEDUC2 = c(`1` = "less than 9", `2` = "9.*11", `3` = "high school|ged",
                 `4` = "some college|aa degree", `5` = "college graduate|above",
                 `7` = "refused", `9` = "know"),
    MCQ010 = yes_no, MCQ035 = yes_no, SMQ020 = yes_no,
    SMQ040 = c(`1` = "every day", `2` = "some days", `3` = "not at all",
               `7` = "refused", `9` = "know")
  )
  codes[[birth_variable(year)]] <- birth
  codes
}

read_component <- function(year, file, variables, codes) {
  html <- source_file(year, file, "htm")
  xpt <- source_file(year, file, "xpt")
  book <- xml2::read_html(html, options = c("RECOVER", "NONET"))
  data <- as.data.frame(haven::read_xpt(xpt))
  audit <- lapply(variables, function(variable) {
    context <- paste(year, file, variable)
    heading <- xml2::xml_find_first(book, sprintf("//h3[@id='%s']", variable))
    if (inherits(heading, "xml_missing") || !variable %in% names(data)) {
      stop("Required variable missing from CDC XPT or codebook: ", context)
    }
    section <- xml2::xml_parent(heading)
    rows <- xml2::xml_find_all(section, ".//table/tbody/tr")
    field <- function(position) {
      xml2::xml_text(xml2::xml_find_first(rows, sprintf("./td[%d]", position)), trim = TRUE)
    }
    values <- field(1)
    labels <- field(2)
    expected <- codes[[variable]]
    if (length(expected)) {
      for (code in names(expected)) {
        documented <- labels[which(values == code)]
        if (length(documented) != 1L || !grepl(expected[[code]], documented, ignore.case = TRUE)) {
          stop("Unexpected CDC codebook entry: ", context, " code ", code,
               " (", paste(documented, collapse = ", "), ")")
        }
      }
      observed <- unique(na.omit(data[[variable]]))
      if (any(!observed %in% as.numeric(names(expected)))) {
        stop("Unexpected observed code: ", context, " (",
             paste(setdiff(observed, as.numeric(names(expected))), collapse = ", "), ")")
      }
    } else if (variable %in% c("SDMVPSU", "SDMVSTRA")) {
      ranges <- values[grepl("^[0-9]+ to [0-9]+$", values)]
      bounds <- strsplit(ranges, " to ", fixed = TRUE)
      documented <- c(as.numeric(values[grepl("^[0-9]+$", values)]),
                      unlist(lapply(bounds, function(x) seq.int(as.integer(x[1]), as.integer(x[2])))))
      if (!length(documented) || !all(na.omit(data[[variable]]) %in% documented)) {
        stop("Design codes differ from CDC codebook: ", context)
      }
    }
    data.frame(year = year, file = file, variable = variable,
               description = xml2::xml_text(heading, trim = TRUE),
               documented_values = paste(paste0(values, " ", labels), collapse = " | "),
               codebook_url = sprintf("%s/%d/DataFiles/%s.htm#%s", cdc_base, year, file, variable),
               xpt_md5 = unname(tools::md5sum(xpt)))
  })
  if (anyNA(data$SEQN) || anyDuplicated(data$SEQN)) stop("Invalid SEQN in ", file)
  list(data = data[variables], audit = do.call(rbind, audit))
}

read_cycle <- function(year) {
  files <- files_for(year)
  variables <- variables_for(year)
  codes <- response_codes(year)
  components <- lapply(names(files), function(component) {
    read_component(year, files[[component]], c("SEQN", variables[[component]]), codes)
  })
  demography <- components[[1L]]$data
  for (component in components[-1L]) {
    values <- component$data
    if (!all(values$SEQN %in% demography$SEQN)) stop("Unmatched component SEQN in ", year)
    row <- match(demography$SEQN, values$SEQN)
    demography <- cbind(demography, values[row, setdiff(names(values), "SEQN"), drop = FALSE])
  }
  names(demography)[names(demography) == birth_variable(year)] <- "birth_code"
  weight_variable <- if (year == 2021L) "WTPH2YR" else "WTMEC2YR"
  names(demography)[names(demography) == weight_variable] <- "cycle_weight"
  if (year < 2021L) {
    demography$RIDSTATR <- NA_real_
  }
  demography <- demography[c(setdiff(names(demography), c("RIDSTATR", "cycle_weight")),
                             "RIDSTATR", "cycle_weight")]
  demography$year <- year
  list(data = demography, audit = do.call(rbind, lapply(components, `[[`, "audit")))
}

build_cohort <- function() {
  cycles <- lapply(years, read_cycle)
  data <- do.call(rbind, lapply(cycles, `[[`, "data"))
  if (anyDuplicated(data$SEQN)) stop("Duplicate SEQN across cycles")
  if (any(vapply(split(data$year, data$SDMVSTRA), function(x) length(unique(x)) > 1L,
                 logical(1)))) stop("Masked strata overlap between cycles")
  check_range <- function(variable, lower, upper) {
    x <- data[[variable]]
    x <- x[!is.na(x)]
    if (any(!is.finite(x) | x < lower | x > upper)) {
      stop("Invalid continuous values in ", variable)
    }
  }
  check_range("INDFMPIR", 0, 5)
  check_range("LBXWBCSI", 0, Inf)
  check_range("LBXEOPCT", 0, 100)
  check_range("BMXBMI", 0, Inf)
  check_range("cycle_weight", 0, Inf)
  check_range("RIDAGEYR", 0, Inf)

  data$cycle <- factor(cycle_labels[match(data$year, years)], levels = cycle_labels)
  data$midpoint <- ifelse(data$year == 2021L, 2022.6, data$year + 1)
  data$time_2yr <- (data$midpoint - 2002) / 2
  data$period <- factor(period_labels[findInterval(data$year, c(2001, 2007, 2013, 2021))],
                        levels = period_labels)
  data$income <- factor(cut(data$INDFMPIR, c(-Inf, 1, Inf),
                            labels = c("Low", "Middle")), levels = income_levels)
  data$income[which(data$INDFMPIR >= 5)] <- "High"
  data$asthma <- rep(NA_integer_, nrow(data))
  data$asthma[which(data$MCQ010 == 2 | data$MCQ035 == 2)] <- 0L
  data$asthma[which(data$MCQ010 == 1 & data$MCQ035 == 1)] <- 1L
  data$asthma[which(data$MCQ010 %in% c(7, 9) | data$MCQ035 %in% c(7, 9))] <- NA_integer_
  data$eos <- data$LBXWBCSI * 1000 * data$LBXEOPCT / 100
  data$eos_high_150 <- as.integer(data$asthma == 1 & data$eos >= 150)
  data$eos_high_300 <- as.integer(data$asthma == 1 & data$eos >= 300)
  data$eos_high_500 <- as.integer(data$asthma == 1 & data$eos >= 500)
  data$eos_low_300 <- as.integer(data$asthma == 1 & data$eos < 300)
  data$age <- data$RIDAGEYR
  data$sex <- factor(data$RIAGENDR, 1:2, c("Male", "Female"))
  data$race <- factor(data$RIDRETH1, c(3, 4, 1, 2, 5),
                      c("Non-Hispanic White", "Non-Hispanic Black", "Mexican American",
                        "Other Hispanic", "Other race or multiracial"))
  data$education <- factor(data$DMDEDUC2, 1:5,
                           c("Less than 9th grade", "9th through 11th grade",
                             "High school or GED", "Some college or AA", "College graduate or above"))
  data$us_born <- factor(ifelse(data$birth_code %in% 2:5, 0, data$birth_code), c(1, 0),
                         c("US-born", "Born outside 50 states and DC"))
  smoking <- rep(NA_character_, nrow(data))
  smoking[which(data$SMQ020 == 2)] <- "Never"
  smoking[which(data$SMQ020 == 1 & data$SMQ040 == 3)] <- "Former"
  smoking[which(data$SMQ020 == 1 & data$SMQ040 %in% 1:2)] <- "Current"
  data$smoking <- factor(smoking, c("Never", "Former", "Current"))
  data$bmi <- data$BMXBMI
  data$weight <- data$cycle_weight / length(years)
  data$positive_weight <- !is.na(data$weight) & data$weight > 0
  if (any(!complete.cases(data[data$positive_weight, c("SDMVSTRA", "SDMVPSU")]))) {
    stop("Missing design identifiers for participants with positive weights")
  }
  data$adult <- !is.na(data$age) & data$age >= 20
  data$eligible <- data$adult & !is.na(data$asthma) & !is.na(data$eos) & !is.na(data$income)
  data$main_complete <- complete.cases(data[c("age", "sex", "race", "education", "us_born")])
  data$second_complete <- data$main_complete & complete.cases(data[c("smoking", "bmi")])
  list(data = data, audit = do.call(rbind, lapply(cycles, `[[`, "audit")))
}

participant_flow <- function(data) {
  step <- c("DEMO participants", "Adults age 20+", "Known current asthma status",
            "Valid eosinophil count", "Known income-to-poverty ratio", "Positive component weight",
            "Complete main-model covariates", "Complete smoking and BMI")
  keep <- list(rep(TRUE, nrow(data)), data$adult, !is.na(data$asthma), !is.na(data$eos),
               !is.na(data$income), data$positive_weight, data$main_complete, data$second_complete)
  retained <- vapply(Reduce(`&`, keep, accumulate = TRUE), sum, integer(1))
  data.frame(step = step, retained = retained, excluded = c(0L, -diff(retained)))
}

exclusion_reasons <- function(data) {
  adults <- data[data$adult, ]
  missing <- cbind(asthma = is.na(adults$asthma), eos = is.na(adults$eos),
                   income = is.na(adults$income))
  data.frame(reason = c("Missing asthma status", "Missing eosinophils", "Missing income"),
             all_adults = nrow(adults),
             missing_among_all_adults = colSums(missing),
             excluded_at_step = c(sum(missing[, "asthma"]),
                                  sum(!missing[, "asthma"] & missing[, "eos"]),
                                  sum(!missing[, "asthma"] & !missing[, "eos"] & missing[, "income"])))
}

missingness_table <- function(data) {
  rbind(cbind(scope = "2001-23", exclusion_reasons(data)),
        cbind(scope = "2021-23", exclusion_reasons(data[data$year == 2021L, ])))
}

specimen_flow_2021 <- function(data) {
  adults <- data[data$year == 2021L & data$adult, ]
  missing <- is.na(adults$eos)
  exam <- adults$RIDSTATR == 2
  no_specimen <- exam & !is.na(adults$cycle_weight) & adults$cycle_weight == 0
  specimen <- exam & adults$positive_weight
  levels <- c("Eosinophil result available", "Not MEC examined",
              "MEC examined, no blood specimen", "Blood specimen collected, result missing",
              "MEC examined, specimen status unknown")
  status <- rep(levels[5], nrow(adults))
  status[!missing] <- levels[1]
  status[missing & !exam] <- levels[2]
  status[missing & no_specimen] <- levels[3]
  status[missing & specimen] <- levels[4]
  data.frame(period = "2021-23", status = levels,
             n = as.integer(table(factor(status, levels))))
}

feasibility_table <- function(data) {
  groups <- expand.grid(income = income_levels, period = period_labels,
                        stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(groups)), function(i) {
    group <- groups[i, ]
    selected <- data[data$positive_weight & data$eligible & data$income == group$income &
                       data$period == group$period, ]
    cases <- vapply(cutoffs, function(cutoff) sum(selected$asthma == 1 & selected$eos >= cutoff),
                    integer(1))
    data.frame(period = group$period, income = group$income, cutoff_cells_ul = cutoffs,
               adults = nrow(selected), current_asthma_cases = sum(selected$asthma),
               cases = cases, fewer_than_30 = cases < 30)
  })
  do.call(rbind, rows)
}
