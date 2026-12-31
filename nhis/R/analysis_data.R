analysis_years <- c(2021L, 2024L)
demographic_terms <- c("income", "age", "sex", "race", "education", "region", "year")
access_terms <- c("insurance", "usual_care", "visit")
diagnoses <- c("seasonal", "eczema", "food")
disease_names <- c(seasonal = "Seasonal allergy", eczema = "Eczema", food = "Food allergy",
                   asthma = "Current asthma")
covariate_codes <- list(SEX_A = c(1:2, 7:9), HISPALLP_A = c(1:7, 97:99),
                        EDUCP_A = c(0:10, 97:99), REGION = 1:4,
                        NOTCOV_A = c(1:2, 7:9), USUALPL_A = c(1:3, 7:9), LASTDR_A = 0:9)
model_columns <- c("HHX", "SRVY_YR", "WTFA_A", "PSTRAT", "PPSU", "AGEP_A",
                   names(covariate_codes), "RATCAT_A", "IMPINCFLG_A", questions$variable)

load_analysis_data <- function() {
  pieces <- lapply(analysis_years, function(year) {
    adult <- read_adults(year, model_columns)
    book <- read_book(year)
    fields <- c(names(covariate_codes), "AGEP_A", "WTFA_A", "PSTRAT", "PPSU")
    audit <- do.call(rbind, lapply(fields, function(variable) {
      entry <- read_entry(book, year, variable)
      if (variable %in% names(covariate_codes)) {
        stopifnot(identical(entry$codes$code, as.integer(covariate_codes[[variable]])))
        assert_values(adult, entry, variable, year)
      }
      data.frame(year = year, variable = variable, universe = entry$universe,
                 documented_codes = paste(entry$codes$code, entry$codes$label, collapse = " | "),
                 codebook = paste0(codebook_url(year), "#page=", entry$page))
    }))
    archive <- get_source(year, sprintf("%s/Datasets/NHIS/%d/adultinc%02dcsv.zip",
                                         ftp, year, year %% 100))
    member <- sprintf("adultinc%02d.csv", year %% 100)
    inc <- utils::read.csv(unz(archive, member), colClasses = c(HHX = "character"))
    stopifnot(!anyDuplicated(adult$HHX), !anyNA(adult$HHX), all(adult$SRVY_YR == year),
              !anyDuplicated(inc[c("HHX", "IMPNUM_A")]), setequal(inc$IMPNUM_A, 1:10),
              nrow(inc) == 10L * nrow(adult), all(inc$RATCAT_A %in% 1:14),
              all(inc$RECTYPE == 30), all(adult$WTFA_A > 0), all(is.finite(adult$WTFA_A)),
              stats::complete.cases(adult[c("PSTRAT", "PPSU")]),
              all(na.omit(adult$AGEP_A) %in% c(18:85, 97:99)))
    imputations <- sapply(1:10, function(i) {
      slice <- inc[inc$IMPNUM_A == i, ]
      pos <- match(adult$HHX, slice$HHX)
      stopifnot(!anyNA(pos), identical(adult$IMPINCFLG_A, slice$IMPINCFLG_A[pos]))
      slice$RATCAT_A[pos]
    })
    stopifnot(identical(as.integer(imputations[, 1]), as.integer(adult$RATCAT_A)))
    list(adult = adult, imputations = imputations, audit = audit)
  })

  raw <- do.call(rbind, lapply(pieces, `[[`, "adult"))
  data <- data.frame(year = factor(raw$SRVY_YR), stratum = raw$PSTRAT, psu = raw$PPSU,
                     weight = raw$WTFA_A / length(analysis_years), reported_income = raw$IMPINCFLG_A == 0,
                     age = ifelse(raw$AGEP_A %in% 18:85, raw$AGEP_A, NA),
                     sex = factor(raw$SEX_A, 1:2),
                     race = factor(raw$HISPALLP_A, 1:7),
                     education = factor(raw$EDUCP_A, 0:10),
                     region = factor(raw$REGION, 1:4),
                     insurance = factor(raw$NOTCOV_A, c(2, 1), c("Covered", "Uncovered")),
                     usual_care = factor(raw$USUALPL_A, c(2, 1, 3),
                                         c("None", "One place", "Multiple places")),
                     visit = ifelse(raw$LASTDR_A %in% 0:6, as.integer(raw$LASTDR_A == 1), NA))
  data$observed_base <- complete.cases(data[setdiff(demographic_terms, "income")])
  data$observed_access <- data$observed_base & complete.cases(data[access_terms])
  for (j in seq_along(diagnoses)) {
    condition <- diagnoses[j]
    current <- raw[[questions$variable[2L * j + 1L]]]
    dx <- raw[[questions$variable[2L * j + 2L]]]
    data[[paste0(condition, "_symptom")]] <- binary_answer(current)
    data[[paste0(condition, "_diagnosis")]] <- ifelse(current %in% 1L, binary_answer(dx), NA)
    data[[condition]] <- as.integer(construct_outcome(current, dx))
  }
  data$asthma <- as.integer(construct_outcome(raw$ASEV_A, raw$ASTILL_A))
  data$common_secondary <- data$observed_access & complete.cases(data[names(disease_names)])
  list(data = data, imputations = do.call(rbind, lapply(pieces, `[[`, "imputations")),
       audit = do.call(rbind, lapply(pieces, `[[`, "audit")))
}

binary_answer <- function(code) ifelse(code %in% 1:2, as.integer(code == 1L), NA_integer_)
