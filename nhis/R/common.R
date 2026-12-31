required <- c("curl", "pdftools")
missing_packages <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install the required R packages: ", paste(missing_packages, collapse = ", "))

ftp <- "https://ftp.cdc.gov/pub/Health_Statistics/NCHS"
released_years <- 2019:2025
income_levels <- c("<1", "1 to <2", "2 to <4", ">=4")
questions <- data.frame(
  condition = rep(c("Current asthma", "Diagnosed seasonal allergy", "Diagnosed eczema",
                    "Diagnosed food allergy"), each = 2),
  variable = c("ASEV_A", "ASTILL_A", "CURRESP_A", "DXRESP_A",
               "CURSKIN_A", "DXSKIN_A", "CURFOOD_A", "DXFOOD_A"),
  wording_summary = c("Ever told by a health professional that the adult had asthma",
                      "Still has asthma",
                      "Current symptoms attributed to hay fever or seasonal or year-round allergies",
                      "Ever told by a health professional that the adult had that type of allergy",
                      "Itchy rash attributed to eczema or atopic dermatitis",
                      "Ever told by a health professional that the adult had eczema or atopic dermatitis",
                      "Currently has an allergy to one or more foods",
                      "Ever told by a health professional that the adult had a food allergy"),
  expected_wording = c("ever been told.*asthma", "still have asthma", "symptoms.*hay fever.*year-round",
                       "ever been told.*hay fever.*year-round", "itchy rash due to eczema or atopic dermatitis",
                       "ever been told.*eczema or atopic dermatitis",
                       "do you have an allergy to one or more foods",
                       "ever been told.*allergy to one or more foods")
)
income_descriptions <- c("RATCAT_A" = "Family income to poverty threshold, in 14 categories",
                         "IMPINCFLG_A" = "Reported or imputed family income status")

codebook_url <- function(year) sprintf("%s/Dataset_Documentation/NHIS/%d/Adult-codebook.pdf", ftp, year)
dataset_url <- function(year) sprintf("%s/Datasets/NHIS/%d/adult%02dcsv.zip", ftp, year, year %% 100)

get_source <- function(year, url) {
  directory <- file.path("data", "cache", year)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  cached <- file.path(directory, basename(url))
  if (file.exists(cached)) return(cached)
  temporary <- tempfile(tmpdir = directory)
  on.exit(unlink(temporary), add = TRUE)
  tryCatch(curl::curl_download(url, temporary, mode = "wb"),
           error = function(e) stop("CDC download failed for ", url, ": ", conditionMessage(e), call. = FALSE))
  if (!file.rename(temporary, cached)) stop("Unable to cache ", url)
  cached
}

read_book <- function(year) {
  pages <- strsplit(pdftools::pdf_text(get_source(year, codebook_url(year))), "\n")
  index <- lapply(pages, function(lines) {
    entry <- grep("^Variable:\\s+[A-Z0-9_]+\\s*$", trimws(lines), value = TRUE)
    sub("^Variable:\\s+", "", entry)
  })
  if (!lengths(pages)[1] || sum(lengths(index)) < 100) stop("Unable to index Adult codebook: ", year)
  list(pages = pages, index = index)
}

read_entry <- function(book, year, variable) {
  page <- which(vapply(book$index, function(variables) variable %in% variables, logical(1)))
  if (length(page) != 1L) stop("Expected one codebook entry for ", year, " ", variable)
  lines <- trimws(book$pages[[page]])
  question <- grep("^Question Text:", lines)
  description <- grep("^Description:", lines)
  if (length(question) != 1L || length(description) != 1L || description <= question) {
    stop("Unable to read question: ", year, " ", variable)
  }
  wording <- trimws(gsub("\\s+", " ", sub("^Question Text:", "",
                                            paste(lines[question:(description - 1L)], collapse = " "))))
  codes <- utils::strcapture("^([0-9]{1,2})[[:blank:]]{2,}(.+?)[[:blank:]]{2,}([0-9,]+)[[:blank:]]+[0-9.]+$",
                             lines, proto = list(code = integer(), label = character(), frequency = character()),
                             perl = TRUE)
  codes <- codes[!is.na(codes$code), ]
  codes$frequency <- as.integer(gsub(",", "", codes$frequency))
  universe <- trimws(sub("^Universe:", "", grep("^Universe:", lines, value = TRUE)))
  list(page = page, wording = wording, codes = codes, universe = universe)
}

assert_values <- function(data, entry, variable, year) {
  expected <- entry$codes
  observed <- data[[variable]]
  if (!nrow(expected) || any(!na.omit(observed) %in% expected$code) ||
      !identical(vapply(expected$code, function(code) sum(observed == code, na.rm = TRUE), integer(1)),
                 expected$frequency)) {
    stop("CDC codebook frequencies do not match the data: ", year, " ", variable)
  }
}

construct_outcome <- function(screen, followup) {
  stopifnot(!any(!is.na(followup) & (!screen %in% 1L)))
  ifelse(screen %in% 2L, FALSE,
         ifelse(screen %in% 1L & followup %in% 1:2, followup == 1L, NA))
}

extract_year <- function(year) {
  book <- books[[as.character(year)]]
  variables <- c(questions$variable, names(income_descriptions))
  archive <- get_source(year, dataset_url(year))
  member <- sprintf("adult%02d.csv", year %% 100)
  members <- utils::unzip(archive, list = TRUE)$Name
  if (!member %in% members) stop("Missing ", member, " in ", archive)
  connection <- unz(archive, member, open = "rt")
  on.exit(close(connection), add = TRUE)
  headers <- names(utils::read.csv(unz(archive, member), nrows = 0L))
  columns <- c("HHX", "SRVY_YR", variables)
  if (!all(columns %in% headers)) stop("Missing variables for ", year, ": ", paste(setdiff(columns, headers), collapse = ", "))
  types <- ifelse(headers %in% columns, ifelse(headers == "HHX", "character", "integer"), "NULL")
  data <- utils::read.csv(connection, colClasses = types)
  stopifnot(all(data$SRVY_YR == year), !anyNA(data$HHX), !anyDuplicated(data$HHX))

  entries <- setNames(lapply(variables, function(variable) read_entry(book, year, variable)), variables)
  audit <- lapply(seq_along(variables), function(i) {
    variable <- variables[i]
    entry <- entries[[variable]]
    assert_values(data, entry, variable, year)
    if (i <= nrow(questions)) {
      stopifnot(grepl(questions$expected_wording[i], entry$wording, ignore.case = TRUE),
                identical(entry$codes$code, c(1L, 2L, 7L, 8L, 9L)),
                identical(tolower(entry$codes$label[1:2]), c("yes", "no")))
      preceding <- if (i %% 2L == 0L) questions$variable[i - 1L] else NULL
      universe <- gsub("\\s+", "", entry$universe)
      expected <- if (is.null(preceding)) "HHSTAT_A=1" else paste0("HHSTAT_A=1and", preceding, "=1")
      if (universe != expected) stop("Unexpected question universe: ", year, " ", variable)
      summary <- questions$wording_summary[i]
    } else {
      summary <- income_descriptions[[variable]]
    }
    data.frame(year = year, variable = variable, wording_summary = summary,
               universe = entry$universe, codes = paste(entry$codes$code, entry$codes$label, collapse = " | "),
               book_page = entry$page, codebook = paste0(codebook_url(year), "#page=", entry$page),
               adult_csv = dataset_url(year), frequency_match = TRUE)
  })
  income <- entries[["RATCAT_A"]]$codes
  ratio_cutpoints <- sub("^([0-9.]+).*", "\\1", income$label[match(1:14, income$code)])
  stopifnot(identical(ratio_cutpoints, c("0.00", "0.50", "0.75", "1.00", "1.25", "1.50", "1.75",
                                      "2.00", "2.50", "3.00", "3.50", "4.00", "4.50", "5.00")))
  flag <- entries[["IMPINCFLG_A"]]$codes
  stopifnot(identical(flag$code, 0:2), grepl("^Income reported$", flag$label[1], ignore.case = TRUE))

  income_group <- c(rep(income_levels[1], 3), rep(income_levels[2], 4),
                    rep(income_levels[3], 4), rep(income_levels[4], 3))
  data$income_group <- factor(income_group[match(data$RATCAT_A, 1:14)], income_levels)
  data$income_group[which(is.na(data$IMPINCFLG_A) | data$IMPINCFLG_A != 0L)] <- NA
  outcomes <- lapply(seq.int(1L, nrow(questions), by = 2L), function(i) {
    construct_outcome(data[[questions$variable[i]]], data[[questions$variable[i + 1L]]])
  })
  structured <- data.frame(year = year, income_group = data$income_group,
                           setNames(outcomes, unique(questions$condition)), check.names = FALSE)
  flow <- data.frame(year = year, all_sample_adults = nrow(data),
                     income_reported = sum(data$IMPINCFLG_A == 0, na.rm = TRUE),
                     income_imputed_no_other_information = sum(data$IMPINCFLG_A == 1, na.rm = TRUE),
                     income_imputed_reported_in_brackets = sum(data$IMPINCFLG_A == 2, na.rm = TRUE),
                     included_with_reported_income_group = sum(!is.na(data$income_group)))
  list(data = structured, audit = do.call(rbind, audit), flow = flow,
       wording = vapply(entries[questions$variable], `[[`, character(1), "wording"))
}
