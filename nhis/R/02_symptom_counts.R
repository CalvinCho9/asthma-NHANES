source("R/common.R")

read_adults <- function(year, variables) {
  archive <- get_source(year, dataset_url(year))
  member <- sprintf("adult%02d.csv", year %% 100)
  headers <- names(utils::read.csv(unz(archive, member), nrows = 0L))
  if (!all(variables %in% headers)) stop("Missing Adult variables in ", year, ": ",
                                          paste(setdiff(variables, headers), collapse = ", "))
  classes <- ifelse(headers %in% variables, ifelse(headers == "HHX", "character", NA), "NULL")
  utils::read.csv(unz(archive, member), colClasses = classes)
}

ratio_group <- function(code) {
  groups <- rep(income_levels, c(3, 4, 4, 3))
  factor(groups[match(code, 1:14)], levels = rev(income_levels))
}

tabulate_symptoms <- function(data, scope) {
  result <- lapply(seq.int(3, 7, by = 2), function(i) {
    do.call(rbind, lapply(income_levels, function(group) {
      selected <- which(data[[questions$variable[i]]] == 1 & data$income == group)
      diagnosis <- data[[questions$variable[i + 1L]]][selected]
      codes <- c(diagnosed = 1L, not_diagnosed = 2L, refused = 7L,
                 not_ascertained = 8L, dont_know = 9L)
      counts <- vapply(codes, function(code) sum(diagnosis == code, na.rm = TRUE), integer(1))
      stopifnot(sum(counts) + sum(is.na(diagnosis)) == length(diagnosis))
      data.frame(year = scope, condition = questions$condition[i], income = group,
                 symptomatic = length(diagnosis), as.list(counts), missing = sum(is.na(diagnosis)),
                 below_30 = any(counts[1:2] < 30))
    }))
  })
  do.call(rbind, result)
}

run_symptom_counts <- function() {
  years <- c(2021, 2024)
  variables <- c(questions$variable[-(1:2)], "RATCAT_A", "IMPINCFLG_A")
  adults <- lapply(years, function(year) {
    data <- read_adults(year, variables)
    stopifnot(all(data$IMPINCFLG_A %in% 0:2))
    data <- data[data$IMPINCFLG_A == 0, ]
    data$income <- ratio_group(data$RATCAT_A)
    stopifnot(!anyNA(data$income))
    data
  })
  counts <- rbind(do.call(rbind, Map(tabulate_symptoms, adults, years)),
                  tabulate_symptoms(do.call(rbind, adults), "Pooled"))
  dir.create("results", showWarnings = FALSE)
  utils::write.csv(counts, "results/exploratory_diagnosis_counts.csv", row.names = FALSE)
  print(counts[counts$year == "Pooled", ], row.names = FALSE)
  invisible(counts)
}

if (sys.nframe() == 0L) {
  counts <- run_symptom_counts()
  if (any(counts$below_30)) stop("Diagnosis count checkpoint: a diagnosed or not-diagnosed cell is below 30.")
}
