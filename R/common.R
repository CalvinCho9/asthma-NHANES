historical_years <- seq(2001L, 2017L, by = 2L)
years <- c(historical_years, 2021L)
cycle_labels <- c(sprintf("%d-%02d", historical_years, (historical_years + 1L) %% 100L),
                  "2021-23")
period_labels <- c("2001-06", "2007-12", "2013-18", "2021-23")
income_levels <- c("High", "Middle", "Low")
cutoffs <- c(150, 300, 500)
cdc_base <- "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public"
results_dir <- "results"

need_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "))
}

files_for <- function(year) {
  suffix <- if (year == 2021L) "L" else LETTERS[match(year, historical_years) + 1L]
  c(DEMO = paste0("DEMO_", suffix), MCQ = paste0("MCQ_", suffix),
    SMQ = paste0("SMQ_", suffix), BMX = paste0("BMX_", suffix),
    CBC = paste0(if (year < 2005) "L25_" else "CBC_", suffix))
}

source_file <- function(year, file, extension) {
  url <- sprintf("%s/%d/DataFiles/%s.%s", cdc_base, year, file, extension)
  path <- file.path("data", "cache", as.character(year), paste0(file, ".", extension))
  if (!file.exists(path)) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    temporary <- tempfile(tmpdir = dirname(path))
    on.exit(unlink(temporary), add = TRUE)
    tryCatch(curl::curl_download(url, temporary, mode = "wb", quiet = TRUE),
             error = function(e) stop("Download failed for ", url, "\n",
                                      conditionMessage(e), call. = FALSE))
    if (extension == "xpt") {
      header <- rawToChar(readBin(temporary, what = "raw", n = 20L))
      if (!startsWith(header, "HEADER RECORD")) stop("Invalid XPT response from ", url)
    } else {
      document <- xml2::read_html(temporary, options = c("RECOVER", "NONET"))
      if (!length(xml2::xml_find_all(document, "//h3[@id='SEQN']"))) {
        stop("Invalid codebook response from ", url)
      }
    }
    if (!file.rename(temporary, path)) stop("Could not cache ", url)
  }
  path
}

download_sources <- function() {
  for (year in years) {
    message("Checking CDC source files for ", year)
    for (file in files_for(year)) {
      source_file(year, file, "htm")
      source_file(year, file, "xpt")
    }
  }
}

write_result <- function(data, name) {
  dir.create(results_dir, showWarnings = FALSE)
  utils::write.csv(data, file.path(results_dir, paste0(name, ".csv")), row.names = FALSE)
}
