source("R/common.R")

books <- setNames(lapply(released_years, read_book), released_years)
coverage <- do.call(rbind, lapply(released_years, function(year) {
  book <- books[[as.character(year)]]
  variables <- unlist(book$index)
  answer <- vapply(split(questions$variable, factor(questions$condition, levels = unique(questions$condition))),
                   function(pair) all(pair %in% variables), logical(1))
  alternate <- grep("^Description:.*(eczema|atopic dermatitis|hay fever|food allerg|seasonal allerg)",
                    trimws(unlist(book$pages)), ignore.case = TRUE, value = TRUE)
  data.frame(year = year, current_asthma = answer[1], seasonal_allergy = answer[2],
             eczema = answer[3], food_allergy = answer[4], all_four = all(answer),
             allergy_description_found = length(alternate) > 0,
             codebook = codebook_url(year), row.names = NULL)
}))
included <- coverage$year[coverage$all_four]
if (!length(included)) stop("No eligible years in official codebooks")

counts_for <- function(data, label) {
  groups <- expand.grid(income = income_levels, condition = unique(questions$condition),
                        stringsAsFactors = FALSE)
  do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
    group <- groups[i, ]
    cases <- data[[group$condition]][which(data$income_group == group$income)]
    data.frame(year = label, income_group = group$income, condition = group$condition,
               adults_with_reported_income = length(cases), cases = sum(cases, na.rm = TRUE),
               adults_with_known_outcome = sum(!is.na(cases)), missing_outcome = sum(is.na(cases)))
  }))
}

dir.create("results", showWarnings = FALSE)
write_result <- function(data, filename) {
  utils::write.csv(data, file.path("results", paste0(filename, ".csv")), row.names = FALSE)
}
processed <- setNames(lapply(included, extract_year), included)
normalized <- lapply(processed, function(x) tolower(x$wording))
stopifnot(all(vapply(normalized, identical, logical(1), normalized[[1]])))
pooled <- do.call(rbind, lapply(processed, `[[`, "data"))
yearly <- lapply(processed, function(x) counts_for(x$data, unique(x$data$year)))
counts <- rbind(do.call(rbind, yearly), counts_for(pooled, "Pooled"))
write_result(coverage, "exploratory_year_coverage")
write_result(do.call(rbind, lapply(processed, `[[`, "audit")), "exploratory_codebook_audit")
write_result(do.call(rbind, lapply(processed, `[[`, "flow")), "exploratory_income_flow")
write_result(counts, "exploratory_unweighted_counts")
print(counts[counts$year == "Pooled", ], row.names = FALSE)
message("Exploratory feasibility checkpoint. Review the unweighted counts before any modeling.")
