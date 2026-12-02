# Mendelian randomisation for organ-specific biological age gaps.
#
# The script runs MR-PRESSO for each BAG against one outcome. It reports the
# global heterogeneity test, the raw estimate, the outlier-corrected estimate
# and the number of outliers.
#
# Input:
#   data/bag_exposure/<bag>.tsv.gz   SNP, A1, A2, BETA, SE
#   data/bag_clumped/<bag>.clumped   PLINK clumped file with SNP column
#   data/bag_outcome/<outcome>.tsv   SNP, OA1, OA2, bo, seo
#
# Output:
#   results/mr/mr_presso_results.csv

suppressPackageStartupMessages({
  library(data.table)
  library(MRPRESSO)
})

if (!file.exists(file.path("config", "config.R"))) {
  stop("Copy config/config.example.R to config/config.R and edit the paths.")
}
source(file.path("config", "config.R"))

args <- commandArgs(TRUE)
outcome_file <- if (length(args) >= 1) args[1] else {
  file.path(paths$bag_outcome, "outcome.tsv")
}

if (!file.exists(outcome_file)) {
  stop("Outcome file not found: ", outcome_file)
}

outcome <- fread(outcome_file)
required <- c("SNP", "OA1", "OA2", "bo", "seo")
missing <- setdiff(required, names(outcome))
if (length(missing)) {
  stop("Outcome file is missing columns: ", paste(missing, collapse = ", "))
}
outcome <- outcome[, ..required]

dir.create(paths$mr_results, recursive = TRUE, showWarnings = FALSE)
rows <- list()

for (bag in bag_traits) {
  exposure_file <- file.path(paths$bag_exposure, paste0(bag, ".tsv.gz"))
  clump_file <- file.path(paths$bag_clumped, paste0(bag, ".clumped"))

  if (!file.exists(exposure_file) || !file.exists(clump_file)) {
    message("Skipping ", bag, ": missing input")
    next
  }

  iv <- fread(clump_file)
  iv <- iv[!is.na(SNP) & SNP != ""]

  exposure <- fread(exposure_file)
  exposure <- exposure[SNP %in% iv$SNP, .(SNP, A1, A2, BETA, SE)]

  d <- merge(exposure, outcome, by = "SNP")
  if (nrow(d) < 5) {
    message("Skipping ", bag, ": fewer than 5 instruments")
    next
  }

  same <- d$A1 == d$OA1 & d$A2 == d$OA2
  flip <- d$A1 == d$OA2 & d$A2 == d$OA1
  d <- d[same | flip]
  d[, bo := bo * ifelse(same[same | flip], 1, -1)]

  set.seed(1)
  fit <- try(
    mr_presso(
      BetaOutcome = "bo",
      BetaExposure = "BETA",
      SdOutcome = "seo",
      SdExposure = "SE",
      data = as.data.frame(d),
      OUTLIERtest = TRUE,
      DISTORTIONtest = TRUE,
      NbDistribution = 1000,
      SignifThreshold = 0.05
    ),
    silent = TRUE
  )

  if (inherits(fit, "try-error")) {
    message("MR-PRESSO failed for ", bag)
    next
  }

  global <- fit$`MR-PRESSO results`$`Global Test`
  main <- fit$`Main MR results`
  outlier_test <- fit$`MR-PRESSO results`$`Outlier Test`

  rows[[bag]] <- data.table(
    bag = bag,
    n_iv = nrow(d),
    global_rss = global$RSSobs,
    global_p = global$Pvalue,
    raw_b = main$`Causal Estimate`[1],
    raw_p = main$`P-value`[1],
    corrected_b = if (nrow(main) > 1) main$`Causal Estimate`[2] else NA_real_,
    corrected_p = if (nrow(main) > 1) main$`P-value`[2] else NA_real_,
    n_outlier = sum(outlier_test$Pvalue < 0.05, na.rm = TRUE)
  )
}

if (length(rows)) {
  result <- rbindlist(rows, fill = TRUE)
  out <- file.path(paths$mr_results, "mr_presso_results.csv")
  fwrite(result, out)
  message("Done: ", out)
} else {
  message("No results produced.")
}
