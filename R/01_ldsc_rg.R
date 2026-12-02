# Pairwise LD score regression between ageing phenotypes and cancers.
#
# Input:
#   data/aging_munged/<trait>_munged.csv   columns SNP, A1, A2, N, Z
#   data/cancer_munged/<cancer>_munged.rds or .csv
#
# Output:
#   results/ldsc/ldsc_rg_results.csv
#
# The script is resumable: pairs already present in the output are skipped.

suppressPackageStartupMessages({
  library(data.table)
  library(ldscr)
})

if (!file.exists(file.path("config", "config.R"))) {
  stop("Copy config/config.example.R to config/config.R and edit the paths.")
}
source(file.path("config", "config.R"))

dir.create(paths$ldsc_results, recursive = TRUE, showWarnings = FALSE)

read_sumstats <- function(file) {
  if (grepl("\\.rds$", file, ignore.case = TRUE)) {
    as.data.table(readRDS(file))
  } else {
    fread(file)
  }
}

check_columns <- function(d, trait) {
  needed <- c("SNP", "A1", "A2", "N", "Z")
  missing <- setdiff(needed, names(d))
  if (length(missing)) {
    stop(trait, " is missing columns: ", paste(missing, collapse = ", "))
  }
  d[, ..needed]
}

exposures <- list()
for (trait in aging_traits) {
  file <- file.path(paths$aging_munged, paste0(trait, "_munged.csv"))
  if (file.exists(file)) {
    exposures[[trait]] <- check_columns(fread(file), trait)
  }
}

outcome_files <- list.files(
  paths$cancer_munged,
  pattern = "_munged\\.(rds|csv)$",
  full.names = TRUE,
  ignore.case = TRUE
)
outcomes <- list()
for (file in outcome_files) {
  trait <- sub("_munged\\.(rds|csv)$", "", basename(file), ignore.case = TRUE)
  outcomes[[trait]] <- check_columns(read_sumstats(file), trait)
}

message("Exposures: ", paste(names(exposures), collapse = ", "))
message("Outcomes:  ", paste(names(outcomes), collapse = ", "))

# Align the outcome to the exposure alleles and return Z scores on the
# exposure allele scale.
align_pair <- function(exposure, outcome) {
  setkey(exposure, SNP)
  setkey(outcome, SNP)
  m <- outcome[exposure, nomatch = 0L]
  m <- m[!is.na(Z) & !is.na(i.Z)]

  flip <- m$A1 == m$i.A2 & m$A2 == m$i.A1
  m[flip, Z := -Z]
  m <- m[(A1 == i.A1 & A2 == i.A2) | flip]

  list(
    exposure = m[, .(SNP, A1 = i.A1, A2 = i.A2, N = i.N, Z = i.Z)],
    outcome  = m[, .(SNP, A1 = i.A1, A2 = i.A2, N = N, Z = Z)]
  )
}

result_file <- file.path(paths$ldsc_results, "ldsc_rg_results.csv")
results <- if (file.exists(result_file)) fread(result_file) else data.table()
done <- if (nrow(results)) paste(results$exposure, results$outcome) else character()

for (exposure_name in names(exposures)) {
  for (outcome_name in names(outcomes)) {
    key <- paste(exposure_name, outcome_name)
    if (key %in% done) next

    pair <- align_pair(exposures[[exposure_name]], outcomes[[outcome_name]])
    if (nrow(pair$exposure) < 200000) {
      message("Skipping ", key, ": only ", nrow(pair$exposure), " overlapping SNPs")
      next
    }

    fit <- try(
      ldsc_rg(
        munged_sumstats = list(exp = pair$exposure, out = pair$outcome),
        ancestry = "EUR"
      ),
      silent = TRUE
    )

    if (inherits(fit, "try-error")) {
      message("LDSC failed for ", key, ": ", conditionMessage(attr(fit, "condition")))
      next
    }

    row <- as.data.table(fit$rg)
    row[, `:=`(exposure = exposure_name, outcome = outcome_name)]
    results <- rbind(results, row, fill = TRUE)
    fwrite(results, result_file)
    message("Finished ", key, ": rg = ", round(row$rg[1], 3))
  }
}

fwrite(results, result_file)
message("Done: ", result_file)
