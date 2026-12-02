# Genomic SEM factor models for the two-axis structure.
#
# The script fits three models:
#   1. three-factor model: F_C (pan-cancer), F_T (telomere/frailty) and F_K (clock)
#   2. pure telomere/frailty arm: F_T =~ TL + FI, with TL residual fixed to zero
#   3. pure clock arm: F_K =~ six clocks
#
# The two-indicator F_T model is not identified with a free residual variance.
# Fixing the TL residual to zero is the identified specification used in the
# manuscript for locus-level inference.
#
# Input:
#   results/gsem/gsem_ldsc_full.rdata
#
# Output:
#   results/gsem/gsem_factor_results.csv
#   results/gsem/gsem_factor_fit.csv

suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
})

if (!file.exists(file.path("config", "config.R"))) {
  stop("Copy config/config.example.R to config/config.R and edit the paths.")
}
source(file.path("config", "config.R"))

input <- file.path(paths$gsem_results, "gsem_ldsc_full.rdata")
if (!file.exists(input)) {
  stop("Run R/02_gsem_ldsc.R full first: ", input)
}
load(input)  # provides fit

# ldsc() stores trait names in colnames; rownames are needed for subsetting.
S <- fit$S
rownames(S) <- colnames(S)
fit$S <- S

cancer_terms <- paste(cancers, collapse = " + ")
aging_terms <- paste(aging_traits, collapse = " + ")
clock_terms <- paste(grep("^Clock", aging_traits, value = TRUE), collapse = " + ")

model_three <- paste0(
  "F_C =~ NA*", cancer_terms, "\n",
  "F_T =~ NA*TL + FI\n",
  "F_K =~ NA*", clock_terms, "\n",
  "F_C ~~ F_T\n",
  "F_C ~~ F_K\n",
  "F_T ~~ F_K\n",
  "F_C ~~ 1*F_C\n",
  "F_T ~~ 1*F_T\n",
  "F_K ~~ 1*F_K\n"
)

model_tlfi_pure <- paste0(
  "F_T =~ NA*TL + FI\n",
  "TL ~~ 0*TL\n",
  "F_T ~~ 1*F_T\n"
)

model_clock_pure <- paste0(
  "F_K =~ NA*", clock_terms, "\n",
  "F_K ~~ 1*F_K\n"
)

models <- list(
  three_factor = model_three,
  tlfi_pure = model_tlfi_pure,
  clock_pure = model_clock_pure
)

results <- list()
fits <- list()

for (name in names(models)) {
  message("Fitting: ", name)
  model_fit <- try(
    usermodel(
      covstruc = fit,
      model = models[[name]],
      std.lv = FALSE,
      fix_resid = TRUE
    ),
    silent = TRUE
  )

  if (inherits(model_fit, "try-error")) {
    message("Model failed: ", name, " - ", conditionMessage(attr(model_fit, "condition")))
    next
  }

  fits[[name]] <- model_fit
  rr <- as.data.table(model_fit$results)
  rr[, model := name]
  results[[name]] <- rr
}

if (!length(results)) {
  stop("No model converged.")
}

all_results <- rbindlist(results, fill = TRUE)
fwrite(all_results, file.path(paths$gsem_results, "gsem_factor_results.csv"))

fit_rows <- rbindlist(lapply(names(fits), function(name) {
  mf <- as.data.table(fits[[name]]$modelfit)
  mf[, model := name]
  mf
}), fill = TRUE)
fwrite(fit_rows, file.path(paths$gsem_results, "gsem_factor_fit.csv"))

message("Done.")
