# Multivariate LD score regression for genomic SEM.
#
# This produces the genetic covariance matrix (S), sampling covariance matrix (V),
# LDSC intercept matrix (I) and sample-size matrix (N) used by the factor models.
#
# Usage:
#   Rscript R/02_gsem_ldsc.R full
#   Rscript R/02_gsem_ldsc.R aging
#   Rscript R/02_gsem_ldsc.R cancer
#
# Output:
#   results/gsem/gsem_ldsc_<mode>.rdata

suppressPackageStartupMessages({
  library(GenomicSEM)
})

if (!file.exists(file.path("config", "config.R"))) {
  stop("Copy config/config.example.R to config/config.R and edit the paths.")
}
source(file.path("config", "config.R"))

mode <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "full"

traits <- switch(
  mode,
  full   = c(aging_traits, cancers),
  aging  = aging_traits,
  cancer = cancers,
  stop("Unknown mode: ", mode)
)

sumstats <- file.path(paths$gsem_sumstats, paste0(traits, ".sumstats"))
missing <- sumstats[!file.exists(sumstats)]
if (length(missing)) {
  stop("Missing sumstats:\n", paste(missing, collapse = "\n"))
}

dir.create(paths$gsem_results, recursive = TRUE, showWarnings = FALSE)

message("LDSC mode: ", mode)
message("Traits: ", paste(traits, collapse = ", "))

# Prevalence is set to NA because the analysis keeps all traits on the observed
# scale. Case-control traits can be supplied with prevalence values if a
# liability-scale analysis is required.
fit <- ldsc(
  traits = sumstats,
  sample.prev = rep(NA, length(traits)),
  population.prev = rep(NA, length(traits)),
  ld = paths$ld_dir,
  wld = paths$ld_dir,
  trait.names = traits,
  ldsc.log = file.path(paths$gsem_results, paste0("gsem_ldsc_", mode))
)

save(fit, file = file.path(paths$gsem_results, paste0("gsem_ldsc_", mode, ".rdata")))

message("Genetic covariance diagonal:")
print(round(diag(fit$S), 5))
message("LDSC intercept diagonal:")
print(round(diag(fit$I), 4))
message("Done.")
