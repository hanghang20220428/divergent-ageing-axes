# Factor-specific SNP GWAS for the two ageing arms.
#
# Usage:
#   Rscript R/04_arm_gwas.R tlfiC data/arm_snps/SNPs_tlfi.tsv
#   Rscript R/04_arm_gwas.R clock6 data/arm_snps/SNPs_clock6.tsv
#
# Input SNP table must contain:
#   SNP, CHR, BP, MAF, beta.<trait>, se.<trait> for every trait in the model.
#
# Output:
#   results/arm_gwas/gwas_<tag>.csv

suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
})

if (!file.exists(file.path("config", "config.R"))) {
  stop("Copy config/config.example.R to config/config.R and edit the paths.")
}
source(file.path("config", "config.R"))

args <- commandArgs(TRUE)
mode <- if (length(args) >= 1) args[1] else "tlfiC"
snp_file <- if (length(args) >= 2) args[2] else NA_character_
tag <- if (length(args) >= 3) args[3] else paste0("pure_", mode)

if (is.na(snp_file) || !file.exists(snp_file)) {
  stop("Provide a valid SNP table: Rscript R/04_arm_gwas.R <mode> <snp_file>")
}

spec <- switch(
  mode,
  tlfiC = list(
    traits = c("TL", "FI"),
    factor = "F_T",
    model = "F_T =~ NA*TL + FI\nTL ~~ 0*TL\nF_T ~~ 1*F_T\nF_T ~ SNP",
    sub = list("F_T~SNP")
  ),
  clock6 = list(
    traits = c("Clock287", "Clock288", "Clock289", "Clock290", "Clock291", "Clock292"),
    factor = "F_K",
    model = paste0(
      "F_K =~ NA*", paste(c("Clock287", "Clock288", "Clock289",
                            "Clock290", "Clock291", "Clock292"), collapse = " + "),
      "\nF_K ~~ 1*F_K\nF_K ~ SNP"
    ),
    sub = list("F_K~SNP")
  ),
  stop("Unknown mode: ", mode)
)

input <- file.path(paths$gsem_results, "gsem_ldsc_full.rdata")
if (!file.exists(input)) {
  stop("Run R/02_gsem_ldsc.R full first: ", input)
}
load(input)  # provides fit

S <- fit$S
rownames(S) <- colnames(S)
fit$S <- S

snps <- fread(snp_file)
required <- c("SNP", "CHR", "BP", "MAF",
              paste0("beta.", spec$traits),
              paste0("se.", spec$traits))
missing <- setdiff(required, names(snps))
if (length(missing)) {
  stop("SNP table is missing columns: ", paste(missing, collapse = ", "))
}

snps <- snps[
  is.finite(MAF) & MAF >= 0.01 & MAF <= 0.99 &
  complete.cases(snps[, c(paste0("beta.", spec$traits),
                          paste0("se.", spec$traits)), with = FALSE])
]

message("Mode: ", mode, "; SNPs: ", nrow(snps))

run_chunk <- function(chunk) {
  if (!nrow(chunk)) return(NULL)
  fit_chunk <- try(
    userGWAS(
      covstruc = fit,
      SNPs = as.data.frame(chunk),
      model = spec$model,
      sub = spec$sub,
      estimation = "DWLS",
      std.lv = TRUE,
      printwarn = TRUE
    ),
    silent = TRUE
  )

  if (inherits(fit_chunk, "try-error")) {
    if (nrow(chunk) == 1) {
      message("SNP failed: ", chunk$SNP[1])
      return(NULL)
    }
    mid <- floor(nrow(chunk) / 2)
    return(rbind(
      run_chunk(chunk[1:mid]),
      run_chunk(chunk[(mid + 1):nrow(chunk)]),
      fill = TRUE
    ))
  }

  as.data.table(fit_chunk)
}

block_size <- 500L
idx <- split(seq_len(nrow(snps)), ceiling(seq_len(nrow(snps)) / block_size))
parts <- vector("list", length(idx))

for (i in seq_along(idx)) {
  message("Block ", i, "/", length(idx))
  parts[[i]] <- run_chunk(snps[idx[[i]]])
}

res <- rbindlist(parts, fill = TRUE)
if (!nrow(res)) stop("All SNPs failed to fit.")

res <- res[rhs == "SNP" & op == "~"]
keep <- intersect(
  c("SNP", "CHR", "BP", "MAF", "lhs", "op", "rhs",
    "est", "SE", "Z_Estimate", "Pval_Estimate",
    "chisq", "chisq_df", "chisq_pval", "error", "warning"),
  names(res)
)
res <- res[, ..keep]
setnames(res, "lhs", "term", skip_absent = TRUE)

dir.create(paths$arm_gwas, recursive = TRUE, showWarnings = FALSE)
out <- file.path(paths$arm_gwas, paste0("gwas_", tag, ".csv"))
fwrite(res, out)
message("Done: ", out)
