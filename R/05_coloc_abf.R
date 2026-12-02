# Colocalisation in PLACO-defined windows.
#
# Input:
#   data/coloc_windows/<window>.tsv with columns:
#   SNP, A1_exp, A2_exp, BETA_exp, SE_exp, MAF_exp, N_exp,
#   A1_can, A2_can, BETA_can, SE_can, MAF_can, N_can
#
# Output:
#   results/coloc/coloc_results.csv
#
# The script is resumable: windows already present in the output are skipped.

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

if (!file.exists(file.path("config", "config.R"))) {
  stop("Copy config/config.example.R to config/config.R and edit the paths.")
}
source(file.path("config", "config.R"))

dir.create(paths$coloc_results, recursive = TRUE, showWarnings = FALSE)
result_file <- file.path(paths$coloc_results, "coloc_results.csv")

windows <- list.files(
  paths$coloc_input,
  pattern = "\\.tsv$",
  full.names = TRUE
)

if (!length(windows)) {
  stop("No window files found in: ", paths$coloc_input)
}

results <- if (file.exists(result_file)) fread(result_file) else data.table()
done <- if (nrow(results)) results$window else character()

for (file in windows) {
  window <- sub("\\.tsv$", "", basename(file))
  if (window %in% done) next

  d <- fread(file)
  if (nrow(d) < 100) next

  bases <- c("A", "C", "G", "T")
  d <- d[
    A1_exp %in% bases & A2_exp %in% bases &
    A1_can %in% bases & A2_can %in% bases
  ]

  flip <- d$A1_exp == d$A2_can & d$A2_exp == d$A1_can
  d[flip, `:=`(
    BETA_can = -BETA_can,
    A1_can = A2_can,
    A2_can = A1_can
  )]

  d <- d[(A1_exp == A1_can & A2_exp == A2_can)]
  d <- d[
    SE_exp > 0 & SE_can > 0 &
    MAF_exp > 0 & MAF_exp < 1 &
    MAF_can > 0 & MAF_can < 1
  ]
  d <- d[
    !is.na(BETA_exp) & !is.na(BETA_can) &
    !is.na(MAF_exp) & !is.na(MAF_can)
  ]

  if (nrow(d) < 100) next

  ds_exp <- list(
    snp = d$SNP,
    beta = d$BETA_exp,
    varbeta = d$SE_exp^2,
    MAF = d$MAF_exp,
    N = d$N_exp[1],
    type = "quant"
  )
  ds_can <- list(
    snp = d$SNP,
    beta = d$BETA_can,
    varbeta = d$SE_can^2,
    MAF = d$MAF_can,
    N = d$N_can[1],
    type = "quant"
  )

  fit <- try(
    coloc.abf(ds_exp, ds_can, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
    silent = TRUE
  )

  if (inherits(fit, "try-error")) {
    message("Coloc failed: ", window)
    next
  }

  row <- data.table(
    window = window,
    n_snp = nrow(d),
    PP.H0 = fit$summary["PP.H0.abf"],
    PP.H1 = fit$summary["PP.H1.abf"],
    PP.H2 = fit$summary["PP.H2.abf"],
    PP.H3 = fit$summary["PP.H3.abf"],
    PP.H4 = fit$summary["PP.H4.abf"]
  )

  results <- rbind(results, row, fill = TRUE)
  fwrite(results, result_file)
  message("Finished ", window, ": PP.H4 = ", round(row$PP.H4, 3))
}

fwrite(results, result_file)
message("Done: ", result_file)
