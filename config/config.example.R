# Copy this file to config/config.R and edit the paths.
# All paths are relative to the repository root unless an absolute path is supplied.

repo_root <- normalizePath(".", mustWork = TRUE)

aging_traits <- c(
  "TL", "FI",
  "Clock287", "Clock288", "Clock289", "Clock290", "Clock291", "Clock292"
)

cancers <- c(
  "BCAC", "BCC", "Bladder", "CRC", "Endometrial", "Esophageal",
  "Gastric", "HeadNeck", "Liver", "Lung", "Ovary", "Prostate", "Thyroid"
)

paths <- list(
  repo_root       = repo_root,
  ld_dir          = file.path(repo_root, "data/ld/eur_w_ld_chr"),
  hm3_snplist     = file.path(repo_root, "data/ld/w_hm3.snplist"),
  aging_munged    = file.path(repo_root, "data/aging_munged"),
  cancer_munged   = file.path(repo_root, "data/cancer_munged"),
  gsem_sumstats   = file.path(repo_root, "data/gsem_sumstats"),
  gsem_results    = file.path(repo_root, "results/gsem"),
  ldsc_results    = file.path(repo_root, "results/ldsc"),
  arm_gwas        = file.path(repo_root, "results/arm_gwas"),
  coloc_input     = file.path(repo_root, "data/coloc_windows"),
  coloc_results   = file.path(repo_root, "results/coloc"),
  bag_exposure    = file.path(repo_root, "data/bag_exposure"),
  bag_clumped     = file.path(repo_root, "data/bag_clumped"),
  bag_outcome     = file.path(repo_root, "data/bag_outcome"),
  mr_results      = file.path(repo_root, "results/mr"),
  figure_data     = file.path(repo_root, "data/figure_source")
)

# Traits with available organ-specific biological age gap instruments.
bag_traits <- c(
  "Digestive_MetBAG_female",
  "Hepatic_MetBAG_female",
  "Immune_MetBAG_female",
  "Immune_MetBAG_male",
  "Metabolic_MetBAG_female",
  "Metabolic_MetBAG_male",
  "Endocrine_MetBAG_male"
)

# Blood-cell traits used in the negative-control analysis.
blood_traits <- c("PLT", "NEU", "LYM", "MON", "WBC", "EOS")

# Factor-specific GWAS files used for the PheWAS module.
factor_gwas <- c(
  F_T = file.path(paths$arm_gwas, "gw_F_T_pureC.csv"),
  F_K = file.path(paths$arm_gwas, "gw_F_K_pure6.csv")
)

# Optional table of pre-selected F_C loci with columns SNP, CHR, BP, Z.
fc_loci_file <- file.path(paths$arm_gwas, "s17_loci_F_C.csv")

# Figure source table for Figure 6.
fig6_matrix <- file.path(paths$figure_data, "Figure6_rg_dedup.csv")
