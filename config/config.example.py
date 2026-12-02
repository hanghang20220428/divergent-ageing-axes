"""Copy this file to config/config.py and edit the paths."""

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

LD_DIR = REPO_ROOT / "data/ld/eur_w_ld_chr"
AGING_MUNGED = REPO_ROOT / "data/aging_munged"
BLOOD_MUNGED = REPO_ROOT / "data/blood_munged"
EXPOSURE_MUNGED = REPO_ROOT / "data/exposure_munged"

RESULTS = REPO_ROOT / "results"
PHWAS_OUT = RESULTS / "factor_phewas.csv"
SMOKING_OUT = RESULTS / "smoking_rg.csv"
BLOOD_OUT = RESULTS / "blood_cell_rg.csv"

AGING_TRAITS = [
    "TL", "FI",
    "Clock287", "Clock288", "Clock289", "Clock290", "Clock291", "Clock292",
]

BLOOD_TRAITS = ["PLT", "NEU", "LYM", "MON", "WBC", "EOS"]

# Exposure used in the smoking negative-control analysis.
SMOKING_FILE = EXPOSURE_MUNGED / "smoking_munged.csv"

# Factor-specific GWAS files for the PheWAS module.
FACTOR_GWAS = {
    "F_T": REPO_ROOT / "results/arm_gwas/gw_F_T_pureC.csv",
    "F_K": REPO_ROOT / "results/arm_gwas/gw_F_K_pure6.csv",
}

# Optional table of pre-selected F_C loci with columns SNP, CHR, BP, Z.
FC_LOCI_FILE = REPO_ROOT / "results/arm_gwas/s17_loci_F_C.csv"
