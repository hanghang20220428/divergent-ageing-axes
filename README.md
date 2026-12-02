# Divergent genetic axes of ageing in cancer and frailty

Core analysis code for the manuscript:

> **Divergent genetic axes of ageing in cancer and frailty: telomere maintenance and metabolic inflammation**

This repository contains the analysis modules needed to reproduce the main genetic and integrative results. It is a curated release, not a dump of every exploratory script used during the project.

## Study in brief

The study asks whether telomere length, epigenetic clocks and frailty index can be treated as interchangeable measures of a single ageing exposure in cancer genetics. Using European-ancestry GWAS summary statistics for eight ageing phenotypes and 13 cancers, it:

1. estimates genetic correlations between all ageing-cancer pairs;
2. fits genomic structural equation models that separate a pan-cancer factor from two ageing-arm factors;
3. generates factor-specific SNP association statistics for locus-level inference;
4. localises shared signal with colocalisation;
5. tests a metabolic axis with organ-specific biological age gaps and MR-PRESSO;
6. runs negative-control analyses for smoking and blood-cell composition.

## Repository layout

```text
R/
  01_ldsc_rg.R                 Pairwise LDSC genetic correlation
  02_gsem_ldsc.R               Multivariate LDSC for genomic SEM
  03_gsem_factor_models.R      Three-factor and pure-arm genomic SEM
  04_arm_gwas.R                Factor-specific SNP GWAS with userGWAS
  05_coloc_abf.R               Colocalisation in PLACO-defined windows
  06_mr_presso.R               Organ BAG Mendelian randomisation with MR-PRESSO

python/
  ldsc_rg_core.py              Shared LDSC rg implementation
  01_factor_phewas.py          Open Targets PheWAS for factor loci
  02_smoking_control.py        Smoking negative control
  03_blood_cell_rg.py          Blood-cell negative control

figures/
  README.md                    Figure-generation notes; final figures use derived tables

config/
  config.example.R             R paths and trait lists
  config.example.py            Python paths

docs/
  DATA_SOURCES.md              Data sources and accessions
  PIPELINE.md                  Run order and input formats

LICENSE                        MIT
CITATION.cff                   Citation metadata
```

## Data

All analyses use public GWAS summary statistics. The main sources and accessions are listed in `docs/DATA_SOURCES.md`. The repository does not include individual-level data, summary statistics, or derived result tables.

The 38 organ-specific biological age gaps were generated from UK Biobank data and are available under the relevant UK Biobank approvals. They are not redistributed here.

## Software

- R 4.5.0
- Python 3.13
- PLINK 2

R packages: `data.table`, `ldscr`, `GenomicSEM`, `coloc`, `MRPRESSO`, `ggplot2`.

Python packages are listed in `requirements.txt`.

## Quick start

1. Copy the example configuration files:

```bash
cp config/config.example.R config/config.R
cp config/config.example.py config/config.py
```

2. Edit the paths in `config/config.R` and `config/config.py`.

3. Munge summary statistics to the LDSC format with columns `SNP, A1, A2, N, Z` and place them under `data/aging_munged/` and `data/cancer_munged/`.

4. Run the modules in the order described in `docs/PIPELINE.md`.

## Important notes

- All genetic analyses are restricted to European-ancestry samples.
- All causal statements are Mendelian-randomisation-supported associations, not mechanistic claims.
- The two-indicator telomere/frailty arm is not identified as a free latent factor. The pure-arm model fixes the residual variance of telomere length to zero; this limitation is stated in the manuscript.
- Paths are read from `config/config.R` and `config/config.py`. No absolute paths are hard-coded in the analysis scripts.

## Citation

Please cite the manuscript when it becomes available. A DOI will be added here after publication.

## License

No license has been applied yet. The authors should add one before making the repository public.
