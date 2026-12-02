# Analysis pipeline

## 0. Input preparation

Munge all GWAS summary statistics to the LDSC format:

```text
SNP  A1  A2  N  Z
```

Place ageing traits in `data/aging_munged/` and cancers in `data/cancer_munged/`. For genomic SEM, convert the munged files to HapMap3 `.sumstats` files with columns `SNP, A1, A2, N, Z`.

## 1. Pairwise genetic correlation

```bash
Rscript R/01_ldsc_rg.R
```

Output: `results/ldsc/ldsc_rg_results.csv`

This step estimates the 104 ageing-cancer pairs used in the main analysis. The script skips pairs that are already present in the output.

## 2. Multivariate LDSC for genomic SEM

```bash
Rscript R/02_gsem_ldsc.R full
```

Output: `results/gsem/gsem_ldsc_full.rdata`

This object contains the genetic covariance matrix, sampling covariance matrix, LDSC intercept matrix and sample-size matrix.

## 3. Factor models

```bash
Rscript R/03_gsem_factor_models.R
```

Outputs:

- `results/gsem/gsem_factor_results.csv`
- `results/gsem/gsem_factor_fit.csv`

The three-factor model estimates F_C, F_T and F_K. The pure-arm models are used for locus-level inference. The telomere/frailty arm fixes the TL residual variance to zero because a two-indicator latent factor with a free residual is not identified.

## 4. Factor-specific SNP GWAS

```bash
Rscript R/04_arm_gwas.R tlfiC data/arm_snps/SNPs_tlfi.tsv
Rscript R/04_arm_gwas.R clock6 data/arm_snps/SNPs_clock6.tsv
```

Outputs:

- `results/arm_gwas/gwas_pure_tlfiC.csv`
- `results/arm_gwas/gwas_pure_clock6.csv`

The SNP table must contain `SNP, CHR, BP, MAF`, plus `beta.<trait>` and `se.<trait>` for every trait in the model.

## 5. Colocalisation

```bash
Rscript R/05_coloc_abf.R
```

Output: `results/coloc/coloc_results.csv`

Each input window is a TSV with exposure and cancer summary statistics merged by SNP and aligned to a common allele orientation.

## 6. Organ BAG Mendelian randomisation

```bash
Rscript R/06_mr_presso.R data/bag_outcome/outcome.tsv
```

Output: `results/mr/mr_presso_results.csv`

The script requires at least five instruments per BAG and reports the raw and outlier-corrected estimates separately.

## 7. Factor PheWAS

```bash
python python/01_factor_phewas.py
```

Output: `results/factor_phewas.csv`

The module selects the top independent loci per factor, lifts the lead SNP to GRCh38 with Ensembl, and queries Open Targets credible sets. The output is descriptive and is not a formal enrichment test.

## 8. Negative controls

```bash
python python/02_smoking_control.py
python python/03_blood_cell_rg.py
```

Outputs:

- `results/smoking_rg.csv`
- `results/blood_cell_rg.csv`

These analyses separate locus-level pleiotropy from genome-wide architecture overlap.

## 9. Figure 6

```bash
Rscript figures/fig6_heatmap.R
```

Output: `results/figures/Figure6_rg_matrix.pdf`

## External local-rg tools

SUPERGNOVA and LAVA were run with their official implementations and are not reimplemented here. Both use the munged summary statistics and European LD reference data described above. The repository focuses on the core modules that are specific to this study: factor construction, factor-specific spectra, colocalisation, MR-PRESSO and negative controls.

## Run order summary

```text
munging
  -> 01_ldsc_rg.R
  -> 02_gsem_ldsc.R
  -> 03_gsem_factor_models.R
  -> 04_arm_gwas.R
  -> 05_coloc_abf.R
  -> 06_mr_presso.R
  -> 01_factor_phewas.py
  -> 02_smoking_control.py
  -> 03_blood_cell_rg.py
  -> fig6_heatmap.R
```
