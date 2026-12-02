# Data sources

All analyses use publicly available GWAS summary statistics. Accessions refer to the versions used in the manuscript; users should confirm the latest release and ancestry composition before reuse.

## Ageing phenotypes

| Phenotype | Definition | Sample size | Source |
|---|---:|---:|---|
| TL | Leukocyte telomere length | 438,351 | UK Biobank |
| FI | Frailty index | 160,196 | UK Biobank / TwinGene |
| Clock287-292 | Six DNA-methylation clocks | ~29,000 | McCartney et al., Genome Biol 2021 |

The six clocks are the epigenetic age measures distributed with the McCartney et al. summary statistics. Clock291 corresponds to PAI-1.

## Cancers

| Cancer | Accession | Cases / controls (or total N) |
|---|---|---|
| Basal cell carcinoma | GCST90013410 | 17,416 / 375,455 |
| Colorectal | GCST90255675 | 78,473 / 107,143 |
| Lung | GCST004748 | 29,266 / 56,450 |
| Gastric | GCST90018849 | 1,029 / 475,087 |
| Thyroid | GCST90627763 | 14,764 / 2,091,602 |
| Bladder | GCST90475598 | 11,744 / 436,406 |
| Oesophageal | GCST003739 | 4,112 / 17,159 |
| Liver | GCST90809296 | 3,748 / 822,739 (total 826,487) |
| Endometrial | GCST006464 | 12,906 / 108,979 |
| Breast | ieu-a-1126 | 247,173 total |
| Prostate | ieu-b-85 | 79,148 / 61,106 (total 140,254) |
| Ovarian | ieu-a-1120 | 66,929 total |
| Head and neck | ieu-b-5123 | 3,748 / 27,775 (total 31,523) |

## Negative-control and context traits

| Trait | Source | Notes |
|---|---|---|
| Smoking initiation age | FinnGen | N = 258,081; effective sample size inferred from standard errors and allele frequencies |
| Blood-cell counts | Blood Cell Consortium 2 (Vuckovic et al., Cell 2020) | Platelet, neutrophil, lymphocyte, monocyte, white cell and eosinophil counts; N = 408,112-524,867 |
| C-reactive protein | UK Biobank / published GWAS | Used as an inflammatory marker |
| Open Targets traits | Open Targets Platform GraphQL API v4 | Credible-set trait annotations |

## Organ-specific biological age gaps

The 38 organ-specific BAGs were generated from UK Biobank data across MRI, metabolomic and proteomic modalities. They are available under the relevant UK Biobank approvals and are not redistributed in this repository.

## Reference panels

- 1000 Genomes European LD scores for LDSC.
- HapMap3 SNP list for genomic SEM.
- PLINK reference files for clumping and colocalisation windows.

## Ancestry

All primary analyses are restricted to European-ancestry samples. The mosaic loss of Y analysis used a Japanese cohort in the exploratory sex-chromosome subline and is not part of the core pipeline released here.
