# DoxoStrain

Genetic mapping of doxorubicin-induced mortality in an F2 mouse intercross between the inbred strain
C57BL/6JOlaHsd (C57) and the outbred stock Hsd:ICR (CD1), split into two F2 lines that differ in the
origin of their mitochondrial DNA (F2mC57 and F2mCD1).

This repository holds the analysis code for the master's thesis *Genome-wide association mapping of
doxorubicin-induced mortality in an F2 mouse intercross identifies a candidate mitonuclear interaction
locus on chromosome 2*. The phenotyping scripts and scripts `00` to `12` of the GWAS pipeline reproduce
every analysis reported in the thesis; scripts `13` to `18` are later analyses that are not part of it.

## Requirements

R 4.4.0 or later. Every script installs its own dependencies through `pacman`, and Bioconductor packages
through `BiocManager`, so no manual installation is needed. Package versions are listed in the thesis
annex and can be regenerated with `package_versions.R`.

Paths are resolved with `here`, never hard-coded, so the code runs on any machine. Each of the two
analysis folders is a separate RStudio project with its own `.Rproj` file, which is what `here()` anchors
to: open `DoxoStrain_Phenotyping.Rproj` to run the phenotyping scripts and `DoxoStrain_GWAS.Rproj` to run
the GWAS pipeline. Running a script with the wrong project open will not find its inputs.

## Structure

```
DoxoStrain/                         project root
├── DoxoStrain_Phenotyping/         phenotype curation, descriptive statistics and figures
│   ├── scripts/
│   ├── data_processed/             tables consumed by other scripts
│   ├── results/                    tables and slide decks
│   └── figures/
└── DoxoStrain_GWAS/                genotype quality control and association analysis
    ├── scripts/
    ├── data_external/              reference files from public repositories
    ├── data_processed/             intermediate objects
    ├── results/                    tables and .rds objects
    └── figures/
```

Only code is versioned. Every data, results and figures folder is excluded, as are the raw phenotype
database at the root of the project and the folders holding raw echocardiography, respirometry and
sequencing data. Animal phenotypes and genotypes are not public; the reference files listed below are
downloaded from their original sources.

### External data

| File | Source | Used by |
| --- | --- | --- |
| Axiom Mouse HD array annotation (na32) and genotyping output | Thermo Fisher, Axiom Analysis Suite | 00, 01, 02 |
| `gencode.vM10.annotation.gtf` | GENCODE (GRCm38/mm10) | 08, 10, 12, 16, 17, 18 |
| `GSE209815_Cd1_*.vcf` | GEO, accession GSE209815 | 10, 17, 18 |
| `Mus_musculus_expr_advanced.tsv.gz` | Bgee | 10, 17 |
| `Mouse.MitoCarta3.0.xls` | Broad Institute | 12 |
| `AIC_genes_Fonoudi2024.xlsx` | Fonoudi et al. 2024, JACC CardioOncol, supplementary table of anthracycline cardiotoxicity genes | 12 |
| STRING mouse network v12.0 | STRING | 17 |

`find_file()` locates these by pattern under `data_external/`, so the folder layout inside it is free.

## Phenotyping

Run first: the GWAS pipeline consumes the phenotype table written by `doxostrain_phenotypes.R`.

| Script | What it does |
| --- | --- |
| `doxostrain_phenotypes.R` | Reads the phenotype database, derives weight deltas, organ ratios and echocardiographic indices, compares groups for every recorded parameter and exports figures, statistics and a slide deck. Four modes selected at the top of the script: `full` (parental strains and F2 lines), `F2joined`, `snparray` (long versus short survivors) and `carrier` (by genotype at the lead marker). Run `full` first: it writes the phenotype table that everything else reads, including a copy into the GWAS project |
| `survival_curves.R` | Kaplan-Meier curves of the parental strains and the F2 lines, median survival times and pairwise log-rank tests. Every figure is written twice, for the first ten experimental cohorts (the thesis population) and for the full cohort |
| `doxostrain_longitudinal.R` | Longitudinal trajectories of body weight and cardiac function, with mixed models |
| `doxostrain_correlations.R` | Within-cohort correlation matrices between recorded parameters, and Cox models of survival per standard deviation |
| `select_animals_for_genotyping.R` | Selection of the extreme survivors within each cohort and line, which defines the animals sent for genotyping |
| `outlier_check.R` | Interactive inspection of an extreme value: Rosner test, z-scores within group and full profile of the animal. Prints to the console and writes nothing |
| `package_versions.R` | Collects the versions of every package loaded anywhere in the repository |
| `plantilla_16_9.pptx` | Blank 16:9 slide template used by `doxostrain_phenotypes.R` to build the slide decks |

## GWAS pipeline

Run in order. Each script reads the outputs of earlier ones.

| # | Script | Main output |
| --- | --- | --- |
| 00 | `axiom_positions` | Marker positions, alleles and flanking sequence |
| 01 | `genomic_qc` | Sample and plate quality control, intensity PCA |
| 02 | `pheno_geno_alignment` | Filtered genotype matrix, aligned phenotypes, LD-pruned marker set |
| 03 | `build_kinship` | Genomic relationship matrix, raw and adjusted to positive definite |
| 04 | `heritability_screening` | SNP-based heritability of the recorded phenotypes |
| 05 | `null_model_selection` | Covariate and random-effect structure of the null model |
| 06 | `gwas_coxme_permutations` | Cox mixed-model scan with SNP by mitochondrial background interaction, and within-family permutation thresholds |
| 07 | `manhattan_qq_plots` | Manhattan and Q-Q plots, genomic inflation and per-locus diagnostics |
| 08 | `locus_zoom` | Definition of the associated locus and regional association plot |
| 09 | `km_top_locus_carrier` | Survival by carrier status at the lead marker |
| 10 | `cd1_variants_locus` | CD1 sequence variation, functional annotation and tissue expression at the locus |
| 11 | `polygenic_prediction` | Genomic prediction of survival with cross-validation |
| 12 | `gene_set_enrichment` | Competitive gene-set enrichment |

### Beyond the thesis

Kept here for continuity, not part of the thesis.

| # | Script | Purpose |
| --- | --- | --- |
| 13 | `gwas_weight_loss` | Linear mixed-model GWAS of doxorubicin-induced weight loss |
| 14 | `manhattan_qq_weight_loss` | Figures and inflation diagnostics for that scan |
| 15 | `genetic_correlation_survival_weight` | Bivariate model of survival and weight loss |
| 16 | `gene_aggregation` | Gene-level Simes and ACAT tests |
| 17 | `gene_prioritization` | Multi-evidence prioritization with Robust Rank Aggregation |
| 18 | `lead_snp_alleles_taqman` | Alleles and design windows for TaqMan validation of the locus |

## Reproducibility notes

Scripts 06 and 13 run a permutation scheme and take several hours. Both save the raw scan to `.rds` before
anything else and skip the scan when that file already exists, so the permutations and the figures can be
rerun without repeating the association scan. Set `FORCE_SCAN <- TRUE` to recompute it.

Random seeds are fixed wherever a result depends on them: permutations, cross-validation partitions and
the thinning of points in the Manhattan and Q-Q plots.

Figures are written as TIFF at 300 dpi with LZW compression. Tables are written as `.xlsx` where they are
meant to be read by a person, and as `.rds` where they are consumed by another script.

## Citation

Trigo Anca S. Master's thesis, Master's Degree in Bioinformatics and Data Science in Personalized
Precision Medicine and Health, Escuela Nacional de Sanidad, Instituto de Salud Carlos III, 2027.
Work carried out at the Centro Nacional de Investigaciones Cardiovasculares (CNIC).
