# Identification of heterogenic variants surrounding target genes

This repository compiles all the scripts made for my Master's internship at the Statistical Genetics unit of Institut Pasteur. 

This works connects analysis of GWAS summary statistics with analysis of genes encoding for therapeutic targets. It allows to identify variants variants that are associated to therapeutic targets, and for which effect heterogeneity is observed across ancestries/sexes.
The final objective is to create a summary of genetic heterogeneity around therapeutic targets for both ancestries and sexes.

The work done during the internship focused on the diagnosis of hypertension (binary trait) and antihypertensive drugs with their associated targets. However, this pipeline is generic and can be applied to any trait studied in GWAS.


## Analysis breakdown

### 1. GWAS summary-statistic analysis

Harmonisation of GWAS sumary statistics is performed using the JASS preprocessing module created by Julienne et al. and available at: https://gitlab.pasteur.fr/statistical-genetics/jass_suite_pipeline

The scripts within this folder allow:
- Preparation of summary statistics for merging per ancetries/sexes.
- Merging results by ancestry or sex.
- Testing heterogeneity between groups with Cochran's Q.
- LD clumping with PLINK to filtrate variants and keep only lead variants 
- comparing effect estimates across ancestries/sexes with Pearson correlations suing scatterplots.

The Cochran's Q script inputs must have the expected identifier, allele, beta, and standard-error columns; check the script's column configuration before using files with a different format.

### 2. Therapeutic-target variant extraction

This folder contains a Hail workflow that reads target genomic intervals and exports gnomAD data for variants in those
regions, grouped by target gene.

The extraction script is configured for GRCh38 and expects:
- Target genes TSV with chromosome, start, end, and protein identifier columns (UniProt identifier)
- gnomAD Hail sites table.

Hail tables can be downloaded: https://gnomad.broadinstitute.org/data#v4

The software dependencies necessary for Hail installation can be found at: https://hail.is/docs/0.2/getting_started.html#

### 3. Data integration

The scripts within the folder allow:
- Matching of merged GWAS variants to variants near therapeutic targets and annotate
  them with gnomAD frequencies and population FST estimates.
- Identifying LD-clumped lead variants associated with targets and visualising their effects across cohorts.
- Comparing GWAS Catalog gene associations with protein-coding genes and testing target enrichment using Fisher's exact test.

Full GWAS Catalog association file can be downloaded at: https://www.ebi.ac.uk/gwas/docs/file-downloads
Human gene annotation file can be dowloaded from Ensembl Biomart at: https://mart.ensembl.org/downloads.html

## Layout

Scripts are grouped by analysis stage, but they are not orchestrated as one
automated pipeline. Read each script's configuration and expected inputs before
running it.

## Running the analyses


Dependencies vary by analysis:

- Python scripts use packages including pandas, NumPy, Polars, SciPy, and
  Matplotlib; some plotting scripts also use `adjustText`.
- Target-region extraction requires Hail and its Spark runtime.
- The shell scripts use PLINK and, where indicated, Slurm (`sbatch`).
- The R merging scripts use `readr`, `dplyr`, and `purrr`.

Use the comments and configuration at the top of each script for its specific
input columns, formats, parameters, and output locations. The Slurm submission
script for Cochran's Q documents a cluster-based example; do not run
compute-intensive jobs on a login node.

## Reproducibility

Keep the source and version of each GWAS, reference panel, gene annotation, and
variant dataset with the analysis record. Preserve logs and generated results
outside the source scripts, and check the applicable data licenses and sharing
terms before redistributing input or output datasets.