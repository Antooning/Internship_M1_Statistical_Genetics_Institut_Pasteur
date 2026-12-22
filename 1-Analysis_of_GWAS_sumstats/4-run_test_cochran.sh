#!/bin/bash
#SBATCH --job-name=cochran_test
#SBATCH --output=/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/log/%x_%j.out
#SBATCH --error=/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/log/%x_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --partition=ggs
#SBATCH --cpus-per-task=4

### Author: Océane Li                                   ###
### Last update: 03/12/2025                             ###


# PATHS
SCRIPT="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/src/test_cochran/test_cochran_antonin.py"
SUMSTAT1="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/merged_variants_in_genes_AFR_290926.tsv"
SUMSTAT2="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/merged_variants_in_genes_AMR_290926.tsv"
SUMSTAT3="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/merged_variants_in_genes_EAS_290926.tsv"
SUMSTAT4="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/merged_variants_in_genes_EUR_290926.tsv"
OUTPUT_DIR="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/cochran_test_res_merged_variants_in_genes_290926"
OUTPUT_FILE="${OUTPUT_DIR}/res_cochran_sex_merged_variants_in_genes_290926.tsv"

python3 -u "${SCRIPT}" --k 4 --sumstats "${SUMSTAT1}" "${SUMSTAT2}" "${SUMSTAT3}" "${SUMSTAT4}" --labels A B C D --out "${OUTPUT_FILE}"