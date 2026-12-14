#!/bin/bash
#SBATCH --job-name=cochran_test
#SBATCH --output=/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/4.SEX_DIFFERENCE/cochran/logs/cochran_test_%j.out
#SBATCH --error=/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/4.SEX_DIFFERENCE/cochran/logs/cochran_test_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --partition=ggs
#SBATCH --cpus-per-task=4

### Author: Océane Li                                   ###
### Last update: 03/12/2025                             ###


# PATHS
SCRIPT="/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/4.SEX_DIFFERENCE/cochran/test_cochran.py"
SUMSTAT1=""
SUMSTAT2=""
SUMSTAT3=""
SUMSTAT4=""
OUTPUT_DIR="/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/4.SEX_DIFFERENCE/cochran/results"
OUTPUT_FILE="${OUTPUT_DIR}/res_cochran.tsv"

python3 -u "${SCRIPT}" --k 4 --sumstats "${SUMSTAT1}" "${SUMSTAT2}" "${SUMSTAT3}" "${SUMSTAT4}" --labels A B C D --out "${OUTPUT_FILE}"