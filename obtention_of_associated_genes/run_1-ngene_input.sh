#!/bin/bash
#SBATCH --job-name=1-ngene_input
#SBATCH --output=/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/5.NEAREST_GENE/logs/1-ngene_input_%j.out
#SBATCH --error=/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/5.NEAREST_GENE/logs/1-ngene_input_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --partition=ggs
#SBATCH --cpus-per-task=1


### Author: Océane Li                                   ###
### Last update: 15/04/2026                             ###


# Load modules if necessary
# module load <python 3.12.0>   # (Pasteur) MAESTRO

# Activate your environment (venv/conda)
# source activate oli_env

# PATHS
SCRIPT="/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/5.NEAREST_GENE/1-ngene_input.py"

# Run the script
python3 "${SCRIPT}" --name gwas_fCOA_info_06_noindel --genome hg19 --end clumps
python3 "${SCRIPT}" --name gwas_mCOA_info_06_noindel --genome hg19 --end clumps
python3 "${SCRIPT}" --name gwas_fAOA_info_06_noindel --genome hg19 --end clumps
python3 "${SCRIPT}" --name gwas_mAOA_info_06_noindel --genome hg19 --end clumps
python3 "${SCRIPT}" --name gwas_fALL_info_06_noindel --genome hg19 --end clumps
python3 "${SCRIPT}" --name gwas_mALL_info_06_noindel --genome hg19 --end clumps