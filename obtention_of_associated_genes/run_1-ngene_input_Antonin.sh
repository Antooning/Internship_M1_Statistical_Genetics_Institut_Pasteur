#!/bin/bash
#SBATCH --job-name=1-ngene_input
#SBATCH --output=/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/log/1-ngene_input_%j.out
#SBATCH --error=/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/log/1-ngene_input_%j.err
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
SCRIPT="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/src/obtention_of_associated_genes/1-ngene_input_hg38_Antonin.py"

# Run the script
python3 "${SCRIPT}" --name LD_clumping_EUR_5e-8_290926 --end clumped --input-genome hg38 --genome hg38

