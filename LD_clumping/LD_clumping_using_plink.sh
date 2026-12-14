#!/bin/bash
#SBATCH --job-name=LD_clumping_EUR_5e-6_290926
#SBATCH --output=/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/log/%x_%j.out
#SBATCH --error=/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/log/%x_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --partition=ggs
#SBATCH --cpus-per-task=4

### Author: Antonin Carlou                                  ###
### Last update: 03/11/2026                            ###



clump_bfile="/pasteur/helix/projects/GGS_WKD/DATA_1000G/Panels/EUR/All_ensemble_1000G_hg38_EUR_all_chr"
clump_input="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_LD_clumping_290926/z_MVP_Hypertension-EUR_prepared_for_LD_clumping_290926.txt"
out_prefix="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/EUR_290926/LD_clumping_EUR_5e-6_290926"

mkdir -p "$(dirname "$out_prefix")"

plink --bfile $clump_bfile \
            --clump $clump_input \
            --clump-snp-field rsID \
            --clump-field P_EUR \
            --clump-p1 5e-6 \
            --clump-p2 0.005 \
            --clump-r2 0.05 \
            --clump-kb 250 \
            --out "$out_prefix"

            