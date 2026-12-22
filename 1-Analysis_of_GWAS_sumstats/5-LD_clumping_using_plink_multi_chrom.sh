#!/bin/bash
#SBATCH --job-name=LD_clumping_AFR_5e-6_290926
#SBATCH --output=/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/log/%x_%j.out
#SBATCH --error=/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/log/%x_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --partition=ggs
#SBATCH --cpus-per-task=4

### Author: Antonin Carlou                                  ###
### Last update: 03/11/2026     

###



panel_dir="/pasteur/helix/projects/GGS_WKD/DATA_1000G/Panels/AFR"
clump_input="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_LD_clumping_290926/z_MVP_Hypertension-AFR_prepared_for_LD_clumping_290926.txt"
out_dir="/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/AFR_290926"

mkdir -p "$out_dir"

for chr in {1..22}; do
    clump_bfile="${panel_dir}/ALL_ensemble_1000G_hg38_AFR_chr${chr}"
    out_prefix="${out_dir}/LD_clumping_AFR_chr${chr}_5e-6_290926"

    if [[ ! -f "${clump_bfile}.bed" || ! -f "${clump_bfile}.bim" || ! -f "${clump_bfile}.fam" ]]; then
        echo "Missing files for chromosome ${chr} : ${clump_bfile}" >&2
        continue
    fi

    plink --bfile "$clump_bfile" \
          --clump "$clump_input" \
          --clump-snp-field rsID \
          --clump-field P_AFR \
          --clump-p1 5e-6 \
          --clump-p2 0.005 \
          --clump-r2 0.05 \
          --clump-kb 250 \
          --out "$out_prefix"
done


shopt -s nullglob
files=("$out_dir"/LD_clumping_AFR_chr*_5e-6_290926.clumped)

if ((${#files[@]} == 0)); then
    echo "No .clumped files found. PlAFRe check the thresholds and PLINK logs." >&2
    exit 1
fi

combined="$out_dir/LD_clumping_AFR_5e-6_290926.clumped"

awk 'FNR == 1 && NR != 1 { next } { print }' "${files[@]}" > "$combined"

echo "Results combined in : $combined"