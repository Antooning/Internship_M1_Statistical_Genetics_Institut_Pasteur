#!/usr/bin/env python3
# -*- coding: utf-8 -*-


### PYTHON SCRIPT - PREPARING INPUT BED FILE TO FIND SNP'S NEAREST GENE                               ###


### Input: - File containing the SNPs to analyze with their position.                                 ###


### Output: - BED File format in hg19 or hg38 (input for the bash script - find_nearest_gene).        ###


### Execution time (mean): 0.02 sec                                                                   ###
### Author: Océane Li                                                                                 ###
### File created on: 03/03/2025                                                                       ###
### Last update: 07/10/2026                                                                           ###


### Note: Do NOT run this script directly on the login node of the cluster via `python3`.             ###
###       Use the submission script 'run_1-ngene_input.sh' with sbatch to execute on a compute node.  ###


# ====================================================================== #
# Elements to adjust (if the input file is in a different format):       #
# - sep="\t"                                                             #
# - chrom = "#CHROM"                                                     #
# - pos = "POS"                                                          #
# ====================================================================== #


###  Python version: 3.12.9  ###
import pandas as pd              # pandas-2.2.3 (Pasteur)
from liftover import get_lifter  # liftover-1.39.3 (Pasteur)
from datetime import datetime
import argparse
import time


def load_data(path, name, chrom, pos, end):
    """
    Load the input file containing the SNPs to analyze.

    Parameters:
    - path (str): Absolute path where the input file is located.
    - name (str): Name of the input file.
    - chrom (str): Column name for chromosome.
    - pos (str): Column name for position.
    ----------
    Returns:
    - df (pd.DataFrame): DataFrame containing the input data.
    """

    
    sep = r"\s+" if end in ["clumped", "clumps"] else "\t"
    df = pd.read_csv(f"{path}/{name}.{end}", sep=sep)
    if chrom not in df.columns or pos not in df.columns:
        raise ValueError(f"The file must contain the columns '{chrom}' and '{pos}'.\n")

    return df


#


def create_bed(df, chrom, pos):
    """
    Prepare the BED file with chr, start and end positions of the SNPs.

    Parameters:
    - df (pd.DataFrame): DataFrame containing the input data.
    - chrom (str): Column name for chromosome.
    - pos (str): Column name for position.
    ----------
    Returns:
    - df_bed (pd.DataFrame): DataFrame containing the BED file format (chr, start, end).
    """

    df_bed = pd.DataFrame()
    df_bed["chr"] = "chr" + df[chrom].astype(str)
    df_bed["start"] = df[pos] - 1
    df_bed["end"] = df[pos]

    return df_bed


#


def convert_build(df_bed, source, target):
    """
    Convert genomic coordinates from one genome build to another using the liftover package.

    Parameters:
    - df_bed (pd.DataFrame): DataFrame containing the BED file format (chr, start, end) in the source build.
    - source (str): Genome build of the input coordinates (hg19 or hg38).
    - target (str): Genome build wanted in the output (hg19 or hg38).
    ----------
    Returns:
    - df_converted (pd.DataFrame): DataFrame containing the BED file format (chr, start, end) in the target build.
    """

    print(f"Converting coordinates from {source} to {target}...")

    lifter = get_lifter(source, target)
    converted = []

    for _, row in df_bed.iterrows():
        chrom = row["chr"].replace("chr", "")
        start = int(row["start"])
        end = int(row["end"])

        try:
            lifted_start = lifter[chrom][start]
            lifted_end = lifter[chrom][end]

            if lifted_start and lifted_end:
                new_chr, new_start, new_strand = lifted_start[0]
                new_end = lifted_end[0][1]
                converted.append([new_chr, new_start, new_end])
            else:
                converted.append([None, None, None])
        except Exception:
            converted.append([None, None, None])

    df_converted = pd.DataFrame(converted, columns=["chr", "start", "end"])
    df_converted = df_converted.dropna()
    print(f"Conversion complete: {len(df_converted):,} SNPs mapped.\n")

    return df_converted


#


def main():
    
    parser = argparse.ArgumentParser(description="Prepare the input BED file to find SNPs' nearest genes")
    parser.add_argument("--name", type=str, required=True, help="Input file name (e.g. gwas_fCOA_info_06_noindel.clumps)")
    parser.add_argument("--input-genome", type=str, default="hg19", choices=["hg19", "hg38"], help="Genome build of the input file (default: hg19)")
    parser.add_argument("--genome", type=str, required=True, choices=["hg19", "hg38"], help="Output genome build")
    parser.add_argument("--end",type=str, required=True, help="File type (e.g. .clumps, .txt, .tsv, .csv)")
    args = parser.parse_args()

    name = args.name
    genome = args.genome
    input_genome = args.input_genome
    end = args.end
    file_path = f"/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/EUR_290926"  # EDITABLE
    out_path = f"/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/bed_input/{genome}"  # EDITABLE
    chrom = "CHR"  # EDITABLE (column name for chromosome)
    pos = "BP"  # EDITABLE (column name for position)

    #

    start_time = time.time()
    start_datetime = datetime.now()
    print(f"\nJob started at: {start_datetime.strftime('%Y-%m-%d %H:%M:%S')}\n")
    
    print(f"###  PREPARING INPUT BEDFILE FOR SEARCHING NEAREST GENES - {name}.{end} ###\n")
    print(f"Input genome version: {input_genome} ; output genome version: {genome}.")
    df = load_data(file_path, name, chrom, pos, end)
    df_bed = create_bed(df, chrom, pos)
    print(f"BED file created with {len(df_bed):,} SNPs.\n")

    if input_genome != genome:
        df_bed = convert_build(df_bed, input_genome, genome)
    else:
        print(f"Input already in {genome}: no conversion needed.\n")

    df_bed.to_csv(f"{out_path}/{name}_{genome}.bed", sep="\t", header=False, index=False)
    print(f"BED file saved to -> {out_path}/{name}_{genome}.bed\n")

    end_datetime = datetime.now()
    print(f"Job finished at: {end_datetime.strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"Execution time: {round(time.time() - start_time, 2)} sec.")
    print("--------------------(end script)\n")


if __name__ == "__main__":
    main()


###  END SCRIPT  ###

# entrée hg19, sortie hg38 (conversion)
# python3 1-ngene_input.py --name input_file --end clumps --genome hg38

# entrée hg38, sortie hg38 (aucune conversion)
# python3 1-ngene_input.py --name input_file --end tsv --input-genome hg38 --genome hg38

# entrée hg38, sortie hg19 (conversion inverse)
# python3 1-ngene_input.py --name input_file --end tsv --input-genome hg38 --genome hg19