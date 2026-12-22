from pathlib import Path
import re

import pandas as pd
#==============================================================================
#ONLY USE THIS SCRIPT FOR JASS RESULTS THAT HAVE BEEN IMPUTED
#==============================================================================

# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Directory containing the imputed GWAS files (one file per chromosome)
INPUT_DIR = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_011026/imputed_GWAS")

# Only the files whose name contains this text are compiled
FILE_PATTERN = "Hypertension-M"

# Regular expression extracting the chromosome from the file name
# (e.g. "..._chr12.txt" -> "12")
CHROM_REGEX = r"_chr([0-9]+)\.txt$"

# Name of the chromosome column added at the beginning of the table
CHROM_COLUMN = "chrom"

# Output file (all chromosomes compiled in a single table)
OUTPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_011026/data_compiled_from_jass_preprocessing_011026/z_Unknown_Hypertension-M_compiled_011026.txt")


# =============================================================================
# FUNCTIONS
# =============================================================================

def chromosome_from_file(path, regex):
    """Extract the chromosome from the file name (e.g. ..._chr12.txt -> '12')."""
    match = re.search(regex, path.name)
    if match is None:
        raise ValueError(f"No chromosome found in the file name: {path.name}")
    return match.group(1)


def list_input_files(directory, pattern, regex):
    """
    Return the files whose name contains the pattern, sorted by chromosome
    in numerical order (chr1, chr2, ..., chr22 instead of chr1, chr10, chr11...).
    """
    files = [f for f in directory.iterdir() if f.is_file() and pattern in f.name]
    return sorted(files, key=lambda f: int(chromosome_from_file(f, regex)))


def load_gwas_file(path):
    """
    Read a GWAS file as text, so that the values are copied without any
    modification (no rounding, 'NA' kept as is).
    """
    return pd.read_csv(
        path,
        sep="\t",
        quotechar='"',
        dtype=str,
        keep_default_na=False,
        encoding="utf-8",
    )


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    # 1. List of the files to compile (one per chromosome)
    files = list_input_files(INPUT_DIR, FILE_PATTERN, CHROM_REGEX)
    print(f"[INFO] {len(files)} files containing '{FILE_PATTERN}' found in {INPUT_DIR}.")

    if not files:
        raise ValueError(f"No file containing '{FILE_PATTERN}' found in {INPUT_DIR}.")

    # 2. Read each file, add the chromosome column and append it to the output
    #    (one file at a time, so the whole dataset is never loaded in memory)
    reference_columns = None
    n_rows_total = 0

    for i, path in enumerate(files):
        chromosome = chromosome_from_file(path, CHROM_REGEX)
        data = load_gwas_file(path)

        # All files must have the same columns, in the same order
        if reference_columns is None:
            reference_columns = list(data.columns)
        elif list(data.columns) != reference_columns:
            raise ValueError(f"Columns of {path.name} differ from those of {files[0].name}.")

        data.insert(0, CHROM_COLUMN, chromosome)

        # First file: create the output with the header; next files: append rows
        is_first_file = (i == 0)
        data.to_csv(
            OUTPUT_FILE,
            sep="\t",
            index=False,
            mode="w" if is_first_file else "a",
            header=is_first_file,
            encoding="utf-8",
        )

        n_rows_total += len(data)
        print(f"[INFO] chr{chromosome}: {len(data)} variants ({path.name})")

    # 3. Final report
    print(f"[INFO] {n_rows_total} variants from {len(files)} chromosomes "
          f"saved to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()