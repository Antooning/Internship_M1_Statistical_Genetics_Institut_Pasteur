from pathlib import Path

import numpy as np
import pandas as pd


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Harmonized GWAS file (output of the JASS preprocessing), containing a Z column
INPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/harmonized_GWAS_1_file_EUR_8972f56a0c8a0bffc6eee10f85b4b8ce/z_Unknown_Hypertension-M.txt")

# Output file (input columns + N_eff, Z, SE and beta with the chosen suffix)
OUTPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_Unknown_Hypertension-M_with_beta_SE.txt")

# Number of cases and controls of the GWAS (used to compute the effective sample size)
N_CASES = 22498
N_CONTROLS = 17396

# Suffix added to the new columns (e.g. "AFR" -> N_eff_AFR, Z_AFR, SE_AFR, beta_AFR)
SUFFIX = "AFR"

# Name of the Z-score column in the input file
Z_COLUMN = "Z"

# Columns removed from the output (not needed for the merging step)
COLUMNS_TO_DROP = ["Var","ld_score","imputation_R2","imputed","Z"]

# Number format of the output (15 significant digits, same as R write.table)
FLOAT_FORMAT = "%.15g"


# =============================================================================
# FUNCTIONS
# =============================================================================

def load_gwas_file(path):
    """
    Read the GWAS file as text, so that the columns kept in the output are
    copied without any modification (no rounding, 'NA' kept as is).
    """
    return pd.read_csv(
        path,
        sep="\t",
        quotechar='"',
        dtype=str,
        keep_default_na=False,
        encoding="utf-8",
    )


def effective_sample_size(n_cases, n_controls):
    """Effective sample size of a case-control study: 1 / (1/N_cases + 1/N_controls)."""
    return 1 / (1 / n_cases + 1 / n_controls)


def add_beta_and_se(data, z_column, n_eff, suffix):
    """
    Add the columns N_eff, Z, SE and beta (with the given suffix), computed from
    the Z-scores: SE = 1 / sqrt(N_eff) and beta = Z / sqrt(N_eff).
    """
    if z_column not in data.columns:
        raise ValueError(f"Column '{z_column}' not found in the input file.")

    z = pd.to_numeric(data[z_column], errors="coerce")

    n_missing = int(z.isna().sum())
    if n_missing > 0:
        print(f"[WARNING] {n_missing} missing or non-numeric value(s) in column "
              f"'{z_column}': beta and Z set to NA for these variants.")

    data[f"N_eff_{suffix}"] = n_eff
    data[f"Z_{suffix}"] = z
    data[f"SE_{suffix}"] = 1 / np.sqrt(n_eff)
    data[f"beta_{suffix}"] = z / np.sqrt(n_eff)
    return data


def drop_columns(data, columns):
    """Remove the given columns, with a warning for those that do not exist."""
    absent = [c for c in columns if c not in data.columns]
    if absent:
        print(f"[WARNING] Column(s) to drop not found in the input file: {absent}")

    return data.drop(columns=[c for c in columns if c in data.columns])


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    # 1. Harmonized GWAS file
    data = load_gwas_file(INPUT_FILE)
    print(f"[INFO] {len(data)} variants in {INPUT_FILE.name}.")

    # 2. Effective sample size of the study
    n_eff = effective_sample_size(N_CASES, N_CONTROLS)
    print(f"[INFO] N_cases = {N_CASES}, N_controls = {N_CONTROLS} "
          f"-> N_eff = {n_eff:.4f}, SE = {1 / np.sqrt(n_eff):.6g}")

    # 3. New columns N_eff, Z, SE and beta computed from the Z-scores
    data = add_beta_and_se(data, Z_COLUMN, n_eff, SUFFIX)

    # 4. Remove the columns not needed for the merging step
    data = drop_columns(data, COLUMNS_TO_DROP)

    # 5. Save the prepared file
    data.to_csv(
        OUTPUT_FILE,
        sep="\t",
        index=False,
        na_rep="NA",
        float_format=FLOAT_FORMAT,
        encoding="utf-8",
    )
    print(f"[INFO] {len(data)} variants saved to {OUTPUT_FILE}")
    print(f"[INFO] Output columns: {list(data.columns)}")


if __name__ == "__main__":
    main()