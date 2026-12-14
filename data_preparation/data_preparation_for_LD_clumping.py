from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Input file with one or several Z-score columns (Z_<ANCESTRY>), e.g. output of the beta/SE script
INPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_Unknown_Hypertension-M_with_beta_SE.txt")

# Output file (input columns + one P column placed right after each Z column)
OUTPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_LD_clumping_290926/z_Unknown_Hypertension-M_prepared_for_LD_clumping_290926.txt")

# Column separator of the input file
INPUT_SEP = "\t"

# Prefixes of the Z-score columns and of the P-value columns created
# (e.g. Z_M -> P_M, Z_EUR -> P_EUR)
Z_PREFIX = "Z_"
P_PREFIX = "P_"

# Text written for missing values (recognized by PLINK)
MISSING_VALUE = "NA"

# Number format of the P-values (15 significant digits)
FLOAT_FORMAT = "%.15g"

# Genome-wide significance threshold (only used for the report printed at the end)
SIGNIFICANCE_THRESHOLD = 5e-8


# =============================================================================
# FUNCTIONS
# =============================================================================

def load_table(path, sep):
    """
    Read the input file as text, so that the existing columns are copied
    without any modification (no rounding, 'NA' kept as is).
    """
    return pd.read_csv(
        path,
        sep=sep,
        dtype=str,
        keep_default_na=False,
        encoding="utf-8",
    )


def find_z_columns(columns, z_prefix):
    """Return the Z-score columns (names starting with the Z prefix)."""
    return [c for c in columns if c.startswith(z_prefix)]


def p_column_name(z_column, z_prefix, p_prefix):
    """Name of the P column associated with a Z column (e.g. Z_EUR -> P_EUR)."""
    return p_prefix + z_column[len(z_prefix):]


def two_sided_p_values(z_text):
    """
    Two-sided P-values from Z-scores stored as text: P = 2 * (1 - Phi(|Z|)).
    Missing or non-numeric Z-scores give a missing P-value.
    """
    z = pd.to_numeric(z_text, errors="coerce")
    p = 2.0 * stats.norm.sf(np.abs(z))
    return pd.Series(p, index=z_text.index)


def add_p_values(data, z_prefix, p_prefix):
    """
    Add one P column for each Z column and place it right after its Z column.
    Returns the new table and the mapping {Z column: P column}.
    """
    original_columns = list(data.columns)
    z_columns = find_z_columns(original_columns, z_prefix)

    if not z_columns:
        raise ValueError(f"No column starting with '{z_prefix}' found in the input file.")

    # 1. Compute the P-values of each Z column
    p_columns = {}
    for z_column in z_columns:
        p_column = p_column_name(z_column, z_prefix, p_prefix)
        if p_column in original_columns:
            print(f"[WARNING] Column '{p_column}' already exists: it is recomputed from '{z_column}'.")

        data[p_column] = two_sided_p_values(data[z_column])
        p_columns[z_column] = p_column

    # 2. Column order: original columns, each P column right after its Z column
    #    (P columns already present in the input are not repeated)
    created = set(p_columns.values())
    column_order = []
    for column in original_columns:
        if column in created:
            continue
        column_order.append(column)
        if column in p_columns:
            column_order.append(p_columns[column])

    return data[column_order], p_columns


def report_p_values(data, p_columns, threshold):
    """Print, for each P column, the number of valid, missing, significant and zero P-values."""
    for z_column, p_column in p_columns.items():
        p = data[p_column]
        n_missing = int(p.isna().sum())
        n_zero = int((p == 0).sum())
        n_significant = int((p < threshold).sum())

        print(f"[RESULT] {p_column}: {p.notna().sum()} P-values, "
              f"{n_significant} below {threshold:g}")

        if n_missing > 0:
            print(f"[WARNING] {p_column}: {n_missing} missing or non-numeric value(s) "
                  f"in '{z_column}' -> P set to {MISSING_VALUE}.")
        if n_zero > 0:
            print(f"[WARNING] {p_column}: {n_zero} P-value(s) rounded to 0 "
                  f"(|Z| too large for the numerical precision).")


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    # 1. Input file with the Z-scores
    data = load_table(INPUT_FILE, INPUT_SEP)
    print(f"[INFO] {len(data)} variants in {INPUT_FILE.name}.")

    # 2. P-values computed from each Z column
    data, p_columns = add_p_values(data, Z_PREFIX, P_PREFIX)
    print(f"[INFO] P-values computed for: {list(p_columns.keys())}")

    # 3. Report on the P-values
    report_p_values(data, p_columns, SIGNIFICANCE_THRESHOLD)

    # 4. Save the file prepared for the LD clumping
    data.to_csv(
        OUTPUT_FILE,
        sep="\t",
        index=False,
        na_rep=MISSING_VALUE,
        float_format=FLOAT_FORMAT,
        encoding="utf-8",
    )
    print(f"[INFO] {len(data)} variants saved to {OUTPUT_FILE}")
    print(f"[INFO] Output columns: {list(data.columns)}")


if __name__ == "__main__":
    main()