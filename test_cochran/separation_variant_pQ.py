from pathlib import Path

import pandas as pd


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Results of the Cochran heterogeneity test (one row per variant, with a p_Q column)
INPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/cochran_test_results_290926/res_cochran_ancestry_290926/res_cochran_ancestry_290926.tsv")

# Output directory (by default, the directory of the input file)
OUTPUT_DIR = INPUT_FILE.parent

# Suffix added to every output file name (e.g. "ancestry_290926" or "sex_011026")
OUTPUT_TAG = "ancestry_290926"

# Name of the Cochran Q p-value column
P_COLUMN = "p_Q"

# Threshold: variants with p_Q <= P_THRESHOLD are considered heterogeneous
P_THRESHOLD = 5e-8

# Column separator of the input file
INPUT_SEP = "\t"

# Text written for missing values
MISSING_VALUE = "NA"


# =============================================================================
# FUNCTIONS
# =============================================================================

def threshold_label(threshold):
    """
    Text used in the file names for a threshold below 1
    (e.g. 5e-8 -> '5e_8', 2.5e-6 -> '2_5e_6').
    """
    mantissa, exponent = f"{threshold:e}".split("e")
    mantissa = mantissa.rstrip("0").rstrip(".").replace(".", "_")
    return f"{mantissa}e_{abs(int(exponent))}"


def load_table(path, sep):
    """
    Read the input file as text, so that the values are copied without any
    modification (no rounding, 'NA' kept as is).
    """
    return pd.read_csv(
        path,
        sep=sep,
        dtype=str,
        keep_default_na=False,
        encoding="utf-8",
    )


def split_by_threshold(data, p_column, threshold):
    """
    Split the variants according to their p-value:
    (p <= threshold, p > threshold, number of missing or non-numeric p-values).
    """
    if p_column not in data.columns:
        raise ValueError(f"Column '{p_column}' not found in the input file. "
                         f"Columns found: {list(data.columns)}")

    p = pd.to_numeric(data[p_column], errors="coerce")

    below_or_equal = data[p <= threshold]
    above = data[p > threshold]
    n_missing = int(p.isna().sum())

    return below_or_equal, above, n_missing


def save_table(data, path):
    """Save a table as a tab-separated file."""
    data.to_csv(path, sep="\t", index=False, na_rep=MISSING_VALUE, encoding="utf-8")


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    label = threshold_label(P_THRESHOLD)

    # 1. Results of the Cochran test
    data = load_table(INPUT_FILE, INPUT_SEP)
    print(f"[INFO] {len(data)} variants in {INPUT_FILE.name}.")

    # 2. Split the variants according to the p_Q threshold
    below_or_equal, above, n_missing = split_by_threshold(data, P_COLUMN, P_THRESHOLD)

    print(f"[RESULT] {P_COLUMN} <= {P_THRESHOLD:g}: {len(below_or_equal)} variants")
    print(f"[RESULT] {P_COLUMN} >  {P_THRESHOLD:g}: {len(above)} variants")

    if n_missing > 0:
        print(f"[WARNING] {n_missing} variant(s) with a missing or non-numeric "
              f"{P_COLUMN} (written in neither file).")

    # 3. Save both files
    below_file = OUTPUT_DIR / f"variants_pQ_inf_egal_{label}_{OUTPUT_TAG}.tsv"
    above_file = OUTPUT_DIR / f"variants_pQ_sup_{label}_{OUTPUT_TAG}.tsv"

    save_table(below_or_equal, below_file)
    save_table(above, above_file)
    print(f"[INFO] Variants with {P_COLUMN} <= {P_THRESHOLD:g} saved to {below_file}")
    print(f"[INFO] Variants with {P_COLUMN} >  {P_THRESHOLD:g} saved to {above_file}")


if __name__ == "__main__":
    main()