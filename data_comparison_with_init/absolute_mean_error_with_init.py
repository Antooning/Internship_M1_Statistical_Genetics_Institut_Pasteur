from pathlib import Path

import numpy as np
import polars as pl


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Merged file with the recomputed betas and the initial betas of each sex
INPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_for_comparison_with_init/merged_results_per_sex_with_init.txt")

# Output file (one row per sex with the error metrics)
OUTPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_for_comparison_with_init/beta_vs_beta_init_error_summary.tsv")

# Groups to compare (column names: <BETA_PREFIX><GROUP> and <BETA_INIT_PREFIX><GROUP>)
SEXES = ["F", "M"]

# Prefixes of the recomputed beta columns and of the initial beta columns
# (e.g. beta_F is compared with beta_init_F)
BETA_PREFIX = "beta_"
BETA_INIT_PREFIX = "beta_init_"

# Column separator of the input file
INPUT_SEP = "\t"

# Texts considered as missing values in the input file
NULL_VALUES = ["NA", ""]


# =============================================================================
# FUNCTIONS
# =============================================================================

def build_comparisons(groups, beta_prefix, beta_init_prefix):
    """Return {group: (beta column, initial beta column)} for each group."""
    return {g: (f"{beta_prefix}{g}", f"{beta_init_prefix}{g}") for g in groups}


def load_beta_columns(path, columns, sep, null_values):
    """
    Read only the given columns of the input file and convert them to numbers.
    The columns are read as text first, so that the type is never guessed
    from the first rows (non-numeric values become null).
    """
    header = pl.read_csv(path, separator=sep, n_rows=0).columns
    missing = [c for c in columns if c not in header]
    if missing:
        raise ValueError(f"Missing columns in {path}: {missing}")

    df = pl.read_csv(
        path,
        separator=sep,
        columns=columns,
        null_values=null_values,
        schema_overrides={c: pl.Utf8 for c in columns},
    )

    return df.with_columns([pl.col(c).cast(pl.Float64, strict=False) for c in columns])


def error_metrics(beta, beta_init):
    """
    Compare two arrays of betas on the variants where both are finite.
    Returns (number of variants used, MAE, absolute mean error).
    """
    valid = np.isfinite(beta) & np.isfinite(beta_init)
    errors = beta[valid] - beta_init[valid]

    if errors.size == 0:
        return 0, np.nan, np.nan

    mae = float(np.mean(np.abs(errors)))                  # mean of the absolute differences
    absolute_mean_error = float(abs(np.mean(errors)))     # absolute value of the mean difference
    return int(errors.size), mae, absolute_mean_error


def to_numpy(df, column):
    """Return a column as a float numpy array (null values become NaN)."""
    return df[column].fill_null(np.nan).to_numpy()


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    # 1. Columns to compare for each sex
    comparisons = build_comparisons(SEXES, BETA_PREFIX, BETA_INIT_PREFIX)
    required_columns = [c for pair in comparisons.values() for c in pair]

    # 2. Recomputed and initial betas from the input file
    df = load_beta_columns(INPUT_FILE, required_columns, INPUT_SEP, NULL_VALUES)
    print(f"[INFO] {df.height} variants in {INPUT_FILE.name}.")

    # 3. Error metrics for each sex
    results = []
    for sex, (beta_col, beta_init_col) in comparisons.items():
        n, mae, absolute_mean_error = error_metrics(to_numpy(df, beta_col),
                                                    to_numpy(df, beta_init_col))

        n_excluded = df.height - n
        if n == 0:
            print(f"[WARNING] {sex}: no variant with both {beta_col} and {beta_init_col}.")
        elif n_excluded > 0:
            print(f"[WARNING] {sex}: {n_excluded} variant(s) without {beta_col} "
                  f"or {beta_init_col} (excluded).")

        print(f"[RESULT] {sex}: n = {n}, MAE = {mae:.8g}, "
              f"absolute mean error = {absolute_mean_error:.8g}")

        results.append({
            "sex": sex,
            "n_variants": n,
            "MAE": mae,
            "absolute_mean_error": absolute_mean_error,
        })

    # 4. Save the summary table
    summary = pl.DataFrame(results)
    summary.write_csv(OUTPUT_FILE, separator="\t")
    print(f"[INFO] Summary saved to {OUTPUT_FILE}")
    print(summary)


if __name__ == "__main__":
    main()