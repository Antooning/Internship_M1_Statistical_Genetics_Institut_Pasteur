from functools import reduce
from pathlib import Path

import numpy as np
import pandas as pd


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Input files (output of the "add initial betas" script), one per sex.
# The first file gives the reference alleles when a variant is in several files.
INPUT_FILES = {
    "F": Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_for_comparison_with_init/z_Unknown_Hypertension-F_to_be_compared_init.txt"),
    "M": Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_for_comparison_with_init/z_Unknown_Hypertension-M_to_be_compared_init.txt"),
}

# Output file (all sexes merged by rsID, alleles harmonized)
OUTPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_for_comparison_with_init/merged_results_per_sex_with_init.txt")

# Statistics expected in each file (column = <PREFIX>_<SEX>), in the output order
STAT_PREFIXES = ["N_eff", "Z", "SE", "beta", "SE_init", "beta_init"]

# Statistics whose sign is reversed when the alleles are reversed
# (standard errors and sample sizes are never changed)
FLIP_PREFIXES = ["beta", "beta_init"]

# Name of the rsID column and of the allele columns
RSID_COLUMN = "rsID"
ALLELE_COLUMNS = ("A0", "A1")

# Number of incompatible variants printed before stopping
N_EXAMPLES_SHOWN = 20

# Column separator of the input files
INPUT_SEP = "\t"

# Text written for missing values (also recognized as missing in the input files)
MISSING_VALUE = "NA"


# =============================================================================
# FUNCTIONS
# =============================================================================

def expected_columns(group):
    """Columns expected in the file of a group: rsID, alleles and <PREFIX>_<GROUP>."""
    return [RSID_COLUMN, *ALLELE_COLUMNS] + [f"{p}_{group}" for p in STAT_PREFIXES]


def is_missing(values):
    """True for the empty or 'NA' values of a text column."""
    return values.isna() | values.str.strip().isin(["", MISSING_VALUE])


def load_gwas(path, group, sep):
    """
    Read the file of a group as text (values copied without modification)
    and keep only the expected columns.
    """
    data = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8")

    columns = expected_columns(group)
    missing = [c for c in columns if c not in data.columns]
    if missing:
        raise ValueError(f"Missing columns in {path}: {missing}")

    data = data[columns].copy()
    data[RSID_COLUMN] = data[RSID_COLUMN].str.strip()
    return data


def build_reference_alleles(tables):
    """
    Return one row per rsID with the reference alleles (A0_reference, A1_reference):
    the first allele pair observed, reading the files in the given order.
    """
    a0, a1 = ALLELE_COLUMNS
    alleles = pd.concat([t[[RSID_COLUMN, a0, a1]] for t in tables], ignore_index=True)
    alleles = alleles.drop_duplicates(subset=RSID_COLUMN, keep="first")
    return alleles.rename(columns={a0: f"{a0}_reference", a1: f"{a1}_reference"})


def allele_orientation(data):
    """
    Compare the alleles of a file with the reference alleles:
    'identical', 'reverse' (A0 and A1 swapped) or 'not_compatible'.
    """
    a0, a1 = (data[c] for c in ALLELE_COLUMNS)
    a0_ref, a1_ref = (data[f"{c}_reference"] for c in ALLELE_COLUMNS)

    any_missing = is_missing(a0) | is_missing(a1)
    conditions = [
        ~any_missing & (a0 == a0_ref) & (a1 == a1_ref),
        ~any_missing & (a0 == a1_ref) & (a1 == a0_ref),
    ]
    return np.select(conditions, ["identical", "reverse"], default="not_compatible")


def flip_sign(values):
    """
    Reverse the sign of numbers stored as text by adding or removing the '-'
    (no rounding). Missing, non-numeric and zero values are not changed.
    """
    text = values.str.strip()
    numeric = pd.to_numeric(text, errors="coerce")
    keep = numeric.isna() | (numeric == 0)

    negated = pd.Series(np.where(text.str.startswith("-"), text.str[1:], "-" + text),
                        index=values.index)
    return values.where(keep, negated)


def harmonize(data, reference, group):
    """
    Align the alleles of a file on the reference alleles: reverse the sign of the
    FLIP_PREFIXES columns for the reversed variants, then replace A0/A1 by the
    reference alleles. Stops if some alleles are not compatible.
    Returns the harmonized table (one row per rsID) and the orientation counts.
    """
    data = data.merge(reference, on=RSID_COLUMN, how="left")
    data["orientation"] = allele_orientation(data)

    # Stop if some allele pairs cannot be matched to the reference
    not_compatible = data[data["orientation"] == "not_compatible"]
    if not not_compatible.empty:
        shown = [RSID_COLUMN, *ALLELE_COLUMNS] + [f"{c}_reference" for c in ALLELE_COLUMNS]
        print(not_compatible[shown].head(N_EXAMPLES_SHOWN).to_string(index=False))
        raise ValueError(f"{len(not_compatible)} variant(s) with A0/A1 not compatible "
                         f"with the reference alleles in group {group}.")

    # Reverse the sign of the effects when the alleles are reversed
    reversed_rows = data["orientation"] == "reverse"
    for prefix in FLIP_PREFIXES:
        col = f"{prefix}_{group}"
        data.loc[reversed_rows, col] = flip_sign(data.loc[reversed_rows, col])

    # Use the reference alleles
    for col in ALLELE_COLUMNS:
        data[col] = data[f"{col}_reference"]

    counts = data["orientation"].value_counts().to_dict()

    # One row per rsID (first row kept, as before)
    n_duplicates = int(data.duplicated(subset=RSID_COLUMN).sum())
    if n_duplicates > 0:
        print(f"[WARNING] {group}: {n_duplicates} duplicated rsID(s) (first row kept).")
    data = data.drop_duplicates(subset=RSID_COLUMN, keep="first")

    return data[expected_columns(group)], counts


def merge_groups(harmonized, reference):
    """
    Merge the harmonized tables by rsID, starting from the reference alleles.
    The reference contains every rsID of every file, so the left joins keep all
    the variants, in their order of appearance (NA where a variant is absent).
    """
    alleles = reference.rename(columns={f"{c}_reference": c for c in ALLELE_COLUMNS})
    stats_only = [t.drop(columns=list(ALLELE_COLUMNS)) for t in harmonized]

    return reduce(
        lambda left, right: left.merge(right, on=RSID_COLUMN, how="left",
                                       validate="one_to_one"),
        stats_only,
        alleles,
    )


def order_columns(data, groups):
    """rsID, alleles, then each statistic for every group (e.g. N_eff_F, N_eff_M, Z_F...)."""
    ordered = [RSID_COLUMN, *ALLELE_COLUMNS] + [
        f"{p}_{g}" for p in STAT_PREFIXES for g in groups
    ]
    missing = [c for c in ordered if c not in data.columns]
    if missing:
        raise ValueError(f"Missing columns in the final result: {missing}")
    return data[ordered]


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    groups = list(INPUT_FILES.keys())

    # 1. Read the file of each group
    tables = []
    for group, path in INPUT_FILES.items():
        data = load_gwas(path, group, INPUT_SEP)
        print(f"[INFO] {group}: {len(data)} variants in {path.name}.")
        tables.append(data)

    # 2. Reference alleles (first A0/A1 pair observed for each rsID)
    reference = build_reference_alleles(tables)
    print(f"[INFO] {len(reference)} distinct rsIDs across all files.")

    # 3. Harmonize each file to the reference alleles
    harmonized = []
    for group, data in zip(groups, tables):
        data, counts = harmonize(data, reference, group)
        print(f"[RESULT] {group}: {counts.get('identical', 0)} identical, "
              f"{counts.get('reverse', 0)} reversed (sign of "
              f"{[f'{p}_{group}' for p in FLIP_PREFIXES]} changed).")
        harmonized.append(data)

    # 4. Merge all groups by rsID and order the columns
    merged = merge_groups(harmonized, reference)
    merged = order_columns(merged, groups)

    n_in_all = int(merged[[f"beta_{g}" for g in groups]].notna().all(axis=1).sum())
    print(f"[RESULT] {len(merged)} variants in the merged file, "
          f"{n_in_all} present in all groups.")

    # 5. Save the merged file
    merged.to_csv(OUTPUT_FILE, sep="\t", index=False, na_rep=MISSING_VALUE, encoding="utf-8")
    print(f"[INFO] Merged file saved to {OUTPUT_FILE}")
    print(f"[INFO] Output columns: {list(merged.columns)}")


if __name__ == "__main__":
    main()