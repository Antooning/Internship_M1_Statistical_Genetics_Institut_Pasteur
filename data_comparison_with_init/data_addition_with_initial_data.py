from pathlib import Path

import pandas as pd


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Base file: output of the beta/SE script (rsID, A0, A1, N_eff, Z, SE, beta)
BASE_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_Unknown_Hypertension-F_with_beta_SE.txt")

# Initial GWAS file (GWAS Catalog harmonized format, .h.tsv or .h.tsv.gz)
INIT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/data/GCST90301706.h.tsv")

# Output file (base file + initial SE and beta columns)
OUTPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_for_comparison_with_init/z_Unknown_Hypertension-F_to_be_compared_init.txt")

# Sex of the analysis: suffix of the columns added (e.g. "F" -> beta_init_F)
SEX = "F"

# Name of the rsID column in the base file and in the initial file
BASE_RSID_COLUMN = "rsID"
INIT_RSID_COLUMN = "rsid"

# Columns of the initial file added to the base file: {original name: new name prefix}
# The suffix _<SEX> is added (e.g. standard_error -> SE_init_F, beta -> beta_init_F)
INIT_COLUMNS = {
    "standard_error": "SE_init",
    "beta": "beta_init",
}

# Allele orientation check (printed in the terminal only, the output is not changed)
CHECK_ALLELES = True
BASE_ALLELE_COLUMNS = ("A0", "A1")                          # (other allele, tested allele)
INIT_ALLELE_COLUMNS = ("other_allele", "effect_allele")     # (other allele, effect allele)

# Column separator of both input files
INPUT_SEP = "\t"

# Text written for missing values (also recognized as missing in the input files)
MISSING_VALUE = "NA"


# =============================================================================
# FUNCTIONS
# =============================================================================

def load_table(path, sep, columns=None):
    """
    Read a table as text, so that the values are copied without any
    modification (no rounding, 'NA' kept as is). If columns are given,
    only these columns are read (in this order).
    """
    header = list(pd.read_csv(path, sep=sep, nrows=0).columns)

    if columns is not None:
        missing = [c for c in columns if c not in header]
        if missing:
            raise ValueError(f"Missing columns in {path}: {missing}")

    df = pd.read_csv(
        path,
        sep=sep,
        usecols=columns,
        dtype=str,
        keep_default_na=False,
        encoding="utf-8",
    )
    return df if columns is None else df[columns]


def is_missing(values):
    """True for the empty or 'NA' values of a text column."""
    return values.isna() | values.str.strip().isin(["", MISSING_VALUE])


def prepare_init(init, rsid_column, columns_map, suffix, allele_columns):
    """
    Rename the columns of the initial file and keep one row per rsID.
    Returns the table, the number of rows without rsID and the number of
    duplicated rsIDs removed.
    """
    renames = {rsid_column: BASE_RSID_COLUMN}
    renames.update({old: f"{new}_{suffix}" for old, new in columns_map.items()})
    renames.update({col: f"INIT_{col}" for col in allele_columns})   # temporary names
    init = init.rename(columns=renames)

    # Rows without rsID cannot be matched
    init[BASE_RSID_COLUMN] = init[BASE_RSID_COLUMN].str.strip()
    no_rsid = is_missing(init[BASE_RSID_COLUMN])
    init = init[~no_rsid]

    # Multi-allelic variants can have several rows: keep the first one (as before)
    duplicated = init.duplicated(subset=BASE_RSID_COLUMN, keep="first")
    init = init[~duplicated]

    return init, int(no_rsid.sum()), int(duplicated.sum())


def report_allele_orientation(matched, base_alleles, init_alleles):
    """
    Print how the alleles of the base file (A0/A1) match the alleles of the
    initial file (other/effect), for the variants found in both files.
    """
    a0, a1 = (matched[c].str.upper() for c in base_alleles)
    other, effect = (matched[f"INIT_{c}"].str.upper() for c in init_alleles)

    n_a1_effect = int(((a1 == effect) & (a0 == other)).sum())
    n_a0_effect = int(((a0 == effect) & (a1 == other)).sum())
    n_mismatch = len(matched) - n_a1_effect - n_a0_effect

    print(f"[RESULT] Allele orientation ({len(matched)} variants found in both files):")
    print(f"         {base_alleles[1]} = {init_alleles[1]}: {n_a1_effect}")
    print(f"         {base_alleles[0]} = {init_alleles[1]} (inverted): {n_a0_effect}")
    print(f"         different alleles: {n_mismatch}")

    if n_a1_effect > 0 and n_a0_effect > 0:
        print("[WARNING] Both orientations are present: for part of the variants, "
              "beta and beta_init have opposite signs.")


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    allele_columns = list(INIT_ALLELE_COLUMNS) if CHECK_ALLELES else []

    # 1. Base file (all columns)
    base = load_table(BASE_FILE, INPUT_SEP)
    if BASE_RSID_COLUMN not in base.columns:
        raise ValueError(f"Column '{BASE_RSID_COLUMN}' not found in {BASE_FILE}")
    base[BASE_RSID_COLUMN] = base[BASE_RSID_COLUMN].str.strip()
    print(f"[INFO] {len(base)} variants in {BASE_FILE.name}.")

    # 2. Initial file (only the rsID, the columns to add and the alleles)
    init_columns = [INIT_RSID_COLUMN, *INIT_COLUMNS.keys(), *allele_columns]
    init = load_table(INIT_FILE, INPUT_SEP, init_columns)
    print(f"[INFO] {len(init)} variants in {INIT_FILE.name}.")

    init, n_no_rsid, n_duplicates = prepare_init(
        init, INIT_RSID_COLUMN, INIT_COLUMNS, SEX, allele_columns)

    if n_no_rsid > 0:
        print(f"[WARNING] {n_no_rsid} row(s) without rsID in the initial file (ignored).")
    if n_duplicates > 0:
        print(f"[WARNING] {n_duplicates} duplicated rsID(s) in the initial file "
              f"(first row kept).")

    # 3. Add the initial columns to the base file by matching on rsID
    result = base.merge(init, on=BASE_RSID_COLUMN, how="left",
                        validate="many_to_one", indicator=True)
    found = result["_merge"] == "both"

    # 4. Report on the matching
    beta_init_column = f"beta_init_{SEX}"
    n_not_found = int((~found).sum())
    print(f"[RESULT] {int(found.sum())} variants found in the initial file.")

    if n_not_found > 0:
        print(f"[WARNING] {n_not_found} rsID(s) of the base file not found "
              f"in the initial file.")

    if beta_init_column in result.columns:
        n_missing_beta = int((found & is_missing(result[beta_init_column])).sum())
        if n_missing_beta > 0:
            print(f"[WARNING] {n_missing_beta} rsID(s) found but with a missing "
                  f"{beta_init_column}.")

    # 5. Allele orientation check (report only)
    if CHECK_ALLELES:
        report_allele_orientation(result[found], BASE_ALLELE_COLUMNS, INIT_ALLELE_COLUMNS)

    # 6. Save the result (temporary allele columns removed)
    temporary_columns = ["_merge"] + [f"INIT_{c}" for c in allele_columns]
    result = result.drop(columns=temporary_columns)
    result.to_csv(OUTPUT_FILE, sep="\t", index=False, na_rep=MISSING_VALUE, encoding="utf-8")
    print(f"[INFO] {len(result)} variants saved to {OUTPUT_FILE}")
    print(f"[INFO] Output columns: {list(result.columns)}")


if __name__ == "__main__":
    main()