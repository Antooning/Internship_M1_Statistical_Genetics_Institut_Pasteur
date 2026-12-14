from pathlib import Path
import re

import numpy as np
import pandas as pd


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Variants reported in the article (ODS file, read with the odfpy package)
ARTICLE_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/data/Data_article_Yang_et_al.ods")

# Sheet of the ODS file to read (0 = first sheet, or the sheet name)
ARTICLE_SHEET = 0

# Variants of the Cochran test (tab-separated file)
COCHRAN_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_011026/cochran_test_results_011026/res_cochran_sex_011026/variants_pQ_inf_egal_5e_6_sex_011026.tsv")

# Maximum distance (in bp) between an article variant and a Cochran variant
MAX_DISTANCE = 1_000_000

# Output directory and file (the file name contains the distance)
OUTPUT_DIR = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_011026/cochran_test_results_011026/res_cochran_sex_011026")
OUTPUT_FILE = OUTPUT_DIR / f"matches_{MAX_DISTANCE}bp.tsv"

# Column names of each file: variant identifier, chromosome and position
ARTICLE_COLUMNS = {"id": "SNP", "chrom": "Chrom", "pos": "Pos"}
COCHRAN_COLUMNS = {"id": "ID", "chrom": "CHR", "pos": "POS"}

# Other columns copied to the output (e.g. ["pQ"]), named article_<col> / cochran_<col>
ARTICLE_EXTRA_COLUMNS = []
COCHRAN_EXTRA_COLUMNS = []

# Prefixes of the output columns for each file
ARTICLE_PREFIX = "article"
COCHRAN_PREFIX = "cochran"

# Number of matches printed in the terminal at the end
N_ROWS_SHOWN = 20


# =============================================================================
# FUNCTIONS
# =============================================================================

def normalize_chromosome(value):
    """Convert values such as 'chr10', '10' or '10q24.32' to '10' ('MT' becomes 'M')."""
    if pd.isna(value):
        return None

    text = re.sub(r"^CHR", "", str(value).strip().upper())

    # 1, 2, ..., 22, X, Y, M or MT at the start of the text
    match = re.match(r"^(MT|M|X|Y|\d+)", text)
    if match is None:
        return None

    chromosome = match.group(1)
    return "M" if chromosome == "MT" else chromosome


def check_columns(df, columns, path):
    """Stop if some of the given columns are not in the table."""
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns in {path}: {missing}. "
                         f"Columns found: {list(df.columns)}")


def load_article(path, sheet):
    """Read the article file (ODS) and remove the spaces around the column names."""
    df = pd.read_excel(path, sheet_name=sheet, engine="odf")
    df.columns = df.columns.astype(str).str.strip()
    return df


def load_cochran(path):
    """
    Read the Cochran file as text (extra columns copied without rounding)
    and remove the spaces around the column names.
    """
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df.columns = df.columns.astype(str).str.strip()
    return df


def prepare_variants(df, columns, extra_columns, prefix):
    """
    Return a table with the variant identifier, the normalized chromosome, the
    position and the extra columns, named for the output (e.g. article_SNP,
    chromosome, article_position). Rows with an invalid chromosome or position
    are removed. Returns the table and the number of rows removed.
    """
    table = pd.DataFrame({
        f"{prefix}_{columns['id']}": df[columns["id"]],
        "chromosome": df[columns["chrom"]].apply(normalize_chromosome),
        f"{prefix}_position": pd.to_numeric(df[columns["pos"]], errors="coerce"),
    })
    for col in extra_columns:
        table[f"{prefix}_{col}"] = df[col]

    invalid = table["chromosome"].isna() | table[f"{prefix}_position"].isna()
    table = table[~invalid].copy()
    table[f"{prefix}_position"] = table[f"{prefix}_position"].astype("int64")

    return table, int(invalid.sum())


def find_matches(article, cochran, max_distance):
    """
    For each article variant, return the Cochran variants on the same chromosome
    within +/- max_distance bp (one row per pair of variants).
    """
    article_pos = f"{ARTICLE_PREFIX}_position"
    cochran_pos = f"{COCHRAN_PREFIX}_position"

    # Cochran variants sorted by position, chromosome by chromosome
    cochran_by_chromosome = {
        chrom: group.sort_values(cochran_pos).reset_index(drop=True)
        for chrom, group in cochran.groupby("chromosome")
    }

    matches = []
    for chrom, article_chrom in article.groupby("chromosome"):
        if chrom not in cochran_by_chromosome:
            continue

        group = cochran_by_chromosome[chrom]
        positions = group[cochran_pos].to_numpy()

        # Start and end of the window of each article variant (binary search)
        starts = np.searchsorted(positions, article_chrom[article_pos] - max_distance, side="left")
        ends = np.searchsorted(positions, article_chrom[article_pos] + max_distance, side="right")

        for (_, variant), start, end in zip(article_chrom.iterrows(), starts, ends):
            if start == end:
                continue
            window = group.iloc[start:end].drop(columns="chromosome")
            matches.append(window.assign(**variant.to_dict()))

    if not matches:
        return pd.DataFrame()

    results = pd.concat(matches, ignore_index=True)
    results["distance_bp"] = (results[cochran_pos] - results[article_pos]).abs()
    return results


def order_columns(results):
    """Main columns first (same order as before), then same_ID and the extra columns."""
    article_id = f"{ARTICLE_PREFIX}_{ARTICLE_COLUMNS['id']}"
    cochran_id = f"{COCHRAN_PREFIX}_{COCHRAN_COLUMNS['id']}"

    main_cols = [article_id, "chromosome", f"{ARTICLE_PREFIX}_position",
                 cochran_id, f"{COCHRAN_PREFIX}_position", "distance_bp", "same_ID"]
    extra_cols = ([f"{ARTICLE_PREFIX}_{c}" for c in ARTICLE_EXTRA_COLUMNS]
                  + [f"{COCHRAN_PREFIX}_{c}" for c in COCHRAN_EXTRA_COLUMNS])

    if results.empty:
        return pd.DataFrame(columns=main_cols + extra_cols)

    # True when both files report the same variant identifier (e.g. same rsID)
    results["same_ID"] = (results[article_id].astype(str).str.strip()
                          == results[cochran_id].astype(str).str.strip())

    return results[main_cols + extra_cols].sort_values([article_id, "distance_bp"])


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Article variants
    article_raw = load_article(ARTICLE_FILE, ARTICLE_SHEET)
    check_columns(article_raw, [*ARTICLE_COLUMNS.values(), *ARTICLE_EXTRA_COLUMNS], ARTICLE_FILE)
    article, n_invalid = prepare_variants(article_raw, ARTICLE_COLUMNS,
                                          ARTICLE_EXTRA_COLUMNS, ARTICLE_PREFIX)
    print(f"[INFO] {len(article)} variants in {ARTICLE_FILE.name}.")
    if n_invalid > 0:
        print(f"[WARNING] {n_invalid} article row(s) with an invalid chromosome "
              f"or position (ignored).")

    # 2. Cochran variants
    cochran_raw = load_cochran(COCHRAN_FILE)
    check_columns(cochran_raw, [*COCHRAN_COLUMNS.values(), *COCHRAN_EXTRA_COLUMNS], COCHRAN_FILE)
    cochran, n_invalid = prepare_variants(cochran_raw, COCHRAN_COLUMNS,
                                          COCHRAN_EXTRA_COLUMNS, COCHRAN_PREFIX)
    print(f"[INFO] {len(cochran)} variants in {COCHRAN_FILE.name}.")
    if n_invalid > 0:
        print(f"[WARNING] {n_invalid} Cochran row(s) with an invalid chromosome "
              f"or position (ignored).")

    # 3. Cochran variants within +/- MAX_DISTANCE bp of each article variant
    results = order_columns(find_matches(article, cochran, MAX_DISTANCE))

    # 4. Report
    if results.empty:
        print(f"[WARNING] No match found within {MAX_DISTANCE} bp.")
    else:
        article_id = f"{ARTICLE_PREFIX}_{ARTICLE_COLUMNS['id']}"
        cochran_id = f"{COCHRAN_PREFIX}_{COCHRAN_COLUMNS['id']}"
        print(f"[RESULT] {len(results)} match(es) within {MAX_DISTANCE} bp.")
        print(f"[RESULT] {results[article_id].nunique()} / {len(article)} article variants "
              f"with at least one Cochran variant nearby.")
        print(f"[RESULT] {results[cochran_id].nunique()} / {len(cochran)} Cochran variants "
              f"close to at least one article variant.")
        print(f"[RESULT] {int(results['same_ID'].sum())} match(es) with the same identifier.")

    # 5. Save the matches (header only if no match)
    results.to_csv(OUTPUT_FILE, sep="\t", index=False, na_rep="NA")
    print(f"[INFO] Matches saved to {OUTPUT_FILE}")

    if not results.empty:
        print(results.head(N_ROWS_SHOWN).to_string(index=False))


if __name__ == "__main__":
    main()