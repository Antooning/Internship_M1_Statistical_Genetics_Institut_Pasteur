from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


# =============================================================================
# CONFIGURATION
# =============================================================================

# Main output of the variant script (one row per gene x variant)
INPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/merged_variants_in_genes_290926.tsv")

# Output directory of the Fst files
OUTPUT_DIR = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/fst_results_290926")

# Suffix added to every output file name (e.g. date)
OUTPUT_TAG = "290926"

# gnomAD populations used for the Fst (nfe and fin are considered separately)
FST_POPULATIONS = ["nfe", "fin", "afr", "amr", "eas"]

# Groups of populations for which a Fst is computed:
# every pair (nfe_fin, nfe_afr, ...) + one global Fst over all the populations
FST_GROUPS = {f"{a}_{b}": [a, b] for a, b in combinations(FST_POPULATIONS, 2)}
FST_GROUPS["global"] = list(FST_POPULATIONS)
FST_COLUMNS = [f"FST_{name}" for name in FST_GROUPS]

# A variant is used for a Fst only if its MAF is above this threshold
# in AT LEAST ONE of the populations of the group
FST_MAF_THRESHOLD = 1e-4

# Definition of "a variant with a Fst" (files 2 and 3):
#   None            -> at least one of the FST_* columns is non-NA
#   ["FST_global"]  -> the global Fst is non-NA
REQUIRED_FST_COLUMNS = None

# Columns identifying a variant, kept in the light file (file 3)
ID_COLUMNS = ["GENE", "GENE_SYMBOL", "rsID", "CHR", "POS", "REF", "ALT"]

# gnomAD columns needed for the Fst (AC and AN of each population)
POP_COUNT_COLUMNS = [f"{pop}_allele_{stat}" for pop in FST_POPULATIONS
                     for stat in ("count", "number")]

# All the gnomAD population columns (the Fst columns are placed right after them)
GNOMAD_POP_COLUMNS = [f"{pop}_allele_{stat}" for pop in FST_POPULATIONS
                      for stat in ("count", "number", "frequency")]


# =============================================================================
# FUNCTIONS
# =============================================================================

def load_variants(path):
    """Read the merged variants file and check the columns needed for the Fst."""
    df = pd.read_csv(
        path,
        sep="\t",
        dtype={"GENE": str, "GENE_SYMBOL": str, "rsID": str, "CHR": str,
               "REF": str, "ALT": str, "A0": str, "A1": str},
        na_values=["NA", "NaN", ""],
    )

    missing = set(["CHR", "POS", "REF", "ALT"] + POP_COUNT_COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {path}: {sorted(missing)}")

    # Fst columns already present (old version of the main script): recomputed here
    old_fst = [c for c in df.columns if c.startswith("FST_")]
    if old_fst:
        print(f"[WARNING] Existing Fst columns removed and recomputed: {old_fst}")
        df = df.drop(columns=old_fst)

    return df


def population_frequencies(df):
    """
    Frequency of the ALT allele in each population (AC / AN).
    NA if AN = 0 or missing. One column per population.
    """
    freqs = {}
    for pop in FST_POPULATIONS:
        ac = pd.to_numeric(df[f"{pop}_allele_count"], errors="coerce").astype(float)
        an = pd.to_numeric(df[f"{pop}_allele_number"], errors="coerce").astype(float)
        freqs[pop] = (ac / an).where(an > 0)
    return pd.DataFrame(freqs, index=df.index)


def fst_one_group(freqs, pops):
    """
    Wright's Fst of each variant for a group of populations, each population
    having the same weight (no sample-size weighting):
        Fst = (HT - HS) / HT
    NA if a frequency is missing in the group, or if the MAF is not above
    FST_MAF_THRESHOLD in at least one population of the group.
    """
    p = freqs[pops]

    p_bar = p.mean(axis=1)
    h_t = 2 * p_bar * (1 - p_bar)
    h_s = (2 * p * (1 - p)).mean(axis=1)

    maf = np.minimum(p, 1 - p)
    valid = (
        p.notna().all(axis=1)
        & (maf > FST_MAF_THRESHOLD).any(axis=1)
        & (h_t > 0)
    )
    return ((h_t - h_s) / h_t).where(valid)


def compute_fst(freqs):
    """Return a table with one column FST_<group> per group of populations."""
    return pd.DataFrame(
        {f"FST_{name}": fst_one_group(freqs, pops) for name, pops in FST_GROUPS.items()},
        index=freqs.index,
    )


def insert_after_gnomad_columns(df, new_cols):
    """Insert the new columns right after the last gnomAD population column."""
    pop_cols = [c for c in df.columns if c in GNOMAD_POP_COLUMNS]
    insert_at = df.columns.get_loc(pop_cols[-1]) + 1 if pop_cols else len(df.columns)
    return pd.concat([df.iloc[:, :insert_at], new_cols, df.iloc[:, insert_at:]], axis=1)


def has_fst(fst):
    """True for the variants considered as 'with a Fst' (see REQUIRED_FST_COLUMNS)."""
    if REQUIRED_FST_COLUMNS is None:
        return fst.notna().any(axis=1)
    return fst[REQUIRED_FST_COLUMNS].notna().all(axis=1)


def save(df, name):
    """Write a table in OUTPUT_DIR and print its size."""
    path = OUTPUT_DIR / f"{name}_{OUTPUT_TAG}.tsv"
    df.to_csv(path, sep="\t", index=False, na_rep="NA")
    print(f"[INFO] {len(df)} rows saved to {path}")


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # Input: merged file of the variant script
    variants = load_variants(INPUT_FILE)
    print(f"[INFO] {len(variants)} rows read from {INPUT_FILE}")

    # Frequencies and Fst of every variant
    freqs = population_frequencies(variants)
    fst = compute_fst(freqs)
    keep = has_fst(fst)

    # File 1: merged file with everything + Fst columns (all the variants)
    full = insert_after_gnomad_columns(variants, fst)
    save(full, "merged_variants_in_genes_with_fst")

    # File 2: same file, only the variants with a Fst
    save(full[keep], "merged_variants_in_genes_fst_only")

    # File 3: light file, only the variants with a Fst
    id_cols = [c for c in ID_COLUMNS if c in variants.columns]
    light = pd.concat(
        [variants[id_cols], freqs.add_prefix("AF_"), fst], axis=1
    )[keep]
    save(light, "fst_per_variant")

    # Number of variants with a Fst for each comparison
    print("\n[INFO] Number of variants with a Fst per comparison:")
    print(fst.notna().sum().to_string())


if __name__ == "__main__":
    main()