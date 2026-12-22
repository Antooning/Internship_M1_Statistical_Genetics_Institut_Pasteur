from itertools import combinations
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")  # no display needed (cluster)
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory
import numpy as np
import pandas as pd


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Merged file with all variants and the betas of every ancestry (NA if absent)
MERGED_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_merged_290926/z_Hypertension_with_beta_SE_merged_per_ancestry_290926.tsv")

# Directory containing one gnomAD file per gene (e.g. O00519_gnomAD.tsv)
GENE_DIR = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/MORPH/res/variants_around_pharmaceutical_targets")

# Output directory (tables of variants found + summary per gene + barplot)
OUTPUT_DIR = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926")

# Suffix added to every output file name (e.g. date)
OUTPUT_TAG = "290926"

# Gene files are named "<GENE>_gnomAD.tsv": the gene name is the part before the suffix
GENE_FILE_SUFFIX = "_gnomAD.tsv"

# Files of the directory that must be skipped (Data_gnomAD.tsv contains all genes)
EXCLUDED_FILES = {"Data_gnomAD.tsv"}

# All ancestries present in the merged file
ANCESTRIES = ["EUR", "EAS", "AFR", "AMR"]

# Statistics of the merged file to report for each ancestry (column = <STAT>_<ANCESTRY>)
STAT_PREFIXES = ["beta", "SE", "Z", "N_eff"]

# Columns read from the gnomAD gene files (the other columns are very heavy)
GNOMAD_BASE_COLUMNS = ["locus", "alleles", "rsid", "allele_frequency", "vep"]

# Population-specific gnomAD columns to add to the final table
# (column = <POP>_<STAT>, e.g. nfe_allele_count)
GNOMAD_POPULATIONS = ["nfe", "fin", "afr", "amr", "eas"]
GNOMAD_POP_STATS = ["allele_count", "allele_number", "allele_frequency"]
GNOMAD_POP_COLUMNS = [f"{pop}_{stat}" for pop in GNOMAD_POPULATIONS for stat in GNOMAD_POP_STATS]

GNOMAD_COLUMNS = GNOMAD_BASE_COLUMNS + GNOMAD_POP_COLUMNS

# If True, only keep the variants whose alleles (A0/A1) match the gnomAD alleles
KEEP_ONLY_MATCHING_ALLELES = True

# --- Fst between gnomAD populations

# gnomAD populations used for the Fst (nfe and fin are considered separately).
# They must all be listed in GNOMAD_POPULATIONS.
FST_POPULATIONS = ["nfe", "fin", "afr", "amr", "eas"]

# Groups of populations for which a Fst is computed:
# every pair (nfe_fin, nfe_afr, ...) + one global Fst over all the populations
FST_GROUPS = {f"{a}_{b}": [a, b] for a, b in combinations(FST_POPULATIONS, 2)}
FST_GROUPS["global"] = list(FST_POPULATIONS)
FST_COLUMNS = [f"FST_{name}" for name in FST_GROUPS]

# A variant is used for a Fst only if its MAF is above this threshold
# in AT LEAST ONE of the populations of the group
FST_MAF_THRESHOLD = 1e-4

# --- Files per ancestry

# Renaming of the ancestry-specific columns in the per-ancestry files
# (e.g. beta_AFR -> BETA, SE_AFR -> SE, Z_AFR -> Z, N_eff_AFR -> N_eff)
ANCESTRY_STAT_RENAME = {"beta": "BETA", "SE": "SE", "Z": "Z", "N_eff": "N_eff"}

# A variant is kept in the file of an ancestry only if ALL these statistics are non-NA
REQUIRED_ANCESTRY_STATS = ["beta", "SE", "Z"]

# gnomAD populations kept in the file of each ancestry
# (the gnomAD columns of the other populations are removed;
#  the FST_* columns are always kept, as they compare several populations)
ANCESTRY_TO_GNOMAD_POPS = {
    "EUR": ["nfe", "fin"],
    "EAS": ["eas"],
    "AFR": ["afr"],
    "AMR": ["amr"],
}

# --- Barplot of the number of merged variants per gene, grouped by chromosome

# Formats of the barplot files
PLOT_FORMATS = ["png"]

# Order of the chromosomes on the x axis
CHROMOSOME_ORDER = [str(i) for i in range(1, 23)] + ["X", "Y"]

# If True, the chromosomes without any target gene are shown as empty zones
SHOW_EMPTY_CHROMOSOMES = True

# Colors of the bars, alternated from one chromosome to the next
CHROMOSOME_COLORS = ["steelblue", "darkorange"]

# Space (in bar widths) between two chromosomes
CHROMOSOME_GAP = 1

# Font size of the gene names (x axis) and of the counts above the bars
GENE_LABEL_FONTSIZE = 6

# If True, the number of variants is written above each bar
SHOW_VARIANT_COUNTS = True

# Optional correspondence UniProt -> gene symbol, used in the x axis labels
# (e.g. "O00519 (FAAH)"). Leave empty to only display the UniProt identifier.
TARGET_SYMBOLS = {
    # "O00519": "FAAH",
    # "P08588": "ADRB1",
}


# =============================================================================
# FUNCTIONS: DATA
# =============================================================================

def load_merged(path):
    """Read the merged file (all columns) and clean the rsID column."""
    df = pd.read_csv(
        path,
        sep="\t",
        dtype={"rsID": str, "A0": str, "A1": str},
        na_values=["NA", "NaN", ""],
    )

    if "rsID" not in df.columns:
        raise ValueError(f"Column 'rsID' not found in {path}")

    df["rsID"] = df["rsID"].str.strip()
    df = df.dropna(subset=["rsID"])
    return df.drop_duplicates(subset="rsID")


def list_gene_files(directory, suffix, excluded):
    """Return the sorted list of gene files, skipping the excluded ones."""
    files = [
        f for f in directory.glob(f"*{suffix}")
        if f.is_file() and f.name not in excluded
    ]
    return sorted(files)


def gene_name_from_file(path, suffix):
    """Extract the gene name from the file name (e.g. O00519_gnomAD.tsv -> O00519)."""
    return path.name[: -len(suffix)]


def parse_json_list(value):
    """Convert a JSON list stored as text (e.g. '["rs123"]') into a Python list."""
    if pd.isna(value) or value == "":
        return []
    try:
        return json.loads(value)
    except json.JSONDecodeError:
        return []


def load_gene_variants(path):
    """
    Read a gnomAD gene file and return one row per (rsID, REF, ALT) with
    its position, alleles, gnomAD allele frequencies (global and per population)
    and raw VEP annotation.
    """
    df = pd.read_csv(path, sep="\t", usecols=lambda c: c in GNOMAD_COLUMNS, dtype=str)

    # The base columns are mandatory
    missing = set(GNOMAD_BASE_COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {path}: {sorted(missing)}")

    # The population columns are optional: filled with NA if absent
    missing_pop = [c for c in GNOMAD_POP_COLUMNS if c not in df.columns]
    if missing_pop:
        print(f"[WARNING] {path.name}: missing population columns filled with NA: {missing_pop}")
        for c in missing_pop:
            df[c] = np.nan

    # rsid is a JSON list (can be empty or contain several rsIDs): one row per rsID
    df["rsID"] = df["rsid"].apply(parse_json_list)
    df = df.explode("rsID").dropna(subset=["rsID"])

    # alleles is a JSON list: ["REF", "ALT"]
    alleles = df["alleles"].apply(parse_json_list)
    df["REF"] = alleles.str[0]
    df["ALT"] = alleles.str[1]

    # locus is "chrN:position"
    chrom_pos = df["locus"].str.split(":", n=1, expand=True)
    df["CHR"] = chrom_pos[0].str.replace("chr", "", regex=False)
    df["POS"] = pd.to_numeric(chrom_pos[1], errors="coerce").astype("Int64")

    df["GNOMAD_AF"] = pd.to_numeric(df["allele_frequency"], errors="coerce")

    # Population columns: counts/numbers as integers, frequencies as floats
    for c in GNOMAD_POP_COLUMNS:
        values = pd.to_numeric(df[c], errors="coerce")
        df[c] = values if c.endswith("_frequency") else values.round().astype("Int64")

    columns = ["rsID", "CHR", "POS", "REF", "ALT", "GNOMAD_AF"] + GNOMAD_POP_COLUMNS + ["vep"]
    return df[columns].drop_duplicates(subset=["rsID", "REF", "ALT"])


def gene_location(gene_variants, gene_name):
    """
    Return (chromosome, median position) of a gene window, computed from all the
    variants of its gnomAD file (so it is also known for genes without any hit).
    """
    if gene_variants.empty:
        return np.nan, np.nan

    chroms = gene_variants["CHR"].dropna()
    if chroms.nunique() > 1:
        print(f"[WARNING] {gene_name}: variants on several chromosomes {sorted(chroms.unique())}, "
              f"the most frequent one is used.")
    chrom = chroms.mode().iloc[0] if not chroms.empty else np.nan

    positions = gene_variants["POS"].dropna()
    position = int(positions.median()) if not positions.empty else np.nan
    return chrom, position


def extract_vep_annotation(vep_text):
    """
    Return (gene_symbol, most_severe_consequence) from the VEP JSON annotation.
    The gene symbol is taken from the canonical transcript when available.
    """
    try:
        vep = json.loads(vep_text)
    except (TypeError, json.JSONDecodeError):
        return pd.Series([np.nan, np.nan])

    consequence = vep.get("most_severe_consequence")
    transcripts = vep.get("transcript_consequences") or []

    canonical = [t for t in transcripts if t.get("canonical") == 1]
    chosen = canonical or transcripts
    symbol = chosen[0].get("gene_symbol") if chosen else np.nan

    return pd.Series([symbol, consequence])


def allele_orientation(df):
    """
    Compare the alleles of the merged file (A0/A1) with the gnomAD alleles (REF/ALT):
    'same', 'swapped' (same alleles, inverted order) or 'mismatch'.
    """
    a0, a1 = df["A0"].str.upper(), df["A1"].str.upper()
    ref, alt = df["REF"].str.upper(), df["ALT"].str.upper()

    conditions = [(a0 == ref) & (a1 == alt), (a0 == alt) & (a1 == ref)]
    return np.select(conditions, ["same", "swapped"], default="mismatch")


def find_variants_in_gene(merged, gene_variants, gene_name):
    """Return the variants of the merged file present in the gene file, annotated."""
    hits = gene_variants.merge(merged, on="rsID", how="inner")
    if hits.empty:
        return hits

    hits.insert(0, "GENE", gene_name)
    hits["ALLELE_ORIENTATION"] = allele_orientation(hits)

    # VEP parsing is slow: only done on the variants found
    hits[["GENE_SYMBOL", "CONSEQUENCE"]] = hits["vep"].apply(extract_vep_annotation)
    return hits.drop(columns="vep")


def order_columns(df):
    """
    Put the main columns first, then the gnomAD population columns, the Fst
    columns, and the statistics grouped by type and ancestry.
    """
    main_cols = ["GENE", "GENE_SYMBOL", "rsID", "CHR", "POS", "REF", "ALT", "A0", "A1",
                 "ALLELE_ORIENTATION", "CONSEQUENCE", "GNOMAD_AF"]
    stat_cols = [f"{stat}_{anc}" for stat in STAT_PREFIXES for anc in ANCESTRIES]

    ordered = [c for c in main_cols + GNOMAD_POP_COLUMNS + FST_COLUMNS + stat_cols
               if c in df.columns]
    remaining = [c for c in df.columns if c not in ordered]
    return df[ordered + remaining]


# =============================================================================
# FUNCTIONS: FST
# =============================================================================

def check_fst_populations():
    """Stop if a population used for the Fst is not among the gnomAD populations read."""
    unknown = set(FST_POPULATIONS) - set(GNOMAD_POPULATIONS)
    if unknown:
        raise ValueError(f"FST_POPULATIONS contains populations that are not in "
                         f"GNOMAD_POPULATIONS: {sorted(unknown)}")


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


def add_fst_columns(results):
    """Add one column FST_<group> per group of populations (computed from the gnomAD AC and AN)."""
    freqs = population_frequencies(results)
    for name, pops in FST_GROUPS.items():
        results[f"FST_{name}"] = fst_one_group(freqs, pops)

    print("[INFO] Number of variants with a Fst per comparison:")
    print(results[FST_COLUMNS].notna().sum().to_string())
    return results


# =============================================================================
# FUNCTIONS: FILES PER ANCESTRY
# =============================================================================

def gnomad_columns_to_drop(anc):
    """
    Return the gnomAD population columns that must be removed from the file of an
    ancestry (all the populations that are not associated with this ancestry).
    """
    pops = ANCESTRY_TO_GNOMAD_POPS.get(anc)
    if pops is None:
        print(f"[WARNING] {anc}: no entry in ANCESTRY_TO_GNOMAD_POPS, "
              f"all the gnomAD populations are kept.")
        return set()

    unknown = set(pops) - set(GNOMAD_POPULATIONS)
    if unknown:
        print(f"[WARNING] {anc}: populations {sorted(unknown)} not in GNOMAD_POPULATIONS.")

    kept = {f"{pop}_{stat}" for pop in pops for stat in GNOMAD_POP_STATS}
    return set(GNOMAD_POP_COLUMNS) - kept


def split_by_ancestry(results, output_dir, tag):
    """
    Write one file per ancestry containing the variants that have a value for all
    the REQUIRED_ANCESTRY_STATS in this ancestry. The ancestry-specific columns are
    renamed (beta_AFR -> BETA, ...), the columns of the other ancestries are removed,
    and only the gnomAD populations associated with the ancestry are kept.
    The FST_* columns are kept in every file.
    """
    for anc in ANCESTRIES:
        required = [f"{stat}_{anc}" for stat in REQUIRED_ANCESTRY_STATS]
        missing = [c for c in required if c not in results.columns]
        if missing:
            print(f"[WARNING] {anc}: missing columns {missing}, no file written for this ancestry.")
            continue

        # Columns of the other ancestries (e.g. *_EUR, *_EAS, *_AMR for AFR)
        other_suffixes = tuple(f"_{a}" for a in ANCESTRIES if a != anc)

        # gnomAD columns of the populations not associated with this ancestry
        drop_gnomad = gnomad_columns_to_drop(anc)

        keep_cols = [
            c for c in results.columns
            if not c.endswith(other_suffixes) and c not in drop_gnomad
        ]

        # Keep only the variants with beta, SE and Z available for this ancestry
        has_stats = results[required].notna().all(axis=1)
        anc_table = results.loc[has_stats, keep_cols].copy()

        # Rename beta_AFR -> BETA, SE_AFR -> SE, ...
        rename = {f"{stat}_{anc}": new for stat, new in ANCESTRY_STAT_RENAME.items()}
        anc_table = anc_table.rename(columns=rename)

        anc_file = output_dir / f"merged_variants_in_genes_{anc}_{tag}.tsv"
        anc_table.to_csv(anc_file, sep="\t", index=False, na_rep="NA")
        print(f"[INFO] {anc}: {len(anc_table)} variant(s) "
              f"({anc_table['GENE'].nunique()} gene(s)) saved to {anc_file}")


# =============================================================================
# FUNCTIONS: BARPLOT
# =============================================================================

def gene_label(gene):
    """Label of a gene on the x axis: UniProt ID (+ symbol if known)."""
    symbol = TARGET_SYMBOLS.get(gene)
    return f"{gene} ({symbol})" if symbol else str(gene)


def plot_variants_per_chromosome(summary, path_base):
    """
    Barplot: one bar per target gene (y = number of merged variants found), the
    genes being grouped in one zone per chromosome (1 -> 22, X, Y) and sorted by
    position inside each chromosome.
    """
    table = summary.dropna(subset=["CHR"]).copy()
    table["CHR"] = table["CHR"].astype(str)

    unknown = set(table["CHR"]) - set(CHROMOSOME_ORDER)
    if unknown:
        print(f"[WARNING] Chromosomes not in CHROMOSOME_ORDER (genes ignored): {sorted(unknown)}")
    table = table[table["CHR"].isin(CHROMOSOME_ORDER)]

    if table.empty:
        print("[WARNING] No gene to plot for the chromosome barplot.")
        return

    table["CHR_RANK"] = table["CHR"].map({c: i for i, c in enumerate(CHROMOSOME_ORDER)})
    table = table.sort_values(["CHR_RANK", "GENE_POS"])

    present = set(table["CHR"])
    chromosomes = [c for c in CHROMOSOME_ORDER if SHOW_EMPTY_CHROMOSOMES or c in present]

    # x position of every bar, with a gap between two chromosomes
    bars = []    # (x, gene, n_variants, color)
    zones = []   # (chromosome, x_start, x_end)
    x = 0
    for k, chrom in enumerate(chromosomes):
        sub = table[table["CHR"] == chrom]
        color = CHROMOSOME_COLORS[k % len(CHROMOSOME_COLORS)]
        start = x
        for gene, n_var in zip(sub["GENE"], sub["N_FOUND_IN_MERGED"]):
            bars.append((x, gene, int(n_var), color))
            x += 1
        if sub.empty:
            x += 1  # empty chromosome: zone of the width of one bar
        zones.append((chrom, start - 0.5, x - 0.5))
        x += CHROMOSOME_GAP

    xs = [b[0] for b in bars]
    heights = [b[2] for b in bars]

    fig, ax = plt.subplots(figsize=(max(12, 0.22 * x), 6))

    # Background bands (one per chromosome, alternately grey / white) and chromosome names
    half_gap = CHROMOSOME_GAP / 2
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    for k, (chrom, x0, x1) in enumerate(zones):
        if k % 2 == 0:
            ax.axvspan(x0 - half_gap, x1 + half_gap, color="whitesmoke", zorder=0)
        ax.text((x0 + x1) / 2, 1.01, chrom, transform=trans,
                ha="center", va="bottom", fontweight="bold")

    # One bar per gene
    ax.bar(xs, heights, width=0.8, color=[b[3] for b in bars],
           edgecolor="black", linewidth=0.3, zorder=2)

    if SHOW_VARIANT_COUNTS:
        for xb, h in zip(xs, heights):
            ax.text(xb, h, f" {h}", ha="center", va="bottom", rotation=90,
                    fontsize=GENE_LABEL_FONTSIZE)

    # Gene names under the bars
    ax.set_xticks(xs)
    ax.set_xticklabels([gene_label(b[1]) for b in bars], rotation=90,
                       fontsize=GENE_LABEL_FONTSIZE)

    ax.set_xlim(zones[0][1] - half_gap, zones[-1][2] + half_gap)
    ax.set_ylim(0, max(max(heights), 1) * 1.15)
    ax.set_xlabel("Target gene (grouped by chromosome)")
    ax.set_ylabel("Number of merged variants")
    ax.set_title(f"Merged variants per target gene and chromosome (n = {len(bars)} genes)",
                 pad=25)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()

    for fmt in PLOT_FORMATS:
        fig.savefig(f"{path_base}.{fmt}", dpi=300)
        print(f"[INFO] Barplot saved to {path_base}.{fmt}")
    plt.close(fig)


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    check_fst_populations()

    # 1. Variants and betas of all ancestries from the merged file
    merged = load_merged(MERGED_FILE)
    print(f"[INFO] {len(merged)} variants in the merged file.")

    # 2. List of the gene files (Data_gnomAD.tsv is skipped)
    gene_files = list_gene_files(GENE_DIR, GENE_FILE_SUFFIX, EXCLUDED_FILES)
    print(f"[INFO] {len(gene_files)} gene files found in {GENE_DIR}.")

    if not gene_files:
        raise ValueError(f"No file ending with '{GENE_FILE_SUFFIX}' found in {GENE_DIR}.")

    # 3. Search the merged variants in each gene file
    all_hits = []
    summary_rows = []
    for gene_file in gene_files:
        gene_name = gene_name_from_file(gene_file, GENE_FILE_SUFFIX)
        gene_variants = load_gene_variants(gene_file)
        chrom, position = gene_location(gene_variants, gene_name)
        hits = find_variants_in_gene(merged, gene_variants, gene_name)

        if KEEP_ONLY_MATCHING_ALLELES and not hits.empty:
            hits = hits[hits["ALLELE_ORIENTATION"] != "mismatch"]

        print(f"[RESULT] {gene_name}: {len(hits)} variant(s) found "
              f"among {len(gene_variants)} gnomAD variants.")

        symbol = hits["GENE_SYMBOL"].dropna().mode() if not hits.empty else pd.Series(dtype=str)
        summary_rows.append({
            "GENE": gene_name,
            "GENE_SYMBOL": symbol.iloc[0] if not symbol.empty else "NA",
            "CHR": chrom,
            "GENE_POS": position,
            "N_GNOMAD_VARIANTS": len(gene_variants),
            "N_FOUND_IN_MERGED": len(hits),
        })

        if not hits.empty:
            all_hits.append(hits)

    # 4. Table of all the variants found (one row per gene x variant), with the Fst
    if all_hits:
        results = pd.concat(all_hits, ignore_index=True)
        results = add_fst_columns(results)
        results = order_columns(results).sort_values(["GENE", "POS"])
    else:
        print("[WARNING] No variant of the merged file was found in the gene files.")
        results = pd.DataFrame(columns=["GENE", "rsID"])

    results_file = OUTPUT_DIR / f"merged_variants_in_genes_{OUTPUT_TAG}.tsv"
    results.to_csv(results_file, sep="\t", index=False, na_rep="NA")
    print(f"[INFO] {len(results)} rows saved to {results_file}")

    # 4b. One file per ancestry (only the variants with beta/SE/Z for this ancestry)
    split_by_ancestry(results, OUTPUT_DIR, OUTPUT_TAG)

    # 5. Summary table (number of variants found per gene)
    summary = pd.DataFrame(summary_rows)
    summary["GENE_POS"] = summary["GENE_POS"].astype("Int64")
    summary_file = OUTPUT_DIR / f"summary_variants_per_gene_{OUTPUT_TAG}.tsv"
    summary.to_csv(summary_file, sep="\t", index=False, na_rep="NA")
    print(f"[INFO] Summary saved to {summary_file}")
    print(summary.to_string(index=False))

    # 6. Barplot of the number of merged variants per target gene, by chromosome
    plot_variants_per_chromosome(summary,
                                 OUTPUT_DIR / f"barplot_variants_per_chromosome_{OUTPUT_TAG}")


if __name__ == "__main__":
    main()