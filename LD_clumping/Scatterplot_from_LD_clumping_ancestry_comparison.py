import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats


# =============================================================================
# CONFIGURATION 
# =============================================================================

# Ancestry labels (used in the plot axes and output file names)
ANC1 = "EUR"
ANC2 = "EAS"

# Clumping results (PLINK .clumped format: CHR F SNP BP P TOTAL ...)
CLUMP_FILE_1 = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/EUR_290926/LD_clumping_EUR_5e-6_290926.clumped"
CLUMP_FILE_2 = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/EAS_290926/LD_clumping_EAS_5e-6_290926.clumped"

# Pre-clumping summary statistics (rsID A0 A1 N_eff_XXX Z_XXX SE_XXX beta_XXX)
PRECLUMP_FILE_1 = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_MVP_Hypertension-EUR_with_beta_SE.txt"
PRECLUMP_FILE_2 = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_MVP_Hypertension-EAS_with_beta_SE.txt"

# Maximum distance (in bp) between two lead variants to consider them matched
MAX_DIST_BP = 10_000

# If True, each variant is matched only once (to its closest partner).
# If False, every pair within MAX_DIST_BP is kept.
KEEP_CLOSEST_ONLY = True

# If the same rsID is a lead variant in both ancestries, align the alleles
# so that both betas refer to the same effect allele (flip sign if swapped).
ALIGN_SAME_SNP_ALLELES = True

# Plot appearance - choose your colours here
COLOR_SAME_SNP = "#48f038"      # pairs where both leads are the same rsID
COLOR_DIFFERENT_SNP = "#df6e11" # pairs of different rsIDs within the window
POINT_SIZE = 40
POINT_ALPHA = 0.8

# Outputs
OUTPUT_PLOT = f"/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/scatterplot_290926/beta_comparison_{ANC1}_vs_{ANC2}_5e-6_290926.png"
OUTPUT_TABLE = f"/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/scatterplot_290926/matched_variants_{ANC1}_vs_{ANC2}_5e-6_290926.tsv"


# =============================================================================
# FUNCTIONS
# =============================================================================

def load_clumped(path):
    """Read a PLINK .clumped file and keep only the useful columns."""
    # .clumped files are whitespace-aligned and may end with empty lines
    df = pd.read_csv(path, sep=r"\s+", usecols=["CHR", "SNP", "BP", "P"])
    df = df.dropna(subset=["CHR", "SNP", "BP"])
    # Harmonise chromosome labels (e.g. "chr1" -> "1") and positions
    df["CHR"] = df["CHR"].astype(str).str.replace("chr", "", case=False)
    df["BP"] = df["BP"].astype(int)
    return df


def load_preclump(path):
    """Read pre-clumping summary statistics and return rsID, alleles and beta."""
    df = pd.read_csv(path, sep=r"\s+")

    # The beta column name depends on the ancestry (beta_EUR, beta_AFR, ...)
    beta_cols = [c for c in df.columns if c.lower().startswith("beta")]
    if len(beta_cols) != 1:
        raise ValueError(f"Could not identify a unique beta column in {path}: {beta_cols}")

    df = df.rename(columns={beta_cols[0]: "BETA"})
    df = df[["rsID", "A0", "A1", "BETA"]].drop_duplicates(subset="rsID")
    return df


def find_pairs(clump1, clump2, max_dist, closest_only=True):
    """
    Find all pairs of lead variants (one from each ancestry) located on the
    same chromosome within max_dist bp of each other.
    """
    # Cartesian product restricted to identical chromosomes
    merged = clump1.merge(clump2, on="CHR", suffixes=("_1", "_2"))
    merged["DIST"] = (merged["BP_1"] - merged["BP_2"]).abs()
    pairs = merged[merged["DIST"] <= max_dist].copy()

    if closest_only:
        # Keep a one-to-one matching: closest partner first
        pairs = pairs.sort_values("DIST")
        pairs = pairs.drop_duplicates(subset="SNP_1")
        pairs = pairs.drop_duplicates(subset="SNP_2")

    return pairs.reset_index(drop=True)


def add_betas(pairs, pre1, pre2):
    """Attach the betas (and alleles) from the pre-clumping files to each pair."""
    pre1 = pre1.rename(columns={"rsID": "SNP_1", "A0": "A0_1", "A1": "A1_1", "BETA": "BETA_1"})
    pre2 = pre2.rename(columns={"rsID": "SNP_2", "A0": "A0_2", "A1": "A1_2", "BETA": "BETA_2"})

    out = pairs.merge(pre1, on="SNP_1", how="left")
    out = out.merge(pre2, on="SNP_2", how="left")

    n_missing = out[["BETA_1", "BETA_2"]].isna().any(axis=1).sum()
    if n_missing > 0:
        print(f"[WARNING] {n_missing} pair(s) dropped: beta not found in pre-clumping file(s).")
    out = out.dropna(subset=["BETA_1", "BETA_2"]).copy()

    out["SAME_SNP"] = out["SNP_1"] == out["SNP_2"]
    return out


def align_same_snp(df):
    """
    For pairs where the same rsID is the lead in both ancestries, make sure
    beta_2 refers to the same effect allele as beta_1 (flip sign if swapped).
    """
    same = df["SAME_SNP"]
    swapped = same & (df["A1_1"] == df["A0_2"]) & (df["A0_1"] == df["A1_2"])
    df.loc[swapped, "BETA_2"] = -df.loc[swapped, "BETA_2"]
    df["FLIPPED"] = swapped
    if swapped.sum() > 0:
        print(f"[INFO] {swapped.sum()} beta(s) flipped to align alleles.")
    return df


def plot_betas(df, anc1, anc2, output):
    """Scatterplot of beta (ancestry 1) vs beta (ancestry 2) with Pearson rho."""
    x = df["BETA_1"].values
    y = df["BETA_2"].values

    # Pearson correlation (p-value is computed but not shown on the plot)
    rho, pval = stats.pearsonr(x, y)

    fig, ax = plt.subplots(figsize=(7, 7))

    # Points: coloured according to whether the lead SNP is shared or not.
    # zorder=4 keeps the points drawn above the annotation box.
    same = df["SAME_SNP"].values
    ax.scatter(x[~same], y[~same], s=POINT_SIZE, alpha=POINT_ALPHA,
               color=COLOR_DIFFERENT_SNP, edgecolor="none", zorder=4,
               label=f"Different lead SNPs (≤ {MAX_DIST_BP // 1000} kb)")
    ax.scatter(x[same], y[same], s=POINT_SIZE, alpha=POINT_ALPHA,
               color=COLOR_SAME_SNP, edgecolor="none", zorder=4,
               label="Same lead SNP")

    # Reference lines at zero
    ax.axhline(0, color="grey", lw=0.8, ls="--", zorder=0)
    ax.axvline(0, color="grey", lw=0.8, ls="--", zorder=0)

    # Symmetric axis limits so both betas share the same scale
    lims = [min(x.min(), y.min()), max(x.max(), y.max())]
    pad = 0.05 * (lims[1] - lims[0])
    lims = [lims[0] - pad, lims[1] + pad]
    ax.set_xlim(lims)
    ax.set_ylim(lims)

    # Axis labels with the Greek letter beta
    ax.set_xlabel(rf"$\beta$ ({anc1})", fontsize=13)
    ax.set_ylabel(rf"$\beta$ ({anc2})", fontsize=13)

    # Pearson rho annotation (without p-value)
    ax.text(0.03, 0.97,
            rf"Pearson $\rho$ = {rho:.3f}" + f"\nn = {len(x)}",
            transform=ax.transAxes, va="top", ha="left", fontsize=11, zorder=3,
            bbox=dict(boxstyle="round", facecolor="white", edgecolor="lightgrey"))

    ax.set_title(rf"Comparison of lead variant $\beta$: {anc1} vs {anc2}", fontsize=13)
    ax.legend(loc="lower right", fontsize=9, frameon=True)

    fig.tight_layout()
    fig.savefig(output, dpi=300)
    plt.show()

    return rho, pval


# =============================================================================
# MAIN
# =============================================================================

def main():
    # 1. Load clumping results
    clump1 = load_clumped(CLUMP_FILE_1)
    clump2 = load_clumped(CLUMP_FILE_2)
    print(f"[INFO] {len(clump1)} lead variants in {ANC1}, {len(clump2)} in {ANC2}.")

    # 2. Load pre-clumping summary statistics
    pre1 = load_preclump(PRECLUMP_FILE_1)
    pre2 = load_preclump(PRECLUMP_FILE_2)

    # 3. Find lead variants within MAX_DIST_BP across ancestries
    pairs = find_pairs(clump1, clump2, MAX_DIST_BP, KEEP_CLOSEST_ONLY)
    print(f"[INFO] {len(pairs)} pair(s) found within {MAX_DIST_BP} bp.")

    if pairs.empty:
        print("[INFO] No matching pairs, nothing to plot.")
        return

    # 4. Retrieve betas
    df = add_betas(pairs, pre1, pre2)
    if ALIGN_SAME_SNP_ALLELES:
        df = align_same_snp(df)

    if len(df) < 3:
        print("[INFO] Fewer than 3 pairs with betas, Pearson correlation not meaningful.")
        return

    # 5. Save the matched table
    df.to_csv(OUTPUT_TABLE, sep="\t", index=False)
    print(f"[INFO] Matched variants written to {OUTPUT_TABLE}")

    # 6. Plot and compute Pearson rho
    rho, pval = plot_betas(df, ANC1, ANC2, OUTPUT_PLOT)
    print(f"[RESULT] Pearson rho = {rho:.4f} (p = {pval:.2e}, n = {len(df)})")
    print(f"[INFO] Plot saved to {OUTPUT_PLOT}")


if __name__ == "__main__":
    main()