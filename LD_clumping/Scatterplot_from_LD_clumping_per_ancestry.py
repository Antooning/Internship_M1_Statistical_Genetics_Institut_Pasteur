from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Ancestry of the clumped file (its betas are plotted on the X axis)
REF_ANCESTRY = "AMR"

# Input clumped file (PLINK .clumped format: CHR F SNP BP P TOTAL ...)
CLUMP_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/AMR_290926/LD_clumping_AMR_5e-8_290926.clumped")

# Merged file with all variants and the betas of every ancestry (NA if absent)
MERGED_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_merged_290926/z_Hypertension_with_beta_SE_merged_per_ancestry_290926.tsv")

# Output directory (plots, combined plot, tables)
OUTPUT_DIR = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/LD_clumping_results_290926/per_ancestry_290926/scatterplot_LD_clumping_per_ancestry_290926/AMR_290926")

# Suffix added to every output file name (e.g. threshold and date)
OUTPUT_TAG = "5e-8_290926"

# All ancestries present in the merged file
ANCESTRIES = ["EUR", "EAS", "AFR", "AMR"]

# Plot appearance - one colour per ancestry plotted on the Y axis
COLORS = {
    "EUR": "#1f77b4",
    "EAS": "#48f038",
    "AFR": "#df6e11",
    "AMR": "#9467bd",
}
POINT_SIZE = 40
POINT_ALPHA = 0.8


# =============================================================================
# FUNCTIONS
# =============================================================================

def load_clumped(path):
    """Read a PLINK .clumped file and keep the lead variants (SNP, CHR, BP, P)."""
    # .clumped files are whitespace-aligned and may end with empty lines
    df = pd.read_csv(path, sep=r"\s+", usecols=["CHR", "SNP", "BP", "P"], dtype={"SNP": str})
    df = df.dropna(subset=["SNP"])
    df["SNP"] = df["SNP"].str.strip()
    return df.drop_duplicates(subset="SNP")


def load_merged(path, ancestries):
    """Read the merged file, keeping only rsID and the beta column of each ancestry."""
    beta_cols = [f"beta_{anc}" for anc in ancestries]
    wanted = {"rsID", *beta_cols}

    df = pd.read_csv(
        path,
        sep="\t",
        usecols=lambda c: c in wanted,
        dtype={"rsID": str},
        na_values=["NA", "NaN", ""],
    )

    missing = wanted - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {path}: {sorted(missing)}")

    df["rsID"] = df["rsID"].str.strip()
    for col in beta_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    return df.drop_duplicates(subset="rsID")


def compute_pearson(x, y):
    """Return (r, p-value), or (NaN, NaN) if there are too few or constant values."""
    if len(x) < 3 or np.unique(x).size < 2 or np.unique(y).size < 2:
        return np.nan, np.nan
    return stats.pearsonr(x, y)


def draw_scatter(ax, data, ref, other):
    """
    Draw beta_REF vs beta_OTHER on the given axis, using only the variants
    with a non-missing beta in both ancestries. Returns (r, p, n).
    """
    sub = data.dropna(subset=[f"beta_{ref}", f"beta_{other}"])
    x = sub[f"beta_{ref}"].values
    y = sub[f"beta_{other}"].values
    n = len(x)

    r, p = compute_pearson(x, y)

    # Points (zorder=4 keeps them above the annotation box)
    ax.scatter(x, y, s=POINT_SIZE, alpha=POINT_ALPHA,
               color=COLORS.get(other, "grey"), edgecolor="none", zorder=4)

    # Reference lines at zero
    ax.axhline(0, color="grey", lw=0.8, ls="--", zorder=0)
    ax.axvline(0, color="grey", lw=0.8, ls="--", zorder=0)

    # Same limits on both axes so both betas share the same scale
    if n > 0:
        lims = [min(x.min(), y.min()), max(x.max(), y.max())]
        pad = 0.05 * (lims[1] - lims[0]) if lims[1] > lims[0] else 0.01
        lims = [lims[0] - pad, lims[1] + pad]
        ax.set_xlim(lims)
        ax.set_ylim(lims)

    # Axis labels with the Greek letter beta
    ax.set_xlabel(rf"$\beta$ ({ref})", fontsize=13)
    ax.set_ylabel(rf"$\beta$ ({other})", fontsize=13)

    # Pearson rho annotation (no p-value on the plot)
    corr_label = (r"Pearson $\rho$ undefined" if np.isnan(r)
                  else rf"Pearson $\rho$ = {r:.3f}")
    ax.text(0.03, 0.97, corr_label + f"\nn = {n}",
            transform=ax.transAxes, va="top", ha="left", fontsize=11, zorder=3,
            bbox=dict(boxstyle="round", facecolor="white", edgecolor="lightgrey"))

    ax.set_title(rf"$\beta$ {ref} vs $\beta$ {other}", fontsize=13)

    return r, p, n


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    ref = REF_ANCESTRY
    others = [a for a in ANCESTRIES if a != ref]

    # 1. Lead variants of the reference ancestry
    clump = load_clumped(CLUMP_FILE)
    print(f"[INFO] {len(clump)} lead variants in the {ref} clumping file.")

    # 2. Betas of all ancestries from the merged file
    merged = load_merged(MERGED_FILE, ANCESTRIES)
    print(f"[INFO] {len(merged)} variants in the merged file.")

    # 3. Keep only the clumped variants
    data = clump.merge(merged, left_on="SNP", right_on="rsID", how="inner").drop(columns="rsID")

    n_not_found = len(clump) - len(data)
    if n_not_found > 0:
        print(f"[WARNING] {n_not_found} lead variant(s) not found in the merged file.")

    data = data.dropna(subset=[f"beta_{ref}"])
    print(f"[INFO] {len(data)} lead variants with beta_{ref}.")

    if data.empty:
        raise ValueError("No clumped variant found in the merged file: check the rsIDs.")

    # 4. Save the table of betas for all ancestries
    table_file = OUTPUT_DIR / f"clumped_{ref}_betas_all_ancestries_{OUTPUT_TAG}.tsv"
    cols = ["SNP", "CHR", "BP", "P"] + [f"beta_{a}" for a in ANCESTRIES]
    data[cols].to_csv(table_file, sep="\t", index=False, na_rep="NA")
    print(f"[INFO] Table saved to {table_file}")

    # 5. One figure per other ancestry
    summary_rows = []
    for other in others:
        fig, ax = plt.subplots(figsize=(7, 7))
        r, p, n = draw_scatter(ax, data, ref, other)
        fig.tight_layout()
        plot_file = OUTPUT_DIR / f"beta_{ref}_vs_{other}_{OUTPUT_TAG}.png"
        fig.savefig(plot_file, dpi=300, bbox_inches="tight")
        plt.close(fig)

        print(f"[RESULT] {ref} vs {other}: Pearson r = {r:.4f} (p = {p:.2e}, n = {n})")
        summary_rows.append({"REFERENCE": ref, "OTHER": other,
                             "N": n, "PEARSON_R": r, "P_VALUE": p})

    # 6. Combined figure (all comparisons side by side)
    fig, axes = plt.subplots(1, len(others), figsize=(6 * len(others), 6), squeeze=False)
    for ax, other in zip(axes[0], others):
        draw_scatter(ax, data, ref, other)
    fig.suptitle(rf"Clumped lead variants ({ref}): $\beta$ comparison", fontsize=14)
    fig.tight_layout()
    panel_file = OUTPUT_DIR / f"beta_{ref}_vs_all_{OUTPUT_TAG}.png"
    fig.savefig(panel_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[INFO] Combined figure saved to {panel_file}")

    # 7. Summary table of the correlations
    summary = pd.DataFrame(summary_rows)
    summary_file = OUTPUT_DIR / f"pearson_summary_{ref}_{OUTPUT_TAG}.tsv"
    summary.to_csv(summary_file, sep="\t", index=False, na_rep="NA")
    print(f"[INFO] Correlation summary saved to {summary_file}")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()