from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Sex of the clumped file (its betas are plotted on the X axis)
REF_SEX = "F"

# Input clumped file (PLINK .clumped format: CHR F SNP BP P TOTAL ...)
CLUMP_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_011026/LD_clumping_results_011026/per_sex_011026/F_011026/LD_clumping_F_5e-4_011026.clumped")

# Merged file with all variants and the betas of both sexes (NA if absent)
MERGED_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_011026/data_merged_011026/z_Hypertension_with_beta_SE_merged_per_sex_011026.tsv")

# Output directory (plot and tables), created next to the clumped file
OUTPUT_DIR = CLUMP_FILE.parent / f"scatterplot_from_LD_clumping_{REF_SEX}"

# Suffix added to every output file name (e.g. threshold and date)
OUTPUT_TAG = "5e-4_011026"

# Both sexes present in the merged file (column names: beta_F, beta_M)
SEXES = ["F", "M"]

# Plot appearance - one colour per sex plotted on the Y axis
COLORS = {
    "F": "#d62728",
    "M": "#1f77b4",
}
POINT_SIZE = 40
POINT_ALPHA = 0.8


# =============================================================================
# FUNCTIONS
# =============================================================================

def other_sex(ref, sexes):
    """Return the sex compared with the reference one (the other value of the list)."""
    if len(sexes) != 2 or ref not in sexes:
        raise ValueError(f"SEXES must contain exactly 2 values including REF_SEX "
                         f"(REF_SEX = {ref}, SEXES = {sexes}).")
    return [s for s in sexes if s != ref][0]


def load_clumped(path):
    """Read a PLINK .clumped file and keep the lead variants (SNP, CHR, BP, P)."""
    # .clumped files are whitespace-aligned and may end with empty lines
    df = pd.read_csv(path, sep=r"\s+", usecols=["CHR", "SNP", "BP", "P"], dtype={"SNP": str})
    df = df.dropna(subset=["SNP"])
    df["SNP"] = df["SNP"].str.strip()
    return df.drop_duplicates(subset="SNP")


def load_merged(path, sexes):
    """Read the merged file, keeping only rsID and the beta column of each sex."""
    beta_cols = [f"beta_{sex}" for sex in sexes]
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
    with a non-missing beta in both sexes. Returns (r, p, n).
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
    ref = REF_SEX
    other = other_sex(ref, SEXES)

    # 1. Lead variants of the reference sex
    clump = load_clumped(CLUMP_FILE)
    print(f"[INFO] {len(clump)} lead variants in the {ref} clumping file.")

    # 2. Betas of both sexes from the merged file
    merged = load_merged(MERGED_FILE, SEXES)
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

    n_missing_other = int(data[f"beta_{other}"].isna().sum())
    if n_missing_other > 0:
        print(f"[WARNING] {n_missing_other} lead variant(s) without beta_{other} "
              f"(kept in the table, not plotted).")

    # 4. Save the table of betas for both sexes
    table_file = OUTPUT_DIR / f"clumped_{ref}_betas_both_sexes_{OUTPUT_TAG}.tsv"
    cols = ["SNP", "CHR", "BP", "P"] + [f"beta_{s}" for s in SEXES]
    data[cols].to_csv(table_file, sep="\t", index=False, na_rep="NA")
    print(f"[INFO] Table saved to {table_file}")

    # 5. Scatter plot of the reference sex vs the other sex
    fig, ax = plt.subplots(figsize=(7, 7))
    r, p, n = draw_scatter(ax, data, ref, other)
    fig.tight_layout()
    plot_file = OUTPUT_DIR / f"beta_{ref}_vs_{other}_{OUTPUT_TAG}.png"
    fig.savefig(plot_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"[RESULT] {ref} vs {other}: Pearson r = {r:.4f} (p = {p:.2e}, n = {n})")
    print(f"[INFO] Plot saved to {plot_file}")

if __name__ == "__main__":
    main()