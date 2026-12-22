from itertools import combinations
from pathlib import Path

import numpy as np
import polars as pl
import matplotlib.pyplot as plt
from scipy import stats


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Lead variants (LD clumping) with the betas and Z-scores of every ancestry
INPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/integration_with_LD_clumping_290926/lead_variants_all_5e-6_290926.tsv")

# Output directory (one plot per pair of ancestries + correlation summary)
OUTPUT_DIR = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/integration_with_LD_clumping_290926/scatterplot_with_LD_clumping_threshold_290926")

# P-value threshold (P computed from the Z-scores): only the variants significant
# in at least one ancestry of the pair are plotted
P_THRESHOLD = 5e-6

# Suffix added to every output file name (keep it consistent with P_THRESHOLD)
OUTPUT_TAG = "5e-6_290926"

# Ancestries compared two by two (the first one of each pair is on the X axis)
ANCESTRIES = ["EUR", "EAS", "AFR", "AMR"]

# Column prefixes (column = <PREFIX>_<ANCESTRY>, e.g. beta_EUR, Z_EUR)
BETA_PREFIX = "beta"
Z_PREFIX = "Z"

# Minimum number of variants needed to compute the Pearson correlation
MIN_POINTS_FOR_CORRELATION = 3

# Style of each category of variants
# only_1: significant in the X ancestry only, only_2: in the Y ancestry only, both: in both
CATEGORY_STYLES = {
    "only_1": {"color": "orangered", "marker": "^"},
    "only_2": {"color": "gold", "marker": "s"},
    "both": {"color": "forestgreen", "marker": "^"},
}

# Plot appearance
FIGURE_SIZE = (8, 6)
POINT_SIZE = 20
POINT_ALPHA = 0.7
DPI = 300

# Column separator and missing values of the input file
INPUT_SEP = "\t"
NULL_VALUES = ["NA", ""]


# =============================================================================
# FUNCTIONS
# =============================================================================

def column(prefix, ancestry):
    """Column name of a statistic for an ancestry (e.g. 'beta', 'EUR' -> 'beta_EUR')."""
    return f"{prefix}_{ancestry}"


def pretty_label(ancestry):
    """Display label with the Greek letter beta (e.g. 'EUR' -> 'β (EUR)')."""
    return f"β ({ancestry})"


def read_header(path, sep):
    """Return the column names of the input file."""
    return pl.read_csv(path, separator=sep, n_rows=0).columns


def load_columns(path, columns, sep, null_values):
    """
    Read only the given columns of the input file and convert them to numbers.
    The columns are read as text first, so that the type is never guessed
    from the first rows (non-numeric values become null).
    """
    df = pl.read_csv(
        path,
        separator=sep,
        columns=columns,
        null_values=null_values,
        schema_overrides={c: pl.Utf8 for c in columns},
    )
    return df.with_columns([pl.col(c).cast(pl.Float64, strict=False) for c in columns])


def to_numpy(df, col):
    """Return a column as a float numpy array (null values become NaN)."""
    return df[col].fill_null(np.nan).to_numpy()


def is_significant(z, threshold):
    """
    True for the variants whose two-sided P-value, computed from the Z-score
    (P = 2 * (1 - Phi(|Z|))), is below the threshold. Missing Z gives False.
    """
    p = 2.0 * stats.norm.sf(np.abs(z))
    return np.isfinite(p) & (p < threshold)


def compute_pearson(x, y, min_points):
    """Return (r, p-value), or (NaN, NaN) if there are too few or constant values."""
    if len(x) < min_points or np.unique(x).size < 2 or np.unique(y).size < 2:
        return np.nan, np.nan
    r, p = stats.pearsonr(x, y)
    return float(r), float(p)


def compare_pair(df, anc1, anc2):
    """
    Keep the variants with a beta in both ancestries and split them according
    to their significance. Returns (x, y, categories, n_with_both_betas), where
    categories = {'only_1': mask, 'only_2': mask, 'both': mask}.
    """
    x = to_numpy(df, column(BETA_PREFIX, anc1))
    y = to_numpy(df, column(BETA_PREFIX, anc2))
    valid = np.isfinite(x) & np.isfinite(y)

    sig1 = is_significant(to_numpy(df, column(Z_PREFIX, anc1))[valid], P_THRESHOLD)
    sig2 = is_significant(to_numpy(df, column(Z_PREFIX, anc2))[valid], P_THRESHOLD)

    categories = {
        "only_1": sig1 & ~sig2,
        "only_2": ~sig1 & sig2,
        "both": sig1 & sig2,
    }
    return x[valid], y[valid], categories, int(valid.sum())


def draw_pair(x, y, categories, anc1, anc2, r, n, plot_file):
    """Draw the three categories of variants, with Pearson r and n in the legend title."""
    labels = {
        "only_1": f"{pretty_label(anc1)} only",
        "only_2": f"{pretty_label(anc2)} only",
        "both": "Both ancestries",
    }

    fig, ax = plt.subplots(figsize=FIGURE_SIZE)

    for name, mask in categories.items():
        style = CATEGORY_STYLES[name]
        ax.scatter(x[mask], y[mask], color=style["color"], marker=style["marker"],
                   alpha=POINT_ALPHA, s=POINT_SIZE,
                   label=f"{labels[name]} (n = {int(mask.sum())})")

    ax.set_xlabel(pretty_label(anc1))
    ax.set_ylabel(pretty_label(anc2))
    ax.set_title(f"{pretty_label(anc1)} vs {pretty_label(anc2)} (p < {P_THRESHOLD:g})")
    ax.grid(True, alpha=0.3)

    # Legend outside the plot, on the right
    corr_text = "undefined" if np.isnan(r) else f"{r:.3f}"
    ax.legend(title=f"Pearson ρ = {corr_text}\nn = {n}",
              loc="upper left", bbox_to_anchor=(1.02, 1),
              borderaxespad=0, framealpha=0.9)

    fig.savefig(plot_file, dpi=DPI, bbox_inches="tight")
    plt.close(fig)


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Check the columns of the input file
    header = read_header(INPUT_FILE, INPUT_SEP)

    beta_cols = [column(BETA_PREFIX, a) for a in ANCESTRIES]
    missing_beta = [c for c in beta_cols if c not in header]
    if missing_beta:
        raise ValueError(f"Missing columns in {INPUT_FILE}: {missing_beta}")

    no_z = [a for a in ANCESTRIES if column(Z_PREFIX, a) not in header]
    if no_z:
        print(f"[WARNING] No Z column for {no_z}: the pairs including them are ignored.")
    z_cols = [column(Z_PREFIX, a) for a in ANCESTRIES if a not in no_z]

    # 2. Betas and Z-scores of every ancestry
    df = load_columns(INPUT_FILE, beta_cols + z_cols, INPUT_SEP, NULL_VALUES)
    pairs = list(combinations(ANCESTRIES, 2))
    print(f"[INFO] {df.height} variants in {INPUT_FILE.name}.")
    print(f"[INFO] Ancestries: {ANCESTRIES} -> {len(pairs)} pairs.")

    # 3. One plot per pair of ancestries
    summary_rows = []
    for anc1, anc2 in pairs:
        print(f"\n[INFO] {anc1} vs {anc2}")
        if anc1 in no_z or anc2 in no_z:
            print(f"[WARNING] Z column missing for {anc1} or {anc2}: pair ignored.")
            continue

        x, y, categories, n_both_betas = compare_pair(df, anc1, anc2)
        keep = categories["only_1"] | categories["only_2"] | categories["both"]
        n = int(keep.sum())
        r, p = compute_pearson(x[keep], y[keep], MIN_POINTS_FOR_CORRELATION)

        print(f"[INFO] {n_both_betas} variants with a beta in both ancestries, "
              f"{n} with p < {P_THRESHOLD:g} in at least one.")

        summary_rows.append({
            "ANCESTRY_1": anc1,
            "ANCESTRY_2": anc2,
            "N_BOTH_BETAS": n_both_betas,
            "N_PLOTTED": n,
            "N_ONLY_1": int(categories["only_1"].sum()),
            "N_ONLY_2": int(categories["only_2"].sum()),
            "N_BOTH_SIGNIFICANT": int(categories["both"].sum()),
            "PEARSON_R": r,
            "P_VALUE": p,
        })

        if n == 0:
            print(f"[WARNING] No variant with p < {P_THRESHOLD:g}: no plot created.")
            continue

        print(f"[RESULT] {anc1} vs {anc2}: Pearson r = {r:.4f} (p = {p:.2e}, n = {n})")

        # File name keeps 'beta' (no Greek characters)
        beta1, beta2 = column(BETA_PREFIX, anc1), column(BETA_PREFIX, anc2)
        plot_file = OUTPUT_DIR / f"scatterplot_graph_{beta1}_{beta2}_with_Pearson_r_p_{OUTPUT_TAG}.png"
        draw_pair(x, y, categories, anc1, anc2, r, n, plot_file)
        print(f"[INFO] Plot saved to {plot_file}")

    # 4. Summary table of the correlations
    if summary_rows:
        summary = pl.DataFrame(summary_rows).fill_nan(None)
        summary_file = OUTPUT_DIR / f"pearson_summary_ancestry_pairs_{OUTPUT_TAG}.tsv"
        summary.write_csv(summary_file, separator="\t", null_value="NA")
        print(f"\n[INFO] Correlation summary saved to {summary_file}")
        print(summary)


if __name__ == "__main__":
    main()