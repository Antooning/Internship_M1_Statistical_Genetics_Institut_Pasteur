from pathlib import Path

import numpy as np
import polars as pl
import matplotlib.pyplot as plt
from scipy import stats


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Merged file with the recomputed and initial betas of both sexes
# (output of the "merge F and M with initial betas" script)
INPUT_FILE = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_for_comparison_with_init/merged_results_per_sex_with_init.txt")

# Output directory (plots and correlation summary)
OUTPUT_DIR = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_for_comparison_with_init")

# P-value threshold used to select the variants (P computed from the Z-scores)
P_THRESHOLD = 5e-4

# Both sexes present in the input file (the first one is on the X axis of the F vs M plots)
SEXES = ["F", "M"]

# Column prefixes (column = <PREFIX>_<SEX>, e.g. beta_F, beta_init_F, Z_F)
BETA_PREFIX = "beta"
BETA_INIT_PREFIX = "beta_init"
Z_PREFIX = "Z"

# Minimum number of variants needed to compute the Pearson correlation
MIN_POINTS_FOR_CORRELATION = 3

# Colours of the F vs M plots: one per type of beta
SEX_COMPARISON_COLORS = {
    BETA_PREFIX: "limegreen",
    BETA_INIT_PREFIX: "silver",
}

# Colours of the beta vs beta_init plots: one per sex
INIT_COMPARISON_COLORS = {
    "F": "green",
    "M": "purple",
}

# Plot appearance
FIGURE_SIZE = (8, 6)
POINT_SIZE = 20
POINT_ALPHA = 0.6
DPI = 300

# Column separator and missing values of the input file
INPUT_SEP = "\t"
NULL_VALUES = ["NA", ""]


# =============================================================================
# FUNCTIONS
# =============================================================================

def column(prefix, sex):
    """Column name of a statistic for a sex (e.g. 'beta', 'F' -> 'beta_F')."""
    return f"{prefix}_{sex}"


def pretty_label(prefix, sex):
    """Display label with the Greek letter beta (e.g. 'beta_init', 'F' -> 'β init (F)')."""
    name = prefix.replace("beta", "β", 1).replace("_", " ")
    return f"{name} ({sex})"


def load_columns(path, columns, sep, null_values):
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


def add_scatter_series(ax, x, y, mask, color, label):
    """
    Plot the selected variants (mask) having finite values on both axes.
    The legend shows the Pearson r and the number of points. Returns (r, p, n).
    """
    valid = mask & np.isfinite(x) & np.isfinite(y)
    x, y = x[valid], y[valid]
    r, p = compute_pearson(x, y, MIN_POINTS_FOR_CORRELATION)

    if len(x) > 0:
        ax.scatter(x, y, color=color, alpha=POINT_ALPHA, s=POINT_SIZE,
                   label=f"{label} (ρ = {r:.3f}, n = {len(x)})")

    return r, p, len(x)


def save_scatterplot(series, title, xlabel, ylabel, plot_file):
    """
    Draw one or several series on the same plot and save it.
    Each series is a dict with: x, y, mask, color, label (legend), name (plain text).
    Returns one row per series for the correlation summary.
    """
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)

    rows = []
    for s in series:
        r, p, n = add_scatter_series(ax, s["x"], s["y"], s["mask"], s["color"], s["label"])
        print(f"[RESULT] {s['name']}: n = {n}, Pearson r = {r:.6g} (p = {p:.2e})")
        rows.append({"COMPARISON": s["name"], "N": n, "PEARSON_R": r, "P_VALUE": p})

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, alpha=0.3)

    # Legend only if at least one series was plotted
    if ax.get_legend_handles_labels()[0]:
        ax.legend(loc="best", framealpha=0.9)

    fig.savefig(plot_file, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"[INFO] Plot saved to {plot_file}")

    return rows


# =============================================================================
# MAIN
# =============================================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    if len(SEXES) != 2:
        raise ValueError(f"SEXES must contain exactly 2 values (SEXES = {SEXES}).")
    sex_x, sex_y = SEXES

    # 1. Recomputed betas, initial betas and Z-scores of both sexes
    prefixes = [BETA_PREFIX, BETA_INIT_PREFIX, Z_PREFIX]
    columns = [column(p, s) for p in prefixes for s in SEXES]
    df = load_columns(INPUT_FILE, columns, INPUT_SEP, NULL_VALUES)
    print(f"[INFO] {df.height} variants in {INPUT_FILE.name}.")

    beta = {s: to_numpy(df, column(BETA_PREFIX, s)) for s in SEXES}
    beta_init = {s: to_numpy(df, column(BETA_INIT_PREFIX, s)) for s in SEXES}

    # 2. Variants significant in each sex (P computed from the Z-scores)
    significant = {s: is_significant(to_numpy(df, column(Z_PREFIX, s)), P_THRESHOLD)
                   for s in SEXES}

    # Two selections for the F vs M plots: {file suffix: (mask, description)}
    selections = {
        f"{sex_x}_or_{sex_y}": (significant[sex_x] | significant[sex_y],
                                f"in {sex_x} or {sex_y}"),
        f"{sex_x}_and_{sex_y}": (significant[sex_x] & significant[sex_y],
                                 f"in {sex_x} and {sex_y}"),
    }

    for s in SEXES:
        print(f"[INFO] Variants with p < {P_THRESHOLD:g} in {s}: {significant[s].sum()}")
    for mask, description in selections.values():
        print(f"[INFO] Variants with p < {P_THRESHOLD:g} {description}: {mask.sum()}")
    print(f"[INFO] Variants with p < {P_THRESHOLD:g} in {sex_x} only: "
          f"{(significant[sex_x] & ~significant[sex_y]).sum()}")
    print(f"[INFO] Variants with p < {P_THRESHOLD:g} in {sex_y} only: "
          f"{(significant[sex_y] & ~significant[sex_x]).sum()}")

    summary_rows = []

    # 3. F vs M plots, for beta and beta_init (one plot per selection)
    for suffix, (mask, description) in selections.items():
        print(f"\n[INFO] {sex_x} vs {sex_y} plot (p < {P_THRESHOLD:g} {description})")

        series = [
            {
                "x": beta[sex_x] if prefix == BETA_PREFIX else beta_init[sex_x],
                "y": beta[sex_y] if prefix == BETA_PREFIX else beta_init[sex_y],
                "mask": mask,
                "color": SEX_COMPARISON_COLORS[prefix],
                "label": f"{pretty_label(prefix, sex_x)} vs {pretty_label(prefix, sex_y)}",
                "name": f"{column(prefix, sex_x)} vs {column(prefix, sex_y)}",
            }
            for prefix in (BETA_PREFIX, BETA_INIT_PREFIX)
        ]

        # File names keep 'beta' (no Greek characters)
        plot_file = OUTPUT_DIR / (f"scatterplot_beta_{sex_x}_vs_{sex_y}_and_beta_init_"
                                  f"{sex_x}_vs_{sex_y}_{suffix}_p_{P_THRESHOLD:g}.png")
        rows = save_scatterplot(
            series,
            title=f"{sex_x} vs {sex_y} β comparison (p < {P_THRESHOLD:g} {description})",
            xlabel=f"β ({sex_x})",
            ylabel=f"β ({sex_y})",
            plot_file=plot_file,
        )
        summary_rows += [{"SELECTION": f"p < {P_THRESHOLD:g} {description}", **r} for r in rows]

    # 4. Recomputed beta vs initial beta, one plot per sex
    for sex in SEXES:
        beta_col, beta_init_col = column(BETA_PREFIX, sex), column(BETA_INIT_PREFIX, sex)
        label_beta = pretty_label(BETA_PREFIX, sex)
        label_init = pretty_label(BETA_INIT_PREFIX, sex)
        print(f"\n[INFO] {beta_col} vs {beta_init_col} plot (p < {P_THRESHOLD:g} in {sex})")

        series = [{
            "x": beta[sex],
            "y": beta_init[sex],
            "mask": significant[sex],
            "color": INIT_COMPARISON_COLORS.get(sex, "grey"),
            "label": f"{label_beta} vs {label_init}",
            "name": f"{beta_col} vs {beta_init_col}",
        }]

        plot_file = OUTPUT_DIR / f"scatterplot_{beta_col}_vs_{beta_init_col}_p_{P_THRESHOLD:g}.png"
        rows = save_scatterplot(
            series,
            title=(f"{label_beta} vs {label_init} "
                   f"(p < {P_THRESHOLD:g} based on {column(Z_PREFIX, sex)})"),
            xlabel=label_beta,
            ylabel=label_init,
            plot_file=plot_file,
        )
        summary_rows += [{"SELECTION": f"p < {P_THRESHOLD:g} in {sex}", **r} for r in rows]

    # 5. Summary table of the correlations
    summary = pl.DataFrame(summary_rows).fill_nan(None)
    summary_file = OUTPUT_DIR / f"pearson_summary_beta_vs_beta_init_p_{P_THRESHOLD:g}.tsv"
    summary.write_csv(summary_file, separator="\t", null_value="NA")
    print(f"\n[INFO] Correlation summary saved to {summary_file}")
    print(summary)


if __name__ == "__main__":
    main()