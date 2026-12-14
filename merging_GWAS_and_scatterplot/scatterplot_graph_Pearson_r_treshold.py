import os
from itertools import combinations
import polars as pol
import numpy as np
import scipy.stats as spst
import matplotlib.pyplot as plt


def pretty_label(col):
    """Remplace 'beta_' par 'β' pour l'affichage (ex: beta_EUR -> β (EUR))"""
    if col.startswith("beta_"):
        return f"β ({col[len('beta_'):]})"
    return col


input_file = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/integration_with_LD_clumping_290926/lead_variants_all_5e-6_290926.tsv"

output_dir = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/integration_with_LD_clumping_290926/scatterplot_with_LD_clumping_threshold_290926"

n_ancestries = 4
p_threshold = 5e-6

os.makedirs(output_dir, exist_ok=True)

df = pol.read_csv(
    input_file,
    separator="\t",
    null_values=["NA"],
    infer_schema_length=10000
)


beta_cols = [col for col in df.columns if col.startswith("beta_")]

if n_ancestries > len(beta_cols):
    raise ValueError(f"number difference between n_ancestries and beta_cols")

beta_cols = beta_cols[:n_ancestries]

print(f"Ancestries used : {beta_cols}")
print(f"Number of combinations : {len(list(combinations(beta_cols, 2)))}")

for col1, col2 in combinations(beta_cols, 2):
    # Labels for display (β instead of beta)
    label1 = pretty_label(col1)
    label2 = pretty_label(col2)

    z_col1 = col1.replace("beta_", "Z_", 1)
    z_col2 = col2.replace("beta_", "Z_", 1)

    # Verify that the columns Z are present
    if z_col1 not in df.columns or z_col2 not in df.columns:
        print(f"Columns Z missing for {col1} vs {col2}, pair ignored")
        continue

    # Convert Z into numerical value
    plot_df = (
        df.select([col1, col2, z_col1, z_col2])
          .with_columns(
              pol.col(col1).cast(pol.Float64, strict=False),
              pol.col(col2).cast(pol.Float64, strict=False),
              pol.col(z_col1).cast(pol.Float64, strict=False),
              pol.col(z_col2).cast(pol.Float64, strict=False)
          )
          .drop_nulls(subset=[col1, col2])
    )

    # Replace the missing Zs by NaN so that their p-value is not taken into account
    z1 = plot_df[z_col1].fill_null(float("nan")).to_numpy()
    z2 = plot_df[z_col2].fill_null(float("nan")).to_numpy()

    # Bilateral P-values: factor 2 for both sides of the normal law
    p1 = 2.0 * spst.norm.sf(np.abs(z1))
    p2 = 2.0 * spst.norm.sf(np.abs(z2))

    # Values of axis
    x_all = plot_df[col1].to_numpy()
    y_all = plot_df[col2].to_numpy()

    # Categories of variants according to the p-values
    sig1 = p1 < p_threshold
    sig2 = p2 < p_threshold
    valid_beta = np.isfinite(x_all) & np.isfinite(y_all)

    only_1 = sig1 & ~sig2 & valid_beta
    only_2 = ~sig1 & sig2 & valid_beta
    both = sig1 & sig2 & valid_beta

    # All significative points in at least one ancestry
    keep = only_1 | only_2 | both
    x = x_all[keep]
    y = y_all[keep]

    print(f"\nComparison : {col1} vs {col2}")
    print(f"Variants with beta values in both ancestries: {plot_df.height}")
    print(f"Variants kept after p-value filter (< {p_threshold}): {len(x)}")

    if len(x) == 0:
        print("No variants pass the threshold; no graph created")
        continue

    # Pearson correlation within displayed points
    if len(x) >= 2:
        corr = np.corrcoef(x, y)[0, 1]
    else:
        corr = float("nan")

    print(f"Pearson correlation on filtered variants: {corr}")

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.scatter(
        x_all[only_1], y_all[only_1],
        color="orangered", marker="^", alpha=0.7, s=20,
        label=f"{label1} only"
    )

    ax.scatter(
        x_all[only_2], y_all[only_2],
        color="gold", marker="s", alpha=0.7, s=20,
        label=f"{label2} only"
    )

    ax.scatter(
        x_all[both], y_all[both],
        color="forestgreen", marker="^", alpha=0.7, s=20,
        label="Both ancestries"
    )

    ax.set_xlabel(label1)
    ax.set_ylabel(label2)
    ax.set_title(f"{label1} vs {label2} (p < {p_threshold})")
    ax.grid(True, alpha=0.3)

    ax.legend(
        title=f"Pearson ρ = {corr:.3f}\nn = {len(x)}",
        loc="upper left",
        bbox_to_anchor=(1.02, 1),
        borderaxespad=0,
        framealpha=0.9
    )

    fig.subplots_adjust(right=0.75)

    # File name keeps the original column names (no Greek characters)
    output_file = os.path.join(
        output_dir,
        f"scatterplot_graph_{col1}_{col2}_with_Pearson_r_p_5e-6_290926.png"
    )

    fig.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Plot saved : {output_file}")