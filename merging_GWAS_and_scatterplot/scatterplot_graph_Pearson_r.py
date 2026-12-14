import os
from itertools import combinations
import polars as pol
import matplotlib.pyplot as plt



input_file = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/integration_with_LD_clumping_290926/lead_variants_all_5e-8_290926.tsv"

output_dir = ("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/integration_with_LD_clumping_290926/scatterplot_with-LD_clumping_290926")

n_ancestries = 4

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

print(f"Ancestries provided : {beta_cols}")
print(f"Nb combinations : {len(list(combinations(beta_cols, 2)))}")

for col1, col2 in combinations(beta_cols, 2):
    plot_df = (
        df.select([col1, col2])
          .with_columns(
              pol.col(col1).cast(pol.Float64, strict=False),
              pol.col(col2).cast(pol.Float64, strict=False)
          )
          .drop_nulls()
    )

    print(f"\nComparaison : {col1} vs {col2}")
    print(f"Number of variants compared : {plot_df.height}")

    corr = plot_df.select(
    pol.corr(col1, col2)
    ).item()

    print(f"Pearson correlation: {corr}")

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.scatter(
    plot_df[col1].to_numpy(),
    plot_df[col2].to_numpy(),
    alpha=0.6
    )

    ax.set_xlabel(col1)
    ax.set_ylabel(col2)
    ax.set_title(f"{col1} vs {col2}")
    ax.grid(True, alpha=0.3)


    ax.text(
    0.98, 0.98,
    f"Pearson r = {corr:.3f}",
    transform=ax.transAxes,
    ha="right",
    va="top",
    bbox=dict(facecolor="white", alpha=0.8)
    )


    output_file = os.path.join(
        output_dir,
        f"scatterplot_{col1}_{col2}_with_Pearson_r_290926.png"
    )

    fig.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
