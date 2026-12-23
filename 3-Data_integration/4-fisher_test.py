from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact


# ============================================================
# 1. Configuration
# ============================================================



background_file = (
    Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/GWAS_catalog_hypertension_fraction_analysis/all_GWAS_protein_coding_genes.tsv")
)

hypertension_file = (
    Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/GWAS_catalog_hypertension_fraction_analysis/hypertension_protein_coding_genes.tsv")
)

targets_file = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/data/Variants_with_no_matches_analysis.tsv")

output_directory = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/GWAS_catalog_hypertension_fraction_analysis/Fisher_test/no_matching_targets")
output_directory.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. Load and validate inputs
# ============================================================

def load_table(file, required_columns):
    if not file.is_file():
        raise FileNotFoundError(f"Input file not found: {file}")

    table = pd.read_csv(
        file,
        sep="\t",
        dtype=str,
        encoding="utf-8-sig",
    )

    table.columns = table.columns.str.strip()

    missing_columns = set(required_columns) - set(table.columns)

    if missing_columns:
        raise ValueError(
            f"Missing columns in {file.name}: {sorted(missing_columns)}"
        )

    for column in required_columns:
        table[column] = table[column].str.strip()

    return table


background = load_table(
    background_file,
    ["Gene_ID", "Gene_Symbol"],
)

hypertension = load_table(
    hypertension_file,
    ["Gene_ID", "Gene_Symbol"],
)

targets = load_table(
    targets_file,
    ["GeneName"],
)


def valid_values(series):
    return set(series.dropna().loc[lambda values: values.ne("")])


# Use distinct gene IDs for all counts
background_ids = valid_values(background["Gene_ID"])
hypertension_ids = valid_values(hypertension["Gene_ID"])

if not background_ids:
    raise ValueError("The background gene set is empty.")

if not hypertension_ids.issubset(background_ids):
    raise ValueError(
        "Some hypertension genes are absent from the background. "
        "Use files generated from the same analysis."
    )

target_symbols = valid_values(targets["GeneName"])

# Map target symbols to gene IDs within the background
matched_targets = background.loc[
    background["Gene_Symbol"].isin(target_symbols)
].drop_duplicates(subset=["Gene_ID", "Gene_Symbol"])

target_ids = valid_values(matched_targets["Gene_ID"])

matched_symbols = valid_values(matched_targets["Gene_Symbol"])
excluded_symbols = target_symbols - matched_symbols

pd.DataFrame({
    "Gene_Symbol": sorted(excluded_symbols)
}).to_csv(
    output_directory / "targets_outside_background.tsv",
    sep="\t",
    index=False,
)

if not target_ids:
    raise ValueError(
        "No targets matched the background. "
        "Check gene symbols and the background definition."
    )

if target_ids == background_ids:
    raise ValueError(
        "All background genes are targets: no comparison group remains."
    )

if not hypertension_ids or hypertension_ids == background_ids:
    raise ValueError(
        "The background must contain both hypertension-associated "
        "and other genes."
    )


# ============================================================
# 3. Build the contingency table
# ============================================================

other_ids = background_ids - target_ids

a = len(target_ids & hypertension_ids)
b = len(target_ids - hypertension_ids)
c = len(other_ids & hypertension_ids)
d = len(other_ids - hypertension_ids)

contingency_table = pd.DataFrame(
    [[a, b], [c, d]],
    index=["Targets", "Other_genes"],
    columns=["Hypertension_GWAS", "Other_GWAS"],
)

contingency_table.to_csv(
    output_directory / "contingency_table.tsv",
    sep="\t",
    index_label="Gene_group",
)


# ============================================================
# 4. Perform a one-sided Fisher exact test
# ============================================================

odds_ratio, p_value = fisher_exact(
    [[a, b], [c, d]],
    alternative="greater",
)

target_fraction = a / (a + b)
other_fraction = c / (c + d)

background_fraction = (
    len(hypertension_ids) / len(background_ids)
)

fold_enrichment = target_fraction / background_fraction


# ============================================================
# 5. Save results and target annotations
# ============================================================

matched_targets = matched_targets.copy()

matched_targets["Hypertension_GWAS"] = (
    matched_targets["Gene_ID"].isin(hypertension_ids)
)

matched_targets.to_csv(
    output_directory / "tested_targets.tsv",
    sep="\t",
    index=False,
)

pd.DataFrame([{
    "Background_gene_count": len(background_ids),
    "Input_target_symbol_count": len(target_symbols),
    "Excluded_target_symbol_count": len(excluded_symbols),
    "Tested_target_gene_count": len(target_ids),
    "Targets_hypertension_GWAS": a,
    "Targets_other_GWAS": b,
    "Other_genes_hypertension_GWAS": c,
    "Other_genes_other_GWAS": d,
    "Target_hypertension_fraction": target_fraction,
    "Other_gene_hypertension_fraction": other_fraction,
    "Background_hypertension_fraction": background_fraction,
    "Fold_enrichment_vs_background": fold_enrichment,
    "Odds_ratio": odds_ratio,
    "Fisher_p_value": p_value,
    "Alternative": "greater",
}]).to_csv(
    output_directory / "fisher_results.tsv",
    sep="\t",
    index=False,
)

print("\nContingency table:")
print(contingency_table)

print(f"\nTargets retained (distinct gene IDs): {len(target_ids)}")
print(f"Target symbols excluded: {len(excluded_symbols)}")
print(f"Hypertension-associated fraction in targets: {target_fraction:.2%}")
print(f"Hypertension-associated fraction in other genes: {other_fraction:.2%}")
print(f"Fold enrichment vs background: {fold_enrichment:.3f}")
print(f"Odds ratio: {odds_ratio:.4g}")
print(f"One-sided Fisher p-value: {p_value:.4g}")
print(f"\nResults saved to: {output_directory}")