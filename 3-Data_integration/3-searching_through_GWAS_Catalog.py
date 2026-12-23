from pathlib import Path
from collections import Counter
import re

import pandas as pd


# ============================================================
# 1. Configuration
# ============================================================

# Full GWAS Catalog association file
#Can be downloaded at https://www.ebi.ac.uk/gwas/docs/file-downloads
gwas_file = Path(
    "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/data/gwas-catalog-associations_ontology-annotated-full/gwas-catalog-download-associations-alt-full.tsv"
)

# Human gene annotation with these columns:
# Gene_ID, Gene_Symbol, Gene_Biotype
#Can be dowloaded from Ensembl Biomart at https://mart.ensembl.org/downloads.html
annotation_file = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/data/all_genes_ensembl_biomart_export.tsv")

output_directory = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/GWAS_catalog_hypertension_fraction_analysis")

# Broad screening keywords.
# Review matched_traits_summary.tsv before interpreting results.
trait_keywords = [
    "hypertension",
    "hypertensive",
    "blood pressure",
    "pulse pressure",
]

chunk_size = 100_000


# ============================================================
# 2. Helper functions
# ============================================================

def extract_gene_symbols(values):
    """Extract distinct symbols from GWAS Catalog MAPPED_GENE cells."""
    symbols = set()

    excluded_values = {
        "",
        "-",
        "nr",
        "na",
        "n/a",
        "intergenic",
    }

    for value in values.dropna():
        # Split comma/semicolon lists and flanking-gene pairs.
        # Preserve hyphens within symbols such as HLA-DRA.
        parts = re.split(r"\s*[,;]\s*|\s+-\s+", value.strip())

        for part in parts:
            symbol = part.strip()

            if symbol.casefold() not in excluded_values:
                symbols.add(symbol)

    return symbols


def select_coding_genes(symbols, coding_annotation):
    """Return reference protein-coding genes matching a symbol set."""
    return (
        coding_annotation.loc[
            coding_annotation["Gene_Symbol"].isin(symbols),
            ["Gene_ID", "Gene_Symbol", "Gene_Biotype"],
        ]
        .drop_duplicates()
        .sort_values(["Gene_ID", "Gene_Symbol"])
    )


# ============================================================
# 3. Check inputs and load the annotation
# ============================================================

for input_file in [gwas_file, annotation_file]:
    if not input_file.is_file():
        raise FileNotFoundError(f"Input file not found: {input_file}")

output_directory.mkdir(parents=True, exist_ok=True)

annotation = pd.read_csv(
    annotation_file,
    sep="\t",
    dtype=str,
    encoding="utf-8-sig",
)

annotation.columns = annotation.columns.str.strip()

required_annotation_columns = {
    "Gene_ID",
    "Gene_Symbol",
    "Gene_Biotype",
}

missing_columns = required_annotation_columns - set(annotation.columns)

if missing_columns:
    raise ValueError(
        f"Missing annotation columns: {sorted(missing_columns)}"
    )

for column in required_annotation_columns:
    annotation[column] = annotation[column].str.strip()

# Keep only protein-coding genes with a usable ID and symbol
coding_annotation = annotation.loc[
    annotation["Gene_Biotype"].eq("protein_coding")
    & annotation["Gene_ID"].notna()
    & annotation["Gene_ID"].ne("")
    & annotation["Gene_Symbol"].notna()
    & annotation["Gene_Symbol"].ne("")
].copy()

if coding_annotation.empty:
    raise ValueError(
        "No protein-coding genes with valid IDs and symbols "
        "were found in the annotation."
    )


# ============================================================
# 4. Read and filter GWAS associations
# ============================================================

trait_pattern = (
    r"\b(?:"
    + "|".join(re.escape(keyword) for keyword in trait_keywords)
    + r")\b"
)

all_gwas_symbols = set()
hypertension_symbols = set()
trait_counts = Counter()

total_association_rows = 0
hypertension_association_rows = 0

filtered_file = output_directory / "hypertension_associations.tsv"
write_header = True

for chunk in pd.read_csv(
    gwas_file,
    sep="\t",
    dtype=str,
    encoding="utf-8-sig",
    chunksize=chunk_size,
):
    chunk.columns = chunk.columns.str.strip()

    missing_columns = {"MAPPED_TRAIT", "MAPPED_GENE"} - set(chunk.columns)

    if missing_columns:
        raise ValueError(
            f"Missing GWAS Catalog columns: {sorted(missing_columns)}"
        )

    total_association_rows += len(chunk)

    # Collect genes from ALL associations for the denominator
    all_gwas_symbols.update(
        extract_gene_symbols(chunk["MAPPED_GENE"])
    )

    # Select hypertension / blood-pressure-related associations
    mask = chunk["MAPPED_TRAIT"].str.contains(
        trait_pattern,
        case=False,
        regex=True,
        na=False,
    )

    selected = chunk.loc[mask]
    hypertension_association_rows += len(selected)

    # Collect genes from selected associations for the numerator
    hypertension_symbols.update(
        extract_gene_symbols(selected["MAPPED_GENE"])
    )

    # Count complete MAPPED_TRAIT labels for manual review
    trait_counts.update(
        selected["MAPPED_TRAIT"].value_counts().to_dict()
    )

    # Save selected associations without modifying the input file
    selected.to_csv(
        filtered_file,
        sep="\t",
        index=False,
        mode="w" if write_header else "a",
        header=write_header,
    )
    write_header = False


# ============================================================
# 5. Identify protein-coding genes and calculate the fraction
# ============================================================

all_gwas_coding_genes = select_coding_genes(
    all_gwas_symbols,
    coding_annotation,
)

hypertension_coding_genes = select_coding_genes(
    hypertension_symbols,
    coding_annotation,
)

# Count each Ensembl gene ID only once
denominator = all_gwas_coding_genes["Gene_ID"].nunique()
numerator = hypertension_coding_genes["Gene_ID"].nunique()

if denominator == 0:
    raise ValueError(
        "No protein-coding genes matched the GWAS Catalog symbols. "
        "Check the annotation format and gene naming."
    )

fraction = numerator / denominator


# ============================================================
# 6. Classify the distinct GWAS gene symbols
# ============================================================

known_symbols = set(annotation["Gene_Symbol"].dropna())
coding_symbols = set(coding_annotation["Gene_Symbol"])


def classify_symbol(symbol):
    if symbol in coding_symbols:
        return "protein_coding"
    if symbol in known_symbols:
        return "annotated_non_protein_coding"
    return "not_found_in_annotation"


gene_results = pd.DataFrame({
    "MAPPED_GENE": sorted(all_gwas_symbols),
})

gene_results["Hypertension_associated"] = (
    gene_results["MAPPED_GENE"].isin(hypertension_symbols)
)

gene_results["Annotation_status"] = (
    gene_results["MAPPED_GENE"].map(classify_symbol)
)


# ============================================================
# 7. Save results
# ============================================================

# All distinct gene symbols found in the GWAS Catalog
gene_results.to_csv(
    output_directory / "all_GWAS_mapped_genes.tsv",
    sep="\t",
    index=False,
)

# Distinct gene symbols from hypertension-related associations
gene_results.loc[
    gene_results["Hypertension_associated"]
].to_csv(
    output_directory / "hypertension_mapped_genes.tsv",
    sep="\t",
    index=False,
)

# Genes used for the denominator
all_gwas_coding_genes.to_csv(
    output_directory / "all_GWAS_protein_coding_genes.tsv",
    sep="\t",
    index=False,
)

# Genes used for the numerator
hypertension_coding_genes.to_csv(
    output_directory / "hypertension_protein_coding_genes.tsv",
    sep="\t",
    index=False,
)

# Matched traits for manual review
pd.DataFrame(
    trait_counts.items(),
    columns=["MAPPED_TRAIT", "nb_entries"],
).sort_values(
    by=["nb_entries", "MAPPED_TRAIT"],
    ascending=[False, True],
).to_csv(
    output_directory / "matched_traits_summary.tsv",
    sep="\t",
    index=False,
)

# Overall counts and final fraction
pd.DataFrame([{
    "Total_GWAS_association_rows": total_association_rows,
    "Hypertension_association_rows": hypertension_association_rows,
    "Distinct_GWAS_mapped_symbols": len(all_gwas_symbols),
    "Distinct_hypertension_mapped_symbols": len(hypertension_symbols),
    "Hypertension_protein_coding_gene_count": numerator,
    "Total_GWAS_protein_coding_gene_count": denominator,
    "Fraction": fraction,
    "Percentage": fraction * 100,
}]).to_csv(
    output_directory / "fraction_summary.tsv",
    sep="\t",
    index=False,
)

print(f"Total GWAS association rows: {total_association_rows:,}")
print(f"Selected association rows: {hypertension_association_rows:,}")
print(f"Distinct hypertension-related symbols: {len(hypertension_symbols):,}")
print(f"Hypertension-related protein-coding genes: {numerator:,}")
print(f"All GWAS protein-coding genes: {denominator:,}")
print(f"Fraction: {numerator}/{denominator} = {fraction:.6f}")
print(f"Percentage: {fraction:.2%}")
print(f"\nResults saved to: {output_directory}")