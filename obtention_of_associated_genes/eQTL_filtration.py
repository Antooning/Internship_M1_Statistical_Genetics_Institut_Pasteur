from pathlib import Path
import pandas as pd

# Update this path to the folder containing the lead variant subfolders
root_directory = Path("/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/data/SNP_drug_targets/Example")

if not root_directory.is_dir():
    raise FileNotFoundError(f"Directory not found: {root_directory}")

# Create a directory for gene summaries
summary_directory = root_directory / "gene_summary"
summary_directory.mkdir(parents=True, exist_ok=True)

# Find only original eQTL result files
files = sorted(
    file
    for file in root_directory.rglob("*.tsv")
    if file.name.endswith((
        "_final_eqtl_result.tsv",
        "_final_eqtl_results.tsv",
    ))
)

if not files:
    print("No eQTL result files found.")

for file in files:
    df = pd.read_csv(file, sep="\t", low_memory=False)

    required_columns = {"R2", "Gene_Symbol"}
    missing_columns = required_columns - set(df.columns)

    if missing_columns:
        print(f"[SKIPPED] Missing columns {sorted(missing_columns)}: {file}")
        continue

    # Keep only rows where R2 is strictly greater than 0.8
    r2 = pd.to_numeric(df["R2"], errors="coerce")
    filtered_df = df.loc[r2 > 0.8]

    # Save filtered results without modifying the original file
    filtered_file = file.with_name(f"{file.stem}_R2_gt_0.8.tsv")
    filtered_df.to_csv(filtered_file, sep="\t", index=False)

    # Extract non-empty gene symbols from filtered rows
    gene_symbols = (
        filtered_df["Gene_Symbol"]
        .dropna()
        .astype(str)
        .str.strip()
    )
    gene_symbols = gene_symbols[gene_symbols.ne("")]

    # Count gene occurrences for this lead variant only
    summary_df = (
        gene_symbols.value_counts()
        .rename_axis("name_of_the_gene")
        .reset_index(name="nb_appearance")
        .sort_values(
            by=["nb_appearance", "name_of_the_gene"],
            ascending=[False, True],
        )
    )

    lead_variant = file.name.split("_final_eqtl_")[0]

    # Preserve the input folder structure to avoid filename collisions
    output_directory = (
        summary_directory / file.parent.relative_to(root_directory)
    )
    output_directory.mkdir(parents=True, exist_ok=True)

    # Save a separate summary for this lead variant
    summary_file = output_directory / f"{lead_variant}_gene_summary.tsv"
    summary_df.to_csv(summary_file, sep="\t", index=False)

    print(
        f"{lead_variant}: {len(filtered_df)} rows retained, "
        f"{len(summary_df)} unique genes. Summary: {summary_file}"
    )