from pathlib import Path
from collections import Counter
import re

import pandas as pd


# Update this path
input_file = Path(
    "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/data/gwas-catalog-associations_ontology-annotated-full/gwas-catalog-download-associations-alt-full.tsv"
)

output_directory = input_file.parent / "hypertension_results"
output_directory.mkdir(parents=True, exist_ok=True)

filtered_file = output_directory / "hypertension_associations.tsv"
summary_file = output_directory / "mapped_trait_summary.tsv"
counts_file = output_directory / "entry_counts.tsv"

# Broad screening keywords.
# "blood pressure" includes systolic and diastolic blood pressure.
keywords = [
    "hypertension",
    "hypertensive",
    "blood pressure",
    "pulse pressure",
]

pattern = (
    r"\b(?:"
    + "|".join(re.escape(keyword) for keyword in keywords)
    + r")\b"
)

trait_counts = Counter()
total_entries = 0
matched_entries = 0
write_header = True

# Read the input file in chunks to limit memory usage
for chunk in pd.read_csv(
    input_file,
    sep="\t",
    dtype=str,
    encoding="utf-8-sig",
    chunksize=100_000,
):
    chunk.columns = chunk.columns.str.strip()

    if "MAPPED_TRAIT" not in chunk.columns:
        raise ValueError(
            "Column 'MAPPED_TRAIT' not found. "
            f"Available columns: {chunk.columns.tolist()}"
        )

    total_entries += len(chunk)

    # Match each row against the keywords, ignoring case
    mask = chunk["MAPPED_TRAIT"].str.contains(
        pattern,
        case=False,
        regex=True,
        na=False,
    )

    matched_chunk = chunk.loc[mask]
    matched_entries += len(matched_chunk)

    # Count occurrences of each complete MAPPED_TRAIT value
    trait_counts.update(
        matched_chunk["MAPPED_TRAIT"].value_counts().to_dict()
    )

    # Save all matching associations
    matched_chunk.to_csv(
        filtered_file,
        sep="\t",
        index=False,
        mode="w" if write_header else "a",
        header=write_header,
    )
    write_header = False

# Save the number of entries for each matched MAPPED_TRAIT value
summary_df = pd.DataFrame(
    trait_counts.items(),
    columns=["MAPPED_TRAIT", "nb_entries"],
).sort_values(
    by=["nb_entries", "MAPPED_TRAIT"],
    ascending=[False, True],
)

summary_df.to_csv(summary_file, sep="\t", index=False)

# Save overall entry counts
pd.DataFrame(
    {
        "metric": ["total_entries", "matched_entries"],
        "count": [total_entries, matched_entries],
    }
).to_csv(counts_file, sep="\t", index=False)

print(f"Total entries: {total_entries:,}")
print(f"Matching entries: {matched_entries:,}")
print(f"Distinct matched MAPPED_TRAIT values: {len(summary_df):,}")
print(f"\nResults saved to: {output_directory}")