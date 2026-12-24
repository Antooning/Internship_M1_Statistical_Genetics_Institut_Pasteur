from pathlib import Path
import os
import re
import time

import hail as hl
import pandas as pd


# =============================================================================
# CONFIGURATION - edit these parameters
# =============================================================================

# Target regions: one or several rows per protein (columns #CHROM, POS 1, POS 2, protein_ID)
INPUT_TSV = Path("/path/to/targets.tsv")

# gnomAD Hail table (sites table, GRCh38)
#Can be downloaded from https://gnomad.broadinstitute.org/data#v4
HAIL_TABLE = "/path/to/gnomad.sites.ht"

# Output directory: one file per protein (<protein_ID>_gnomAD.tsv)
OUTPUT_DIR = Path("/path/to/gene_gnomAD_files")

# Directory for the Hail logs and the Spark temporary files (needs free disk space)
LOG_DIR = Path("/path/to/hail_logs")

# Suffix of the output files (must match GENE_FILE_SUFFIX of the variant search script)
OUTPUT_SUFFIX = "_gnomAD.tsv"

# Column names of the target file
CHROM_COLUMN = "#CHROM"
START_COLUMN = "POS 1"
END_COLUMN = "POS 2"
PROTEIN_COLUMN = "protein_ID"

# Reference genome of the Hail table and of the target coordinates
REFERENCE_GENOME = "GRCh38"

# Number of bp added on each side of every target region
FLANK_SIZE = 100_000

# Overall frequency group (columns allele_count, allele_number, allele_frequency, homozygote_count)
OVERALL_FREQ_GROUP = {"group": "adj"}

# Frequency subgroups (columns <name>_allele_frequency, <name>_allele_count, <name>_allele_number,
# where <name> is the value of 'gen_anc' or 'sex')
FREQ_SUBGROUPS = [
    {"gen_anc": "nfe", "group": "adj"},
    {"gen_anc": "fin", "group": "adj"},
    {"gen_anc": "mid", "group": "adj"},
    {"gen_anc": "remaining", "group": "adj"},
    {"gen_anc": "ami", "group": "adj"},
    {"gen_anc": "asj", "group": "adj"},
    {"gen_anc": "afr", "group": "adj"},
    {"gen_anc": "eas", "group": "adj"},
    {"gen_anc": "sas", "group": "adj"},
    {"gen_anc": "amr", "group": "adj"},
    {"group": "adj", "sex": "XX"},
    {"group": "adj", "sex": "XY"},
]

# Fields of the Hail table removed before the export (ignored if absent)
FIELDS_TO_DROP = ["region_flags", "exomes", "genomes", "joint", "freq_comparison_stats"]

# Number of partitions of each extracted table (0 = no repartition, recommended)
N_PARTITIONS = 0

# If True, the proteins whose output file already exists are skipped (resume after a crash)
SKIP_EXISTING_FILES = False

# Test mode: only the first N_TEST_ROWS rows of the target file are used
TEST_MODE = False
N_TEST_ROWS = 100

# Spark / Hail resources
DRIVER_MEMORY = "4G"
EXECUTOR_MEMORY = "8G"
EXECUTOR_CORES = 4
NUM_EXECUTORS = 2
SPARK_LOG_LEVEL = "WARN"
HAIL_QUIET = False


# =============================================================================
# FUNCTIONS
# =============================================================================

# Alternative names of the mitochondrial chromosome
MITOCHONDRIAL_ALIASES = {
    "M": ["MT", "chrM", "chrMT"],
    "MT": ["M", "chrM", "chrMT"],
    "chrM": ["M", "MT", "chrMT"],
    "chrMT": ["M", "MT", "chrM"],
}


def initialize_hail(log_dir):
    """Initialize Hail, with the Spark resources set before Spark starts."""
    start_time = time.time()
    log_dir.mkdir(parents=True, exist_ok=True)

    os.environ["SPARK_LOCAL_DIRS"] = str(log_dir)
    os.environ["HAIL_LOG_DIR"] = str(log_dir)
    os.environ["PYSPARK_SUBMIT_ARGS"] = (
        f"--driver-memory {DRIVER_MEMORY} --executor-memory {EXECUTOR_MEMORY} "
        f"--executor-cores {EXECUTOR_CORES} --num-executors {NUM_EXECUTORS} "
        f'--driver-java-options "-Dhail.log.dir={log_dir}" pyspark-shell'
    )

    hl.init(log=str(log_dir / "hail.log"), tmp_dir=str(log_dir), quiet=HAIL_QUIET)
    hl.spark_context().setLogLevel(SPARK_LOG_LEVEL)

    print(f"[INFO] Hail initialized in {time.time() - start_time:.2f} s.")


def load_targets(path, test_mode, n_test_rows):
    """
    Read the target file (all rows, or the first rows in test mode), check the
    required columns and stop if some protein IDs are missing.
    """
    df = pd.read_csv(path, sep="\t", nrows=n_test_rows if test_mode else None)
    df.columns = df.columns.str.strip()

    required = [CHROM_COLUMN, START_COLUMN, END_COLUMN, PROTEIN_COLUMN]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns in {path}: {missing}. "
                         f"Columns found: {list(df.columns)}")

    df[PROTEIN_COLUMN] = df[PROTEIN_COLUMN].astype("string").str.strip()
    missing_ids = df[PROTEIN_COLUMN].isna() | (df[PROTEIN_COLUMN] == "")
    if missing_ids.any():
        raise ValueError(f"{int(missing_ids.sum())} row(s) with a missing "
                         f"{PROTEIN_COLUMN} in {path}.")
    return df


def safe_file_name(protein_id):
    """Make a protein ID safe to use in a file name (e.g. 'O00519' -> 'O00519')."""
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", str(protein_id)).strip("._-")
    if not name:
        raise ValueError(f"Protein ID {protein_id!r} does not produce a valid file name.")
    return name


def output_files_per_protein(protein_ids, output_dir):
    """
    Return {protein ID: output file}. Stops if two different protein IDs
    would produce the same file name.
    """
    files, owners = {}, {}
    for protein_id in protein_ids:
        name = safe_file_name(protein_id)
        if name in owners and owners[name] != protein_id:
            raise ValueError(f"Protein IDs {owners[name]!r} and {protein_id!r} "
                             f"would produce the same file name.")
        owners[name] = protein_id
        files[protein_id] = output_dir / f"{name}{OUTPUT_SUFFIX}"
    return files


def resolve_contig(input_chrom, contig_order, reference):
    """Match a chromosome name of the target file (e.g. '10', 'chr10', 'MT') to a reference contig."""
    candidates = [input_chrom, f"chr{input_chrom}", input_chrom.removeprefix("chr")]
    candidates += MITOCHONDRIAL_ALIASES.get(input_chrom, [])

    contig = next((c for c in candidates if c in contig_order), None)
    if contig is None:
        raise ValueError(f"Chromosome {input_chrom!r} is not in the {reference.name} "
                         f"reference. Example contigs: {reference.contigs[:10]}")
    return contig


def target_range(row, contig, contig_length):
    """
    Return (start, end) of a target region extended by FLANK_SIZE bp on each side.
    The end is exclusive (Hail intervals), hence the +1.
    """
    try:
        target_start, target_end = int(row[START_COLUMN]), int(row[END_COLUMN])
    except (TypeError, ValueError):
        raise ValueError(f"Invalid coordinates on {contig}: {START_COLUMN}={row[START_COLUMN]!r}, "
                         f"{END_COLUMN}={row[END_COLUMN]!r}")

    if target_start < 1 or target_end < target_start:
        raise ValueError(f"Invalid target coordinates: {contig}:{target_start}-{target_end}")

    start = max(1, target_start - FLANK_SIZE)
    end = min(contig_length, target_end + FLANK_SIZE + 1)
    return start, end


def merge_ranges(ranges):
    """Sort (start, end) ranges and merge the overlapping ones."""
    merged = []
    for start, end in sorted(ranges):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def build_intervals(targets, reference):
    """Return the sorted and merged Hail intervals of the target regions of one protein."""
    contig_order = {contig: i for i, contig in enumerate(reference.contigs)}

    ranges_by_contig = {}
    for _, row in targets.iterrows():
        contig = resolve_contig(str(row[CHROM_COLUMN]).strip(), contig_order, reference)
        ranges_by_contig.setdefault(contig, []).append(
            target_range(row, contig, reference.lengths[contig]))

    intervals = []
    for contig in sorted(ranges_by_contig, key=contig_order.get):
        for start, end in merge_ranges(ranges_by_contig[contig]):
            intervals.append(hl.Interval(
                hl.Locus(contig, start, reference_genome=reference.name),
                hl.Locus(contig, end, reference_genome=reference.name),
            ))
    return intervals


def subgroup_name(meta):
    """Name used in the column names of a frequency subgroup (value of 'gen_anc' or 'sex')."""
    return meta.get("gen_anc", meta.get("sex"))


def frequency_indices(ht_path):
    """
    Return the index of the overall group and {subgroup name: index} in the
    'freq' array of the Hail table. Stops if a group is not found in freq_meta.
    """
    freq_meta = hl.eval(hl.read_table(ht_path).index_globals().freq_meta)
    index_by_meta = {tuple(sorted(meta.items())): i for i, meta in enumerate(freq_meta)}

    def index_of(meta):
        key = tuple(sorted(meta.items()))
        if key not in index_by_meta:
            raise ValueError(f"Frequency group not found in freq_meta: {meta}")
        return index_by_meta[key]

    overall_index = index_of(OVERALL_FREQ_GROUP)
    subgroup_indices = {subgroup_name(meta): index_of(meta) for meta in FREQ_SUBGROUPS}
    return overall_index, subgroup_indices


def export_frequency_table(ht_path, intervals, output_path, overall_index, subgroup_indices):
    """
    Read the Hail table on the given intervals, add the frequency columns,
    remove the unneeded fields and export the table as a TSV file.
    """
    ht = hl.read_table(ht_path, _intervals=intervals) if intervals else hl.read_table(ht_path)
    if N_PARTITIONS:
        ht = ht.repartition(N_PARTITIONS)

    # Overall frequencies
    overall = ht.freq[overall_index]
    ht = ht.annotate(
        allele_count=overall.AC,
        allele_number=overall.AN,
        allele_frequency=overall.AF,
        homozygote_count=overall.homozygote_count,
    )

    # Frequencies of each subgroup (ancestries and sexes)
    for name, index in subgroup_indices.items():
        ht = ht.annotate(**{
            f"{name}_allele_frequency": ht.freq[index].AF,
            f"{name}_allele_count": ht.freq[index].AC,
            f"{name}_allele_number": ht.freq[index].AN,
        })

    to_drop = [f for f in FIELDS_TO_DROP if f in ht.row.dtype.fields]
    if to_drop:
        ht = ht.drop(*to_drop)

    ht.export(str(output_path))


def remove_crc_file(output_path):
    """Remove the checksum file written by Hail next to the exported file (.<name>.crc)."""
    crc_file = output_path.parent / f".{output_path.name}.crc"
    if crc_file.exists():
        crc_file.unlink()


# =============================================================================
# MAIN
# =============================================================================

def main():
    total_start = time.time()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Hail and Spark
    initialize_hail(LOG_DIR)
    reference = hl.get_reference(REFERENCE_GENOME)

    # 2. Target regions, grouped by protein
    targets = load_targets(INPUT_TSV, TEST_MODE, N_TEST_ROWS)
    groups = targets.groupby(PROTEIN_COLUMN, sort=True)
    if TEST_MODE:
        print(f"[WARNING] Test mode: only the first {N_TEST_ROWS} rows of {INPUT_TSV.name} are used.")
    print(f"[INFO] {len(targets)} target rows, {groups.ngroups} distinct protein IDs.")

    # 3. Checks done once, before the long computations
    output_files = output_files_per_protein(groups.groups.keys(), OUTPUT_DIR)
    overall_index, subgroup_indices = frequency_indices(HAIL_TABLE)
    print(f"[INFO] Frequency subgroups: {list(subgroup_indices.keys())}")

    # 4. One gnomAD file per protein
    n_exported, n_skipped = 0, 0
    for i, (protein_id, protein_targets) in enumerate(groups, start=1):
        output_path = output_files[protein_id]

        if SKIP_EXISTING_FILES and output_path.exists():
            print(f"[INFO] ({i}/{groups.ngroups}) {protein_id}: file already exists, skipped.")
            n_skipped += 1
            continue

        start = time.time()
        intervals = build_intervals(protein_targets, reference)
        export_frequency_table(HAIL_TABLE, intervals, output_path, overall_index, subgroup_indices)
        remove_crc_file(output_path)
        n_exported += 1

        print(f"[INFO] ({i}/{groups.ngroups}) {protein_id}: {len(protein_targets)} target row(s), "
              f"{len(intervals)} merged interval(s) -> {output_path.name} "
              f"({time.time() - start:.1f} s)")

    # 5. Final report
    print(f"[RESULT] {n_exported} file(s) exported, {n_skipped} skipped, in {OUTPUT_DIR}")
    print(f"[INFO] Total processing time: {time.time() - total_start:.1f} s.")


if __name__ == "__main__":
    main()