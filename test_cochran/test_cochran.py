#!/usr/bin/env python3
# -*- coding: utf-8 -*-


### PYTHON SCRIPT - COCHRAN'S Q TEST : HETEROGENEITY OF A SNP EFFECT BETWEEN k SUMMARY STATISTICS FILES  ###


### Inputs: - k summary statistics files (k >= 2), one per group to compare (sex, cohort, ancestry...)   ###
###         - the names of their columns (ID, alleles, BETA, SE) : see COLUMNS below                     ###


### Output: - one table : per SNP, BETA and SE of each group, the pooled effect, Q, df, p_Q and I2       ###


### Execution time (mean): 2.07 sec                                                                      ###
### Author: Océane Li                                                                                    ###
### File created on: 19/11/2025                                                                          ###
### Last update: 03/12/2025                                                                              ###


### Note: Do NOT run this script directly on the login node of the cluster via `python3`.                ###
###       Use the submission script 'run_test_cochran.sh' with sbatch to execute on a compute node.      ###


# ====================================================================== #
# Elements to adjust (if the input files are in a different format):     #
# - COLUMNS (names of the columns in the sumstat files)                  #
# - SEPARATOR ("\t" for tsv, "," for csv, " " for space-separated)       #
# - P_THRESHOLDS (thresholds on p_Q counted in the log)                  #
# ====================================================================== #

"""
Assumptions
- The k groups are independent samples (no individual in two groups).
- BETA is on the same scale in all groups : log(OR) for a binary trait, same units for a quantitative trait.
"""

### Python 3.12.9 ###
import polars as pl    # polars-1.39.3 (Pasteur)
import numpy as np
from scipy.stats import chi2
import argparse
from datetime import datetime
import time
 
 
parser = argparse.ArgumentParser(description="Cochran's Q test of heterogeneity between k GWAS summary statistics files")
parser.add_argument("--k", type=int, default=2, help="Number of groups to compare (k >= 2) ; must equal the number of files given to --sumstats")
parser.add_argument("--sumstats", type=str, nargs="+", required=True, help="The k summary statistics files (one per group)")
parser.add_argument("--labels", type=str, nargs="+", default=None, help="The k group names ; default : g1 g2 ...")
parser.add_argument("--min-groups", type=int, default=2, help="Smallest number of groups in which a SNP must be present to be tested (>= 2, <= k)")
parser.add_argument("--out", type=str, default="cochran_q_results.tsv", help="Output table (TSV)")
args = parser.parse_args()
 
K = args.k
if K < 2:
    parser.error("--k must be at least 2")
if len(args.sumstats) != K:
    parser.error(f"--k is {K} but {len(args.sumstats)} files were given to --sumstats")
GROUPS = args.labels if args.labels else [f"g{i + 1}" for i in range(K)]
if len(GROUPS) != K or len(set(GROUPS)) != K:
    parser.error(f"--labels must contain {K} different names")
MIN_GROUPS = args.min_groups
if not 2 <= MIN_GROUPS <= K:
    parser.error(f"--min-groups must be between 2 and k ({K})")
FILES = dict(zip(GROUPS, args.sumstats))
OUTPUT_FILE = args.out
 
SEPARATOR = "\t"

COLUMNS = {  # EDITABLE : left = role (do not change), right = name in YOUR files
    "ID": "ID",          
    "CHR": "#CHROM",     
    "POS": "POS",       
    "A1": "A1",          # effect allele (the allele BETA refers to)
    "A0": "OMITTED",     # other allele
    "BETA": "BETA",      
    "SE": "SE_BETA",
}
 
P_THRESHOLDS = [0.05, 5e-8]  # EDITABLE (thresholds on p_Q counted in the log ; 0.05 / number of SNPs tested is added)

 
#
 
 
def load_group(path: str, label: str, ids: list[str] | None) -> pl.DataFrame:
    c = COLUMNS
    lf = pl.scan_csv(path, separator=SEPARATOR, quote_char=None, infer_schema_length=10000,
                     schema_overrides={c["CHR"]: pl.Utf8, c["ID"]: pl.Utf8})
    missing = [v for v in c.values() if v not in lf.collect_schema().names()]
    if missing:
        raise ValueError(f"Column(s) {missing} not found in {path}. Adjust COLUMNS (and SEPARATOR) at the top of the script.")
    lf = lf.select([
        pl.col(c["ID"]).alias("ID"),
        pl.col(c["CHR"]).alias(f"CHR_{label}"),
        pl.col(c["POS"]).alias(f"POS_{label}"),
        pl.col(c["A1"]).cast(pl.Utf8).str.to_uppercase().alias(f"A1_{label}"),
        pl.col(c["A0"]).cast(pl.Utf8).str.to_uppercase().alias(f"A0_{label}"),
        pl.col(c["BETA"]).cast(pl.Float64, strict=False).alias(f"BETA_{label}"),
        pl.col(c["SE"]).cast(pl.Float64, strict=False).alias(f"SE_{label}"),
    ])
    lf = lf.filter(pl.col(f"BETA_{label}").is_not_null() & pl.col(f"SE_{label}").is_not_null() & (pl.col(f"SE_{label}") > 0))
    if ids is not None:
        lf = lf.filter(pl.col("ID").is_in(ids))
    return lf.collect(engine="streaming").unique(subset="ID", keep="first")
 
 
#
 
 
def add_group_counts(df: pl.DataFrame) -> pl.DataFrame:
    """
    Add n_groups (number of groups where the SNP is present) and groups_present (their names, comma-separated).
    """
    present = [pl.col(f"BETA_{g}").is_not_null() for g in GROUPS]
    return df.with_columns(
        pl.sum_horizontal([p.cast(pl.Int32) for p in present]).alias("n_groups"),
        pl.concat_str([pl.when(p).then(pl.lit(g + ",")).otherwise(pl.lit("")) for p, g in zip(present, GROUPS)])
            .str.strip_chars_end(",").alias("groups_present"),
    )
 
 
#
 
 
def align_alleles(df: pl.DataFrame) -> tuple[pl.DataFrame, int]:
    """
    Put the BETA of every group on the same effect allele : the one of the first group that has the SNP.
    The BETA sign is flipped when a group has A1 and A0 swapped. A SNP whose alleles do not match
    (neither the same nor swapped) in a group where it is present is removed.
    Returns the table and the number of SNPs removed.
    """
    n_before = df.height
    df = df.with_columns(
        pl.coalesce([pl.col(f"A1_{g}") for g in GROUPS]).alias("A1"),   # reference alleles
        pl.coalesce([pl.col(f"A0_{g}") for g in GROUPS]).alias("A0"),
    )
    keep = pl.lit(True)
    for g in GROUPS:
        same = (pl.col(f"A1_{g}") == pl.col("A1")) & (pl.col(f"A0_{g}") == pl.col("A0"))
        swapped = (pl.col(f"A1_{g}") == pl.col("A0")) & (pl.col(f"A0_{g}") == pl.col("A1"))
        df = df.with_columns(
            pl.when(swapped).then(-pl.col(f"BETA_{g}")).otherwise(pl.col(f"BETA_{g}")).alias(f"BETA_{g}"),
            (pl.col(f"A1_{g}").is_null() | same | swapped).alias(f"_ok_{g}"),  # a group where the SNP is absent never blocks it
        )
        keep = keep & pl.col(f"_ok_{g}")
    df = df.filter(keep).drop([f"_ok_{g}" for g in GROUPS])
    return df, n_before - df.height
 
 
#
 
 
def cochran_q(betas: np.ndarray, ses: np.ndarray) -> dict:
    present = ~np.isnan(betas) & ~np.isnan(ses)
    n_groups = present.sum(axis=1)
    b = np.where(present, betas, 0.0)
    w = np.where(present, 1.0 / np.where(present, ses, 1.0) ** 2, 0.0)       # weight of each group (0 if absent)
    w_sum = w.sum(axis=1)
    beta_meta = (w * b).sum(axis=1) / w_sum                                    # pooled effect (inverse-variance weighted mean)
    se_meta = 1.0 / np.sqrt(w_sum)
    q = (w * (b - beta_meta[:, None]) ** 2).sum(axis=1)                        # Cochran's Q (absent groups add 0)
    df = n_groups - 1
    testable = df >= 1
    p_q = np.where(testable, chi2.sf(q, np.maximum(df, 1)), np.nan)            # P(chi2_df >= Q), df specific to each SNP
    with np.errstate(divide="ignore", invalid="ignore"):
        i2 = np.where(testable & (q > 0), np.maximum(0.0, (q - df) / q), np.where(testable, 0.0, np.nan))
    z_meta = beta_meta / se_meta
    p_meta = 2 * chi2.sf(z_meta ** 2, 1)                                       # two-sided p of the pooled effect
    return {"n_groups": n_groups, "beta_meta": beta_meta, "se_meta": se_meta, "z_meta": z_meta, "p_meta": p_meta,
            "Q": q, "df": df, "p_Q": p_q, "I2": i2}
 
 
#
 
 
def main() -> None:
    start_time = time.time()
    print(f"\nJob started at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n", flush=True)
    print(f"###  COCHRAN'S Q  |  k = {K} groups : {GROUPS}  |  SNPs tested if present in >= {MIN_GROUPS} groups  ###\n", flush=True)
 
    ids = None
 
    df = None
    for g in GROUPS:
        sub = load_group(FILES[g], g, ids)
        print(f"  [{g}] {sub.height} SNPs read ({FILES[g]})", flush=True)
        df = sub if df is None else df.join(sub, on="ID", how="full", coalesce=True)
    print(f"  {df.height} distinct SNPs in the {K} files", flush=True)
 
    # number of groups per SNP ; keep the SNPs that can be tested
    df = add_group_counts(df)
    counts = df.group_by("n_groups").len().sort("n_groups")
    for n_g, n_snp in counts.iter_rows():
        print(f"  present in {n_g} group(s) : {n_snp} SNPs" + ("   -> not tested" if n_g < MIN_GROUPS else ""), flush=True)
    df = df.filter(pl.col("n_groups") >= MIN_GROUPS)
 
    # check alleles
    df, n_removed = align_alleles(df)
    print(f"  {n_removed} SNPs removed (alleles do not match between groups) ; {df.height} SNPs tested", flush=True)
 
    # cochran
    betas = np.column_stack([df[f"BETA_{g}"].fill_null(float("nan")).to_numpy() for g in GROUPS])
    ses = np.column_stack([df[f"SE_{g}"].fill_null(float("nan")).to_numpy() for g in GROUPS])
    res = cochran_q(betas, ses)
 
    out = df.select(["ID",
                     pl.coalesce([pl.col(f"CHR_{g}") for g in GROUPS]).alias("CHR"),
                     pl.coalesce([pl.col(f"POS_{g}") for g in GROUPS]).alias("POS"),
                     "A1", "A0", "n_groups", "groups_present"])
    for g in GROUPS:
        out = out.with_columns(df[f"BETA_{g}"].alias(f"BETA_{g}"), df[f"SE_{g}"].alias(f"SE_{g}"))
    for name, values in res.items():
        if name != "n_groups":
            out = out.with_columns(pl.Series(name, values))
    if K == 2:
        z_diff = (betas[:, 0] - betas[:, 1]) / np.sqrt(ses[:, 0] ** 2 + ses[:, 1] ** 2)
        out = out.with_columns(pl.Series(f"z_diff_{GROUPS[0]}_minus_{GROUPS[1]}", z_diff))
    out = out.sort(["p_Q", "ID"], nulls_last=True)
    out.write_csv(OUTPUT_FILE, separator="\t")
 
    #
    
    n = out.height
    thresholds = sorted(set(P_THRESHOLDS + ([0.05 / n] if n else [])), reverse=True)
    print(f"\nOutput file: {OUTPUT_FILE}")
    print(f"{n} SNPs tested (df = n_groups - 1, from 1 to {K - 1})")
    p_q = res["p_Q"]
    for t in thresholds:
        print(f"  p_Q < {t:.2e} : {int((p_q < t).sum())} SNPs" + ("   (0.05 / number of SNPs tested)" if n and abs(t - 0.05 / n) < 1e-300 else ""))
    full = res["n_groups"] == K
    print(f"  SNPs present in all {K} groups : {int(full.sum())} ; among them p_Q < 0.05 / {int(full.sum())} : "
          f"{int((p_q[full] < 0.05 / max(int(full.sum()), 1)).sum())}")
    with pl.Config(tbl_rows=15, tbl_cols=20, tbl_width_chars=250):
        print(out.head(15))
 
    print(f"\nJob finished at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"Execution time: {round(time.time() - start_time, 2)} sec.")
    print("--------------------(end script)\n")
 
 
if __name__ == "__main__":
    main()
 

###  END_SCRIPT  ###
 
