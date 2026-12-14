import os
import pandas as pd

F_MATCH = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/merged_variants_in_genes_290926.tsv"
OUTPUT_DIR = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/test_variants_290926"
os.makedirs(OUTPUT_DIR, exist_ok=True)

m = pd.read_csv(F_MATCH, sep="\t", low_memory=False)
ok = m[m["ALLELE_ORIENTATION"] != "mismatch"]

print("Nb de cibles (GENE) avec au moins 1 variant :", ok["GENE"].nunique())
print("Variants sans symbole VEP (intergéniques)  :", ok["GENE_SYMBOL"].isna().sum())

# Fenêtre réelle de chaque cible (approchée par les variants retrouvés)
span = (ok.groupby(["GENE", "CHR"])
          .agg(start=("POS", "min"), end=("POS", "max"),
               n_variants=("rsID", "nunique"),
               symboles_VEP=("GENE_SYMBOL",
                             lambda x: ", ".join(sorted(x.dropna().unique()))))
          .reset_index())
span["span_kb"] = (span["end"] - span["start"]) / 1e3

print("\nNb de cibles par chromosome (doit être 1 par cible) :")
print(span["GENE"].value_counts().value_counts())
print("\nÉtendue par cible (kb) :")
print(span["span_kb"].describe())

# Surface totale (fenêtres fusionnées si chevauchement)
total = 0
for chrom, d in span.groupby("CHR"):
    iv = sorted(zip(d["start"], d["end"]))
    cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce: ce = max(ce, e)
        else: total += ce - cs; cs, ce = s, e
    total += ce - cs
print(f"\nSurface totale couverte : {total/1e6:.2f} Mb ({100*total/3.1e9:.2f} % du génome)")

f_out = os.path.join(OUTPUT_DIR, "fenetres_par_cible.tsv")
span.sort_values(["CHR", "start"]).to_csv(f_out, sep="\t", index=False)
print(">> Tableau écrit :", os.path.abspath(f_out))