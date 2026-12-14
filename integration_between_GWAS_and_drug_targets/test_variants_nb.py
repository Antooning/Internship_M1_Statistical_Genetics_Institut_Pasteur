import os
import pandas as pd

# =====================================================================
# PARAMÈTRES À ADAPTER
# =====================================================================
F_MATCH = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/merging_variants_and_targets_290926/merged_variants_in_genes_290926.tsv"
F_GWAS  = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_merged_290926/z_Hypertension_with_beta_SE_merged_per_ancestry_290926.tsv"

OUTPUT_DIR = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/output_variants_in_genes_290926/test_variants_290926"   # <-- mets le chemin que tu veux

os.makedirs(OUTPUT_DIR, exist_ok=True)               # crée le dossier s'il n'existe pas
def outpath(name):
    return os.path.join(OUTPUT_DIR, name)

out = []
def log(*x):
    s = " ".join(str(i) for i in x)
    print(s); out.append(s)

# =====================================================================
# FICHIER 1 : variants matchés GWAS x gènes cibles
# =====================================================================
m = pd.read_csv(F_MATCH, sep="\t", low_memory=False)
log("="*60); log("FICHIER 1 : variants matchés (gènes cibles)"); log("="*60)
log("Colonnes :", list(m.columns))
log("Nombre de lignes           :", len(m))
log("Nombre de rsID uniques     :", m["rsID"].nunique())
log("Nombre de gènes (symbol)   :", m["GENE_SYMBOL"].nunique())

occ = m["rsID"].value_counts()
log("rsID présents 1 seule fois :", (occ == 1).sum())
log("rsID répétés (>1 fois)     :", (occ > 1).sum())
log("Distribution du nb d'occurrences :")
log(occ.value_counts().sort_index().to_string())

# Cause 1 : lignes strictement identiques
log("\nLignes strictement identiques :", m.duplicated().sum())

# Cause 2 : même rsID dans plusieurs gènes
g_per_rs = m.groupby("rsID")["GENE_SYMBOL"].nunique()
log("rsID présents dans >1 gène :", (g_per_rs > 1).sum())
multi_gene = m[m["rsID"].isin(g_per_rs[g_per_rs > 1].index)]
pairs = (multi_gene.groupby("rsID")["GENE_SYMBOL"]
         .apply(lambda x: " / ".join(sorted(set(x)))).value_counts())
log("Groupes de gènes qui partagent des variants (top 15) :")
log(pairs.head(15).to_string())

# Cause 3 : multi-allélique
m["REF_ALT"] = m["REF"].astype(str) + ">" + m["ALT"].astype(str)
ra_per = m.groupby(["GENE_SYMBOL", "rsID"])["REF_ALT"].nunique()
log("Couples (gène, rsID) avec >1 REF/ALT (multi-alléliques) :", (ra_per > 1).sum())

# Orientation des allèles
log("\nALLELE_ORIENTATION (lignes) :")
log(m["ALLELE_ORIENTATION"].value_counts(dropna=False).to_string())

ok = m[m["ALLELE_ORIENTATION"] != "mismatch"]
log("Après suppression des 'mismatch' : lignes =", len(ok),
    "| rsID uniques =", ok["rsID"].nunique())
only_mm = set(m["rsID"]) - set(ok["rsID"])
log("rsID uniquement en 'mismatch' :", len(only_mm))
log("Doublons (gène, rsID) restants après retrait des mismatch :",
    ok.duplicated(["GENE_SYMBOL", "rsID"]).sum())

# Taille des régions couvertes
span = (ok.groupby(["GENE_SYMBOL", "CHR"])["POS"]
          .agg(["min", "max", "count"]).reset_index())
span["span_kb"] = (span["max"] - span["min"]) / 1e3
log("\nÉtendue des variants par gène (kb) :")
log(span["span_kb"].describe().to_string())
log("Les 10 gènes les plus étendus :")
log(span.sort_values("span_kb", ascending=False).head(10)
        [["GENE_SYMBOL", "CHR", "span_kb", "count"]].to_string(index=False))

total = 0
for chrom, d in span.groupby("CHR"):
    iv = sorted(zip(d["min"], d["max"]))
    cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce: ce = max(ce, e)
        else: total += ce - cs; cs, ce = s, e
    total += ce - cs
log(f"Surface totale couverte (régions fusionnées) : {total/1e6:.2f} Mb "
    f"(~{100*total/3.1e9:.2f} % du génome)")

f_ex1 = outpath("exemples_doublons_fichier1.tsv")
m[m["rsID"].isin(occ[occ > 1].index)].sort_values(["rsID", "GENE_SYMBOL"]) \
  .to_csv(f_ex1, sep="\t", index=False)

# =====================================================================
# FICHIER 2 : tous les variants GWAS
# =====================================================================
g = pd.read_csv(F_GWAS, sep="\t", low_memory=False)
log("\n" + "="*60); log("FICHIER 2 : tous les variants GWAS"); log("="*60)
log("Colonnes :", list(g.columns))
log("Nombre de lignes        :", len(g))
log("Nombre de rsID uniques  :", g["rsID"].nunique())
occ2 = g["rsID"].value_counts()
log("rsID répétés (>1 fois)  :", (occ2 > 1).sum())
log("Lignes identiques       :", g.duplicated().sum())
log("rsID ne commençant pas par 'rs' :", (~g["rsID"].astype(str).str.startswith("rs")).sum())

log("\nVariants avec un Z non manquant, par ancestry :")
for anc in ["AFR", "AMR", "EAS", "EUR"]:
    col = f"Z_{anc}"
    if col in g.columns:
        log(f"  {anc} : {g[col].notna().sum()}")
zcols = [c for c in g.columns if c.startswith("Z_")]
log("Nb d'ancestries disponibles par variant :")
log(g[zcols].notna().sum(axis=1).value_counts().sort_index().to_string())

f_ex2 = None
if (occ2 > 1).any():
    f_ex2 = outpath("exemples_doublons_fichier2.tsv")
    g[g["rsID"].isin(occ2[occ2 > 1].index)].sort_values("rsID") \
      .to_csv(f_ex2, sep="\t", index=False)

# =====================================================================
# CROISEMENT
# =====================================================================
log("\n" + "="*60); log("CROISEMENT"); log("="*60)
rs_m, rs_g = set(m["rsID"]), set(g["rsID"])
log("rsID uniques du fichier 1 présents dans le fichier 2 :", len(rs_m & rs_g), "/", len(rs_m))
log(f"Proportion des rsID GWAS uniques dans les fenêtres : "
    f"{100*ok['rsID'].nunique()/len(rs_g):.2f} %")

# =====================================================================
# ÉCRITURE DU RÉSUMÉ
# =====================================================================
f_resume = outpath("resume_doublons.txt")
with open(f_resume, "w") as f:
    f.write("\n".join(out))

print("\n>> Fichiers écrits :")
print("  ", os.path.abspath(f_resume))
print("  ", os.path.abspath(f_ex1))
if f_ex2:
    print("  ", os.path.abspath(f_ex2))