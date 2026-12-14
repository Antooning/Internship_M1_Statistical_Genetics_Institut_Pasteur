#!/bin/bash
#SBATCH --job-name=find_nearest_gene
#SBATCH --output=/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/5.NEAREST_GENE/logs/find_nearest_gene_%j.out
#SBATCH --error=/pasteur/helix/projects/GGS_UKBIOBANK/WKD_OCEANE/UPC_PASTEUR/1.SCRIPTS/5.NEAREST_GENE/logs/find_nearest_gene_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --partition=ggs
#SBATCH --mem=8G



### BASH SCRIPT - FIND THE NEAREST GENE FOR EACH SNP GIVEN A GENCODE ANNOTATION FILE            ###


### Input: a BED file with SNPs (chr, pos-1, pos) and a GENCODE annotation file (gff3 format).  ###

### Output: a text file with the nearest gene for each SNP.                                     ###


### Author: Hanna Julienne & Océane Li                                                          ###
### Date of creation: 2024                                                                      ###
### Last update: 07/10/2026                                                                     ###


### Note: this script uses bedtools, which should be installed and available in the PATH.       ###
### bash command (Pasteur): module load bedtools/2.29.2                                         ###


module load bedtools/2.29.2


PHENO="AOA_cochran"  # EDITABLE
GENOME="hg19"  # EDITABLE (hg19 or hg38)


#


if [ "$GENOME" == "hg19" ]; then
    GENCODE_REF="19"
    GENCODE_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gff3.gz"
elif [ "$GENOME" == "hg38" ]; then
    GENCODE_REF="47"
    GENCODE_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gff3.gz"
else
    echo "Error: GENOME should be either 'hg19' or 'hg38'. Please edit the GENOME variable in the script."
    exit 1
fi


#


BED_INPUT="./ngene/bed_input/${GENOME}/${PHENO}_${GENOME}.bed"
BED_SORTED="./ngene/bed_input/${GENOME}/${PHENO}_${GENOME}.sorted.bed"

GENCODE_RAW="./ngene/raw/GENCODE/gencode.v${GENCODE_REF}.annotation.gff3.gz"
GENCODE_SORTED="./ngene/raw/GENCODE/gencode.v${GENCODE_REF}.annotation.sorted.gff3"
GENCODE_PC="./ngene/raw/GENCODE/gencode.v${GENCODE_REF}.annotation.sorted.protein_coding.gff3"

OUT_FULL="./ngene/results/${GENOME}/${PHENO}_ngene_${GENOME}.txt"
OUT_GENE="./ngene/results/${GENOME}/${PHENO}_ngene_${GENOME}_only.txt"


#


echo ""
echo "Genome: $GENOME (GENCODE v$GENCODE_REF)"
echo ""

sort -k1,1 -k2,2n "$BED_INPUT" > "$BED_SORTED"
wget -nc "$GENCODE_URL" -P ./ngene/raw/GENCODE/
bedtools sort -i "$GENCODE_RAW" > "$GENCODE_SORTED"
grep -P '\tgene\t' "$GENCODE_SORTED" | grep 'gene_type=protein_coding' > "$GENCODE_PC"
bedtools closest -a "$BED_SORTED" -b "$GENCODE_PC" -d > tmp
mv tmp "$OUT_FULL"
cat "$OUT_FULL" | sed 's/ID=.*gene_name=//g' | sed 's/;.*//g' > "$OUT_GENE"

echo "Analysis done for $GENOME | $PHENO"
echo "Results available in $OUT_GENE"
echo ""
