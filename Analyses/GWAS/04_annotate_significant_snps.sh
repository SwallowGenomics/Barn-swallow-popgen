#!/usr/bin/env bash
# Annotate the 44 FDR-significant GWAS SNPs against bHirRus1 RefSeq gene features

#!/bin/bash
set -euo pipefail

############################################################
# CONFIG -- edit these two paths for your server
############################################################
SNP_BED="significant_snps.bed"          # 0-based BED coordinates of FDR-significant SNPs
GTF="your_annotation.gtf"               # <-- point this to your actual GTF
WINDOW=10000                             # +/- 10 kb for "nearby gene" search

############################################################
# 0. Sanity check: chromosome naming must match between files
############################################################
echo "== Chromosomes in SNP file =="
cut -f1 "$SNP_BED" | sort -u

echo "== Chromosomes in GTF (first 10) =="
grep -v "^#" "$GTF" | cut -f1 | sort -u | head

# If these look completely different (e.g. NC_053452.1 vs chr1),
# STOP here and sort out a chromosome name mapping before continuing.

############################################################
# 1. Extract only "gene" features from the GTF, convert to BED
############################################################
awk 'BEGIN{OFS="\t"} $3=="gene" {
    match($0, /gene_id "([^"]+)"/, gid);
    match($0, /gene_name "([^"]+)"/, gname);
    id   = (gid[1]   != "" ? gid[1]   : "NA");
    name = (gname[1] != "" ? gname[1] : id);
    print $1, $4-1, $5, id"|"name, ".", $7
}' "$GTF" > genes.bed

echo "Extracted $(wc -l < genes.bed) gene features from GTF"

############################################################
# 2. Sort both files (required by bedtools -sorted mode)
############################################################
sort -k1,1 -k2,2n "$SNP_BED" > snps_sorted.bed
sort -k1,1 -k2,2n genes.bed  > genes_sorted.bed

############################################################
# 3. Exact overlap: SNP falls INSIDE a gene body
############################################################
bedtools intersect -a snps_sorted.bed -b genes_sorted.bed -wa -wb \
  > snps_within_genes.txt

echo "SNPs falling inside a gene body: $(wc -l < snps_within_genes.txt)"

############################################################
# 4. Nearby genes within +/- WINDOW bp (catches promoters/
#    regulatory regions even if the SNP isn't inside the gene)
############################################################
bedtools window -a snps_sorted.bed -b genes_sorted.bed -w "$WINDOW" \
  > snps_near_genes_window.txt

echo "SNPs with a gene within ${WINDOW} bp: $(wc -l < snps_near_genes_window.txt | awk '{print $1}')"

############################################################
# 5. Distance to the single closest gene for EVERY SNP
#    (useful for SNPs with no gene even within the window)
############################################################
bedtools closest -a snps_sorted.bed -b genes_sorted.bed -d \
  > snps_closest_gene.txt

echo "Closest-gene distance table written for all SNPs"

############################################################
# 6. Tidy combined summary table
############################################################
{
  echo -e "SNP\tSNP_chr\tSNP_pos\tgene_id\tgene_name\tgene_chr\tgene_start\tgene_end\tstrand\tdistance_bp\tstatus"
  awk 'BEGIN{OFS="\t"} {
      split($10, g, "|");
      dist = $11;
      status = (dist == 0) ? "inside_gene" : "nearby";
      print $4, $1, $3, g[1], g[2], $5, $6+1, $7, $9, dist, status
  }' snps_closest_gene.txt
} > snps_gene_annotation_summary.txt

echo ""
echo "Done. Key output files:"
echo "  - snps_within_genes.txt           : SNPs strictly inside a gene"
echo "  - snps_near_genes_window.txt      : SNPs with a gene within +/- ${WINDOW} bp"
echo "  - snps_closest_gene.txt           : closest gene + distance for every SNP"
echo "  - snps_gene_annotation_summary.txt: tidy combined table (open in Excel/R)"
