#!/usr/bin/env bash
set -euo pipefail
# Pairwise 10-kb window FST (>= 30 SNPs/window), z-score standardization, and top 1% ROI gene intersection

VCF_114="${1:-snps.def.between.pop.114samples.vcf.gz}"
POP1_LIST="${2:-israel.samples}"
POP2_LIST="${3:-italy.samples}"
REF_GFF="${4:-GCF_015227805.2_bHirRus1.pri.v3_genomic.gff}"
PREFIX="${5:-isr_ita}"

vcftools --gzvcf "${VCF_114}" --weir-fst-pop "${POP1_LIST}" --weir-fst-pop "${POP2_LIST}" --out "${PREFIX}_per_snp"

# Average per-SNP FST within non-overlapping 10-kb windows requiring >= 30 SNPs
awk 'NR>1 && $3 != "-nan" {
  f = ($3 < 0 ? 0 : $3);
  w = int(($2 - 1) / 10000) * 10000;
  key = $1 "\t" w "\t" (w + 10000);
  sum[key] += f; cnt[key] += 1
} END {
  OFS="\t";
  print "CHROM","START","END","N_VARIANTS","MEAN_FST";
  for (k in sum) if (cnt[k] >= 30) print k, cnt[k], sum[k]/cnt[k]
}' "${PREFIX}_per_snp.weir.fst" | sort -k1,1 -k2,2n > "${PREFIX}_10kb_min30.tsv"

Rscript -e '
  d <- read.delim("'"${PREFIX}"'_10kb_min30.tsv")
  d$zFst <- as.numeric(scale(d$MEAN_FST))
  write.table(d, "'"${PREFIX}"'_10kb_min30_zFst.tsv", sep="\t", quote=FALSE, row.names=FALSE)
  q99 <- quantile(d$MEAN_FST, 0.99, na.rm=TRUE)
  roi <- subset(d, MEAN_FST >= q99)
  write.table(roi[,1:3], "'"${PREFIX}"'_top1pct_ROI.bed", sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
'

bedtools intersect -a "${PREFIX}_top1pct_ROI.bed" -b <(awk '$3=="gene"' "${REF_GFF}") -wa -wb > "${PREFIX}_top1pct_ROI_genes.tsv"
