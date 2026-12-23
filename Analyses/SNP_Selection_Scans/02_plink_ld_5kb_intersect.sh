#!/usr/bin/env bash
set -euo pipefail
# Compute 5-kb windowed mean r^2 in PLINK v1.90b7 and intersect high-LD windows (r^2 >= 0.3) with FDR-significant iHS SNPs

POP_VCF="${1:-pop.autosomes.vcf.gz}"
SIG_IHS_BED="${2:-pop_sig_ihs_fdr005.bed}"
REF_GFF="${3:-GCF_015227805.2_bHirRus1.pri.v3_genomic.gff}"
OUT_PREFIX="${4:-pop}"

plink --vcf "${POP_VCF}" --double-id --allow-extra-chr --r2 --ld-window-kb 5 --ld-window 99999 --ld-window-r2 0.0 --out "${OUT_PREFIX}_ld"

# Aggregate mean r^2 across non-overlapping 5-kb windows and retain windows with mean r^2 >= 0.30
awk 'NR>1 {
  win = int($2 / 5000) * 5000;
  key = $1 "\t" win "\t" (win + 5000);
  sum[key] += $7; cnt[key] += 1
} END {
  for (k in sum) {
    mean = sum[k] / cnt[k];
    if (mean >= 0.30) print k "\t" mean "\t" cnt[k]
  }
}' "${OUT_PREFIX}_ld.ld" | sort -k1,1 -k2,2n > "${OUT_PREFIX}_highLD_5kb_r2_0.3.bed"

# Intersect FDR-significant iHS SNPs with high-LD windows and RefSeq gene boundaries
bedtools intersect -a "${SIG_IHS_BED}" -b "${OUT_PREFIX}_highLD_5kb_r2_0.3.bed" -u   | bedtools intersect -a - -b <(awk '$3=="gene"' "${REF_GFF}") -wa -wb   > "${OUT_PREFIX}_sig_iHS_highLD_genes.tsv"
