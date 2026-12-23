#!/usr/bin/env bash
set -euo pipefail
# Step 2: Multi-caller SV discovery (pbsv joint calling + Sniffles2 + cuteSV)

REF_FASTA="${1:-bHirRus1.pri.fna}"
TRF_BED="${2:-bHirRus1_tandem_repeats.bed}"
SAMPLE_LIST="${3:-hifi_127_samples.txt}"
THREADS="${4:-32}"

mkdir -p pbsv_out sniffles2_out cutesv_out

# 2a. pbsv: per-sample signature discovery followed by cohort joint calling
while read -r SAMPLE _; do
  pbsv discover --hifi --tandem-repeats "${TRF_BED}" "${SAMPLE}_aligned.bam" "pbsv_out/${SAMPLE}.svsig.gz"
done < "${SAMPLE_LIST}"

pbsv call --hifi -j "${THREADS}" "${REF_FASTA}" pbsv_out/*.svsig.gz pbsv_out/joint_pbsv_all.vcf
bgzip -f pbsv_out/joint_pbsv_all.vcf && bcftools index -t pbsv_out/joint_pbsv_all.vcf.gz

while read -r SAMPLE _; do
  bcftools view -s "${SAMPLE}" -Oz -o "pbsv_out/${SAMPLE}.pbsv.vcf.gz" pbsv_out/joint_pbsv_all.vcf.gz
done < "${SAMPLE_LIST}"

# 2b. Sniffles2 & 2c. cuteSV per-sample discovery
while read -r SAMPLE _; do
  sniffles --input "${SAMPLE}_aligned.bam"     --tandem-repeats "${TRF_BED}"     --reference "${REF_FASTA}"     --output-rnames --threads 16     --vcf "sniffles2_out/${SAMPLE}.sniffles2.vcf"

  mkdir -p "cutesv_out/work_${SAMPLE}"
  cuteSV --threads "${THREADS}" --report_readid --sample "${SAMPLE}" --genotype     --min_support 2     --max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9     --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5     --min_size 50     "${SAMPLE}_aligned.bam" "${REF_FASTA}" "cutesv_out/${SAMPLE}.cutesv.vcf" "cutesv_out/work_${SAMPLE}"
done < "${SAMPLE_LIST}"
