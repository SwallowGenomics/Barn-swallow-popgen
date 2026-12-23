#!/usr/bin/env bash
set -euo pipefail
# Step 1: Align PacBio HiFi reads to bHirRus1 (GCF_015227805.2) with pbmm2 v1.13.0 (minimap2 v2.26)

REF_FASTA="${1:-bHirRus1.pri.fna}"
SAMPLE_LIST="${2:-hifi_127_samples.txt}"

pbmm2 index "${REF_FASTA}" index_reference_hr.mmi

while read -r SAMPLE FASTQ_PATH; do
  pbmm2 align --sample "${SAMPLE}" --sort --preset HIFI     index_reference_hr.mmi "${FASTQ_PATH}" "${SAMPLE}_aligned.bam"
  samtools index "${SAMPLE}_aligned.bam"
done < "${SAMPLE_LIST}"
