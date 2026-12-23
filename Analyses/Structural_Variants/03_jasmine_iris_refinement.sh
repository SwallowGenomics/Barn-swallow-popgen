#!/usr/bin/env bash
set -euo pipefail
# Step 3: Per-sample insertion consensus polishing (Iris) and breakpoint normalization (Jasmine)
# Note: Iris requires read names (RNAMES) and is applied to Sniffles2 and cuteSV VCFs;
# pbsv VCFs undergo Jasmine normalization directly.

REF_FASTA="${1:-bHirRus1.pri.fna}"
SAMPLE="${2:?Usage: $0 <ref.fa> <sample> <caller_vcf> <bam> <is_pbsv:0|1> <out_vcf>}"
IN_VCF="${3}"
BAM="${4}"
IS_PBSV="${5:-0}"
OUT_VCF="${6}"

mkdir -p "refine_${SAMPLE}"
bcftools filter -e "INFO/SVTYPE='TRA' || INFO/SVTYPE='BND'" "${IN_VCF}" -Ov -o "refine_${SAMPLE}/no_tra.vcf"
echo "refine_${SAMPLE}/no_tra.vcf" > "refine_${SAMPLE}/vcf_list.txt"

if [[ "${IS_PBSV}" -eq 0 ]]; then
  jasmine file_list="refine_${SAMPLE}/vcf_list.txt" out_file="refine_${SAMPLE}/dup_to_ins.vcf" --dup_to_ins genome_file="${REF_FASTA}"
  iris genome_in="${REF_FASTA}" vcf_in="refine_${SAMPLE}/dup_to_ins.vcf" reads_in="${BAM}" vcf_out="refine_${SAMPLE}/iris_refined.vcf"
  STEP_VCF="refine_${SAMPLE}/iris_refined.vcf"
else
  STEP_VCF="refine_${SAMPLE}/no_tra.vcf"
fi

echo "${STEP_VCF}" > "refine_${SAMPLE}/norm_list.txt"
jasmine file_list="refine_${SAMPLE}/norm_list.txt" out_file="refine_${SAMPLE}/prenorm.vcf" --pre_normalize genome_file="${REF_FASTA}"
echo "refine_${SAMPLE}/prenorm.vcf" > "refine_${SAMPLE}/mark_list.txt"
jasmine file_list="refine_${SAMPLE}/mark_list.txt" out_file="${OUT_VCF}"   --mark_specific spec_reads=2 spec_len=50 min_dist=10 max_dist_linear=0.1 genome_file="${REF_FASTA}"
