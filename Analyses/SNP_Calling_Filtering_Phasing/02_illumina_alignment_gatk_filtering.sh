#!/usr/bin/env bash
set -euo pipefail
# Illumina short-read QC, alignment, GATK v4.5.0.0 joint genotyping, and filtering

REF_FASTA="${1:-bHirRus1.pri.fna}"
SAMPLE_LIST="${2:-illumina_samples.txt}"
THREADS="${3:-32}"

# 1. Read alignment (minimap2 v2.26-r1175), duplicate marking (Picard v2.23.4), and overlap clipping (bamUtil v1.0.15)
while read -r SAMPLE R1 R2; do
  minimap2 -ax sr -t "${THREADS}" -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA"     "${REF_FASTA}" "${R1}" "${R2}"     | samtools sort -@ 8 -o "${SAMPLE}.sorted.bam"
  samtools index "${SAMPLE}.sorted.bam"
  samtools flagstat "${SAMPLE}.sorted.bam" > "${SAMPLE}.flagstat.txt"

  picard MarkDuplicates I="${SAMPLE}.sorted.bam" O="${SAMPLE}.dedup.bam" M="${SAMPLE}.dup_metrics.txt" REMOVE_DUPLICATES=true
  samtools sort -@ 8 -o "${SAMPLE}.dedup.sorted.bam" "${SAMPLE}.dedup.bam"
  samtools index "${SAMPLE}.dedup.sorted.bam"

  bam clipOverlap --in "${SAMPLE}.dedup.sorted.bam" --out "${SAMPLE}.clipped.bam" --stats
  samtools index "${SAMPLE}.clipped.bam"

  gatk HaplotypeCaller -R "${REF_FASTA}" -I "${SAMPLE}.clipped.bam" -O "${SAMPLE}.g.vcf.gz" -ERC GVCF
done < "${SAMPLE_LIST}"

# 2. Joint genotyping and SNP hard filtering (GATK v4.5.0.0)
GVCF_ARGS=$(awk '{printf "-V %s.g.vcf.gz ", $1}' "${SAMPLE_LIST}")
gatk CombineGVCFs -R "${REF_FASTA}" ${GVCF_ARGS} -O combined.illumina.g.vcf.gz
gatk GenotypeGVCFs -R "${REF_FASTA}" -V combined.illumina.g.vcf.gz -O joint.illumina.vcf.gz
gatk SelectVariants -R "${REF_FASTA}" -V joint.illumina.vcf.gz --select-type-to-include SNP -O joint.illumina.snps.vcf.gz

gatk VariantFiltration -R "${REF_FASTA}" -V joint.illumina.snps.vcf.gz -O joint.illumina.hardfilt.vcf.gz   --filter-name "QUAL30" --filter-expression "QUAL < 30.0"   --filter-name "QD2"    --filter-expression "QD < 2.0"   --filter-name "SOR3"   --filter-expression "SOR > 3.0"   --filter-name "FS60"   --filter-expression "FS > 60.0"   --filter-name "MQ40"   --filter-expression "MQ < 40.0"   --filter-name "MQRS"   --filter-expression "MQRankSum < -12.5"   --filter-name "RPRS"   --filter-expression "ReadPosRankSum < -8.0"

bcftools view --threads "${THREADS}" -f PASS -m2 -M2 -v snps -Oz -o illumina.pass.biallelic.vcf.gz joint.illumina.hardfilt.vcf.gz

# 3. Soft filtering (site mean DP <= 2x genome-wide mean; FMT/GQ >= 20; 4 <= FMT/DP <= 2x mean)
MEAN_DP=$(vcftools --gzvcf illumina.pass.biallelic.vcf.gz --site-mean-depth --stdout | awk 'NR>1 {s+=$3; n++} END {print s/n}')
MAX_DP=$(awk -v m="${MEAN_DP}" 'BEGIN {printf "%.0f", m*2}')

bcftools filter --threads "${THREADS}" -e "INFO/DP > (${MAX_DP} * N_SAMPLES)" illumina.pass.biallelic.vcf.gz   | bcftools +setGT -Oz -o illumina.softfilt.vcf.gz -- -t q -n . -i "FMT/GQ < 20 || FMT/DP < 4 || FMT/DP > ${MAX_DP}"
bcftools index -t illumina.softfilt.vcf.gz
