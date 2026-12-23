#!/usr/bin/env bash
set -euo pipefail
# PacBio HiFi SNP filtering and HiPhase phasing (bHirRus1 / GCF_015227805.2)
# Upstream per-sample DeepVariant v1.4.0 + GLnexus joint calling executed via:
# https://github.com/PacificBiosciences/pb-human-wgs-workflow-snakemake

RAW_HIFI_VCF="${1:-joint_hifi_glnexus.vcf.gz}"
REF_FASTA="${2:-bHirRus1.pri.fna}"
THREADS="${3:-32}"

# 1. Retain biallelic SNPs with QUAL > 30
bcftools view --threads "${THREADS}" -m2 -M2 -v snps -i 'QUAL > 30'   -Oz -o hifi.biallelic.qual30.vcf.gz "${RAW_HIFI_VCF}"

# 2. Compute mean site depth and set genotypes with GQ < 10 or DP > 3x mean to missing
MEAN_DP=$(vcftools --gzvcf hifi.biallelic.qual30.vcf.gz --site-mean-depth --stdout | awk 'NR>1 {s+=$3; n++} END {print s/n}')
MAX_DP=$(awk -v m="${MEAN_DP}" 'BEGIN {printf "%.0f", m*3}')

bcftools +setGT hifi.biallelic.qual30.vcf.gz --threads "${THREADS}" -Oz -o hifi.gq10.dpfilt.vcf.gz   -- -t q -n . -i "FMT/GQ < 10 || FMT/DP > ${MAX_DP}"

# 3. Identify and remove individuals with >60% missing genotypes (retains n = 106 of 127 HiFi samples)
vcftools --gzvcf hifi.gq10.dpfilt.vcf.gz --missing-indv --out hifi_indv_miss
awk 'NR>1 && $5 <= 0.60 {print $1}' hifi_indv_miss.imiss > keep_hifi_106.samples

bcftools view --threads "${THREADS}" -S keep_hifi_106.samples -Oz -o hifi.106samples.vcf.gz hifi.gq10.dpfilt.vcf.gz
bcftools index -t hifi.106samples.vcf.gz

# 4. Per-sample physical read-backed phasing with HiPhase v1.5.0
# (Run per sample providing the corresponding aligned HiFi BAM, then merge phased VCFs)
# hiphase --threads 16 --reference "${REF_FASTA}" --min-vcf-qual 10 #   --bam sample.hifi.bam --vcf sample.unphased.vcf.gz --output-vcf sample.phased.vcf.gz
