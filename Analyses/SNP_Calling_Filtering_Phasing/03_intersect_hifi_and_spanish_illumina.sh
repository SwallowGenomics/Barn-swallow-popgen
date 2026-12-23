#!/usr/bin/env bash
set -euo pipefail
# Combine n = 106 HiFi SNP callset with n = 8 Illumina-resequenced Spanish samples -> n = 114 SNP dataset

HIFI_VCF="${1:-snp_def_phased_renamed.vcf.gz}"
ILLUMINA_SPA_VCF="${2:-snps_filtered_spa_8samples.vcf.gz}"
THREADS="${3:-32}"

bcftools filter --threads "${THREADS}" -e 'F_MISSING > 0.25' -Oz -o hifi.fmiss025.vcf.gz "${HIFI_VCF}"
bcftools index -t hifi.fmiss025.vcf.gz
bcftools index -t "${ILLUMINA_SPA_VCF}"

# Retain shared sites across both datasets and merge the 106 HiFi + 8 Spanish Illumina samples
bcftools isec --threads "${THREADS}" -p isec_hifi_spa hifi.fmiss025.vcf.gz "${ILLUMINA_SPA_VCF}"
bgzip -f isec_hifi_spa/0002.vcf && bcftools index -t isec_hifi_spa/0002.vcf.gz
bgzip -f isec_hifi_spa/0003.vcf && bcftools index -t isec_hifi_spa/0003.vcf.gz

bcftools merge --threads "${THREADS}" isec_hifi_spa/0002.vcf.gz isec_hifi_spa/0003.vcf.gz   | bcftools filter --threads "${THREADS}" -e 'F_MISSING > 0.25 || MAF < 0.05'   -Oz -o snps.def.between.pop.114samples.vcf.gz
bcftools index -t snps.def.between.pop.114samples.vcf.gz
