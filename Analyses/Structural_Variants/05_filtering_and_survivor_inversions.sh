#!/usr/bin/env bash
set -euo pipefail
# Step 5: Genotype read-depth masking, <60% sample missingness filter, F_MISS <= 0.30, MAF >= 0.05, and SURVIVOR inversion deduplication

for SVTYPE in DEL INS DUP INV; do
  IN_VCF="truvari_pass2_${SVTYPE}.vcf.gz"

  # 1. Retain PASS polymorphic variants and mask low (<2) or excessive (>15) read-support genotypes
  bcftools view -f PASS "${IN_VCF}"     | bcftools filter -e 'MAF=0'     | bcftools filter -S . -e 'FMT/DR < 2 && FMT/DV < 2'     | bcftools filter -S . -e 'FMT/DR > 15 || FMT/DV > 15'     -Oz -o "${SVTYPE}.dp_masked.vcf.gz"

  # 2. Exclude individuals exceeding 60% missing genotypes (retains 117 DEL, 121 INS, 124 DUP, 121 INV)
  vcftools --gzvcf "${SVTYPE}.dp_masked.vcf.gz" --missing-indv --out "${SVTYPE}_indv"
  awk 'NR>1 && $5 <= 0.60 {print $1}' "${SVTYPE}_indv.imiss" > "${SVTYPE}.keep_samples.txt"

  bcftools view -S "${SVTYPE}.keep_samples.txt" "${SVTYPE}.dp_masked.vcf.gz"     | bcftools filter -e 'F_MISS > 0.30' -Oz -o "${SVTYPE}.fmiss030.noMAF.vcf.gz"
  bcftools index -t "${SVTYPE}.fmiss030.noMAF.vcf.gz"

  # 3. Apply MAF >= 0.05 filter for downstream selection scans (PBS / PCA)
  bcftools filter -e 'MAF < 0.05' -Oz -o "${SVTYPE}.fmiss030.maf005.vcf.gz" "${SVTYPE}.fmiss030.noMAF.vcf.gz"
  bcftools index -t "${SVTYPE}.fmiss030.maf005.vcf.gz"
done

# 4. Collapse residual redundant inversion records for descriptive count/length statistics (270 -> 53 inversions)
bcftools view -Ov -o INV.fmiss030.maf005.vcf INV.fmiss030.maf005.vcf.gz
echo "INV.fmiss030.maf005.vcf" > survivor_inv_input.txt
SURVIVOR merge survivor_inv_input.txt 1000 1 1 1 0 50 INV.survivor_1kb_merged.vcf
