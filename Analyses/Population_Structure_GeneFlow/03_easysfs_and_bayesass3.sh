#!/usr/bin/env bash
set -euo pipefail
# Folded SFS generation (easySFS, n = 26 per population) and BayesAss3 (BA3) recent migration estimation

VCF_78_HIFI="${1:-hifi_equal26perpop_78samples.vcf.gz}"
POPMAP_78="${2:-popmap_78samples.txt}"

# 1. Folded SFS (no MAF filter; F_MISSING <= 0.20 for SNPs, <= 0.30 for SV indels)
bcftools filter -e 'F_MISSING > 0.20' -Oz -o sfs_input.fmiss020.vcf.gz "${VCF_78_HIFI}"
easySFS.py -i sfs_input.fmiss020.vcf.gz -p "${POPMAP_78}" --preview
# Project down using balanced allele counts and export folded SFS:
# easySFS.py -i sfs_input.fmiss020.vcf.gz -p "${POPMAP_78}" -a -f --proj 44,44,44 -o easySFS_out

# 2. BayesAss3 (BA3): filter MAF >= 0.05 & F_MISSING <= 0.15, randomly subsample ~10,766 SNPs
bcftools filter -e 'F_MISSING > 0.15 || MAF < 0.05' sfs_input.fmiss020.vcf.gz   | vcfrandomsample -r 0.005 > ba3_subsampled_10766snps.vcf

# Convert VCF -> PHYLIP (vcf2phylip.py) -> STRUCTURE -> IMMANC (file_converters)
python3 vcf2phylip.py -i ba3_subsampled_10766snps.vcf

# Run 6 independent MCMC chains with distinct random seeds
for SEED in 101 202 303 404 505 606; do
  BA3SNP -v -i 10000000 -b 1000000 -n 1000 -s "${SEED}" -o "BA3_run_seed${SEED}.txt" ba3_input.immanc
done
