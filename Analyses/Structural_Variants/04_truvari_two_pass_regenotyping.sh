#!/usr/bin/env bash
set -euo pipefail
# Step 4: Two-pass Truvari collapse with cohort-wide Sniffles2 (--genotype-vcf) force-calling

REF_FASTA="${1:-bHirRus1.pri.fna}"
SAMPLE_LIST="${2:-hifi_127_samples.txt}"
THREADS="${3:-24}"

# Assuming per-sample refined VCFs from pbsv, Sniffles2, and cuteSV have unique IDs (<ID>;<POS>)
# and have been concatenated per sample and merged across all 127 samples via `bcftools merge -m none`:
ALL_MERGED_VCF="${4:-all_samples_3callers_merged.vcf.gz}"

# Pass 1: Collapse redundant SVs across callers and individuals
truvari collapse -i "${ALL_MERGED_VCF}" -f "${REF_FASTA}"   -o truvari_pass1_merged.vcf -c truvari_pass1_collapsed.vcf   -p 0.3 -O 0.3 -P 0.3 --passonly -S 50000000 -k common --gt all

bgzip -f truvari_pass1_merged.vcf && bcftools index -t truvari_pass1_merged.vcf.gz

# Separate by SV class (>= 50 bp)
bcftools filter -i "INFO/SVTYPE='DEL' && INFO/SVLEN <= -50" -Oz -o pass1_DEL.vcf.gz truvari_pass1_merged.vcf.gz
bcftools filter -i "INFO/SVTYPE='INS' && INFO/SVLEN >= 50"  -Oz -o pass1_INS.vcf.gz truvari_pass1_merged.vcf.gz
bcftools filter -i "INFO/SVTYPE='DUP' && INFO/SVLEN >= 50"  -Oz -o pass1_DUP.vcf.gz truvari_pass1_merged.vcf.gz
bcftools filter -i "INFO/SVTYPE='INV' && INFO/SVLEN >= 50"  -Oz -o pass1_INV.vcf.gz truvari_pass1_merged.vcf.gz

# Force-call genotypes across all 127 HiFi BAMs with Sniffles2 --genotype-vcf, then run Pass-2 Truvari --chain
for SVTYPE in DEL INS DUP INV; do
  bcftools index -t "pass1_${SVTYPE}.vcf.gz"
  mkdir -p "regenotyped_${SVTYPE}"
  while read -r SAMPLE _; do
    sniffles -t "${THREADS}" --allow-overwrite       --input "${SAMPLE}_aligned.bam"       --genotype-vcf "pass1_${SVTYPE}.vcf.gz"       --vcf "regenotyped_${SVTYPE}/${SAMPLE}.${SVTYPE}.vcf"
    echo "${SAMPLE}" > "regenotyped_${SVTYPE}/${SAMPLE}.name"
    bcftools reheader -s "regenotyped_${SVTYPE}/${SAMPLE}.name" "regenotyped_${SVTYPE}/${SAMPLE}.${SVTYPE}.vcf"       | bcftools sort -Oz -o "regenotyped_${SVTYPE}/${SAMPLE}.${SVTYPE}.sorted.vcf.gz"
    bcftools index -t "regenotyped_${SVTYPE}/${SAMPLE}.${SVTYPE}.sorted.vcf.gz"
  done < "${SAMPLE_LIST}"

  bcftools merge -m none -Oz -o "regenotyped_${SVTYPE}_merged.vcf.gz" regenotyped_${SVTYPE}/*.sorted.vcf.gz
  bcftools index -t "regenotyped_${SVTYPE}_merged.vcf.gz"

  truvari collapse -i "regenotyped_${SVTYPE}_merged.vcf.gz" -f "${REF_FASTA}"     -o "truvari_pass2_${SVTYPE}.vcf" -c "truvari_pass2_${SVTYPE}_collapsed.vcf"     -p 0.3 -O 0.3 -P 0.3 --passonly -S 50000000 -k common --chain
  bcftools sort "truvari_pass2_${SVTYPE}.vcf" -Oz -o "truvari_pass2_${SVTYPE}.vcf.gz"
  bcftools index -t "truvari_pass2_${SVTYPE}.vcf.gz"
done
