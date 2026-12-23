# SNP Calling, Filtering, and Haplotype Phasing

This directory documents the generation of the PacBio HiFi, Illumina short-read, and combined (`n = 114`) SNP datasets mapped to the unmasked `bHirRus1` reference assembly (`GCF_015227805.2`).

## Workflow Steps
1. **`01_hifi_deepvariant_glnexus_filtering.sh`** — Joint SNP calling from `DeepVariant v1.4.0` per-sample gVCFs using `GLnexus` ([`pb-human-wgs-workflow-snakemake`](https://github.com/PacificBiosciences/pb-human-wgs-workflow-snakemake)), biallelic SNP retention (`QUAL > 30`, `FMT/GQ >= 10`, `FMT/DP <= 3x mean`), removal of 21 samples with `>60%` missing genotypes (`127 -> 106` HiFi individuals), and `HiPhase v1.5.0` (`--min-vcf-qual 10`) physical long-read phasing.
2. **`02_illumina_alignment_gatk_filtering.sh`** — `FastQC v0.11.9` / `MultiQC v1.9` inspection, `minimap2 v2.26-r1175` short-read alignment, `Picard MarkDuplicates v2.23.4`, `bamUtil clipOverlap v1.0.15`, `GATK v4.5.0.0` (`HaplotypeCaller` -> `CombineGVCFs` -> `GenotypeGVCFs` -> `SelectVariants`), GATK hard filtering, and `BCFtools v1.20` genotype/depth/missingness/MAF soft filtering.
3. **`03_intersect_hifi_and_spanish_illumina.sh`** — Supplementation of the `106`-sample HiFi SNP dataset with `8` Illumina-resequenced Spanish individuals (`bcftools isec`), retaining shared biallelic SNPs filtered at `F_MISSING <= 0.25` and `MAF >= 0.05` (`n = 114` individuals; `2,802,916` SNPs).
