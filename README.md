# Barn Swallow Long-Read Population Genomics (`Hirundo rustica` — VGP#101)

**Companion repository for:**  
> Gallo, G. R., Rossi, R., Secomandi, S., Lombardo, G., Caprioli, M., Balbontín, J., Kiat, Y., López-Calderón, C., McKinlay, S. E., Olivieri, A., Torroni, A., Rubolini, D., Ambrosini, R., Bonisoli-Alquati, A., Formenti, G. & Gianfranceschi, L. **Long-read population genomics identifies genes for migratory behaviour in the barn swallow.** *(Vertebrate Genomes Project Phase I Wave 1 Companion Study, VGP#101).*

> *Dedicated to the memory of Riccardo Rossi (2000–2025), whose MSc thesis research established the PacBio HiFi structural variant calling, refinement, permutation-based PBS selection scan, `EYA3` retrotransposon characterization, and functional enrichment workflows archived in this repository.*

---

## Overview

Seasonal migration requires coordinated circadian, neurosensory, metabolic, and neuromuscular adaptations, yet population-scale structural variation (SV) across migratory divides has remained largely unexplored in wild vertebrates. Building on the chromosome-level Vertebrate Genomes Project (VGP) reference assembly for the barn swallow (`bHirRus1`, NCBI RefSeq [`GCF_015227805.2`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_015227805.2/)), this repository provides the complete bioinformatic workflows, statistical scripts, and plotting code integrating **PacBio HiFi long-read sequencing** and **Illumina short-read resequencing** across:

- **Italy (`Hirundo rustica rustica`)** — long-distance trans-Saharan migratory population (central Mediterranean flyway);
- **Spain (`Hirundo rustica rustica`)** — long-distance trans-Saharan migratory population (western Mediterranean / West African flyway);
- **Israel (`Hirundo rustica transitiva`)** — sedentary Eastern Mediterranean population;
- **Global `Hirundo rustica` WGS panel (`n = 267`)** — integrating publicly available whole-genome resequencing data ([Secomandi et al. 2023, *Cell Reports*](https://doi.org/10.1016/j.celrep.2023.111992)).

---

## Cohort & Dataset Reconciliation Summary

Because SNP analyses combined passing HiFi libraries with Illumina rescue/GWAS libraries whereas SV discovery relied exclusively on PacBio HiFi long reads, exact sample sizes across analyses are summarized below (see [`Metadata/cohort_reconciliation_summary.tsv`](Metadata/cohort_reconciliation_summary.tsv) and **Supplementary Tables 1 & 1b**):

| Analysis Dataset | Platform(s) | Italy (`H. r. rustica`) | Spain (`H. r. rustica`) | Israel (`H. r. transitiva`) | Total `n` | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **Baseline HiFi SV discovery cohort** | PacBio HiFi (~5x) | 47 | 39 | 41 | **127** | 122 newly sequenced HiFi libraries + 5 published HiFi samples ([Secomandi et al. 2023](https://doi.org/10.1016/j.celrep.2023.111992)) |
| **Filtered SV datasets (`<60%` indv. missingness)** | PacBio HiFi | 45–47 | 33–36 | 39–41 | **117–124** | `DUP = 124`, `INS = 121`, `INV = 121`, `DEL = 117` |
| **HiFi-only phased SNP dataset** | PacBio HiFi | 43 | 26 | 37 | **106** | Excluded 21 samples with `>60%` SNP missingness |
| **Primary combined SNP dataset (`FST`, `iHS` + LD)** | HiFi + 8 ESP Illumina | 43 | 34 | 37 | **114** | 106 HiFi + 8 Spanish Illumina-resequenced individuals |
| **Unrelated SNP dataset (PCA & ADMIXTURE)** | HiFi + 8 ESP Illumina | 42 | 32 | 34 | **108** | Removed 6 second-degree relatives (`kinship > 0.1`) |
| **Global subspecies PCA & ADMIXTURE** | Combined + public WGS | — | — | — | **267** | `60,374` shared autosomal SNPs |
| **Balanced SFS & BayesAss3 gene-flow dataset** | PacBio HiFi | 26 | 26 | 26 | **78** | Subsampled to match smallest HiFi population (`26` Spain) |
| **First egg-laying date GWAS (females)** | Illumina (`46`) + HiFi (`1`) | 47 | 0 | 0 | **47** | First-year breeding females standardized by region & year (`Stardep_z`) |

---

## Repository Architecture

```text
Barn-swallow-popgen/
├── Analyses/
│   ├── SNP_Calling_Filtering_Phasing/    # DeepVariant+GLnexus (HiFi), minimap2+GATK4 (Illumina), BCFtools filters, HiPhase phasing
│   ├── Population_Structure_GeneFlow/    # SNPRelate kinship & genome-wide FST, PLINK PCA, ADMIXTURE, easySFS, BayesAss3 (BA3)
│   ├── SNP_Selection_Scans/              # rehh intra-population iHS + 5-kb PLINK LD windows; VCFtools 10-kb window zFST scans
│   ├── Structural_Variants/              # pbmm2 -> pbsv/Sniffles2/cuteSV -> Jasmine+Iris -> 2-pass Truvari+SURVIVOR -> PBS permutations -> DAVID/KOBAS
│   └── GWAS/                             # PLINK preparation, population-year z-score standardization, rMVP (GLM/MLM/FarmCPU), lambda & GFF3 annotation
├── Plots and figures/
│   ├── Fig. 1/                           # Population PCA (3-pop & global 267-sample), ADMIXTURE bars, BayesAss3 dispersal summary
│   ├── Fig. 2/                           # Folded SNP & SV-indel SFS barplots (easySFS) and SV frequency-class pie charts (vcf2sfs)
│   ├── Fig. 3/                           # Chromosome 6 & 11 iHS + high-LD Manhattan plots
│   ├── Fig. 4/                           # Genome-wide 10-kb SNP zFST and autosomal SV PBS Manhattan plots
│   ├── Fig. 5/                           # rMVP GLM Manhattan plot for standardized first egg-laying date
│   └── Supplementary_Figures/            # SV length distributions (Suppl. Fig. 1), genome-wide iHS (Suppl. Fig. 6), SV genomic regions (Suppl. Fig. 8)
├── Metadata/
│   └── cohort_reconciliation_summary.tsv # Machine-readable sample count breakdown across all pipelines
└── LICENSE
```

---

## Core Software & Versions

| Pipeline Stage | Software | Version | Reference / URL |
| :--- | :--- | :--- | :--- |
| **HiFi SNP Calling & Phasing** | `DeepVariant` + `GLnexus` / `HiPhase` | `v1.4.0` / `v1.5.0` | [PacBio WGS Workflow](https://github.com/PacificBiosciences/pb-human-wgs-workflow-snakemake) |
| **Short-Read QC & Alignment** | `FastQC` / `MultiQC` / `minimap2` / `SAMtools` / `Picard` / `bamUtil clipOverlap` | `v0.11.9` / `v1.9` / `v2.26-r1175` / `v1.19.2` / `v2.23.4` / `v1.0.15` | [minimap2](https://github.com/lh3/minimap2), [SAMtools](https://github.com/samtools/samtools) |
| **Short-Read SNP Calling & Filtering** | `GATK` / `BCFtools` / `VCFtools` | `v4.5.0.0` / `v1.20` / `v0.1.16` | [GATK4](https://gatk.broadinstitute.org/), [BCFtools](https://github.com/samtools/bcftools) |
| **Population Structure & Gene Flow** | `SNPRelate` / `PLINK` / `ADMIXTURE` / `easySFS` / `BayesAss3` | `R` / `v1.90b7` / `v1.3.0` / `BA3` | [ADMIXTURE](https://dalexander.github.io/admixture/), [BA3](https://github.com/brannala/BA3) |
| **Selection Scans (`iHS`, LD, `FST`)** | `rehh` / `BEDTools` / `VCFtools` | `R` / `v2.29.0` / `v0.1.16` | [rehh](https://cran.r-project.org/package=rehh) |
| **HiFi SV Alignment & Discovery** | `pbmm2` (`minimap2`) / `pbsv` / `Sniffles2` / `cuteSV` | `v1.13.0` (`v2.26`) | [pbmm2](https://github.com/PacificBiosciences/pbmm2), [Sniffles2](https://github.com/fritzsedlazeck/Sniffles), [cuteSV](https://github.com/tjiangHIT/cuteSV) |
| **SV Refinement & Merging** | `Iris` / `Jasmine` / `Truvari` / `SURVIVOR` | `--chain` (`>=v4.1`) | [Jasmine/Iris](https://github.com/mkirsche/Jasmine), [Truvari](https://github.com/ACEnglish/truvari), [SURVIVOR](https://github.com/fritzsedlazeck/SURVIVOR) |
| **SV Enrichment & GWAS** | `DAVID` / `KOBAS` / `rMVP` | `2021` / `v3.0` / `v1.4.6` | [rMVP](https://github.com/xiaolei-lab/rMVP) |

---

## Data Availability

- **Reference Genome (`bHirRus1`):** NCBI RefSeq [`GCF_015227805.2`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_015227805.2/) ([Secomandi et al. 2023](https://doi.org/10.1016/j.celrep.2023.111992)).
- **Sequencing Reads:** Raw PacBio HiFi and Illumina sequencing reads generated in this study are being deposited in NCBI SRA / ENA and will be publicly available prior to publication.
