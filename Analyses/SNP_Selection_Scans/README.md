# Intra- and Inter-Population SNP Selection Scans

- **`01_rehh_ihs_scan.R`** — Intra-population extended haplotype homozygosity scans (`rehh::scan_hh` & `ihh2ihs`) across phased autosomal VCFs, followed by Benjamini–Hochberg FDR correction.
- **`02_plink_ld_5kb_intersect.sh`** — Chromosome-specific pairwise $r^2$ calculation in `PLINK v1.90b7`, 5-kb window averaging (`mean r^2 >= 0.3`), and `bedtools intersect v2.29.0` with FDR-significant `iHS` SNPs (**Fig. 3; Supplementary Tables 2–4**).
- **`03_vcftools_10kb_window_zfst.sh`** — Pairwise per-SNP `VCFtools` Weir & Cockerham $F_{ST}$ averaged across non-overlapping 10-kb windows (`>= 30` SNPs/window), standardized ($zF_{ST}$) in R, and intersected (`top 1%` ROIs) with `bHirRus1` RefSeq gene annotations (**Fig. 4a–d; Supplementary Tables 5–7; Supplementary Fig. 7**).
