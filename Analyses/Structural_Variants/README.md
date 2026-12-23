# Long-Read Structural Variant (SV) Discovery, Genotyping, PBS Selection Scans, and Enrichment

> **Original workflow & implementation:** Riccardo Rossi (MSc Thesis, University of Milano–Bicocca), curated and validated by Luca Gianfranceschi, Guido R. Gallo, and Giulio Formenti.

This directory contains the end-to-end PacBio HiFi structural variation pipeline across `n = 127` barn swallow individuals (`47` Italy, `39` Spain, `41` Israel):

1. **`01_pbmm2_hifi_alignment.sh`** — Indexing and `--preset HIFI` alignment of raw PacBio HiFi reads to `bHirRus1` (`GCF_015227805.2`) using `pbmm2 v1.13.0` (`minimap2 v2.26`).
2. **`02_sv_calling_pbsv_sniffles2_cutesv.sh`** — Multi-algorithm SV discovery combining joint `pbsv`, per-sample `Sniffles2`, and per-sample `cuteSV` (`--min_support 2 --min_size 50`).
3. **`03_jasmine_iris_refinement.sh`** — Conversion of intrachromosomal duplications for polishing (`jasmine --dup_to_ins`), insertion sequence consensus refinement (`Iris`, run on `Sniffles2` and `cuteSV`), and `Jasmine` intra-caller normalization.
4. **`04_truvari_two_pass_regenotyping.sh`** — Cross-caller/cross-sample merging and Pass-1 `Truvari collapse` (`-p 0.3 -O 0.3 -P 0.3 --passonly -S 50000000 -k common --gt all`), separation by SV type (`>= 50 bp`), cohort-wide force-calling regenotyping (`Sniffles2 --genotype-vcf`), and Pass-2 `Truvari collapse` (`--chain`).
5. **`05_filtering_and_survivor_inversions.sh`** — Genotype depth masking (`DR < 2 & DV < 2` or `DR > 15 | DV > 15` -> `./.`), per-SV-class `<60%` sample missingness filter (`124` DUP, `121` INS, `121` INV, `117` DEL), site missingness (`F_MISS <= 0.30`), `MAF >= 0.05` (**Supplementary Table 12**), and `SURVIVOR merge` (`1,000 bp`) collapsing redundant inversions (`270 -> 53`; **Supplementary Table 13**).
6. **`PBS_Permutation_Scan/`** — Python + R pipeline executing `999` random population-label permutations + `1` observed (`True`) Weir & Cockerham $F_{ST}$ (`vcftools --weir-fst-pop`), branch transformation $T = -\log_{10}(1 - F_{ST})$, 3-population PBS computation, and empirical `99th` / `99.9th` percentile significance testing (**Fig. 4e–j; Supplementary Tables 8–10**).
   - *Release note on `03_calculate_pbs.py`:* Includes a fix preventing `CHROM;POS` key collision when two distinct SVs share an identical start coordinate (which affected a single intronic locus on Chr 3, `NC_053452.1:21,977,977`, while confirming `EYA3` [`NC_053474.1:4,227,847`, `6,636 bp`, `PBS = 0.6717`] as the sole autosomal SV with `PBS > 0.20`).
7. **`SV_SFS/`** — Unfolded SV allele-frequency class computation using `vcf2sfs` (**Fig. 2b**).
