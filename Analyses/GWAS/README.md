# Genome-Wide Association Study (GWAS) of First Egg-Laying Date

Scripts used to prepare genotypes, standardize female laying phenology (`Stardep_z`), run `rMVP v1.4.6` (`GLM`, `MLM`, and `FarmCPU`), evaluate genomic inflation (`lambda = 1.0039`), apply Benjamini–Hochberg FDR correction (`44` significant SNPs supported by both GLM and FarmCPU), and annotate genic consequences against `bHirRus1` (`GCF_015227805.2`; **Fig. 5; Supplementary Tables 11 & 21**).

## Files
- **`GWAS_commands.txt`** — `PLINK v1.90b7` binary format conversion, LD pruning, and PCA eigenvector extraction.
- **`01_standardize_laying_date_within_pop_year.R`** — Within-population (`Piedmont` / `Lombardy`) and within-year (`2011` / `2012`) z-score standardization of female first egg-laying dates.
- **`02_run_rmvp_gwas.R`** — Execution of `MVP()` testing General Linear Model (`GLM`), Mixed Linear Model (`MLM`), and `FarmCPU` across `47` first-year breeding Italian females (`2,903,759` autosomal SNPs).
- **`03_fdr_and_genomic_inflation_lambda.R`** — Benjamini–Hochberg FDR adjustment (`FDR < 0.05`) and median $\chi^2$ genomic inflation factor ($\lambda$) calculation.
- **`04_annotate_significant_snps.sh`** — `BEDTools` intersection of the `44` FDR-significant SNPs against `bHirRus1` RefSeq gene/exon/CDS features (`31` intronic/3'-UTR genic SNPs, `0` CDS SNPs).
