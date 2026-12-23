#!/usr/bin/env Rscript
# Intra-population iHS selection scan on phased autosomal chromosomes using rehh

library(rehh)
library(writexl)

args <- commandArgs(trailingOnly = TRUE)
vcf_file <- ifelse(length(args) >= 1, args[1], "pop.phased.autosomes.vcf.gz")
pop_prefix <- ifelse(length(args) >= 2, args[2], "population")
min_nhaplo <- ifelse(length(args) >= 3, as.integer(args[3]), 30L)

# Autosomal chromosome identifiers in bHirRus1
chroms <- paste0("chr", c(1:32, 34:37, 40:41))

wgscan <- NULL
for (chr in chroms) {
  hh <- data2haplohh(
    hap_file = vcf_file,
    chr.name = chr,
    polarize_vcf = FALSE,
    vcf_reader = "data.table"
  )
  scan_chr <- scan_hh(
    hh,
    polarized = FALSE,
    limhaplo = 4,
    limhomohaplo = 4,
    limehh = 0.1,
    limehhs = 0.1
  )
  wgscan <- rbind(wgscan, scan_chr)
}

ihs_res <- ihh2ihs(wgscan, freqbin = 0.025, min_maf = 0.05)
ihs_df <- ihs_res$ihs
ihs_df$PVAL <- 10^(-ihs_df$LOGPVALUE)
ihs_df$FDR  <- p.adjust(ihs_df$PVAL, method = "BH")

write.table(ihs_df, file = paste0(pop_prefix, "_wgscan_ihs_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sig_ihs <- subset(ihs_df, !is.na(FDR) & FDR < 0.05)
write_xlsx(sig_ihs, paste0(pop_prefix, "_wgscan_ihs_FDR005.xlsx"))
