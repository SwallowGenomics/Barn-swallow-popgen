#!/usr/bin/env Rscript
# Genome-wide association analysis of standardized first egg-laying date (n = 47 Italian females) using rMVP v1.4.6

library(rMVP)

# 1. Convert PLINK binary files and phenotype table into rMVP backing matrices
MVP.Data(
  fileBed = "gwas_females_47_fmiss02_maf005",
  filePhe = "pheno_femmine_ita_stand_redo.txt",
  fileKin = TRUE,
  filePC  = TRUE,
  out     = "mvp.females"
)

geno  <- attach.big.matrix("mvp.females.geno.desc")
phenotype <- read.table("mvp.females.phe", header = TRUE)
map   <- read.table("mvp.females.geno.map", header = TRUE)
Kinship <- attach.big.matrix("mvp.females.kin.desc")

# 2. Run General Linear Model (GLM), Mixed Linear Model (MLM), and FarmCPU
imMVP <- MVP(
  phe         = phenotype,
  geno        = geno,
  map         = map,
  K           = Kinship,
  ncpus       = 16,
  vc.method   = "EMMA",
  maxLoop     = 10,
  method.bin  = "static",
  threshold   = 0.05,
  method      = c("GLM", "MLM", "FarmCPU")
)
