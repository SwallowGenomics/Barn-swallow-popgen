# Compute genomic inflation factor (lambda = 1.0039) across all tested GWAS SNPs

library(dplyr)

rm(list = ls())

############################################################
# CONFIG
############################################################

folder <- "GWAS_def_solo_femmine_ita_stand_anno_lomb_piem"

files <- list(
  GLM     = file.path(folder, "z_startdep_females.GLM.csv"),
  MLM     = file.path(folder, "z_startdep_females.MLM.csv"),
  FarmCPU = file.path(folder, "z_startdep_females.FarmCPU.csv")
)

pcols <- list(
  GLM     = "z_startdep_females.GLM",
  MLM     = "z_startdep_females.MLM",
  FarmCPU = "z_startdep_females.FarmCPU"
)

############################################################
# FUNCTION: compute genomic inflation factor from raw p-values
############################################################
# lambda = median(observed chi-sq) / median(expected chi-sq under null, df=1)
# median(expected chi-sq, df=1) = qchisq(0.5, df = 1) = 0.4549364

compute_lambda <- function(pvals) {
  
  n_total <- length(pvals)
  
  # Clean: drop NA and any invalid p-values (0, negative, or >1)
  pvals <- pvals[!is.na(pvals) & pvals > 0 & pvals <= 1]
  
  n_used <- length(pvals)
  
  chisq_obs <- qchisq(1 - pvals, df = 1)
  
  lambda <- median(chisq_obs, na.rm = TRUE) / qchisq(0.5, df = 1)
  
  list(
    lambda   = lambda,
    n_total  = n_total,
    n_used   = n_used,
    n_dropped = n_total - n_used
  )
}

############################################################
# RUN FOR ALL THREE MODELS
############################################################

results <- data.frame(
  model = character(),
  lambda = numeric(),
  n_snps_total = integer(),
  n_snps_used = integer(),
  n_snps_dropped = integer(),
  stringsAsFactors = FALSE
)

for (model in names(files)) {
  
  cat("\n==============================\n")
  cat("Model:", model, "\n")
  cat("==============================\n")
  
  df <- read.csv(files[[model]])
  
  pcol <- pcols[[model]]
  
  if (!pcol %in% colnames(df)) {
    stop(paste0("Column '", pcol, "' not found in ", files[[model]],
                ". Available columns: ", paste(colnames(df), collapse = ", ")))
  }
  
  res <- compute_lambda(df[[pcol]])
  
  cat("SNPs total:  ", res$n_total, "\n")
  cat("SNPs used:   ", res$n_used, "\n")
  cat("SNPs dropped:", res$n_dropped, "(NA or invalid p-value)\n")
  cat("Lambda (genomic inflation factor):", round(res$lambda, 4), "\n")
  
  results <- rbind(results, data.frame(
    model = model,
    lambda = round(res$lambda, 4),
    n_snps_total = res$n_total,
    n_snps_used = res$n_used,
    n_snps_dropped = res$n_dropped
  ))
}

############################################################
# SUMMARY
############################################################

cat("\n\n==== SUMMARY ====\n")
print(results)

write.csv(results, "genomic_inflation_lambda_summary.csv", row.names = FALSE)
cat("\nSaved summary to genomic_inflation_lambda_summary.csv\n")
