# Extract top |iHS| SNPs intersecting high-LD windows per population

library(readxl)
library(dplyr)
library(writexl)

#Compute the top 10 high-iHS SNPs (to then calculate ehh) 

#Parameters
top_n <- 20   # choose 5–10

#Ita
ita_ihs <- read_excel("ita_LD_intersect.xlsx")

ita_top_snps <- ita_ihs %>%
  mutate(abs_IHS = abs(IHS)) %>%
  arrange(desc(abs_IHS)) %>%
  slice(1:top_n) %>%
  select(chr, start, IHS, gene)

ita_top_snps

#Write to file
write_xlsx(ita_top_snps, "ita_top20_iHS_snps.xlsx")

#Isr
isr_ihs <- read_excel("isr_LD_intersect.xlsx")

isr_top_snps <- isr_ihs %>%
  mutate(abs_iHS = abs(iHS)) %>%
  arrange(desc(abs_iHS)) %>%
  slice(1:top_n) %>%
  select(chr, start, iHS, gene)

isr_top_snps

#Write to file
write_xlsx(isr_top_snps, "isr_top20_iHS_snps.xlsx")

#Spain
spain_ihs <- read_excel("spain_LD_intersect.xlsx")

spain_top_snps <- spain_ihs %>%
  mutate(abs_iHS = abs(iHS)) %>%
  arrange(desc(abs_iHS)) %>%
  slice(1:top_n) %>%
  select(chr, start, iHS, gene)

spain_top_snps

#Write to file
write_xlsx(spain_top_snps, "spain_top20_iHS_snps.xlsx")
