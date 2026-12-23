# Figure 2b: Allele-frequency class distributions across duplications, inversions, and indels

rm(list=ls())
## setwd('path/to/working_directory') # Set working directory if running interactively
# setwd('path/to/working_directory') # Set working directory if running interactively
library(ggplot2)
library(readxl)
library(tidyverse)

sfs <- read.table('sfs_to_plot.txt', sep='\t', header = TRUE)
#creating the right df to be plotted
sfs <- sfs %>% pivot_longer(cols = c(Dups, Invs, Indels),
                                        names_to = "Variant type")
# Reorder levels of the "Variant type" factor
sfs$`Variant type` <- factor(sfs$`Variant type`, levels = c("Dups", "Invs", "Indels"))

#plot
graph <- ggplot(sfs) +
                  geom_col(aes(x= sfs$Percentage.of.alleles, 
                               y=sfs$value, 
                               fill= sfs$`Variant type` ), position = "dodge") +
  theme_light() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + 
  labs(y = 'Percentage of variants', x = 'Percentage of alleles', 
       fill = 'Variant type') 

graph
