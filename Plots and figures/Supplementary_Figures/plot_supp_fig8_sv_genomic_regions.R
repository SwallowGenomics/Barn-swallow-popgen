# Supplementary Figure 8: Raw and region-length-normalized SV distributions across genomic features

rm(list=ls())
# setwd('path/to/working_directory') # Set working directory if running interactively

library(ggplot2)
library(readxl)
library(tidyverse)
library(readxl)

pos <- read_excel('sig_var_position.xlsx')

# Reorder levels of the "Variant type" factor
pos$`Variant type` <- factor(pos$`Variant type`, levels = c("Ins", "Del", "Dup", 'Inv'))
pos$region <- factor(pos$region, levels = c('1kbp upstream', 
                                            '1kbp downstream',
                                            'cds',
                                            'introns',
                                            'intergenic'))
#plot
raw <- ggplot(pos) +
                  geom_col(aes(x= region, 
                               y=`% in the region`, 
                               fill= pos$`Variant type` ), position = "dodge") +
  theme_light() +
  scale_fill_manual(values = c('#F8766D', '#7CAE00')) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) + 
  labs(fill = 'Variant type') 

raw

norm <- ggplot(pos) +
  geom_col(aes(x= region, 
               y=`% in the region/ Region dimension (bp)`, 
               fill= pos$`Variant type` ), position = "dodge") +
  theme_light() +
  scale_fill_manual(values = c('#F8766D', '#7CAE00')) +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) + 
  labs(fill = 'Variant type', y = '% in the region/ Region dimension') 

norm
