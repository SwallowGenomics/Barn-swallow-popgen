# Figure 1b & Supplementary Figure 2a: LD-pruned SNP PCA across Italy, Spain, and Israel (n = 108 unrelated)

rm(list = ls())



#load packages
library(tidyverse)
library(readxl)


#read in data
pca <- read_table2("snp_pca_noA76,A13,A10,S42,S49,A55.eigenvec", col_names = FALSE)
eigenval <- scan("snp_pca_noA76,A13,A10,S42,S49,A55.eigenval")


#remove duplicated column
pca <- pca[,-1]

# set names
names(pca)[1] <- "ind"
names(pca)[2:ncol(pca)] <- paste0("PC", 1:(ncol(pca)-1))

##Plot the percentage of variation explained by PCs

#convert to percentage variance explained
pve <- data.frame(PC = 1:20, pve = eigenval/sum(eigenval)*100)

# make plot
a <- ggplot(pve, aes(PC, pve)) + geom_bar(stat = "identity")
a + ylab("Percentage variance explained") + theme_light()                  

# calculate the cumulative sum of the percentage variance explained
cumsum(pve$pve)

#import sampling locations names
loc <- data.frame(read_excel("./elenco_ind_solo_nostri.xlsx"))
pca_def <- merge (pca, loc)

# Manually define a color palette
custom_colors <- c("spain" = "#0072B2",
                   "israel" = "#E69F00",
                   "italy" = "#009E73")

#plot pca
b <- ggplot(pca_def, aes(PC1, PC2, col = population)) + 
  geom_point(size = 1) + 
  scale_color_manual(values = custom_colors) +
  coord_fixed(ratio = 1) + 
  theme_light() +
  theme(aspect.ratio = 1) +
  xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) + 
  ylab(paste0("PC2 (", signif(pve$pve[2], 3), "%)")) +
  guides(colour = guide_legend(override.aes = list(size = 5))) +  
  theme(
    axis.title = element_text(size = 16),  
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16)
  )
b
