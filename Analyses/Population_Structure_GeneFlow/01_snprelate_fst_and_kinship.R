# Pairwise genome-wide Weir & Cockerham FST and kinship estimation using SNPRelate

#Analyses with SNPrelate package

rm(list=ls())


library(gdsfmt)
library(SNPRelate)

#close previously opened files
showfile.gds(closeall = TRUE)

#create GDS file from vcf
vcf.fn <- "snp_def_phased_renamed.vcf.gz"

#reformat vcf
snpgdsVCF2GDS(vcf.fn, "test.gds", method="biallelic.only")

#summary
snpgdsSummary("test.gds")

#Open the GDS file
genofile <- snpgdsOpen("test.gds")

#LD-based SNP pruning
snpset <- snpgdsLDpruning(genofile, ld.threshold = 0.2, autosome.only = FALSE)
str(snpset)
names(snpset)
snpset.id <- unlist (unname(snpset))
head(snpset.id)

#PCA
pca <- snpgdsPCA(genofile, snp.id = snpset.id, num.thread = 2, autosome.only = FALSE)

pc.percent <- pca$varprop*100
head(round(pc.percent, 2))

#import population and sample id info

#Apply sample id and population info

sample.id <- readLines("sample.id")
pop_info <- readLines("pop_code.txt")


## assume the order of sample IDs is as the same as population codes
head(cbind(sample.id, pop_info))


#
#
# # Make a data.frame

tab <- data.frame(sample.id = pca$sample.id,
                  pop = factor(pop_info)[match(pca$sample.id, sample.id)],
                  EV1 = pca$eigenvect[,1],    # the first eigenvector
                  EV2 = pca$eigenvect[,2],    # the second eigenvector
                  stringsAsFactors = FALSE)
head(tab)
#draw

plot(tab$EV2, tab$EV1, col=as.integer(tab$pop), xlab="eigenvector 2", ylab="eigenvector 1")
legend("bottomright", legend=levels(tab$pop), pch="o", col=1:nlevels(tab$pop))


##Fst calculation_pairwise_per_population:
sample.id <- readLines("sample_id")
pop_code <- readLines("pop_code")

flag <- pop_code %in% c("israel","spain")
samp.sel <- sample.id[flag]  
pop.sel <- pop_code[flag] 

v <- snpgdsFst(genofile, sample.id=samp.sel, population = as.factor(pop.sel), method ="W&C84", autosome.only = FALSE )
v$Fst
v$MeanFst

##isr-ita
flag <- pop_code %in% c("israel","italy")
samp.sel <- sample.id[flag]  
pop.sel <- pop_code[flag] 

v <- snpgdsFst(genofile, sample.id=samp.sel, population = as.factor(pop.sel), method ="W&C84", autosome.only = FALSE )
v$Fst
v$MeanFst

##ita_spain
flag <- pop_code %in% c("spain","italy")
samp.sel <- sample.id[flag]  
pop.sel <- pop_code[flag] 

v <- snpgdsFst(genofile, sample.id=samp.sel, population = as.factor(pop.sel), method ="W&C84", autosome.only = FALSE )
v$Fst
v$MeanFst
