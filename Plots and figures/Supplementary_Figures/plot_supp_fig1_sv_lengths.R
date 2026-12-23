# Supplementary Figure 1: Length distributions of deletions, insertions, duplications, and inversions

rm(list=ls())
# setwd('path/to/working_directory') # Set working directory if running interactively

library(ggplot2)
library(scales)

del <- read.table("del_chr_pos_id_svlen.tsv", header = FALSE)
ins <- read.table("ins_chr_pos_id_svlen.tsv", header = FALSE)

# personalizing the log scaling on the y to not plot log(0) below x axis

mylog10_trans <- function (base = 10) 
{
  trans <- function(x) {
    x <- ifelse(x <= 0, 1, x)
    log(x, base)
  }
  inv <- function(x) base^x
  trans_new(paste0("log-", format(base)), trans, inv, log_breaks(base = base), 
            domain = c(1e-100, Inf))
}

#Extract the svlen column for each file
del_len <- del$V4
ins_len <- ins$V4

# Combine data into a single data frame and add a label for the source file
combined_len <- data.frame(
  Value = c(del_len, ins_len),
  Source = c(rep("Deletions", length(del_len)), rep("Insertions", length(ins_len)))
)

# filter to prevent empty bins which cause bars going below the x-axis
combined_len <- combined_len[combined_len$Value > 0, ]

# Plot the histograms 
plot1 <- ggplot(combined_len, aes(x = Value, fill = Source)) +
  geom_histogram(alpha = 0.5, binwidth = 75, na.rm = TRUE, position = 'dodge') +
  labs(x = "SV length",
       y = "Log10(frequency)") +
  scale_fill_manual(values = c("Deletions" = "blue", "Insertions" = "red")) +
  theme_light() +
  scale_y_continuous(trans = "mylog10",labels = label_number(big.mark = ",")) +
  xlim(0, 10000)
plot1
