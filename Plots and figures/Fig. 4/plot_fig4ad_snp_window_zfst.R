# Figure 4a-d: Pairwise 10-kb window zFST Manhattan plots

rm(list = ls())
# # setwd('path/to/working_directory') # Set working directory if running interactively
# setwd('path/to/working_directory') # Set working directory if running interactively

library(ggplot2)
library(gridExtra)
library(dplyr)
library(patchwork)

fst1 <- read.table("isr_ita_q99_fst_plot.tsv", header = TRUE)
sig_fst1 <- subset(fst1, fst1$SIGNIFICATIVE == "1")
non_sig_fst1 <- subset(fst1, fst1$SIGNIFICATIVE == "0")

sig_fst1 <- sig_fst1 %>%
  arrange(CHROM, CUMULATIVE_POSITION) %>%
  mutate(
    CHROM_CHANGE = CHROM != lag(CHROM, default = first(CHROM)),
    CHROM_INDEX  = cumsum(CHROM_CHANGE),
    COLOR        = if_else(CHROM_INDEX %% 2 == 0, 3L, 2L)
  )


plot1 <- ggplot() +
  # bottom layer: non-significant
  geom_point(
    data = subset(non_sig_fst1, !COLOR %in% c(2, 3)),
    size = 1,
    aes(x = CUMULATIVE_POSITION, y = FST_VALUE, color = factor(COLOR))
  ) +
  # top layer: significant, with alternating color by CHROM
  geom_point(
    data = sig_fst1,
    size = 1,
    aes(x = CUMULATIVE_POSITION, y = FST_VALUE, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    "0" = "#ececec",
    "1" = "#cccccc",
    "2" = "firebrick4",
    "3" = "orangered1",
    "4" = "green",
    "5" = "darkgreen",
    "6" = "darkorchid1",
    "7" = "darkorchid4"
  )) +
  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = "solid",  colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.1,  linetype = "dashed", colour = "gray"),
    panel.background   = element_blank(),
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank(),
    plot.title         = element_text(size = 18),
    axis.title         = element_text(size = 16),
    axis.text.y        = element_text(size = 16)
  ) +
  xlab("Variant position") +
  ggtitle("a)") +
  ylab("Fst value") 
 # ylim(0, 0.5)

plot1


fst2 <- read.table("isr_spa_q99_fst_plot.tsv", header = TRUE)
sig_fst2 <- subset(fst2, fst2$SIGNIFICATIVE == '1')
non_sig_fst2 <- subset(fst2, fst2$SIGNIFICATIVE == '0')

sig_fst2 <- sig_fst2 %>%
  arrange(CHROM, CUMULATIVE_POSITION) %>%
  mutate(
    CHROM_CHANGE = CHROM != lag(CHROM, default = first(CHROM)),
    CHROM_INDEX  = cumsum(CHROM_CHANGE),
    COLOR        = if_else(CHROM_INDEX %% 2 == 0, 3L, 2L)
  )


plot2 <- ggplot() +
  # bottom layer: non-significant
  geom_point(
    data = subset(non_sig_fst2, !COLOR %in% c(2, 3)),
    size = 1,
    aes(x = CUMULATIVE_POSITION, y = FST_VALUE, color = factor(COLOR))
  ) +
  # top layer: significant, with alternating color by CHROM
  geom_point(
    data = sig_fst2,
    size = 1,
    aes(x = CUMULATIVE_POSITION, y = FST_VALUE, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    "0" = "#ececec",
    "1" = "#cccccc",
    "2" = "firebrick4",
    "3" = "orangered1",
    "4" = "green",
    "5" = "darkgreen",
    "6" = "darkorchid1",
    "7" = "darkorchid4"
  )) +
  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = "solid",  colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.1,  linetype = "dashed", colour = "gray"),
    panel.background   = element_blank(),
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank(),
    plot.title         = element_text(size = 18),
    axis.title         = element_text(size = 16),
    axis.text.y        = element_text(size = 16)
  ) +
  xlab("Variant position") +
  ggtitle("b)") +
  ylab("Fst value") 
 #ylim(0, 0.5)

plot2

fst3 <- read.table("ita_spa_q99_fst_plot.tsv", header = TRUE)
sig_fst3 <- subset(fst3, fst3$SIGNIFICATIVE == '1')
non_sig_fst3 <- subset(fst3, fst3$SIGNIFICATIVE == '0')

sig_fst3 <- sig_fst3 %>%
  arrange(CHROM, CUMULATIVE_POSITION) %>%
  mutate(
    CHROM_CHANGE = CHROM != lag(CHROM, default = first(CHROM)),
    CHROM_INDEX  = cumsum(CHROM_CHANGE),
    COLOR        = if_else(CHROM_INDEX %% 2 == 0, 3L, 2L)
  )


plot3 <- ggplot() +
  # bottom layer: non-significant
  geom_point(
    data = subset(non_sig_fst3, !COLOR %in% c(2, 3)),
    size = 1,
    aes(x = CUMULATIVE_POSITION, y = FST_VALUE, color = factor(COLOR))
  ) +
  # top layer: significant, with alternating color by CHROM
  geom_point(
    data = sig_fst3,
    size = 1,
    aes(x = CUMULATIVE_POSITION, y = FST_VALUE, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    "0" = "#ececec",
    "1" = "#cccccc",
    "2" = "firebrick4",
    "3" = "orangered1",
    "4" = "green",
    "5" = "darkgreen",
    "6" = "darkorchid1",
    "7" = "darkorchid4"
  )) +
  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = "solid",  colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.1,  linetype = "dashed", colour = "gray"),
    panel.background   = element_blank(),
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank(),
    plot.title         = element_text(size = 18),
    axis.title         = element_text(size = 16),
    axis.text.y        = element_text(size = 16)
  ) +
  xlab("Variant position") +
  ggtitle("c)") +
  ylab("Fst value") 
  # ylim(0, 0.5)

plot3

figure <- (plot1) /
  (plot2) /
  (plot3)
figure
ggsave(filename = 'q99_fst_plots whole_range (dec2025).png', scale = 2, device='png', dpi=700)
