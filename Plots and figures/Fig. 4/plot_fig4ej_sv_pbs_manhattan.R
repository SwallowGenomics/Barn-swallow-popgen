# Figure 4e-j: Genome-wide autosomal SV PBS Manhattan plots for deletions and insertions

rm(list = ls())
# # setwd('path/to/working_directory') # Set working directory if running interactively
# setwd('path/to/working_directory') # Set working directory if running interactively
## setwd('path/to/working_directory') # Set working directory if running interactively
library(ggplot2)
library(gridExtra)
library(patchwork)
library(ggbreak)
library(scales)

pbs1 <- read.table("deletions/isr_pbs_x_var_with_sig_no_contigs_q_99.0.tsv", header = TRUE)

plot1 <- ggplot() +
  geom_point(
    data = subset(pbs1,
                  !COLOR %in% c(2, 3) &
                    # exclude W and Z chromosomes                     
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  # top layer: firebrick4 (2) and orangered1 (3)
  geom_point(
    data = subset(pbs1,
                  COLOR %in% c(2, 3) &

                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    '0' = "#ececec",
    '1' = "#cccccc",
    '2' = "firebrick4",
    '3' = "orangered1",
    '4' = "green",
    '5' = "darkgreen",
    '6' = "darkorchid1",
    '7' = "darkorchid4"
  )) +

  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = 'solid', colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.10, linetype = 'dashed', colour = "gray"),
    panel.background   = element_blank(),
    axis.ticks.x       = element_blank(),
    axis.text.x        = element_blank(),
    axis.line.y        = element_line(color = "gray"),
    plot.title  = element_text(size = 18),
    axis.title  = element_text(size = 16),
    axis.text.y = element_text(size = 16)
  ) +
  scale_x_continuous(
    limits = c(
      min(pbs1$CUMULATIVE_POS, na.rm = TRUE),
      max(pbs1$CUMULATIVE_POS, na.rm = TRUE)
    ),
    breaks = NULL
  ) +  
   ylab("PBS value") +
   xlab("Chromosome") +
  scale_y_continuous(
    limits = c(0, 0.20),
    breaks = seq(0, 0.20, by = 0.1)
  ) +
  ggtitle("e")

pbs2 <- read.table("deletions/spa_pbs_x_var_with_sig_no_contigs_q_99.0.tsv", header = TRUE)

plot2 <- ggplot() +
  geom_point(
    data = subset(pbs2,
                  !COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  # top layer: firebrick4 (2) and orangered1 (3)
  geom_point(
    data = subset(pbs2,
                  COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    '0' = "#ececec",
    '1' = "#cccccc",
    '2' = "firebrick4",
    '3' = "orangered1",
    '4' = "green",
    '5' = "darkgreen",
    '6' = "darkorchid1",
    '7' = "darkorchid4"
  )) +
  scale_x_continuous(
    limits = c(
      min(pbs2$CUMULATIVE_POS, na.rm = TRUE),
      max(pbs2$CUMULATIVE_POS, na.rm = TRUE)
    ),
    breaks = NULL
  ) +
  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = 'solid', colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.10, linetype = 'dashed', colour = "gray"),
    panel.background   = element_blank(),
    axis.ticks.x       = element_blank(),
    axis.text.x        = element_blank(),
    axis.line.y        = element_line(color = "gray"),
    plot.title  = element_text(size = 18),
    axis.title  = element_text(size = 16),
    axis.text.y = element_text(size = 16)
  ) +
  ylab("PBS value") +
  xlab("Chromosome") +
  scale_y_continuous(
    limits = c(0, 0.20),
    breaks = seq(0, 0.20, by = 0.1)
  ) +
   ggtitle('g') 

pbs3 <- read.table("deletions/ita_pbs_x_var_with_sig_no_contigs_q_99.0.tsv", header = TRUE)

plot3 <- ggplot() +
  geom_point(
    data = subset(pbs3,
                  !COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  # top layer: firebrick4 (2) and orangered1 (3)
  geom_point(
    data = subset(pbs3,
                  COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    '0' = "#ececec",
    '1' = "#cccccc",
    '2' = "firebrick4",
    '3' = "orangered1",
    '4' = "green",
    '5' = "darkgreen",
    '6' = "darkorchid1",
    '7' = "darkorchid4"
  )) +
  scale_x_continuous(
    limits = c(
      min(pbs3$CUMULATIVE_POS, na.rm = TRUE),
      max(pbs3$CUMULATIVE_POS, na.rm = TRUE)
    ),
    breaks = NULL
  ) +
  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = 'solid', colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.10, linetype = 'dashed', colour = "gray"),
    panel.background   = element_blank(),
    axis.ticks.x       = element_blank(),
    axis.text.x        = element_blank(),
    axis.line.y        = element_line(color = "gray"),
    plot.title  = element_text(size = 18),
    axis.title  = element_text(size = 16),
    axis.text.y = element_text(size = 16)
  ) +
  ylab("PBS value") +
  xlab("Chromosome") +
  scale_y_continuous(
    limits = c(0, 0.20),
    breaks = seq(0, 0.20, by = 0.1)
  ) +
  
  ggtitle('i') 

pbs4 <- read.table("insertions/isr_pbs_x_var_with_sig_no_contigs_q_99.0.tsv", header = TRUE)

plot4 <- ggplot() +
  geom_point(
    data = subset(pbs4,
                  !COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  # top layer: firebrick4 (2) and orangered1 (3)
  geom_point(
    data = subset(pbs4,
                  COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    '0' = "#ececec",
    '1' = "#cccccc",
    '2' = "firebrick4",
    '3' = "orangered1",
    '4' = "green",
    '5' = "darkgreen",
    '6' = "darkorchid1",
    '7' = "darkorchid4"
  )) +
  scale_x_continuous(
    limits = c(
      min(pbs4$CUMULATIVE_POS, na.rm = TRUE),
      max(pbs4$CUMULATIVE_POS, na.rm = TRUE)
    ),
    breaks = NULL
  ) +
  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = 'solid', colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.10, linetype = 'dashed', colour = "gray"),
    panel.background   = element_blank(),
    axis.ticks.x       = element_blank(),
    axis.text.x        = element_blank(),
    axis.line.y        = element_line(color = "gray"),
    plot.title  = element_text(size = 18),
    axis.title  = element_text(size = 16),
    axis.text.y = element_text(size = 16)
  ) +
  ylab("PBS value") +
  xlab("Chromosome") +
  scale_y_continuous(
    limits = c(0, 0.30),
    breaks = seq(0, 0.30, by = 0.1)
  ) +
  ggtitle("f")

pbs5 <- read.table("insertions/spa_pbs_x_var_with_sig_no_contigs_q_99.0.tsv", header = TRUE)

plot5 <- ggplot() +
  geom_point(
    data = subset(pbs5,
                  !COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  # top layer: firebrick4 (2) and orangered1 (3)
  geom_point(
    data = subset(pbs5,
                  COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    '0' = "#ececec",
    '1' = "#cccccc",
    '2' = "firebrick4",
    '3' = "orangered1",
    '4' = "green",
    '5' = "darkgreen",
    '6' = "darkorchid1",
    '7' = "darkorchid4"
  )) +
  scale_x_continuous(
    limits = c(
      min(pbs5$CUMULATIVE_POS, na.rm = TRUE),
      max(pbs5$CUMULATIVE_POS, na.rm = TRUE)
    ),
    breaks = NULL
  ) +
  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = 'solid', colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.10, linetype = 'dashed', colour = "gray"),
    panel.background   = element_blank(),
    axis.ticks.x       = element_blank(),
    axis.text.x        = element_blank(),
    axis.line.y        = element_line(color = "gray"),
    plot.title  = element_text(size = 18),
    axis.title  = element_text(size = 16),
    axis.text.y = element_text(size = 16)
  ) +
  ylab("PBS value") +
  xlab("Chromosome") +
  scale_y_continuous(limits = c(0, 0.70), breaks = seq(0, 0.70, by = 0.1)) +
  ggtitle("h")

pbs6 <- read.table("insertions/ita_pbs_x_var_with_sig_no_contigs_q_99.0.tsv", header = TRUE)

plot6 <- ggplot() +
  geom_point(
    data = subset(pbs6,
                  !COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  # top layer: firebrick4 (2) and orangered1 (3)
  geom_point(
    data = subset(pbs6,
                  COLOR %in% c(2, 3) &
                    !CHROM %in% c("NC_053487.1", "NC_053488.1")),
    size = .5,
    aes(x = CUMULATIVE_POS, y = PBS_V, color = factor(COLOR))
  ) +
  scale_color_manual(values = c(
    '0' = "#ececec",
    '1' = "#cccccc",
    '2' = "firebrick4",
    '3' = "orangered1",
    '4' = "green",
    '5' = "darkgreen",
    '6' = "darkorchid1",
    '7' = "darkorchid4"
  )) +
  scale_x_continuous(
    limits = c(
      min(pbs6$CUMULATIVE_POS, na.rm = TRUE),
      max(pbs6$CUMULATIVE_POS, na.rm = TRUE)
    ),
    breaks = NULL
  ) +
  theme(
    legend.position    = "none",
    panel.border       = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.25, linetype = 'solid', colour = "gray"),
    panel.grid.minor.y = element_line(linewidth = 0.10, linetype = 'dashed', colour = "gray"),
    panel.background   = element_blank(),
    axis.ticks.x       = element_blank(),
    axis.text.x        = element_blank(),
    axis.line.y        = element_line(color = "gray"),
    plot.title  = element_text(size = 18),
    axis.title  = element_text(size = 16),
    axis.text.y = element_text(size = 16)
  ) +
  ylab("PBS value") +
  xlab("Chromosome") +
  scale_y_continuous(
    limits = c(0, 0.20),
    breaks = seq(0, 0.20, by = 0.1)
  ) +
  ggtitle('l') 

ggsave(filename = "out_plots/1E_isr_del_v2.svg", plot = plot1, width = 15, height = 2, device = "svg")
ggsave(filename = "out_plots/2G_spa_del_v2.svg", plot = plot2, width = 15, height = 2, device = "svg")
ggsave(filename = "out_plots/3I_ita_del_v2.svg", plot = plot3, width = 15, height = 2, device = "svg")
ggsave(filename = "out_plots/4F_isr_ins_v2.svg", plot = plot4, width = 15, height = 3, device = "svg")
ggsave(filename = "out_plots/5H_spa_ins_v2.svg", plot = plot5, width = 15, height = 7, device = "svg")
ggsave(filename = "out_plots/6L_ita_ins_v2.svg", plot = plot6, width = 15, height = 2, device = "svg")


# Combinazione dei plot con altezze proporzionali
# Poiché plot2 e plot5 hanno range 0-0.70 (doppio rispetto a 0-0.35),
# devono avere altezza fisica doppia per mantenere la stessa scala (mm/PBS unit)
figure <- (plot1 | plot4) /
  (plot2 | plot5) /
  (plot3 | plot6) +
  plot_layout(heights = c(1, 2, 1))  # plot2 e plot5 hanno altezza doppia

figure

ggsave(filename = 'pbs_plots_combined_proportional_scale_q99(dec2025).png', 
       plot = figure, scale = 1, device='png', dpi=700, 
       width = 12, height = 14)  # Altezza aumentata per accogliere il pannello centrale più grande
