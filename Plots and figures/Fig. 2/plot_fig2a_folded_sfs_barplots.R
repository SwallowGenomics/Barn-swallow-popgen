# Figure 2a: Folded SFS barplots for SNPs and SV indels across Israel, Italy, and Spain


# Packages
library(ggplot2)
library(readxl)
library(patchwork)
library(scales)   # label_comma()

# ---- Font settings (modify here) ----
axis_text_size   <- 15
axis_title_size  <- 16
legend_text_size <- 15   # slightly larger for print readability

# ---- Common theme (no titles) ----
common_theme <- theme_classic() +
  theme(
    plot.title   = element_blank(),               # remove titles
    panel.border = element_blank(),
    axis.line    = element_line(color = "black"),
    panel.grid   = element_blank(),
    axis.ticks   = element_line(color = "black"),
    legend.key   = element_blank(),
    legend.title = element_blank(),
    axis.text.x  = element_text(size = axis_text_size),
    axis.text.y  = element_text(size = axis_text_size),
    axis.title.x = element_text(size = axis_title_size),
    axis.title.y = element_text(size = axis_title_size),
    legend.text  = element_text(size = legend_text_size)
  )

# === SNPs Plot ===
data_snp <- read_excel("sfs_for_R_def_paper_figure_reduced.xlsx")
data_snp <- as.data.frame(data_snp)

p_snp <- ggplot(
  data = data_snp,
  aes(x = frequency_class, y = allele_number, fill = population)
) +
  geom_bar(stat = "identity", colour = "black", position = "dodge") +
  labs(x = "Frequency class of alleles", y = "Number of alleles") +
  scale_fill_manual(values = c("#E41A1C", "#377EB8", "#4DAF4A")) +
  scale_x_continuous(breaks = seq(1, 10, 1)) +
  scale_y_continuous(
    breaks = seq(0, 1800000, 200000),
    labels = label_comma()
  ) +
  common_theme

# === Indels Plot ===
data_indel <- read_excel("sfs_for_R_def_paper_figure_indels_reduced.xlsx")
data_indel <- as.data.frame(data_indel)

p_indel <- ggplot(
  data = data_indel,
  aes(x = frequency_class, y = allele_number, fill = population)
) +
  geom_bar(stat = "identity", colour = "black", position = "dodge") +
  labs(x = "Frequency class of alleles", y = "Number of alleles") +
  scale_fill_manual(values = c("#E41A1C", "#377EB8", "#4DAF4A")) +
  scale_x_continuous(breaks = seq(1, 10, 1)) +
  scale_y_continuous(
    breaks = seq(0, 108000, 10000),
    labels = label_comma()
  ) +
  common_theme

# === Combine horizontally with patchwork ===
final_plot <- p_snp | p_indel
final_plot <- final_plot + plot_layout(guides = "collect") & theme(legend.position = "bottom")

# Preview (optional)
# final_plot

# === Save: publication-ready TIFF (600 dpi, LZW compression) ===
ggsave(
  filename = "SFS_SNPs_Indels_side_by_side_publication_ready.tif",
  plot = final_plot,
  width = 16,      # inches; wider for two panels
  height = 7.5,    # inches; adjust to taste
  dpi = 600,
  bg = "white",
  device = "tiff",
  compression = "lzw"
)

# ---- Optional: crisper text/lines using ragg (if installed) ----
# install.packages("ragg")  # if needed
# ragg::agg_tiff("SFS_SNPs_Indels_side_by_side_publication_ready_ragg.tif",
#                width = 16, height = 7.5, units = "in", res = 600, background = "white")
# print(final_plot)
# dev.off()
