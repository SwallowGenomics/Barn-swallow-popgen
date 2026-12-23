# Figure 1b,c: Combined 3-population and global subspecies (n = 267) PCA plots

rm(list = ls())
# Load packages
library(tidyverse)
library(readxl)
library(patchwork)

# -------------------
# Panel A: First PCA
# -------------------
pca1 <- read_table2("snp_pca_noA76,A13,A10,S42,S49,A55.eigenvec", col_names = FALSE)
eigenval1 <- scan("snp_pca_noA76,A13,A10,S42,S49,A55.eigenval")
pca1 <- pca1[,-1]
names(pca1)[1] <- "ind"
names(pca1)[2:ncol(pca1)] <- paste0("PC", 1:(ncol(pca1)-1))
pve1 <- data.frame(PC = 1:20, pve = eigenval1 / sum(eigenval1) * 100)
loc1 <- data.frame(read_excel("./elenco_ind_solo_nostri.xlsx"))
pca_def1 <- merge(pca1, loc1)

custom_colors1 <- c(
  "spain"  = "#0072B2",
  "israel" = "#E69F00",
  "italy"  = "#009E73"
)

# Shape mapping: circle=21, square=22, triangle=24
custom_shapes1 <- c(
  "spain"  = 22,
  "israel" = 21,
  "italy"  = 24
)

plot_a <- ggplot(pca_def1, aes(PC1, PC2, fill = population, shape = population)) +
  geom_point(size = 2, colour = "black", stroke = 0.3, alpha = 0.8) +
  scale_fill_manual(values = custom_colors1, name = "sampled population") +
  scale_shape_manual(values = custom_shapes1, name = "sampled population") +
  coord_fixed(ratio = 1) +
  xlab(paste0("PC1 (", signif(pve1$pve[1], 3), "%)")) +
  ylab(paste0("PC2 (", signif(pve1$pve[2], 3), "%)")) +
  guides(fill = guide_legend(override.aes = list(size = 4))) +
  theme_bw(base_size = 14) +
  theme(
    aspect.ratio = 1,
    panel.grid = element_blank(),
    legend.text  = element_text(size = 13),
    legend.title = element_text(size = 14)
  )

# -------------------
# Panel B: Second PCA
# -------------------
pca2 <- read_table2("merged.filtered.2.eigenvec", col_names = FALSE)
eigenval2 <- scan("merged.filtered.2.eigenval")
pca2 <- pca2[,-1]
names(pca2)[1] <- "ind"
names(pca2)[2:ncol(pca2)] <- paste0("PC", 1:(ncol(pca2)-1))
pve2 <- data.frame(PC = 1:20, pve = eigenval2 / sum(eigenval2) * 100)

loc2 <- data.frame(read_excel("./elenco_ind_tot.xlsx"))

loc2 <- loc2 %>%
  mutate(symbol_type = ifelse(!is.na(special_symbol) & special_symbol == "yes",
                              "literature", "resequenced"))

pca_def2 <- merge(pca2, loc2)

legend_order <- c("rustica", "transitiva", "savignii", "erythrogaster",
                  "tytleri", "gutturalis", "rustica-gutturalis",
                  "rustica-tytleri", "tytleri-gutturalis")

pca_def2 <- pca_def2 %>%
  mutate(population_clean = recode(population,
                                   "transitiva (resequenced)" = "transitiva"
  )) %>%
  mutate(population_clean = factor(population_clean, levels = legend_order))

custom_colors2 <- c(
  "rustica"           = "#9467BD",
  "transitiva"        = "#17BECF",
  "savignii"          = "#E377C2",
  "erythrogaster"     = "#1F77B4",
  "tytleri"           = "#FF7F0E",
  "gutturalis"        = "#D62728",
  "rustica-gutturalis"= "#7F7F7F",
  "rustica-tytleri"   = "#8C564B",
  "tytleri-gutturalis"= "#2CA02C"
)

pop_sym_combos <- pca_def2 %>%
  distinct(population_clean, symbol_type) %>%
  filter(!is.na(population_clean)) %>%
  mutate(
    pop_order = match(as.character(population_clean), legend_order),
    sym_order = ifelse(symbol_type == "resequenced", 1L, 2L)
  ) %>%
  arrange(pop_order, sym_order)

pca_def2 <- pca_def2 %>%
  mutate(
    legend_key = paste0(as.character(population_clean), "__", symbol_type)
  )

key_levels  <- paste0(pop_sym_combos$population_clean, "__", pop_sym_combos$symbol_type)
key_colors  <- custom_colors2[as.character(pop_sym_combos$population_clean)]
key_shapes  <- ifelse(pop_sym_combos$symbol_type == "resequenced", 21, 23)

key_labels <- character(nrow(pop_sym_combos))
for (i in seq_len(nrow(pop_sym_combos))) {
  pop_i <- as.character(pop_sym_combos$population_clean[i])
  if (i == 1 || as.character(pop_sym_combos$population_clean[i - 1]) != pop_i) {
    key_labels[i] <- pop_i
  } else {
    key_labels[i] <- ""
  }
}

pca_def2 <- pca_def2 %>%
  mutate(legend_key = factor(legend_key, levels = key_levels))

plot_b <- ggplot(pca_def2,
                 aes(PC1, PC2,
                     fill  = legend_key,
                     shape = legend_key)) +
  geom_point(size = 3, colour = "black", stroke = 0.3, alpha = 0.8) +
  scale_fill_manual(
    values = setNames(key_colors, key_levels),
    labels = setNames(key_labels, key_levels),
    name   = "subspecies",
    guide  = guide_legend(override.aes = list(size = 4))
  ) +
  scale_shape_manual(
    values = setNames(key_shapes, key_levels),
    labels = setNames(key_labels, key_levels),
    name   = "subspecies"
  ) +
  coord_fixed(ratio = 1) +
  xlab(paste0("PC1 (", signif(pve2$pve[1], 3), "%)")) +
  ylab(paste0("PC2 (", signif(pve2$pve[2], 3), "%)")) +
  theme_bw(base_size = 14) +
  theme(
    aspect.ratio = 1,
    panel.grid   = element_blank(),
    legend.text  = element_text(size = 13),
    legend.title = element_text(size = 14)
  )

# -------------------
# Combine Panels
# -------------------
combined_plot <- plot_a + plot_b +
  plot_layout(ncol = 2, guides = "keep")

print(combined_plot)

ggsave("combined_pca_figure.svg",
       plot   = combined_plot,
       width  = 12,
       height = 6,
       units  = "in",
       bg     = "white")
