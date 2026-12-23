# Figure 3: Intra-population iHS + high-LD Manhattan plots for Chromosomes 6 and 11 with gene ticks

library(readxl)
library(dplyr)
library(ggplot2)
library(ggh4x)

rm(list=ls())


# ── 1. Read & clean population data ──────────────────────────────────────────

# Italy
ita_LD_intersect <- read_excel("ita_LD_intersect.xlsx")
ita_LD_intersect_clean <- ita_LD_intersect %>%
  select(chr, start) %>%
  rename(pos = start) %>%
  filter(chr %in% c("NC_053455.1", "NC_053460.1")) %>%
  mutate(chr = recode(chr,
                      "NC_053455.1" = "chr6",
                      "NC_053460.1" = "chr11"))

# Israel
isr_LD_intersect <- read_excel("isr_LD_intersect.xlsx")
isr_LD_intersect_clean <- isr_LD_intersect %>%
  select(chr, start) %>%
  rename(pos = start) %>%
  filter(chr %in% c("NC_053455.1", "NC_053460.1")) %>%
  mutate(chr = recode(chr,
                      "NC_053455.1" = "chr6",
                      "NC_053460.1" = "chr11"))

# Spain
spain_LD_intersect <- read_excel("spain_LD_intersect.xlsx")
spain_LD_intersect_clean <- spain_LD_intersect %>%
  select(chr, start) %>%
  rename(pos = start) %>%
  filter(chr %in% c("NC_053455.1", "NC_053460.1")) %>%
  mutate(chr = recode(chr,
                      "NC_053455.1" = "chr6",
                      "NC_053460.1" = "chr11"))


# ── 2. FDR-corrected positions ────────────────────────────────────────────────

# Italy
ita <- read.table("wgscan_ita_corrected.FDR_0.05.txt",
                  header = FALSE, sep = "\t", stringsAsFactors = FALSE)
ita_FDR_clean <- ita %>%
  select(V1, V2) %>%
  rename(chr = V1, pos = V2) %>%
  filter(chr %in% c("NC_053455.1", "NC_053460.1")) %>%
  mutate(chr = recode(chr,
                      "NC_053455.1" = "chr6",
                      "NC_053460.1" = "chr11"))

# Israel
isr <- read.table("wgscan_isr_corrected.FDR_0.05_min_nhaplo25.txt",
                  header = FALSE, sep = "\t", stringsAsFactors = FALSE)
isr_FDR_clean <- isr %>%
  select(V1, V2) %>%
  rename(chr = V1, pos = V2) %>%
  filter(chr %in% c("NC_053455.1", "NC_053460.1")) %>%
  mutate(chr = recode(chr,
                      "NC_053455.1" = "chr6",
                      "NC_053460.1" = "chr11"))

# Spain
spain <- read.table("wgscan_spain_corrected.FDR_0.05_min_nhaplo25.txt",
                    header = FALSE, sep = "\t", stringsAsFactors = FALSE)
spain_FDR_clean <- spain %>%
  select(V1, V2) %>%
  rename(chr = V1, pos = V2) %>%
  filter(chr %in% c("NC_053455.1", "NC_053460.1")) %>%
  mutate(chr = recode(chr,
                      "NC_053455.1" = "chr6",
                      "NC_053460.1" = "chr11"))


# ── 3. Full unfiltered datasets ───────────────────────────────────────────────

ita_all   <- read_excel("wgscan_ita_chr6_chr11_ALL_iHS_UNFILTERED.xlsx")
isr_all   <- read_excel("wgscan_isr_chr6_chr11_ALL_iHS_UNFILTERED.xlsx")
spain_all <- read_excel("wgscan_spain_chr6_chr11_ALL_iHS_UNFILTERED.xlsx")


# ── 4. Prepare plotting layers ────────────────────────────────────────────────

# Grey background (all unfiltered points)
ita_grey   <- ita_all   %>% select(chr, pos, iHS) %>% mutate(pop = "ITA")
isr_grey   <- isr_all   %>% select(chr, pos, iHS) %>% mutate(pop = "ISR")
spain_grey <- spain_all %>% select(chr, pos, iHS) %>% mutate(pop = "SPAIN")

# Light blue (FDR-significant)
ita_lightblue <- ita_FDR_clean %>%
  left_join(ita_all, by = c("chr", "pos")) %>%
  select(chr, pos, iHS) %>% mutate(pop = "ITA")

isr_lightblue <- isr_FDR_clean %>%
  left_join(isr_all, by = c("chr", "pos")) %>%
  select(chr, pos, iHS) %>% mutate(pop = "ISR")

spain_lightblue <- spain_FDR_clean %>%
  left_join(spain_all, by = c("chr", "pos")) %>%
  select(chr, pos, iHS) %>% mutate(pop = "SPAIN")

# Dark blue (LD-intersect)
ita_blue <- ita_LD_intersect_clean %>%
  left_join(ita_all, by = c("chr", "pos")) %>%
  select(chr, pos, iHS) %>% mutate(pop = "ITA")

isr_blue <- isr_LD_intersect_clean %>%
  left_join(isr_all, by = c("chr", "pos")) %>%
  select(chr, pos, iHS) %>% mutate(pop = "ISR")

spain_blue <- spain_LD_intersect_clean %>%
  left_join(spain_all, by = c("chr", "pos")) %>%
  select(chr, pos, iHS) %>% mutate(pop = "SPAIN")


# Combine
grey_all      <- bind_rows(ita_grey, isr_grey, spain_grey)
lightblue_all <- bind_rows(ita_lightblue, isr_lightblue, spain_lightblue)
blue_all      <- bind_rows(ita_blue, isr_blue, spain_blue)

lightblue_all <- lightblue_all %>% filter(!is.na(iHS))
blue_all      <- blue_all      %>% filter(!is.na(iHS))


# ── 5. Factor ordering ────────────────────────────────────────────────────────

chr_levels <- c("chr6", "chr11")
pop_levels <- c("ISR", "ITA", "SPAIN")

grey_all$chr       <- factor(grey_all$chr,      levels = chr_levels)
lightblue_all$chr  <- factor(lightblue_all$chr, levels = chr_levels)
blue_all$chr       <- factor(blue_all$chr,      levels = chr_levels)

grey_all$pop       <- factor(grey_all$pop,      levels = pop_levels)
lightblue_all$pop  <- factor(lightblue_all$pop, levels = pop_levels)
blue_all$pop       <- factor(blue_all$pop,      levels = pop_levels)


# ── 6. Population-specific gene marks ────────────────────────────────────────
#
# Gene assignments per population:
#   ISR   → GPHN, NOVA1, OSBPL5
#   ITA   → NOVA1, CMTM3, SLC7A10
#   SPAIN → GPHN, NOVA1, CMTM3, SLC7A10
#
# Gene marks use raw bp positions (matching the data x-axis).
# The short tick runs from y_tick_lo to y_tick_hi; the label sits at y_label.
# Adjust these three constants to taste depending on your iHS range.

y_tick_lo <- 8.0    # bottom of the short tick segment
y_tick_hi <- 9.0    # top of the short tick segment
y_label   <- 9.3    # where the gene name text sits (just above the tick)

gene_marks_all <- data.frame(
  gene    = c("GPHN",   "NOVA1",   "OSBPL5",  "CMTM3",   "SLC7A10"),
  chr     = c("chr6",   "chr6",    "chr6",    "chr11",   "chr11"),
  pos     = c(32353624, 37289253,  48859667,  19533164,  19986995),
  stringsAsFactors = FALSE
) %>%
  mutate(chr = factor(chr, levels = chr_levels))

pop_gene_map <- list(
  ISR   = c("GPHN", "NOVA1", "OSBPL5"),
  ITA   = c("NOVA1", "CMTM3", "SLC7A10"),
  SPAIN = c("GPHN", "NOVA1", "CMTM3", "SLC7A10")
)

gene_marks <- bind_rows(
  lapply(names(pop_gene_map), function(p) {
    gene_marks_all %>%
      filter(gene %in% pop_gene_map[[p]]) %>%
      mutate(pop = p)
  })
) %>%
  mutate(
    pop      = factor(pop, levels = pop_levels),
    y_lo     = y_tick_lo,
    y_hi     = y_tick_hi,
    y_label  = y_label
  )


# ── 7. Plot ───────────────────────────────────────────────────────────────────

p <- ggplot() +

  # Grey: all unfiltered points
  geom_point(
    data  = grey_all,
    aes(x = pos, y = iHS),
    color = "grey70",
    size  = 0.25,
    alpha = 0.6
  ) +

  # Light blue: FDR-significant
  geom_point(
    data  = lightblue_all,
    aes(x = pos, y = iHS),
    color = "#7EC8E3",
    size  = 0.4
  ) +

  # Dark blue: LD-intersect
  geom_point(
    data  = blue_all,
    aes(x = pos, y = iHS),
    color = "#0057B7",
    size  = 0.6
  ) +

  # Short vertical tick at gene midpoint position
  geom_segment(
    data = gene_marks,
    aes(x = pos, xend = pos, y = y_lo, yend = y_hi),
    colour    = "black",
    linewidth = 0.5
  ) +

  # Full gene name label just above the tick
  geom_text(
    data  = gene_marks,
    aes(x = pos, y = y_label, label = gene),
    angle  = 90,
    hjust  = 0,       # left-align so text extends upward from the tick top
    vjust  = 0.4,     # centre horizontally on the tick x-position
    size   = 2.8,
    colour = "black"
  ) +

  # Facet: populations as rows, chromosomes as columns
  facet_grid(
    rows   = vars(pop),
    cols   = vars(chr),
    scales = "free_x",
    space  = "free_x"
  ) +

  # X-axis labels in Mb
  scale_x_continuous(
    expand = c(0, 0),
    labels = function(x) x / 1e6
  ) +

  # Y-axis: extend upper limit slightly to leave room for labels
  scale_y_continuous(
    limits = c(NA, 11)
  ) +

  xlab("Position (Mb)") +
  ylab("iHS") +

  theme_bw() +
  theme(
    panel.grid        = element_blank(),
    strip.background  = element_rect(fill = "white"),
    strip.text        = element_text(size = 11),
    axis.text.x       = element_text(size = 8),
    axis.ticks.x      = element_line(),
    axis.title.x      = element_text(size = 10),
    axis.title.y      = element_text(size = 10),
    panel.spacing     = unit(0.8, "lines")
  )


# ── 8. Save ───────────────────────────────────────────────────────────────────

ggsave(
  "iHS_chr6_chr11_3populations_ISR_ITA_SPAIN_gene_ticks.svg",
  plot   = p,
  width  = 12,
  height = 8
)

# Optional PNG backup
ggsave(
  "iHS_chr6_chr11_3populations_ISR_ITA_SPAIN_gene_ticks.png",
  plot   = p,
  width  = 12,
  height = 8,
  dpi    = 300
)
