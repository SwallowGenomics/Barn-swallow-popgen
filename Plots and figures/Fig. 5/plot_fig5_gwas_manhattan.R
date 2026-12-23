# Figure 5: Manhattan plot of rMVP GLM P-values for standardized first egg-laying date in Italian females (n = 47)

library(dplyr)
library(ggplot2)
library(svglite)
library(scales)

rm(list = ls())

############################################################
# LOAD DATA
############################################################

df <- read.table(
  "gwas_results_Stardep_z_only_chrom.txt",
  header = TRUE
)

df <- df %>%
  rename(
    SNP = map.SNP,
    CHR = map.CHROM,
    BP = map.POS,
    GLM = glm.results.Stardep_z.GLM,
    MLM = mlm.results.Stardep_z.MLM,
    FarmCPU = farmcpu.results.Stardep_z.FarmCPU
  ) %>%
  select(SNP, CHR, BP, GLM, MLM, FarmCPU)

df$CHR <- as.numeric(df$CHR)

bonferroni <- 0.05 / nrow(df)

cat("Bonferroni threshold:", bonferroni, "\n")
cat("-log10 threshold:", -log10(bonferroni), "\n")

############################################################
# PIXEL-BASED THINNING
############################################################

thin_pixels_nature <- function(
    dat,
    width_px = 2200,
    height_px = 1200,
    keep_above = 4,
    bin_factor = 3
)
{
  sig <- dat %>%
    filter(logp >= keep_above)
  
  bg <- dat %>%
    filter(logp < keep_above) %>%
    mutate(
      xpix = floor(
        scales::rescale(
          BPcum,
          to = c(1, width_px)
        ) / bin_factor
      ),
      ypix = floor(
        scales::rescale(
          logp,
          to = c(1, height_px)
        ) / bin_factor
      )
    ) %>%
    group_by(xpix, ypix) %>%
    slice_max(
      order_by = logp,
      n = 1,
      with_ties = FALSE
    ) %>%
    ungroup()
  
  bind_rows(bg, sig)
}
################################################
### THIN ZOOM PIXELS 
################################################
thin_zoom_pixels <- function(dat,
                             width_px = 4000,
                             height_px = 2000)
{
  dat %>%
    mutate(
      xpix = round(scales::rescale(BP, to = c(1, width_px))),
      ypix = round(scales::rescale(logp, to = c(1, height_px)))
    ) %>%
    filter(!is.na(xpix), !is.na(ypix)) %>%
    group_by(xpix, ypix) %>%
    slice_max(logp, n = 1, with_ties = FALSE) %>%
    ungroup()
}
############################################################
# MANHATTAN PLOT
############################################################

plot_manhattan_svg <- function(
    method = "GLM",
    outfile = "manhattan.svg",
    width = 15,
    height = 7,
    width_px = 3000,
    height_px = 1400
)
{
  
  gwas <- df %>%
    mutate(P = .data[[method]]) %>%
    filter(
      !is.na(P),
      P > 0,
      P <= 1
    )
  
  ##########################################################
  # chromosome lengths
  ##########################################################
  
  chr_info <- gwas %>%
    group_by(CHR) %>%
    summarise(
      chr_len = max(BP, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(CHR)
  
  chr_info <- chr_info %>%
    mutate(
      offset = c(
        0,
        cumsum(chr_len)[-n()]
      )
    )
  
  ##########################################################
  # cumulative position
  ##########################################################
  
  gwas <- gwas %>%
    left_join(
      chr_info %>%
        select(CHR, offset),
      by = "CHR"
    ) %>%
    mutate(
      BPcum = BP + offset,
      logp = -log10(P)
    )
  
  ##########################################################
  # chromosome centres
  ##########################################################
  
  axisdf <- gwas %>%
    group_by(CHR) %>%
    summarise(
      center = (
        min(BPcum) +
          max(BPcum)
      ) / 2,
      .groups = "drop"
    )
  
  ##########################################################
  # thinning
  ##########################################################
  
  cat("\n=============================\n")
  cat("METHOD:", method, "\n")
  cat("=============================\n")
  
  cat(
    "Original SNPs:",
    format(
      nrow(gwas),
      big.mark = ","
    ),
    "\n"
  )
  
  gwas_thin <- thin_pixels_nature(
    gwas,
    width_px = width_px,
    height_px = height_px,
    keep_above = 5
  )
  
  cat(
    "Retained SNPs:",
    format(
      nrow(gwas_thin),
      big.mark = ","
    ),
    "\n"
  )
  
  cat(
    "Retention:",
    round(
      100 * nrow(gwas_thin) /
        nrow(gwas),
      2
    ),
    "%\n"
  )
  
  ##########################################################
  # plot
  ##########################################################
  
  ymax <- ceiling(
    max(gwas$logp) * 1.05
  )
  
  p <- ggplot(
    gwas_thin,
    aes(
      x = BPcum,
      y = logp,
      colour = factor(CHR %% 2)
    )
  ) +
    
    geom_point(
      size = 0.35,
      alpha = 1
    ) +
    
    geom_hline(
      yintercept = -log10(bonferroni),
      colour = "red",
      linewidth = 0.4
    ) +
    
    scale_color_manual(
      values = c(
        "#77BBFF",
        "#00008B"
      )
    ) +
    
    scale_x_continuous(
      breaks = axisdf$center,
      labels = axisdf$CHR
    ) +
    
    scale_y_continuous(
      limits = c(0, ymax),
      expand = expansion(mult = c(0, 0.02))
    ) +
    
    labs(
      title = paste(
        "GWAS Stardep_z —",
        method
      ),
      x = "Chromosome",
      y = expression(-log[10](p))
    ) +
    
    theme_classic(base_size = 8) +
    theme(
      axis.line = element_line(
        linewidth = 0.4
      ),
      
      axis.ticks = element_line(
        linewidth = 0.4
      ),
      
      axis.text = element_text(
        colour = "black"
      ),
      
      axis.title = element_text(
        face = "plain"
      ),
      
      plot.title = element_blank(),
      
      legend.position = "none"
    )+    
    theme(
      legend.position = "none",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      axis.text.x = element_text(
        size = 11
      ),
      axis.text.y = element_text(
        size = 11
      )
    )
  
  svglite(
    outfile,
    width = width,
    height = height
  )
  
  print(p)
  
  dev.off()
  
  cat("Saved:", outfile, "\n")
}

############################################################
# RUN
############################################################

plot_manhattan_svg(
  method = "GLM",
  outfile = "GWAS_GLM.svg"
)

plot_manhattan_svg(
  method = "MLM",
  outfile = "GWAS_MLM.svg"
)

plot_manhattan_svg(
  method = "FarmCPU",
  outfile = "GWAS_FarmCPU.svg"
)


###################################################
# ZOOM PANEL — separate file
###################################################
plot_zoom <- function(
    filename,
    method = "GLM",
    zoom_chr,
    zoom_start,
    zoom_end,
    width = 10,
    height = 6,
    width_px = 4000,
    height_px = 2000
)
{
  
  plot_df <- df %>%
    mutate(
      P = .data[[method]]
    ) %>%
    filter(
      !is.na(P),
      P > 0,
      P <= 1
    )
  
  zoom_data <- plot_df %>%
    filter(
      CHR == zoom_chr,
      BP >= zoom_start,
      BP <= zoom_end
    ) %>%
    mutate(
      logp = -log10(P)
    )
  
  if(nrow(zoom_data) == 0){
    stop("No SNPs found in zoom interval")
  }
  
  cat("\n--------------------------\n")
  cat("ZOOM REGION\n")
  cat("--------------------------\n")
  
  cat(
    "Original SNPs:",
    format(
      nrow(zoom_data),
      big.mark = ","
    ),
    "\n"
  )
  
  zoom_data <- thin_zoom_pixels(
    zoom_data,
    width_px = width_px,
    height_px = height_px
  )
  
  cat(
    "Retained SNPs:",
    format(
      nrow(zoom_data),
      big.mark = ","
    ),
    "\n"
  )
  
  cat(
    "Retention:",
    round(
      100 * nrow(zoom_data) /
        nrow(plot_df %>%
               filter(
                 CHR == zoom_chr,
                 BP >= zoom_start,
                 BP <= zoom_end
               )),
      2
    ),
    "%\n"
  )
  
  ymax_zoom <- ceiling(
    max(zoom_data$logp, na.rm = TRUE) * 1.05
  )
  
  ticks_1Mb <- seq(
    from = ceiling(zoom_start / 1e6) * 1e6,
    to   = floor(zoom_end / 1e6) * 1e6,
    by   = 1e6
  )
  
  p <- ggplot(
    zoom_data,
    aes(
      x = BP,
      y = logp
    )
  ) +
    
    geom_point(
      colour = "#00008B",
      size = 0.5
    ) +
    
    geom_hline(
      yintercept = -log10(bonferroni),
      colour = "red",
      linewidth = 0.4
    ) +
    
    scale_x_continuous(
      limits = c(
        zoom_start,
        zoom_end
      ),
      breaks = ticks_1Mb,
      labels = round(
        ticks_1Mb / 1e6,
        1
      )
    ) +
    
    scale_y_continuous(
      limits = c(
        0,
        ymax_zoom
      ),
      expand = expansion(mult = c(0, 0.02))
    ) +
    
    labs(
      x = paste0(
        "Chromosome ",
        zoom_chr,
        " (Mbp)"
      ),
      y = expression(-log[10](p)),
      title = paste(
        "GWAS",
        method,
        "- Zoom region"
      )
    ) +
    
    theme_bw(base_size = 16) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      panel.grid.minor = element_blank()
    )
  
  svglite(
    filename,
    width = width,
    height = height
  )
  
  print(p)
  
  dev.off()
  
  cat("Saved:", filename, "\n")
}

############################################################
# EXPORT ZOOM
############################################################

plot_zoom(
  filename = "manhattan_GLM_Stardep_z_zoom_chr5.svg",
  method = "GLM",
  zoom_chr = 5,
  zoom_start = 9.753199e6,
  zoom_end = 10.253199e6
)
