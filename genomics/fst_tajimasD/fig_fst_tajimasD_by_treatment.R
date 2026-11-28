# =====================================================================
# Genome-wide FST (SAT vs LAT) with Tajima's D per treatment, F1 and F3
# ONE combined figure: (a) F1 and (b) F3, each with 25 chromosome panels;
# FST points (top 1% highlighted), Tajima's D as two lines (SAT, LAT) on a second axis.
# All text bold. Output: Fig_FST_TajimasD_F1_F3.pdf/.png
# Also prints SAT-vs-LAT Tajima's D similarity (for the Results).
#
# Inputs (same folder):
#   FST:        FST_F1Sv_F1L_362_100kb.windowed.weir.fst, FST_F3Sv_F3L_362_100kb.windowed.weir.fst
#   Tajima's D: Taj_F1S_100kbwindow.Tajima.D, Taj_F1L_100kbwindow.Tajima.D,
#               Taj_F3S_100kbwindow.Tajima.D, Taj_F3L_100kbwindow.Tajima.D
# =====================================================================

# ---------------- SETTINGS -------------------------------------------
fst_files <- c(F1 = "FST_F1Sv_F1L_362_100kb.windowed.weir.fst",
               F3 = "FST_F3Sv_F3L_362_100kb.windowed.weir.fst")
taj_file  <- function(gen, trt) sprintf("Taj_%s%s_100kbwindow.Tajima.D", gen, substr(trt, 1, 1))  # F1S, F1L ...
top_frac  <- 0.01      # highlight top 1% FST windows (same definition as the text)
fst_scale <- 10        # FST is drawn x10 so it shares the panel with Tajima's D
bold_text <- TRUE
col_sat <- "#B2182B"; col_lat <- "#2166AC"; col_fst <- "grey55"; col_top <- "#E08214"
# ----------------------------------------------------------------------

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

read_taj <- function(gen, trt) {
  f <- taj_file(gen, trt)
  if (!file.exists(f)) stop("Missing Tajima's D file: ", f)
  x <- read.table(f, header = TRUE, stringsAsFactors = FALSE)
  data.frame(CHROM = as.character(x$CHROM), BIN_START = x$BIN_START + 1,   # vcftools TajimaD bins are 0-based
             TajimaD = x$TajimaD, N_SNPS = x$N_SNPS, treatment = trt)
}

summary_lines <- character(0)
make_fig <- function(gen) {
  fst <- read.table(fst_files[[gen]], header = TRUE, stringsAsFactors = FALSE)
  fst$CHROM <- as.character(fst$CHROM)
  thr <- quantile(fst$WEIGHTED_FST, 1 - top_frac, na.rm = TRUE)
  fst$top <- fst$WEIGHTED_FST >= thr

  taj <- rbind(read_taj(gen, "SAT"), read_taj(gen, "LAT"))
  taj <- taj[taj$N_SNPS > 0 & is.finite(taj$TajimaD), ]

  # similarity of SAT and LAT tracks
  w <- merge(taj[taj$treatment == "SAT", c("CHROM", "BIN_START", "TajimaD")],
             taj[taj$treatment == "LAT", c("CHROM", "BIN_START", "TajimaD")],
             by = c("CHROM", "BIN_START"), suffixes = c("_SAT", "_LAT"))
  r  <- cor(w$TajimaD_SAT, w$TajimaD_LAT, use = "complete.obs")
  md <- median(w$TajimaD_SAT - w$TajimaD_LAT, na.rm = TRUE)
  s  <- sprintf("%s: Tajima's D SAT vs LAT across %d windows: Pearson r = %.3f; median SAT - LAT = %.3f; mean D SAT %.2f, LAT %.2f",
                gen, nrow(w), r, md, mean(w$TajimaD_SAT), mean(w$TajimaD_LAT))
  cat(s, "\n"); summary_lines <<- c(summary_lines, s)

  chr_levels <- as.character(sort(unique(as.integer(fst$CHROM[grepl("^[0-9]+$", fst$CHROM)]))))
  fst <- fst[fst$CHROM %in% chr_levels, ]; taj <- taj[taj$CHROM %in% chr_levels, ]
  fst$CHROM <- factor(fst$CHROM, levels = chr_levels); taj$CHROM <- factor(taj$CHROM, levels = chr_levels)
  taj$treatment <- factor(taj$treatment, levels = c("SAT", "LAT"))

  p <- ggplot() +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.25) +
    geom_point(data = fst[!fst$top, ], aes(BIN_START / 1e6, WEIGHTED_FST * fst_scale),
               colour = col_fst, size = 0.25, alpha = 0.6) +
    geom_point(data = fst[fst$top, ], aes(BIN_START / 1e6, WEIGHTED_FST * fst_scale),
               colour = col_top, size = 0.8) +
    geom_line(data = taj, aes(BIN_START / 1e6, TajimaD, colour = treatment), linewidth = 0.3, alpha = 0.85) +
    scale_colour_manual(values = c(SAT = col_sat, LAT = col_lat), name = "Tajima's D") +
    scale_y_continuous(name = "Tajima's D",
                       sec.axis = sec_axis(~ . / fst_scale, name = "Weighted FST (SAT vs LAT)")) +
    facet_wrap(~ CHROM, ncol = 5, scales = "free_x") +
    labs(x = "Position (Mb)",
         title = sprintf("%s: FST between SAT and LAT, and Tajima's D per treatment", gen),
         subtitle = sprintf("Orange points: top %g%% of FST windows (FST >= %.3f); grey points: other windows",
                            100 * top_frac, thr)) +
    theme_bw(base_size = 7) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.background = element_rect(fill = "grey92", colour = NA),
          legend.position = "top", legend.key.size = unit(3, "mm"),
          plot.title = element_text(size = 8, face = "bold"),
          axis.text.x = element_text(size = 5.5))
  if (bold_text) p <- p + theme(text = element_text(face = "bold"),
                                axis.text = element_text(face = "bold"),
                                strip.text = element_text(face = "bold"),
                                legend.title = element_text(face = "bold"),
                                legend.text = element_text(face = "bold"),
                                plot.subtitle = element_text(face = "bold"),
                                plot.tag = element_text(face = "bold", size = 10))
  p
}

plots <- lapply(names(fst_files), make_fig)
fig <- wrap_plots(plots, ncol = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "top")
ggsave("Fig_FST_TajimasD_F1_F3.pdf", fig, width = 180, height = 250, units = "mm")
ggsave("Fig_FST_TajimasD_F1_F3.png", fig, width = 180, height = 250, units = "mm", dpi = 300)
cat("Saved Fig_FST_TajimasD_F1_F3.pdf/.png\n")
writeLines(summary_lines, "TajimasD_SAT_vs_LAT_summary.txt")
cat("\nSaved TajimasD_SAT_vs_LAT_summary.txt (numbers for the Results)\n")
