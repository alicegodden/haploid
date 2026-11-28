# =====================================================================
# Figure 2: chromosome views of SAT vs LAT differentiation, F1 (left) and F3 (right)
# Rows = chromosomes (default 4, 10, 24). Each panel:
#   top    : weighted FST (points; top-1% genome-wide windows in orange, shaded)
#            + Tajima's D per treatment (SAT red, LAT blue lines)
#   bottom : gene track (Ensembl GRCz11 r107), genes in top-1% windows labelled
# All text bold.
#
# Inputs (same folder):
#   FST_F1Sv_F1L_362_100kb.windowed.weir.fst, FST_F3Sv_F3L_362_100kb.windowed.weir.fst
#   Taj_F1S/F1L/F3S/F3L_100kbwindow.Tajima.D
#   GRCz11_107_genes.gtf  (same gene-only GTF used for the FST x expression test)
#     gunzip -c Danio_rerio.GRCz11.107.gtf.gz | awk -F'\t' '$3=="gene"' > GRCz11_107_genes.gtf
#
# Outputs:
#   Fig2_chromosome_views.pdf / .png
#   Fig2_genes_in_top_windows.csv   (every gene overlapping a top-1% window on these chromosomes)
# =====================================================================

# ---------------- SETTINGS -------------------------------------------
chrs       <- c("4", "10", "24")
fst_files  <- c(F1 = "FST_F1Sv_F1L_362_100kb.windowed.weir.fst",
                F3 = "FST_F3Sv_F3L_362_100kb.windowed.weir.fst")
taj_file   <- function(gen, trt) sprintf("Taj_%s%s_100kbwindow.Tajima.D", gen, substr(trt, 1, 1))
gene_file  <- "GRCz11_107_genes.gtf"
top_frac   <- 0.01     # top 1% of windows genome-wide (same definition as the text)
fst_scale  <- 10       # FST drawn x10 to share the panel with Tajima's D
max_labels <- 6        # max labels per panel: one label per cluster of adjacent top windows, highest FST first
names_per_label <- 3   # up to 3 gene names per label
label_char_mm <- 1.1   # approximate width of one label character (mm); raise if labels still touch
panel_mm <- 68         # approximate width of one panel (mm)
col_sat <- "#B2182B"; col_lat <- "#2166AC"; col_fst <- "grey55"; col_top <- "#E08214"
col_gene <- "grey70"; col_hit <- "#E08214"
# ----------------------------------------------------------------------

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
clean_chr <- function(x) sub("^chr", "", as.character(x))

# ---- genes ----
g <- read.delim(gene_file, header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
g <- g[g$V3 == "gene", ]
get_attr <- function(key) {
  has <- grepl(paste0(key, ' "'), g$V9)
  out <- rep(NA_character_, nrow(g))
  out[has] <- sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", g$V9[has])
  out
}
genes <- data.frame(chrom = clean_chr(g$V1), start = g$V4, end = g$V5,
                    gene_id = get_attr("gene_id"), gene_name = get_attr("gene_name"),
                    biotype = get_attr("gene_biotype"), stringsAsFactors = FALSE)
genes$label <- ifelse(is.na(genes$gene_name), genes$gene_id, genes$gene_name)
genes <- genes[genes$chrom %in% chrs, ]
cat(sprintf("Genes on chromosomes %s: %d\n", paste(chrs, collapse = ", "), nrow(genes)))

# ---- FST and Tajima's D ----
fst <- lapply(names(fst_files), function(gen) {
  x <- read.table(fst_files[[gen]], header = TRUE, stringsAsFactors = FALSE)
  x$CHROM <- clean_chr(x$CHROM)
  thr <- quantile(x$WEIGHTED_FST, 1 - top_frac, na.rm = TRUE)   # genome-wide threshold
  x$top <- x$WEIGHTED_FST >= thr
  cat(sprintf("%s: top %g%% threshold FST = %.3f\n", gen, 100 * top_frac, thr))
  x[x$CHROM %in% chrs, ]
}); names(fst) <- names(fst_files)

read_taj <- function(gen, trt) {
  f <- taj_file(gen, trt); if (!file.exists(f)) stop("Missing: ", f)
  x <- read.table(f, header = TRUE, stringsAsFactors = FALSE)
  x <- data.frame(CHROM = clean_chr(x$CHROM), BIN_START = x$BIN_START + 1,   # 0-based bins
                  TajimaD = x$TajimaD, N_SNPS = x$N_SNPS, treatment = trt)
  x[x$CHROM %in% chrs & x$N_SNPS > 0 & is.finite(x$TajimaD), ]
}
taj <- lapply(names(fst_files), function(gen) {
  t <- rbind(read_taj(gen, "SAT"), read_taj(gen, "LAT"))
  t$treatment <- factor(t$treatment, levels = c("SAT", "LAT")); t
}); names(taj) <- names(fst_files)

# common y range across all panels
yr <- range(c(unlist(lapply(taj, `[[`, "TajimaD")),
              unlist(lapply(fst, function(x) x$WEIGHTED_FST * fst_scale))), na.rm = TRUE)

bold_theme <- theme_bw(base_size = 7) +
  theme(text = element_text(face = "bold"), axis.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 7.5),
        plot.tag = element_text(face = "bold", size = 10),
        legend.title = element_text(face = "bold"), legend.text = element_text(face = "bold"),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())

# One label per cluster of adjacent top windows (windows <= 1 window apart are merged).
# Named protein-coding genes only (clone-based names such as si:, zgc:, BX123.1 are skipped);
# the miR-430 copies are shown as one "miR-430 cluster" label. Labels are staggered on 3 rows.
make_labels <- function(hit, top, xr) {
  clone <- "^(si:|zgc:|CABZ|[A-Z]{2}[0-9]+\\.[0-9]+$)"
  h <- hit
  h$lab <- ifelse(grepl("mir-430", h$label), "miR-430 cluster", h$label)
  keep <- h$lab == "miR-430 cluster" |
          (h$biotype %in% "protein_coding" & !is.na(h$gene_name) & !grepl(clone, h$gene_name))
  h <- h[keep, ]
  if (!nrow(h)) return(NULL)
  tw <- top[order(top$BIN_START), c("BIN_START", "BIN_END", "WEIGHTED_FST")]
  tw$cl <- cumsum(c(1, diff(tw$BIN_START) > 200000))
  h$cl <- tw$cl[match(h$window_start, tw$BIN_START)]
  out <- do.call(rbind, lapply(split(h, h$cl), function(d) {
    w <- tw[tw$cl == d$cl[1], ]
    d <- d[order(-d$FST, d$start), ]
    nm <- unique(d$lab)
    data.frame(x = (min(w$BIN_START) + max(w$BIN_END)) / 2e6, FST = max(w$WEIGHTED_FST),
               text = paste0(paste(head(nm, names_per_label), collapse = ", "),
                             if (length(nm) > names_per_label) ", ..." else ""),
               stringsAsFactors = FALSE)
  }))
  out <- head(out[order(-out$FST), ], max_labels)
  out <- out[order(out$x), ]
  out$hjust <- ifelse(out$x < 0.15 * xr[2], 0, ifelse(out$x > 0.85 * xr[2], 1, 0.5))
  # place each label on the lowest row where it does not overlap a label already placed
  w  <- (nchar(out$text) * label_char_mm + 2) * xr[2] / panel_mm        # label width in Mb
  lo <- out$x - w * out$hjust; hi <- lo + w
  rows <- c(1.0, 1.9, 2.8, 3.7); row_of <- rep(NA_integer_, nrow(out))
  # a row is "clean" if the label overlaps no label on that row, its leader line crosses no label
  # on a lower row, and no leader line from a higher row runs through it
  for (i in seq_len(nrow(out))) {
    ok_text <- ok_clean <- rep(FALSE, length(rows))
    for (r in seq_along(rows)) {
      same  <- which(row_of == r & hi > lo[i] & lo < hi[i])
      below <- which(row_of < r & out$x[i] >= lo & out$x[i] <= hi)
      above <- which(row_of > r & out$x >= lo[i] & out$x <= hi[i])
      ok_text[r]  <- !length(same)
      ok_clean[r] <- ok_text[r] && !length(below) && !length(above)
    }
    if (any(ok_clean)) row_of[i] <- which(ok_clean)[1] else if (any(ok_text)) row_of[i] <- which(ok_text)[1]
  }
  out$y <- rows[row_of]
  out[!is.na(out$y), ]          # a label that fits on no row is dropped (still listed in the CSV)
}

hit_table <- list()
make_panel <- function(gen, chr, tag) {
  f <- fst[[gen]][fst[[gen]]$CHROM == chr, ]
  t <- taj[[gen]][taj[[gen]]$CHROM == chr, ]
  top <- f[f$top, ]
  gc <- genes[genes$chrom == chr, ]
  xr <- c(0, max(c(f$BIN_END, gc$end), na.rm = TRUE) / 1e6)

  # genes overlapping top windows
  hit <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
    x <- gc[gc$end >= top$BIN_START[i] & gc$start <= top$BIN_END[i], ]
    if (nrow(x)) { x$window_start <- top$BIN_START[i]; x$window_end <- top$BIN_END[i]
                   x$FST <- top$WEIGHTED_FST[i]; x } else NULL
  }))
  if (!is.null(hit)) {
    hit <- hit[order(-hit$FST), ]; hit <- hit[!duplicated(hit$gene_id), ]
    hit$generation <- gen
    hit_table[[paste(gen, chr)]] <<- hit
    lab <- make_labels(hit, top, xr)
  } else lab <- NULL

  p <- ggplot() +
    { if (nrow(top)) geom_rect(data = top, aes(xmin = BIN_START / 1e6, xmax = BIN_END / 1e6, ymin = -Inf, ymax = Inf),
                               fill = col_top, alpha = 0.15) } +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.25) +
    geom_point(data = f[!f$top, ], aes(BIN_START / 1e6, WEIGHTED_FST * fst_scale),
               colour = col_fst, size = 0.4, alpha = 0.7) +
    geom_point(data = top, aes(BIN_START / 1e6, WEIGHTED_FST * fst_scale), colour = col_top, size = 1.1) +
    geom_line(data = t, aes(BIN_START / 1e6, TajimaD, colour = treatment), linewidth = 0.35, alpha = 0.9) +
    scale_colour_manual(values = c(SAT = col_sat, LAT = col_lat), name = "Tajima's D", drop = FALSE) +
    scale_y_continuous("Tajima's D", sec.axis = sec_axis(~ . / fst_scale, name = "Weighted FST")) +
    scale_x_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = xr, ylim = yr) +
    labs(title = sprintf("%s, chromosome %s", gen, chr), tag = tag, x = NULL) +
    bold_theme + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                       plot.margin = margin(2, 2, 0, 2))

  gt <- ggplot() +
    geom_rect(data = gc, aes(xmin = start / 1e6, xmax = end / 1e6, ymin = -0.3, ymax = 0.3),
              fill = col_gene, colour = NA) +
    scale_x_continuous("Position (Mb)", expand = c(0, 0)) +
    scale_y_continuous(NULL, breaks = NULL) +
    coord_cartesian(xlim = xr, ylim = c(-0.5, 4.3), clip = "off") +
    bold_theme + theme(panel.border = element_blank(), panel.grid = element_blank(),
                       axis.line.x = element_line(linewidth = 0.25), plot.margin = margin(0, 2, 2, 2))
  if (!is.null(hit)) gt <- gt + geom_rect(data = hit, aes(xmin = start / 1e6, xmax = end / 1e6, ymin = -0.3, ymax = 0.3),
                                          fill = col_hit, colour = col_hit, linewidth = 0.2)
  if (!is.null(lab)) {
    gt <- gt +
      geom_segment(data = lab, aes(x = x, xend = x, y = 0.35, yend = y), linewidth = 0.2, colour = "grey40") +
      # white box behind each label hides any leader line that still has to pass behind it
      geom_label(data = lab, aes(x, y, label = text, hjust = hjust), size = 1.9, fontface = "bold.italic",
                 vjust = 0, fill = "white", linewidth = 0, label.padding = unit(0.4, "mm"))
  }
  (p / gt) + plot_layout(heights = c(3, 1.7))
}

panels <- list(); i <- 0
for (chr in chrs) for (gen in names(fst_files)) {
  i <- i + 1; panels[[i]] <- make_panel(gen, chr, letters[i])
}
fig <- wrap_plots(panels, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "top")
ggsave("Fig2_chromosome_views.pdf", fig, width = 180, height = 75 * length(chrs) + 15, units = "mm")
ggsave("Fig2_chromosome_views.png", fig, width = 180, height = 75 * length(chrs) + 15, units = "mm", dpi = 300)
cat("Saved Fig2_chromosome_views.pdf/.png\n")

if (length(hit_table)) {
  ht <- do.call(rbind, hit_table)
  ht <- ht[, c("generation", "chrom", "window_start", "window_end", "FST", "gene_id", "gene_name", "biotype", "start", "end")]
  write.csv(ht, "Fig2_genes_in_top_windows.csv", row.names = FALSE)
  cat(sprintf("Saved Fig2_genes_in_top_windows.csv (%d gene-window rows)\n", nrow(ht)))
  print(table(ht$generation, ht$chrom))
}
