# october 2026 fst plots
# =============================================================================
# FST + Tajima's D: top 1% diverged windows, per-chromosome stats, genes,
# and a figure of chromosomes 4, 10 and 24  (SAT vs LAT, F1 and F3)
#
# Inputs (per contrast): vcftools --weir-fst-pop ... --fst-window-size 100000
#                        vcftools --TajimaD 100000
#                        Ensembl GTF (GRCz11 release 107)
# Outputs (per contrast): figure (png + pdf), per-chromosome table, region table,
#                         genes-in-top-windows table, genome-wide summary
# Needs: ggplot2, dplyr (>= 1.1.0 for overlap joins), tidyr, ggrepel
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)

# ---- Settings ---------------------------------------------------------------
setwd("~/Desktop/Projects/Haploid selection project/2025/fst_tajd")  # [check path]

contrasts <- list(
  F1 = list(fst = "FST_F1Sv_F1L_362_100kb.windowed.weir.fst",
            taj = "Taj_F1S_F1L_100kbwindow.Tajima.D"),
  F3 = list(fst = "FST_F3Sv_F3L_362_100kb.windowed.weir.fst",   # [check file name]
            taj = "Taj_F3S_F3L_100kbwindow.Tajima.D")           # [check file name]
)
gtf_file        <- "Danio_rerio.GRCz11.107.chr.gtf"
win_size        <- 1e5
top_q           <- 0.99     # top 1% of windows genome-wide
min_variants    <- 10       # drop windows with too few variants (noisy FST)
chroms_all      <- as.character(1:25)
chroms_to_plot  <- c("4", "10", "24")
max_labels_chr  <- 5        # max gene labels per chromosome in the figure

centromeres <- data.frame(
  CHROM = chroms_all,
  cen_mb = c(33133433, 19743539, 49120158, 25975534, 50391699, 34866988,
             60898697, 30099230, 13283057, 9894335, 9507769, 27779269,
             19555524, 16933009, 13943685, 19463555, 48225166, 24528805,
             19777257, 11319545, 28908825, 21520944, 13631408, 15196971,
             20793603) / 1e6
)

# ---- Readers ----------------------------------------------------------------
# NOTE: vcftools windowed FST uses 1-based BIN_START (1, 100001, ...) but
# --TajimaD uses 0-based BIN_START (0, 100000, ...). Joining on BIN_START
# directly (as in the old scripts) matches nothing, so we join on window index.
read_fst <- function(f) {
  read.delim(f) %>%
    mutate(CHROM = as.character(CHROM)) %>%
    filter(CHROM %in% chroms_all) %>%
    transmute(CHROM,
              win   = (BIN_START - 1) %/% win_size,
              start = BIN_START, end = BIN_END,
              n_var = N_VARIANTS,
              fst   = WEIGHTED_FST)
}

read_taj <- function(f) {
  read.delim(f) %>%
    mutate(CHROM = as.character(CHROM)) %>%
    filter(CHROM %in% chroms_all) %>%
    transmute(CHROM,
              win    = BIN_START %/% win_size,
              n_snps = N_SNPS,
              tajD   = suppressWarnings(as.numeric(TajimaD)))   # "nan" -> NA
}

get_attr <- function(x, key) {
  pat <- paste0(key, ' "[^"]+"')
  hit <- regexpr(pat, x)
  out <- rep(NA_character_, length(x))
  out[hit > 0] <- sub(paste0(key, ' "([^"]+)"'), "\\1", regmatches(x, hit))
  out
}

read_genes <- function(f) {
  g <- read.delim(gzfile(f), header = FALSE, comment.char = "#", quote = "",
                  colClasses = "character",
                  col.names = c("chrom", "source", "feature", "start", "end",
                                "score", "strand", "frame", "attr"))
  g <- g[g$feature == "gene" & g$chrom %in% chroms_all, ]
  data.frame(
    CHROM        = g$chrom,
    g_start      = as.integer(g$start),
    g_end        = as.integer(g$end),
    gene_id      = get_attr(g$attr, "gene_id"),
    gene_name    = get_attr(g$attr, "gene_name"),
    gene_biotype = get_attr(g$attr, "gene_biotype")
  ) %>%
    mutate(gene_name = coalesce(gene_name, gene_id),
           # annotated = has a real name, not a clone-based placeholder
           annotated = !grepl("^(si:|zgc:|wu:|im:|ENSDARG|CABZ|BX|CR|CU|FP|AL|LOC)",
                              gene_name))
}

genes <- read_genes(gtf_file)
message(nrow(genes), " genes read from GTF")

# ---- Analysis per contrast --------------------------------------------------
run_contrast <- function(name, files) {
  message("\n==== ", name, " ====")
  
  d <- left_join(read_fst(files$fst), read_taj(files$taj),
                 by = c("CHROM", "win")) %>%
    filter(!is.na(fst), n_var >= min_variants)
  
  n_matched <- sum(!is.na(d$tajD))
  message("Windows: ", nrow(d), " | with Tajima's D: ", n_matched)
  if (n_matched < 0.5 * nrow(d))
    warning("Fewer than half the FST windows matched a Tajima's D window - check BIN_START conventions")
  
  # Top 1% threshold, genome-wide
  cutoff <- unname(quantile(d$fst, top_q))
  d <- d %>% mutate(top = fst >= cutoff,
                    neg_tail = fst <= -cutoff)   # mirror tail = estimator noise
  
  # Genome-wide summary
  # Tail symmetry: negative weighted FST has no biological meaning, so the
  # number of windows <= -cutoff estimates how many windows >= cutoff are noise.
  wt <- wilcox.test(d$tajD[d$top], d$tajD[!d$top])
  summary_tab <- data.frame(
    contrast          = name,
    n_windows         = nrow(d),
    fst_cutoff_top1pc = round(cutoff, 4),
    n_top             = sum(d$top),
    n_mirror_tail     = sum(d$neg_tail),
    empirical_FDR     = round(min(1, sum(d$neg_tail) / sum(d$top)), 3),
    median_fst        = round(median(d$fst), 4),
    median_tajD_top   = round(median(d$tajD[d$top], na.rm = TRUE), 3),
    median_tajD_rest  = round(median(d$tajD[!d$top], na.rm = TRUE), 3),
    wilcox_tajD_p     = signif(wt$p.value, 3)
  )
  print(summary_tab)
  
  # Merge adjacent top windows into regions (peaks)
  regions <- d %>%
    filter(top) %>%
    arrange(CHROM, win) %>%
    group_by(CHROM) %>%
    mutate(region = cumsum(c(1, diff(win) != 1))) %>%
    group_by(CHROM, region) %>%
    summarise(start = min(start), end = max(end), n_windows = n(),
              max_fst = max(fst), mean_tajD = mean(tajD, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(region_id = paste0("chr", CHROM, ":", round(start / 1e6, 2), "-",
                              round(end / 1e6, 2), "Mb"))
  
  # Genes overlapping top windows (closed-interval overlap, both 1-based)
  top_genes <- d %>%
    filter(top) %>%
    select(CHROM, start, end, fst, tajD) %>%
    inner_join(genes, by = join_by(CHROM, overlaps(start, end, g_start, g_end))) %>%
    group_by(gene_id) %>%                         # gene spanning 2 windows -> keep the higher FST
    slice_max(fst, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    inner_join(regions %>% select(CHROM, region_id, r_start = start, r_end = end),
               by = join_by(CHROM, between(start, r_start, r_end))) %>%
    select(region_id, CHROM, gene_id, gene_name, gene_biotype, annotated,
           g_start, g_end, window_start = start, window_fst = fst, window_tajD = tajD) %>%
    arrange(as.numeric(CHROM), g_start)
  
  regions <- regions %>%
    left_join(top_genes %>% group_by(region_id) %>%
                summarise(n_genes = n(),
                          n_annotated = sum(annotated),
                          annotated_genes = paste(gene_name[annotated], collapse = ", "),
                          .groups = "drop"),
              by = "region_id") %>%
    mutate(across(c(n_genes, n_annotated), ~ coalesce(.x, 0L))) %>%
    select(region_id, CHROM, start, end, n_windows, max_fst, mean_tajD,
           n_genes, n_annotated, annotated_genes)
  
  # Per-chromosome table
  # Binomial test: does this chromosome carry more top-1% windows than the 1%
  # expected by chance? Adjacent windows are linked, so also report the number
  # of independent regions (peaks) - interpret p-values with that in mind.
  chr_tab <- d %>%
    group_by(CHROM) %>%
    summarise(n_windows     = n(),
              n_top         = sum(top),
              n_mirror_tail = sum(neg_tail),
              mean_fst      = mean(fst),
              median_tajD   = median(tajD, na.rm = TRUE),
              .groups = "drop") %>%
    left_join(regions %>% count(CHROM, name = "n_regions"), by = "CHROM") %>%
    left_join(top_genes %>% count(CHROM, name = "n_genes_in_top"), by = "CHROM") %>%
    mutate(across(c(n_regions, n_genes_in_top), ~ coalesce(.x, 0L)),
           expected    = n_windows * (1 - top_q),
           fold_enrich = n_top / expected,
           p_binom     = mapply(function(k, n)
             binom.test(k, n, p = 1 - top_q,
                        alternative = "greater")$p.value,
             n_top, n_windows),
           p_adj_BH    = p.adjust(p_binom, method = "BH"),
           emp_FDR     = ifelse(n_top > 0, pmin(1, n_mirror_tail / n_top), NA)) %>%
    mutate(across(c(mean_fst, median_tajD, expected, fold_enrich, emp_FDR), ~ round(.x, 3)),
           across(c(p_binom, p_adj_BH), ~ signif(.x, 3))) %>%
    arrange(as.numeric(CHROM)) %>%
    mutate(contrast = name, .before = 1)
  
  # Write tables
  write.csv(summary_tab, paste0("genome_summary_", name, ".csv"), row.names = FALSE)
  write.csv(chr_tab,     paste0("chromosome_table_", name, ".csv"), row.names = FALSE)
  write.csv(regions,     paste0("top1pc_regions_", name, ".csv"), row.names = FALSE)
  write.csv(top_genes,   paste0("genes_in_top1pc_windows_", name, ".csv"), row.names = FALSE)
  # Background for GO enrichment: every gene overlapping a tested window
  bg <- d %>% select(CHROM, start, end) %>%
    inner_join(genes, by = join_by(CHROM, overlaps(start, end, g_start, g_end))) %>%
    distinct(gene_id)
  write.table(bg$gene_id, paste0("GO_background_", name, ".txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  write.table(unique(top_genes$gene_id), paste0("GO_targets_", name, ".txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  
  # ---- Figure: chr 4, 10, 24, Tajima's D above FST, shared x in Mb ----------
  chr_lab <- function(x) factor(paste("Chr", x), levels = paste("Chr", chroms_to_plot))
  metric_levels <- c("Tajima's D", "Weighted FST")
  
  plot_d <- d %>%
    filter(CHROM %in% chroms_to_plot) %>%
    mutate(mid_mb = (start + win_size / 2) / 1e6) %>%
    select(CHROM, mid_mb, top, fst, tajD) %>%
    pivot_longer(c(tajD, fst), names_to = "metric", values_to = "value") %>%
    filter(!is.na(value)) %>%
    mutate(metric = factor(ifelse(metric == "tajD", metric_levels[1], metric_levels[2]),
                           levels = metric_levels),
           CHROM = chr_lab(CHROM),
           class = ifelse(top, "Top 1% FST window", "Other windows")) %>%
    arrange(top)                                     # draw top windows last
  
  hlines <- data.frame(
    metric = factor(metric_levels[c(1, 2, 2)], levels = metric_levels),
    y      = c(0, 0, cutoff),
    type   = c("zero", "zero", "cutoff")
  )
  
  cen <- centromeres %>%
    filter(CHROM %in% chroms_to_plot) %>%
    mutate(CHROM = chr_lab(CHROM))
  
  labels_d <- top_genes %>%
    filter(CHROM %in% chroms_to_plot, annotated) %>%
    group_by(CHROM) %>%
    slice_max(window_fst, n = max_labels_chr, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(mid_mb = (g_start + g_end) / 2e6,
           CHROM  = chr_lab(CHROM),
           metric = factor(metric_levels[2], levels = metric_levels))
  
  p <- ggplot(plot_d, aes(mid_mb, value)) +
    geom_vline(data = cen, aes(xintercept = cen_mb),
               linetype = "dotted", colour = "grey50") +
    geom_hline(data = hlines, aes(yintercept = y, linetype = type),
               colour = "grey40", linewidth = 0.4, show.legend = FALSE) +
    scale_linetype_manual(values = c(zero = "solid", cutoff = "dashed")) +
    geom_point(aes(colour = class, size = class), alpha = 0.8) +
    scale_colour_manual(values = c("Other windows" = "grey65",
                                   "Top 1% FST window" = "#D55E00"), name = NULL) +
    scale_size_manual(values = c("Other windows" = 0.8,
                                 "Top 1% FST window" = 1.8), name = NULL) +
    geom_text_repel(data = labels_d, aes(x = mid_mb, y = window_fst, label = gene_name),
                    fontface = "italic", size = 3, colour = "black",
                    nudge_y = 0.04, min.segment.length = 0, segment.alpha = 0.4,
                    max.overlaps = Inf, box.padding = 0.3) +
    facet_grid(metric ~ CHROM, scales = "free", space = "free_x", switch = "y") +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 4)) +
    labs(x = "Position (Mb)", y = NULL,
         title = paste0(name, ": SAT vs LAT (100 kb windows)"),
         caption = paste0("Dashed line: top 1% genome-wide FST cutoff (", round(cutoff, 3),
                          "); dotted line: centromere. Labelled: annotated genes in top windows.")) +
    theme_bw(base_size = 12) +
    theme(strip.placement = "outside",
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 12),
          panel.grid.minor = element_blank(),
          legend.position = "top",
          plot.caption = element_text(size = 8, colour = "grey30"))
  
  ggsave(paste0("FST_TajD_chr4_10_24_", name, ".png"), p, width = 14, height = 7, dpi = 600)
  ggsave(paste0("FST_TajD_chr4_10_24_", name, ".pdf"), p, width = 14, height = 7)
  
  list(summary = summary_tab, chr = chr_tab, regions = regions, genes = top_genes, plot = p)
}

res <- lapply(names(contrasts), function(n) run_contrast(n, contrasts[[n]]))
names(res) <- names(contrasts)

# Combined tables across contrasts
write.csv(bind_rows(lapply(res, `[[`, "summary")), "genome_summary_all.csv", row.names = FALSE)
write.csv(bind_rows(lapply(res, `[[`, "chr")), "chromosome_table_all.csv", row.names = FALSE)

# ---- Optional: GO enrichment of genes in top windows ------------------------
 library(clusterProfiler); library(org.Dr.eg.db)
 for (n in names(contrasts)) {
   ego <- enrichGO(gene = readLines(paste0("GO_targets_", n, ".txt")),
                   universe = readLines(paste0("GO_background_", n, ".txt")),
                   OrgDb = org.Dr.eg.db, keyType = "ENSEMBL", ont = "BP",
                   pAdjustMethod = "BH", qvalueCutoff = 0.05)
   write.csv(as.data.frame(ego), paste0("GO_top1pc_", n, ".csv"), row.names = FALSE)
 }



# plotting

# =============================================================================
# Tajima's D & FST for chromosomes 4, 10 and 24 (SAT vs LAT, F1 and F3)
#  - top 1% genome-wide FST windows highlighted
#  - gene lists exported for ALL chromosomes (CSV)
#  - gene labels placed in staggered rows so they don't overlap
#  - individual plots (large text) + one A4 composite (PDF and PNG)
# Packages: ggplot2, dplyr, tidyr, ggrepel, patchwork
#   install.packages("patchwork")   # once, if needed
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)
library(patchwork)

# Other loaded packages (AnnotationDbi, biomaRt, MASS...) can mask dplyr verbs
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename
mutate <- dplyr::mutate; arrange <- dplyr::arrange; count <- dplyr::count
distinct <- dplyr::distinct; slice_max <- dplyr::slice_max; slice_head <- dplyr::slice_head; desc <- dplyr::desc
left_join <- dplyr::left_join; bind_rows <- dplyr::bind_rows

# ---- Settings ---------------------------------------------------------------
contrasts <- list(
  F1 = list(fst = "FST_F1Sv_F1L_362_100kb.windowed.weir.fst",
            taj = "Taj_F1S_F1L_100kbwindow.Tajima.D"),
  F3 = list(fst = "FST_F3Sv_F3L_362_100kb.windowed.weir.fst",   # [check name]
            taj = "Taj_F3S_F3L_100kbwindow.Tajima.D")           # [check name]
)
gtf_file           <- "Danio_rerio.GRCz11.107.chr.gtf"   # full path if needed
target_chromosomes <- c("4", "10", "24")
win_size           <- 1e5
top_q              <- 0.99     # top 1% genome-wide
min_variants       <- 10       # ignore windows with very few variants
fst_scale          <- 0.05     # 1 unit Tajima's D = 0.05 FST (right axis)
max_labels         <- 5       # label the 10 named genes in the highest-FST windows
# (every gene is still in the CSV)
label_rows         <- 4        # staggered label rows (more rows = less crowding)

chroms_all <- as.character(1:25)
centromere_data <- data.frame(
  CHROM = chroms_all,
  CENTROMERE_POS = c(33133433, 19743539, 49120158, 25975534, 50391699,
                     34866988, 60898697, 30099230, 13283057, 9894335,
                     9507769, 27779269, 19555524, 16933009, 13943685,
                     19463555, 48225166, 24528805, 19777257, 11319545,
                     28908825, 21520944, 13631408, 15196971, 20793603)
)

# Text sizes: individual plots vs A4 composite
sizes_single    <- list(axis = 24, title = 26, legend = 22, label = 6,   caption = 13)
sizes_composite <- list(axis = 18, title = 18, legend = 14, label = 5, caption = 10)

# ---- Genes from GTF (all chromosomes) ---------------------------------------
get_attr <- function(x, key) {
  hit <- regexpr(paste0(key, ' "[^"]+"'), x)
  out <- rep(NA_character_, length(x))
  out[hit > 0] <- sub(paste0(key, ' "([^"]+)"'), "\\1", regmatches(x, hit))
  out
}

genes <- NULL
if (file.exists(gtf_file)) {
  g <- read.delim(gtf_file, header = FALSE, comment.char = "#", quote = "",
                  colClasses = "character",
                  col.names = c("chrom", "source", "feature", "start", "end",
                                "score", "strand", "frame", "attr"))
  g <- g[g$feature == "gene" & g$chrom %in% chroms_all, ]
  genes <- data.frame(CHROM = g$chrom,
                      start = as.integer(g$start),
                      end   = as.integer(g$end),
                      gene_id      = get_attr(g$attr, "gene_id"),
                      gene_name    = get_attr(g$attr, "gene_name"),
                      gene_biotype = get_attr(g$attr, "gene_biotype")) %>%
    mutate(gene_name = coalesce(gene_name, gene_id),
           named = !grepl("^(si:|zgc:|wu:|im:|ENSDARG|CABZ|BX|CR|CU|FP|AL)", gene_name))
  rm(g)
  message("Genes read: ", nrow(genes))
} else {
  warning("GTF not found at '", gtf_file, "' - no gene lists or labels. ",
          "Working directory is: ", getwd())
}

# Genes overlapping top windows, one row per gene (highest-FST window kept)
genes_in_windows <- function(win_df) {
  if (is.null(genes) || nrow(win_df) == 0) return(data.frame())
  out <- lapply(split(win_df, win_df$CHROM), function(w) {
    gc <- genes[genes$CHROM == w$CHROM[1], ]
    if (nrow(gc) == 0) return(NULL)
    rows <- lapply(seq_len(nrow(gc)), function(i) {
      hit <- which(gc$start[i] <= w$BIN_END & gc$end[i] >= w$BIN_START)
      if (length(hit) == 0) return(NULL)
      best <- hit[which.max(w$WEIGHTED_FST[hit])]
      cbind(gc[i, ], window_start = w$BIN_START[best], window_end = w$BIN_END[best],
            window_fst = w$WEIGHTED_FST[best], window_tajD = w$TajimaD[best])
    })
    do.call(rbind, rows)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) return(data.frame())
  out %>% arrange(as.numeric(CHROM), start)
}

# ---- Plot function ----------------------------------------------------------
plot_chr <- function(merged, cutoff, chr, contrast, top_genes, s) {
  
  dat <- merged %>% filter(CHROM == chr)
  top_windows <- dat %>% filter(top)
  cen <- centromere_data %>% filter(CHROM == chr)
  chr_genes <- if (!is.null(genes)) genes %>% filter(CHROM == chr) else NULL
  
  # Labels: named genes in top windows, capped, sorted by position, and
  # assigned to rows in turn so neighbouring labels sit on different rows
  labs_df <- if (nrow(top_genes) > 0) top_genes %>% filter(CHROM == chr, named) else data.frame()
  if (nrow(labs_df) > 0) {
    labs_df <- labs_df %>%
      distinct(gene_name, .keep_all = TRUE) %>%
      # rank: highest window FST first; genes sharing a window are ordered
      # protein-coding first, then by lower (more negative) Tajima's D
      arrange(desc(window_fst), desc(gene_biotype == "protein_coding"), window_tajD) %>%
      slice_head(n = max_labels) %>%
      mutate(mid = (start + end) / 2e6) %>%
      arrange(mid) %>%
      mutate(row   = (row_number() - 1) %% label_rows,
             lab_y = -2.2 - row * (2.6 / max(1, label_rows - 1)),   # rows between -2.2 and -4.8
             nudge = lab_y - (-5.1))                                # from top of gene track
  }
  
  y_top <- max(5, ceiling(max(c(dat$TajimaD, dat$FST_SCALED), na.rm = TRUE)) + 0.5)
  x_rng <- range(dat$mid_mb, na.rm = TRUE)
  
  p <- ggplot() +
    geom_vline(data = cen, aes(xintercept = CENTROMERE_POS / 1e6),
               linetype = "22", colour = "gray30", linewidth = 0.8, alpha = 0.5) +
    geom_hline(yintercept = 0, colour = "gray60", linewidth = 0.4) +
    geom_hline(yintercept = cutoff / fst_scale, linetype = "dashed",
               colour = "goldenrod3", linewidth = 0.6) +
    geom_point(data = dat, aes(x = mid_mb, y = TajimaD, colour = "Tajima's D"),
               size = 1.2, alpha = 0.8) +
    geom_point(data = dat %>% filter(!top),
               aes(x = mid_mb, y = FST_SCALED, colour = "FST"),
               size = 1.2, alpha = 0.8) +
    geom_point(data = top_windows,
               aes(x = mid_mb, y = FST_SCALED, colour = "Top 1% FST"),
               size = 2.4, alpha = 1)
  
  if (!is.null(chr_genes) && nrow(chr_genes) > 0) {
    p <- p + geom_segment(data = chr_genes,
                          aes(x = start / 1e6, xend = end / 1e6, y = -5.5, yend = -5.1,
                              colour = "All genes"),
                          linewidth = 0.8, alpha = 0.6)
  }
  
  if (nrow(labs_df) > 0) {
    p <- p + geom_text_repel(
      data = labs_df,
      aes(x = mid, y = -5.1, label = gene_name),
      nudge_y = labs_df$nudge,
      direction = "x",                 # labels stay on their row, slide sideways only
      xlim = x_rng,
      colour = "black", fontface = "bold.italic", size = s$label,
      segment.colour = "black", segment.alpha = 0.3, segment.size = 0.3,
      box.padding = 0.25, point.padding = 0, force = 3, force_pull = 0.5,
      max.overlaps = Inf, max.iter = 20000, min.segment.length = 0, seed = 42)
  }
  
  p +
    scale_y_continuous(
      name = "Tajima's D", limits = c(-6, y_top),
      breaks = scales::pretty_breaks(n = 5),
      sec.axis = sec_axis(~ . * fst_scale, name = "Weighted FST",
                          breaks = scales::pretty_breaks(n = 6))) +
    scale_x_continuous(name = "Position (Mb)", breaks = scales::pretty_breaks(n = 6)) +
    scale_colour_manual(values = c("Tajima's D" = "steelblue",
                                   "FST" = "#E69F00",
                                   "Top 1% FST" = "gold",
                                   "All genes" = "orangered"),
                        breaks = c("Tajima's D", "FST", "Top 1% FST", "All genes"),
                        name = "") +
    labs(title = paste0("Chr. ", chr, ": ", contrast, "SAT v ", contrast, "LAT")) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 0.9))) +
    theme_minimal() +
    theme(panel.grid.major = element_line(colour = "gray90"),
          panel.grid.minor = element_blank(),
          axis.text.y        = element_text(colour = "steelblue", size = s$axis, face = "bold"),
          axis.text.y.right  = element_text(colour = "#E69F00",   size = s$axis, face = "bold"),
          axis.text.x        = element_text(colour = "black",     size = s$axis, face = "bold"),
          axis.title.y       = element_text(colour = "steelblue", size = s$axis, face = "bold"),
          axis.title.y.right = element_text(colour = "#E69F00",   size = s$axis, face = "bold"),
          axis.title.x       = element_text(size = s$axis, face = "bold"),
          plot.title  = element_text(hjust = 0.5, size = s$title, face = "bold"),
          plot.caption = element_text(size = s$caption, colour = "gray30"),
          legend.text = element_text(face = "bold", size = s$legend),
          legend.position = "top")
}

# ---- Run --------------------------------------------------------------------
composite_plots <- list()
all_genes_out   <- list()

for (contrast in names(contrasts)) {
  f <- contrasts[[contrast]]
  if (!all(file.exists(unlist(f)))) {
    warning("Skipping ", contrast, ": missing ",
            paste(unlist(f)[!file.exists(unlist(f))], collapse = ", "))
    next
  }
  
  # vcftools: FST BIN_START is 1-based (1, 100001...), Tajima's D is 0-based (0, 100000...)
  fst <- read.delim(f$fst) %>%
    mutate(CHROM = as.character(CHROM), win = (BIN_START - 1) %/% win_size) %>%
    filter(CHROM %in% chroms_all, N_VARIANTS >= min_variants)
  taj <- read.delim(f$taj) %>%
    mutate(CHROM = as.character(CHROM), win = BIN_START %/% win_size,
           TajimaD = suppressWarnings(as.numeric(TajimaD))) %>%
    filter(CHROM %in% chroms_all) %>%
    select(CHROM, win, TajimaD)
  
  merged <- left_join(fst, taj, by = c("CHROM", "win"))
  message(contrast, ": ", sum(!is.na(merged$TajimaD)), " of ", nrow(merged),
          " FST windows matched to Tajima's D")
  
  cutoff <- unname(quantile(merged$WEIGHTED_FST, top_q, na.rm = TRUE))
  merged <- merged %>%
    mutate(top = WEIGHTED_FST >= cutoff,
           FST_SCALED = WEIGHTED_FST / fst_scale,
           mid_mb = (BIN_START + win_size / 2) / 1e6)
  message(contrast, ": top 1% cutoff = ", round(cutoff, 4),
          " (", sum(merged$top), " windows genome-wide)")
  
  # ---- Gene list for ALL chromosomes ----
  top_genes <- genes_in_windows(merged %>% filter(top))
  if (nrow(top_genes) > 0) {
    top_genes <- top_genes %>%
      mutate(contrast = contrast, plotted_chr = CHROM %in% target_chromosomes) %>%
      select(contrast, CHROM, gene_id, gene_name, gene_biotype, named,
             gene_start = start, gene_end = end,
             window_start, window_end, window_fst, window_tajD, plotted_chr)
    write.csv(top_genes, paste0("genes_in_top1pct_windows_", contrast, ".csv"), row.names = FALSE)
    counts <- top_genes %>% count(CHROM, named) %>%
      pivot_wider(names_from = named, values_from = n, values_fill = 0)
    print(counts)
    all_genes_out[[contrast]] <- top_genes
    # rename back for plotting helper
    top_genes_plot <- top_genes %>% rename(start = gene_start, end = gene_end)
  } else {
    top_genes_plot <- data.frame()
  }
  
  # ---- Individual plots ----
  for (chr in target_chromosomes) {
    p <- plot_chr(merged, cutoff, chr, contrast, top_genes_plot, sizes_single) +
      labs(caption = paste0("Dashed line: genome-wide top 1% FST cutoff (", round(cutoff, 3),
                            "). Labels: the ", max_labels, " named genes in the highest-FST windows."))
    out <- paste0("TajimasD_FST_", contrast, "_SATvLAT_Chr", chr, ".png")
    ggsave(out, p, width = 16, height = 9, dpi = 600, bg = "white")
    message("Saved ", out)
    
    composite_plots[[paste(contrast, chr)]] <-
      plot_chr(merged, cutoff, chr, contrast, top_genes_plot, sizes_composite)
  }
}

# Combined gene list across contrasts
if (length(all_genes_out) > 0)
  write.csv(bind_rows(all_genes_out), "genes_in_top1pct_windows_all.csv", row.names = FALSE)

# ---- A4 composite: rows = chromosomes, columns = F1 / F3 ----------------------
if (length(composite_plots) > 0) {
  ordered <- unlist(lapply(target_chromosomes, function(chr)
    paste(names(contrasts), chr)))
  ordered <- ordered[ordered %in% names(composite_plots)]
  n_col <- length(unique(sub(" .*", "", ordered)))
  
  composite <- wrap_plots(composite_plots[ordered], ncol = n_col) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "A",
                    caption = "Dashed line: genome-wide top 1% FST cutoff for each generation. Dotted line: centromere. Labels: the 10 named genes in the highest-FST windows per panel.") &
    theme(legend.position = "bottom",
          plot.tag = element_text(size = 14, face = "bold"),
          plot.caption = element_text(size = 8, colour = "gray30"))
  
  ggsave("TajimasD_FST_chr4_10_24_composite_A4.pdf", composite,
         width = 520, height = 350, units = "mm")
  ggsave("TajimasD_FST_chr4_10_24_composite_A4.png", composite,
         width = 520, height = 350, units = "mm", dpi = 600, bg = "white")
  message("Saved A4 composite (PDF + PNG)")
}

# go enrichment

# =============================================================================
# GO enrichment of genes in the top 1% FST windows (all chromosomes), F1 and F3
# Background = every gene overlapping a tested window (same filters as the plots)
# Output: CSV tables + bubble plots (per generation and F1 vs F3 combined)
#
# First time only:
#   install.packages("BiocManager")
#   BiocManager::install(c("clusterProfiler", "org.Dr.eg.db", "enrichplot"))
# Restart R before running (avoids select/rename clashes with other packages)
# =============================================================================

library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Dr.eg.db)

# clusterProfiler/AnnotationDbi mask dplyr verbs - pin them
select <- dplyr::select; filter <- dplyr::filter; mutate <- dplyr::mutate
arrange <- dplyr::arrange; rename <- dplyr::rename; slice_head <- dplyr::slice_head
bind_rows <- dplyr::bind_rows; group_by <- dplyr::group_by; summarise <- dplyr::summarise

# ---- Settings ---------------------------------------------------------------
genes_csv  <- "genes_in_top1pct_windows_all.csv"     # from the plotting script
gtf_file   <- "Danio_rerio.GRCz11.107.chr.gtf.gz"
fst_files  <- c(F1 = "FST_F1Sv_F1L_362_100kb.windowed.weir.fst",
                F3 = "FST_F3Sv_F3L_362_100kb.windowed.weir.fst")   # [check name]
min_variants <- 10                 # must match the plotting script
ontologies   <- c("BP", "MF", "CC")
fdr          <- 0.05
n_show       <- 15                 # terms per panel in bubble plots
chroms_all   <- as.character(1:25)

# ---- Target genes -----------------------------------------------------------
top <- read.csv(genes_csv)
targets <- split(unique(top[, c("contrast", "gene_id")])$gene_id,
                 unique(top[, c("contrast", "gene_id")])$contrast)
print(sapply(targets, length))

# ---- Background: genes overlapping any tested window ------------------------
get_attr <- function(x, key) {
  hit <- regexpr(paste0(key, ' "[^"]+"'), x)
  out <- rep(NA_character_, length(x))
  out[hit > 0] <- sub(paste0(key, ' "([^"]+)"'), "\\1", regmatches(x, hit))
  out
}
g <- read.delim(gtf_file, header = FALSE, comment.char = "#", quote = "",
                colClasses = "character",
                col.names = c("chrom", "source", "feature", "start", "end",
                              "score", "strand", "frame", "attr"))
g <- g[g$feature == "gene" & g$chrom %in% chroms_all, ]
genes <- data.frame(CHROM = g$chrom, start = as.integer(g$start),
                    end = as.integer(g$end), gene_id = get_attr(g$attr, "gene_id"))
rm(g)

background <- lapply(fst_files, function(f) {
  w <- read.delim(f) %>%
    mutate(CHROM = as.character(CHROM)) %>%
    filter(CHROM %in% chroms_all, N_VARIANTS >= min_variants)
  ids <- unlist(lapply(split(w, w$CHROM), function(wc) {
    gc <- genes[genes$CHROM == wc$CHROM[1], ]
    keep <- vapply(seq_len(nrow(gc)), function(i)
      any(gc$start[i] <= wc$BIN_END & gc$end[i] >= wc$BIN_START), logical(1))
    gc$gene_id[keep]
  }))
  unique(ids)
})
print(sapply(background, length))

# ---- Enrichment -------------------------------------------------------------
run_go <- function(contrast, ont) {
  ego <- enrichGO(gene = targets[[contrast]], universe = background[[contrast]],
                  OrgDb = org.Dr.eg.db, keyType = "ENSEMBL", ont = ont,
                  pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
                  minGSSize = 10, maxGSSize = 500, readable = TRUE)
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)
  as.data.frame(ego) %>%
    mutate(contrast = contrast, ontology = ont,
           GeneRatio_num = sapply(strsplit(GeneRatio, "/"),
                                  function(x) as.numeric(x[1]) / as.numeric(x[2])),
           significant = p.adjust < fdr)
}

res <- bind_rows(lapply(names(targets), function(cn)
  bind_rows(lapply(ontologies, function(o) run_go(cn, o)))))

write.csv(res, "GO_top1pct_windows_all_terms.csv", row.names = FALSE)
write.csv(filter(res, significant), "GO_top1pct_windows_significant.csv", row.names = FALSE)
print(res %>% group_by(contrast, ontology) %>%
        summarise(tested = n(), significant = sum(significant), .groups = "drop"))

# ---- Bubble plots -----------------------------------------------------------
bubble <- function(df, title) {
  df <- df %>%
    group_by(contrast) %>%
    arrange(p.adjust, .by_group = TRUE) %>%
    slice_head(n = n_show) %>%
    ungroup() %>%
    mutate(Description = stringr::str_wrap(Description, 45),
           Description = reorder(Description, -log10(p.adjust)))
  ggplot(df, aes(x = GeneRatio_num, y = Description)) +
    geom_point(aes(size = Count, colour = p.adjust)) +
    scale_colour_gradient(low = "#D55E00", high = "#56B4E9", name = "FDR",
                          trans = "log10") +
    scale_size_continuous(range = c(2.5, 9), name = "Genes") +
    facet_wrap(~ contrast, scales = "free_y") +
    labs(x = "Gene ratio", y = NULL, title = title) +
    theme_bw(base_size = 14) +
    theme(axis.text.y = element_text(size = 12, colour = "black",face = "bold"),
          axis.text.x = element_text(size = 12, face = "bold"),
          strip.text = element_text(size = 14, face = "bold"),
          plot.title = element_text(face = "bold", hjust = 0.5))
}

for (o in ontologies) {
  sig <- filter(res, ontology == o, significant)
  if (nrow(sig) > 0) {
    p <- bubble(sig, paste0("GO ", o, ": genes in top 1% FST windows (FDR < ", fdr, ")"))
  } else {
    # nothing significant: show the top terms anyway, clearly labelled
    p <- bubble(filter(res, ontology == o),
                paste0("GO ", o, ": top terms - none significant at FDR < ", fdr))
  }
  ggsave(paste0("GO_bubble_", o, "_F1_F3.png"), p, width = 13, height = 8, dpi = 600, bg = "white")
  ggsave(paste0("GO_bubble_", o, "_F1_F3.pdf"), p, width = 13, height = 8)
  print(p)
}

