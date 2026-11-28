# =====================================================================
# Haploid selection paper: complete RNA-seq analysis, F1 and F3
#
# Starts from the ORIGINAL nf-core counts files (one per tissue, F1 + F3
# samples together). Nothing is relabelled.
#
#  STEP 1  Library QC: read depth + tissue-identity check (marker genes).
#          Libraries with < 1 million reads, or whose expression profile does
#          not match the labelled tissue, are EXCLUDED (not relabelled).
#  STEP 2  Family-level differential expression (counts summed per family x
#          treatment; DESeq2 ~ family + treatment) for testes/brain x F1/F3,
#          family concordance, GO enrichment.
#  STEP 3  Fish-level models on the same QC'd libraries (supplementary table).
#  STEP 4  Main figure (6 panels) as PDF + 300-dpi PNG.
#  STEP 5  numbers_for_text.txt: every number the Results/Methods need.
#
# Sample names: C20-01T / L20-01B -> F1 ; CCC13-01T / LLL13-01B -> F3
#               C... = SAT, L... = LAT, number = family, T/B = tissue label
# Positive log2FoldChange = higher in SAT.
#
# Needs: DESeq2, clusterProfiler, org.Dr.eg.db, ggplot2, patchwork
# Optional: openxlsx (Excel workbook of all results)
# =====================================================================
~/Desktop/Projects/Haploidselectionproject/rnaseq_sara_alice/teste
# ---------------- SETTINGS: edit, then run the whole script -----------
# setwd("~/path/to/your/rnaseq/folder")
testes_file <- "salmon.merged.gene_counts_teste.tsv"     # your ORIGINAL testes file
brain_file  <- "salmon.merged.gene_counts_brain.tsv"     # your ORIGINAL brain file
min_reads   <- 1e6        # libraries below this are treated as failed
padj_cut    <- 0.05
fig_prefix  <- "Fig_transcriptome"
col_sat     <- "#B2182B"  # higher in SAT
col_lat     <- "#2166AC"  # higher in LAT
# ----------------------------------------------------------------------

for (p in c("DESeq2", "clusterProfiler", "org.Dr.eg.db", "ggplot2", "patchwork")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Please install package: ", p)
}
suppressPackageStartupMessages({
  library(DESeq2); library(clusterProfiler); library(org.Dr.eg.db)
  library(ggplot2); library(patchwork)
})

notes <- character(0)
note  <- function(...) { s <- sprintf(...); notes <<- c(notes, s); cat(s, "\n") }

# =====================================================================
# Helpers: reading and parsing
# =====================================================================
read_counts <- function(f) {
  if (!file.exists(f)) stop("Counts file not found: ", f)
  sep <- if (grepl("\\.tsv$|\\.txt$", f)) "\t" else ","
  x <- read.table(f, header = TRUE, sep = sep, check.names = FALSE,
                  quote = "\"", comment.char = "")
  ids <- sub("\\..*$", "", x[[1]])
  gn  <- if ("gene_name" %in% names(x)) as.character(x$gene_name) else ids
  num <- x[, sapply(x, is.numeric), drop = FALSE]
  m <- as.matrix(round(num)); rownames(m) <- ids
  list(cts = m, names = setNames(gn, ids))
}

parse_samples <- function(nm) {
  hit <- regexpr("(?<![A-Za-z])(C{1,3}|L{1,3})(\\d+)", nm, perl = TRUE)
  tok <- rep(NA_character_, length(nm)); tok[hit > 0] <- regmatches(nm, hit)
  pre <- sub("\\d+$", "", tok)
  data.frame(sample     = nm,
             generation = ifelse(is.na(tok), NA, paste0("F", nchar(pre))),
             treatment  = ifelse(substr(pre, 1, 1) == "C", "SAT", "LAT"),
             family     = paste0("fam", sub("^[CL]+", "", tok)),
             stringsAsFactors = FALSE)
}

# =====================================================================
# STEP 1: library QC
# =====================================================================
brain_markers  <- c("snap25a", "syn1", "elavl3", "gad2", "slc17a7a", "stx1b", "mbpa", "plp1b")
testis_markers <- c("ddx4", "piwil1", "piwil2", "sycp1", "sycp2", "sycp3", "tdrd1", "hormad1")

qc_library <- function(rc, file_tissue) {
  cts <- rc$cts; gnm <- rc$names
  reads <- colSums(cts)
  cpm <- t(t(cts) / pmax(reads, 1)) * 1e6
  sc  <- function(g) colMeans(log2(cpm[gnm[rownames(cpm)] %in% g, , drop = FALSE] + 1))
  bs <- sc(brain_markers); ts <- sc(testis_markers)
  looks <- ifelse(bs > ts, "brain", "testes")
  info <- parse_samples(colnames(cts))
  reason <- ifelse(reads < min_reads, "fewer than 1 million reads",
                   ifelse(looks != file_tissue, "expression profile does not match labelled tissue", ""))
  data.frame(info, tissue_label = file_tissue, reads = reads,
             brain_score = round(bs, 2), testis_score = round(ts, 2),
             profile = looks, excluded = reason != "", reason = reason,
             stringsAsFactors = FALSE, row.names = NULL)
}

cat("\n================ STEP 1: library QC ================\n")
files <- c(testes = testes_file, brain = brain_file)
rcs <- lapply(files, read_counts)
gnames <- rcs$testes$names
gnames <- c(gnames, rcs$brain$names[setdiff(names(rcs$brain$names), names(gnames))])
qc <- do.call(rbind, lapply(names(files), function(t) qc_library(rcs[[t]], t)))
write.csv(qc, "SuppTable_library_QC.csv", row.names = FALSE)

note("Libraries in counts files: %d (testes %d, brain %d)",
     nrow(qc), sum(qc$tissue_label == "testes"), sum(qc$tissue_label == "brain"))
note("  F1 libraries: %d; F3 libraries: %d", sum(qc$generation == "F1", na.rm = TRUE),
     sum(qc$generation == "F3", na.rm = TRUE))
ex <- qc[qc$excluded, ]
note("Excluded libraries: %d (tissue mismatch %d; fewer than 1 million reads %d)",
     nrow(ex), sum(grepl("match", ex$reason)), sum(grepl("million", ex$reason)))
note("  Excluded by generation: F1 %d, F3 %d",
     sum(ex$generation == "F1", na.rm = TRUE), sum(ex$generation == "F3", na.rm = TRUE))
cat("\nExcluded libraries:\n"); print(ex[, c("sample", "tissue_label", "reads",
                                             "brain_score", "testis_score", "reason")], row.names = FALSE)
kept <- qc[!qc$excluded & !is.na(qc$generation), ]
note("Libraries kept: %d (testes %d, brain %d)", nrow(kept),
     sum(kept$tissue_label == "testes"), sum(kept$tissue_label == "brain"))
cat("\nFish kept per family x treatment:\n")
print(with(kept, table(paste(tissue_label, generation, family), treatment)))

# =====================================================================
# STEP 2: family-level differential expression
# =====================================================================
gene_filter <- function(dds) dds[rowSums(counts(dds) >= 10) >= ncol(dds) / 2, ]

run_family_level <- function(cts, info, tissue, gen) {
  label <- paste(tissue, gen)
  cat("\n-----------------------------------------------------\n ", toupper(label),
      "\n-----------------------------------------------------\n")
  grp <- paste(info$family, info$treatment, sep = "_")
  pb  <- t(rowsum(t(cts), grp))
  cd  <- unique(info[, c("family", "treatment")])
  rownames(cd) <- paste(cd$family, cd$treatment, sep = "_")
  cd  <- cd[colnames(pb), ]
  cd$family    <- factor(cd$family)
  cd$treatment <- relevel(factor(cd$treatment), ref = "LAT")
  dds <- DESeqDataSetFromMatrix(pb, cd, ~ family + treatment)
  dds <- DESeq(gene_filter(dds), quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("treatment", "SAT", "LAT")))
  res <- res[order(res$padj), ]
  res$gene_name <- gnames[rownames(res)]
  out <- paste0("familylevel_", tissue, "_", gen)
  write.csv(res, paste0(out, "_DE.csv"))
  
  sig  <- rownames(res)[which(res$padj < padj_cut)]
  n_up <- sum(res[sig, "log2FoldChange"] > 0)
  nc   <- counts(dds, normalized = TRUE)
  fams <- levels(cd$family)
  lfc  <- sapply(fams, function(f) log2((nc[, paste0(f, "_SAT")] + 1) / (nc[, paste0(f, "_LAT")] + 1)))
  colnames(lfc) <- paste("Family", sub("fam", "", fams))
  conc <- if (length(sig)) mean(apply(sign(lfc[sig, , drop = FALSE]), 1,
                                      function(s) length(unique(s)) == 1)) else NA
  note("%s family-level: %d DE genes (higher in SAT %d, higher in LAT %d); concordant in all %d families: %s",
       label, length(sig), n_up, length(sig) - n_up, length(fams),
       if (is.na(conc)) "n/a" else sprintf("%d (%.0f%%)", round(conc * length(sig)), 100 * conc))
  
  universe <- rownames(res)
  go_one <- function(genes, lab) {
    if (length(genes) < 10) { note("  %s GO, %s: fewer than 10 genes, not tested", label, lab); return(NULL) }
    tab <- as.data.frame(enrichGO(genes, universe = universe, OrgDb = org.Dr.eg.db,
                                  keyType = "ENSEMBL", ont = "BP",
                                  pAdjustMethod = "BH", qvalueCutoff = 0.05))
    write.csv(tab, paste0(out, "_GO_", gsub(" ", "_", lab), ".csv"), row.names = FALSE)
    note("  %s GO, %s: %d terms%s", label, lab, nrow(tab),
         if (nrow(tab)) paste0("; top: ", paste(sprintf("%s (%d genes, padj %.1e)",
                                                        head(tab$Description, 3), head(tab$Count, 3), head(tab$p.adjust, 3)), collapse = "; ")) else "")
  }
  go_one(sig[res[sig, "log2FoldChange"] > 0], "higher in SAT")
  go_one(sig[res[sig, "log2FoldChange"] < 0], "higher in LAT")
  list(res = res, lfc = lfc)
}

# =====================================================================
# STEP 3: fish-level models (same QC'd libraries) for the supplementary table
# =====================================================================
run_fish_level <- function(cts, info, design) {
  cd <- data.frame(family = factor(info$family),
                   treatment = relevel(factor(info$treatment), ref = "LAT"),
                   row.names = info$sample)
  dds <- DESeqDataSetFromMatrix(cts, cd, design)
  dds <- DESeq(gene_filter(dds), quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = c("treatment", "SAT", "LAT")))
  s <- !is.na(r$padj) & r$padj < padj_cut
  r$gene_name <- gnames[rownames(r)]
  list(res = r, n = sum(s), up = sum(s & r$log2FoldChange > 0), down = sum(s & r$log2FoldChange < 0))
}

cat("\n================ STEP 2-3: differential expression ================\n")
results <- list(); fish <- list(); supp_rows <- list()
for (tissue in names(files)) {
  cts_all <- rcs[[tissue]]$cts
  for (gen in c("F1", "F3")) {
    inf <- kept[kept$tissue_label == tissue & kept$generation == gen, ]
    if (!nrow(inf)) next
    cts <- cts_all[, inf$sample, drop = FALSE]
    key <- paste(tissue, gen)
    results[[key]] <- run_family_level(cts, inf, tissue, gen)
    f0 <- run_fish_level(cts, inf, ~ treatment)
    f1 <- run_fish_level(cts, inf, ~ family + treatment)
    fish[[paste(key, "fish ~treatment")]] <- f0$res
    fish[[paste(key, "fish ~family+treatment")]] <- f1$res
    fl <- results[[key]]$res; sfl <- !is.na(fl$padj) & fl$padj < padj_cut
    fmt <- function(n, u, d) sprintf("%d (%d / %d)", n, u, d)
    supp_rows[[key]] <- data.frame(
      Tissue = tools::toTitleCase(tissue), Generation = gen,
      Fish = nrow(inf), check.names = FALSE,
      `Fish-level, ~ treatment` = fmt(f0$n, f0$up, f0$down),
      `Fish-level, ~ family + treatment` = fmt(f1$n, f1$up, f1$down),
      `Family-level counts, ~ family + treatment` =
        fmt(sum(sfl), sum(sfl & fl$log2FoldChange > 0), sum(sfl & fl$log2FoldChange < 0)))
  }
}
supp <- do.call(rbind, supp_rows)
write.csv(supp, "SuppTable_DE_models.csv", row.names = FALSE)
cat("\nSupplementary table (DE genes: total (higher in SAT / higher in LAT)):\n")
print(supp, row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  add <- function(nm, df) { sh <- substr(gsub("[^A-Za-z0-9 ]", " ", nm), 1, 31)
  openxlsx::addWorksheet(wb, sh); openxlsx::writeData(wb, sh, df, rowNames = TRUE) }
  add("Library QC", qc)
  for (k in names(results)) add(paste(k, "family-level"), results[[k]]$res)
  for (k in names(fish)) add(k, fish[[k]])
  openxlsx::saveWorkbook(wb, "SuppData_RNAseq_all_results.xlsx", overwrite = TRUE)
  cat("Saved SuppData_RNAseq_all_results.xlsx\n")
}

# =====================================================================
# STEP 4: figure
# =====================================================================
cat("\n================ STEP 4: figure ================\n")
base_theme <- theme_classic(base_size = 7) +
  theme(plot.title = element_text(size = 8, face = "bold"),
        plot.subtitle = element_text(size = 7, colour = "grey30"),
        legend.key.size = unit(3, "mm"), legend.title = element_text(size = 6.5),
        legend.text = element_text(size = 6))

heat_panel <- function(r, title) {
  sig <- intersect(rownames(r$res)[which(r$res$padj < padj_cut)], rownames(r$lfc))
  if (!length(sig)) return(ggplot() + annotate("text", 0, 0, label = "No DE genes", size = 3) +
                             theme_void() + labs(title = title))
  m <- r$lfc[sig, , drop = FALSE]
  conc <- mean(apply(sign(m), 1, function(s) length(unique(s)) == 1))
  df <- data.frame(gene = rep(rownames(m), ncol(m)), family = rep(colnames(m), each = nrow(m)),
                   lfc = as.vector(m))
  df$gene <- factor(df$gene, levels = sig[order(rowMeans(m))])
  df$lfc_c <- pmax(pmin(df$lfc, 2), -2)
  ggplot(df, aes(family, gene, fill = lfc_c)) + geom_tile() +
    scale_fill_gradient2(low = col_lat, mid = "white", high = col_sat, midpoint = 0,
                         limits = c(-2, 2), breaks = -2:2, name = "log2(SAT/LAT)") +
    scale_x_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = sprintf("%d DE genes (padj < 0.05)", length(sig)), title = title,
         subtitle = sprintf("%.0f%% change in the same direction in all %d families", 100 * conc, ncol(m))) +
    base_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line = element_blank(),
          axis.text.x = element_text(size = 6.5, colour = "black"), legend.position = "bottom")
}

forest_theme <- theme_bw(base_size = 7) +
  theme(plot.title = element_text(size = 8, face = "bold"),
        axis.text.y = element_text(face = "italic", colour = "black", size = 6.5),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 6.5),
        strip.background = element_rect(fill = "grey92", colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "bottom", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6))

forest_plot <- function(fd, title) {
  ggplot(fd, aes(lfc, label)) +
    geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
    geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4, colour = "grey25") +
    geom_point(aes(shape = sig_lab), size = 1.7, fill = "white", colour = "grey10") +
    scale_shape_manual(values = c("padj < 0.05" = 16, "not significant" = 21, "median and IQR" = 18),
                       name = NULL) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    labs(x = "log2 fold change (SAT/LAT)", y = NULL, title = title) + forest_theme
}

forest_rows <- function(x, group) {
  if (!nrow(x)) return(NULL)
  data.frame(group = group, label = make.unique(x$gene_name, sep = " "), lfc = x$log2FoldChange,
             lo = x$log2FoldChange - 1.96 * x$lfcSE, hi = x$log2FoldChange + 1.96 * x$lfcSE,
             sig_lab = ifelse(!is.na(x$padj) & x$padj < padj_cut, "padj < 0.05", "not significant"))
}

scatter_panel <- function(r1, r3, title) {
  sig <- rownames(r1$res)[which(r1$res$padj < padj_cut)]
  g   <- intersect(sig, rownames(r3$res))
  df  <- data.frame(x = r1$res[g, "log2FoldChange"], y = r3$res[g, "log2FoldChange"],
                    cls = ifelse(!is.na(r3$res[g, "padj"]) & r3$res[g, "padj"] < padj_cut,
                                 "DE in F3", "not DE in F3"))
  same  <- mean(sign(df$x) == sign(df$y))
  rho   <- suppressWarnings(cor(df$x, df$y, method = "spearman"))
  slope <- unname(coef(lm(y ~ x, data = df))[2])
  note("%s: %d F1 DE genes tested in F3; same direction %.0f%%; Spearman rho %.2f; slope %.2f; also DE in F3: %d",
       title, nrow(df), 100 * same, rho, slope, sum(df$cls == "DE in F3"))
  ggplot(df, aes(x, y)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
    geom_point(aes(colour = cls), size = 0.8, alpha = 0.7) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.4) +
    scale_colour_manual(values = c("DE in F3" = col_sat, "not DE in F3" = "grey45"), name = NULL) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.15, size = 2.2,
             label = sprintf("n = %d genes\nsame direction: %.0f%%\nSpearman rho = %.2f\nslope = %.2f",
                             nrow(df), 100 * same, rho, slope)) +
    labs(x = "F1 log2 fold change (SAT/LAT)", y = "F3 log2 fold change (SAT/LAT)", title = title) +
    base_theme + theme(legend.position = "bottom")
}

pA <- heat_panel(results[["testes F1"]], "Testes, F1")
pC <- heat_panel(results[["brain F1"]],  "Brain, F1")

markers <- list(
  "Germ cells"    = c("ddx4", "piwil1", "piwil2", "dazl", "sycp1", "sycp3", "dmc1", "spo11",
                      "tdrd7a", "tekt1", "odf3b", "nanos2"),
  "Sertoli cells" = c("amh", "gsdf", "sox9a", "dmrt1"),
  "Leydig cells"  = c("star", "hsd3b1", "insl3", "cyp11c1"),
  "Smooth muscle" = c("acta2", "myh11a", "tagln", "cnn1b"),
  "Erythrocytes"  = c("hbaa2", "hbba1", "hbba2", "alas2"))
rt  <- results[["testes F1"]]$res
fdB <- do.call(rbind, lapply(names(markers), function(g)
  forest_rows(rt[rt$gene_name %in% markers[[g]], , drop = FALSE], g)))
fdB$group <- factor(fdB$group, levels = names(markers))
fdB <- fdB[order(fdB$group, fdB$lfc), ]
fdB$label <- factor(fdB$label, levels = unique(fdB$label))
pB <- forest_plot(fdB, "Testis cell-type markers, F1")
for (g in names(markers)) {
  x <- fdB[fdB$group == g, ]
  note("Testes F1 %s: %d markers, %d significant; log2FC range %.2f to %.2f", g, nrow(x),
       sum(x$sig_lab == "padj < 0.05"), min(x$lfc), max(x$lfc))
}

rb  <- results[["brain F1"]]$res
mt  <- rb[grepl("^mt-(nd|co|cyb|atp)", rb$gene_name), , drop = FALSE]
nuc <- rb[grepl("^(nduf|sdh[abcd]|uqc|cox[4-8]|atp5)", rb$gene_name), , drop = FALSE]
fd_mt <- forest_rows(mt, "Mitochondrially\nencoded"); fd_mt <- fd_mt[order(fd_mt$lfc), ]
q <- quantile(nuc$log2FoldChange, c(0.25, 0.5, 0.75), na.rm = TRUE)
fd_nuc <- data.frame(group = "Nuclear\nencoded", label = sprintf("all OXPHOS genes (n = %d)", nrow(nuc)),
                     lfc = q[[2]], lo = q[[1]], hi = q[[3]], sig_lab = "median and IQR")
fdD <- rbind(fd_mt, fd_nuc)
fdD$group <- factor(fdD$group, levels = c("Mitochondrially\nencoded", "Nuclear\nencoded"))
fdD$label <- factor(fdD$label, levels = unique(fdD$label))
pD <- forest_plot(fdD, "Brain oxidative phosphorylation genes, F1")
note("Brain F1 mitochondrially encoded OXPHOS genes: %d, higher in SAT %d, significant %d",
     nrow(mt), sum(mt$log2FoldChange > 0), sum(!is.na(mt$padj) & mt$padj < padj_cut))
note("Brain F1 nuclear OXPHOS genes: n = %d, median log2FC %.2f (IQR %.2f to %.2f), significant %d",
     nrow(nuc), q[[2]], q[[1]], q[[3]], sum(!is.na(nuc$padj) & nuc$padj < padj_cut))

pE <- scatter_panel(results[["testes F1"]], results[["testes F3"]], "Testes: F1 DE genes in F3")
pF <- scatter_panel(results[["brain F1"]],  results[["brain F3"]],  "Brain: F1 DE genes in F3")

fig <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_layout(widths = c(1, 1.45), heights = c(1.35, 1, 0.85)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10),
        text = element_text(face = "bold"),
        axis.text = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        legend.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"))
ggsave(paste0(fig_prefix, ".pdf"), fig, width = 180, height = 255, units = "mm")
ggsave(paste0(fig_prefix, ".png"), fig, width = 180, height = 255, units = "mm", dpi = 300)
cat("Saved", paste0(fig_prefix, ".pdf"), "and", paste0(fig_prefix, ".png"), "\n")

# =====================================================================
# STEP 5: numbers for the text
# =====================================================================
writeLines(c("NUMBERS FOR THE TEXT (generated by haploid_rnaseq_full_analysis.R)",
             format(Sys.time()), "", notes, "", "Supplementary table:",
             capture.output(print(supp, row.names = FALSE)), "",
             "Excluded libraries:",
             capture.output(print(ex[, c("sample", "tissue_label", "reads", "brain_score",
                                         "testis_score", "reason")], row.names = FALSE)),
             "", capture.output(sessionInfo())), "numbers_for_text.txt")
cat("\nSaved numbers_for_text.txt  refer in text\n")



# ---- Supplementary Fig. 4: PCA of retained libraries (top 500 most variable genes) ----
pca_panel <- function(tissue, gen, title) {
  inf <- kept[kept$tissue_label == tissue & kept$generation == gen, ]
  cts <- rcs[[tissue]]$cts[, inf$sample]
  cts <- cts[rowSums(cts >= 10) >= ncol(cts) / 2, ]
  dd  <- DESeqDataSetFromMatrix(cts, data.frame(row.names = inf$sample, x = rep(1, nrow(inf))), ~ 1)
  v   <- assay(vst(dd, blind = TRUE))
  top <- head(order(apply(v, 1, var), decreasing = TRUE), 500)
  pc  <- prcomp(t(v[top, ]))
  ve  <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
  df  <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], treatment = inf$treatment,
                    family = sub("fam", "", inf$family))
  note("PCA %s %s: PC1 %d%%, PC2 %d%%", tissue, gen, ve[1], ve[2])
  ggplot(df, aes(PC1, PC2, colour = treatment, shape = family)) +
    stat_ellipse(aes(group = treatment), linewidth = 0.3) +
    geom_point(size = 1.8) +
    scale_colour_manual(values = c(SAT = col_sat, LAT = col_lat)) +
    labs(x = sprintf("PC1: %d%% variance", ve[1]), y = sprintf("PC2: %d%% variance", ve[2]),
         title = title, colour = NULL, shape = "Family") + base_theme
}
sfig4 <- (pca_panel("testes", "F1", "Testes, F1") | pca_panel("brain", "F1", "Brain, F1")) /
  (pca_panel("testes", "F3", "Testes, F3") | pca_panel("brain", "F3", "Brain, F3")) +
  
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10),
        text = element_text(face = "bold"),
        axis.text = element_text(face = "bold"),
        legend.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"))  
ggsave("SuppFig4_PCA.pdf", sfig4, width = 180, height = 150, units = "mm")
ggsave("SuppFig4_PCA.png", sfig4, width = 180, height = 150, units = "mm", dpi = 300)


# now to update Fig. X with high impact variant genes to DE genes- update using the above results

# =====================================================================
# Supplementary figure: genes carrying nominal high-impact variants that are
# also differentially expressed (family-level, QC'd data, as in Fig. 4)
#
# Run AFTER haploid_rnaseq_full_analysis.R, in the same folder
# (needs its familylevel_<tissue>_<gen>_DE.csv outputs).
# =====================================================================

# ---------------- SETTINGS -------------------------------------------
variant_lists <- c(F1 = "genes_362_F1SvF1L_CC_HIGH_p0.05.txt",   # one gene per line
                   F3 = "genes_362_F3SvF3L_CC_HIGH_p0.05.txt")   # Ensembl IDs or gene names
padj_cut   <- 0.05
out_prefix <- "SuppFig_variant_genes_expression"
col_sat    <- "#B2182B"; col_lat <- "#2166AC"
# ----------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))

de <- list()
for (t in c("testes", "brain")) for (g in c("F1", "F3")) {
  f <- sprintf("familylevel_%s_%s_DE.csv", t, g)
  if (!file.exists(f)) stop("Missing ", f, ": run haploid_rnaseq_full_analysis.R first")
  x <- read.csv(f, row.names = 1); x$gene_id <- rownames(x)
  de[[paste(t, g)]] <- x
}
all_names <- unique(do.call(rbind, lapply(de, `[`, c("gene_id", "gene_name"))))

read_list <- function(f) {
  v   <- readLines(f)
  ids <- unique(unlist(regmatches(v, gregexpr("ENSDARG[0-9]+", v))))
  m   <- ids[ids %in% all_names$gene_id]
  cat(sprintf("%s: %d genes listed, %d found in the expression data\n", f, length(ids), length(m)))
  m
}
vars <- lapply(variant_lists, read_list)
# genes with a variant in generation g that are DE (padj < 0.05) in either tissue of the SAME generation
sel <- list()
for (g in names(vars)) {
  ids <- vars[[g]]
  is_de <- vapply(ids, function(id) any(vapply(c("testes", "brain"), function(t) {
    r <- de[[paste(t, g)]]
    id %in% r$gene_id && !is.na(r[id, "padj"]) && r[id, "padj"] < padj_cut
  }, logical(1))), logical(1))
  sel[[g]] <- ids[is_de]
  cat(sprintf("Variant genes from %s also DE in %s (family-level): %d\n", g, g, length(sel[[g]])))
}

rows <- list()
for (g in names(sel)) for (id in sel[[g]]) for (k in names(de)) {
  r <- de[[k]]; t <- sub(" .*", "", k); eg <- sub(".* ", "", k)
  if (!id %in% r$gene_id) next
  rows[[length(rows) + 1]] <- data.frame(
    variant_in = paste(g, "variant"), gene = ifelse(is.na(r[id, "gene_name"]) | r[id, "gene_name"] == "",
                                                    id, r[id, "gene_name"]),
    column = paste0(tools::toTitleCase(t), ", ", eg), lfc = r[id, "log2FoldChange"],
    lo = r[id, "log2FoldChange"] - 1.96 * r[id, "lfcSE"], hi = r[id, "log2FoldChange"] + 1.96 * r[id, "lfcSE"],
    sig = !is.na(r[id, "padj"]) & r[id, "padj"] < padj_cut,
    matched = eg == g)
}
if (!length(rows)) stop("No variant genes are DE in a generation-matched contrast: report this in the text instead of a figure.")
df <- do.call(rbind, rows)
df$column <- factor(df$column, levels = c("Testes, F1", "Testes, F3", "Brain, F1", "Brain, F3"))
ord <- unique(df[order(df$variant_in, -ave(df$lfc, df$gene, FUN = function(z) mean(z))), "gene"])
df$gene <- factor(df$gene, levels = rev(ord))
df$status <- ifelse(df$matched, ifelse(df$sig, "matched, padj < 0.05", "matched, not significant"),
                    "unmatched (context only)")
write.csv(df, paste0(out_prefix, "_data.csv"), row.names = FALSE)

p <- ggplot(df, aes(lfc, gene)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_linerange(aes(xmin = lo, xmax = hi, alpha = matched), linewidth = 0.35, colour = "grey30") +
  geom_point(aes(fill = lfc, shape = status, alpha = matched), size = 2, colour = "grey15", stroke = 0.4) +
  scale_fill_gradient2(low = col_lat, mid = "white", high = col_sat, midpoint = 0,
                       limits = c(-2, 2), oob = scales::squish, name = "log2(SAT/LAT)") +
  scale_shape_manual(values = c("matched, padj < 0.05" = 21, "matched, not significant" = 22,
                                "unmatched (context only)" = 24), name = NULL) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
  facet_grid(variant_in ~ column, scales = "free_y", space = "free_y") +
  labs(x = "log2 fold change (SAT/LAT)", y = NULL) +
  theme_bw(base_size = 7) +
  theme(axis.text.y = element_text(face = "italic", colour = "black"),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text.y = element_text(angle = 0), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(), legend.position = "bottom",
        legend.key.size = unit(3, "mm"))
h <- max(60, 25 + 4 * length(levels(df$gene)))
ggsave(paste0(out_prefix, ".pdf"), p, width = 180, height = h, units = "mm")
ggsave(paste0(out_prefix, ".png"), p, width = 180, height = h, units = "mm", dpi = 300)
cat(sprintf("Saved %s.pdf/.png: %d genes (F1 variants %d, F3 variants %d)\n",
            out_prefix, length(levels(df$gene)), length(sel$F1), length(sel$F3)))




for (g in c("F1", "F3")) {
  univ <- unique(c(de[[paste("testes", g)]]$gene_id, de[[paste("brain", g)]]$gene_id))
  is_de <- univ %in% unique(c(
    with(de[[paste("testes", g)]], gene_id[!is.na(padj) & padj < padj_cut]),
    with(de[[paste("brain",  g)]], gene_id[!is.na(padj) & padj < padj_cut])))
  is_var <- univ %in% vars[[g]]
  ft <- fisher.test(table(is_var, is_de))
  cat(sprintf("%s: %d of %d variant genes DE (expected %.1f); odds ratio %.2f, P = %.2f\n",
              g, sum(is_var & is_de), sum(is_var), sum(is_var) * mean(is_de), ft$estimate, ft$p.value))
}

# conclusion- not include in manuscript- it is equal to chance

# now lets look and see if these genes are in windows of divergence by looking at FST
# =====================================================================
# Are differentially expressed genes located in the most divergent genomic windows?
#
# Main test   : F3 DE genes (family-level, QC'd) vs F3 SAT-vs-LAT FST windows
# Control     : the same test in F1 (no genome-wide divergence: expected null)
# Length      : logistic model with log(gene length) + length-matched permutation
#
# Inputs (same folder):
#   familylevel_<tissue>_<gen>_DE.csv   from haploid_rnaseq_full_analysis.R
#   vcftools windowed FST files          (CHROM BIN_START BIN_END N_VARIANTS WEIGHTED_FST MEAN_FST)
#   gene coordinates: a gene-only GTF, or a BED/TSV with chrom, start, end, gene_id
#     Make a gene-only GTF from the Ensembl GTF in Terminal (Mac or HPC):
#       gunzip -c Danio_rerio.GRCz11.107.gtf.gz | awk -F'\t' '$3=="gene"' > GRCz11_107_genes.gtf
# =====================================================================
setwd("~/Desktop/Projects/Haploidselectionproject/F0F3_R_Analysis/fst_tajd")

# =====================================================================
# Are differentially expressed genes located in the most divergent genomic windows?
#
# Main test   : F3 DE genes (family-level, QC'd) vs F3 SAT-vs-LAT FST windows
# Control     : the same test in F1 (no genome-wide divergence: expected null)
# Length      : logistic model with log(gene length) + length-matched permutation
#
# Inputs (same folder):
#   familylevel_<tissue>_<gen>_DE.csv   from haploid_rnaseq_full_analysis.R
#   vcftools windowed FST files          (CHROM BIN_START BIN_END N_VARIANTS WEIGHTED_FST MEAN_FST)
#   gene coordinates: a gene-only GTF, or a BED/TSV with chrom, start, end, gene_id
#     Make a gene-only GTF from the Ensembl GTF in Terminal (Mac or HPC):
#       gunzip -c Danio_rerio.GRCz11.107.gtf.gz | awk -F'\t' '$3=="gene"' > GRCz11_107_genes.gtf
# =====================================================================

# ---------------- SETTINGS -------------------------------------------
fst_files <- c(F3 = "FST_F3Sv_F3L_362_100kb.windowed.weir.fst",
               F1 = "FST_F1Sv_F1L_362_100kb.windowed.weir.fst")   # F1 = negative control
gene_file <- "GRCz11_107_genes.gtf"
top_frac  <- 0.05          # "top windows" = top 1% by weighted FST (as in the paper); 0.05 as sensitivity
padj_cut  <- 0.05
n_perm    <- 10000
set.seed(1)
# ----------------------------------------------------------------------

# ---- genes ----
if (grepl("\\.gtf$", gene_file)) {
  g <- read.delim(gene_file, header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
  g <- g[g$V3 == "gene", ]
  genes <- data.frame(chrom = as.character(g$V1), start = g$V4, end = g$V5,
                      gene_id = sub('.*gene_id "([^"]+)".*', "\\1", g$V9), stringsAsFactors = FALSE)
} else {
  b <- read.delim(gene_file, header = FALSE, stringsAsFactors = FALSE)
  genes <- data.frame(chrom = as.character(b$V1), start = b$V2, end = b$V3, gene_id = b$V4)
}
genes$gene_id <- sub("\\..*$", "", genes$gene_id)
genes$length  <- genes$end - genes$start + 1
cat(sprintf("Gene coordinates: %d genes\n", nrow(genes)))

# ---- assign each gene its maximum FST over overlapping windows ----
gene_fst <- function(fst_file) {
  w <- read.table(fst_file, header = TRUE, stringsAsFactors = FALSE)
  w$CHROM <- as.character(w$CHROM)
  thr <- quantile(w$WEIGHTED_FST, 1 - top_frac, na.rm = TRUE)
  cat(sprintf("%s: %d windows; top %.0f%% threshold FST = %.3f\n",
              fst_file, nrow(w), 100 * top_frac, thr))
  out <- rep(NA_real_, nrow(genes))
  for (ch in intersect(unique(genes$chrom), unique(w$CHROM))) {
    wi <- w[w$CHROM == ch, ]; wi <- wi[order(wi$BIN_START), ]
    gi <- which(genes$chrom == ch)
    a <- findInterval(genes$start[gi], wi$BIN_START)
    z <- findInterval(genes$end[gi],   wi$BIN_START)
    out[gi] <- mapply(function(i, j, s) {
      if (j < 1) return(NA_real_)
      idx <- max(i, 1):j
      idx <- idx[wi$BIN_END[idx] >= s]
      if (!length(idx)) NA_real_ else max(wi$WEIGHTED_FST[idx], na.rm = TRUE)
    }, a, z, genes$start[gi])
  }
  list(fst = setNames(out, genes$gene_id), thr = thr)
}

# ---- one test: DE genes of tissue x generation vs top-FST windows of that generation ----
run_test <- function(tissue, gen, gf) {
  r <- read.csv(sprintf("familylevel_%s_%s_DE.csv", tissue, gen), row.names = 1)
  d <- data.frame(gene_id = rownames(r), de = !is.na(r$padj) & r$padj < padj_cut)
  d$fst    <- gf$fst[d$gene_id]
  d$length <- genes$length[match(d$gene_id, genes$gene_id)]
  d <- d[!is.na(d$fst) & !is.na(d$length), ]
  d$top <- d$fst >= gf$thr
  
  tab <- table(factor(d$top, c(FALSE, TRUE)), factor(d$de, c(FALSE, TRUE)))
  ft  <- fisher.test(tab)
  obs <- sum(d$top & d$de); expct <- sum(d$de) * mean(d$top)
  
  lm1 <- glm(de ~ top + log(length), family = binomial, data = d)
  co  <- summary(lm1)$coefficients["topTRUE", ]
  
  # length-matched permutation: resample DE sets within gene-length deciles
  d$bin <- cut(log(d$length), quantile(log(d$length), 0:10 / 10), include.lowest = TRUE)
  de_per_bin <- table(d$bin[d$de])
  perm <- replicate(n_perm, {
    s <- unlist(lapply(names(de_per_bin), function(b) {
      pool <- which(d$bin == b); k <- de_per_bin[[b]]
      if (k == 0) integer(0) else pool[sample.int(length(pool), k)] }))
    sum(d$top[s])
  })
  p_perm <- (sum(perm >= obs) + 1) / (n_perm + 1)
  
  # continuous: FST of DE vs non-DE genes
  wt <- wilcox.test(d$fst[d$de], d$fst[!d$de])
  
  data.frame(tissue = tissue, generation = gen, genes_tested = nrow(d), DE_genes = sum(d$de),
             DE_in_top = obs, expected = round(expct, 1),
             fisher_OR = round(unname(ft$estimate), 2), fisher_P = signif(ft$p.value, 2),
             logit_OR_length_adj = round(exp(co[["Estimate"]]), 2), logit_P = signif(co[["Pr(>|z|)"]], 2),
             perm_expected = round(mean(perm), 1), perm_P = signif(p_perm, 2),
             median_FST_DE = round(median(d$fst[d$de]), 4), median_FST_other = round(median(d$fst[!d$de]), 4),
             wilcox_P = signif(wt$p.value, 2))
}

res <- list()
for (gen in names(fst_files)) {
  if (!file.exists(fst_files[[gen]])) { cat("Missing FST file for", gen, "- skipped\n"); next }
  gf <- gene_fst(fst_files[[gen]])
  for (tissue in c("testes", "brain")) res[[paste(tissue, gen)]] <- run_test(tissue, gen, gf)
}
out <- do.call(rbind, res)
rownames(out) <- NULL
print(out)
write.csv(out, sprintf("FST_by_DE_test_top%g.csv", 100 * top_frac), row.names = FALSE)
cat(sprintf("\nSaved FST_by_DE_test_top%g.csv\n", 100 * top_frac))
cat("Main test = testes F3 row. F1 rows are the negative control (no divergence at F1).\n")
cat("Rerun with top_frac <- 0.05 as a sensitivity check.\n")


# jacknife
# =====================================================================
# Extra 1: genome-wide mean FST with a leave-one-chromosome-out jackknife
# =====================================================================
jk_mean <- function(fst_file) {
  w <- read.table(fst_file, header = TRUE); w <- w[!is.na(w$WEIGHTED_FST), ]
  m <- weighted.mean(w$WEIGHTED_FST, w$N_VARIANTS)
  ch <- unique(w$CHROM); n <- length(ch)
  jk <- sapply(ch, function(k) { s <- w[w$CHROM != k, ]; weighted.mean(s$WEIGHTED_FST, s$N_VARIANTS) })
  se <- sqrt((n - 1) / n * sum((jk - mean(jk))^2))
  data.frame(file = fst_file, windows = nrow(w), mean_FST = signif(m, 3),
             lower95 = signif(m - 1.96 * se, 3), upper95 = signif(m + 1.96 * se, 3))
}
mean_fst <- do.call(rbind, lapply(fst_files[file.exists(fst_files)], jk_mean))
print(mean_fst); write.csv(mean_fst, "mean_FST_jackknife.csv", row.names = FALSE)

# =====================================================================
# Extra 2: robustness of the DE x FST overlap to gene clustering
#   (a) window-level test: does a top window contain >= 1 DE gene more often?
#   (b) leave-one-chromosome-out odds ratios
# =====================================================================
robust_test <- function(tissue, gen) {
  w <- read.table(fst_files[[gen]], header = TRUE, stringsAsFactors = FALSE)
  w$CHROM <- as.character(w$CHROM)
  thr <- quantile(w$WEIGHTED_FST, 1 - top_frac, na.rm = TRUE)
  r <- read.csv(sprintf("familylevel_%s_%s_DE.csv", tissue, gen), row.names = 1)
  tested <- genes[genes$gene_id %in% rownames(r), ]
  tested$de <- with(r[tested$gene_id, ], !is.na(padj) & padj < padj_cut)
  
  # (a) window level
  w$has_tested <- FALSE; w$has_de <- FALSE
  for (ch in unique(w$CHROM)) {
    gi <- tested[tested$chrom == ch, ]; wi <- which(w$CHROM == ch)
    if (!nrow(gi)) next
    for (j in wi) {
      ov <- gi$start <= w$BIN_END[j] & gi$end >= w$BIN_START[j]
      w$has_tested[j] <- any(ov); w$has_de[j] <- any(gi$de[ov])
    }
  }
  ww <- w[w$has_tested, ]; ww$top <- ww$WEIGHTED_FST >= thr
  ft <- fisher.test(table(factor(ww$top, c(FALSE, TRUE)), factor(ww$has_de, c(FALSE, TRUE))))
  cat(sprintf("\n%s %s window-level: %d of %d top windows contain a DE gene vs %.1f%% of other windows; OR %.2f, P = %.2g\n",
              tissue, gen, sum(ww$top & ww$has_de), sum(ww$top),
              100 * mean(ww$has_de[!ww$top]), ft$estimate, ft$p.value))
  
  # (b) leave one chromosome out (gene level)
  gf <- gene_fst(fst_files[[gen]])
  d <- data.frame(gene_id = tested$gene_id, chrom = tested$chrom, de = tested$de,
                  fst = gf$fst[tested$gene_id])
  d <- d[!is.na(d$fst), ]; d$top <- d$fst >= gf$thr
  loo <- sapply(unique(d$chrom), function(k) {
    s <- d[d$chrom != k, ]
    unname(fisher.test(table(factor(s$top, c(FALSE, TRUE)), factor(s$de, c(FALSE, TRUE))))$estimate) })
  cat(sprintf("%s %s leave-one-chromosome-out OR range: %.2f to %.2f (most influential chromosome: %s)\n",
              tissue, gen, min(loo), max(loo),
              names(loo)[which.max(abs(log(loo) - log(median(loo))))]))
}
for (gen in names(fst_files)) if (file.exists(fst_files[[gen]]))
  for (tissue in c("testes", "brain")) robust_test(tissue, gen)


# mean fst figure

library(ggplot2)
mf <- read.csv("mean_FST_jackknife.csv")
mf$generation <- ifelse(grepl("F1Sv", mf$file), "F1", "F3")
p_mean <- ggplot(mf, aes(generation, mean_FST)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_pointrange(aes(ymin = lower95, ymax = upper95), size = 0.4, linewidth = 0.5) +
  labs(x = NULL, y = "Mean weighted FST (SAT vs LAT)", title = "Genome-wide divergence") +
  theme_classic(base_size = 7) + theme(plot.title = element_text(size = 8, face = "bold"))
ggsave("Fig_meanFST_panel.pdf", p_mean, width = 45, height = 55, units = "mm")
ggsave("Fig_meanFST_panel.png", p_mean, width = 45, height = 55, units = "mm", dpi = 300)



# fst and tajima's D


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

# fig.2 main, chromosomal level view fst tajd zoomed in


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
  for (i in seq_len(nrow(out))) for (r in seq_along(rows)) {
    clash <- which(row_of == r & hi > lo[i] & lo < hi[i])
    if (!length(clash)) { row_of[i] <- r; break }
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
      geom_segment(data = lab, aes(x = x, xend = x, y = 0.35, yend = y - 0.3), linewidth = 0.2, colour = "grey40") +
      geom_text(data = lab, aes(x, y, label = text, hjust = hjust), size = 1.9,
                fontface = "bold.italic", vjust = 0)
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

# =====================================================================
# Update Supplementary Data File 1 (genes in top-1% FST windows) with the
# per-treatment Tajima's D. The old 'window_tajD' column came from the pooled run
# (SAT + LAT together) and is replaced by tajD_SAT and tajD_LAT.
# FST windows and genes are unchanged.
#
# Inputs (same folder):
#   Suppl._Data_File_1.genes_in_top1pct_windows_all.csv   (your current file)
#   Taj_F1S_100kbwindow.Tajima.D, Taj_F1L_..., Taj_F3S_..., Taj_F3L_...
# Output:
#   Suppl_Data_File_1_genes_in_top1pct_FST_windows.csv
# =====================================================================

old_file <- "Suppl._Data_File_1.genes_in_top1pct_windows_all.csv"
out_file <- "Suppl_Data_File_1_genes_in_top1pct_FST_windows.csv"

d <- read.csv(old_file, stringsAsFactors = FALSE)
d$CHROM <- as.character(d$CHROM)

read_taj <- function(pop) {
  x <- read.table(sprintf("Taj_%s_100kbwindow.Tajima.D", pop), header = TRUE, stringsAsFactors = FALSE)
  data.frame(CHROM = sub("^chr", "", as.character(x$CHROM)),
             window_start = x$BIN_START + 1,          # vcftools TajimaD bins are 0-based; FST bins start at 1
             TajimaD = ifelse(x$N_SNPS > 0, x$TajimaD, NA))
}

out <- list()
for (gen in c("F1", "F3")) {
  x <- d[d$contrast == gen, ]
  s <- read_taj(paste0(gen, "S")); names(s)[3] <- "tajD_SAT"
  l <- read_taj(paste0(gen, "L")); names(l)[3] <- "tajD_LAT"
  x <- merge(x, s, by = c("CHROM", "window_start"), all.x = TRUE, sort = FALSE)
  x <- merge(x, l, by = c("CHROM", "window_start"), all.x = TRUE, sort = FALSE)
  out[[gen]] <- x
}
d2 <- do.call(rbind, out)

# windows in the top 1% in both generations
key <- paste(d2$CHROM, d2$window_start)
d2$shared_F1_F3 <- key %in% intersect(key[d2$contrast == "F1"], key[d2$contrast == "F3"])

d2 <- d2[order(d2$contrast, as.integer(d2$CHROM), d2$window_start, d2$gene_start), ]
d2 <- d2[, c("contrast", "CHROM", "window_start", "window_end", "window_fst", "tajD_SAT", "tajD_LAT",
             "shared_F1_F3", "gene_id", "gene_name", "gene_biotype", "named", "gene_start", "gene_end",
             "plotted_chr")]
names(d2)[names(d2) == "contrast"]    <- "generation"
names(d2)[names(d2) == "plotted_chr"] <- "shown_in_Fig2"
d2$tajD_SAT <- round(d2$tajD_SAT, 3); d2$tajD_LAT <- round(d2$tajD_LAT, 3)
write.csv(d2, out_file, row.names = FALSE)

# checks
cat(sprintf("Rows: old %d, new %d (should match)\n", nrow(d), nrow(d2)))
cat(sprintf("Rows missing Tajima's D: SAT %d, LAT %d (should be 0 or very few)\n",
            sum(is.na(d2$tajD_SAT)), sum(is.na(d2$tajD_LAT))))
w <- unique(d2[, c("generation", "CHROM", "window_start", "shared_F1_F3")])
cat("Top windows containing genes, per generation:\n"); print(table(w$generation))
cat(sprintf("Windows top-1%% in both generations (with genes): %d\n", sum(w$shared_F1_F3) / 2))
cat("Saved", out_file, "\n")



# =====================================================================
# Supplementary Data File 1: genes in the top-1% FST windows (F1 and F3)
# + Tajima's D for each window, calculated separately in SAT and LAT fish.
#
# Input: the genome-wide gene table you made with the snippet
#        (columns: generation, chrom, window_start, window_end, FST, start, end,
#         gene_id, gene_name, biotype, shared_F1_F3)
#        + Taj_F1S/F1L/F3S/F3L_100kbwindow.Tajima.D
# Output: Supp_Data_File_1_genes_in_top1pct_FST_windows_tajD.csv
# =====================================================================

in_file  <- "Supp_Data_File_1_genes_in_top1pct_FST_windows.csv"
out_file <- "Supp_Data_File_1_genes_in_top1pct_FST_windows_tajD.csv"
fig2_chr <- c("4", "10", "24")       # chromosomes shown in Fig. 2

d <- read.csv(in_file, stringsAsFactors = FALSE)
need <- c("generation", "chrom", "window_start", "window_end", "FST", "start", "end",
          "gene_id", "gene_name", "biotype")
miss <- setdiff(need, names(d))
if (length(miss)) stop("Input file is missing columns: ", paste(miss, collapse = ", "),
                       "\n  Columns found: ", paste(names(d), collapse = ", "))
d$chrom <- as.character(d$chrom)
cat(sprintf("Input: %d gene-window rows\n", nrow(d)))

read_taj <- function(pop, colname) {
  f <- sprintf("Taj_%s_100kbwindow.Tajima.D", pop)
  if (!file.exists(f)) stop("Missing file: ", f)
  x <- read.table(f, header = TRUE, stringsAsFactors = FALSE)
  out <- data.frame(chrom = sub("^chr", "", as.character(x$CHROM)),
                    window_start = x$BIN_START + 1,            # 0-based bins -> match FST windows
                    D = ifelse(x$N_SNPS > 0, round(x$TajimaD, 3), NA))
  names(out)[3] <- colname
  out
}

pieces <- lapply(c("F1", "F3"), function(gen) {
  x <- d[d$generation == gen, ]
  x <- merge(x, read_taj(paste0(gen, "S"), "tajD_SAT"), by = c("chrom", "window_start"), all.x = TRUE)
  x <- merge(x, read_taj(paste0(gen, "L"), "tajD_LAT"), by = c("chrom", "window_start"), all.x = TRUE)
  x
})
d2 <- do.call(rbind, pieces)

# windows in the top 1% in both generations (recomputed so it is always right)
key <- paste(d2$chrom, d2$window_start)
d2$shared_F1_F3 <- key %in% intersect(key[d2$generation == "F1"], key[d2$generation == "F3"])
d2$gene_name[is.na(d2$gene_name) | d2$gene_name == ""] <- d2$gene_id[is.na(d2$gene_name) | d2$gene_name == ""]
d2$shown_in_Fig2 <- d2$chrom %in% fig2_chr

d2 <- d2[order(d2$generation, as.integer(d2$chrom), d2$window_start, d2$start), ]
d2 <- d2[, c("generation", "chrom", "window_start", "window_end", "FST", "tajD_SAT", "tajD_LAT",
             "shared_F1_F3", "gene_id", "gene_name", "biotype", "start", "end", "shown_in_Fig2")]
names(d2)[names(d2) == "start"] <- "gene_start"
names(d2)[names(d2) == "end"]   <- "gene_end"
write.csv(d2, out_file, row.names = FALSE)

# ---- checks ----
cat(sprintf("Output: %d rows (should equal input)\n", nrow(d2)))
cat(sprintf("Rows without Tajima's D: SAT %d, LAT %d\n", sum(is.na(d2$tajD_SAT)), sum(is.na(d2$tajD_LAT))))
w <- unique(d2[, c("generation", "chrom", "window_start", "shared_F1_F3")])
cat("Top-1% windows containing genes:\n"); print(table(w$generation))
sh <- unique(w[w$shared_F1_F3, c("chrom", "window_start")])
cat(sprintf("Shared F1/F3 windows containing genes: %d\n", nrow(sh)))
print(table(sh$chrom))
cat("Saved", out_file, "\n")



