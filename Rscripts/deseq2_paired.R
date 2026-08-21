# Title: linking datasets
# Author: Dr. Alice M. Godden


#!/usr/bin/env Rscript
# =============================================================================
# DESeq2 with the paired split-clutch design
#
# WHY THIS DIFFERS FROM THE PREVIOUS ANALYSIS
#
# Your sample names encode family, and the families are PAIRED across
# treatments:
#
#   F1:  C20/L20   C21/L21   C27/L27   C30/L30       (3 fish each)
#   F3:  CCC13/LLL13  CCC16/LLL16  CCC19/LLL19  CCC20/LLL20   (5 fish each)
#
# C = SAT, L = LAT, and the number is the family. So each number is one clutch
# split between treatments — the same split-clutch design as the genomics.
#
# That means the real unit of replication is 4 FAMILY PAIRS per generation, not
# 12 or 20 independent fish. Fish sharing a prefix are siblings. Treating them
# as independent replicates inflates significance, which is the most likely
# reason 437 genes came out significant in F1 testes with none exceeding
# log2FC 1.5.
#
# Including family in the design fixes that — and because the pairing is real,
# it also REMOVES between-family variation from the error term, which can
# increase power for the treatment effect. You may end up with fewer genes but
# more trustworthy ones, and possibly larger effect sizes among them.
#
# The script fits both models so you can see the difference directly.
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2); library(data.table)
})

OUTDIR <- "deseq2_paired"
dir.create(OUTDIR, showWarnings = FALSE)

# ----- 1. LOAD ---------------------------------------------------------------

load_tissue <- function(counts_file, manifest_file, tissue) {
  cts <- fread(counts_file)
  man <- fread(manifest_file)

  # family = letters+number prefix, stripped to the number so C20 and L20 pair
  man[, family := sub("^[A-Za-z]+", "", sub("-.*$", "", sample))]
  man[, treatment := factor(treatment, levels = c("LAT", "SAT"))]  # LAT = reference
  man[, generation := tolower(generation)]

  # counts matrix: gene_id rownames, drop gene_name
  gene_ids   <- cts$gene_id
  gene_names <- cts$gene_name
  mat <- as.matrix(cts[, -(1:2)])
  rownames(mat) <- gene_ids

  # salmon counts are estimates; DESeqDataSetFromMatrix needs integers
  mat <- round(mat)

  # keep only samples present in both
  common <- intersect(colnames(mat), man$sample)
  dropped <- setdiff(man$sample, colnames(mat))
  if (length(dropped))
    cat("  in manifest but not counts, dropped:", paste(dropped, collapse=", "), "\n")

  mat <- mat[, common, drop = FALSE]
  man <- man[match(common, sample)]

  list(mat = mat, man = man, gene_names = setNames(gene_names, gene_ids),
       tissue = tissue)
}

# ----- 2. FIT, PER GENERATION ------------------------------------------------

run_one <- function(dat, gen) {
  keep <- dat$man$generation == gen
  man  <- dat$man[keep]
  mat  <- dat$mat[, man$sample, drop = FALSE]
  man[, family := factor(family)]

  label <- paste0(dat$tissue, "_", toupper(gen))
  cat("\n=== ", label, " ===\n", sep = "")
  print(table(man$treatment, man$family))
  cat("families:", nlevels(man$family), " samples:", nrow(man), "\n")

  # filter low counts BEFORE fitting: genes with almost no reads cannot be
  # tested and only cost multiple-testing power
  cd <- as.data.frame(man)
  rownames(cd) <- cd$sample

  # --- unpaired (what was done before) ---
  dds_u <- DESeqDataSetFromMatrix(mat, cd, ~ treatment)
  dds_u <- dds_u[rowSums(counts(dds_u) >= 10) >= 8, ]
  dds_u <- DESeq(dds_u, quiet = TRUE)
  res_u <- results(dds_u, contrast = c("treatment","SAT","LAT"))

  # --- paired (family as a blocking factor) ---
  # ~ family + treatment estimates the treatment effect WITHIN family, which
  # is what the split-clutch design actually delivers.
  dds_p <- DESeqDataSetFromMatrix(mat, cd, ~ family + treatment)
  dds_p <- dds_p[rowSums(counts(dds_p) >= 10) >= 8, ]
  dds_p <- DESeq(dds_p, quiet = TRUE)
  res_p <- results(dds_p, contrast = c("treatment","SAT","LAT"))

  cat(sprintf("  unpaired: %d DE (padj<0.05) of %d testable\n",
              sum(res_u$padj < 0.05, na.rm=TRUE), sum(!is.na(res_u$padj))))
  cat(sprintf("  paired:   %d DE (padj<0.05) of %d testable\n",
              sum(res_p$padj < 0.05, na.rm=TRUE), sum(!is.na(res_p$padj))))
  cat(sprintf("  max |log2FC| among paired DE: %.2f\n",
              suppressWarnings(max(abs(res_p$log2FoldChange[which(res_p$padj<0.05)]),
                                   na.rm=TRUE))))

  # export FULL tables — including non-significant and NA-padj rows.
  # The FST integration needs every testable gene as background; a filtered
  # table would inflate the enrichment.
  out <- function(res, tag) {
    d <- as.data.table(as.data.frame(res), keep.rownames = "gene")
    d[, gene_name := dat$gene_names[gene]]
    setcolorder(d, c("gene","gene_name"))
    fwrite(d, file.path(OUTDIR, sprintf("deseq2_%s_%s.csv", label, tag)))
    d
  }
  out(res_u, "unpaired"); out(res_p, "paired")

  saveRDS(dds_p, file.path(OUTDIR, sprintf("dds_%s_paired.rds", label)))
  invisible(list(dds = dds_p, res = res_p, label = label))
}

# ----- 3. RUN ----------------------------------------------------------------

testes <- load_tissue("salmon.merged.gene_counts_teste.csv",
                      "sample_manifest_teste.csv", "testes")
brain  <- load_tissue("salmon.merged.gene_counts_brain.tsv",
                      "sample_manifest_brain.csv", "brain")

res_list <- list(
  run_one(testes, "f1"), run_one(testes, "f3"),
  run_one(brain,  "f1"), run_one(brain,  "f3")
)

# ----- 4. WHAT TO MAKE OF IT -------------------------------------------------

cat("\n", strrep("=", 70), "\n", sep="")
cat("READING THE COMPARISON\n\n")
cat("If the paired model gives FEWER DE genes: the previous counts were\n")
cat("inflated by treating siblings as independent. The paired numbers are the\n")
cat("ones to report, and the Methods should state that family was included as\n")
cat("a blocking factor because the clutch was split between treatments.\n\n")
cat("If it gives MORE: between-family variation was masking the treatment\n")
cat("effect, and the paired design has recovered it. Also good, and worth\n")
cat("saying explicitly — it is a direct benefit of the split-clutch design.\n\n")
cat("Either way, use the *_paired.csv files for the FST integration.\n")
cat("They contain every testable gene, which is what the background needs.\n")
cat(strrep("=", 70), "\n")



# diagnostic
# 1. Is the direction consistent across families?
#    Take the top unpaired DE genes in F3 brain and check each family separately.
dds <- readRDS("deseq2_paired/dds_brain_F3_paired.rds")
vsd <- vst(dds, blind = FALSE)
cd  <- as.data.frame(colData(dds))

top <- head(fread("deseq2_paired/deseq2_brain_F3_unpaired.csv")[order(padj), gene], 20)
for (g in top[1:5]) {
  m <- assay(vsd)[g, ]
  print(tapply(m, list(cd$family, cd$treatment), mean))
  
  

}



dds <- readRDS("deseq2_paired/dds_testes_F1_paired.rds")
vsd <- vst(dds, blind = FALSE); cd <- as.data.frame(colData(dds))
top <- head(fread("deseq2_paired/deseq2_testes_F1_paired.csv")[order(padj), gene], 5)
for (g in top) print(round(tapply(assay(vsd)[g,], list(cd$family, cd$treatment), mean), 3))


# for brain
dds <- readRDS("deseq2_paired/dds_brain_F1_paired.rds")
vsd <- vst(dds, blind=FALSE); cd <- as.data.frame(colData(dds))
top <- head(fread("deseq2_paired/deseq2_brain_F1_paired.csv")[order(padj), gene], 5)
for (g in top) print(round(tapply(assay(vsd)[g,], list(cd$family, cd$treatment), mean), 3))

dds <- dds_p[rowSums(counts(dds_p) >= 10) >= 8, ]



#######
#!/usr/bin/env Rscript
# =============================================================================
# Figure 6 — heatmaps and GO enrichment from the paired DESeq2 fits
#
# Run AFTER deseq2_paired.R has finished with the tightened count filter.
# Reads the dds_*_paired.rds objects it wrote.
#
# WHAT CHANGES FROM THE PREVIOUS FIGURE 6
#   - heatmaps instead of volcano plots
#   - both generations use padj < 0.05 for GO (the old F1 code used padj < 1,
#     which is not a significance filter and kept nearly every upregulated gene)
#   - GO universe is the expressed genes, not the whole genome
#   - F3 will likely have too few DE genes for GO; the script says so rather
#     than producing an empty or misleading plot
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(pheatmap)
  library(RColorBrewer); library(ggplot2)
  library(clusterProfiler); library(org.Dr.eg.db)
})

INDIR  <- "deseq2_paired"
OUTDIR <- "figure6"
dir.create(OUTDIR, showWarnings = FALSE)

PADJ    <- 0.05
N_HEAT  <- 50          # genes shown per heatmap
PAL     <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
TRT_COL <- c(SAT = "#C44E52", LAT = "#4C72B0")

CONTRASTS <- c("testes_F1", "testes_F3", "brain_F1", "brain_F3")

# =============================================================================
# 1. HEATMAPS
# =============================================================================
# Row z-scoring is what makes these readable: without it a few highly expressed
# genes set the colour scale and the rest is flat. The scale is FIXED at -2.5
# to 2.5 across all panels so they can be compared with each other — otherwise
# each heatmap gets its own scale and cross-panel comparison is meaningless.

make_heatmap <- function(label) {
  f <- file.path(INDIR, sprintf("dds_%s_paired.rds", label))
  if (!file.exists(f)) { cat("missing:", f, "\n"); return(NULL) }
  
  dds <- readRDS(f)
  res <- fread(file.path(INDIR, sprintf("deseq2_%s_paired.csv", label)))
  sig <- res[!is.na(padj) & padj < PADJ][order(padj)]
  
  if (nrow(sig) < 5) {
    cat(sprintf("%s: only %d DE genes — no heatmap\n", label, nrow(sig)))
    return(nrow(sig))
  }
  
  vsd <- vst(dds, blind = FALSE)     # blind=FALSE uses the design; correct when
  # visualising an effect you modelled
  cd  <- as.data.frame(colData(dds))
  
  top <- head(sig$gene, N_HEAT)
  m   <- assay(vsd)[rownames(vsd) %in% top, , drop = FALSE]
  m   <- t(scale(t(m)))               # row z-score
  m[is.na(m)] <- 0
  
  # label rows with gene symbols where available
  nm <- res[match(rownames(m), gene), gene_name]
  rownames(m) <- ifelse(is.na(nm) | nm == "", rownames(m), nm)
  
  ann <- data.frame(Treatment = cd$treatment, Family = factor(cd$family),
                    row.names = rownames(cd))
  
  pheatmap(m, color = PAL, breaks = seq(-2.5, 2.5, length.out = 101),
           annotation_col = ann,
           annotation_colors = list(Treatment = TRT_COL),
           show_rownames = TRUE, show_colnames = FALSE,
           fontsize_row = 6, border_color = NA,
           main = sprintf("%s — top %d DE genes", label, nrow(m)),
           filename = file.path(OUTDIR, sprintf("Fig6_heatmap_%s.pdf", label)),
           width = 6, height = 7)
  
  cat(sprintf("%s: heatmap of %d genes (of %d DE)\n", label, nrow(m), nrow(sig)))
  nrow(sig)
}

cat("=== heatmaps ===\n")
n_de <- sapply(CONTRASTS, make_heatmap)

# =============================================================================
# 2. SAMPLE CORRELATION — worth having as a supplementary panel
# =============================================================================
# Shows whether treatments separate at all, and whether families cluster. Given
# that family turned out to dominate at F3, this panel makes the point visually.

for (label in CONTRASTS) {
  f <- file.path(INDIR, sprintf("dds_%s_paired.rds", label))
  if (!file.exists(f)) next
  dds <- readRDS(f); vsd <- vst(dds, blind = FALSE)
  cd  <- as.data.frame(colData(dds))
  d   <- cor(assay(vsd), method = "spearman")
  ann <- data.frame(Treatment = cd$treatment, Family = factor(cd$family),
                    row.names = rownames(cd))
  pheatmap(d, color = colorRampPalette(brewer.pal(9, "Blues"))(100),
           annotation_col = ann, annotation_row = ann,
           annotation_colors = list(Treatment = TRT_COL),
           show_rownames = FALSE, show_colnames = FALSE, border_color = NA,
           main = paste("Sample correlation —", label),
           filename = file.path(OUTDIR, sprintf("SuppFig_corr_%s.pdf", label)),
           width = 5.5, height = 5)
}

# =============================================================================
# 3. GO ENRICHMENT
# =============================================================================
# Two things fixed relative to the previous version:
#   - padj < 0.05 for BOTH generations (the old F1 code used padj < 1)
#   - universe = expressed genes, not all annotated genes. Using the whole
#     genome as background inflates enrichment, because genes that were never
#     expressed could never have been DE.
#
# Also runs up- and down-regulated genes separately. Mixing directions can
# cancel out coherent signals — a pathway with half its genes up and half down
# looks unenriched when pooled.

run_go <- function(label, direction = c("up","down","all")) {
  direction <- match.arg(direction)
  res <- fread(file.path(INDIR, sprintf("deseq2_%s_paired.csv", label)))
  res <- res[!is.na(padj)]
  
  sig <- switch(direction,
                up   = res[padj < PADJ & log2FoldChange > 0],
                down = res[padj < PADJ & log2FoldChange < 0],
                all  = res[padj < PADJ])
  
  if (nrow(sig) < 15) {
    cat(sprintf("%s (%s): %d DE genes — too few for GO, skipping\n",
                label, direction, nrow(sig)))
    return(NULL)
  }
  
  g <- suppressMessages(bitr(sig$gene, "ENSEMBL", "ENTREZID", org.Dr.eg.db))
  u <- suppressMessages(bitr(res$gene, "ENSEMBL", "ENTREZID", org.Dr.eg.db))
  
  ego <- enrichGO(gene = unique(g$ENTREZID), OrgDb = org.Dr.eg.db,
                  keyType = "ENTREZID", ont = "BP",
                  pAdjustMethod = "BH", pvalueCutoff = 0.05,
                  qvalueCutoff = 0.05, readable = TRUE,
                  universe = unique(u$ENTREZID))
  
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    cat(sprintf("%s (%s): no enriched terms\n", label, direction))
    return(NULL)
  }
  
  d <- as.data.frame(ego)
  fwrite(d, file.path(OUTDIR, sprintf("GO_%s_%s.csv", label, direction)))
  
  p <- dotplot(ego, showCategory = 15) +
    scale_color_viridis_c(option = "mako") +
    labs(x = "Gene ratio",
         title = sprintf("%s — %sregulated in SAT", label,
                         ifelse(direction=="all", "DE genes, ", direction))) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 9),
          plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(file.path(OUTDIR, sprintf("Fig6_GO_%s_%s.pdf", label, direction)),
         p, height = 6, width = 7.5)
  
  cat(sprintf("%s (%s): %d genes -> %d enriched terms\n",
              label, direction, nrow(sig), nrow(d)))
  
  # REPORT THE COUNTS BEHIND EACH TERM. A GO term driven by three genes is not
  # the same as one driven by forty, and the paper should say which.
  print(head(d[, c("Description","GeneRatio","p.adjust","Count")], 5))
  invisible(d)
}

cat("\n=== GO enrichment ===\n")
for (label in CONTRASTS) {
  cat("\n--", label, "--\n")
  run_go(label, "up"); run_go(label, "down")
}

# =============================================================================
# 4. NOTE ON THE DIRECTION CONVENTION
# =============================================================================

cat("\n", strrep("=", 70), "\n", sep = "")
cat("DIRECTION: deseq2_paired.R contrasts SAT vs LAT, so a POSITIVE log2FC\n")
cat("means HIGHER IN SAT. Your earlier scripts relevelled with ref='SAT',\n")
cat("giving the opposite sign. Check every up/down statement in the Results\n")
cat("and Discussion against this convention before submitting.\n")
cat(strrep("=", 70), "\n")

cat("\nDE gene counts:\n"); print(n_de)
cat("\nFigures and GO tables in:", OUTDIR, "\n")



####

##FST
f <- fread("FST_F1Sv_F1L_362_100kb.windowed.weir.fst")
f <- f[!is.na(WEIGHTED_FST)]
round(quantile(f$WEIGHTED_FST, c(0, .5, .9, .95, .99, 1)), 4)
sum(f$WEIGHTED_FST > 0.05)
sum(f$WEIGHTED_FST > 0.15)



FST_FILE <- "FST_F1Sv_F1L_362_100kb.windowed.weir.fst"
DE_RES   <- "deseq2_paired/deseq2_testes_F1_paired.csv"
OUTDIR   <- "integration_F1_testes"


# how many windows exceed +0.05 vs fall below -0.05?
sum(f$WEIGHTED_FST > 0.05); sum(f$WEIGHTED_FST < -0.05)


f3 <- fread("FST_F3Sv_F3L_362_100kb.windowed.weir.fst")[!is.na(WEIGHTED_FST)]
c(pos = sum(f3$WEIGHTED_FST > 0.05), neg = sum(f3$WEIGHTED_FST < -0.05))
quantile(f3$WEIGHTED_FST, c(.5, .99, 1))



f3[, .(n_pos = sum(WEIGHTED_FST > 0.05),
       n_neg = sum(WEIGHTED_FST < -0.05),
       n_win = .N), by = CHROM][order(-n_pos)]

for (nm in c("FST_F0v_F3S_362_100kb","FST_F0v_F3L_362_100kb","FST_F0v_F1S_362_100kb")) {
  d <- fread(paste0(nm, ".windowed.weir.fst"))[!is.na(WEIGHTED_FST)]
  cat(nm, " pos:", sum(d$WEIGHTED_FST > 0.05), " neg:", sum(d$WEIGHTED_FST < -0.05), "\n")
}




# excess above what noise produces, per chromosome
f3[, .(pos = sum(WEIGHTED_FST > 0.05),
       neg = sum(WEIGHTED_FST < -0.05),
       excess = sum(WEIGHTED_FST > 0.05) - sum(WEIGHTED_FST < -0.05),
       fdr = round(sum(WEIGHTED_FST < -0.05) / sum(WEIGHTED_FST > 0.05), 3)),
   by = CHROM][order(-excess)]

# and genome-wide
cat("empirical FDR at |FST| > 0.05:", round(61/343, 3), "\n")




# tajima's d analysis

library(data.table)

fst <- fread("FST_F3Sv_F3L_362_100kb.windowed.weir.fst")
taj <- fread("Taj_F3S_F3L_100kbwindow.Tajima.D")

head(fst[, .(CHROM, BIN_START)], 3)
head(taj, 3)





fst[, key := paste(CHROM, floor((BIN_START - 1) / 1e5))]
taj[, key := paste(CHROM, floor(BIN_START / 1e5))]

m <- merge(fst[, .(key, fst = WEIGHTED_FST)],
           taj[, .(key, D = TajimaD, n_snps = N_SNPS)], by = "key")
m <- m[!is.na(fst) & !is.na(D)]
cat("windows matched:", nrow(m), "of", nrow(fst), "\n")

m[, high := fst > 0.05]
m[, .(n = .N, mean_D = round(mean(D), 3), median_D = round(median(D), 3)), by = high]
wilcox.test(D ~ high, data = m)



# 1. Does D track SNP density? (the error/depth signature)
cor.test(m$n_snps, m$D, method = "spearman")
m[, .(mean_snps = round(mean(n_snps))), by = high]

m[, grp := fifelse(fst > 0.05, "high", fifelse(fst < -0.05, "low", "mid"))]
m[, .(n = .N, median_D = round(median(D), 3), mean_snps = round(mean(n_snps))), by = grp]





#vep matching f1 vep matching genes
library(data.table)
vep <- c("akap11","mau2","gpatch4","phtf2","ranbp2","usf1l","ikbip","prr5b","tap1ab")

for (f in c("testes_F1","brain_F1")) {
  r <- fread(sprintf("deseq2_paired/deseq2_%s_paired.csv", f))
  cat("\n---", f, "---\n")
  print(r[gene_name %in% vep, .(gene_name, log2FoldChange, padj)][order(padj)])
}



#!/usr/bin/env Rscript
# =============================================================================
# Expression of genes carrying high-impact variants (Ensembl VEP)
#
# WHY THE SPLIT BY GENERATION
#   The VEP genes come from two different comparisons:
#     F1 SAT variants: akap11, mau2, gpatch4
#     F3 LAT variants: ikbip, prr5b, tap1ab, phtf2, ranbp2, usf1l
#
#   Only a generation-matched comparison supports a causal reading. Testing an
#   F3 variant against F1 expression cannot show that the variant caused the
#   expression difference — the variant did not exist in those fish.
#
#   The F1-variant / F1-expression comparison is the clean one. The F3-variant
#   panels are exploratory and labelled as such: F3 has only five DE genes in
#   testes and none in brain, so there is very little to test against.
#
# WHAT TO LOOK FOR
#   Genes sitting ON the zero line matter as much as those away from it. A
#   high-impact variant that does not change expression of its own gene is a
#   finding — it suggests the variant acts on protein sequence or splicing
#   rather than transcript abundance, or is buffered.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
})

OUTDIR <- "figure_vep"
dir.create(OUTDIR, showWarnings = FALSE)

VEP_F1 <- c("akap11", "mau2", "gpatch4")
VEP_F3 <- c("ikbip", "prr5b", "tap1ab", "phtf2", "ranbp2", "usf1l")
ALL    <- c(VEP_F1, VEP_F3)

CONTRASTS <- c("testes_F1", "brain_F1", "testes_F3", "brain_F3")

# ----- gather ----------------------------------------------------------------

d <- rbindlist(lapply(CONTRASTS, function(f) {
  path <- sprintf("deseq2_paired/deseq2_%s_paired.csv", f)
  if (!file.exists(path)) { cat("missing:", path, "\n"); return(NULL) }
  r <- fread(path)[gene_name %in% ALL,
                   .(gene, gene_name, log2FoldChange, lfcSE, padj)]
  r[, `:=`(tissue = sub("_F[13]$", "", f),
           expr_gen = sub("^.*_", "", f))]
  r
}), fill = TRUE)

d[, variant_gen := fifelse(gene_name %in% VEP_F1, "F1 variants", "F3 variants")]

# matched = variant generation equals expression generation. Only these
# support a causal interpretation.
d[, matched := (variant_gen == paste0(expr_gen, " variants"))]

# Some symbols map to more than one Ensembl ID (phtf2 does). Keep both and
# label them rather than averaging or silently dropping one.
d[, n_id := uniqueN(gene), by = gene_name]
d[n_id > 1, gene_name := paste0(gene_name, "\n", gene)]

d[, tissue := factor(tissue, levels = c("testes","brain"),
                     labels = c("Testes","Brain"))]
d[, expr_gen := factor(expr_gen, levels = c("F1","F3"))]
d[, sig := fifelse(is.na(padj), "not tested",
                   fifelse(padj < 0.05, "padj < 0.05",
                           fifelse(padj < 0.1,  "padj < 0.1", "ns")))]
d[, sig := factor(sig, levels = c("padj < 0.05","padj < 0.1","ns","not tested"))]

ord <- d[, .(m = mean(log2FoldChange, na.rm = TRUE)), by = gene_name][order(m)]
d[, gene_name := factor(gene_name, levels = ord$gene_name)]

fwrite(d, file.path(OUTDIR, "vep_gene_expression.csv"))

cat("=== generation-matched comparisons (interpretable) ===\n")
print(d[matched == TRUE][order(tissue, padj),
                         .(gene_name, tissue, expr_gen, log2FoldChange = round(log2FoldChange,3),
                           padj = signif(padj,3))])

cat("\n=== unmatched (exploratory only) ===\n")
print(d[matched == FALSE & !is.na(padj) & padj < 0.05][order(padj),
                                                       .(gene_name, tissue, expr_gen, variant_gen,
                                                         log2FoldChange = round(log2FoldChange,3), padj = signif(padj,3))])

# ----- main figure: matched comparisons only ---------------------------------

plot_panel <- function(dat, subtitle) {
  ggplot(dat, aes(log2FoldChange, gene_name)) +
    geom_errorbarh(aes(xmin = log2FoldChange - 1.96*lfcSE,
                       xmax = log2FoldChange + 1.96*lfcSE),
                   height = 0, colour = "grey65", linewidth = .4) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey30") +
    geom_point(aes(fill = log2FoldChange, size = sig),
               shape = 21, colour = "grey20", stroke = .4) +
    facet_wrap(~ tissue) +
    scale_fill_gradient2(low = "#4C72B0", mid = "white", high = "#C44E52",
                         midpoint = 0, name = expression(log[2]~FC)) +
    scale_size_manual(values = c("padj < 0.05" = 5, "padj < 0.1" = 3.5,
                                 "ns" = 2.2, "not tested" = 2.2),
                      name = NULL, drop = FALSE) +
    labs(x = expression(log[2]~fold~change~(SAT~vs~LAT)), y = NULL,
         subtitle = subtitle) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = "grey92"),
          strip.background = element_rect(fill = "grey92"),
          axis.text.y = element_text(face = "italic"))
}

m1 <- d[matched == TRUE & expr_gen == "F1"]
if (nrow(m1)) {
  ggsave(file.path(OUTDIR, "VEP_F1variants_F1expression.pdf"),
         plot_panel(m1, "F1 high-impact variants, F1 expression (generation-matched)"),
         width = 7, height = 3)
}

m3 <- d[matched == TRUE & expr_gen == "F3"]
if (nrow(m3)) {
  ggsave(file.path(OUTDIR, "VEP_F3variants_F3expression.pdf"),
         plot_panel(m3, "F3 high-impact variants, F3 expression (generation-matched)"),
         width = 7, height = 4)
}

# ----- supplementary: everything, with matching indicated --------------------
# Unmatched points are hollow, so the distinction is visible rather than
# buried in a caption.

p_all <- ggplot(d, aes(log2FoldChange, gene_name)) +
  geom_errorbarh(aes(xmin = log2FoldChange - 1.96*lfcSE,
                     xmax = log2FoldChange + 1.96*lfcSE),
                 height = 0, colour = "grey70", linewidth = .35) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey30") +
  geom_point(aes(fill = log2FoldChange, size = sig, colour = matched),
             shape = 21, stroke = .7) +
  scale_colour_manual(values = c("TRUE" = "black", "FALSE" = "grey70"),
                      labels = c("TRUE" = "generation-matched",
                                 "FALSE" = "unmatched (exploratory)"),
                      name = NULL) +
  facet_grid(variant_gen ~ tissue + expr_gen, scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#4C72B0", mid = "white", high = "#C44E52",
                       midpoint = 0, name = expression(log[2]~FC)) +
  scale_size_manual(values = c("padj < 0.05" = 4.5, "padj < 0.1" = 3,
                               "ns" = 2, "not tested" = 2), name = NULL, drop = FALSE) +
  labs(x = expression(log[2]~fold~change~(SAT~vs~LAT)), y = NULL,
       subtitle = "Faded points compare variants and expression from different generations") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        axis.text.y = element_text(face = "italic", size = 7))

ggsave(file.path(OUTDIR, "VEP_all_comparisons.pdf"), p_all, width = 11, height = 5)

cat("\nwritten to", OUTDIR, "\n\n")
cat("NOTE: the better-powered version of this test uses ALL genes carrying\n")
cat("high-impact variants (255 SAT and 217 LAT at F1), not the six or nine\n")
cat("named in the Results. If you can export the full VEP gene list, a\n")
cat("Wilcoxon test of their log2FC against the genomic background would be\n")
cat("far stronger than inspecting individual genes.\n")

# to check a gene of interest
check <- function(genes) {
  rbindlist(lapply(c("testes_F1","brain_F1","testes_F3","brain_F3"), function(f) {
    r <- fread(sprintf("deseq2_paired/deseq2_%s_paired.csv", f))
    r[gene_name %in% genes, .(gene_name, gene,
                              log2FC = round(log2FoldChange, 3), padj = signif(padj, 3),
                              contrast = f)]
  }), fill = TRUE)[order(gene_name, contrast)]
}

check("spag9")



# match retroseq TEI's and genes from your gene lists and your DESeq2 genes

library(data.table)

tei <- list(
  F1SAT = fread("F1SATgene_ids.txt", header=FALSE)$V1,
  F1LAT = fread("F1LATgene_ids.txt", header=FALSE)$V1,
  F3SAT = fread("F3SATgene_ids.txt", header=FALSE)$V1,
  F3LAT = fread("F3LATgene_ids.txt", header=FALSE)$V1
)

test_tei <- function(contrast, set, label) {
  r <- fread(sprintf("deseq2_paired/deseq2_%s_paired.csv", contrast))[!is.na(padj)]
  r[, has_tei := gene %in% set]
  if (sum(r$has_tei) < 10) { cat(label, ": only", sum(r$has_tei), "genes matched\n"); return(NULL) }
  ft <- fisher.test(table(r$has_tei, r$padj < 0.05))
  cat(sprintf("\n%s\n  TEI genes: %d | DE among them: %.1f%% | background: %.1f%%\n  OR = %.2f, p = %.3g\n  median log2FC: TEI %.3f vs background %.3f (Wilcoxon p = %.3g)\n",
              label, sum(r$has_tei),
              100*mean(r[has_tei==TRUE, padj<0.05]), 100*mean(r[has_tei==FALSE, padj<0.05]),
              ft$estimate, ft$p.value,
              median(r[has_tei==TRUE, log2FoldChange]), median(r[has_tei==FALSE, log2FoldChange]),
              wilcox.test(log2FoldChange ~ has_tei, data=r)$p.value))
}

# generation-matched
test_tei("testes_F1", tei$F1LAT, "F1 LAT-specific TEIs -> F1 testes")
test_tei("brain_F1",  tei$F1LAT, "F1 LAT-specific TEIs -> F1 brain")
test_tei("testes_F1", tei$F1SAT, "F1 SAT-specific TEIs -> F1 testes")
test_tei("brain_F1",  tei$F1SAT, "F1 SAT-specific TEIs -> F1 brain")
