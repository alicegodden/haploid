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
fst_files <- c(F3 = "PUT_F3_SAT_vs_LAT_FILE.windowed.weir.fst",
               F1 = "PUT_F1_SAT_vs_LAT_FILE.windowed.weir.fst")   # F1 = negative control
gene_file <- "GRCz11_107_genes.gtf"
top_frac  <- 0.01          # "top windows" = top 1% by weighted FST (as in the paper); 0.05 as sensitivity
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
