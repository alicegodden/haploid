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
  v <- trimws(readLines(f)); v <- v[nzchar(v)]
  v <- sub("\\..*$", "", v)
  ids <- ifelse(v %in% all_names$gene_id, v, all_names$gene_id[match(v, all_names$gene_name)])
  cat(sprintf("%s: %d genes listed, %d matched to expression data\n", f, length(v), sum(!is.na(ids))))
  unique(ids[!is.na(ids)])
}
vars <- lapply(variant_lists, read_list)

# genes with a variant in generation g that are DE (padj < 0.05) in either tissue of the SAME generation
sel <- list()
for (g in names(vars)) {
  hit <- vars[[g]][sapply(vars[[g]], function(id) any(sapply(c("testes", "brain"), function(t) {
    r <- de[[paste(t, g)]]; id %in% r$gene_id && !is.na(r[id, "padj"]) && r[id, "padj"] < padj_cut })))]
  sel[[g]] <- hit
  cat(sprintf("Variant genes from %s also DE in %s (family-level): %d\n", g, g, length(hit)))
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
