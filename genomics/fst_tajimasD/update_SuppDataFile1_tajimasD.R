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
