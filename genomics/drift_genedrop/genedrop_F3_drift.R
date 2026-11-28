# =====================================================================
# Is SAT vs LAT divergence in F3 more than drift through the pedigree would produce?
#
# Two parts, both using only the breeding pedigree (no genotypes needed):
#  (A) Expected FST from pedigree coancestry: the divergence drift is expected to create
#      between the sampled F3 SAT and LAT fish, given who descends from whom.
#  (B) Gene-drop: founder genomes are given unique labels and dropped through the real pedigree
#      with Mendelian segregation and recombination, n_sim times. For each simulation we compute
#      genome-wide FST between the sampled F3 SAT and LAT fish (identity-by-descent based, Hudson
#      estimator). This gives the full distribution of divergence expected from drift alone.
#  The observed genome-wide FST (Weir & Cockerham, 0.00352; jackknife 95% CI 0.00184-0.00520)
#  is compared with that distribution. The same is done for F1 as a check (observed -0.00385).
#
# Input: pedigree_F0F3.csv with columns
#   id,sire,dam,generation,treatment,sampled
#   - every fish in the breeding chain F0 -> F1 -> F2 -> F3 that is an ancestor of a sequenced
#     F3 (or F1) fish, including unsequenced F1/F2 parents (any unique label is fine for those)
#   - F0 founders: sire and dam = 0
#   - treatment: SAT / LAT (NA for F0)
#   - sampled: TRUE for the fish in the FST comparison (the sequenced F1 and F3 fish in
#     popF1S/popF1L/popF3S/popF3L), FALSE otherwise
#   chrom_lengths: taken from the FST window file (max window end per chromosome)
#
# Output: GeneDrop_summary.txt, Fig_GeneDrop_FST.png/pdf
# Notes: recombination rate is a setting (zebrafish sex-averaged map ~ 2 cM/Mb); results are
#        not sensitive to it for the genome-wide mean. Tail (window-level) comparisons are NOT
#        made, because simulated IBD-based FST lacks the SNP sampling noise of the observed
#        windows and would make observed tails look falsely extreme.
# =====================================================================

# ---------------- SETTINGS -------------------------------------------
ped_file   <- "pedigree_F0F3.csv"
fst_file   <- "FST_F3Sv_F3L_362_100kb.windowed.weir.fst"   # only used for chromosome lengths
obs        <- c(F1 = -0.00385, F3 = 0.00352)                # observed genome-wide WC FST
obs_ci_F3  <- c(0.00184, 0.00520)
win        <- 1e5
cM_per_Mb  <- 2
n_sim      <- 500
set.seed(1)
# ----------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))
ped <- read.csv(ped_file, stringsAsFactors = FALSE, colClasses = "character")
for (v in c("sire", "dam")) ped[[v]][ped[[v]] %in% c("0", "", "NA") | is.na(ped[[v]])] <- NA
ped$generation <- as.integer(ped$generation)
ped$sampled <- toupper(ped$sampled) %in% c("TRUE", "T", "1", "YES")
ped$treatment <- toupper(ped$treatment)

# checks
bad <- setdiff(na.omit(c(ped$sire, ped$dam)), ped$id)
if (length(bad)) stop("Parents not listed as individuals: ", paste(head(bad, 10), collapse = ", "))
ped <- ped[order(ped$generation), ]
n <- nrow(ped); idx <- setNames(seq_len(n), ped$id)
si <- idx[ped$sire]; di <- idx[ped$dam]
if (any(!is.na(si) & si >= seq_len(n)) || any(!is.na(di) & di >= seq_len(n))) stop("A parent is listed in a later generation than its offspring")
cat(sprintf("Pedigree: %d fish (%s)\n", n, paste(names(table(ped$generation)), table(ped$generation), sep = ":", collapse = ", ")))

groups <- list()
for (g in c(1, 3)) for (t in c("SAT", "LAT"))
  groups[[paste0("F", g, t)]] <- which(ped$sampled & ped$generation == g & ped$treatment == t)
print(sapply(groups, length))
if (any(sapply(groups, length) < 2)) stop("No sequenced fish found in the pedigree (sampled = TRUE). Use the pedigree_F0F3.csv built from the spreadsheet (571 fish).")

# ---- (A) pedigree coancestry ----
K <- matrix(0, n, n)
for (i in seq_len(n)) {
  s <- si[i]; d <- di[i]
  K[i, i] <- 0.5 * (1 + if (!is.na(s) && !is.na(d)) K[s, d] else 0)
  if (i > 1) {
    j <- seq_len(i - 1)
    v <- (if (!is.na(s)) K[s, j] else 0) + (if (!is.na(d)) K[d, j] else 0)
    K[i, j] <- K[j, i] <- v / 2
  }
}
mean_off <- function(a, b = NULL) {
  if (is.null(b)) { M <- K[a, a]; mean(M[upper.tri(M)]) } else mean(K[a, b])
}
exp_fst <- function(gen) {
  S <- groups[[paste0("F", gen, "SAT")]]; L <- groups[[paste0("F", gen, "LAT")]]
  tw <- (mean_off(S) + mean_off(L)) / 2; tb <- mean_off(S, L)
  c(theta_SAT = mean_off(S), theta_LAT = mean_off(L), theta_between = tb, FST = 1 - (1 - tw) / (1 - tb))
}
pedA <- lapply(c(F1 = 1, F3 = 3), exp_fst)

# ---- (B) gene-drop of founder-labelled genomes ----
fw <- read.table(fst_file, header = TRUE, stringsAsFactors = FALSE)
chr_len <- tapply(fw$BIN_END, as.character(fw$CHROM), max)
chr_len <- chr_len[grepl("^(chr)?([1-9]|1[0-9]|2[0-5])$", names(chr_len))]   # chromosomes 1-25 only
chr_len <- chr_len[order(suppressWarnings(as.integer(names(chr_len))))]
nwin <- ceiling(chr_len / win)
chr_of <- rep(seq_along(nwin), nwin); W <- length(chr_of)
chr_first <- cumsum(c(1, head(nwin, -1)))
lambda_chr <- chr_len / 1e6 * cM_per_Mb / 100           # expected crossovers per chromosome
cat(sprintf("Genome: %d chromosomes, %d windows\n", length(nwin), W))

# keep only ancestors of sampled fish
keep <- rep(FALSE, n); keep[unlist(groups)] <- TRUE
for (i in rev(seq_len(n))) if (keep[i]) { if (!is.na(si[i])) keep[si[i]] <- TRUE; if (!is.na(di[i])) keep[di[i]] <- TRUE }
order_ids <- which(keep)
founders <- order_ids[is.na(si[order_ids]) & is.na(di[order_ids])]
cat(sprintf("Gene-drop: %d fish in the ancestry of sampled fish (%d founders)\n", length(order_ids), length(founders)))

gamete <- function(h1, h2) {
  nx <- rpois(length(nwin), lambda_chr)
  pos <- unlist(mapply(function(k, nx) if (nx) chr_first[k] + sample.int(nwin[k], nx, replace = TRUE) - 1, seq_along(nwin), nx))
  cx <- tabulate(pos, W); cs <- cumsum(cx)
  within <- cs - c(0, cs)[chr_first[chr_of]]               # crossovers so far on this chromosome
  start <- rbinom(length(nwin), 1, 0.5)[chr_of]
  ifelse((start + within) %% 2 == 0, h1, h2)
}

fst_labels <- function(S, L, H1, H2) {
  G <- function(ids) cbind(sapply(ids, function(i) H1[[i]]), sapply(ids, function(i) H2[[i]]))
  gS <- G(S); gL <- G(L); nl <- 2 * length(founders)
  counts <- function(g) { C <- matrix(0L, W, nl); for (a in seq_len(ncol(g))) { ix <- cbind(seq_len(W), g[, a]); C[ix] <- C[ix] + 1L }; C }
  cS <- counts(gS); cL <- counts(gL); mS <- ncol(gS); mL <- ncol(gL)
  homS <- (rowSums(cS^2) - mS) / (mS * (mS - 1)); homL <- (rowSums(cL^2) - mL) / (mL * (mL - 1))
  homB <- rowSums(cS * cL) / (mS * mL)
  Hw <- 1 - (homS + homL) / 2; Hb <- 1 - homB
  1 - mean(Hw) / mean(Hb)
}

sim <- matrix(NA, n_sim, 2, dimnames = list(NULL, c("F1", "F3")))
lab <- integer(n); lab[founders] <- seq_along(founders)
t0 <- Sys.time()
for (r in seq_len(n_sim)) {
  H1 <- vector("list", n); H2 <- vector("list", n)
  for (i in order_ids) {
    if (i %in% founders) { H1[[i]] <- rep(2L * lab[i] - 1L, W); H2[[i]] <- rep(2L * lab[i], W) }
    else { H1[[i]] <- gamete(H1[[si[i]]], H2[[si[i]]]); H2[[i]] <- gamete(H1[[di[i]]], H2[[di[i]]]) }
  }
  for (g in c("F1", "F3")) {
    S <- groups[[paste0(g, "SAT")]]; L <- groups[[paste0(g, "LAT")]]
    if (length(S) > 1 && length(L) > 1) sim[r, g] <- fst_labels(S, L, H1, H2)
  }
  if (r == 5) cat(sprintf("  ~%.0f min for %d simulations\n", as.numeric(difftime(Sys.time(), t0, units = "mins")) / 5 * n_sim, n_sim))
}

# ---- summary ----
lines <- c("Drift expectation for SAT vs LAT divergence from the breeding pedigree", "")
for (g in c("F1", "F3")) {
  a <- pedA[[g]]; s <- sim[, g]
  lines <- c(lines, sprintf("%s: sampled SAT %d, LAT %d", g, length(groups[[paste0(g, "SAT")]]), length(groups[[paste0(g, "LAT")]])),
    sprintf("  pedigree coancestry: within SAT %.4f, within LAT %.4f, between %.4f -> expected FST %.5f",
            a["theta_SAT"], a["theta_LAT"], a["theta_between"], a["FST"]),
    sprintf("  gene-drop (%d sims): median FST %.5f, 95%% range %.5f to %.5f", sum(!is.na(s)), median(s, na.rm = TRUE),
            quantile(s, 0.025, na.rm = TRUE), quantile(s, 0.975, na.rm = TRUE)),
    sprintf("  observed FST %.5f; proportion of simulations >= observed: P = %.3f", obs[g], mean(c(s >= obs[g], TRUE), na.rm = TRUE)), "")
}
writeLines(lines, "GeneDrop_summary.txt"); cat(lines, sep = "\n")

d <- data.frame(gen = rep(c("F1", "F3"), each = n_sim), FST = c(sim[, "F1"], sim[, "F3"]))
p <- ggplot(d, aes(FST)) + geom_histogram(bins = 40, fill = "grey70", colour = "white") +
  geom_vline(data = data.frame(gen = names(obs), x = obs), aes(xintercept = x), colour = "#B2182B", linewidth = 0.8) +
  facet_wrap(~ gen, scales = "free") +
  labs(x = "Genome-wide FST between SAT and LAT", y = "Simulations") +
  theme_bw(base_size = 8) +
  theme(text = element_text(face = "bold"), axis.text = element_text(face = "bold"),
        strip.text = element_text(face = "bold"), panel.grid.minor = element_blank())
ggsave("Fig_GeneDrop_FST.png", p, width = 150, height = 70, units = "mm", dpi = 300)
ggsave("Fig_GeneDrop_FST.pdf", p, width = 150, height = 70, units = "mm")
cat("Saved GeneDrop_summary.txt and Fig_GeneDrop_FST.png/pdf\n")
