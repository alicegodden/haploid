# =====================================================================
# Power of the transmission test: how large a bias in paternal transmission could we detect?
#
# Uses the real data: the same 19 families, offspring, treatment labels and phased paternal
# haplotypes (from trd/<family>_paternal.tsv) as trd_analysis.R.
#
# Model of haploid selection: at a selected locus, LAT offspring (long-lived sperm) inherit the
# favoured paternal allele with probability 0.5 + delta; SAT offspring (all sperm) with 0.5.
# delta = 0.1 is a 60:40 transmission ratio in LAT offspring; delta = 0.2 is 70:30.
# Which of a sire's two haplotypes carries the favoured allele is random in each family.
#
# Scenario 1 (single locus): one selected window. Detected if its P passes the genome-wide 5%
#   threshold from the permutation null (the same criterion as in trd_analysis.R).
#   het_frac = fraction of sires heterozygous at the selected locus (only these can show it).
# Scenario 2 (many loci): M selected windows, each with bias delta. Detected if the genome-wide
#   excess of the test statistic exceeds the 95th percentile under permutation.
#
# Inputs: pedigree_F0F1.csv and trd/ (same folder as trd_analysis.R)
# Outputs: TRD_power_summary.txt, TRD_power_table.csv, Fig_TRD_power.png/pdf
# Run on the HPC: module add R; Rscript trd_power.R   (about 10-30 min)
# =====================================================================

# ---------------- SETTINGS -------------------------------------------
ped_file  <- "pedigree_F0F1.csv"
trd_dir   <- "trd"
win <- 1e5; min_sites <- 3; min_shared <- 3; min_per_trt <- 1
n_perm    <- 500                       # permutations for the null thresholds
n_sim     <- 500                       # simulations per effect size (scenario 1)
n_sim_poly <- 200                      # simulations per effect size (scenario 2)
deltas    <- c(0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4)
het_fracs <- c(1, 0.5)                 # all sires heterozygous; half of sires heterozygous
M_poly    <- c(10, 50, 200)            # number of selected windows in scenario 2
deltas_poly <- c(0.05, 0.1, 0.2, 0.3, 0.4)
set.seed(1)
# ----------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))
ped <- read.csv(ped_file, stringsAsFactors = FALSE, strip.white = TRUE)
ped[] <- lapply(ped, function(x) gsub('["\r]', "", x))
ped$treatment <- toupper(ped$treatment)

dosage <- function(g) { g <- gsub("\\|", "/", g); o <- rep(NA_real_, length(g))
  o[g == "0/0"] <- 0; o[g %in% c("0/1", "1/0")] <- 1; o[g == "1/1"] <- 2; o }
read_trd <- function(f) {
  hdr <- readLines(f, n = 1); nm <- strsplit(sub("^#\\s*", "", hdr), "\t")[[1]]
  nm <- sub(":GT$", "", sub("^\\[[0-9]+\\]", "", nm))
  x <- read.delim(f, header = FALSE, comment.char = "#", colClasses = "character"); names(x) <- nm; x }
transmission <- function(x, het_parent, hom_parent, offspring) {
  hp <- dosage(x[[het_parent]]); op <- dosage(x[[hom_parent]]); ok <- hp == 1 & op %in% c(0, 2)
  x <- x[ok, ]; op <- op[ok]
  Tm <- sapply(offspring, function(s) { d <- dosage(x[[s]])
    ifelse(op == 0, ifelse(d == 1, 1, ifelse(d == 0, 0, NA)), ifelse(d == 2, 1, ifelse(d == 1, 0, NA))) })
  list(chrom = sub("^chr", "", x[[1]]), pos = as.numeric(x[[2]]), Tm = matrix(Tm, ncol = length(offspring)))
}
phase_windows <- function(tr) {
  key <- paste(tr$chrom, floor((tr$pos - 1) / win) * win + 1, sep = ":"); idx <- split(seq_along(key), key)
  H <- matrix(NA_real_, length(idx), ncol(tr$Tm), dimnames = list(names(idx), NULL))
  for (k in seq_along(idx)) {
    i <- idx[[k]]; if (length(i) < min_sites) next
    M <- tr$Tm[i, , drop = FALSE]; seed <- which.max(rowSums(!is.na(M)))
    ag <- apply(M, 1, function(r) { ok <- !is.na(r) & !is.na(M[seed, ])
      if (sum(ok) < min(min_shared, ncol(M))) NA else mean(r[ok] == M[seed, ok]) })
    keep <- !is.na(ag) & (ag >= 0.8 | ag <= 0.2); if (sum(keep) < min_sites) next
    M <- M[keep, , drop = FALSE]; flip <- ag[keep] <= 0.2; M[flip, ] <- 1 - M[flip, ]
    m <- colMeans(M, na.rm = TRUE); nn <- colSums(!is.na(M))
    H[k, ] <- ifelse(nn >= 2 & is.finite(m) & abs(m - 0.5) >= 0.3, round(m), NA)
  }
  H[rowSums(!is.na(H)) > 0, , drop = FALSE]
}
chisq_mat <- function(H0, Hn, Tl) {
  a1 <- H0 %*% Tl; n1 <- Hn %*% Tl; a0 <- H0 %*% (1 - Tl); n0 <- Hn %*% (1 - Tl)
  N <- n1 + n0; A <- a1 + a0
  s <- N * (a1 * (n0 - a0) - a0 * (n1 - a1))^2 / (n1 * n0 * A * (N - A)); s[!is.finite(s)] <- NA; s
}
chisq_vec <- function(h, t) {   # one window, one family; h = haplotype (0/1/NA), t = 1 SAT / 0 LAT
  ok <- !is.na(h); h <- h[ok]; t <- t[ok]
  n1 <- sum(t); n0 <- sum(1 - t); a1 <- sum(h * t); a0 <- sum(h * (1 - t)); N <- n1 + n0; A <- a1 + a0
  s <- N * (a1 * (n0 - a0) - a0 * (n1 - a1))^2 / (n1 * n0 * A * (N - A)); if (is.finite(s)) s else NA
}

# ---- load families (as in trd_analysis.R) ----
fams <- list()
for (fam in unique(ped$family)) {
  p <- ped[ped$family == fam, ]; sire <- p$sample[p$role == "sire"]; dam <- p$sample[p$role == "dam"]
  off <- p[p$role == "offspring" & p$treatment %in% c("SAT", "LAT"), ]
  f <- file.path(trd_dir, sprintf("%s_paternal.tsv", fam))
  if (length(sire) != 1 || length(dam) != 1) { cat(sprintf("  skip %s: %d sire(s), %d dam(s)\n", fam, length(sire), length(dam))); next }
  if (!file.exists(f)) { cat(sprintf("  skip %s: file not found: %s\n", fam, f)); next }
  if (min(table(factor(off$treatment, levels = c("SAT", "LAT")))) < min_per_trt) { cat(sprintf("  skip %s: not both treatments\n", fam)); next }
  x <- read_trd(f); off <- off[off$sample %in% names(x), ]
  H <- phase_windows(transmission(x, sire, dam, off$sample))
  cat(sprintf("  %s: %d offspring, %d windows\n", fam, nrow(off), nrow(H)))
  if (nrow(H)) fams[[fam]] <- list(H = H, t = as.numeric(off$treatment == "SAT"))
}
if (!length(fams)) stop("No families loaded. Run this in the folder that holds pedigree_F0F1.csv and the trd/ folder (getwd() shows where R is now: ", getwd(), ")")
universe <- sort(unique(unlist(lapply(fams, function(f) rownames(f$H)))))
cat(sprintf("%d families, %d offspring, %d windows\n", length(fams), sum(sapply(fams, function(f) length(f$t))), length(universe)))
# which families are informative in each window
inf_mat <- sapply(fams, function(f) universe %in% rownames(f$H))

stat_all <- function(labels) {      # summed chi-square and df per window, for one set of labels per family
  S <- numeric(length(universe)); DF <- numeric(length(universe))
  for (j in seq_along(fams)) {
    H <- fams[[j]]$H; r <- match(rownames(H), universe)
    cs <- chisq_mat(ifelse(is.na(H), 0, H), 1 * !is.na(H), matrix(labels[[j]], ncol = 1))[, 1]
    S[r] <- S[r] + ifelse(is.na(cs), 0, cs); DF[r] <- DF[r] + !is.na(cs)
  }
  list(S = S, DF = DF)
}

# ---- null distributions by permutation ----
cat("Permutation null...\n")
null_minp <- numeric(n_perm); null_excess <- numeric(n_perm); perm_stats <- vector("list", n_perm)
for (k in seq_len(n_perm)) {
  lab <- lapply(fams, function(f) sample(f$t))
  st <- stat_all(lab); P <- pchisq(st$S, st$DF, lower.tail = FALSE); P[st$DF == 0] <- NA
  null_minp[k] <- min(P, na.rm = TRUE)
  null_excess[k] <- sum(st$S - st$DF)
  if (k <= n_sim_poly) perm_stats[[k]] <- list(lab = lab, S = st$S, DF = st$DF)
}
p_crit <- quantile(null_minp, 0.05)
excess_crit <- quantile(null_excess, 0.95)
cat(sprintf("Genome-wide 5%% threshold for a single window: P < %.2e\n", p_crit))

# ---- scenario 1: one selected window ----
cand <- which(rowSums(inf_mat) >= 5)            # windows informative in at least 5 families
sim_window <- function(delta, het_frac) {
  w <- cand[sample.int(length(cand), 1)]; S <- 0; DF <- 0
  for (j in which(inf_mat[w, ])) {
    f <- fams[[j]]; h_obs <- f$H[universe[w], ]; t <- f$t
    ok <- !is.na(h_obs)                              # offspring with a call in this window
    if (runif(1) < het_frac) {                       # sire heterozygous at the selected locus
      fav <- rbinom(1, 1, 0.5)                       # which haplotype carries the favoured allele
      p_fav <- ifelse(t == 0, 0.5 + delta, 0.5)      # LAT offspring biased
      got_fav <- rbinom(length(t), 1, p_fav)
      h <- ifelse(got_fav == 1, fav, 1 - fav)
    } else h <- rbinom(length(t), 1, 0.5)            # homozygous at the selected locus: no signal
    h[!ok] <- NA
    cs <- chisq_vec(h, t); if (!is.na(cs)) { S <- S + cs; DF <- DF + 1 }
  }
  if (DF == 0) return(FALSE)
  pchisq(S, DF, lower.tail = FALSE) < p_crit
}
res1 <- expand.grid(delta = deltas, het_frac = het_fracs)
res1$power <- NA
for (i in seq_len(nrow(res1))) {
  res1$power[i] <- mean(replicate(n_sim, sim_window(res1$delta[i], res1$het_frac[i])))
  cat(sprintf("  single locus: delta %.2f, het %.1f -> power %.2f\n", res1$delta[i], res1$het_frac[i], res1$power[i]))
}

# ---- scenario 2: many selected windows, genome-wide excess ----
sim_poly <- function(delta, M, k) {
  b <- perm_stats[[k]]; S <- b$S; DF <- b$DF       # a null genome (permuted labels)
  ws <- cand[sample.int(length(cand), M)]
  for (w in ws) {
    for (j in which(inf_mat[w, ])) {
      f <- fams[[j]]; t <- b$lab[[j]]; h_obs <- f$H[universe[w], ]
      old <- chisq_vec(h_obs, t)
      fav <- rbinom(1, 1, 0.5)
      got_fav <- rbinom(length(t), 1, ifelse(t == 0, 0.5 + delta, 0.5))
      h <- ifelse(got_fav == 1, fav, 1 - fav); h[is.na(h_obs)] <- NA
      new <- chisq_vec(h, t)
      S[w] <- S[w] - ifelse(is.na(old), 0, old) + ifelse(is.na(new), 0, new)
      DF[w] <- DF[w] - !is.na(old) + !is.na(new)
    }
  }
  sum(S - DF)
}
# Null calibrated the same way: inject M windows with delta = 0, so that simulated and real
# windows are compared like with like (real windows include uninformative ones that simulated
# haplotypes do not reproduce, which would otherwise inflate apparent power).
res2 <- expand.grid(delta = deltas_poly, M = M_poly); res2$power <- NA
for (M in M_poly) {
  null_M <- sapply(seq_len(n_sim_poly), function(k) sim_poly(0, M, k))
  crit_M <- quantile(null_M, 0.95)
  for (i in which(res2$M == M)) {
    ex <- sapply(seq_len(n_sim_poly), function(k) sim_poly(res2$delta[i], M, k))
    res2$power[i] <- mean(ex > crit_M)
    cat(sprintf("  %d loci: delta %.2f -> power %.2f\n", M, res2$delta[i], res2$power[i]))
  }
}

# ---- outputs ----
tab <- rbind(data.frame(scenario = "single locus", sires_heterozygous = res1$het_frac, n_loci = 1,
                        delta = res1$delta, LAT_ratio = paste0(round(100 * (0.5 + res1$delta)), ":", round(100 * (0.5 - res1$delta))), power = res1$power),
             data.frame(scenario = "many loci", sires_heterozygous = 1, n_loci = res2$M,
                        delta = res2$delta, LAT_ratio = paste0(round(100 * (0.5 + res2$delta)), ":", round(100 * (0.5 - res2$delta))), power = res2$power))
write.csv(tab, "TRD_power_table.csv", row.names = FALSE)
d80 <- function(d, p) { x <- d[p >= 0.8]; if (length(x)) min(x) else NA }
lines <- c("Power of the paternal transmission test (19 families, real offspring and labels)",
           sprintf("Genome-wide 5%% threshold for one window: P < %.2e (from %d permutations)", p_crit, n_perm), "",
           "Single selected locus (LAT offspring inherit favoured allele with probability 0.5 + delta):")
for (h in het_fracs) {
  r <- res1[res1$het_frac == h, ]
  lines <- c(lines, sprintf("  %s of sires heterozygous: 80%% power at delta >= %s; power at delta 0.1 = %.2f, 0.2 = %.2f",
                            ifelse(h == 1, "all", paste0(100 * h, "%")), format(d80(r$delta, r$power)),
                            r$power[r$delta == 0.1], r$power[r$delta == 0.2]))
}
lines <- c(lines, "", "Many selected loci (genome-wide excess):")
for (M in M_poly) { r <- res2[res2$M == M, ]
  lines <- c(lines, sprintf("  %d loci: 80%% power at delta >= %s", M, format(d80(r$delta, r$power)))) }
writeLines(lines, "TRD_power_summary.txt"); cat(lines, sep = "\n")

pd <- rbind(data.frame(delta = res1$delta, power = res1$power,
                       curve = ifelse(res1$het_frac == 1, "1 locus, all sires heterozygous", "1 locus, half of sires heterozygous")),
            data.frame(delta = res2$delta, power = res2$power, curve = paste(res2$M, "loci")))
p <- ggplot(pd, aes(delta, power, colour = curve)) +
  geom_hline(yintercept = 0.8, linetype = 2, colour = "grey50") +
  geom_line(linewidth = 0.7) + geom_point(size = 1.5) +
  scale_x_continuous("Transmission bias in LAT offspring (delta; 0.1 = 60:40)", breaks = sort(unique(pd$delta))) +
  scale_y_continuous("Power", limits = c(0, 1)) +
  labs(colour = NULL) + theme_bw(base_size = 8) +
  theme(text = element_text(face = "bold"), axis.text = element_text(face = "bold"),
        legend.text = element_text(face = "bold"), panel.grid.minor = element_blank(), legend.position = "right")
ggsave("Fig_TRD_power.png", p, width = 160, height = 80, units = "mm", dpi = 300)
ggsave("Fig_TRD_power.pdf", p, width = 160, height = 80, units = "mm")
cat("Saved TRD_power_summary.txt, TRD_power_table.csv, Fig_TRD_power.png/pdf\n")
