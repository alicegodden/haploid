# =====================================================================
# Haploid selection test: does sperm activation time change WHICH paternal allele
# is transmitted? (F0 sire -> F1 SAT vs F1 LAT offspring, same ejaculate)
#
# Logic
#  * Under drift (Mendelian sampling), SAT and LAT offspring of the same sire inherit each
#    paternal haplotype with the same probability. Haploid selection on sperm makes them differ.
#  * Maternal transmission is the negative control: eggs come from the same clutch and are
#    not exposed to the treatment, so SAT and LAT should not differ.
#  * The null is built by shuffling SAT/LAT labels among offspring within each family.
#    This keeps linkage, family structure and genotyping error exactly as they are, so it is
#    an exact test of "no treatment effect on transmission".
#
# Steps per family: informative SNPs -> which parental allele each offspring inherited ->
# phase the parent within each 100 kb window from the offspring -> one inherited haplotype per
# offspring per window -> 2x2 test (haplotype x treatment) -> sum over families.
#
# Inputs: pedigree_F0F1.csv, trd/<family>_paternal.tsv, trd/<family>_maternal.tsv (from trd_extract.sub)
#         FST_F1Sv_F1L_362_100kb.windowed.weir.fst (optional, for comparison with top FST windows)
# Outputs: TRD_summary.txt, TRD_windows_paternal.csv, TRD_windows_maternal.csv, Fig_TRD_QQ.png/pdf
# Runtime: minutes to ~1 h depending on n_perm; run on the HPC (module add R) or a laptop.
# =====================================================================

# ---------------- SETTINGS -------------------------------------------
ped_file  <- "pedigree_F0F1.csv"
trd_dir   <- "trd"
fst_file  <- "FST_F1Sv_F1L_362_100kb.windowed.weir.fst"
win       <- 1e5
min_sites <- 3       # informative SNPs needed to call a window in a family
min_shared <- 3      # offspring genotyped at both SNPs needed to phase a SNP against the window's seed SNP
                     # (was 5, which silently excluded every family with fewer than 5 offspring)
min_per_trt <- 1     # offspring per treatment needed to use a family (small families are fine: the permutation null handles small n)
n_perm    <- 1000
set.seed(1)
# ----------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))
ped <- read.csv(ped_file, stringsAsFactors = FALSE, strip.white = TRUE)
ped[] <- lapply(ped, function(x) gsub('["\r]', "", x))
ped$treatment <- toupper(ped$treatment)

dosage <- function(g) {
  g <- gsub("\\|", "/", g)
  out <- rep(NA_real_, length(g))
  out[g == "0/0"] <- 0; out[g %in% c("0/1", "1/0")] <- 1; out[g == "1/1"] <- 2
  out
}

read_trd <- function(f) {
  hdr <- readLines(f, n = 1)
  nm <- strsplit(sub("^#\\s*", "", hdr), "\t")[[1]]
  nm <- sub(":GT$", "", sub("^\\[[0-9]+\\]", "", nm))
  x <- read.delim(f, header = FALSE, comment.char = "#", colClasses = "character")
  names(x) <- nm
  x
}

# which allele of the heterozygous parent each offspring inherited (1 = alt, 0 = ref)
transmission <- function(x, het_parent, hom_parent, offspring) {
  hp <- dosage(x[[het_parent]]); op <- dosage(x[[hom_parent]])
  ok <- hp == 1 & op %in% c(0, 2)
  x <- x[ok, ]; op <- op[ok]
  Tm <- sapply(offspring, function(s) {
    d <- dosage(x[[s]])
    ifelse(op == 0, ifelse(d == 1, 1, ifelse(d == 0, 0, NA)),
                    ifelse(d == 2, 1, ifelse(d == 1, 0, NA)))
  })
  list(chrom = sub("^chr", "", x[[1]]), pos = as.numeric(x[[2]]), Tm = matrix(Tm, ncol = length(offspring)))
}

# phase the heterozygous parent within each window using the offspring, then call
# one inherited haplotype (0/1) per offspring per window
phase_windows <- function(tr) {
  key <- paste(tr$chrom, floor((tr$pos - 1) / win) * win + 1, sep = ":")
  idx <- split(seq_along(key), key)
  H <- matrix(NA_real_, length(idx), ncol(tr$Tm), dimnames = list(names(idx), NULL))
  for (k in seq_along(idx)) {
    i <- idx[[k]]; if (length(i) < min_sites) next
    M <- tr$Tm[i, , drop = FALSE]
    seed <- which.max(rowSums(!is.na(M)))
    ag <- apply(M, 1, function(r) { ok <- !is.na(r) & !is.na(M[seed, ])
                                    if (sum(ok) < min(min_shared, ncol(M))) NA else mean(r[ok] == M[seed, ok]) })
    keep <- !is.na(ag) & (ag >= 0.8 | ag <= 0.2)          # drop sites that look like genotyping error
    if (sum(keep) < min_sites) next
    M <- M[keep, , drop = FALSE]; flip <- ag[keep] <= 0.2
    M[flip, ] <- 1 - M[flip, ]
    m <- colMeans(M, na.rm = TRUE); nn <- colSums(!is.na(M))
    H[k, ] <- ifelse(nn >= 2 & is.finite(m) & abs(m - 0.5) >= 0.3, round(m), NA)
  }
  H[rowSums(!is.na(H)) > 0, , drop = FALSE]
}

# 2x2 chi-square (haplotype x treatment) for every window, for one or many label vectors
chisq_mat <- function(H0, Hn, Tl) {
  a1 <- H0 %*% Tl; n1 <- Hn %*% Tl; a0 <- H0 %*% (1 - Tl); n0 <- Hn %*% (1 - Tl)
  N <- n1 + n0; A <- a1 + a0
  s <- N * (a1 * (n0 - a0) - a0 * (n1 - a1))^2 / (n1 * n0 * A * (N - A))
  s[!is.finite(s)] <- NA
  s
}

run_direction <- function(direction) {
  fams <- list()
  for (fam in unique(ped$family)) {
    p <- ped[ped$family == fam, ]
    sire <- p$sample[p$role == "sire"]; dam <- p$sample[p$role == "dam"]
    off <- p[p$role == "offspring" & p$treatment %in% c("SAT", "LAT"), ]
    f <- file.path(trd_dir, sprintf("%s_%s.tsv", fam, direction))
    if (length(sire) != 1 || length(dam) != 1) { cat(sprintf("  skip %s: %d sire(s), %d dam(s)\n", fam, length(sire), length(dam))); next }
    if (!file.exists(f)) { cat(sprintf("  skip %s: file not found: %s\n", fam, f)); next }
    nt <- table(factor(off$treatment, levels = c("SAT", "LAT")))
    if (min(nt) < min_per_trt) { cat(sprintf("  skip %s: SAT %d, LAT %d offspring (need >= %d each)\n", fam, nt[1], nt[2], min_per_trt)); next }
    x <- read_trd(f)
    off <- off[off$sample %in% names(x), ]
    tr <- if (direction == "paternal") transmission(x, sire, dam, off$sample) else transmission(x, dam, sire, off$sample)
    H <- phase_windows(tr)
    cat(sprintf("  %s %s: %d offspring, %d informative windows\n", direction, fam, nrow(off), nrow(H)))
    if (nrow(H) == 0) { cat("    (no windows: family not used)\n"); next }
    fams[[fam]] <- list(H = H, t = as.numeric(off$treatment == "SAT"), n = nrow(off))
  }
  if (!length(fams)) stop("No usable families for ", direction)
  universe <- sort(unique(unlist(lapply(fams, function(f) rownames(f$H)))))

  stat_for <- function(labels) {           # labels: list (per family) of offspring x P matrices
    S <- 0; DF <- 0
    for (j in seq_along(fams)) {
      H <- fams[[j]]$H; r <- match(rownames(H), universe)
      cs <- chisq_mat(ifelse(is.na(H), 0, H), 1 * !is.na(H), labels[[j]])
      Sj <- matrix(0, length(universe), ncol(cs)); Dj <- Sj
      Sj[r, ] <- ifelse(is.na(cs), 0, cs); Dj[r, ] <- 1 * !is.na(cs)
      S <- S + Sj; DF <- DF + Dj
    }
    P <- pchisq(S, DF, lower.tail = FALSE); P[DF == 0] <- NA
    list(S = S, DF = DF, P = P)
  }

  obs <- stat_for(lapply(fams, function(f) matrix(f$t, ncol = 1)))
  p_obs <- obs$P[, 1]
  qs <- 1 - 10^(-seq(0.01, 3.5, length.out = 300))   # QQ quantiles (expected -log10 p from 0.01 to 3.5)
  summarise <- function(P) c(n_p001 = sum(P < 0.001, na.rm = TRUE), n_p01 = sum(P < 0.01, na.rm = TRUE),
                             lambda = median(qchisq(P, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1),
                             min_p = min(P, na.rm = TRUE))
  s_obs <- summarise(p_obs)

  perm_sum <- matrix(NA, n_perm, 4, dimnames = list(NULL, names(s_obs)))
  perm_q <- matrix(NA, n_perm, length(qs))
  done <- 0
  while (done < n_perm) {
    b <- min(100, n_perm - done)
    lab <- lapply(fams, function(f) replicate(b, sample(f$t)))
    pp <- stat_for(lab)$P
    for (k in seq_len(b)) {
      perm_sum[done + k, ] <- summarise(pp[, k])
      perm_q[done + k, ] <- quantile(-log10(pp[, k]), qs, na.rm = TRUE)
    }
    done <- done + b
  }
  emp <- c(n_p001 = mean(c(perm_sum[, "n_p001"] >= s_obs["n_p001"], TRUE)),
           n_p01  = mean(c(perm_sum[, "n_p01"]  >= s_obs["n_p01"], TRUE)),
           lambda = mean(c(perm_sum[, "lambda"] >= s_obs["lambda"], TRUE)),
           min_p  = mean(c(perm_sum[, "min_p"]  <= s_obs["min_p"], TRUE)))

  # per-window table with SAT and LAT inheritance per family
  tab <- data.frame(chrom = sub(":.*", "", universe), window_start = as.numeric(sub(".*:", "", universe)),
                    n_families = obs$DF[, 1], chisq = round(obs$S[, 1], 3), p = p_obs)
  tab$q_BH <- p.adjust(tab$p, "BH")
  tab$p_genomewide_perm <- sapply(tab$p, function(x) if (is.na(x)) NA else mean(c(perm_sum[, "min_p"] <= x, TRUE)))
  for (j in seq_along(fams)) {
    H <- fams[[j]]$H; t <- fams[[j]]$t; r <- match(universe, rownames(H))
    fr <- function(sel) { v <- rowMeans(H[, sel, drop = FALSE], na.rm = TRUE); v[!is.finite(v)] <- NA; round(v[r], 2) }
    tab[[paste0(names(fams)[j], "_hap1_SAT")]] <- fr(t == 1)
    tab[[paste0(names(fams)[j], "_hap1_LAT")]] <- fr(t == 0)
  }
  tab <- tab[!is.na(tab$p), ]
  tab <- tab[order(tab$p), ]

  list(tab = tab, s_obs = s_obs, emp = emp, perm_sum = perm_sum,
       qq = data.frame(direction = direction, expected = -log10(1 - qs),
                       observed = quantile(-log10(p_obs), qs, na.rm = TRUE),
                       lo = apply(perm_q, 2, quantile, 0.025),
                       hi = apply(perm_q, 2, quantile, 0.975)),
       n_fam = length(fams), n_off = sum(sapply(fams, `[[`, "n")))
}

res <- list()
for (dirn in c("paternal", "maternal")) {
  cat("Running", dirn, "\n")
  res[[dirn]] <- run_direction(dirn)
  write.csv(res[[dirn]]$tab, sprintf("TRD_windows_%s.csv", dirn), row.names = FALSE)
}

# ---- comparison with top FST windows (paternal) ----
fst_line <- character(0)
if (file.exists(fst_file)) {
  fst <- read.table(fst_file, header = TRUE, stringsAsFactors = FALSE)
  fst$chrom <- sub("^chr", "", as.character(fst$CHROM))
  fst$top <- fst$WEIGHTED_FST >= quantile(fst$WEIGHTED_FST, 0.99, na.rm = TRUE)
  m <- merge(res$paternal$tab, fst[, c("chrom", "BIN_START", "WEIGHTED_FST", "top")],
             by.x = c("chrom", "window_start"), by.y = c("chrom", "BIN_START"))
  w <- wilcox.test(-log10(m$p[m$top]), -log10(m$p[!m$top]), alternative = "greater")
  fst_line <- sprintf("Paternal transmission difference in top-1%% F1 FST windows vs others: median -log10 p %.2f vs %.2f, Wilcoxon one-sided P = %.3g (%d top windows tested)",
                      median(-log10(m$p[m$top])), median(-log10(m$p[!m$top])), w$p.value, sum(m$top))
}

# ---- summary ----
lines <- c("Transmission of parental haplotypes to SAT vs LAT F1 offspring (100 kb windows)",
           sprintf("Permutations: %d (SAT/LAT labels shuffled within family)", n_perm), "")
for (dirn in names(res)) {
  r <- res[[dirn]]
  lines <- c(lines, sprintf("%s: %d families, %d offspring, %d windows tested", toupper(dirn), r$n_fam, r$n_off, nrow(r$tab)),
    sprintf("  windows P < 0.001: observed %d, permutation median %g (95%% range %g-%g); empirical P = %.3f",
            r$s_obs["n_p001"], median(r$perm_sum[, "n_p001"]), quantile(r$perm_sum[, "n_p001"], 0.025),
            quantile(r$perm_sum[, "n_p001"], 0.975), r$emp["n_p001"]),
    sprintf("  windows P < 0.01:  observed %d, permutation median %g (95%% range %g-%g); empirical P = %.3f",
            r$s_obs["n_p01"], median(r$perm_sum[, "n_p01"]), quantile(r$perm_sum[, "n_p01"], 0.025),
            quantile(r$perm_sum[, "n_p01"], 0.975), r$emp["n_p01"]),
    sprintf("  inflation (lambda): observed %.3f, permutation median %.3f; empirical P = %.3f",
            r$s_obs["lambda"], median(r$perm_sum[, "lambda"]), r$emp["lambda"]),
    sprintf("  strongest window P = %.2g; genome-wide permutation P = %.3f", r$s_obs["min_p"], r$emp["min_p"]),
    sprintf("  windows with genome-wide permutation P < 0.05: %d", sum(r$tab$p_genomewide_perm < 0.05, na.rm = TRUE)), "")
}
lines <- c(lines, fst_line)
writeLines(lines, "TRD_summary.txt"); cat(lines, sep = "\n")

# ---- QQ plot: paternal (test) and maternal (control) with permutation envelopes ----
qq <- rbind(res$paternal$qq, res$maternal$qq)
qq$direction <- factor(qq$direction, levels = c("paternal", "maternal"),
                       labels = c("Paternal (sperm treated)", "Maternal (control)"))
p <- ggplot(qq, aes(expected, observed)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey85") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  geom_point(size = 0.8, colour = "#2166AC") +
  facet_wrap(~ direction) +
  labs(x = expression(bold(Expected ~ -log[10] ~ italic(P))), y = expression(bold(Observed ~ -log[10] ~ italic(P))),
       subtitle = "SAT vs LAT difference in inherited haplotype, 100 kb windows; grey: 95% range under permuted labels") +
  theme_bw(base_size = 8) +
  theme(text = element_text(face = "bold"), axis.text = element_text(face = "bold"),
        strip.text = element_text(face = "bold"), panel.grid.minor = element_blank())
ggsave("Fig_TRD_QQ.png", p, width = 150, height = 75, units = "mm", dpi = 300)
ggsave("Fig_TRD_QQ.pdf", p, width = 150, height = 75, units = "mm")
cat("Saved TRD_summary.txt, TRD_windows_paternal.csv, TRD_windows_maternal.csv, Fig_TRD_QQ.png/pdf\n")
