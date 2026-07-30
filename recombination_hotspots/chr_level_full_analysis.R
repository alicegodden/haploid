############################################################
# Chromosome-level crossover rate, treatment, and sex analysis
#
# A) Per-chromosome crossover RATE (length-corrected), paternal
#    and maternal separately -- extends the chr8 check to all 23
#    chromosomes, flagging marker-density confounds
# B) Per-chromosome Treatment effect (whole-chromosome resolution,
#    much better powered than the sliding-window scan), paternal
#    and maternal (negative control)
# C) Per-chromosome paternal vs maternal (heterochiasmy) test
############################################################

library(data.table)
library(glmmTMB)
library(broom.mixed)

crossovers <- fread("results/crossover_calls_v3_both_parents.csv")
ped_trt    <- fread("pedigree_with_sample_ids.csv")
map        <- fread("results/recombination_map.csv")

chr_ids <- 1:23
all_individuals <- unique(ped_trt$SAMPLE_ID)

############################################################
# Build long-format data: SAMPLE_ID x chr x parent_of_origin
############################################################

grid <- CJ(SAMPLE_ID = all_individuals, chr = chr_ids,
           parent_of_origin = c("paternal", "maternal"))

counts <- crossovers[, .(n = .N), by = .(SAMPLE_ID, chr, parent_of_origin)]
dat <- merge(grid, counts, by = c("SAMPLE_ID", "chr", "parent_of_origin"), all.x = TRUE)
dat[is.na(n), n := 0]

dat <- merge(dat, ped_trt[, .(SAMPLE_ID, FATHER, Treatment)], by = "SAMPLE_ID")

# Exclude founders -- they have no crossover events of their own
# (crossovers are only recorded for offspring), and their Treatment
# value ("FOUNDERS") was creating a spurious third group that always
# totals 0, silently breaking the min_group_events check.
dat <- dat[Treatment %in% c("SAT", "LAT")]
dat[, Treatment := factor(Treatment, levels = c("LAT", "SAT"))]

chr_length <- map[, .(
  male_length_cM = max(male_cM, na.rm = TRUE),
  female_length_cM = max(female_cM, na.rm = TRUE),
  n_markers = .N
), by = chr]

dat <- merge(dat, chr_length, by = "chr")
dat[, chr_length_cM := ifelse(parent_of_origin == "paternal", male_length_cM, female_length_cM)]
dat[, markers_per_cM := n_markers / chr_length_cM]

fwrite(dat, "results/chr_level_crossover_data_long.csv")

############################################################
# Minimum-data thresholds -- chromosomes/cells below these are
# EXCLUDED from model fitting and reported as "insufficient data"
# rather than given a broken/unstable estimate. Thresholds are
# deliberately conservative given today's findings (491 total
# events across 23 chromosomes x 2 origins x 2 treatments = many
# near-empty cells if not filtered).
############################################################

MIN_TOTAL_EVENTS_FOR_RATE   <- 10  # Part A: min total events (that origin) for a chromosome to get its own rate estimate
MIN_EVENTS_PER_GROUP        <- 5   # Part B: min events WITHIN EACH treatment group
MIN_EVENTS_PER_ORIGIN       <- 10  # Part C: min events for EACH of paternal AND maternal on that chromosome

total_by_chr_origin <- dat[, .(total_events = sum(n)), by = .(chr, parent_of_origin)]

message("Total events per chromosome x parent-of-origin:")
print(dcast(total_by_chr_origin, chr ~ parent_of_origin, value.var = "total_events"))

############################################################
# PART A: per-chromosome rate, paternal and maternal separately
# -- restricted to chromosomes with >= MIN_TOTAL_EVENTS_FOR_RATE
############################################################

run_rate_model <- function(origin) {

  eligible_chr <- total_by_chr_origin[
    parent_of_origin == origin & total_events >= MIN_TOTAL_EVENTS_FOR_RATE
  ]$chr

  excluded_chr <- setdiff(chr_ids, eligible_chr)
  if (length(excluded_chr) > 0) {
    message(origin, ": excluding chr ", paste(excluded_chr, collapse = ", "),
            " (< ", MIN_TOTAL_EVENTS_FOR_RATE, " total events) -- reported as insufficient data")
  }

  sub <- dat[parent_of_origin == origin & chr %in% eligible_chr]
  sub[, chr_f := factor(chr)]

  ref_chr <- if ("1" %in% levels(factor(sub$chr)) ) "1" else as.character(sort(eligible_chr)[1])
  sub[, chr_f := relevel(chr_f, ref = ref_chr)]

  fit <- glmmTMB(
    n ~ chr_f + offset(log(chr_length_cM)) + (1 | FATHER),
    data = sub,
    family = nbinom2
  )

  res <- tidy(fit, effects = "fixed")
  res <- res[grepl("^chr_f", res$term), ]
  res[, chr := as.integer(gsub("chr_f", "", term))]
  res[, p_fdr := p.adjust(p.value, method = "BH")]
  res[, parent_of_origin := origin]
  res[, reference_chr := ref_chr]

  excluded_dt <- if (length(excluded_chr) > 0) {
    data.table(chr = excluded_chr, parent_of_origin = origin, estimate = NA_real_,
               p.value = NA_real_, p_fdr = NA_real_, term = NA_character_,
               std.error = NA_real_, statistic = NA_real_, effect = NA_character_,
               component = NA_character_, reference_chr = ref_chr,
               note = "insufficient data")
  } else NULL

  rbindlist(list(res, excluded_dt), fill = TRUE)
}

message("Fitting per-chromosome rate models (relative to chr1)...")
rate_paternal <- run_rate_model("paternal")
rate_maternal <- run_rate_model("maternal")

rate_results <- rbindlist(list(rate_paternal, rate_maternal), fill = TRUE)
rate_results <- merge(
  rate_results,
  chr_length[, .(chr, n_markers)],
  by = "chr"
)
rate_results <- merge(
  rate_results,
  dat[, .(markers_per_cM = mean(markers_per_cM)), by = .(chr, parent_of_origin)],
  by = c("chr", "parent_of_origin")
)

setorder(rate_results, parent_of_origin, p_fdr)
fwrite(rate_results, "results/chr_rate_vs_chr1_results.csv")

message("\n=== PART A: chromosomes with significantly different RATE than chr1 (FDR<0.05) ===")
print(rate_results[p_fdr < 0.05, .(chr, parent_of_origin, estimate, p.value, p_fdr, n_markers, markers_per_cM)])
message("(Low markers_per_cM alongside a 'hit' here should be treated as a candidate map-inflation artifact, not confirmed biology -- see chr8 caveat from earlier.)")

############################################################
# PART B: per-chromosome Treatment effect (paternal + maternal)
############################################################

run_treatment_test <- function(cc, origin) {

  sub <- dat[chr == cc & parent_of_origin == origin]

  # explicit, robust group totals -- avoids silent issues if Treatment
  # has unused factor levels or NA values
  events_by_trt <- sub[, .(total = sum(n, na.rm = TRUE)), by = .(Treatment)]
  events_by_trt <- events_by_trt[!is.na(Treatment)]

  message(sprintf("  chr%d %s -- group totals: %s", cc, origin,
          paste(sprintf("%s=%d", events_by_trt$Treatment, events_by_trt$total), collapse = ", ")))

  min_group_events <- if (nrow(events_by_trt) < 2) 0 else min(events_by_trt$total)

  if (min_group_events < MIN_EVENTS_PER_GROUP) {
    return(data.table(chr = cc, parent_of_origin = origin, p_value = NA_real_,
                       estimate = NA_real_, note = "insufficient data",
                       min_group_events = min_group_events))
  }

  fit <- tryCatch(
    glmmTMB(n ~ Treatment + (1 | FATHER), data = sub, family = nbinom2),
    error = function(e) NULL, warning = function(w) NULL
  )
  if (is.null(fit)) {
    fit <- tryCatch(
      glmmTMB(n ~ Treatment + (1 | FATHER), data = sub, family = poisson),
      error = function(e) NULL
    )
  }
  if (is.null(fit)) {
    return(data.table(chr = cc, parent_of_origin = origin, p_value = NA_real_,
                       estimate = NA_real_, note = "model failed to converge",
                       min_group_events = min_group_events))
  }

  res <- tidy(fit, effects = "fixed")
  trt_row <- res[grepl("Treatment", res$term), ]

  data.table(
    chr = cc,
    parent_of_origin = origin,
    estimate = if (nrow(trt_row) > 0) trt_row$estimate[1] else NA_real_,
    p_value  = if (nrow(trt_row) > 0) trt_row$p.value[1] else NA_real_,
    note = "ok",
    min_group_events = min_group_events
  )
}

message("\nFitting per-chromosome Treatment tests...")
treatment_results <- rbindlist(lapply(chr_ids, function(cc) {
  rbindlist(list(
    run_treatment_test(cc, "paternal"),
    run_treatment_test(cc, "maternal")
  ))
}))

treatment_results[, p_fdr := p.adjust(p_value, method = "BH"), by = parent_of_origin]
setorder(treatment_results, parent_of_origin, p_fdr)
fwrite(treatment_results, "results/chr_level_treatment_results.csv")

message("\n=== PART B: chromosomes with significant Treatment effect (FDR<0.05) ===")
print(treatment_results[p_fdr < 0.05])
message("(Paternal 'hits' are the biologically relevant test; maternal hits would be unexpected and worth scrutinizing as a possible confound/artifact, since treatment has no plausible mechanism to affect maternal meiosis.)")

############################################################
# PART C: per-chromosome paternal vs maternal (heterochiasmy) test
############################################################

run_sex_test <- function(cc) {

  events_by_origin <- total_by_chr_origin[chr == cc]
  pat_events <- events_by_origin[parent_of_origin == "paternal"]$total_events
  mat_events <- events_by_origin[parent_of_origin == "maternal"]$total_events
  pat_events <- if (length(pat_events) == 0) 0 else pat_events
  mat_events <- if (length(mat_events) == 0) 0 else mat_events

  if (pat_events < MIN_EVENTS_PER_ORIGIN || mat_events < MIN_EVENTS_PER_ORIGIN) {
    return(data.table(chr = cc, p_value = NA_real_, estimate = NA_real_,
                       note = "insufficient data",
                       paternal_events = pat_events, maternal_events = mat_events))
  }

  # matched-pairs design: each individual contributes exactly one
  # paternal count and one maternal count for this chromosome.
  # Rate-normalize each by the respective map length, then compare
  # with a paired Wilcoxon signed-rank test (robust, no convergence
  # issues, appropriate for this exact-pairing structure).
  sub <- dat[chr == cc]
  wide <- dcast(sub, SAMPLE_ID ~ parent_of_origin, value.var = c("n", "chr_length_cM"))

  wide[, paternal_rate := n_paternal / chr_length_cM_paternal]
  wide[, maternal_rate := n_maternal / chr_length_cM_maternal]

  wt <- tryCatch(
    wilcox.test(wide$paternal_rate, wide$maternal_rate, paired = TRUE),
    error = function(e) NULL
  )
  if (is.null(wt)) {
    return(data.table(chr = cc, p_value = NA_real_, estimate = NA_real_,
                       note = "test failed",
                       paternal_events = pat_events, maternal_events = mat_events))
  }

  data.table(
    chr = cc,
    estimate = median(wide$paternal_rate - wide$maternal_rate, na.rm = TRUE),
    p_value = wt$p.value,
    note = "ok (paired Wilcoxon, rate difference)",
    paternal_events = pat_events, maternal_events = mat_events
  )
}

message("\nFitting per-chromosome paternal-vs-maternal (heterochiasmy) tests...")
sex_results <- rbindlist(lapply(chr_ids, run_sex_test))
sex_results[, p_fdr := p.adjust(p_value, method = "BH")]
setorder(sex_results, p_fdr)
fwrite(sex_results, "results/chr_level_heterochiasmy_results.csv")

message("\n=== PART C: chromosomes with significant paternal vs maternal rate difference (FDR<0.05) ===")
print(sex_results[p_fdr < 0.05])

message("\n\nAll done. Saved:")
message("  results/chr_rate_vs_chr1_results.csv")
message("  results/chr_level_treatment_results.csv")
message("  results/chr_level_heterochiasmy_results.csv")
