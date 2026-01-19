# Title: Pedigree analysis TE's by family - GLMM
# Author: Dr. Alice M. Godden

library(glmmTMB)
library(emmeans)
library(dplyr)

df <- read.csv("TE_family_GLMM_counts.csv")

# Optional but recommended:
df$total_TEs <- df$retained + df$deleted + df$gained


# modelling deleted TEs
m_deleted <- glmmTMB(
  deleted ~ treatment * transition * TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  family = nbinom2,
  data = df
)

# modelling retained TEs
m_retained <- glmmTMB(
  retained ~ treatment * transition * TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  family = nbinom2,
  data = df
)

# modelling gained TEs
m_gained <- glmmTMB(
  gained ~ treatment * transition * TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  family = nbinom2,
  data = df
)


# contrasts - deleted
emm_del <- emmeans(
  m_deleted,
  ~ treatment | transition,
  type = "response"
)

del_table <- contrast(
  emm_del,
  method = "pairwise",
  by = "transition"
)

summary(del_table)

# contrasts - retained

emm_ret <- emmeans(
  m_retained,
  ~ treatment | transition,
  type = "response"
)

ret_table <- contrast(
  emm_ret,
  method = "pairwise",
  by = "transition"
)

summary(ret_table)


# contrasts - gained
emm_gan <- emmeans(
  m_gained,
  ~ treatment | transition,
  type = "response"
)

gan_table <- contrast(
  emm_gan,
  method = "pairwise",
  by = "transition"
)

summary(gan_table)

# one output table
deleted_out <- summary(del_table) %>%
  mutate(response = "Deleted")

retained_out <- summary(ret_table) %>%
  mutate(response = "Retained")

gained_out <- summary(gan_table) %>%
  mutate(response = "Gained")

final_table <- bind_rows(deleted_out, retained_out, gained_out)

write.csv(final_table,
          "TE_GLMM_generation_treatment_contrasts.csv",
          row.names = FALSE)


# check for overdispersion

summary(m_deleted)
summary(m_retained)
summary(m_gained)

performance::check_overdispersion(m_deleted)
performance::check_zeroinflation(m_deleted)


# need ZINB zero inflated neg binomial
# deleted
m_deleted_zi <- glmmTMB(
  deleted ~ treatment * transition * TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~ 1,
  family = nbinom2,
  data = df
)

# retained
m_retained_zi <- glmmTMB(
  retained ~ treatment + transition + TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~ 1,
  family = nbinom2,
  data = df
)

# gained
m_gained_zi <- glmmTMB(
  gained ~ treatment * transition * TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~ 1,
  family = nbinom2,
  data = df
)

AIC(m_deleted, m_deleted_zi)
AIC(m_retained, m_retained_zi)
AIC(m_gained, m_gained_zi)

performance::check_zeroinflation(m_deleted_zi)
performance::check_overdispersion(m_deleted_zi)


#Counts of TE deletions and gains exhibited excess zeros and were therefore analysed using zero-inflated negative binomial generalized linear mixed models, with family included as a random effect and total TE count used as an offset. Model adequacy was confirmed using AIC comparison and zero-inflation diagnostics. Counts of retained TEs did not show zero inflation and were analysed using standard negative binomial mixed models.


m_deleted <- glmmTMB(
  deleted ~ treatment * transition * TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~1,
  family = nbinom2,
  data = df
)

m_gained <- glmmTMB(
  gained ~ treatment * transition * TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~1,
  family = nbinom2,
  data = df
)

m_retained <- glmmTMB(
  retained ~ treatment + transition + TE_family +
    offset(log(total_TEs)) +
    (1 | family),
  family = nbinom2,
  data = df
)

# generate output table of comparisons
library(emmeans)

get_contrasts <- function(model, response_name) {
  emm <- emmeans(
    model,
    ~ treatment | transition + TE_family,
    type = "response"
  )
  as.data.frame(
    contrast(emm, "pairwise", by = "transition")
  ) |>
    transform(response = response_name)
}

deleted_tab  <- get_contrasts(m_deleted,  "deleted")
retained_tab <- get_contrasts(m_retained, "retained")
gained_tab   <- get_contrasts(m_gained,   "gained")

final_table <- rbind(deleted_tab, retained_tab, gained_tab)

write.csv(final_table, "TE_GLMM_contrasts_t.csv", row.names = FALSE)

# supporting the use of each model

# =========================
# Load libraries
# =========================
library(glmmTMB)
library(emmeans)
library(dplyr)
library(readr)

# -------------------------
# 1) Fit all candidate models for each response
# -------------------------
fit_models <- function(response_var) {
  formula <- as.formula(paste(response_var, "~ treatment * transition * TE_family + offset(log(total_TEs)) + (1 | family)"))
  list(
    Poisson      = glmmTMB(formula, family = poisson, data = df),
    Poisson_ZI   = glmmTMB(formula, family = poisson, ziformula = ~1, data = df),
    NB1          = glmmTMB(formula, family = nbinom1, data = df),
    NB1_ZI       = glmmTMB(formula, family = nbinom1, ziformula = ~1, data = df),
    NB2          = glmmTMB(formula, family = nbinom2, data = df),
    NB2_ZI       = glmmTMB(formula, family = nbinom2, ziformula = ~1, data = df)
  )
}

models_deleted  <- fit_models("deleted")
models_gained   <- fit_models("gained")

# For retained, use simpler model structure (treatment + transition + TE_family without full 3-way)
# due to sparse data in this outcome
fit_models_retained <- function(response_var) {
  formula <- as.formula(paste(response_var, "~ treatment + transition + TE_family + offset(log(total_TEs)) + (1 | family)"))
  list(
    Poisson      = glmmTMB(formula, family = poisson, data = df),
    Poisson_ZI   = glmmTMB(formula, family = poisson, ziformula = ~1, data = df),
    NB1          = glmmTMB(formula, family = nbinom1, data = df),
    NB1_ZI       = glmmTMB(formula, family = nbinom1, ziformula = ~1, data = df),
    NB2          = glmmTMB(formula, family = nbinom2, data = df),
    NB2_ZI       = glmmTMB(formula, family = nbinom2, ziformula = ~1, data = df)
  )
}

models_retained <- fit_models_retained("retained")

# -------------------------
# 2) Collect AIC values for all models
# -------------------------
collect_aic <- function(models, response_name) {
  tibble(
    response = response_name,
    model_name = names(models),
    AIC = sapply(models, AIC)
  ) %>%
    arrange(AIC) %>%
    mutate(delta_AIC = AIC - min(AIC),
           best_model = if_else(delta_AIC == 0, "BEST", ""))
}

aic_deleted  <- collect_aic(models_deleted, "deleted")
aic_gained   <- collect_aic(models_gained, "gained")
aic_retained <- collect_aic(models_retained, "retained")

model_info <- bind_rows(aic_deleted, aic_gained, aic_retained)

# Save summary table
write_csv(model_info, "GLMM_all_models_AIC_summary.csv")

# Print summary
print(model_info)

# -------------------------
# 3) Select best models
# -------------------------
best_deleted  <- models_deleted[[aic_deleted$model_name[aic_deleted$best_model == "BEST"]]]
best_gained   <- models_gained[[aic_gained$model_name[aic_gained$best_model == "BEST"]]]

# For retained, select by lowest AIC (removing NAs)
aic_retained_clean <- aic_retained[!is.na(aic_retained$AIC), ] %>% arrange(AIC)
best_retained <- models_retained[[aic_retained_clean$model_name[1]]]

# -------------------------
# 4) Generate contrasts from best models
# -------------------------
get_contrasts <- function(model, response_name) {
  emm <- emmeans(model, ~ treatment | transition, type = "response")
  as.data.frame(contrast(emm, "pairwise", by = "transition")) |>
    transform(response = response_name)
}

deleted_tab  <- get_contrasts(best_deleted,  "deleted")
gained_tab   <- get_contrasts(best_gained,   "gained")
retained_tab <- get_contrasts(best_retained, "retained")

final_table <- bind_rows(deleted_tab, gained_tab, retained_tab)

# Save contrasts table
write_csv(final_table, "TE_GLMM_contrasts_best_models.csv")

cat("\nSummary of all models saved as GLMM_all_models_AIC_summary.csv")
cat("\nContrasts from best models saved as TE_GLMM_contrasts_best_models.csv\n")


# heatmaps

# Libraries
library(emmeans)
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(scales)

# ---- Helper: get predictions from a fitted model ----
# Keeps numeric predictions as 'rate' and adds an 'outcome' label
get_predictions <- function(model, outcome_label) {
  emm <- emmeans(model, ~ treatment | transition + TE_family, type = "response")
  as.data.frame(emm) %>% 
    # 'response' here is the numeric predicted mean from emmeans
    rename(rate = response) %>% 
    mutate(
      outcome = outcome_label,
      transition_treatment_family = paste0(transition, "_", treatment, "_", TE_family)
    ) %>%
    select(outcome, transition, treatment, TE_family, transition_treatment_family, rate, SE, df, asymp.LCL, asymp.UCL)
}

# ---- Use your best models (already fitted) ----
# m_deleted : NB2 + ZI
# m_gained  : NB2 + ZI
# m_retained: Poisson   (if you kept the NB2 earlier, use the Poisson best model object here)

pred_deleted  <- get_predictions(m_deleted,  "deleted")
pred_gained   <- get_predictions(m_gained,   "gained")
pred_retained <- get_predictions(m_retained, "retained")

pred_all <- bind_rows(pred_deleted, pred_gained, pred_retained)

# If you want "rates per TE" rather than "predicted means at avg offset":
# You can remove the offset effect by dividing by exp(mean(log(total_TEs))) for each group,
# or re-estimate via emmeans with offset = 0 in the reference grid (advanced). 
# For most purposes, the contrasts (ratios) are unchanged; the heatmap here shows predicted means.

# ---- Safe log scaling (avoid zeros) ----
# emmeans predictions from log-link models should be > 0, but guard anyway:
min_pos <- min(pred_all$rate[pred_all$rate > 0], na.rm = TRUE)
pred_all <- pred_all %>% mutate(rate_safe = pmax(rate, min_pos / 10))

# ---- Plot: one compact heatmap (y = outcome; x = transition+treatment) ----
rb_cols <- rev(brewer.pal(11, "RdBu"))  # Blue (low) -> White -> Red (high)

p <- ggplot(pred_all, aes(x = transition_treatment_family, y = outcome, fill = rate_safe)) +
  geom_tile(color = "grey85") +
  scale_fill_gradientn(
    colours = rb_cols,
    trans   = "log10",
    breaks  = trans_breaks("log10", function(x) 10^x),
    labels  = label_number(accuracy = 0.01)
  ) +
  labs(
    x = "Transition + Treatment + TE_family",
    y = NULL,
    fill = "Predicted rate (log10)",
    title = "Model-adjusted TE event rates (best models)"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7)
  )

ggsave("TE_model_heatmap.png", p, width = 14, height = 3.8, dpi = 300)
print(p)

# ---- (Optional) Facet by outcome (three small heatmaps) ----
p_facet <- ggplot(pred_all, aes(x = transition_treatment_family, y = outcome, fill = rate_safe)) +
  geom_tile(color = "grey85") +
  facet_wrap(~ outcome, ncol = 1, scales = "free_y") +
  scale_fill_gradientn(
    colours = rb_cols,
    trans   = "log10",
    breaks  = trans_breaks("log10", function(x) 10^x),
    labels  = label_number(accuracy = 0.01)
  ) +
  labs(x = "Transition + Treatment + TE_family", y = NULL, fill = "Predicted rate (log10)",
       title = "Model-adjusted TE event rates by outcome") +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        strip.text = element_text(face = "bold"))

ggsave("TE_model_heatmap_facet.png", p_facet, width = 14, height = 10, dpi = 300)

# ---- Additional heatmaps: generation (transition) on x, treatment on y ----
# Build predictions averaged over TE family (so we show overall rates by outcome)
get_predictions_gen <- function(model, outcome_label) {
  emm <- emmeans(model, ~ treatment | transition, type = "response")
  as.data.frame(emm) %>%
    rename(rate = response) %>%
    mutate(
      outcome = outcome_label,
      transition = as.character(transition),
      treatment = as.character(treatment)
    ) %>%
    select(outcome, transition, treatment, rate, SE, df, asymp.LCL, asymp.UCL)
}

pred_deleted_gen  <- get_predictions_gen(m_deleted,  "Deleted")
pred_gained_gen   <- get_predictions_gen(m_gained,   "Gained")
pred_retained_gen <- get_predictions_gen(m_retained, "Retained")

pred_all_gen <- bind_rows(pred_deleted_gen, pred_gained_gen, pred_retained_gen)

# Safe small positive value
min_pos_gen <- min(pred_all_gen$rate[pred_all_gen$rate > 0], na.rm = TRUE)
pred_all_gen <- pred_all_gen %>% mutate(rate_safe = pmax(rate, min_pos_gen / 10))

# Order outcomes
pred_all_gen$outcome <- factor(pred_all_gen$outcome, levels = c("Deleted", "Gained", "Retained"))

# Determine significance stars from best-model contrasts (LAT vs SAT)
if (file.exists("TE_GLMM_contrasts_best_models.csv")) {
  contrasts_best <- readr::read_csv("TE_GLMM_contrasts_best_models.csv", show_col_types = FALSE)
  contrasts_best <- contrasts_best %>%
    mutate(sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""
    ))
} else {
  contrasts_best <- tibble(transition = character(), response = character(), p.value = numeric(), sig = character())
}

# Compute color limits using full data range on log scale (no quantiles to maximize spread)
rng_log <- range(log10(pred_all_gen$rate_safe), na.rm = TRUE)
rng <- 10^rng_log

# Prepare contrasts for case-insensitive join and significance stars
if (nrow(contrasts_best) > 0) {
  contrasts_best <- contrasts_best %>%
    mutate(response_l = tolower(response), transition = as.character(transition))
} else {
  contrasts_best <- tibble(transition = character(), response = character(), p.value = numeric(), sig = character(), response_l = character())
}

# Add lowercase outcome for joining
pred_all_gen <- pred_all_gen %>% mutate(outcome_l = tolower(as.character(outcome)))

# Prepare significance labels: place star on the LAT tile for each transition/outcome
sig_df <- pred_all_gen %>%
  filter(treatment == "LAT") %>%
  left_join(contrasts_best %>% select(transition, response_l, sig), by = c("transition" = "transition", "outcome_l" = "response_l"))

# Transform rates WITHOUT log10 for direct rate comparison
# Use rank-based color assignment: each unique rate gets its own distinct color
pred_all_gen <- pred_all_gen %>%
  mutate(rate_display = rate_safe) %>%  # Use raw rates, not log10
  group_by(transition) %>%
  mutate(rate_rank = rank(rate_display)) %>%
  ungroup()

# Create a discontinuous palette with blues and purples first for visibility
palette_colors <- unique(c(
  "#0033CC", "#0066FF", "#3366FF", "#6633CC", "#9933FF",  # Blues and purples first
  brewer.pal(11, "Spectral"),  # Red → Orange → Yellow → Cyan
  brewer.pal(9, "Set1"), 
  brewer.pal(8, "Dark2")
))

# Create discrete bins from rate_display: one color per unique rate value within each transition
pred_all_gen <- pred_all_gen %>%
  group_by(transition) %>%
  mutate(n_unique = n_distinct(rate_display),
         rate_bin = as.character(rank(rate_display))) %>%  # Rank within each transition
  ungroup()

# Create color mapping: each bin gets a unique color
n_bins <- max(as.numeric(pred_all_gen$rate_bin))
if (length(palette_colors) < n_bins) {
  palette_colors <- rep(palette_colors, length.out = n_bins)
}
color_map <- setNames(palette_colors[1:n_bins], as.character(1:n_bins))

# Plot: facet by transition (F0_F1, F1_F3), x = outcome, y = treatment
p_gen <- ggplot(pred_all_gen, aes(x = outcome, y = treatment, fill = rate_bin)) +
  geom_tile(color = "grey30", linewidth = 1) +
  facet_wrap(~ transition, nrow = 1) +
  scale_fill_manual(values = color_map, name = "Predicted rate bin (log10)") +
  geom_text(data = sig_df, aes(x = outcome, y = treatment, label = sig), inherit.aes = FALSE, color = "white", size = 6, vjust = 0.5, fontface = "bold") +
  labs(x = NULL, y = "Treatment",
       title = "Predicted TE event rates by generation, treatment and outcome",
       caption = "Color scale: 1 = Least TE mutations, 6 = Most TE mutations") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold"),
        axis.text.y = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        legend.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.position = "right")

ggsave("TE_model_heatmap_by_generation.png", p_gen, width = 8, height = 3.5, dpi = 300)
print(p_gen)

# Alternative layout: single panel with generation+outcome on x-axis
pred_all_gen <- pred_all_gen %>% mutate(xvar = paste0(transition, "_", outcome))
sig_df_comb <- pred_all_gen %>%
  filter(treatment == "LAT") %>%
  left_join(contrasts_best %>% select(transition, response_l, sig), by = c("transition" = "transition", "outcome_l" = "response_l"))

p_comb <- ggplot(pred_all_gen, aes(x = xvar, y = treatment, fill = rate_bin)) +
  geom_tile(color = "grey30", linewidth = 1) +
  scale_fill_manual(values = color_map, name = "Predicted rate bin (log10)") +
  geom_text(data = sig_df_comb, aes(x = xvar, y = treatment, label = sig), inherit.aes = FALSE, color = "white", size = 5, vjust = 0.5, fontface = "bold") +
  labs(x = "Generation_Outcome", y = "Treatment",
       title = "Predicted TE event rates by generation and outcome",
       caption = "Color scale: 1 = Least TE mutations, 6 = Most TE mutations") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8, face = "bold"),
        axis.text.y = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        legend.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"))

ggsave("TE_model_heatmap_generation_outcome.png", p_comb, width = 10, height = 3.5, dpi = 300)
print(p_comb)

