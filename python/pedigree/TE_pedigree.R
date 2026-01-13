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
  deleted ~ treatment * transition +
    offset(log(total_TEs)) +
    (1 | family),
  family = nbinom2,
  data = df
)

# modelling retained TEs
m_retained <- glmmTMB(
  retained ~ treatment * transition +
    offset(log(total_TEs)) +
    (1 | family),
  family = nbinom2,
  data = df
)

# modelling gained TEs
m_gained <- glmmTMB(
  gained ~ treatment * transition +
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
  deleted ~ treatment * transition +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~ 1,
  family = nbinom2,
  data = df
)

# retained
m_retained_zi <- glmmTMB(
  retained ~ treatment * transition +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~ 1,
  family = nbinom2,
  data = df
)

# gained
m_gained_zi <- glmmTMB(
  gained ~ treatment * transition +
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
  deleted ~ treatment * transition +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~1,
  family = nbinom2,
  data = df
)

m_gained <- glmmTMB(
  gained ~ treatment * transition +
    offset(log(total_TEs)) +
    (1 | family),
  ziformula = ~1,
  family = nbinom2,
  data = df
)

m_retained <- glmmTMB(
  retained ~ treatment * transition +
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
    ~ treatment | transition,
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
  formula <- as.formula(paste(response_var, "~ treatment * transition + offset(log(total_TEs)) + (1 | family)"))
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
models_retained <- fit_models("retained")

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
best_retained <- models_retained[[aic_retained$model_name[aic_retained$best_model == "BEST"]]]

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
  emm <- emmeans(model, ~ treatment | transition, type = "response")
  as.data.frame(emm) %>% 
    # 'response' here is the numeric predicted mean from emmeans
    rename(rate = response) %>% 
    mutate(
      outcome = outcome_label,
      transition_treatment = paste0(transition, "_", treatment)
    ) %>%
    select(outcome, transition, treatment, transition_treatment, rate, SE, df, asymp.LCL, asymp.UCL)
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

p <- ggplot(pred_all, aes(x = transition_treatment, y = outcome, fill = rate_safe)) +
  geom_tile(color = "grey85") +
  scale_fill_gradientn(
    colours = rb_cols,
    trans   = "log10",
    breaks  = trans_breaks("log10", function(x) 10^x),
    labels  = label_number(accuracy = 0.01)
  ) +
  labs(
    x = "Transition + Treatment",
    y = NULL,
    fill = "Predicted rate (log10)",
    title = "Model-adjusted TE event rates (best models)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave("TE_model_heatmap.png", p, width = 8, height = 3.8, dpi = 300)
print(p)

# ---- (Optional) Facet by outcome (three small heatmaps) ----
p_facet <- ggplot(pred_all, aes(x = transition_treatment, y = outcome, fill = rate_safe)) +
  geom_tile(color = "grey85") +
  facet_wrap(~ outcome, ncol = 1, scales = "free_y") +
  scale_fill_gradientn(
    colours = rb_cols,
    trans   = "log10",
    breaks  = trans_breaks("log10", function(x) 10^x),
    labels  = label_number(accuracy = 0.01)
  ) +
  labs(x = "Transition + Treatment", y = NULL, fill = "Predicted rate (log10)",
       title = "Model-adjusted TE event rates by outcome") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"))

ggsave("TE_model_heatmap_facet.png", p_facet, width = 8, height = 9, dpi = 300)

