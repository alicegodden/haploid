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

