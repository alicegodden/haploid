# TE transmission test, F0 -> F1
# Does the treatment change how often offspring carry PATERNAL insertions,
# relative to MATERNAL ones (the control)? Selection among sperm can only act
# on paternal insertions, so the key term is treatment x origin.

library(lme4)
library(emmeans)

d <- read.csv("transmission_counts.csv")
d$treatment <- relevel(factor(d$treatment), ref = "SAT")
d$origin    <- relevel(factor(d$origin),    ref = "maternal")
d$batch     <- factor(d$batch)
d$log_calls <- as.numeric(scale(log(d$offspring_calls)))

# Sanity checks first: carried fraction by origin, treatment and batch
d$frac <- d$n_carried / d$n_sites
print(aggregate(frac ~ origin + treatment + batch, data = d, FUN = mean))

m <- glmer(cbind(n_carried, n_sites - n_carried) ~
             treatment * origin + log_calls + batch +
             (1 | family) + (1 | offspring),
           family = binomial, data = d,
           control = glmerControl(optimizer = "bobyqa"))
summary(m)

# LAT vs SAT odds ratio for each origin (always LAT / SAT, whatever the levels)
emm <- emmeans(m, ~ treatment | origin)
contrast(emm, list(LAT_vs_SAT = c(SAT = -1, LAT = 1)), type = "response")

# The test that matters: is the LAT-SAT difference different for paternal vs maternal?
# That is the interaction coefficient, reported as a ratio of odds ratios.
b  <- fixef(m)["treatmentLAT:originpaternal"]
se <- sqrt(vcov(m)["treatmentLAT:originpaternal", "treatmentLAT:originpaternal"])
cat(sprintf("Ratio of odds ratios (paternal vs maternal LAT/SAT effect): %.3f, 95%% CI %.3f-%.3f, P = %.3g\n",
            exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se))))
