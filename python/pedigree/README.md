# TE Pedigree Analysis - Publication Data Package

## Overview
This directory contains the complete analysis of transposable element (TE) dynamics across generations in a haploid selection study. The analysis employs zero-inflated negative binomial generalized linear mixed models (GLMMs) with family as a random effect.

## Analysis files

### 1. **Raw Data** (Essential)
- **`TE_family_GLMM_counts.csv`** – Input dataset containing:
  - `family`: Family identifier
  - `transition`: Generation transition (F0_F1, F1_F3)
  - `treatment`: Treatment group (LAT, SAT)
  - `TE_family`: TE family classification (DNA, LINE, LTR, RC, SINE, SATELLITE)
  - `deleted`, `gained`, `retained`: TE event counts
  - `total_TEs`: Offset variable


---

### 2. **Statistical Results**
- **`GLMM_all_models_AIC_summary.csv`** – Model selection summary
  - Compares candidate models (Poisson, NB1, NB2 ± zero-inflation)
  - AIC and delta-AIC values
  - Identifies best-fitting model for each outcome
  
  **Include in:** Main text Table or Supplementary Materials

- **`TE_GLMM_contrasts_best_models.csv`** – Primary statistical contrasts
  - LAT vs. SAT treatment comparisons
  - By transition and outcome (Deleted/Gained/Retained)
  - Ratio estimates, p-values, significance indicators
  
  **Include in:** Main text Table

- **`TE_GLMM_contrasts_t.csv`** – Detailed contrasts stratified by TE family
  - All pairwise contrasts by transition and TE family
  - More granular breakdown for Methods/Supplementary
  
  **Include in:** Supplementary Materials

---

### 3. **Visualizations** (Essential)
- **`TE_model_heatmap_by_generation.png`** – Primary figure
  - Predicted TE event rates by generation, treatment, and outcome
  - Faceted by transition (F0_F1, F1_F3)
  - Color scale indicates rank (1 = least, 6 = most TE events)
  - Significance stars overlay (p < 0.05)
  

- **`TE_model_heatmap_generation_outcome.png`** – Alternative layout
  - Single-panel view combining generation and outcome
  - Same data as heatmap_by_generation
  

- **`TE_model_heatmap_facet.png`** – Faceted by outcome
  - All transitions/treatments/families in one view
  - Useful for TE family-level patterns
  


---

### 4. **Code & Reproducibility** (Strongly Recommended)
- **`TE_pedigree.R`** – Complete R script
  - Model fitting for all candidate models
  - AIC comparison and model selection
  - Contrasts and predictions via emmeans
  - Heatmap generation
  - Add to: GitHub repository or journal supplementary code repository

**Requirements:**
- R packages: `glmmTMB`, `emmeans`, `dplyr`, `readr`, `ggplot2`, `RColorBrewer`, `scales`, `performance`
- R version: ≥ 4.0

---

## Optional/Supporting Files

- `TE_GLMM_contrasts_sameFamily.csv` – Same-family within-treatment contrasts (reference only)
- `TE_model_predictions_perTEfamily.csv` – Predicted rates by TE family (detailed breakdown)
- `GLMM_model_diagnostics_summary.csv` – Overdispersion and zero-inflation tests
- `TE_model_heatmap.png` – Compact heatmap view (reference)

---

## Files

- [ ] `TE_family_GLMM_counts.csv` (raw data)
- [ ] `GLMM_all_models_AIC_summary.csv` (model selection)
- [ ] `TE_GLMM_contrasts_best_models.csv` (main contrasts)
- [ ] `TE_model_heatmap_by_generation.png` (main figure)
- [ ] `TE_pedigree.R` (reproducible code)
- [ ] `TE_GLMM_contrasts_t.csv` (detailed contrasts by TE family)
- [ ] `TE_model_heatmap_facet.png` (TE family breakdown)
- [ ] `GLMM_model_diagnostics_summary.csv` (model validation)

---

## Methods Summary (for journal submission)

**Statistical Approach:**
Counts of TE deletions and gains were analyzed using zero-inflated negative binomial GLMMs, while TE retention counts were analyzed using standard negative binomial models. All models included `family` as a random intercept and log(total TE count) as an offset. Fixed effects were treatment, transition, and TE family. Model adequacy was confirmed via AIC comparison and zero-inflation diagnostics. Predicted rates and pairwise contrasts were estimated at response scale using the `emmeans` package.

**Best Models Selected:**
- Deleted TEs: NB2 + zero-inflation (AIC ≈ 5068)
- Gained TEs: NB2 + zero-inflation (AIC ≈ 4780)
- Retained TEs: Poisson (AIC ≈ 190)
