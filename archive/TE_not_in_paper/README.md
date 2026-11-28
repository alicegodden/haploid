# Archived: transposable element (TE) analyses — not used in the paper

These scripts and outputs analysed non-reference TE insertions called with RetroSeq, and an earlier
de novo assembly / RepeatMasker approach. They are **not** part of the published analysis. They are kept
here, unchanged, so the work is documented and reusable.

## Why the TE results were removed from the paper

Quality checks during revision showed that the TE calls could not support conclusions about TE gain,
retention or removal between treatments:

1. **Insertions were not inherited.** Matching insertion calls between F0 parents and their F1 offspring
   found essentially none, and window-based matching showed parent and offspring calls barely overlap.
   A real insertion carried by a parent should appear in about half of its offspring, so most calls are
   unlikely to be real insertions.
2. **Calls depended on library preparation.** Siblings sequenced with different library types
   (PCR-free on HiSeq X vs LITE on NovaSeq) disagreed far more than siblings sequenced the same way.
   Library type is partly confounded with generation, so it can mimic insertions being gained or lost.
3. **Low coverage, individual calling.** At ~5x coverage, RetroSeq calls each sample separately and misses
   true insertions and calls false ones at different rates per sample, which is large relative to the
   treatment differences of interest.
4. **Outliers.** The largest difference in insertion counts (~18-fold) was driven by a single sample.
5. **The treatment effect was a modelling artefact.** The apparent SAT vs LAT difference in insertion
   transmission (P = 0.007) came from a model that ignored overdispersion (dispersion ~9.7); with an
   observation-level random effect it was no longer significant (`te_transmission_test/`).
6. **Depth normalisation does not fix it.** Normalising by depth changes how many calls a sample receives,
   not whether the calls are real or inherited.

A future TE study would need a caller designed for low-coverage population data that pools evidence
across samples (e.g. PoPoolationTE2), consistent library preparation, or long-read sequencing of
parent–offspring trios.

## Contents

| Folder | What it was |
|---|---|
| `python_TE/` | RetroSeq post-processing: filtering (GQ, FL), coverage, chromosomal enrichment, feature and TE-family heatmaps, SnpEff/VEP consequences |
| `TE_pedigree_GLMM/` | TE gained / retained / deleted between generations by family and treatment (zero-inflated negative binomial GLMMs), model outputs and heatmaps; `mergedfiles_TEs/` heatmaps from merged RetroSeq VCFs |
| `te_transmission_test/` | Parent–offspring transmission of TE calls and the overdispersion-corrected binomial GLMM that showed no treatment effect |
| `repeatmasker/` | De novo assembly (MEGAHIT) + RepeatMasker repeat landscapes |
| `repeatlandscape.R` | GLMs and repeat-landscape plots from RepeatMasker `.divsum` files |
