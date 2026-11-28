# Genomics analyses used in the paper (revision, November 2026)

Scripts for the whole-genome analyses added or revised for the manuscript. Upstream processing
(alignment, GATK joint genotyping) is in [variantcalling](https://github.com/alicegodden/variantcalling).
The joint SNP VCF is `SNPSonly_362merged.recode.vcf.gz`; treatment lists are `popF1S.txt`, `popF1L.txt`,
`popF3S.txt`, `popF3L.txt` (one sample per line).

| Folder / script | What it does | Paper |
|---|---|---|
| `fst_tajimasD/fig_fst_tajimasD_by_treatment.R` | Genome-wide weighted FST (100 kb) with Tajima's D per treatment, F1 and F3 in one figure; SAT vs LAT Tajima's D correlation | Supplementary Fig. 3 |
| `fst_tajimasD/fig2_chromosome_views.R` | Chromosomes 4, 10, 24: FST, Tajima's D per treatment, genes in top-1% windows | Fig. 2 |
| `fst_tajimasD/update_SuppDataFile1_tajimasD.R` | Genes in top-1% FST windows with per-treatment Tajima's D and shared-window flag | Supplementary Data File 1 |
| `transmission_test/build_pedigree_F0F1.R` | F0 parents and F1 offspring per family (from `recombination_hotspots/lepmap_pedigree.txt`) with SAT/LAT labels | input |
| `slurm/trd_extract.sub` (or `trd_extract_bychr.sub` for large VCFs) | Per family: SNPs informative for paternal (sire het, dam hom) and maternal transmission | input |
| `transmission_test/trd_analysis.R` | Inherited parental haplotypes in 100 kb windows; SAT vs LAT test with within-family label permutation; maternal control | Results; Supplementary Fig. 6A |
| `transmission_test/trd_power.R` | Power of the transmission test by simulating haploid selection on the observed families | Results; Supplementary Fig. 6B |
| `drift_genedrop/build_pedigree_F0F3_from_xlsx.py` | F0→F3 breeding pedigree (571 fish) from `python/pedigree/plotpedigree/simple_pedigree_with_files_dec.xlsx` | input |
| `drift_genedrop/genedrop_F3_drift.R` | Pedigree coancestry and gene-drop simulations: FST expected from drift alone, F1 and F3 | Results; Supplementary Fig. 5 |
| `variants_vs_expression/fst_by_expression_test.R` | Are DE genes in the most divergent windows? (Fisher, length-adjusted logistic, permutation, jackknife) | Results |
| `variants_vs_expression/supp_fig_variant_expression.R` | Genes with nominal high-impact variants that are also DE | Supplementary Fig. 7 |
| `slurm/` | SLURM job scripts (Tajima's D per treatment, extraction, gene-drop, power) | — |

## Order to run

1. `sbatch slurm/tajD_bytrt.sub`, then the `fst_tajimasD/` scripts.
2. `Rscript transmission_test/build_pedigree_F0F1.R` → `sbatch slurm/trd_extract.sub` →
   `Rscript transmission_test/trd_analysis.R` → `sbatch slurm/trd_power.sub`.
3. `python drift_genedrop/build_pedigree_F0F3_from_xlsx.py <xlsx>` → `sbatch slurm/genedrop.sub`.

Each script lists its inputs and outputs at the top. R ≥ 4.1 with ggplot2 and patchwork; jsonlite only
for `build_pedigree_F0F3.R`; Python 3 with openpyxl for the pedigree builder.
