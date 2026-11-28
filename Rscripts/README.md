# R scripts: haploid selection in zebrafish sperm

R scripts and notebooks used for the analyses and figures in:

> Godden, A. M., Alavioon, G., [authors], Francis, R. & Immler, S. *Haploid selection in sperm drives positive selection and regulates transposon insertions.* [Journal, year, DOI — add on publication]

Upstream processing (read alignment, GATK variant calling, RetroSeq TE calling, nf-core/rnaseq) is in the [main repository](https://github.com/alicegodden/haploid) and [variantcalling](https://github.com/alicegodden/variantcalling).

## Scripts

| Script | What it does | Main inputs | Outputs / paper figures |
|---|---|---|---|
| `fst_tajD_goterms.R` | Identifies the top 1% most diverged 100 kb windows (genome-wide F<sub>ST</sub>), tests per-chromosome enrichment, lists the genes in those windows, runs GO enrichment against a background of all genes in tested windows, and plots Tajima's D and F<sub>ST</sub> for chromosomes 4, 10 and 24 | vcftools `.windowed.weir.fst` and `.Tajima.D` files (F1, F3; SAT vs LAT); Ensembl GRCz11 release 107 GTF | Per-chromosome plots and A4 composite [Fig. X]; gene list [Suppl. Table X]; GO tables and bubble plots [Fig./Suppl. Fig. X] |
| `deseq2_paired.R` | Differential expression between SAT and LAT offspring with family as a blocking factor (`~ family + treatment`), for brain and testes in F1 and F3, with GO enrichment (clusterProfiler) | nf-core/rnaseq gene count matrices; sample manifest | DE gene tables, heatmaps, GO results [Fig. X] |
| `Haploid analyses.Rmd` | Main analysis notebook: [list: e.g. variant impact (SnpEff/VEP), TE insertion summaries and GLMMs, PCA] | [inputs] | [Figs. X–Y] |
| `rnaseq_analysis.Rmd` | [Earlier RNA-seq analysis (unpaired design); superseded by `deseq2_paired.R` — check and state] | [inputs] | [—] |
| `repeatlandscape.R` | GLM analyses and repeat landscapes from RepeatMasker output. Not used in the final paper; included for completeness | RepeatMasker `.out` / `.align` files | — |
| `transcriptome_genes.R` | Full RNA-seq and population-genomics pipeline: library QC, family-level and fish-level DESeq2 (testes and brain, F1 and F3), GO enrichment, the transcriptome figure and PCA; the overlap of DE genes with high-impact variant genes (not used in the paper) and with top-FST windows; genome-wide mean FST with a jackknife; FST and Tajima's D figures, including Fig. 2; Supplementary Data File 1 | nf-core salmon gene counts, high-impact variant gene lists, vcftools FST and Tajima's D files, GRCz11_107_genes.gtf | DE and GO tables, supplementary tables, Fig_transcriptome, SuppFig4_PCA, Fig_FST_TajimasD_F1_F3, Fig2_chromosome_views, Supplementary Data File 1, numbers_for_text.txt |

`archive/` holds earlier versions of scripts (e.g. `tajima_fst_plot.R`), kept for reference only.

## Requirements

R [version, e.g. 4.4.x]. Packages:

- CRAN: `ggplot2`, `dplyr` (≥ 1.1.0), `tidyr`, `ggrepel`, `patchwork`, `stringr`
- Bioconductor: `DESeq2`, `clusterProfiler`, `org.Dr.eg.db`, `enrichplot`

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "ggrepel", "patchwork", "stringr"))
install.packages("BiocManager")
BiocManager::install(c("DESeq2", "clusterProfiler", "org.Dr.eg.db", "enrichplot"))
```

Exact package versions are recorded in [`sessionInfo.txt` — add with `writeLines(capture.output(sessionInfo()), "sessionInfo.txt")`].

## Running the scripts

1. Download the GRCz11 release 107 annotation into the working directory:
   `https://ftp.ensembl.org/pub/release-107/gtf/danio_rerio/Danio_rerio.GRCz11.107.gtf.gz`
2. Place the input files (see table) in the same directory, or edit the file paths in the **Settings** block at the top of each script.
3. Start a fresh R session (Session → Restart R). Bioconductor packages mask some `dplyr` functions; the scripts guard against this, but a clean session avoids surprises.
4. Run each script from top to bottom. Outputs are written to the working directory.

## Notes on methods

- **Divergent windows:** 100 kb windows with ≥ 10 variants; the top 1% of weighted F<sub>ST</sub> genome-wide is called divergent. Negative weighted F<sub>ST</sub> (estimator noise) is used as an empirical null: the number of windows at or below −cutoff estimates false positives above the cutoff.
- **Window matching:** vcftools reports F<sub>ST</sub> windows 1-based and Tajima's D windows 0-based; scripts join on window index, not raw start position.
- **GO background:** all genes overlapping a tested window, not the whole genome.
- **Treatment coding:** sample names starting with C (C, CC, CCC) are SAT; L (L, LL, LLL) are LAT.

## Data availability

Raw sequence data are at the European Nucleotide Archive:

- Whole-genome sequencing: [PRJEB70439](https://www.ebi.ac.uk/ena/browser/view/PRJEB70439) (300 samples) and [PRJEB82640](https://www.ebi.ac.uk/ena/browser/view/PRJEB82640) (62 samples)
- RNA-seq: [PRJEB97222](https://www.ebi.ac.uk/ena/browser/view/PRJEB97222) (128 samples)

## Contact

Alice Godden — alice.godden@uea.ac.uk
School of Biological Sciences, University of East Anglia

## Licence

[Add a licence, e.g. MIT, in a `LICENSE` file at the repository root.]
