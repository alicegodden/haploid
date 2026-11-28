# 🐟 Sperm selection and offspring gene expression in zebrafish
*Whole-genome (362 fish; F0, F1, F3) and transcriptome (F1, F3 testis and brain) analyses*

<p align="center">
  <img src="https://img.shields.io/badge/R-4.1+-blue?logo=r" />
  <img src="https://img.shields.io/badge/Python-3.10-green?logo=python" />
  <img src="https://img.shields.io/badge/License-MIT-yellow.svg" />
</p>

Code for: Godden, A. M., Alavioon, G., Armstrong, C., Irish, S., Francis, R., Haerty, W. & Immler, S.
*[Title — add on submission]*. [Journal, year, DOI — add on publication]

---

## 📘 Overview
Zebrafish eggs were fertilised with sperm used immediately after activation (**SAT**, short activation time)
or only after 25 s (**LAT**, long activation time), splitting each ejaculate and clutch so that SAT and LAT
offspring are full siblings. Selection was repeated for three generations. This repository contains the
analyses of:

- **Offspring gene expression** (testis and brain, F1 and F3; family-level DESeq2) — `Rscripts/`
- **Genomic divergence** between lineages (FST, Tajima's D per treatment, genes in divergent windows) — `genomics/fst_tajimasD/`, `Rscripts/fst_tajD_goterms.R`
- **Parental transmission** of haplotypes to SAT vs LAT siblings, with a power analysis — `genomics/transmission_test/`
- **Drift expectation** from the breeding pedigree (gene-drop simulation) — `genomics/drift_genedrop/`
- **Variant annotation** (SnpEff/SnpSift) and comparison with expression — `python/SNP/`, `genomics/variants_vs_expression/`

---

## 🧬 Repository structure

| Folder | Contents | In paper |
|---|---|---|
| `Rscripts/` | RNA-seq QC, differential expression, GO enrichment, transcriptome figure; genome-wide FST windows and GO | ✅ |
| `genomics/` | Tajima's D per treatment, Fig. 2, transmission test and power, gene-drop drift test, FST/variants vs expression, SLURM scripts — see `genomics/README.md` | ✅ |
| `python/SNP/` | SnpEff/SnpSift annotation, volcano and Ts/Tv plots | ✅ |
| `python/pedigree/` | Interactive pedigree viewer and breeding records | ✅ |
| `python/readstats/` | Read depth and coverage QC | ✅ |
| `recombination_hotspots/` | Lep-MAP3 pedigree and inputs; `lepmap_pedigree.txt` defines the F0–F1 families used in the transmission test | ✅ (pedigree only) |
| `archive/TE_not_in_paper/` | RetroSeq TE insertion analyses and RepeatMasker landscapes, **not used in the paper** — see its README for why | ❌ |

Interactive pedigree: [`python/pedigree/plotpedigree/pedigree_standalone_with_f0_pairs_jan26.html`](python/pedigree/plotpedigree/pedigree_standalone_with_f0_pairs_jan26.html)

---

## 🧫 Data availability
Sequencing data are in the European Nucleotide Archive (ENA):
- PRJEB70439 — 300 DNA-seq samples
- PRJEB82640 — initial 62 DNA-seq samples
- PRJEB97222 — RNA-seq samples

(Under embargo until publication.)

Upstream processing (alignment, GATK variant calling) is in
[alicegodden/variantcalling](https://github.com/alicegodden/variantcalling).

---

## 📚 Cite
Please cite the paper when available: **_[add link]_**. An archived release of this repository is at
**_[Zenodo DOI — add]_**.

---

## 🐠 Acknowledgements
Funded by the European Research Council (SELECTHAPLOID, 101001341). Thanks to all collaborators,
lab members, and zebrafish who made this study possible. ✨
