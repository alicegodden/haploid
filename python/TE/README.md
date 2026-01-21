
# TE Insertion Mutation Analysis (RetroSeq Outputs)

This directory contains Python scripts for processing, filtering, and visualising **non‑reference transposable element (TE) insertion mutations** generated from the **RetroSeq** pipeline.  
These scripts support quality filtering, feature enrichment analyses, TE family profiling, and consequence prediction using both SnpEff and Ensembl VEP.

---

## 📂 Script Overview

### **coverage.py**
Plots sequencing coverage across samples to provide context for interpreting TE‑insertion detection sensitivity.

### **filter.py**
Filters TE insertion calls based on user‑specified thresholds for:
- **GQ** (read‑count–based support)
- **FL** (RetroSeq confidence score)

### **enrichment_chromosomal_plot_retroseq.py**
Generates chromosome‑wide enrichment plots of TE insertion mutations, highlighting genomic regions with elevated insertion density.

### **feature_heatmap_retroseq.py**
Produces heatmaps showing overlaps between TE insertion sites and genomic features, such as:
- CDS  
- Promoters  
- Introns  
- Other annotated regions  

### **haploid_heatmap_retroseq.py**
Creates heatmaps summarising **feature enrichment** at TE insertion sites, including statistical analyses for identifying over‑represented genomic contexts.

### **snpeff.py**
Visualises predicted impacts of TE insertions based on **SnpEff** annotations.

### **te_fam_enrichment_retroseq_heatmap.py**
Computes and plots enrichment of TE families contributing to non‑reference insertion events.

### **vcf_histogram_retroseq.py**
Plots histograms summarising characteristics of RetroSeq‑generated VCF files (e.g., read support, quality distributions).

### **vep_analysis.py**
Analyses TE insertion consequences using **Ensembl VEP**, generating plots of functional impact categories and affected genes.
