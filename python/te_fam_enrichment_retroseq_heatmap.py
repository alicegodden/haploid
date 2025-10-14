# Title: TE family enrichment analysis (Retroseq)
# Author: Dr. Alice M. Godden

import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from scipy.stats import fisher_exact
import statsmodels.stats.multitest as smm

# === VCF file paths ===
vcf_files = {
    "F0": "/Users/alicegodden/PycharmProjects/retroseq/F0_merged_minusF0_win100_gq200_fl8.vcf",
    "F1SAT": "/Users/alicegodden/PycharmProjects/retroseq/F1S_merged_minusF0_win100_gq200_fl8.vcf",
    "F1LAT": "/Users/alicegodden/PycharmProjects/retroseq/F1L_merged_minusF0_win100_gq200_fl8.vcf",
    "F3SAT": "/Users/alicegodden/PycharmProjects/retroseq/F3S_merged_minusF0_win100_gq200_fl8.vcf",
    "F3LAT": "/Users/alicegodden/PycharmProjects/retroseq/F3L_merged_minusF0_win100_gq200_fl8.vcf"
}

# === Parse TE family counts ===
te_counts = {}
for sample, vcf_file in vcf_files.items():
    if not os.path.exists(vcf_file):
        print(f"⚠️ Warning: file not found {vcf_file}")
        continue

    # Read VCF manually (skip headers beginning with "#")
    with open(vcf_file) as f:
        lines = [line.strip().split("\t") for line in f if not line.startswith("#")]

    if not lines:
        print(f"⚠️ No variants found in {vcf_file}, skipping.")
        continue

    df = pd.DataFrame(lines, columns=['CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT','SAMPLE'])

    # Extract TE family from MEINFO field
    df['TEFamily'] = df['INFO'].str.extract(r'MEINFO=([^,;]+)')

    # Count TE families
    counts = df['TEFamily'].value_counts()
    te_counts[sample] = counts

# === Build dataframe ===
if not te_counts:
    raise ValueError("❌ No TE families parsed from any VCFs!")

te_df = pd.DataFrame(te_counts).fillna(0).T

# enforce consistent family order
for fam in ['DNA','LINE','SINE','LTR','RC','SATELLITE']:
    if fam not in te_df.columns:
        te_df[fam] = 0
te_df = te_df[['DNA','LINE','SINE','LTR','RC','SATELLITE']]

# === Enrichment Analysis ===
all_feature_totals = te_df.sum()
enrichment_results = []

for sample in te_df.index:
    sample_total = te_df.loc[sample].sum()
    for feature in te_df.columns:
        a = te_df.loc[sample, feature]
        b = sample_total - a
        c = all_feature_totals[feature] - a
        d = all_feature_totals.sum() - (a + b + c)
        contingency_table = [[a, b], [c, d]]

        try:
            oddsratio, p_value = fisher_exact(contingency_table, alternative='greater')
        except:
            oddsratio, p_value = np.nan, 1.0

        enrichment_results.append({
            'Sample': sample,
            'TEFamily': feature,
            'OddsRatio': oddsratio,
            'PValue': p_value,
            'Count': a
        })

enrichment_df = pd.DataFrame(enrichment_results)
enrichment_df['AdjPValue'] = smm.multipletests(enrichment_df['PValue'], method='fdr_bh')[1]

# Pivot to matrices
odds_ratio_matrix = enrichment_df.pivot(index='Sample', columns='TEFamily', values='OddsRatio')
log2_or_matrix = np.log2(odds_ratio_matrix.replace(0, np.nan))
log2_or_cleaned = log2_or_matrix.replace([np.inf, -np.inf], np.nan).fillna(0)

# Significance mask
sig_mask = enrichment_df.pivot(index='Sample', columns='TEFamily', values='AdjPValue') < 0.05

# === Plot Heatmap of log2(odds ratios) ===
plt.figure(figsize=(10, 6))
ax = sns.heatmap(log2_or_cleaned, cmap='flare', annot=False, fmt=".2f",
                 cbar_kws={'label': 'log2(Odds Ratio)'}, linewidths=0.5, linecolor='gray')

# Access and style the main colorbar label
cbar = ax.collections[0].colorbar
cbar.ax.yaxis.label.set_fontweight('bold')
cbar.ax.yaxis.label.set_fontsize(12)
for t in cbar.ax.yaxis.get_ticklabels():
    t.set_fontweight('bold')
    t.set_fontsize(12)

# Asterisks for significant enrichments
for y in range(log2_or_cleaned.shape[0]):
    for x in range(log2_or_cleaned.shape[1]):
        if sig_mask.iloc[y, x]:
            ax.text(x + 0.5, y + 0.5, "*", color='white', fontsize=24,
                    ha='center', va='center', fontweight='bold')

# Labels and formatting
ax.set_xticklabels(ax.get_xticklabels(), fontweight='bold', fontsize=12)
ax.set_yticklabels(ax.get_yticklabels(), fontweight='bold', fontsize=12)
plt.xlabel('TE Family', fontweight='bold', fontsize=12)
plt.ylabel('Sample', fontweight='bold', fontsize=12)
plt.title("TE Family Enrichment Analysis (RetroSeq)", fontweight='bold', fontsize=16)

plt.tight_layout()
plt.savefig("TE_family_enrichment_heatmap_log2OR.png", dpi=600)
plt.show()

# === Raw Count Heatmap ===
plt.figure(figsize=(8,6))
ax2 = sns.heatmap(te_df, annot=True, fmt=".0f", cmap="YlOrBr",
                  cbar_kws={'label': 'Count'}, linewidths=0.5, linecolor='gray')

plt.title("TE Family Raw Counts", fontweight='bold', fontsize=14)
plt.xlabel("TE Family", fontweight='bold')
plt.ylabel("Sample", fontweight='bold')
ax2.set_xticklabels(ax2.get_xticklabels(), fontweight='bold')
ax2.set_yticklabels(ax2.get_yticklabels(), fontweight='bold')
plt.tight_layout()
plt.savefig("TE_family_counts_heatmap.png", dpi=600)
plt.show()
