#Title: Retroseq TE insertion feature loci analysis
#Subtitle: With enrichment analysis, odds ratio, and Fisher's exact testing

#Author: Dr. Alice M. Godden

import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import glob
from scipy.stats import fisher_exact
import statsmodels.stats.multitest as smm
import numpy as np

# Set the path to your CSV files
csv_files_path = '*.csv'  # Change this if needed

# Custom sample name mapping
sample_name_mapping = {
    'F0_features.csv': 'F0',
    'F1SAT_features.csv': 'F1SAT',
    'F1LAT_features.csv': 'F1LAT',
    'F3SAT_features.csv': 'F3SAT',
    'F3LAT_features.csv': 'F3LAT'
}

# Get all CSV files
csv_files = glob.glob(csv_files_path)

if not csv_files:
    print("No CSV files found. Check the directory and path.")
    exit()
else:
    print(f"Found {len(csv_files)} CSV files.")

# Load and count features
feature_counts = {}
for csv_file in csv_files:
    base_filename = os.path.basename(csv_file)
    sample_name = sample_name_mapping.get(base_filename, base_filename)
    df = pd.read_csv(csv_file)
    if 'Feature' in df.columns:
        print(f"Processing {csv_file} ({len(df)} rows)")
        counts = df['Feature'].value_counts()
        feature_counts[sample_name] = counts
    else:
        print(f"Warning: 'Feature' column not found in {csv_file}")

# Create DataFrame of feature counts
feature_df = pd.DataFrame(feature_counts).fillna(0).T
feature_df = feature_df.reindex(['F0', 'F1SAT', 'F1LAT', 'F3SAT', 'F3LAT'])

# Sort features by total abundance
feature_totals = feature_df.sum()
sorted_features = feature_totals.sort_values().index
filtered_feature_df = feature_df[sorted_features]

# === Enrichment Analysis ===
all_feature_totals = feature_df.sum()
enrichment_results = []

for sample in feature_df.index:
    sample_total = feature_df.loc[sample].sum()
    for feature in feature_df.columns:
        a = feature_df.loc[sample, feature]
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
            'Feature': feature,
            'OddsRatio': oddsratio,
            'PValue': p_value,
            'Count': a
        })

enrichment_df = pd.DataFrame(enrichment_results)
enrichment_df['AdjPValue'] = smm.multipletests(enrichment_df['PValue'], method='fdr_bh')[1]

# Pivot to matrices
odds_ratio_matrix = enrichment_df.pivot(index='Sample', columns='Feature', values='OddsRatio')
log2_or_matrix = np.log2(odds_ratio_matrix.replace(0, np.nan))
log2_or_cleaned = log2_or_matrix.replace([np.inf, -np.inf], np.nan).fillna(0)

# Significance mask
sig_mask = enrichment_df.pivot(index='Sample', columns='Feature', values='AdjPValue') < 0.05

# === Plot Heatmap of log2(odds ratios) ===
# === Plot Heatmap of log2(odds ratios) ===
plt.figure(figsize=(9, 4)) # use 10 x 6 for normal
ax = sns.heatmap(log2_or_cleaned, cmap='viridis', annot=False, fmt=".2f",
                 cbar_kws={'label': 'log2(Odds Ratio)'}, annot_kws={"fontweight": "bold"})


# Access and style the main colorbar label
cbar = ax.collections[0].colorbar
cbar.ax.yaxis.label.set_fontweight('bold')
cbar.ax.yaxis.label.set_fontsize(12) # Optional: set font size for visibility

# --- Bold the colorbar tick labels (the numbers on the scale) ---
for t in cbar.ax.yaxis.get_ticklabels():
    t.set_fontweight('bold')
    t.set_fontsize(10) # Optional: Adjust font size if needed

# Asterisks for significant enrichments
for y in range(log2_or_cleaned.shape[0]):
    for x in range(log2_or_cleaned.shape[1]):
        if sig_mask.iloc[y, x]:
            ax.text(x + 0.5, y + 0.5, "*", color='white', fontsize=28,
                    ha='center', va='center', fontweight='bold')

# Bold formatting
ax.set_xticklabels(ax.get_xticklabels(), fontweight='bold')
ax.set_yticklabels(ax.get_yticklabels(), fontweight='bold')
plt.xlabel('Feature', fontweight='bold', fontsize=12)
plt.ylabel('Sample', fontweight='bold', fontsize=12)
plt.title("Retroseq TE insertion loci features- Enrichment analysis", fontweight='bold', fontsize=14)

# Bold colorbar label
cbar = ax.collections[0].colorbar
cbar.ax.yaxis.label.set_fontweight('bold')
plt.tight_layout()
plt.savefig('feature_enrichment_heatmap_FISH_HAPLOID_log2OR.png', dpi=600)
plt.show()

# === Stacked Bar Plot of Raw Counts ===
rocket_palette = sns.color_palette("rocket", n_colors=len(sorted_features))
rocket_palette_with_alpha = [(r, g, b, 0.5) for r, g, b in rocket_palette]

plt.figure(figsize=(12, 6))
filtered_feature_df.plot(kind='bar', stacked=True, figsize=(12, 6),
                         color=rocket_palette_with_alpha, edgecolor='black')
plt.yscale('log')
plt.title('Danio – Abundance of TE Insertion Feature Locations', fontweight='bold')
plt.ylabel('Count (Log Scale)', fontweight='bold')
plt.xlabel('Samples', fontweight='bold')
plt.xticks(rotation=0, fontweight='bold')
plt.yticks(fontweight='bold')
plt.legend(title='Feature', labels=sorted_features, bbox_to_anchor=(1.05, 1),
           loc='upper left', title_fontsize='medium', fontsize='medium', frameon=True)
plt.tight_layout()
plt.savefig('retroseq_annotation_bar_chart_FISH_HAPLOID_hires.png', dpi=1200)
plt.show()
