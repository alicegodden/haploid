# Title: Heatmap of enriched features of genome overlapping TE insertion mutation site
# Author: Dr. Alice M. Godden

import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import glob
from scipy.stats import fisher_exact
import statsmodels.stats.multitest as smm
import numpy as np

# --- Configuration ---
# Set the path to your CSV files (finds all CSVs in the current directory)
csv_files_path = '/Users/alicegodden/PycharmProjects/retroseq/haploid_2025/retroseq_unique_25/*.csv'

# Custom sample name mapping
sample_name_mapping = {
    "feature_types_F0mergedwin100gq40fl7.csv": "F0",
    "feature_types_F1LATmergedwin100gq40fl7.csv": "F1LAT",
    "feature_types_F1SATmergedwin100gq40fl7.csv": "F1SAT",
    "feature_types_F3LATmergedwin100gq40fl7.csv": "F3LAT",
    "feature_types_F3SATmergedwin100gq40fl7.csv": "F3SAT"
}

# The final desired plotting order for the samples
FINAL_PLOT_ORDER = ['F0', 'F1LAT', 'F1SAT', 'F3LAT', 'F3SAT']

# Get all available CSV files and filter them strictly
csv_files = glob.glob(csv_files_path)
required_filenames = set(sample_name_mapping.keys())
filtered_csv_files = []

for f in csv_files:
    if os.path.basename(f) in required_filenames:
        filtered_csv_files.append(f)

if not filtered_csv_files:
    print("No required CSV files found. Check the directory and file names.")
    exit()
else:
    print(f"Found {len(filtered_csv_files)} required CSV files out of {len(csv_files)} total CSVs. Skipping others.")

# Load and count features
feature_counts = {}
for csv_file in filtered_csv_files:
    base_filename = os.path.basename(csv_file)
    # The sample name is guaranteed to be in the mapping due to the filter above
    sample_name = sample_name_mapping[base_filename]

    try:
        df = pd.read_csv(csv_file)
        if 'Feature Type' in df.columns:
            print(f"Processing {csv_file} -> {sample_name} ({len(df)} rows)")
            counts = df['Feature Type'].value_counts()
            feature_counts[sample_name] = counts
        else:
            print(f"Warning: 'Feature' column not found in {csv_file}. Skipping.")
    except Exception as e:
        print(f"Error reading file {csv_file}: {e}")

if not feature_counts:
    print("Analysis stopped. Could not load required feature count data.")
    exit()

# Create DataFrame of feature counts
feature_df = pd.DataFrame(feature_counts).fillna(0).T

# Ensure the DataFrame is ordered by the defined plot order
feature_df = feature_df.reindex([s for s in FINAL_PLOT_ORDER if s in feature_df.index])

# --- Define the comparisons to be made ---
# F1LAT (Treated) vs F1SAT (Control)
# F3LAT (Treated) vs F3SAT (Control)
comparisons = {
    'F1_Enrichment': ('F1LAT', 'F1SAT'),
    'F3_Enrichment': ('F3LAT', 'F3SAT')
}

all_enrichment_results = []

# --- Run Fisher's Exact Test and P-Value Calculation ---
for comparison_name, (sample1, sample2) in comparisons.items():
    print(f"\nPerforming enrichment analysis for: {comparison_name} ({sample1} vs. {sample2})")

    if sample1 not in feature_df.index or sample2 not in feature_df.index:
        print(f"Warning: Missing data for samples {sample1} or {sample2}. Skipping comparison.")
        continue

    comp_df = feature_df.loc[[sample1, sample2]].copy()
    enrichment_results = []

    sample1_total = comp_df.loc[sample1].sum()
    sample2_total = comp_df.loc[sample2].sum()

    for feature in comp_df.columns:
        # Contingency Table: Test (sample1) vs Control (sample2)
        #       | Feature X (a) | Not Feature X (b) | Total 1
        # ----- | ------------- | ----------------- |
        # Test  | a             | b (Total 1 - a)   |
        # Ctr.  | c             | d (Total 2 - c)   |

        a = comp_df.loc[sample1, feature]
        c = comp_df.loc[sample2, feature]
        b = sample1_total - a
        d = sample2_total - c

        contingency_table = [[a, b], [c, d]]

        try:
            # alternative='greater' tests for positive enrichment (Odds Ratio > 1)
            oddsratio, p_value = fisher_exact(contingency_table, alternative='greater')
        except:
            oddsratio, p_value = np.nan, 1.0

        # Store ALL results (Fix for KeyError: 'PValue' if list was empty)
        enrichment_results.append({
            'Sample': sample1,
            'Feature': feature,
            'OddsRatio': oddsratio,
            'PValue': p_value,
            'Count': a
        })

    all_enrichment_results.append(pd.DataFrame(enrichment_results))

# Concatenate all results into a single DataFrame
if not all_enrichment_results:
    print("No comparison results generated. Analysis stopped.")
    exit()

enrichment_df = pd.concat(all_enrichment_results, ignore_index=True)

# --- Multiple Testing Correction (FDR) ---
# Apply correction across all P-values from all treated samples
valid_p_values = enrichment_df.dropna(subset=['PValue'])['PValue']

if not valid_p_values.empty:
    adj_pvalues = smm.multipletests(valid_p_values, method='fdr_bh')[1]

    # Map the adjusted P-values back to the full dataframe
    enrichment_df.loc[enrichment_df.dropna(subset=['PValue']).index, 'AdjPValue'] = adj_pvalues
else:
    # If no valid P-values, set adjusted P-values to 1.0 (not significant)
    enrichment_df['AdjPValue'] = 1.0

# Clean up NaNs
enrichment_df['OddsRatio'] = enrichment_df['OddsRatio'].fillna(1.0)
enrichment_df['AdjPValue'] = enrichment_df['AdjPValue'].fillna(1.0)

# --- Prepare Data for Final Heatmap ---

# Initialize matrices for all samples in FINAL_PLOT_ORDER and all features
all_features = feature_df.columns.unique()
empty_data = pd.DataFrame(index=FINAL_PLOT_ORDER, columns=all_features).fillna(1.0)
# Log2 OR matrix initialized with log2(1.0) = 0
log2_or_matrix = np.log2(empty_data)
# Adj P-value matrix initialized with 1.0
adj_p_matrix = empty_data.copy()

# Populate log2(OR) and AdjPValue only for the tested (treated) samples
for index, row in enrichment_df.iterrows():
    if row['Sample'] in log2_or_matrix.index and row['Feature'] in log2_or_matrix.columns:
        log2_or_matrix.loc[row['Sample'], row['Feature']] = np.log2(row['OddsRatio'])
        adj_p_matrix.loc[row['Sample'], row['Feature']] = row['AdjPValue']

# Sort features by total abundance across all samples
feature_totals = feature_df.sum(axis=0)
sorted_features = feature_totals.sort_values().index.intersection(all_features)
log2_or_cleaned = log2_or_matrix.reindex(columns=sorted_features).fillna(0)

# Reorder samples for the final plot
log2_or_cleaned = log2_or_cleaned.reindex([s for s in FINAL_PLOT_ORDER if s in log2_or_cleaned.index]).fillna(0)

# Significance mask: Adjusted P-value < 0.05 AND positive enrichment (log2(OR) > 0)
sig_mask_data = adj_p_matrix < 0.05
# Filter the mask to only include the features and samples actually plotted
sig_mask = sig_mask_data.reindex(columns=log2_or_cleaned.columns, index=log2_or_cleaned.index, fill_value=False)
# Apply the enrichment condition (OR > 1, meaning log2(OR) > 0)
enrichment_mask = log2_or_cleaned > 0
sig_mask = sig_mask & enrichment_mask

# === Plot a single Heatmap of log2(odds ratios) ===
plt.figure(figsize=(14, 8))
# Set the color range to be symmetric around 0 (no enrichment/depletion)
max_abs_val = max(abs(log2_or_cleaned.values.min()), abs(log2_or_cleaned.values.max()))
ax = sns.heatmap(
    log2_or_cleaned,
    cmap='rocket_r',
    annot=False,
    fmt=".2f",
    cbar_kws={'label': 'log2(Odds Ratio)'},
    vmin=-max_abs_val,
    vmax=max_abs_val,
    center=0,
    linewidths=0.5,
    linecolor='black'
)

# Color bar formatting
cbar = ax.collections[0].colorbar
cbar.ax.yaxis.label.set_fontweight('bold')
cbar.ax.yaxis.label.set_fontsize(12)
for t in cbar.ax.yaxis.get_ticklabels():
    t.set_fontweight('bold')
    t.set_fontsize(12)

# Asterisks for significant enrichments (Treated samples only)
TREATMENT_SAMPLES = ['F1LAT', 'F3LAT']
for y in range(log2_or_cleaned.shape[0]):
    sample_name = log2_or_cleaned.index[y]
    if sample_name in TREATMENT_SAMPLES:
        for x in range(log2_or_cleaned.shape[1]):
            # Check for significance and positive enrichment
            if sig_mask.iloc[y, x]:
                ax.text(x + 0.5, y + 0.5, "*", color='white', fontsize=28,
                        ha='center', va='center', fontweight='bold')

# Bold formatting and labels
ax.set_xticklabels(ax.get_xticklabels(), fontweight='bold', fontsize=12, rotation=45, ha='right')
ax.set_yticklabels(ax.get_yticklabels(), fontweight='bold', fontsize=12, rotation=0)
plt.xlabel('Feature', fontweight='bold', fontsize=14)
plt.ylabel('Sample', fontweight='bold', fontsize=14)
plt.title("Retroseq TE Insertion Loci Features - Enrichment of Treated (LAT) vs Control (SAT)",
          fontweight='bold', fontsize=16, pad=20)

plt.tight_layout()
plt.savefig('combined_feature_enrichment_heatmap_log2OR_haploid.png', dpi=600)
plt.show()



# now to compare to F0 for enrichment

import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import glob
from scipy.stats import fisher_exact
import statsmodels.stats.multitest as smm
import numpy as np

# --- Configuration ---
# Set the path to your CSV files (finds all CSVs in the current directory)
csv_files_path = '/Users/alicegodden/PycharmProjects/retroseq/haploid_2025/retroseq_unique_25/*.csv'

# Custom sample name mapping
sample_name_mapping = {
    "feature_types_F0mergedwin100gq40fl7.csv": "F0",
    "feature_types_F1LATmergedwin100gq40fl7.csv": "F1LAT",
    "feature_types_F1SATmergedwin100gq40fl7.csv": "F1SAT",
    "feature_types_F3LATmergedwin100gq40fl7.csv": "F3LAT",
    "feature_types_F3SATmergedwin100gq40fl7.csv": "F3SAT"
}

# The final desired plotting order for the samples
FINAL_PLOT_ORDER = ['F0', 'F1LAT', 'F1SAT', 'F3LAT', 'F3SAT']

# Get all available CSV files and filter them strictly
csv_files = glob.glob(csv_files_path)
required_filenames = set(sample_name_mapping.keys())
filtered_csv_files = []

for f in csv_files:
    if os.path.basename(f) in required_filenames:
        filtered_csv_files.append(f)

if not filtered_csv_files:
    print("No required CSV files found. Check the directory and file names.")
    exit()
else:
    print(f"Found {len(filtered_csv_files)} required CSV files out of {len(csv_files)} total CSVs. Skipping others.")

# Load and count features
feature_counts = {}
for csv_file in filtered_csv_files:
    base_filename = os.path.basename(csv_file)
    # The sample name is guaranteed to be in the mapping due to the filter above
    sample_name = sample_name_mapping[base_filename]

    try:
        df = pd.read_csv(csv_file)
        if 'Feature Type' in df.columns:
            print(f"Processing {csv_file} -> {sample_name} ({len(df)} rows)")
            counts = df['Feature Type'].value_counts()
            feature_counts[sample_name] = counts
        else:
            print(f"Warning: 'Feature' column not found in {csv_file}. Skipping.")
    except Exception as e:
        print(f"Error reading file {csv_file}: {e}")

if not feature_counts:
    print("Analysis stopped. Could not load required feature count data.")
    exit()

# Create DataFrame of feature counts
feature_df = pd.DataFrame(feature_counts).fillna(0).T

# Ensure the DataFrame is ordered by the defined plot order
feature_df = feature_df.reindex([s for s in FINAL_PLOT_ORDER if s in feature_df.index])

# --- Define the comparisons to be made ---
# F1LAT (Treated) vs F1SAT (Control)
# F3LAT (Treated) vs F3SAT (Control)

comparisons = {
    'F1LAT_vs_F0': ('F1LAT', 'F0'),
    'F1SAT_vs_F0': ('F1SAT', 'F0'),
    'F3LAT_vs_F0': ('F3LAT', 'F0'),
    'F3SAT_vs_F0': ('F3SAT', 'F0')
}

#comparisons = {
  #  'F1_Enrichment': ('F1LAT', 'F1SAT'),
  #  'F3_Enrichment': ('F3LAT', 'F3SAT')
#}

all_enrichment_results = []

# --- Run Fisher's Exact Test and P-Value Calculation ---
for comparison_name, (sample1, sample2) in comparisons.items():
    print(f"\nPerforming enrichment analysis for: {comparison_name} ({sample1} vs. {sample2})")

    if sample1 not in feature_df.index or sample2 not in feature_df.index:
        print(f"Warning: Missing data for samples {sample1} or {sample2}. Skipping comparison.")
        continue

    comp_df = feature_df.loc[[sample1, sample2]].copy()
    enrichment_results = []

    sample1_total = comp_df.loc[sample1].sum()
    sample2_total = comp_df.loc[sample2].sum()

    for feature in comp_df.columns:
        # Contingency Table: Test (sample1) vs Control (sample2)
        #       | Feature X (a) | Not Feature X (b) | Total 1
        # ----- | ------------- | ----------------- |
        # Test  | a             | b (Total 1 - a)   |
        # Ctr.  | c             | d (Total 2 - c)   |

        a = comp_df.loc[sample1, feature]
        c = comp_df.loc[sample2, feature]
        b = sample1_total - a
        d = sample2_total - c

        contingency_table = [[a, b], [c, d]]

        try:
            # alternative='greater' tests for positive enrichment (Odds Ratio > 1)
            oddsratio, p_value = fisher_exact(contingency_table, alternative='greater')
        except:
            oddsratio, p_value = np.nan, 1.0

        # Store ALL results (Fix for KeyError: 'PValue' if list was empty)
        enrichment_results.append({
            'Sample': sample1,
            'Feature': feature,
            'OddsRatio': oddsratio,
            'PValue': p_value,
            'Count': a
        })

    all_enrichment_results.append(pd.DataFrame(enrichment_results))

# Concatenate all results into a single DataFrame
if not all_enrichment_results:
    print("No comparison results generated. Analysis stopped.")
    exit()

enrichment_df = pd.concat(all_enrichment_results, ignore_index=True)

# --- Multiple Testing Correction (FDR) ---
# Apply correction across all P-values from all treated samples
valid_p_values = enrichment_df.dropna(subset=['PValue'])['PValue']

if not valid_p_values.empty:
    adj_pvalues = smm.multipletests(valid_p_values, method='fdr_bh')[1]

    # Map the adjusted P-values back to the full dataframe
    enrichment_df.loc[enrichment_df.dropna(subset=['PValue']).index, 'AdjPValue'] = adj_pvalues
else:
    # If no valid P-values, set adjusted P-values to 1.0 (not significant)
    enrichment_df['AdjPValue'] = 1.0

# Clean up NaNs
enrichment_df['OddsRatio'] = enrichment_df['OddsRatio'].fillna(1.0)
enrichment_df['AdjPValue'] = enrichment_df['AdjPValue'].fillna(1.0)

# --- Prepare Data for Final Heatmap ---

# Initialize matrices for all samples in FINAL_PLOT_ORDER and all features
all_features = feature_df.columns.unique()
empty_data = pd.DataFrame(index=FINAL_PLOT_ORDER, columns=all_features).fillna(1.0)
# Log2 OR matrix initialized with log2(1.0) = 0
log2_or_matrix = np.log2(empty_data)
# Adj P-value matrix initialized with 1.0
adj_p_matrix = empty_data.copy()

# Populate log2(OR) and AdjPValue only for the tested (treated) samples
for index, row in enrichment_df.iterrows():
    if row['Sample'] in log2_or_matrix.index and row['Feature'] in log2_or_matrix.columns:
        log2_or_matrix.loc[row['Sample'], row['Feature']] = np.log2(row['OddsRatio'])
        adj_p_matrix.loc[row['Sample'], row['Feature']] = row['AdjPValue']

# Sort features by total abundance across all samples
feature_totals = feature_df.sum(axis=0)
sorted_features = feature_totals.sort_values().index.intersection(all_features)
log2_or_cleaned = log2_or_matrix.reindex(columns=sorted_features).fillna(0)

# Reorder samples for the final plot
log2_or_cleaned = log2_or_cleaned.reindex([s for s in FINAL_PLOT_ORDER if s in log2_or_cleaned.index]).fillna(0)

# Significance mask: Adjusted P-value < 0.05 AND positive enrichment (log2(OR) > 0)
sig_mask_data = adj_p_matrix < 0.05
# Filter the mask to only include the features and samples actually plotted
sig_mask = sig_mask_data.reindex(columns=log2_or_cleaned.columns, index=log2_or_cleaned.index, fill_value=False)
# Apply the enrichment condition (OR > 1, meaning log2(OR) > 0)
enrichment_mask = log2_or_cleaned > 0
sig_mask = sig_mask & enrichment_mask

# === Plot a single Heatmap of log2(odds ratios) ===
plt.figure(figsize=(14, 8))
# Set the color range to be symmetric around 0 (no enrichment/depletion)
max_abs_val = max(abs(log2_or_cleaned.values.min()), abs(log2_or_cleaned.values.max()))
ax = sns.heatmap(
    log2_or_cleaned,
    cmap='rocket_r',
    annot=False,
    fmt=".2f",
    cbar_kws={'label': 'log2(Odds Ratio)'},
    vmin=-max_abs_val,
    vmax=max_abs_val,
    center=0,
    linewidths=0.5,
    linecolor='black'
)

# Color bar formatting
cbar = ax.collections[0].colorbar
cbar.ax.yaxis.label.set_fontweight('bold')
cbar.ax.yaxis.label.set_fontsize(12)
for t in cbar.ax.yaxis.get_ticklabels():
    t.set_fontweight('bold')
    t.set_fontsize(12)

# Asterisks for significant enrichments (Treated samples only)
TREATMENT_SAMPLES = ['F1LAT', 'F3LAT']
for y in range(log2_or_cleaned.shape[0]):
    sample_name = log2_or_cleaned.index[y]
    if sample_name in TREATMENT_SAMPLES:
        for x in range(log2_or_cleaned.shape[1]):
            # Check for significance and positive enrichment
            if sig_mask.iloc[y, x]:
                ax.text(x + 0.5, y + 0.5, "*", color='white', fontsize=28,
                        ha='center', va='center', fontweight='bold')

# Bold formatting and labels
ax.set_xticklabels(ax.get_xticklabels(), fontweight='bold', fontsize=12, rotation=45, ha='right')
ax.set_yticklabels(ax.get_yticklabels(), fontweight='bold', fontsize=12, rotation=0)
plt.xlabel('Feature', fontweight='bold', fontsize=14)
plt.ylabel('Sample', fontweight='bold', fontsize=14)
plt.title("Retroseq TE Insertion Loci Features - Enrichment of Treated (LAT) Control (SAT) v F0",
          fontweight='bold', fontsize=16, pad=20)

plt.tight_layout()
plt.savefig('combined_feature_enrichment_heatmap_log2OR_haploid_toF0.png', dpi=600)
plt.show()
