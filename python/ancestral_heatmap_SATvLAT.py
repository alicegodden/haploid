# Title: Ancestral heatmap comparing impact of LAT treatment against SAT on number of TEs lost/retained
# Author: Dr. Alice M. Godden

import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import argparse
from scipy.stats import fisher_exact
import statsmodels.stats.multitest as smm
from collections import defaultdict
from typing import Dict, List, Tuple

# --- This script is now configured to perform pairwise enrichment (LAT vs. SAT) ---

# Define the base names of the filtered groups. The script will look for both
# a _SAT and a _LAT file for each of these base names.
# FIX: Corrected this from an invalid dictionary-in-list structure to a simple list of strings.
BASE_GROUPS = [
    "UNIQUE_F0",
    "UNIQUE_F1",
    "UNIQUE_F3",
    "RETAINED_F1_F3",
    "NOVEL_F1_RETAINED_F3",
    "REMOVED_F1_F3",
]


def parse_filtered_te_file(file_path: str) -> pd.Series:
    """Reads a generated 'TE_*_Family.txt' file and returns TE family counts."""
    if not os.path.exists(file_path):
        print(f"⚠️ Warning: Filtered file not found {file_path}. Assuming zero counts.")
        return pd.Series([], dtype=int)

    te_family_counts = defaultdict(int)

    with open(file_path, 'r') as f:
        # The first few lines are header comments starting with '#'
        for line in f:
            if line.startswith('#') or not line.strip():
                continue

            # The structure is CHROM:POS \t TE_FAMILY
            try:
                # Assuming the line structure is correct after the filtering script
                _, te_family = line.strip().split("\t")
                te_family_counts[te_family] += 1
            except ValueError:
                # Handles cases where the line format is unexpected
                pass

    print(f"-> Parsed {sum(te_family_counts.values())} total TEs from {file_path}")
    # Convert to Series and ensure a name is set for later pivoting
    return pd.Series(te_family_counts)


def run_pairwise_enrichment(
        lat_df: pd.DataFrame,
        sat_df: pd.DataFrame
) -> pd.DataFrame:
    """
    Performs Fisher's exact test comparing each LAT sample group against its
    equivalent SAT group.

    The test determines if a TE family is enriched in the LAT regime relative
    to the SAT regime.
    """

    enrichment_results = []

    # Ensure both dataframes have the same TE families (columns)
    all_fams = lat_df.columns

    for sample_base_name in lat_df.index:
        lat_counts = lat_df.loc[sample_base_name]
        sat_counts = sat_df.loc[sample_base_name]

        LAT_TOTAL = lat_counts.sum()
        SAT_TOTAL = sat_counts.sum()

        if LAT_TOTAL == 0 and SAT_TOTAL == 0:
            print(f"Skipping enrichment for {sample_base_name}: both LAT and SAT totals are zero.")
            continue

        for feature in all_fams:
            # Contingency Table setup (LAT vs. SAT comparison):
            # ----------------------------------------------------
            #          | In Family X (feature) | Not in Family X (Non-feature)
            # ----------------------------------------------------
            # LAT Group| a (LAT Family X)      | b (LAT Non-X)
            # SAT Group| c (SAT Family X)      | d (SAT Non-X)
            # ----------------------------------------------------

            # a: Count of TE family X in the LAT test group
            a = lat_counts[feature]
            # b: Count of TEs NOT family X in the LAT test group
            b = LAT_TOTAL - a

            # c: Count of TE family X in the SAT reference group
            c = sat_counts[feature]
            # d: Count of TEs NOT family X in the SAT reference group
            d = SAT_TOTAL - c

            contingency_table = [[a, b], [c, d]]

            try:
                # Test for enrichment in LAT (Odds Ratio > 1) vs. SAT
                oddsratio, p_value = fisher_exact(contingency_table, alternative='greater')
            except ValueError:
                # Handle cases like zero margins where fisher_exact might fail
                oddsratio, p_value = np.nan, 1.0

            enrichment_results.append({
                'Sample': sample_base_name,
                'TEFamily': feature,
                'OddsRatio': oddsratio,
                'PValue': p_value,
                'Count_LAT': a,
                'Count_SAT': c
            })

    enrichment_df = pd.DataFrame(enrichment_results)

    # Apply Benjamini/Hochberg correction for multiple testing
    if not enrichment_df.empty:
        # Use only finite p-values for correction, fill NaNs with 1.0
        p_values = enrichment_df['PValue'].replace([np.inf, -np.inf], np.nan).fillna(1.0)
        enrichment_df['AdjPValue'] = smm.multipletests(p_values, method='fdr_bh')[1]
    else:
        enrichment_df['AdjPValue'] = 1.0

    return enrichment_df


def main():
    parser = argparse.ArgumentParser(
        description="Performs TE family enrichment analysis (LAT vs SAT comparison)."
    )
    # The F0 VCF path is no longer used for this specific pairwise comparison.
    # We keep the argument parsing structure simple.
    parser.add_argument('--vcf_f0_path', default="DUMMY_PATH_IGNORED",
                        help=f"Path to the F0 VCF file (Ignored in LAT vs SAT mode).")

    args = parser.parse_args()

    # --- 1. Load Filtered TE Group Counts for both SAT and LAT regimes ---
    lat_counts: Dict[str, pd.Series] = {}
    sat_counts: Dict[str, pd.Series] = {}

    print("\n--- Loading Raw Counts ---")
    for base_name in BASE_GROUPS:
        # Load SAT (Short-term)
        # FIX: Updated file path convention to match user's explicit file prefix (e.g., SAT_TE_...)
        sat_file = f"SAT_TE_{base_name}_Family.txt"
        sat_data = parse_filtered_te_file(sat_file)
        if not sat_data.empty or sat_data.sum() > 0:
            sat_counts[base_name] = sat_data

        # Load LAT (Long-term)
        # FIX: Updated file path convention to match user's explicit file prefix (e.g., LAT_TE_...)
        lat_file = f"LAT_TE_{base_name}_Family.txt"
        lat_data = parse_filtered_te_file(lat_file)
        if not lat_data.empty or lat_data.sum() > 0:
            lat_counts[base_name] = lat_data

    if not sat_counts and not lat_counts:
        print("❌ No LAT or SAT filtered TE files were successfully loaded. Cannot proceed.")
        return

    # --- 2. Build Dataframes and Enforce Consistent Family Order ---

    CANONICAL_FAMILIES = ['DNA', 'LINE', 'SINE', 'LTR', 'RC', 'SATELLITE']

    # Create DataFrames from the dictionaries, ensuring all canonical families are present
    lat_df = pd.DataFrame(lat_counts).fillna(0).T
    sat_df = pd.DataFrame(sat_counts).fillna(0).T

    # Reindex columns to ensure consistent family order and complete set
    def enforce_family_columns(df):
        for fam in CANONICAL_FAMILIES:
            if fam not in df.columns:
                df[fam] = 0
        return df[CANONICAL_FAMILIES]

    lat_df = enforce_family_columns(lat_df)
    sat_df = enforce_family_columns(sat_df)

    # Create the combined raw counts DataFrame for plotting
    combined_raw_df = pd.concat([sat_df, lat_df], keys=['SAT', 'LAT'])
    combined_raw_df.index = [f"{regime}_{group}" for regime, group in combined_raw_df.index]

    # --- 3. Enrichment Analysis (LAT vs SAT) ---
    print("\n--- Running Pairwise Enrichment (LAT vs SAT) ---")
    enrichment_df = run_pairwise_enrichment(lat_df, sat_df)

    if enrichment_df.empty:
        print("No results generated from enrichment analysis.")
        return

    # --- 4. Prepare Matrices for Plotting ---

    # Log2(Odds Ratio) Matrix (LAT vs SAT)
    odds_ratio_matrix = enrichment_df.pivot(index='Sample', columns='TEFamily', values='OddsRatio')
    log2_or_matrix = np.log2(odds_ratio_matrix.replace(0, np.nan))
    log2_or_cleaned = log2_or_matrix.replace([np.inf, -np.inf], np.nan).fillna(0)

    # Significance mask
    sig_mask = enrichment_df.pivot(index='Sample', columns='TEFamily', values='AdjPValue') < 0.05

    # --- 5. Plot Heatmap of log2(odds ratios) (LAT vs SAT) ---
    plt.style.use('ggplot')

    # Determine plot height based on the number of groups
    n_groups = log2_or_cleaned.shape[0]
    fig_height = max(6, n_groups * 0.8)

    plt.figure(figsize=(10, fig_height))

    # Set the range for the color bar symmetrically around 0 for log2(OR)
    vmax = log2_or_cleaned.abs().max().max()
    vmin = -vmax

    ax = sns.heatmap(log2_or_cleaned, cmap='coolwarm', annot=False, fmt=".2f",
                     cbar_kws={'label': 'log2(Odds Ratio, LAT/SAT)'}, linewidths=0.5, linecolor='white',
                     vmin=vmin, vmax=vmax)

    # Styling the colorbar
    cbar = ax.collections[0].colorbar
    cbar.ax.yaxis.label.set_fontweight('bold')
    cbar.ax.yaxis.label.set_fontsize(10)

    # Asterisks for significant enrichments
    for y in range(log2_or_cleaned.shape[0]):
        for x in range(log2_or_cleaned.shape[1]):
            if sig_mask.iloc[y, x]:
                # Add asterisk for significance
                ax.text(x + 0.5, y + 0.5, "*", color='black', fontsize=20,
                        ha='center', va='center', fontweight='bold')

    # Labels and formatting
    ax.set_xticklabels(ax.get_xticklabels(), fontweight='bold', fontsize=10, rotation=45, ha='right')
    ax.set_yticklabels(ax.get_yticklabels(), fontweight='bold', fontsize=10, rotation=0)

    plt.xlabel('TE Family', fontweight='bold', fontsize=12)
    plt.ylabel('Filtered TE Group', fontweight='bold', fontsize=12)
    plt.title("LAT vs. SAT Enrichment Analysis (log2(OR))", fontweight='bold', fontsize=14)

    plt.tight_layout()
    plot_file_or = "TE_LAT_vs_SAT_enrichment_heatmap.png"
    plt.savefig(plot_file_or, dpi=300)
    print(f"Saved LAT vs. SAT enrichment heatmap to: {plot_file_or}")
    plt.show()

    # --- 6. Raw Count Heatmap (All LAT and SAT) ---

    # Determine plot height based on the combined number of groups (12)
    n_combined_groups = combined_raw_df.shape[0]
    fig_height_counts = max(8, n_combined_groups * 0.5)

    plt.figure(figsize=(8, fig_height_counts))
    ax2 = sns.heatmap(combined_raw_df, annot=True, fmt=".0f", cmap="YlGnBu",
                      cbar_kws={'label': 'Count'}, linewidths=0.5, linecolor='white')

    plt.title("Combined TE Group Raw Counts (SAT & LAT)", fontweight='bold', fontsize=14)
    plt.xlabel("TE Family", fontweight='bold', fontsize=12)
    plt.ylabel("Filtered TE Group and Regime", fontweight='bold', fontsize=12)
    ax2.set_xticklabels(ax2.get_xticklabels(), fontweight='bold', rotation=45, ha='right')
    ax2.set_yticklabels(ax2.get_yticklabels(), fontweight='bold', rotation=0)
    plt.tight_layout()
    plot_file_counts = "TE_combined_counts_heatmap.png"
    plt.savefig(plot_file_counts, dpi=300)
    print(f"Saved combined raw counts heatmap to: {plot_file_counts}")
    plt.show()


if __name__ == "__main__":
    main()
