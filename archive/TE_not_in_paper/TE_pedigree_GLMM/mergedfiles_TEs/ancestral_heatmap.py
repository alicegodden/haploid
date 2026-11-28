# Title: Heatmap plot of ancestral retained and removed TEs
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
from typing import Dict, List

# Define the file paths for the necessary components.
# The F0 VCF is needed to establish the background distribution for the Fisher's Exact Test.

# --- VCF Path for F0 Background ---
# IMPORTANT: This path must point to your *original* F0 VCF file.
F0_VCF_PATH = "F0merged_win100_Gq_40_FL_7.vcf"

# --- Filtered Output Files to Analyze ---
# RETAINED_ALL has been removed from this list.
FILTERED_INPUT_FILES = {
    "UNIQUE_F0": "LAT_TE_UNIQUE_F0_Family.txt",
    "UNIQUE_F1": "LAT_TE_UNIQUE_F1_Family.txt",
    "UNIQUE_F3": "LAT_TE_UNIQUE_F3_Family.txt",
    "RETAINED_F1_F3": "LAT_TE_RETAINED_F1_F3_Family.txt",
    "NOVEL_F1_RETAINED_F3": "LAT_TE_NOVEL_F1_RETAINED_F3_Family.txt",
    "REMOVED_F1_F3": "LAT_TE_REMOVED_F1_F3_Family.txt",
}


def parse_vcf_for_counts(vcf_path: str) -> pd.Series:
    """Parses a VCF file to extract the total counts of each TE family for the background."""
    print(f"Loading F0 VCF background counts from: {vcf_path}")
    if not os.path.exists(vcf_path):
        raise FileNotFoundError(f"F0 VCF file not found at {vcf_path}")

    te_family_counts = defaultdict(int)

    with open(vcf_path, 'r') as f:
        # Manually read and split lines
        for line in f:
            if line.startswith('#') or not line.strip():
                continue

            try:
                # VCF columns: 0:CHROM, 1:POS, ..., 7:INFO
                row = line.strip().split("\t")
                info_field = row[7]

                # Extract TE family from MEINFO field (same logic as in filter_TEs.py)
                meinfo_start = info_field.find('MEINFO=')
                if meinfo_start != -1:
                    start_index = meinfo_start + len('MEINFO=')
                    end_index = info_field.find(';', start_index)
                    if end_index == -1:
                        end_index = len(info_field)

                    meinfo_segment = info_field[start_index:end_index]
                    te_family = meinfo_segment.split(',')[0].strip()
                    te_family_counts[te_family] += 1
            except IndexError:
                print(f"Warning: Skipping malformed line in VCF: {line.strip()}")

    if not te_family_counts:
        raise ValueError(f"No TE families parsed from the F0 VCF at {vcf_path}")

    return pd.Series(te_family_counts)


def parse_filtered_te_file(file_path: str) -> pd.Series:
    """Reads a generated 'TE_*_Family.txt' file and returns TE family counts."""
    if not os.path.exists(file_path):
        print(f"⚠️ Warning: Filtered file not found {file_path}")
        return pd.Series([], dtype=int)

    te_family_counts = defaultdict(int)

    with open(file_path, 'r') as f:
        # The first few lines are header comments starting with '#'
        for line in f:
            if line.startswith('#') or not line.strip():
                continue

            # The structure is CHROM:POS \t TE_FAMILY
            try:
                _, te_family = line.strip().split("\t")
                te_family_counts[te_family] += 1
            except ValueError:
                # This handles cases where the line format is unexpected
                pass

    print(f"-> Parsed {len(te_family_counts)} families from {file_path}")
    return pd.Series(te_family_counts)


def run_enrichment_analysis(te_df: pd.DataFrame, f0_background_counts: pd.Series) -> pd.DataFrame:
    """Performs Fisher's exact test comparing each sample group against the F0 background."""

    enrichment_results = []

    # Ensure background counts are aligned with the sample columns
    all_fams = te_df.columns
    f0_bg = f0_background_counts.reindex(all_fams, fill_value=0)

    # Calculate the total number of TEs in the F0 background
    F0_TOTAL = f0_bg.sum()

    if F0_TOTAL == 0:
        raise ValueError("F0 background total is zero, cannot perform enrichment analysis.")

    for sample in te_df.index:
        sample_counts = te_df.loc[sample]
        sample_total = sample_counts.sum()

        if sample_total == 0:
            print(f"Skipping enrichment for {sample} as count is zero.")
            continue

        for feature in all_fams:
            # Contingency Table setup:
            # ----------------------------------------------------
            #          | In Feature (Family X) | Not In Feature (Non-X)
            # ----------------------------------------------------
            # Test Group | a (Sample Family X)   | b (Sample Non-X)
            # F0 Bkgd    | c (F0 Family X)       | d (F0 Non-X)
            # ----------------------------------------------------

            # a: Count of TE family X in the current filtered sample group
            a = sample_counts[feature]
            # b: Count of TEs NOT family X in the current filtered sample group
            b = sample_total - a

            # c: Count of TE family X in the F0 background
            c = f0_bg[feature]
            # d: Count of TEs NOT family X in the F0 background
            d = F0_TOTAL - c

            contingency_table = [[a, b], [c, d]]

            try:
                # Test for enrichment (Odds Ratio > 1)
                oddsratio, p_value = fisher_exact(contingency_table, alternative='greater')
            except ValueError:
                # Handle cases like zero margins where fisher_exact might fail
                oddsratio, p_value = np.nan, 1.0

            enrichment_results.append({
                'Sample': sample,
                'TEFamily': feature,
                'OddsRatio': oddsratio,
                'PValue': p_value,
                'Count': a
            })

    enrichment_df = pd.DataFrame(enrichment_results)

    # Apply Benjamini/Hochberg correction for multiple testing
    if not enrichment_df.empty:
        enrichment_df['AdjPValue'] = smm.multipletests(enrichment_df['PValue'].fillna(1.0), method='fdr_bh')[1]
    else:
        enrichment_df['AdjPValue'] = 1.0

    return enrichment_df


def main():
    parser = argparse.ArgumentParser(
        description="Performs TE family enrichment analysis on filtered TE lists, comparing against a fixed F0 background."
    )
    # Expose F0 VCF path as an argument for flexibility
    parser.add_argument('--vcf_f0_path', default=F0_VCF_PATH,
                        help=f"Path to the F0 VCF file (background for enrichment test). Default: {F0_VCF_PATH}")

    args = parser.parse_args()

    # --- 1. Load F0 Background Counts ---
    try:
        f0_background_counts = parse_vcf_for_counts(args.vcf_f0_path)
    except (FileNotFoundError, ValueError) as e:
        print(f"❌ Critical Error loading F0 background: {e}")
        return

    # --- 2. Load Filtered TE Group Counts ---
    te_counts: Dict[str, pd.Series] = {}
    for sample_name, file_path in FILTERED_INPUT_FILES.items():
        counts = parse_filtered_te_file(file_path)
        if not counts.empty:
            te_counts[sample_name] = counts

    if not te_counts:
        print("❌ No filtered TE files were successfully loaded. Cannot proceed.")
        return

    # --- 3. Build Dataframe and Enforce Consistent Family Order ---
    te_df = pd.DataFrame(te_counts).fillna(0).T

    # Define the canonical order for plotting
    CANONICAL_FAMILIES = ['DNA', 'LINE', 'SINE', 'LTR', 'RC', 'SATELLITE']

    for fam in CANONICAL_FAMILIES:
        if fam not in te_df.columns:
            te_df[fam] = 0

    # Keep only the canonical families and order them
    te_df = te_df[CANONICAL_FAMILIES]

    # --- 4. Enrichment Analysis ---
    enrichment_df = run_enrichment_analysis(te_df, f0_background_counts)

    if enrichment_df.empty:
        print("No results generated from enrichment analysis.")
        return

    # --- 5. Prepare Matrices for Plotting ---

    # Log2(Odds Ratio) Matrix
    odds_ratio_matrix = enrichment_df.pivot(index='Sample', columns='TEFamily', values='OddsRatio')
    log2_or_matrix = np.log2(odds_ratio_matrix.replace(0, np.nan))
    log2_or_cleaned = log2_or_matrix.replace([np.inf, -np.inf], np.nan).fillna(0)

    # Significance mask
    sig_mask = enrichment_df.pivot(index='Sample', columns='TEFamily', values='AdjPValue') < 0.05

    # --- 6. Plot Heatmap of log2(odds ratios) ---
    plt.style.use('ggplot')
    plt.figure(figsize=(10, 8))

    # Set the range for the color bar symmetrically around 0 for log2(OR)
    vmax = log2_or_cleaned.abs().max().max()
    vmin = -vmax

    ax = sns.heatmap(log2_or_cleaned, cmap='coolwarm', annot=False, fmt=".2f",
                     cbar_kws={'label': 'log2(Odds Ratio)'}, linewidths=0.5, linecolor='white',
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
    plt.title("TE Family Enrichment vs. F0 Background: LAT", fontweight='bold', fontsize=14)

    plt.tight_layout()
    plot_file_or = "TE_filtered_enrichment_heatmap_log2OR-LAT.png"
    plt.savefig(plot_file_or, dpi=300)
    print(f"Saved log2(Odds Ratio) heatmap to: {plot_file_or}")
    plt.show()

    # --- 7. Raw Count Heatmap ---
    plt.figure(figsize=(8, 6))
    ax2 = sns.heatmap(te_df, annot=True, fmt=".0f", cmap="YlGnBu",
                      cbar_kws={'label': 'Count'}, linewidths=0.5, linecolor='white')

    plt.title("Filtered TE Group Raw Counts -LAT", fontweight='bold', fontsize=14)
    plt.xlabel("TE Family", fontweight='bold', fontsize=12)
    plt.ylabel("Filtered TE Group", fontweight='bold', fontsize=12)
    ax2.set_xticklabels(ax2.get_xticklabels(), fontweight='bold', rotation=45, ha='right')
    ax2.set_yticklabels(ax2.get_yticklabels(), fontweight='bold', rotation=0)
    plt.tight_layout()
    plot_file_counts = "TE_filtered_counts_heatmap-LAT.png"
    plt.savefig(plot_file_counts, dpi=300)
    print(f"Saved raw counts heatmap to: {plot_file_counts}")
    plt.show()


if __name__ == "__main__":
    main()
