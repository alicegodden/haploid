# Title: Analysis of VEP results from Retroseq TE insertions 
# Author: Dr. Alice M. Godden


import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# --- Configuration ---
# NOTE: Replace 'vep_annotated_MEIs_fixed.tsv' with the actual path to your VEP output file
VEP_INPUT_FILE = 'SAT_VEP.txt'
PLOT_SUMMARY_OUTPUT = 'vep_consequence_summary_SAT_F1F3_retained_gq40_fl8.png'  # Changed filename
PLOT_HEATMAP_OUTPUT = 'vep_gene_consequence_heatmap_SAT_F1F3_retained_gq40_fl8.png'

# Scientific order for IMPACT for proper plotting (descending severity)
IMPACT_ORDER = ['HIGH', 'MODERATE', 'LOW', 'MODIFIER']


# --- 1. Data Loading and Initial Cleaning ---

def load_and_clean_data(file_path):
    """
    Loads VEP output, performs essential column mapping, and extracts the most severe consequence.
    Returns the full processed DataFrame, which is then filtered downstream for specific plots.
    """
    print(f"Loading VEP output from: {file_path}")

    try:
        # Read the tab-separated file
        df = pd.read_csv(file_path, sep='\t', low_memory=False)
    except FileNotFoundError:
        print(f"ERROR: Input file not found at '{file_path}'. Please check the path.")
        return None

    # --- CRITICAL: Map VEP's column names (SYMBOL, IMPACT, Consequence) ---
    column_map = {}
    if 'Consequence' in df.columns:
        column_map['Consequence'] = 'Consequence_Raw'
    if 'SYMBOL' in df.columns:
        column_map['SYMBOL'] = 'Gene_Symbol'
    if 'IMPACT' in df.columns:
        column_map['IMPACT'] = 'Impact_Level'

    if not all(col in df.columns for col in ['Consequence', 'SYMBOL', 'IMPACT']):
        missing_cols = [col for col in ['Consequence', 'SYMBOL', 'IMPACT'] if col not in df.columns]
        print(f"ERROR: Required columns are missing: {', '.join(missing_cols)}. Check your header row.")
        return None

    df = df.rename(columns=column_map)

    # --- VEP lists all consequences. We take the first one (MOST SEVERE).
    df['Most_Severe_Consequence'] = df['Consequence_Raw'].apply(
        lambda x: str(x).split('&')[0].split(',')[0] if pd.notna(x) else 'Unknown'
    )

    # Only filter by valid IMPACT levels here. We keep all rows, even those without a gene.
    df_processed = df[
        df['Impact_Level'].isin(IMPACT_ORDER)  # Ensure Impact is one of the four valid levels
    ].copy()  # Use .copy() to avoid SettingWithCopyWarning

    print(f"Loaded and processed {len(df_processed)} variants with valid impact levels.")
    return df_processed


# --- 2. Plotting Functions ---

def plot_consequence_summary(df, output_file):
    """Generates and saves a bar plot of ALL consequences, colored by IMPACT."""

    sns.set_style("whitegrid")

    # Group by Consequence and Impact to get counts
    plot_df = df.groupby(['Most_Severe_Consequence', 'Impact_Level']).size().reset_index(name='Count')
    total_variants = plot_df['Count'].sum()

    # Calculate Total Count per Consequence (for sorting)
    consequence_totals = plot_df.groupby('Most_Severe_Consequence')['Count'].sum().sort_values(
        ascending=False).index.tolist()

    # 1. Sort the bars on the X-axis by IMPACT, then by total count
    plot_df['Impact_Level'] = pd.Categorical(plot_df['Impact_Level'], categories=IMPACT_ORDER, ordered=True)

    # Create a sort index based on total counts for visual hierarchy
    consequence_sorter = {con: i for i, con in enumerate(consequence_totals)}
    plot_df['Consequence_Sort_Index'] = plot_df['Most_Severe_Consequence'].apply(
        lambda x: consequence_sorter.get(x, len(consequence_totals)))

    # Final sort for plotting: severe impact consequences first, then by total count
    plot_df.sort_values(by=['Impact_Level', 'Consequence_Sort_Index'], ascending=[True, True], inplace=True)

    # Define the final X order for the plot
    X_ORDER = plot_df['Most_Severe_Consequence'].unique()

    plt.figure(figsize=(10, 8))
    ax = sns.barplot(
        x='Most_Severe_Consequence',
        y='Count',
        data=plot_df,
        hue='Impact_Level',  # Use IMPACT to color the bars
        hue_order=IMPACT_ORDER,
        order=X_ORDER,
        palette='rocket',
        dodge=False,
        ax=plt.gca()
    )

    # --- Customization for Publication Quality ---
    plt.title(
        'Distribution of All Variant Consequences, Colored by IMPACT (N={})'.format(total_variants),
        fontsize=16, fontweight='bold', pad=20
    )
    plt.xlabel('Variant Consequence', fontsize=14, fontweight='bold')
    plt.ylabel('Number of Variants', fontsize=14, fontweight='bold')

    # Rotate x-axis labels for readability
    plt.xticks(rotation=45, ha='right', fontsize=14, fontweight='bold')
    plt.yticks(fontsize=14, fontweight='bold')

    # Adjust legend position and title
    legend = ax.legend(title='Impact Level', bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=14)
    legend.get_title().set_fontweight('bold')
    for text in legend.get_texts():
        text.set_fontweight('bold')
        text.set_fontsize(14)

    sns.despine(left=False, bottom=False)
    plt.tight_layout(rect=[0, 0.03, 0.95, 0.95])  # Adjust layout for legend
    plt.savefig(output_file, dpi=300)
    print(f"\nSummary Bar Plot saved to: '{output_file}'")
    plt.close()


def plot_consequence_heatmap(df, output_file, top_n=20):
    """
    Generates and saves a heatmap showing consequence distribution across top genes.
    Performs filtering to ensure only gene-associated variants are included.
    """

    # Filter the DataFrame to include ONLY variants with valid gene symbols
    df_heatmap = df[
        df['Gene_Symbol'].notna() &
        (df['Gene_Symbol'] != '') &
        (df['Gene_Symbol'] != '-')
        ].copy()

    print(
        f"Generating heatmap for the Top {top_n} most mutated genes (from {len(df_heatmap)} gene-associated variants)...")

    if df_heatmap.empty:
        print("Not enough gene-associated data to create a heatmap. Skipping.")
        return

    # 1. Identify the top N most frequently mutated genes
    top_genes = df_heatmap['Gene_Symbol'].value_counts().nlargest(top_n).index.tolist()
    df_top_genes = df_heatmap[df_heatmap['Gene_Symbol'].isin(top_genes)]

    if df_top_genes.empty:
        print("Not enough data to create a heatmap with valid genes. Skipping.")
        return

    # 2. Create a contingency table (pivot table of counts)
    heatmap_data = pd.crosstab(
        df_top_genes['Gene_Symbol'],
        df_top_genes['Most_Severe_Consequence']
    )

    # 3. Determine the desired column order for the heatmap (sort by total counts for clarity)
    # Sort consequences by total occurrence across the top genes
    consequence_totals = heatmap_data.sum(axis=0).sort_values(ascending=False).index.tolist()
    heatmap_data = heatmap_data[consequence_totals]

    # --- Create Plot ---
    plt.figure(figsize=(10, max(8, len(top_genes) * 0.5)))  # Dynamic height

    ax = sns.heatmap(
        heatmap_data,
        annot=False,  # Show the count numbers on the map
        fmt='d',  # Format as integers
        cmap='rocket_r',  # Color scheme (reverse rocket)
        linewidths=0.5,  # Lines between cells
        linecolor='black',
        # cbar_kws={'label': 'Number of Variants'} # Removed, replaced by manual setting below
    )

    # --- FIX: Set Color Bar Label to Bold ---
    # Access the color bar object via the collection and set the label with bold weight
    cbar = ax.collections[0].colorbar
    cbar.set_label('Number of Variants', weight='bold', fontsize=14)
    cbar.ax.tick_params(labelsize=14)
    for t in cbar.ax.get_yticklabels():
        t.set_fontweight('bold')
    # --- Customization for Publication Quality ---
    plt.title(
        f'Consequence Distribution Across Top {len(top_genes)} Mutated Genes',
        fontsize=16,
        fontweight='bold',
        pad=20
    )
    plt.ylabel('Gene Symbol', fontsize=16, fontweight='bold')
    plt.xlabel('Most Severe Consequence', fontsize=16, fontweight='bold')

    # Rotate x-axis labels
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=14, fontweight='bold')
    ax.set_yticklabels(ax.get_yticklabels(), ha='right', fontsize=14, fontweight='bold')

    plt.tight_layout(rect=[0, 0.03, 1, 0.95])

    # Save the figure
    plt.savefig(output_file, dpi=300)
    print(f"\nHeatmap saved successfully to: '{output_file}'")
    plt.close()


# --- 3. Main Execution ---
if __name__ == "__main__":

    # Load and clean returns the full DataFrame (including non-gene variants)
    processed_df = load_and_clean_data(VEP_INPUT_FILE)

    if processed_df is not None and not processed_df.empty:
        # Summary Plot: Use the full processed DataFrame
        plot_consequence_summary(processed_df, PLOT_SUMMARY_OUTPUT)

        # Heatmap Plot: The gene-filtering is now handled INSIDE this function
        plot_consequence_heatmap(processed_df, PLOT_HEATMAP_OUTPUT, top_n=20)
    else:
        print("Analysis stopped. No valid data to plot.")
