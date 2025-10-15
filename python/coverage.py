# Title: Plotting depth
# Subtitle: For bam files for Retroseq and Variant calling after downsampling
# Author: Dr. Alice M. Godden


import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os

# --- Configuration ---
DATA_FILE = 'HAPLOID_DEPTH_STATS_25.csv'
PLOT_FILE = 'sequencing_depth_plot_haploid.png'

# --- 1. Load Data ---
try:
    df = pd.read_csv(DATA_FILE)
    print(f"Successfully loaded data from {DATA_FILE}")
except FileNotFoundError:
    print(f"Error: Data file not found at {DATA_FILE}. Please ensure it exists.")
    exit()
except Exception as e:
    print(f"An error occurred while reading the CSV: {e}")
    exit()

# FIX: Explicitly ensure all missing treatment values (NaN) are the string 'None'
df['Treatment'].fillna('None', inplace=True)

# --- 2. Set Global Plotting Style (Bold Font) ---
# We set rcParams to make text bold globally. This affects most elements.
plt.rcParams['font.weight'] = 'bold'
plt.rcParams['axes.labelweight'] = 'bold'
plt.rcParams['axes.titleweight'] = 'bold'
plt.rcParams['font.size'] = 12

# --- 3. Create the Grouped Plot ---

# Define the order of treatments to ensure 'None' plots first and correctly
# Use .astype(str) to convert the column to a consistent string type before sorting.
TREATMENT_ORDER = sorted(df['Treatment'].astype(str).unique().tolist(), key=lambda x: (x != 'None', x))
print(f"Plotting with Treatment Order: {TREATMENT_ORDER}")

# Use errorbar='sd' (Standard Deviation) for more robust plotting with single groups (like F0)
g = sns.catplot(
    data=df,
    x='Generation',
    y='Depth',
    hue='Treatment',
    hue_order=TREATMENT_ORDER,
    kind='bar',
    palette='inferno',
    errorbar='sd', # Use Standard Deviation instead of CI for robustness
    capsize=0.2, # Added capsize to ensure single bars (like F0) always draw
    aspect=1.0,
    height=7 # Increased height slightly to prevent cropping
)

# --- 4. Customize and Finalize Plot Elements ---

# Use fig.suptitle for better integration with catplot and to avoid cropping
g.fig.suptitle(
    "Sequencing Depth Grouped by Generation and Treatment",
    fontweight='bold',
    fontsize=16,
    y=1.02 # Adjust title position slightly
)

# Set Axis Labels
g.set_axis_labels(
    x_var="Generation",
    y_var="Average Sequencing Depth (X)",
    fontweight='bold',
    fontsize=14
)

# Set Legend Title to bold
g._legend.set_title("Treatment", prop={'weight':'bold', 'size':12})

# Make sure all tick labels are also bold
for ax in g.axes.flat:
    for label in ax.get_xticklabels():
        label.set_fontweight('bold')
    for label in ax.get_yticklabels():
        label.set_fontweight('bold')

# FIX: Use subplots_adjust instead of tight_layout to reliably prevent suptitle cropping
g.fig.subplots_adjust(top=0.9)


# Save the plot
plt.savefig(PLOT_FILE, dpi=300)
print(f"\nPlot successfully generated and saved as '{PLOT_FILE}'")
plt.close()
