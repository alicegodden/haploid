# Title: SnpSift Case Control outputs plotted as volcano
# Author: Dr. Alice M. Godden

# Purpose- taking CaseControl outputs from Snp sift and looking for enriched and depleted variants in SAT (ctrl) and LAT (exp) groups

#F1
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import re

# Load full file without column restriction
df_raw = pd.read_csv("362_F1SvF1L_CC_HIGH_p0.05.eff.vcf ", sep="\t", comment="#", header=None)

# Extract first 8 columns
df = df_raw.iloc[:, :8]
df.columns = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]

# Extract genotype counts and p-values
def extract_counts(info, label):
    match = re.search(f"{label}=([0-9]+),([0-9]+),([0-9]+)", info)
    return tuple(map(int, match.groups())) if match else (None, None, None)

def extract_gene(info):
    ann_match = re.search(r"ANN=([^;]+)", info)
    if not ann_match:
        return None
    annotations = ann_match.group(1).split(",")
    for ann in annotations:
        fields = ann.split("|")
        if len(fields) > 3:
            gene = fields[3]
            if gene and not gene.startswith("ENSDARG"):
                return gene
    return None

df["gene"] = df["INFO"].apply(extract_gene)


def extract_p(info):
    match = re.search(r"CC_TREND=([0-9.eE+-]+)", info)
    return float(match.group(1)) if match else None

df[["case_aa", "case_ab", "case_bb"]] = df["INFO"].apply(lambda x: pd.Series(extract_counts(x, "Cases")))
df[["ctrl_aa", "ctrl_ab", "ctrl_bb"]] = df["INFO"].apply(lambda x: pd.Series(extract_counts(x, "Controls")))
df["cc_trend"] = df["INFO"].apply(extract_p)

# Drop rows with missing data
df = df.dropna(subset=["case_aa", "case_ab", "case_bb", "ctrl_aa", "ctrl_ab", "ctrl_bb", "cc_trend"])

# Calculate allele counts and frequencies
df["case_ref"] = 2 * df["case_aa"] + df["case_ab"]
df["case_alt"] = 2 * df["case_bb"] + df["case_ab"]
df["ctrl_ref"] = 2 * df["ctrl_aa"] + df["ctrl_ab"]
df["ctrl_alt"] = 2 * df["ctrl_bb"] + df["ctrl_ab"]

df = df[(df["case_ref"] + df["case_alt"] > 0) & (df["ctrl_ref"] + df["ctrl_alt"] > 0)]

df["case_freq"] = df["case_alt"] / (df["case_alt"] + df["case_ref"])
df["ctrl_freq"] = df["ctrl_alt"] / (df["ctrl_alt"] + df["ctrl_ref"])
df["freq_diff"] = df["case_freq"] - df["ctrl_freq"]
df["log_p"] = -np.log10(df["cc_trend"])

# Filter for significant variants
significant = df[df["cc_trend"] < 0.05]
enriched = significant[significant["freq_diff"] > 0]
depleted = significant[significant["freq_diff"] < 0]

# Export to TSV
enriched.to_csv("significant_enriched_variants_f1.tsv", sep="\t", index=False, columns=["CHROM", "POS", "REF", "ALT", "case_freq", "ctrl_freq", "freq_diff", "cc_trend", "log_p", "gene"])
depleted.to_csv("significant_depleted_variants_f1.tsv", sep="\t", index=False, columns=["CHROM", "POS", "REF", "ALT", "case_freq", "ctrl_freq", "freq_diff", "cc_trend", "log_p", "gene"])


# Nature-style volcano plot
plt.figure(figsize=(10, 12))


# Plot all points
plt.scatter(df["freq_diff"], df["log_p"], c="lightgrey", edgecolor="black", alpha=0.3, label="All variants")
# Annotate top enriched and depleted variants
# Annotate top enriched and depleted variants with arrows
top_enriched = enriched.sort_values("log_p", ascending=False).head(5)
top_depleted = depleted.sort_values("log_p", ascending=False).head(5)

used_y_positions = []

def annotate_variant(row, color):
    # Horizontal offset based on enrichment direction
    if row["freq_diff"] > 0:
        x_offset = 0.011
        ha = "left"
    else:
        x_offset = -0.011
        ha = "right"

    # Start with default vertical offset
    label_y = row["log_p"] - 0.025

    # Push label vertically if overlapping
    while any(abs(label_y - used_y) < 0.045 for used_y in used_y_positions):
        label_y += 0.05

    used_y_positions.append(label_y)

    plt.annotate(
        row["gene"],
        xy=(row["freq_diff"], row["log_p"]),
        xytext=(row["freq_diff"] + x_offset, label_y),
        textcoords="data",
        arrowprops=dict(arrowstyle="-", color=color, lw=0.75),
        fontsize=10,
        fontweight="bold",
        color=color,
        ha=ha
    )


for _, row in top_enriched.iterrows():
    annotate_variant(row, "#f47d57")

for _, row in top_depleted.iterrows():
    annotate_variant(row, "#691f55")


# Highlight enriched and depleted
plt.scatter(enriched["freq_diff"], enriched["log_p"], c="#f47d57", edgecolor="black", alpha=0.7, label="Enriched in LAT")
plt.scatter(depleted["freq_diff"], depleted["log_p"], c="#691f55", edgecolor="black", alpha=0.7, label="Enriched in SAT")
# Count enriched and control variants
n_case = len(enriched)
n_control = len(depleted)

# Add counts to the plot
# Get axis limits
x_min, x_max = plt.xlim()
y_min, y_max = plt.ylim()

# Count variants
n_case = len(enriched)
n_control = len(depleted)

# Position counts inside the plot
plt.text(x_min + 0.01, y_max - 0.375, f"Enriched in SAT: {n_control}",
         fontsize=11, fontweight="bold", color="#691f55", ha="left")

plt.text(x_max - 0.01, y_max - 0.375, f"Enriched in LAT: {n_case}",
         fontsize=11, fontweight="bold", color="#f47d57", ha="right")

# Significance threshold
plt.axhline(-np.log10(0.05), color="navy", linestyle="--", linewidth=1, label="p = 0.05")

# Labels and aesthetics
plt.xlabel("Allele Frequency Difference (Case - Control)", fontsize=14, fontweight='bold')
plt.ylabel("-log10(CC_TREND)", fontsize=14, fontweight='bold')
plt.title("High impact variants SnpSift CaseControl- F1 SAT v F1 LAT", fontsize=16, fontweight='bold')
plt.xticks(fontsize=12, fontweight='bold')
plt.yticks(fontsize=12, fontweight='bold')
plt.grid(True, linestyle=":", linewidth=0.5)
plt.legend(frameon=False, fontsize=12)
plt.tight_layout()
plt.savefig('F1SvL_cctrend005_HIGH_volcano.png', dpi=300, bbox_inches='tight')
plt.show()



# F3
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import re

# Load full file without column restriction
df_raw = pd.read_csv("362_F3SvF3L_CC_HIGH_p0.05.eff.vcf", sep="\t", comment="#", header=None)

# Extract first 8 columns
df = df_raw.iloc[:, :8]
df.columns = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]

# Extract genotype counts and p-values
def extract_counts(info, label):
    match = re.search(f"{label}=([0-9]+),([0-9]+),([0-9]+)", info)
    return tuple(map(int, match.groups())) if match else (None, None, None)

def extract_gene(info):
    ann_match = re.search(r"ANN=([^;]+)", info)
    if not ann_match:
        return None
    annotations = ann_match.group(1).split(",")
    for ann in annotations:
        fields = ann.split("|")
        if len(fields) > 3:
            gene = fields[3]
            if gene and not gene.startswith("ENSDARG"):
                return gene
    return None

df["gene"] = df["INFO"].apply(extract_gene)


def extract_p(info):
    match = re.search(r"CC_TREND=([0-9.eE+-]+)", info)
    return float(match.group(1)) if match else None

df[["case_aa", "case_ab", "case_bb"]] = df["INFO"].apply(lambda x: pd.Series(extract_counts(x, "Cases")))
df[["ctrl_aa", "ctrl_ab", "ctrl_bb"]] = df["INFO"].apply(lambda x: pd.Series(extract_counts(x, "Controls")))
df["cc_trend"] = df["INFO"].apply(extract_p)

# Drop rows with missing data
df = df.dropna(subset=["case_aa", "case_ab", "case_bb", "ctrl_aa", "ctrl_ab", "ctrl_bb", "cc_trend"])

# Calculate allele counts and frequencies
df["case_ref"] = 2 * df["case_aa"] + df["case_ab"]
df["case_alt"] = 2 * df["case_bb"] + df["case_ab"]
df["ctrl_ref"] = 2 * df["ctrl_aa"] + df["ctrl_ab"]
df["ctrl_alt"] = 2 * df["ctrl_bb"] + df["ctrl_ab"]

df = df[(df["case_ref"] + df["case_alt"] > 0) & (df["ctrl_ref"] + df["ctrl_alt"] > 0)]

df["case_freq"] = df["case_alt"] / (df["case_alt"] + df["case_ref"])
df["ctrl_freq"] = df["ctrl_alt"] / (df["ctrl_alt"] + df["ctrl_ref"])
df["freq_diff"] = df["case_freq"] - df["ctrl_freq"]
df["log_p"] = -np.log10(df["cc_trend"])

# Filter for significant variants
significant = df[df["cc_trend"] < 0.05]
enriched = significant[significant["freq_diff"] > 0]
depleted = significant[significant["freq_diff"] < 0]

# Export to TSV
enriched.to_csv("significant_enriched_variants.tsv", sep="\t", index=False, columns=["CHROM", "POS", "REF", "ALT", "case_freq", "ctrl_freq", "freq_diff", "cc_trend", "log_p", "gene"])
depleted.to_csv("significant_depleted_variants.tsv", sep="\t", index=False, columns=["CHROM", "POS", "REF", "ALT", "case_freq", "ctrl_freq", "freq_diff", "cc_trend", "log_p", "gene"])


# Nature-style volcano plot
plt.figure(figsize=(10, 12))


# Plot all points
plt.scatter(df["freq_diff"], df["log_p"], c="lightgrey", edgecolor="black", alpha=0.3, label="All variants")
# Annotate top enriched and depleted variants
# Annotate top enriched and depleted variants with arrows
top_enriched = enriched.sort_values("log_p", ascending=False).head(5)
top_depleted = depleted.sort_values("log_p", ascending=False).head(5)

used_y_positions = []

plt.scatter(df["freq_diff"], df["log_p"], c="lightgrey", edgecolor="black", alpha=0.3, label="All variants")
# Annotate top enriched and depleted variants
# Annotate top enriched and depleted variants with arrows
top_enriched = enriched.sort_values("log_p", ascending=False).head(6)
top_depleted = depleted.sort_values("log_p", ascending=False).head(6)

def annotate_variant(row, color):
    plt.annotate(
        row["gene"],  # text label
        xy=(row["freq_diff"], row["log_p"]),  # point to annotate
        xytext=(row["freq_diff"] + 0.001, row["log_p"] + 0.001),  # label position
        textcoords="data",
        #arrowprops=dict(arrowstyle="-", color=color, lw=0.75),
        fontsize=10,
        fontweight="bold",
        color=color,
        ha="left"
    )

for _, row in top_enriched.iterrows():
    annotate_variant(row, "#f47d57")

for _, row in top_depleted.iterrows():
    annotate_variant(row, "#691f55")


# Highlight enriched and depleted
plt.scatter(enriched["freq_diff"], enriched["log_p"], c="#f47d57", edgecolor="black", alpha=0.7, label="Enriched in LAT")
plt.scatter(depleted["freq_diff"], depleted["log_p"], c="#691f55", edgecolor="black", alpha=0.7, label="Enriched in SAT")
# Count enriched and control variants
n_case = len(enriched)
n_control = len(depleted)

# Add counts to the plot
# Get axis limits
x_min, x_max = plt.xlim()
y_min, y_max = plt.ylim()

# Count variants
n_case = len(enriched)
n_control = len(depleted)

# Position counts inside the plot
plt.text(x_min + 0.01, y_max - 0.375, f"Enriched in SAT: {n_control}",
         fontsize=11, fontweight="bold", color="#691f55", ha="left")

plt.text(x_max - 0.01, y_max - 0.375, f"Enriched in LAT: {n_case}",
         fontsize=11, fontweight="bold", color="#f47d57", ha="right")

# Significance threshold
plt.axhline(-np.log10(0.05), color="navy", linestyle="--", linewidth=1, label="p = 0.05")

# Labels and aesthetics
plt.xlabel("Allele Frequency Difference (Case - Control)", fontsize=14, fontweight='bold')
plt.ylabel("-log10(CC_TREND)", fontsize=14, fontweight='bold')
plt.title("High impact variants SnpSift CaseControl- F3 SAT v F3 LAT", fontsize=16, fontweight='bold')
plt.xticks(fontsize=12, fontweight='bold')
plt.yticks(fontsize=12, fontweight='bold')
plt.grid(True, linestyle=":", linewidth=0.5)
plt.legend(frameon=False, fontsize=12)
plt.tight_layout()
plt.savefig('F3SvL_cctrend005_HIGH_volcano.png', dpi=300, bbox_inches='tight')
plt.show()

# to generate files for Ensembl VEP online :
# awk 'BEGIN { OFS="\t" } NR>1 { print $1, $2, ".", $3, $4, ".", ".", "." }' significant_depleted_variants_f1.tsv> vep_input_depleted_f1.tsv
# awk 'BEGIN { OFS="\t" } NR>1 { print $1, $2, ".", $3, $4, ".", ".", "." }' significant_enriched_variants_f1.tsv> vep_input_enriched_f1.tsv
# awk 'BEGIN { OFS="\t" } NR>1 { print $1, $2, ".", $3, $4, ".", ".", "." }' significant_enriched_variants_f3.tsv> vep_input_enriched_f3.tsv
# awk 'BEGIN { OFS="\t" } NR>1 { print $1, $2, ".", $3, $4, ".", ".", "." }' significant_depleted_variants_f1.tsv> vep_input_depleted_f1.tsv

