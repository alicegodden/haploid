# Title: Histogram plotting raw vcf with window 100 from Retroseq
# Subtitle: For setting GQ and FL parameters
# Author: Dr. Alice M. Godden

from cyvcf2 import VCF
import numpy as np
import matplotlib.pyplot as plt
import os

# -----------------------------
# INPUT VCF FILES
# -----------------------------
vcf_files = {
    "F0":"F0merged_win100.vcf",
    "F1LAT":"F1LATmerged_win100.vcf",
    "F3LAT":"F3LATmerged_win100.vcf",
    "F1SAT":"F1SATmerged_win100.vcf",
    "F3SAT":"F3SATmerged_win100.vcf"
}

output_dir = "vcf_histograms_combined/"
os.makedirs(output_dir, exist_ok=True)

# GQ bins
gq_bins = np.arange(0, 150, 10)  # 0,10,20,...,140

# -----------------------------
# PRE-COLLECT DATA & FIND MAX Y
# -----------------------------
all_data = {}
max_count = 0  # For fixing y-axis

for vcf_name, vcf_file in vcf_files.items():
    vcf = VCF(vcf_file)
    samples = vcf.samples
    fl_per_sample = {s: [] for s in samples}
    gq_per_sample = {s: [] for s in samples}

    for v in vcf:
        if 'FL' in v.FORMAT:
            fl_array = v.format('FL')
            for i, s in enumerate(samples):
                fl_per_sample[s].extend(fl_array[:, i])
        if 'GQ' in v.FORMAT:
            gq_array = v.format('GQ')
            for i, s in enumerate(samples):
                gq_per_sample[s].extend(gq_array[:, i])

    # Compute max counts per histogram for Y-axis
    for s in samples:
        fl_counts, _ = np.histogram(fl_per_sample[s], bins=range(0, max(fl_per_sample[s])+2))
        gq_counts, _ = np.histogram(gq_per_sample[s], bins=gq_bins)
        max_count = max(max_count, fl_counts.max(), gq_counts.max())

    all_data[vcf_name] = {
        'samples': samples,
        'fl': fl_per_sample,
        'gq': gq_per_sample
    }

# -----------------------------
# PLOT ALL HISTOGRAMS IN ONE FIGURE
# -----------------------------
# Determine layout
total_samples = sum(len(data['samples']) for data in all_data.values())
fig, axes = plt.subplots(total_samples, 2, figsize=(14, 3*total_samples), sharex=False, sharey=False)
if total_samples == 1:
    axes = np.array([axes])

row = 0
for vcf_name, data in all_data.items():
    samples = data['samples']
    for s in samples:
        # FL histogram
        ax_fl = axes[row, 0]
        ax_fl.hist(data['fl'][s], bins=range(0, max(data['fl'][s]) + 2), color='orange', edgecolor='black')
        ax_fl.set_title(f"{vcf_name} - FL", weight='bold')
        ax_fl.set_xlabel("FL", weight='bold')
        ax_fl.set_ylabel("Count", weight='bold')
        ax_fl.set_ylim(0, max_count + 5)

        # Make tick labels bold
        for tick in ax_fl.get_xticklabels():
            tick.set_fontweight('bold')
        for tick in ax_fl.get_yticklabels():
            tick.set_fontweight('bold')

        # GQ histogram
        ax_gq = axes[row, 1]
        ax_gq.hist(data['gq'][s], bins=gq_bins, color='purple', edgecolor='black')
        ax_gq.set_title(f"{vcf_name} - GQ", weight='bold')
        ax_gq.set_xlabel("GQ", weight='bold')
        ax_gq.set_ylabel("Count", weight='bold')
        ax_gq.set_xticks(gq_bins)
        ax_gq.set_ylim(0, max_count + 5)

        # Make tick labels bold
        for tick in ax_gq.get_xticklabels():
            tick.set_fontweight('bold')
        for tick in ax_gq.get_yticklabels():
            tick.set_fontweight('bold')

        row += 1

plt.tight_layout()
plt.suptitle("FL & GQ distributions for all VCFs", weight='bold', fontsize=16, y=1.02)
plt.savefig(os.path.join(output_dir, "All_VCFs_FL_GQ_histograms.png"), dpi=300, bbox_inches='tight')
plt.close()

print("Combined histograms saved in:", output_dir)

