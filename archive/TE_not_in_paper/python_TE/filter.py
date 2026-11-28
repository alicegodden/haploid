# Title:
# Author:

# first must window- 
# Make sure the output directory exists
mkdir -p window

# Loop over all .vcf files in the current directory
for vcf in *.vcf; do
    # Get the base name without .vcf
    base=$(basename "$vcf" .vcf)

    # Run bedtools window with your parameters
    bedtools window \
        -b /gpfs/home/nfv16zpu/beetle/retroseq/Tcas5.2_TE.0.tab.bed \
        -a "$vcf" \
        -v \
        -w 100 \
        -header \
        > "window/${base}_win100.vcf"

    echo "Processed: $vcf → window/${base}_win100.vcf"
done


# deciding where to set GQ and FL values- let's see where most reads fall - FL no lower than 7
import glob
import os
import matplotlib.pyplot as plt
from collections import Counter
import sys

def parse_vcf(vcf_file):
    """
    Extract GQ and FL values from a VCF file.
    Returns two lists: GQ_values, FL_values
    """
    GQ_list = []
    FL_list = []

    with open(vcf_file, "r") as f:
        for line in f:
            if line.startswith("#"):
                continue

            fields = line.strip().split("\t")
            if len(fields) < 10:
                continue

            format_keys = fields[8].split(":")
            sample_values = fields[9].split(":")

            # Ensure equal length
            if len(format_keys) != len(sample_values):
                continue

            try:
                gq_idx = format_keys.index("GQ")
                fl_idx = format_keys.index("FL")

                # Extract values
                GQ_list.append(float(sample_values[gq_idx]))
                FL_list.append(int(sample_values[fl_idx]))

            except ValueError:
                continue
            except:
                continue

    return GQ_list, FL_list


def main():
    # Collect all VCF files
    vcf_files = glob.glob("*.vcf")

    if not vcf_files:
        print("❌ No VCF files found in this directory.")
        sys.exit(1)

    all_GQ = []
    all_FL = []

    print(f"Found {len(vcf_files)} VCF files. Parsing...")

    # Parse all VCFs
    for v in vcf_files:
        gq_vals, fl_vals = parse_vcf(v)
        all_GQ.extend(gq_vals)
        all_FL.extend(fl_vals)
        print(f"✓ Parsed {v}: {len(fl_vals)} FL, {len(gq_vals)} GQ")

    # ---- FL PLOT (1–8) ----
    fl_counts = Counter(all_FL)
    fl_keys = sorted([k for k in fl_counts.keys() if 1 <= k <= 8])
    fl_values = [fl_counts[k] for k in fl_keys]

    plt.figure(figsize=(8, 5))
    plt.bar(fl_keys, fl_values, color="steelblue")
    plt.xlabel("FL value")
    plt.ylabel("Count")
    plt.title("Distribution of FL values (1–8)")
    plt.xticks(fl_keys)
    plt.tight_layout()
    plt.savefig("FL_distribution.png", dpi=300)
    plt.close()

    print("📊 Saved FL distribution → FL_distribution.png")

    # ---- GQ PLOT ----
    plt.figure(figsize=(10, 5))

    # Bin edges (0–750, step 10)
    bin_edges = range(0, 751, 10)

    plt.hist(all_GQ, bins=bin_edges, color="darkgreen", alpha=0.8, edgecolor="black")

    plt.xlabel("GQ Value")
    plt.ylabel("Frequency")
    plt.title("Distribution of GQ values")

    # Limit axis
    plt.xlim(0, 500)

    # Ticks every 50
    plt.xticks(range(0, 501, 50))

    plt.tight_layout()
    plt.savefig("GQ_distribution.png", dpi=300)
    plt.close()

    print("📊 Saved GQ distribution → GQ_distribution.png")
    print("✨ Done! Plots created successfully.")


if __name__ == "__main__":
    main()

##########################


# now to filter for high quality confident calls
import sys
import os

def filter_vcf(input_vcf, output_vcf):
    """
    Filters a VCF file based on GQ and FL values and writes the result to a new file.
    """
    try:
        with open(input_vcf, 'r') as infile, open(output_vcf, 'w') as outfile:
            header_lines = []
            data_lines = []
            
            # Read header lines and data lines
            for line in infile:
                if line.startswith('#'):
                    header_lines.append(line)
                else:
                    data_lines.append(line)

            # Write header lines to the output file
            for header_line in header_lines:
                outfile.write(header_line)

            # Write filtered data rows to the output file
            for data_line in data_lines:
                fields = data_line.strip().split('\t')
                
                # Ensure there are enough fields to avoid index errors
                if len(fields) < 10:
                    sys.stderr.write(f"Warning: Skipping malformed line in {input_vcf} (fewer than 10 fields): {data_line.strip()}\n")
                    continue

                format_field = fields[8]
                format_values = fields[9].split(':')

                try:
                    gq_index = format_field.split(':').index('GQ')
                    fl_index = format_field.split(':').index('FL')

                    gq_value = float(format_values[gq_index])
                    fl_value = int(format_values[fl_index])
                except ValueError as e:
                    sys.stderr.write(f"Warning: Missing GQ or FL in FORMAT field for line in {input_vcf}. Skipping line. Error: {e}\n")
                    continue
                except IndexError as e:
                    sys.stderr.write(f"Warning: FORMAT values and fields do not match for line in {input_vcf}. Skipping line. Error: {e}\n")
                    continue

                # Filter based on specified criteria
                if gq_value >= 100 and fl_value >= 7:
                    outfile.write(data_line)

            print(f"Filtered data has been written to {output_vcf}")
            
    except FileNotFoundError:
        sys.stderr.write(f"Error: Input file not found: {input_vcf}\n")
        sys.exit(1)
    except Exception as e:
        sys.stderr.write(f"An unexpected error occurred: {e}\n")
        sys.exit(1)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.stderr.write("Usage: python filter_vcf.py <input_vcf_file> <output_vcf_file>\n")
        sys.exit(1)

    input_vcf_arg = sys.argv[1]
    output_vcf_arg = sys.argv[2]
    
    filter_vcf(input_vcf_arg, output_vcf_arg)
