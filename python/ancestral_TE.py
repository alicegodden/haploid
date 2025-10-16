# Title: Ancestral TEs unique and retained from Retroseq
# Author: Dr. Alice M. Godden

import argparse
import os
import csv
from typing import Set, Dict, Tuple, List, Callable, Any
from collections import defaultdict

# Define default filenames based on your request
# Note: I'm using generic defaults here for maximum compatibility,
# but the script will accept your specified paths via command line arguments.
DEFAULT_F0_VCF = "/Users/alicegodden/PycharmProjects/retroseq/haploid_2025/retroseq_unique_25/F0merged_win100_Gq_40_FL_7.vcf"
DEFAULT_F1_VCF = "/Users/alicegodden/PycharmProjects/retroseq/haploid_2025/retroseq_unique_25/F1LATmerged_win100_Gq_40_FL_7.vcf"
DEFAULT_F3_VCF = "/Users/alicegodden/PycharmProjects/retroseq/haploid_2025/retroseq_unique_25/F3LATmerged_win100_Gq_40_FL_7.vcf"


# Type alias for clarity: Key is CHROM:POS, Value is TE Family Name (e.g., 'Alu', 'L1')
VariantMap = Dict[str, str]


def read_vcf_variants(vcf_path: str) -> VariantMap:
    """
    Parses a VCF file and extracts a unique identifier (CHROM:POS) for each variant
    and its TE family from the MEINFO field.
    """
    variants: VariantMap = {}
    print(f"Reading variants from: {vcf_path}")

    if not os.path.exists(vcf_path):
        print(f"Error: VCF file not found at {vcf_path}")
        return variants

    row_count = 0
    with open(vcf_path, 'r') as f:
        # Use csv.reader for robust handling of tab-delimited VCF columns
        reader = csv.reader(f, delimiter='\t')

        for row in reader:
            if not row or row[0].startswith('#'):
                # Skip header lines and empty lines
                continue

            row_count += 1

            try:
                # VCF columns: 0:CHROM, 1:POS, 7:INFO
                chrom = row[0]
                pos = row[1]
                # ALT column is not needed for this extraction, INFO is column 7
                info_field = row[7]

                # Create a unique identifier key: e.g., 'Chr1:1234567'
                variant_key = f"{chrom}:{pos}"
                te_family = "Unknown"

                # --- Robust Extraction of TE Family from MEINFO ---

                # Find the starting index of 'MEINFO='
                meinfo_start = info_field.find('MEINFO=')

                if meinfo_start != -1:
                    # Calculate the index right after 'MEINFO='
                    start_index = meinfo_start + len('MEINFO=')

                    # Find the index of the next semicolon ';' (which marks the end of the MEINFO tag)
                    end_index = info_field.find(';', start_index)

                    # If no semicolon is found, the MEINFO tag runs to the end of the INFO field
                    if end_index == -1:
                        end_index = len(info_field)

                    # Extract the raw data segment (e.g., 'DNA,59903449,59903450,NA')
                    meinfo_segment = info_field[start_index:end_index]

                    # The TE Family is the first comma-separated component
                    te_family = meinfo_segment.split(',')[0].strip()

                variants[variant_key] = te_family

                # --- Debugging Print Statement for the first 5 rows ---
                if row_count <= 5 and te_family != "Unknown":
                    print(f"  [DEBUG] Row {row_count}: Extracted TE Family '{te_family}' for {variant_key}")

            except IndexError:
                print(f"Warning: Skipping malformed line in {vcf_path}: {row}")

    print(f"  -> Found {len(variants)} unique variants with families.")
    return variants


def write_results(filename: str, variant_map: VariantMap, description: str):
    """Writes the resulting variant keys and their TE families to a specified output file."""
    output_path = f"TE_{filename}_Family.txt"

    # Calculate family counts for the header
    family_counts: Dict[str, int] = defaultdict(int)
    for family in variant_map.values():
        family_counts[family] += 1

    # Format family counts for the header
    count_summary = ", ".join([f"{family}: {count}" for family, count in sorted(family_counts.items())])

    with open(output_path, 'w') as f:
        f.write(f"# {description} ({len(variant_map)} TEs total)\n")
        f.write(f"# Family Breakdown: {count_summary}\n")
        f.write("# CHROM:POS\tTE_FAMILY\n")

        # Write out the results sorted by CHROM:POS
        for variant_key in sorted(variant_map.keys()):
            f.write(f"{variant_key}\t{variant_map[variant_key]}\n")

    print(f"Results saved to: {output_path}")


# Import defaultdict now that it is needed
from collections import defaultdict


def main():
    parser = argparse.ArgumentParser(
        description="Filter Transposable Elements (TEs) across three VCF generations (F0, F1LAT, F3LAT) and retains TE family information."
    )
    # The user's specific file paths are used here if the script is run without arguments
    parser.add_argument('-f0', '--vcf_f0',
                        default="/Users/alicegodden/PycharmProjects/retroseq/haploid_2025/retroseq_unique_25/F0merged_win100_Gq_40_FL_7.vcf",
                        help=f"Path to the F0 generation VCF file (Default: {DEFAULT_F0_VCF})")
    parser.add_argument('-f1', '--vcf_f1',
                        default="/Users/alicegodden/PycharmProjects/retroseq/haploid_2025/retroseq_unique_25/F1SATmerged_win100_Gq_40_FL_7.vcf",
                        help=f"Path to the F1LAT generation VCF file (Default: {DEFAULT_F1_VCF})")
    parser.add_argument('-f3', '--vcf_f3',
                        default="/Users/alicegodden/PycharmProjects/retroseq/haploid_2025/retroseq_unique_25/F3SATmerged_win100_Gq_40_FL_7.vcf",
                        help=f"Path to the F3LAT generation VCF file (Default: {DEFAULT_F3_VCF})")

    args = parser.parse_args()

    # --- 1. Load Data ---
    # S_F* now stores Dict[CHROM:POS, TE_FAMILY]
    S_F0 = read_vcf_variants(args.vcf_f0)
    S_F1 = read_vcf_variants(args.vcf_f1)
    S_F3 = read_vcf_variants(args.vcf_f3)

    if not S_F0 and not S_F1 and not S_F3:
        print("\n[ERROR] No variants loaded. Check VCF file paths and format.")
        return

    print("\n--- Applying Set Logic to Track TEs ---")

    # Get the keys (CHROM:POS) for set operations
    K_F0 = set(S_F0.keys())
    K_F1 = set(S_F1.keys())
    K_F3 = set(S_F3.keys())

    # --- 2. Logic for Retained TEs (Inherited) ---
    # TEs present in all three generations. Intersection of keys
    retained_keys = K_F0.intersection(K_F1, K_F3)
    retained_TEs: VariantMap = {key: S_F3.get(key, "Unknown") for key in retained_keys}

    # --- 3. Logic for Unique TEs in F0 (New Calculation) ---
    # TEs present in F0, but NOT present in F1 OR F3.
    all_descendant_keys = K_F1.union(K_F3)
    unique_F0_keys = K_F0.difference(all_descendant_keys)
    unique_F0_TEs: VariantMap = {key: S_F0.get(key, "Unknown") for key in unique_F0_keys}

    # --- 4. Logic for Unique TEs in F1 (New Calculation) ---
    # TEs present in F1, but NOT present in F0 OR F3.
    ancestral_and_descendant_keys = K_F0.union(K_F3)
    unique_F1_keys = K_F1.difference(ancestral_and_descendant_keys)
    unique_F1_TEs: VariantMap = {key: S_F1.get(key, "Unknown") for key in unique_F1_keys}

    # --- 5. Logic for Unique TEs (New Insertions) ---
    # TEs present in F3LAT, but NOT present in F0 OR F1LAT.
    all_ancestral_keys = K_F0.union(K_F1)
    unique_F3_keys = K_F3.difference(all_ancestral_keys)
    unique_F3_TEs: VariantMap = {key: S_F3[key] for key in unique_F3_keys}

    # --- 6. Logic for TEs Removed (F1 to F3) ---
    # TEs present in F1LAT, but NOT present in F3LAT.
    removed_F1_F3_keys = K_F1.difference(K_F3)
    removed_F1_F3_TEs: VariantMap = {key: S_F1.get(key, "Unknown") for key in removed_F1_F3_keys}

    # --- 7. Logic for TEs Retained in F1 and F3 ---
    # TEs present in F1LAT AND F3LAT (the direct overlap).
    retained_F1_F3_keys = K_F1.intersection(K_F3)
    retained_F1_F3_TEs: VariantMap = {key: S_F3.get(key, "Unknown") for key in retained_F1_F3_keys}

    # --- 8. Logic for TEs Novel in F1 and Retained in F3 ---
    # TEs novel in F1 (present in F1, NOT present in F0) AND retained in F3.
    novel_F1_keys = K_F1.difference(K_F0)
    novel_F1_retained_F3_keys = novel_F1_keys.intersection(K_F3)
    novel_F1_retained_F3_TEs: VariantMap = {key: S_F3.get(key, "Unknown") for key in novel_F1_retained_F3_keys}

    print(f"\n[SUMMARY] Retained TEs (F0 & F1 & F3): {len(retained_TEs)}")
    print(f"[SUMMARY] TEs Unique to F0: {len(unique_F0_TEs)}")
    print(f"[SUMMARY] TEs Unique to F1: {len(unique_F1_TEs)}")
    print(f"[SUMMARY] TEs (F1 & F3 only): {len(retained_F1_F3_TEs)}")
    print(f"[SUMMARY] TEs (Novel in F1 & Retained in F3): {len(novel_F1_retained_F3_TEs)}")
    print(f"[SUMMARY] Unique TEs (F3 only): {len(unique_F3_TEs)}")
    print(f"[SUMMARY] Removed TEs (F1 not in F3): {len(removed_F1_F3_TEs)}")

    # --- 9. Write Results ---
    write_results("RETAINED_ALL", retained_TEs, "Transposable Elements (TEs) retained across F0, F1LAT, and F3LAT.")
    write_results("UNIQUE_F0", unique_F0_TEs,
                  "Transposable Elements (TEs) unique to the F0 generation (not in F1LAT or F3LAT).")
    write_results("UNIQUE_F1", unique_F1_TEs,
                  "Transposable Elements (TEs) unique to the F1LAT generation (not in F0 or F3LAT).")
    write_results("RETAINED_F1_F3", retained_F1_F3_TEs, "Transposable Elements (TEs) present in BOTH F1LAT and F3LAT.")
    write_results("NOVEL_F1_RETAINED_F3", novel_F1_retained_F3_TEs,
                  "Transposable Elements (TEs) novel in F1 (not in F0) and retained in F3LAT.")
    write_results("UNIQUE_F3", unique_F3_TEs,
                  "Transposable Elements (TEs) unique to the F3LAT generation (not in F0 or F1LAT).")
    write_results("REMOVED_F1_F3", removed_F1_F3_TEs,
                  "Transposable Elements (TEs) present in F1LAT but NOT found in F3LAT.")


if __name__ == "__main__":
    main()
