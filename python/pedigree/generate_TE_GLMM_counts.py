# Title: Generate count data for GLMM analysis of TE family gained/lost/retained F1/F3 SAT/LAT pedigree each family
# Author: Dr. Alice M. Godden

#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import defaultdict
from typing import Dict, Set, List

# =========================
# CONFIGURATION
# =========================

BASE_DIR = Path("families")   # parent directory containing family folders
OUTPUT_CSV = "TE_family_GLMM_counts.csv"

# (older_gen, younger_gen, treatment, transition_label)
TRANSITIONS = [
    ("F0", "F1SAT", "SAT", "F0_F1"),
    ("F0", "F1LAT", "LAT", "F0_F1"),
    ("F1SAT", "F3SAT", "SAT", "F1_F3"),
    ("F1LAT", "F3LAT", "LAT", "F1_F3"),
]

# =========================
# VCF PARSING
# =========================

def read_vcf_te_families(vcf_path: Path) -> Dict[str, Set[str]]:
    """
    Parse a single VCF file.

    Returns
    -------
    Dict[str, Set[str]]
        { TE_FAMILY : set(CHROM:POS) }

    NOTE:
    TE families are normalized by taking the first term before '-'
    e.g. 'RC-LINE-hybrid' -> 'RC'
    """
    te_map = defaultdict(set)

    with open(vcf_path) as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row or row[0].startswith("#"):
                continue

            chrom, pos, info = row[0], row[1], row[7]
            key = f"{chrom}:{pos}"

            te_family = "Unknown"
            if "MEINFO=" in info:
                meinfo = info.split("MEINFO=")[1].split(";")[0]
                raw_family = meinfo.split(",")[0].strip()
                te_family = raw_family.split("-")[0]  # 👈 NORMALIZATION

            te_map[te_family].add(key)

    return te_map


def load_generation(gen_dir: Path) -> Dict[str, Set[str]]:
    """
    Union all VCFs within a generation directory.

    A TE is considered present in a generation if it appears in >=1 sample.
    """
    merged = defaultdict(set)

    for vcf in gen_dir.glob("*.vcf"):
        sample_map = read_vcf_te_families(vcf)
        for tefam, sites in sample_map.items():
            merged[tefam] |= sites

    return merged


# =========================
# COMPARISON LOGIC
# =========================

def compare_generations(old: Dict[str, Set[str]],
                        new: Dict[str, Set[str]]) -> List[Dict]:
    """
    Compare two generations at the TE-family level.

    Returns rows with:
        retained = present in both
        deleted  = present only in old
        gained   = present only in new
    """
    rows = []

    for tefam in set(old) | set(new):
        old_sites = old.get(tefam, set())
        new_sites = new.get(tefam, set())

        rows.append({
            "TE_family": tefam,
            "retained": len(old_sites & new_sites),
            "deleted": len(old_sites - new_sites),
            "gained": len(new_sites - old_sites),
        })

    return rows


# =========================
# MAIN PIPELINE
# =========================

def main():
    all_rows = []

    for family_dir in BASE_DIR.iterdir():
        if not family_dir.is_dir():
            continue

        family = family_dir.name
        print(f"Processing family: {family}")

        # Load all available generations for this family
        generations = {}
        for gen in ["F0", "F1SAT", "F1LAT", "F3SAT", "F3LAT"]:
            gen_path = family_dir / gen
            if gen_path.exists():
                generations[gen] = load_generation(gen_path)

        # Apply transitions
        for old_g, new_g, treatment, transition in TRANSITIONS:
            if old_g in generations and new_g in generations:
                rows = compare_generations(
                    generations[old_g],
                    generations[new_g]
                )

                for r in rows:
                    all_rows.append({
                        "family": family,
                        "transition": transition,
                        "treatment": treatment,
                        **r
                    })

    # Write GLMM-ready CSV
    with open(OUTPUT_CSV, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "family",
                "transition",
                "treatment",
                "TE_family",
                "retained",
                "deleted",
                "gained",
            ],
        )
        writer.writeheader()
        writer.writerows(all_rows)

    print(f"\n✅ GLMM-ready counts written to: {OUTPUT_CSV}")


if __name__ == "__main__":
    main()
