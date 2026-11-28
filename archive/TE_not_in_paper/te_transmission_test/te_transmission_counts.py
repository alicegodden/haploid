#!/usr/bin/env python3
"""
TE transmission test, F0 -> F1, within families.

For each family:
  - paternal sites = sire calls with no dam call within W bp
  - maternal sites = dam calls with no sire call within W bp
  - nearby calls (< W bp) from the same parent are merged into one site
For each F1 offspring (SAT and LAT):
  - count how many paternal / maternal sites it carries (a call within W bp)

Output: one row per offspring x origin, ready for a binomial GLMM.

Uses RAW RetroSeq calls (../family/<GEN>/<name>.vcf) because the
reference-TE window filter removed most real insertions. Falls back to the
file in the family folder if the raw file is missing (and says so).

Usage (from retroseq/362/ped):
    python3 te_transmission_counts.py --families families --raw ../family \
        --window 200 --out transmission_counts.csv
"""
import argparse
import bisect
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

SUFFIX = "_win100_filtered"


def read_positions(vcf):
    """Return {chrom: sorted unique positions} and the number of call lines."""
    pos = defaultdict(set)
    n = 0
    with open(vcf) as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            p = line.split("\t", 2)
            pos[p[0]].add(int(p[1]))
            n += 1
    return {c: sorted(v) for c, v in pos.items()}, n


def merge_sites(pos, w):
    """Collapse positions closer than w bp into one site (keep the first)."""
    out = {}
    for c, arr in pos.items():
        keep = []
        for p in arr:
            if not keep or p - keep[-1] > w:
                keep.append(p)
        out[c] = keep
    return out


def has_near(arr, p, w):
    i = bisect.bisect_left(arr, p - w)
    return i < len(arr) and arr[i] <= p + w


def subtract(a, b, w):
    """Sites in a with no site in b within w bp."""
    return {c: [p for p in arr if not has_near(b.get(c, []), p, w)]
            for c, arr in a.items()}


def count_carried(sites, kid, w):
    n = carried = 0
    for c, arr in sites.items():
        k = kid.get(c, [])
        for p in arr:
            n += 1
            if has_near(k, p, w):
                carried += 1
    return n, carried


def parent_sex(name):
    """M or F from names like R0751-S0244_M1350_... or QL-1688-f20_..."""
    if re.search(r"(^|[_-])[Mm]\d", name):
        return "M"
    if re.search(r"(^|[_-])[Ff]\d", name):
        return "F"
    return None


def raw_path(vcf, gen, raw_root):
    name = vcf.name.replace(SUFFIX, "")
    cand = raw_root / gen / name
    return cand if cand.exists() else None


def load(vcf, gen, raw_root, use_filtered):
    path = vcf
    if not use_filtered:
        rp = raw_path(vcf, gen, raw_root)
        if rp is None:
            sys.stderr.write(f"  WARNING: no raw file for {vcf.name}; using family-folder file\n")
        else:
            path = rp
    return read_positions(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--families", type=Path, default=Path("families"))
    ap.add_argument("--raw", type=Path, default=Path("../family"))
    ap.add_argument("--window", type=int, default=200)
    ap.add_argument("--use-filtered", action="store_true",
                    help="use the files in the family folders instead of raw calls")
    ap.add_argument("--out", default="transmission_counts.csv")
    a = ap.parse_args()
    w = a.window

    rows = []
    for fam in sorted(d for d in a.families.iterdir() if d.is_dir()):
        f0 = sorted({v for v in (fam / "F0").glob("*.vcf")
                     if SUFFIX in v.name or not (fam / "F0" / (v.stem + SUFFIX + ".vcf")).exists()})
        # keep one file per fish (drops raw duplicates of filtered files)
        by_fish = {}
        for v in f0:
            by_fish.setdefault(v.name.replace(SUFFIX, ""), v)
        sires = [v for k, v in by_fish.items() if parent_sex(k) == "M"]
        dams = [v for k, v in by_fish.items() if parent_sex(k) == "F"]
        if len(sires) != 1 or len(dams) != 1:
            sys.stderr.write(f"{fam.name}: expected 1 sire + 1 dam, found "
                             f"{len(sires)} + {len(dams)}; skipping\n")
            continue

        sire, _ = load(sires[0], "F0", a.raw, a.use_filtered)
        dam, _ = load(dams[0], "F0", a.raw, a.use_filtered)
        sire, dam = merge_sites(sire, w), merge_sites(dam, w)
        pat = subtract(sire, dam, w)
        mat = subtract(dam, sire, w)

        for gen, trt in (("F1SAT", "SAT"), ("F1LAT", "LAT")):
            gdir = fam / gen
            if not gdir.exists():
                continue
            for kv in sorted(gdir.glob("*.vcf")):
                kid, ncalls = load(kv, gen, a.raw, a.use_filtered)
                kid_id = kv.name.replace(SUFFIX, "").replace(".vcf", "")
                batch = kv.name.split("-")[0]
                for origin, sites in (("paternal", pat), ("maternal", mat)):
                    n, c = count_carried(sites, kid, w)
                    rows.append(dict(family=fam.name, offspring=kid_id, treatment=trt,
                                     batch=batch, origin=origin, n_sites=n,
                                     n_carried=c, offspring_calls=ncalls))
        done = [r for r in rows if r["family"] == fam.name]
        if done:
            fr = {o: sum(r["n_carried"] for r in done if r["origin"] == o) /
                     max(1, sum(r["n_sites"] for r in done if r["origin"] == o))
                  for o in ("paternal", "maternal")}
            print(f"{fam.name}: {len(done)//2} offspring, carried "
                  f"paternal {fr['paternal']:.1%}, maternal {fr['maternal']:.1%}")

    with open(a.out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["family", "offspring", "treatment", "batch",
                                           "origin", "n_sites", "n_carried",
                                           "offspring_calls"])
        wr.writeheader()
        wr.writerows(rows)
    print(f"\nWrote {len(rows)} rows to {a.out}")


if __name__ == "__main__":
    main()
