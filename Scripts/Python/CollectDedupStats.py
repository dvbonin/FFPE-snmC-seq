#!/usr/bin/env python3
"""Per-well duplicate rates from dupsifter's stat files, one table per plate+type.

Deduplication is per well, so it has no per-chunk breakdown -- a read survives or not
because of a copy that may have come from any chunk. It is tracked here instead of in
the chunk-level read-count table.
"""
import argparse, glob, os, re

ap = argparse.ArgumentParser()
ap.add_argument("--stat-dir", required=True)
ap.add_argument("--output",   required=True)
a = ap.parse_args()

num = re.compile(r"(\d+)\s*$")
rows, tp, td = [], 0, 0
for f in sorted(glob.glob(f"{a.stat_dir}/*.stat")):
    pairs = dups = 0
    for ln in open(f):
        if "both reads mapped" in ln:
            pairs = int(num.search(ln).group(1))
        elif "both reads marked as duplicates" in ln:
            dups = int(num.search(ln).group(1))
    rows.append((os.path.basename(f)[:-5], pairs, dups))
    tp += pairs; td += dups

os.makedirs(os.path.dirname(a.output), exist_ok=True)
with open(a.output, "w") as fh:
    fh.write("well\tpairs\tduplicates\tdup_rate\tkept\n")
    for w, p, d in rows:
        fh.write(f"{w}\t{p}\t{d}\t{d/p if p else 0:.4f}\t{p-d}\n")
    fh.write(f"TOTAL\t{tp}\t{td}\t{td/tp if tp else 0:.4f}\t{tp-td}\n")
print(f"{len(rows)} wells, {tp} pairs, {100*td/tp if tp else 0:.1f}% duplicates")
