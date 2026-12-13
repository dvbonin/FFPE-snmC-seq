#!/usr/bin/env python3
"""
CollectPlateSplit.py

Sums one plate's per-chunk SplitChunk.py outputs into:

  <split-dir>/<prefix>_{stream}_WellCounts.csv   WellPosition;ReadCounts (records), per stream
  <chunk-stats>                                   read-pair funnel, one row per chunk:
                                                  raw and trimmed (fastp), then the split counts
"""

import argparse
import json
from collections import Counter

STREAMS = ["Main", "Alt", "Lambda", "pUC19"]
CHUNK_KEYS = ["unmapped", "mixed_genome"] + [
    f"{g}_{k}" for g in ("Human", "Lambda", "pUC19") for k in ("aligned", "filtered", "barcoded")
] + ["Main_barcoded", "Alt_barcoded"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--chunks",      nargs="+", required=True)
    p.add_argument("--split-dir",   required=True, help="dir with {chunk}_stats.tsv / _well_counts.tsv")
    p.add_argument("--fastp-dir",   required=True)
    p.add_argument("--prefix",      required=True, help="<sample>_<plate>")
    p.add_argument("--chunk-stats", required=True)
    a = p.parse_args()

    wells, totals = [], Counter()
    for c in a.chunks:
        with open(f"{a.split_dir}/{c}_well_counts.tsv") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if c == a.chunks[0]:
                    wells.append(f[0])
                for s, n in zip(STREAMS, f[1:]):
                    totals[(s, f[0])] += int(n)

    for s in STREAMS:
        with open(f"{a.split_dir}/{a.prefix}_{s}_WellCounts.csv", "w") as csv:
            csv.write("WellPosition;ReadCounts\n")
            for w in wells:
                csv.write(f"{w};{totals[(s, w)]}\n")

    with open(a.chunk_stats, "w") as fh:
        fh.write("\t".join(["chunk", "raw", "trimmed"] + CHUNK_KEYS) + "\n")
        for c in a.chunks:
            fp = json.load(open(f"{a.fastp_dir}/{c}.json"))["summary"]
            st = dict(l.rstrip("\n").split("\t") for l in open(f"{a.split_dir}/{c}_stats.tsv"))
            row = [c, str(fp["before_filtering"]["total_reads"] // 2),
                   str(fp["after_filtering"]["total_reads"] // 2)] + [st[k] for k in CHUNK_KEYS]
            fh.write("\t".join(row) + "\n")


if __name__ == "__main__":
    main()
