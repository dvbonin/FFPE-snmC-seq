#!/usr/bin/env python3
"""
CollectWellStats.py

One plate's per-well table: mapping annotation (CellType, CellCount, well_class), then per
stream the read pairs before dedup (split records / 2), after dedup (dupsifter "kept") and
the duplicate rate. well_class is the cell type for single-cell wells, "Empty" for wells
without a cell and empty otherwise.

--well-counts and --dup-rates are given in stream order: Main Alt Lambda pUC19.
"""

import argparse

STREAMS = ["Main", "Alt", "Lambda", "pUC19"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mapping",     required=True)
    p.add_argument("--well-counts", nargs=4, required=True)
    p.add_argument("--dup-rates",   nargs=4, required=True)
    p.add_argument("--output",      required=True)
    a = p.parse_args()

    with open(a.mapping) as fh:
        head = fh.readline().rstrip("\n").split(";")
        ann = {}
        for l in fh:
            r = dict(zip(head, l.rstrip("\n").split(";")))
            ann[r["WellPosition"]] = (r["CellType"], r["CellCount"])

    pre, post, wells = {}, {}, []
    for t, wc, dr in zip(STREAMS, a.well_counts, a.dup_rates):
        for line in list(open(wc))[1:]:
            w, n = line.strip().split(";")
            pre[(t, w)] = int(n) // 2
            if t == "Main":
                wells.append(w)
        for line in list(open(dr))[1:]:
            f = line.rstrip("\n").split("\t")
            post[(t, f[0])] = int(f[4])

    with open(a.output, "w") as fh:
        cols = [f"{t}_{k}" for t in STREAMS for k in ("prededup", "postdedup", "dup_rate")]
        fh.write("\t".join(["WellPosition", "CellType", "CellCount", "well_class"] + cols) + "\n")
        for w in wells:
            ct, cc = ann[w]
            row = [w, ct, cc, "Empty" if cc == "0" else ct if cc == "1" else ""]
            for t in STREAMS:
                b, d = pre[(t, w)], post.get((t, w), 0)
                row += [str(b), str(d), f"{1 - d / b:.4f}" if b else "nan"]
            fh.write("\t".join(row) + "\n")


if __name__ == "__main__":
    main()
