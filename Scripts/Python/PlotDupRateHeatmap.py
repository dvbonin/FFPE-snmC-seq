#!/usr/bin/env python3
"""Plate heatmap of the per-well duplicate rate, from one `{type}_DupRates.tsv`
written by CollectDedupStats.py. Each cell shows the rate and the pair count it
was computed from; wells with no pairs are blank.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["font.family"] = "Nimbus Sans"
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROWS = [chr(c) for c in range(ord("A"), ord("P") + 1)]   # A-P
COLS = list(range(1, 25))                                 # 1-24
WELLS = [f"{r}{c:02d}" for r in ROWS for c in COLS]

# White -> amber, stopping short of a dark end so the black cell labels stay
# readable at the top of the scale (same constraint as the well-count maps).
AMBERS = matplotlib.colors.LinearSegmentedColormap.from_list(
    "dup_ambers", ["#ffffff", "#fdecd2", "#f8c98a", "#f0a04b", "#e07b39"])


def compact(n):
    if n < 1000:
        return str(int(n))
    if n < 1_000_000:
        return f"{n / 1e3:.0f}k" if n >= 10_000 else f"{n / 1e3:.1f}k"
    return f"{n / 1e6:.1f}M"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--title", default="")
    args = ap.parse_args()

    df = pd.read_csv(args.summary, sep="\t")
    total = df[df["well"] == "TOTAL"]
    df = df[df["well"] != "TOTAL"].set_index("well")

    rate = df["dup_rate"].reindex(WELLS).to_numpy(dtype=float).reshape(len(ROWS), len(COLS))
    pairs = df["pairs"].reindex(WELLS).fillna(0).to_numpy(dtype=float).reshape(len(ROWS), len(COLS))
    seen = pairs > 0
    rate = np.where(seen, rate, np.nan)

    fig, ax = plt.subplots(figsize=(28, 19), dpi=150)
    im = ax.imshow(100 * rate, cmap=AMBERS, aspect="auto")
    cb = fig.colorbar(im, ax=ax, fraction=0.022, pad=0.015)
    cb.set_label("Duplicate pairs (%)", fontsize=12)
    cb.ax.tick_params(labelsize=10)

    for i in range(len(ROWS)):
        for j in range(len(COLS)):
            if not seen[i, j]:
                ax.text(j, i, "-", ha="center", va="center", fontsize=17, color="#999999")
                continue
            ax.text(j, i - 0.17, f"{100 * rate[i, j]:.1f}%", ha="center", va="center",
                    fontsize=17, color="black")
            ax.text(j, i + 0.23, compact(pairs[i, j]), ha="center", va="center",
                    fontsize=14, color="black")

    ax.set_xticks(range(len(COLS)), [str(c) for c in COLS], fontsize=12)
    ax.set_yticks(range(len(ROWS)), ROWS, fontsize=12)
    ax.set_xticks(np.arange(-0.5, len(COLS), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(ROWS), 1), minor=True)
    ax.grid(which="minor", color="#b0b0b0", linewidth=0.6)
    ax.tick_params(which="minor", length=0)

    vals = rate[seen]
    sub = (f"plate total {100 * total['dup_rate'].iloc[0]:.1f}%   "
           f"per-well median {100 * np.median(vals):.1f}%   "
           f"range {100 * vals.min():.1f}-{100 * vals.max():.1f}%")
    ax.set_title(f"Per-well duplicate rate"
                 f"{'  --  ' + args.title if args.title else ''}\n{sub}"
                 "\n(lower value = pairs the rate was computed from)",
                 fontsize=15)

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    fig.tight_layout()
    fig.savefig(args.output, dpi=150)
    plt.close(fig)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
