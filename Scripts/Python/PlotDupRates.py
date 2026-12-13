#!/usr/bin/env python3
"""Per-well duplicate rate, one panel per plate. Dedup is per well, so it has no
chunk resolution and is plotted separately from the read-count tracking."""
import argparse, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--summary", nargs="+", required=True)
ap.add_argument("--labels",  nargs="+", required=True)
ap.add_argument("--output",  required=True)
ap.add_argument("--title",   default="")
a = ap.parse_args()

fig, ax = plt.subplots(figsize=(1.6 * len(a.summary) + 3, 4.2))
for i, (f, lab) in enumerate(zip(a.summary, a.labels)):
    rows = [r for r in csv.DictReader(open(f), delimiter="\t") if r["well"] != "TOTAL"]
    tot  = [r for r in csv.DictReader(open(f), delimiter="\t") if r["well"] == "TOTAL"]
    y = [100 * float(r["dup_rate"]) for r in rows if int(r["pairs"]) > 0]
    x = [i + (j / max(1, len(y) - 1) - 0.5) * 0.7 for j in range(len(y))]
    ax.scatter(x, y, s=7, alpha=0.6, color="#4e79a7", edgecolors="none")
    if tot:
        t = 100 * float(tot[0]["dup_rate"])
        ax.hlines(t, i - 0.4, i + 0.4, color="#e15759", lw=2)
        ax.annotate(f"{t:.1f}%", (i + 0.4, t), fontsize=8, color="#e15759",
                    va="center", xytext=(3, 0), textcoords="offset points")
ax.set_xticks(range(len(a.labels)))
ax.set_xticklabels(a.labels, fontsize=9)
ax.set_ylabel("Duplicate pairs (%)")
ax.set_title(a.title or "Per-well duplicate rate", fontsize=10.5)
ax.grid(axis="y", lw=0.4, alpha=0.3)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(a.output, dpi=200)
print(f"wrote {a.output}")
