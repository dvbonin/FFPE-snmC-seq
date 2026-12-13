#!/usr/bin/env python3
"""
SpikeInQC.py

One pass over a plate's per-well spike-in VCFs (biscuit pileup) gives, per well:
  lambda_cov_all, lambda_conv_all   all cytosines
  lambda_cov_ch,  lambda_conv_ch    CHG + CHH only -- lambda CpGs are partly methylated,
                                    so this is the clean conversion estimate
  puc19_cov_all                     all cytosines (abundance)
  puc19_cov_cg,   puc19_meth_cg     CpG only; pUC19 is fully CpG-methylated
Rates are read-pooled: sum(BT * CV) / sum(CV); conversion = 1 - methylation.

Plots (<prefix>_<name>.png): lambda/pUC19 coverage and rate heatmaps, histograms of lambda
conversion (all vs CH) and pUC19 CpG methylation, and lambda CH conversion vs pUC19 CpG.
"""

import argparse
import glob
import gzip
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def read_vcf(path):
    """Per-context totals: {ctx: [coverage, methylated reads]}."""
    t = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            c = line.split("\t")
            if "CV" not in c[8]:           # variant call: no methylation reported at this site
                continue
            ctx = c[7].split("CX=")[1].split(";")[0]
            fmt = dict(zip(c[8].split(":"), c[9].rstrip("\n").split(":")))
            cv = int(fmt["CV"])
            s = t.setdefault(ctx, [0, 0.0])
            s[0] += cv
            s[1] += float(fmt["BT"]) * cv
    return t


def pooled(t, ctxs):
    cov = sum(t[c][0] for c in ctxs if c in t)
    meth = sum(t[c][1] for c in ctxs if c in t)
    return cov, (meth / cov if cov else np.nan)


def heatmap(df, col, path, title, label, vmax=None):
    m = np.full((16, 24), np.nan)
    for w, v in df[col].items():
        m[ord(w[0]) - 65, int(w[1:]) - 1] = v
    fig, ax = plt.subplots(figsize=(9, 6))
    im = ax.imshow(m, aspect="auto", cmap="viridis", vmin=0, vmax=vmax, interpolation="none")
    ax.set_xticks(range(24), [str(i) for i in range(1, 25)], fontsize=7)
    ax.set_yticks(range(16), list("ABCDEFGHIJKLMNOP"), fontsize=7)
    ax.xaxis.tick_top()
    plt.colorbar(im, ax=ax, label=label)
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--lambda-dir",  required=True)
    p.add_argument("--puc19-dir",   required=True)
    p.add_argument("--title",       required=True)
    p.add_argument("--summary-out", required=True)
    p.add_argument("--plot-prefix", required=True)
    a = p.parse_args()

    rows = {}
    for path in glob.glob(f"{a.lambda_dir}/*_VCF.gz"):
        t = read_vcf(path)
        r = rows.setdefault(os.path.basename(path)[:-7], {})
        r["lambda_cov_all"], m = pooled(t, t.keys())
        r["lambda_conv_all"] = 1 - m
        r["lambda_cov_ch"], m = pooled(t, ("CHG", "CHH"))
        r["lambda_conv_ch"] = 1 - m
    for path in glob.glob(f"{a.puc19_dir}/*_VCF.gz"):
        t = read_vcf(path)
        r = rows.setdefault(os.path.basename(path)[:-7], {})
        r["puc19_cov_all"], _ = pooled(t, t.keys())
        r["puc19_cov_cg"], r["puc19_meth_cg"] = pooled(t, ("CG",))

    df = pd.DataFrame.from_dict(rows, orient="index").sort_index()
    df.index.name = "well"
    df.to_csv(a.summary_out, sep="\t", float_format="%.6g")

    out = a.plot_prefix
    heatmap(df, "lambda_cov_all", f"{out}_lambda_coverage_heatmap.png",
            f"{a.title} Lambda -- coverage", "Cytosine calls",
            vmax=np.nanpercentile(df["lambda_cov_all"], 95))
    heatmap(df, "lambda_conv_ch", f"{out}_lambda_conversion_heatmap.png",
            f"{a.title} Lambda -- conversion (CH)", "CH conversion rate", vmax=1)
    heatmap(df, "puc19_cov_all", f"{out}_puc19_coverage_heatmap.png",
            f"{a.title} pUC19 -- coverage", "Cytosine calls",
            vmax=np.nanpercentile(df["puc19_cov_all"], 95))
    heatmap(df, "puc19_meth_cg", f"{out}_puc19_methylation_heatmap.png",
            f"{a.title} pUC19 -- CpG methylation", "CpG methylation rate", vmax=1)

    fig, ax = plt.subplots()
    bins = np.linspace(0, 1, 101)
    ax.hist(df["lambda_conv_all"].dropna(), bins=bins, alpha=0.6, label="all cytosines")
    ax.hist(df["lambda_conv_ch"].dropna(), bins=bins, alpha=0.6, label="CH only")
    ax.set_xlabel("Lambda conversion rate")
    ax.set_ylabel("Wells")
    ax.set_title(f"{a.title} -- lambda conversion")
    ax.legend()
    fig.tight_layout()
    fig.savefig(f"{out}_lambda_conversion_hist.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots()
    ax.hist(df["puc19_meth_cg"].dropna(), bins=bins)
    ax.set_xlabel("pUC19 CpG methylation rate")
    ax.set_ylabel("Wells")
    ax.set_title(f"{a.title} -- pUC19 CpG methylation")
    fig.tight_layout()
    fig.savefig(f"{out}_puc19_methylation_hist.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots()
    for w, r in df.dropna(subset=["lambda_conv_ch", "puc19_meth_cg"]).iterrows():
        ax.text(r["lambda_conv_ch"], r["puc19_meth_cg"], w, fontsize=5, ha="center", va="center", alpha=0.8)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Lambda conversion (CH)")
    ax.set_ylabel("pUC19 methylation (CpG)")
    ax.set_title(f"{a.title} -- spike-in QC")
    fig.tight_layout()
    fig.savefig(f"{out}_lambdaCH_vs_puc19CpG.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
