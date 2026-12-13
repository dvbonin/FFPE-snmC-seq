#!/usr/bin/env python3
"""
Two public bulk RNA-seq datasets -> one table of mean log-normalised expression per gene
and cell type, which is all the metagene plots need (they only rank genes into quartiles).

  cMCC  GSE223275, the five MCPyV-negative Merkel carcinoma cell lines (MCC-2, MCC-3,
        MCC-5, MCC-8, MCC-9; genotype from the series metadata). The three MCPyV-positive
        lines (MCC-16, MCC-21, MKL-1) are excluded: MCC arises either through clonal
        integration of Merkel cell polyomavirus or through UV mutagenesis, and the
        samples profiled here are of the virus-negative form. The two subtypes are not
        interchangeable: their mean log level differs by more than one log unit for 8.6%
        of genes and puts 26.6% of genes in a different quartile. The five are kept
        together rather than narrowed to a transcriptional subset (MCC-2/-8 carry the
        neuroendocrine program, MCC-3/-5/-9 the vimentin-high one), because which state
        our own cells are in is not known.
  bK    GSE107871, the four monolayer keratinocyte samples from healthy donors
        (series titles "KC NN 5".."KC NN 8", GSM2882398-2882401). The other 20 samples
        of that series are psoriasis patients or whole skin biopsies, so they are out.

Expression is TPM, not CPM. Read count is proportional to transcript length x molar
abundance, and these quartiles rank different genes against each other inside one panel,
so the ranking has to be length-corrected; CPM corrects depth only.

Both panels are built the same way: raw counts divided by union-exon length from GENCODE
v50, rescaled to 1e6 per sample. GSE107871 also ships Cufflinks FPKM, which is already
per kb and would only need rescaling, but Cufflinks divides by the length of the isoforms
it infers are expressed rather than by the union of all annotated exons -- a median 3.1 kb
against 7.5 kb for the same genes, correlated at rho = 0.57. Taking its counts instead
costs a model mismatch (they were made on hg19 gene models, the lengths are hg38) and
buys one definition of length across both panels.

TPM -> log1p -> mean across samples: log after normalising, so a gene that is high in one
sample and absent in another does not get its mean dominated by the one large value.
Quartiles are cut within each panel, so the two panels never need a common scale.
"""
import argparse
import gzip
import re
from collections import defaultdict

import numpy as np
import pandas as pd

MCC_SAMPLES = ["MCC2", "MCC3", "MCC5", "MCC8", "MCC9"]    # MCPyV-negative lines only
KZ_SAMPLES = ["GSM2882398_Sample9", "GSM2882399_Sample10",
              "GSM2882400_Sample11", "GSM2882401_Sample12"]


def union_exon_length(gtf):
    """Exonic bp per gene symbol: exons merged within a gene_id, max over the gene_ids
    that share a symbol (PAR and scaffold copies)."""
    exons, name = defaultdict(list), {}
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            fld = line.split("\t")
            if fld[2] != "exon":
                continue
            gid = re.search(r'gene_id "([^"]+)"', fld[8]).group(1)
            exons[gid].append((int(fld[3]) - 1, int(fld[4])))
            if gid not in name:
                name[gid] = re.search(r'gene_name "([^"]+)"', fld[8]).group(1)
    out = {}
    for gid, iv in exons.items():
        iv.sort()
        total, cs, ce = 0, *iv[0]
        for s, e in iv[1:]:
            if s > ce:
                total += ce - cs
                cs, ce = s, e
            else:
                ce = max(ce, e)
        total += ce - cs
        g = name[gid]
        if total > out.get(g, 0):
            out[g] = total
    return pd.Series(out)


def tpm(counts, length):
    rate = counts.div(length, axis=0)
    return rate.div(rate.sum(axis=0), axis=1) * 1e6


def mean_log(x, subtype):
    v = np.log1p(x).mean(axis=1)
    return pd.DataFrame({"gene": v.index, "subtype": subtype, "mean_lognorm": v.to_numpy()})


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mcc-counts", required=True)
    p.add_argument("--kz-dir", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()

    mcc = pd.read_csv(args.mcc_counts, sep="\t", index_col=0)
    mcc = mcc.loc[:, ~mcc.isna().all()]          # the header carries a trailing tab
    mcc = mcc.groupby(mcc.index).sum()
    missing = set(MCC_SAMPLES) - set(mcc.columns)
    if missing:
        raise SystemExit(f"count matrix is missing {sorted(missing)}")
    mcc = mcc[MCC_SAMPLES]

    length = union_exon_length(args.gtf)
    shared = mcc.index.intersection(length.index)
    mcc_tpm = tpm(mcc.loc[shared], length.loc[shared])

    kz = pd.DataFrame({s: pd.read_csv(f"{args.kz_dir}/{s}.txt.gz", sep=" ", quotechar='"')
                        .groupby("gene_symbol")["count"].sum() for s in KZ_SAMPLES})
    kz_shared = kz.index.intersection(length.index)
    kz_tpm = tpm(kz.loc[kz_shared], length.loc[kz_shared])

    out = pd.concat([mean_log(mcc_tpm, "cMCC"), mean_log(kz_tpm, "bK")], ignore_index=True)
    out.to_csv(args.output, index=False)
    print(f"Wrote {args.output}")
    print(f"  cMCC: {mcc_tpm.shape[1]} samples, {mcc_tpm.shape[0]} genes, "
          f"{int((mcc_tpm.sum(axis=1) == 0).sum())} at zero "
          f"({len(mcc) - len(shared)} dropped for want of a length)")
    print(f"  bK:   {kz_tpm.shape[1]} samples, {kz_tpm.shape[0]} genes, "
          f"{int((kz_tpm.sum(axis=1) == 0).sum())} at zero "
          f"({len(kz) - len(kz_shared)} dropped for want of a length)")


if __name__ == "__main__":
    main()
