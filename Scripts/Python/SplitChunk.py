#!/usr/bin/env python3
"""
SplitChunk.py

One chunk's raw alignments (biscuit align against hg38 + lambda + pUC19, name-grouped,
unfiltered) are filtered per pair, assigned to a well by their corrected barcode, and
written into one BAM per (stream, well):

    <outdir>/<stream>/<well>.bam      stream = Main | Alt | Lambda | pUC19

Every well of the mapping gets a file in every stream, empty or not, so the downstream
DAG is fixed and needs no checkpoint.

Pair filter (both mates): primary alignment, mapped, proper pair, MAPQ >= --min-mapq,
AS >= --min-as. A proper pair has both mates on one contig, so the stream follows from
read 1's contig: lambda / pUC19 contig, primary human chromosome (Main), any other
human contig (Alt: chrM, unplaced, decoy, EBV).

Barcode: the last ':' field of the read name, corrected to the whitelist at Hamming
distance <= --max-dist. Ambiguous and unmatched barcodes are dropped.

Side outputs:
  --stats         pair counts per stream, before and after the filter, plus drops
  --well-counts   records written per well and stream
  --contigs       records written per contig (human streams), for the contig plot
"""

import argparse
import os
from collections import Counter

import pysam

PRIMARY = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
STREAMS = ["Main", "Alt", "Lambda", "pUC19"]


def barcode_map(mapping, max_dist):
    with open(mapping) as fh:
        head = fh.readline().rstrip("\n").split(";")
        bi, wi = head.index("Barcode"), head.index("WellPosition")
        bc_to_well = {}
        for line in fh:
            f = line.rstrip("\n").split(";")
            if len(f) > bi and f[bi]:
                bc_to_well[f[bi].upper()] = f[wi]
    lookup = dict(bc_to_well)
    if max_dist == 1:
        amb = set()
        for bc, well in bc_to_well.items():
            for i in range(len(bc)):
                for b in "ACGTN":
                    nb = bc[:i] + b + bc[i + 1:]
                    if nb in bc_to_well:
                        continue
                    if nb in lookup and lookup[nb] != well:
                        amb.add(nb)
                    lookup[nb] = well
        for nb in amb:
            lookup[nb] = None
    return bc_to_well, lookup


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bam",         required=True)
    p.add_argument("--mapping",     required=True)
    p.add_argument("--outdir",      required=True)
    p.add_argument("--stats",       required=True)
    p.add_argument("--well-counts", required=True)
    p.add_argument("--contigs",     required=True)
    p.add_argument("--lambda-contig", required=True)
    p.add_argument("--puc19-contig",  required=True)
    p.add_argument("--min-mapq", type=int, default=40)
    p.add_argument("--min-as",   type=int, default=40)
    p.add_argument("--max-dist", type=int, default=1)
    p.add_argument("--threads",  type=int, default=4)
    a = p.parse_args()

    wells, lookup = barcode_map(a.mapping, a.max_dist)
    well_list = sorted(set(wells.values()))

    inp = pysam.AlignmentFile(a.bam, "rb", check_sq=False, threads=a.threads)
    stream_of = {}
    for name in inp.references:
        stream_of[name] = ("Lambda" if name == a.lambda_contig else
                           "pUC19"  if name == a.puc19_contig  else
                           "Main"   if name in PRIMARY         else "Alt")

    out = {}
    for s in STREAMS:
        os.makedirs(f"{a.outdir}/{s}", exist_ok=True)
        for w in well_list:
            out[(s, w)] = pysam.AlignmentFile(f"{a.outdir}/{s}/{w}.bam", "wb", template=inp)

    st = Counter()
    wc = Counter()
    contigs = Counter()

    def ok(r):
        return (not r.is_unmapped and r.is_proper_pair
                and r.mapping_quality >= a.min_mapq and r.get_tag("AS") >= a.min_as)

    r1 = None
    for r in inp:
        if r.is_secondary or r.is_supplementary:
            continue
        if r1 is None:
            r1 = r
            continue
        r2, r1_ = r, r1
        r1 = None
        st["pairs"] += 1

        if r1_.is_unmapped or r2.is_unmapped:
            st["unmapped"] += 1
            continue
        s1, s2 = stream_of[r1_.reference_name], stream_of[r2.reference_name]
        g1 = "Human" if s1 in ("Main", "Alt") else s1
        g2 = "Human" if s2 in ("Main", "Alt") else s2
        if g1 != g2:
            st["mixed_genome"] += 1
            continue
        st[f"{g1}_aligned"] += 1
        if not (ok(r1_) and ok(r2)):
            continue
        st[f"{g1}_filtered"] += 1

        well = lookup.get(r1_.query_name.rsplit(":", 1)[1])
        if well is None:
            continue
        st[f"{g1}_barcoded"] += 1
        if g1 == "Human":
            st[f"{s1}_barcoded"] += 1
        o = out[(s1, well)]
        o.write(r1_)
        o.write(r2)
        wc[(s1, well)] += 2
        if g1 == "Human":
            contigs[r1_.reference_name] += 1
            contigs[r2.reference_name] += 1

    for o in out.values():
        o.close()

    with open(a.stats, "w") as fh:
        fh.write("stat\tpairs\n")
        keys = ["pairs", "unmapped", "mixed_genome"] + [
            f"{g}_{k}" for g in ("Human", "Lambda", "pUC19")
            for k in ("aligned", "filtered", "barcoded")] + [
            f"{s}_barcoded" for s in ("Main", "Alt")]
        for k in keys:
            fh.write(f"{k}\t{st[k]}\n")

    with open(a.well_counts, "w") as fh:
        fh.write("well\t" + "\t".join(STREAMS) + "\n")
        for w in well_list:
            fh.write(w + "\t" + "\t".join(str(wc[(s, w)]) for s in STREAMS) + "\n")

    with open(a.contigs, "w") as fh:
        fh.write("contig\trecords\n")
        for c, n in sorted(contigs.items()):
            fh.write(f"{c}\t{n}\n")


if __name__ == "__main__":
    main()
