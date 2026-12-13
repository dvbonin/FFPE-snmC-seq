import os
import glob as _glob
from collections import defaultdict


##############################################################################################
#------------------------------  First half (FullPlate barcoding), V3 -----------------------#
##############################################################################################
# Raw fastq -> trimmed -> one competitive alignment against hg38 + lambda + pUC19 (kept raw)
# -> per-chunk filter, barcode and split by stream and well (temporary) -> join each well
# across chunks, dedup, sort -> pileup -> CpG beds and stats. Dedup and pileup run one job
# per well (all streams in it); the cheap bed/stats steps run one job per plate.
# OutDir layout: Reports/ (fastp, FastQC, samtools stats, MultiQC), Stats/ (per plate:
# PerChunkStats, PerWellStats, PerWellMethStats), Workup/ (data, plus Workup/Stats for the
# intermediate tables), Plots/, Logs/.

##############################################################################################
### Configs

WorkingDir     = config["WorkingDir"]
OutDir         = config["OutDir"]
DatasetConfigs = config["ConfigDir"]
InDir          = config["InDir"]

Ref           = config["Ref"]
LambdaContig  = config["LambdaContig"]
pUC19Contig   = config["pUC19Contig"]
MinMapQ       = config["MinMapQ"]
MinAS         = config["MinAS"]
MaxBarcodeDist = config["MaxBarcodeDist"]

PythonScripts = WorkingDir + "/Scripts/Python"
BioEnv        = WorkingDir + "/Envs/SNMC_Bio.yaml"
AnalysisEnv   = WorkingDir + "/Envs/SNMC_Analysis.yaml"
QCEnv         = WorkingDir + "/Envs/SNMC_QC.yaml"

STREAMS       = ["Main", "Alt", "Lambda", "pUC19"]
PILEUP_TYPES  = ["Main", "Lambda", "pUC19"]
SPIKE_CONTIG  = {"Main": None, "Lambda": LambdaContig, "pUC19": pUC19Contig}


##############################################################################################
### Variables

# Chunks are already split on disk (SampleName_S<n>_P<plate>_C<chunk>_R1/R2.fastq.gz).
_RUN_TO_R1  = {}
_SP_TO_RUNS = defaultdict(list)
for _sample, _plates in config["InFiles"].items():
    for _plate_num in _plates:
        _plate = f"P{_plate_num}"
        for _r1 in sorted(_glob.glob(f"{InDir}/{_sample}_S*_{_plate}_C*_R1.fastq.gz")):
            _chunk = os.path.basename(_r1)[: -len("_R1.fastq.gz")]
            _RUN_TO_R1[_chunk] = _r1
            _SP_TO_RUNS[(_sample, _plate)].append(_chunk)

CHUNKS        = sorted(_RUN_TO_R1)
SAMPLE_PLATES = sorted(_SP_TO_RUNS)
SAMPLES       = sorted({s for s, _ in SAMPLE_PLATES})
QC_CHUNKS     = sorted(sorted(c)[0] for c in _SP_TO_RUNS.values())

# Fixed well list: every well of the mapping exists in every stream, empty or not.
with open(DatasetConfigs + "/Mapping_384.csv") as _fh:
    _head = _fh.readline().rstrip("\n").split(";")
    WELLS = sorted({l.rstrip("\n").split(";")[_head.index("WellPosition")] for l in _fh if l.strip()})


def _chunks(wc):
    return _SP_TO_RUNS[(wc.sample, wc.plate)]


# Small table and plot jobs run on the controller instead of being submitted.
localrules: spikein_vcf_done, collect_plate_split, collect_dedup_stats, collect_well_stats, plot_read_count_tracking,
    plot_contig_alignment_share, plot_well_type_heatmaps, plot_dup_rates, plot_dup_rate_heatmap


wildcard_constraints:
    chunk  = r"[A-Za-z0-9][A-Za-z0-9-]*_S\d+_P\d+_C\d+",
    sample = r"[A-Za-z0-9][A-Za-z0-9-]*",
    plate  = r"P\d+",
    well   = r"[A-P]\d{2}",
    type   = r"Main|Alt|Lambda|pUC19",


##############################################################################################
### All rule

rule all:
    input:
        [OutDir + f"/Workup/Beds/Main/{s}/{p}/.BedsDone" for s, p in SAMPLE_PLATES],
        [OutDir + f"/Workup/VCF/{t}/{s}/{p}/.VCFDone" for s, p in SAMPLE_PLATES for t in ("Lambda", "pUC19")],
        [OutDir + f"/Stats/{s}_{p}_{n}.tsv" for s, p in SAMPLE_PLATES
         for n in ("PerChunkStats", "PerWellStats", "PerWellMethStats")],
        [OutDir + f"/Plots/Dedup/{s}_{p}_{t}_dup_rate_heatmap.png" for s, p in SAMPLE_PLATES for t in STREAMS],
        [OutDir + f"/Plots/Dedup/{s}_{t}_dup_rates.png" for s in SAMPLES for t in STREAMS],
        [OutDir + f"/Plots/ReadTracking/{t}/{s}_{p}_{t}_read_count_tracking.png" for s, p in SAMPLE_PLATES for t in PILEUP_TYPES],
        [OutDir + f"/Plots/ContigAlignment/{s}_{p}_contig_alignment_share.png" for s, p in SAMPLE_PLATES],
        [OutDir + f"/Plots/WellTypeCounts/{s}_{p}_{t}_well_counts.png" for s, p in SAMPLE_PLATES for t in STREAMS],
        OutDir + "/Reports/MultiQC/multiqc_report.html",


##############################################################################################
#--------------------------------------  Per chunk  -----------------------------------------#
##############################################################################################

# 3' end: adapter read-through, low-quality tails, poly-G/X. 5' end: 8 bases of random
# primer on R1, up to 12 of Adaptase tail on R2 -- both measured in Analysis/MBias.
rule fastp_trim:
    input:
        r1 = lambda wc: _RUN_TO_R1[wc.chunk],
        r2 = lambda wc: _RUN_TO_R1[wc.chunk].replace("_R1.fastq.gz", "_R2.fastq.gz")
    output:
        r1   = OutDir + "/Workup/Trim/{chunk}_R1_Trimmed.fastq.gz",
        r2   = OutDir + "/Workup/Trim/{chunk}_R2_Trimmed.fastq.gz",
        html = OutDir + "/Reports/Fastp/{chunk}.html",
        json = OutDir + "/Reports/Fastp/{chunk}.json"
    threads: 8
    log: OutDir + "/Logs/Trim/{chunk}.log"
    conda: BioEnv
    shell:
        r"""
        fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} \
          --detect_adapter_for_pe --trim_front1 8 --trim_front2 12 \
          --trim_poly_g --trim_poly_x --cut_tail --cut_window_size 4 --cut_mean_quality 15 \
          --length_required 30 --n_base_limit 5 \
          --thread {threads} --html {output.html} --json {output.json} > {log} 2>&1
        """

# One competitive alignment against the combined reference, so each pair is placed on the
# genome it fits best. Kept raw and unfiltered: alignment is slow, the filter is what
# changes.
rule align_chunk:
    input:
        r1 = OutDir + "/Workup/Trim/{chunk}_R1_Trimmed.fastq.gz",
        r2 = OutDir + "/Workup/Trim/{chunk}_R2_Trimmed.fastq.gz",
    output:
        OutDir + "/Workup/Align/{chunk}.bam"
    threads: 20
    log: OutDir + "/Logs/Align/{chunk}.log"
    conda: BioEnv
    shell:
        r"""
        biscuit align -@ {threads} \
          -R "@RG\\tID:{wildcards.chunk}\\tSM:{wildcards.chunk}\\tPL:ILLUMINA" \
          {Ref} {input.r1} {input.r2} 2> {log} \
        | samtools view -b -@ 4 -o {output} - 2>> {log}
        """

# Pair filter, barcode correction and split by stream and well. The per-well pieces are
# temporary: they live until every well of the plate has been joined and deduplicated.
rule split_chunk:
    input:
        bam     = OutDir + "/Workup/Align/{chunk}.bam",
        mapping = DatasetConfigs + "/Mapping_384.csv",
    output:
        pieces  = temp(directory(OutDir + "/Workup/Split/{chunk}")),
        stats   = OutDir + "/Workup/Stats/Split/{chunk}_stats.tsv",
        wells   = OutDir + "/Workup/Stats/Split/{chunk}_well_counts.tsv",
        contigs = OutDir + "/Workup/Stats/Split/{chunk}_contig_counts.tsv",
    threads: 4
    log: OutDir + "/Logs/Split/{chunk}.log"
    conda: BioEnv
    shell:
        r"""
        python3 {PythonScripts}/SplitChunk.py \
          --bam {input.bam} --mapping {input.mapping} --outdir {output.pieces} \
          --stats {output.stats} --well-counts {output.wells} --contigs {output.contigs} \
          --lambda-contig {LambdaContig} --puc19-contig {pUC19Contig} \
          --min-mapq {MinMapQ} --min-as {MinAS} --max-dist {MaxBarcodeDist} \
          --threads {threads} > {log} 2>&1
        """


##############################################################################################
#--------------------------------------  Per well  ------------------------------------------#
##############################################################################################

# One job per well, for all four streams one after another: the well's pieces from every
# chunk are joined and deduplicated together, so duplicates that landed in different chunks
# are caught. dupsifter needs mates adjacent, which the joined pieces keep; sorting comes after.
rule dedup_well:
    input:
        lambda wc: expand(OutDir + "/Workup/Split/{chunk}", chunk=_chunks(wc))
    output:
        bam  = expand(OutDir + "/Workup/Dedup/{{sample}}/{{plate}}/{t}/{{well}}.bam", t=STREAMS),
        bai  = expand(OutDir + "/Workup/Dedup/{{sample}}/{{plate}}/{t}/{{well}}.bam.bai", t=STREAMS),
        stat = expand(OutDir + "/Workup/Stats/Dedup/{{sample}}/{{plate}}/{t}/{{well}}.stat", t=STREAMS),
    params:
        streams = " ".join(STREAMS),
        bam     = OutDir + "/Workup/Dedup/{sample}/{plate}",
        stat    = OutDir + "/Workup/Stats/Dedup/{sample}/{plate}",
    threads: 2
    conda: BioEnv
    shell:
        r"""
        for t in {params.streams}; do
            samtools cat $(for d in {input}; do echo $d/$t/{wildcards.well}.bam; done) \
            | dupsifter -r -O {params.stat}/$t/{wildcards.well}.stat {Ref} \
            | samtools sort -@ {threads} -o {params.bam}/$t/{wildcards.well}.bam -
            samtools index {params.bam}/$t/{wildcards.well}.bam
        done
        """

# One job per well: every cytosine covered by the well's reads, for Main, Lambda and pUC19,
# with the same MAPQ/AS thresholds as the split. Spike-ins are restricted to their contig.
rule pileup_well:
    input:
        expand(OutDir + "/Workup/Dedup/{{sample}}/{{plate}}/{t}/{{well}}.bam", t=PILEUP_TYPES),
    output:
        vcf = expand(OutDir + "/Workup/VCF/{t}/{{sample}}/{{plate}}/{{well}}_VCF.gz", t=PILEUP_TYPES),
        tbi = expand(OutDir + "/Workup/VCF/{t}/{{sample}}/{{plate}}/{{well}}_VCF.gz.tbi", t=PILEUP_TYPES),
    params:
        region = {t: f"-g {SPIKE_CONTIG[t]}" if SPIKE_CONTIG[t] else "" for t in PILEUP_TYPES},
        bam    = OutDir + "/Workup/Dedup/{sample}/{plate}",
        vcf    = OutDir + "/Workup/VCF",
    threads: 2
    conda: BioEnv
    shell:
        r"""
        biscuit pileup -@ {threads} -m {MinMapQ} -a {MinAS} {Ref} {params.bam}/Main/{wildcards.well}.bam \
        | bgzip -c > {output.vcf[0]}
        biscuit pileup -@ {threads} -m {MinMapQ} -a {MinAS} {params.region[Lambda]} {Ref} {params.bam}/Lambda/{wildcards.well}.bam \
        | bgzip -c > {output.vcf[1]}
        biscuit pileup -@ {threads} -m {MinMapQ} -a {MinAS} {params.region[pUC19]} {Ref} {params.bam}/pUC19/{wildcards.well}.bam \
        | bgzip -c > {output.vcf[2]}
        for f in {output.vcf}; do tabix -p vcf $f; done
        """

rule spikein_vcf_done:
    input:
        expand(OutDir + "/Workup/VCF/{{type}}/{{sample}}/{{plate}}/{w}_VCF.gz", w=WELLS)
    output:
        OutDir + "/Workup/VCF/{type}/{sample}/{plate}/.VCFDone"
    wildcard_constraints:
        type = "Lambda|pUC19"
    shell:
        "touch {output}"


##############################################################################################
#--------------------------------------  Per plate  -----------------------------------------#
##############################################################################################

# Wells in parallel. Per-CpG table: the two cytosines of each dyad merged into one site.
# vcf2bed without -e, so beta and coverage sit in columns 4/5 as mergecg expects
# (MethSCAn: biscuit_short).
rule cpg_beds_plate:
    input:
        expand(OutDir + "/Workup/VCF/Main/{{sample}}/{{plate}}/{w}_VCF.gz", w=WELLS)
    output:
        bed = expand(OutDir + "/Workup/Beds/Main/{{sample}}/{{plate}}/{w}_MethCPG.bed.gz", w=WELLS),
        tbi = expand(OutDir + "/Workup/Beds/Main/{{sample}}/{{plate}}/{w}_MethCPG.bed.gz.tbi", w=WELLS),
    params:
        wells = " ".join(WELLS),
        vcf   = OutDir + "/Workup/VCF/Main/{sample}/{plate}",
        bed   = OutDir + "/Workup/Beds/Main/{sample}/{plate}",
    threads: 16
    conda: BioEnv
    shell:
        r"""
        printf '%s\n' {params.wells} | xargs -P {threads} -n 1 bash -c '
            biscuit vcf2bed -k 1 {params.vcf}/$1_VCF.gz | biscuit mergecg {Ref} - 2>/dev/null \
            | bgzip -c > {params.bed}/$1_MethCPG.bed.gz
            tabix -p bed {params.bed}/$1_MethCPG.bed.gz' _
        """

# Coverage and mean methylation per context for every well (CG from the bed, CHG/CHH from
# the VCF), then the plate table. The sentinel gates Analysis.smk.
rule meth_stats_plate:
    input:
        vcf   = expand(OutDir + "/Workup/VCF/Main/{{sample}}/{{plate}}/{w}_VCF.gz", w=WELLS),
        bed   = expand(OutDir + "/Workup/Beds/Main/{{sample}}/{{plate}}/{w}_MethCPG.bed.gz", w=WELLS),
        wells = OutDir + "/Workup/Stats/Split/{sample}_{plate}_Main_WellCounts.csv",
    output:
        stats    = expand(OutDir + "/Workup/Stats/Meth/{{sample}}/{{plate}}/{w}_MethStats.tsv", w=WELLS),
        sentinel = OutDir + "/Workup/Beds/Main/{sample}/{plate}/.BedsDone",
        summary  = OutDir + "/Stats/{sample}_{plate}_PerWellMethStats.tsv",
    params:
        wells = " ".join(WELLS),
        vcf   = OutDir + "/Workup/VCF/Main/{sample}/{plate}",
        bed   = OutDir + "/Workup/Beds/Main/{sample}/{plate}",
        stats = OutDir + "/Workup/Stats/Meth/{sample}/{plate}",
    threads: 16
    conda: BioEnv
    shell:
        r"""
        printf '%s\n' {params.wells} | xargs -P {threads} -n 1 bash -c '
            python3 {PythonScripts}/WellMethStats.py --well $1 --vcf {params.vcf}/$1_VCF.gz \
              --bed {params.bed}/$1_MethCPG.bed.gz --stats-out {params.stats}/$1_MethStats.tsv > /dev/null' _
        python3 {PythonScripts}/AggregateMethStats.py --wells-tsv {input.wells} --beds-dir {params.stats} \
          --summary-out {output.summary} --sentinel {output.sentinel} > /dev/null
        """

# Per-well read counts of every stream before dedup, and the read-pair funnel per chunk.
rule collect_plate_split:
    input:
        stats = lambda wc: expand(OutDir + "/Workup/Stats/Split/{chunk}_stats.tsv", chunk=_chunks(wc)),
        wells = lambda wc: expand(OutDir + "/Workup/Stats/Split/{chunk}_well_counts.tsv", chunk=_chunks(wc)),
        fastp = lambda wc: expand(OutDir + "/Reports/Fastp/{chunk}.json", chunk=_chunks(wc)),
    output:
        wells = expand(OutDir + "/Workup/Stats/Split/{{sample}}_{{plate}}_{t}_WellCounts.csv", t=STREAMS),
        chunk = OutDir + "/Stats/{sample}_{plate}_PerChunkStats.tsv",
    params:
        chunks = lambda wc: " ".join(_chunks(wc))
    shell:
        r"""
        python3 {PythonScripts}/CollectPlateSplit.py --chunks {params.chunks} \
          --split-dir {OutDir}/Workup/Stats/Split --fastp-dir {OutDir}/Reports/Fastp \
          --prefix {wildcards.sample}_{wildcards.plate} --chunk-stats {output.chunk}
        """

rule collect_dedup_stats:
    input:
        expand(OutDir + "/Workup/Stats/Dedup/{{sample}}/{{plate}}/{{type}}/{well}.stat", well=WELLS)
    output:
        OutDir + "/Workup/Stats/Dedup/{sample}_{plate}_{type}_DupRates.tsv"
    shell:
        r"""
        python3 {PythonScripts}/CollectDedupStats.py \
          --stat-dir {OutDir}/Workup/Stats/Dedup/{wildcards.sample}/{wildcards.plate}/{wildcards.type} \
          --output {output}
        """

# One row per well: mapping annotation, then pairs before/after dedup and dup rate per stream.
rule collect_well_stats:
    input:
        mapping = DatasetConfigs + "/Mapping_384.csv",
        wells   = expand(OutDir + "/Workup/Stats/Split/{{sample}}_{{plate}}_{t}_WellCounts.csv", t=STREAMS),
        dups    = expand(OutDir + "/Workup/Stats/Dedup/{{sample}}_{{plate}}_{t}_DupRates.tsv", t=STREAMS),
    output:
        OutDir + "/Stats/{sample}_{plate}_PerWellStats.tsv"
    shell:
        r"""
        python3 {PythonScripts}/CollectWellStats.py --mapping {input.mapping} \
          --well-counts {input.wells} --dup-rates {input.dups} --output {output}
        """


##############################################################################################
#--------------------------------------  Plots  ---------------------------------------------#
##############################################################################################

rule plot_read_count_tracking:
    input:
        OutDir + "/Stats/{sample}_{plate}_PerChunkStats.tsv"
    output:
        OutDir + "/Plots/ReadTracking/{type}/{sample}_{plate}_{type}_read_count_tracking.png"
    params:
        genome = lambda wc: {"Main": "Human"}.get(wc.type, wc.type)
    conda: AnalysisEnv
    shell:
        r"""
        python3 {PythonScripts}/PlotReadCountTracking.py --summary {input} --genome {params.genome} \
          --title "{wildcards.sample} {wildcards.plate} {wildcards.type}" --output {output}
        """

rule plot_contig_alignment_share:
    input:
        lambda wc: expand(OutDir + "/Workup/Stats/Split/{chunk}_contig_counts.tsv", chunk=_chunks(wc))
    output:
        OutDir + "/Plots/ContigAlignment/{sample}_{plate}_contig_alignment_share.png"
    conda: AnalysisEnv
    shell:
        r"""
        python3 {PythonScripts}/PlotContigAlignmentShare.py --contig-counts {input} \
          --title "{wildcards.sample} {wildcards.plate}" --output {output}
        """

# All streams in one job: each cell shows its stream's share of the well's total.
rule plot_well_type_heatmaps:
    input:
        expand(OutDir + "/Workup/Stats/Split/{{sample}}_{{plate}}_{t}_WellCounts.csv", t=STREAMS)
    output:
        expand(OutDir + "/Plots/WellTypeCounts/{{sample}}_{{plate}}_{t}_well_counts.png", t=STREAMS)
    params:
        specs = lambda wc, input: " ".join(f"{t}={f}" for t, f in zip(STREAMS, input))
    conda: AnalysisEnv
    shell:
        r"""
        python3 {PythonScripts}/PlotWellTypeHeatmaps.py --counts {params.specs} \
          --outdir {OutDir}/Plots/WellTypeCounts --prefix {wildcards.sample}_{wildcards.plate} \
          --title "{wildcards.sample} {wildcards.plate}"
        """

rule plot_dup_rates:
    input:
        lambda wc: [OutDir + f"/Workup/Stats/Dedup/{wc.sample}_{p}_{wc.type}_DupRates.tsv"
                    for s, p in SAMPLE_PLATES if s == wc.sample]
    output:
        OutDir + "/Plots/Dedup/{sample}_{type}_dup_rates.png"
    params:
        labels = lambda wc: [p for s, p in SAMPLE_PLATES if s == wc.sample]
    conda: AnalysisEnv
    shell:
        r"""
        python3 {PythonScripts}/PlotDupRates.py --summary {input} --labels {params.labels} \
          --output {output} --title "Per-well duplicate rate -- {wildcards.sample} {wildcards.type}"
        """

rule plot_dup_rate_heatmap:
    input:
        OutDir + "/Workup/Stats/Dedup/{sample}_{plate}_{type}_DupRates.tsv"
    output:
        OutDir + "/Plots/Dedup/{sample}_{plate}_{type}_dup_rate_heatmap.png"
    conda: AnalysisEnv
    shell:
        r"""
        python3 {PythonScripts}/PlotDupRateHeatmap.py --summary {input} --output {output} \
          --title "{wildcards.sample} {wildcards.plate} {wildcards.type}"
        """


##############################################################################################
#---------------------------------------  Reports  ------------------------------------------#
##############################################################################################

rule fastqc_raw:
    input:
        r1 = lambda wc: _RUN_TO_R1[wc.chunk],
        r2 = lambda wc: _RUN_TO_R1[wc.chunk].replace("_R1.fastq.gz", "_R2.fastq.gz")
    output:
        expand(OutDir + "/Reports/FastQC/{{chunk}}_{r}_fastqc.{ext}", r=["R1", "R2"], ext=["html", "zip"])
    threads: 2
    log: OutDir + "/Logs/FastQC/{chunk}.log"
    conda: QCEnv
    shell:
        r"""
        export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir={resources.tmpdir}"
        fastqc -o {OutDir}/Reports/FastQC -t {threads} {input.r1} {input.r2} > {log} 2>&1
        """

# Stats on the raw alignment of one chunk per plate, i.e. before the pair filter.
rule samtools_stats:
    input:
        OutDir + "/Workup/Align/{chunk}.bam"
    output:
        OutDir + "/Reports/SamtoolsStats/{chunk}.stats.txt"
    threads: 4
    conda: BioEnv
    shell:
        "samtools stats -@ {threads} {input} > {output}"

rule multiqc:
    input:
        expand(OutDir + "/Reports/Fastp/{chunk}.json", chunk=QC_CHUNKS),
        expand(OutDir + "/Reports/FastQC/{chunk}_{r}_fastqc.zip", chunk=QC_CHUNKS, r=["R1", "R2"]),
        expand(OutDir + "/Reports/SamtoolsStats/{chunk}.stats.txt", chunk=QC_CHUNKS),
    output:
        OutDir + "/Reports/MultiQC/multiqc_report.html"
    log: OutDir + "/Logs/MultiQC/multiqc.log"
    conda: QCEnv
    shell:
        r"""
        multiqc {OutDir}/Reports/Fastp {OutDir}/Reports/FastQC {OutDir}/Reports/SamtoolsStats \
          -o {OutDir}/Reports/MultiQC --force > {log} 2>&1
        """
