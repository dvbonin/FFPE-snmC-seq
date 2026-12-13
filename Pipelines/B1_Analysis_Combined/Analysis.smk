##############################################################################################
#----------------------------------  Analysis (second half)  --------------------------------#
##############################################################################################
# Reads what the preprocessing pipeline (Pipelines/B1_PP_USPrep) hands over per plate: the
# per-well read and methylation tables in Stats/, the per-well CpG beds and the spike-in VCFs.
# config["Sources"] names each preprocessing OutDir once; config["Samples"] says, per sample,
# which source produced it and which plates to run. All outputs go to config["OutDir"].

##############################################################################################
### Configs

WorkingDir    = config["WorkingDir"]
OutDir        = config["OutDir"]
PythonScripts = WorkingDir + "/Scripts/Python"
RScripts      = WorkingDir + "/Scripts/R"
REnv          = WorkingDir + "/Envs/SNMC_CGI.yaml"
PyEnv         = WorkingDir + "/Envs/SNMC_Analysis.yaml"
MethScanEnv   = WorkingDir + "/Envs/SNMC_MethScan.yaml"

SAMPLE_PLATES = [
    (sample, f"P{n}")
    for sample, cfg in config["Samples"].items()
    for n in cfg["Plates"]
]


def pp(sample, plate, what, type="Main"):
    """Path to a preprocessing artifact; only the root is configurable."""
    root = config["Sources"][config["Samples"][sample]["Source"]]
    return {
        "well_stats":   f"{root}/Stats/{sample}_{plate}_PerWellStats.tsv",
        "meth_stats":   f"{root}/Stats/{sample}_{plate}_PerWellMethStats.tsv",
        "beds_done":    f"{root}/Workup/Beds/Main/{sample}/{plate}/.BedsDone",
        "beds_dir":     f"{root}/Workup/Beds/Main/{sample}/{plate}",
        "spikein_done": f"{root}/Workup/VCF/{type}/{sample}/{plate}/.VCFDone",
        "spikein_dir":  f"{root}/Workup/VCF/{type}/{sample}/{plate}",
    }[what]


wildcard_constraints:
    sample = r"[A-Za-z0-9][A-Za-z0-9-]*",
    plate  = r"P\d+",


##############################################################################################
### All rule

SPIKE_PLOTS = ["lambda_coverage_heatmap", "lambda_conversion_heatmap", "puc19_coverage_heatmap",
               "puc19_methylation_heatmap", "lambda_conversion_hist", "puc19_methylation_hist",
               "lambdaCH_vs_puc19CpG"]

rule all:
    input:
        [OutDir + f"/Plots/Clustering/{s}_{p}_panel.png" for s, p in SAMPLE_PLATES],
        [OutDir + f"/Plots/Leiden/{s}_{p}_umap_clusters.png" for s, p in SAMPLE_PLATES],
        [OutDir + f"/Plots/Leiden/{s}_{p}_cpg_coverage_by_cluster.png" for s, p in SAMPLE_PLATES],
        [OutDir + f"/Plots/CpG_Coverage/{s}_{p}_boxplot_cpg_coverage.png" for s, p in SAMPLE_PLATES],
        [OutDir + f"/Plots/MethylationRates/{s}_{p}_boxplot_methylation_rates.png" for s, p in SAMPLE_PLATES],
        [OutDir + f"/Plots/SpikeIn/{s}_{p}_{n}.png" for s, p in SAMPLE_PLATES for n in SPIKE_PLOTS],


##############################################################################################
### Per-well stats

# One row per well: the preprocessing's per-well read table joined with its methylation
# table, in the column names the plotting scripts use. Every downstream rule reads this.
rule build_well_stats:
    input:
        well_stats = lambda wc: pp(wc.sample, wc.plate, "well_stats"),
        meth_stats = lambda wc: pp(wc.sample, wc.plate, "meth_stats"),
    output:
        OutDir + "/Results/WellStats/{sample}_{plate}_well_stats.csv"
    log: OutDir + "/Logs/WellStats/{sample}_{plate}.log"
    conda: REnv
    shell:
        r"""
        Rscript {RScripts}/BuildWellStats.R --well-stats {input.well_stats} \
          --meth-stats {input.meth_stats} --output {output} > {log} 2>&1
        """

# Per-well CpG coverage by well composition: how far cell wells separate from empty ones.
rule plot_cpg_coverage:
    input:
        OutDir + "/Results/WellStats/{sample}_{plate}_well_stats.csv"
    output:
        OutDir + "/Plots/CpG_Coverage/{sample}_{plate}_boxplot_cpg_coverage.png"
    log: OutDir + "/Logs/CpGCoverage/{sample}_{plate}.log"
    conda: REnv
    shell:
        r"""
        Rscript {RScripts}/PlotCpGCoverage.R --well-stats {input} \
          --prefix {wildcards.sample}_{wildcards.plate} --output {output} > {log} 2>&1
        """

# Mean per-well methylation per context. CpG should be high; CHG and CHH near zero unless
# bisulfite conversion failed.
rule plot_methylation_rates:
    input:
        OutDir + "/Results/WellStats/{sample}_{plate}_well_stats.csv"
    output:
        OutDir + "/Plots/MethylationRates/{sample}_{plate}_boxplot_methylation_rates.png"
    log: OutDir + "/Logs/MethylationRates/{sample}_{plate}.log"
    conda: REnv
    shell:
        r"""
        Rscript {RScripts}/PlotMethylationRates.R --well-stats {input} \
          --prefix {wildcards.sample}_{wildcards.plate} --output {output} > {log} 2>&1
        """


##############################################################################################
### MethSCAn

# The plate's CpG beds are symlinked under <sample>_<plate>_<well> names, converted to
# MethSCAn's format, and smoothed into the plate-wide baseline the scan measures cells against.
rule methscan_prepare:
    input:
        lambda wc: pp(wc.sample, wc.plate, "beds_done")
    output:
        OutDir + "/Workup/MethScan/{sample}/{plate}/Prepared/.Done"
    log: OutDir + "/Logs/MethScan/{sample}_{plate}_prepare.log"
    params:
        beds_dir = lambda wc: pp(wc.sample, wc.plate, "beds_dir"),
        staged   = OutDir + "/Workup/MethScan/{sample}/{plate}/Staged",
        prepared = OutDir + "/Workup/MethScan/{sample}/{plate}/Prepared",
    conda: MethScanEnv
    shell:
        r"""
        rm -rf {params.staged} {params.prepared}
        mkdir -p {params.staged}
        for bed in {params.beds_dir}/*_MethCPG.bed.gz; do
            ln -s $bed {params.staged}/{wildcards.sample}_{wildcards.plate}_$(basename $bed _MethCPG.bed.gz).bed.gz
        done
        methscan prepare --input-format biscuit_short {params.staged}/*.bed.gz {params.prepared} > {log} 2>&1
        methscan smooth {params.prepared} >> {log} 2>&1
        touch {output}
        """

# Variably methylated regions: windows where cells disagree more than the baseline predicts.
rule methscan_scan:
    input:
        OutDir + "/Workup/MethScan/{sample}/{plate}/Prepared/.Done"
    output:
        OutDir + "/Results/MethScan/{sample}/{plate}_VMRs.bed"
    log: OutDir + "/Logs/MethScan/{sample}_{plate}_scan.log"
    params:
        prepared = OutDir + "/Workup/MethScan/{sample}/{plate}/Prepared",
    threads: 8
    conda: MethScanEnv
    shell:
        "methscan scan --threads {threads} {params.prepared} {output} > {log} 2>&1"

# Cell-by-region matrix of shrunken residuals, the input to the PCA.
rule methscan_matrix:
    input:
        vmrs  = OutDir + "/Results/MethScan/{sample}/{plate}_VMRs.bed",
        ready = OutDir + "/Workup/MethScan/{sample}/{plate}/Prepared/.Done",
    output:
        OutDir + "/Results/MethScan/{sample}/{plate}/mean_shrunken_residuals.csv.gz",
        OutDir + "/Results/MethScan/{sample}/{plate}/methylated_sites.csv.gz",
        OutDir + "/Results/MethScan/{sample}/{plate}/total_sites.csv.gz",
        OutDir + "/Results/MethScan/{sample}/{plate}/methylation_fractions.csv.gz",
    log: OutDir + "/Logs/MethScan/{sample}_{plate}_matrix.log"
    params:
        prepared = OutDir + "/Workup/MethScan/{sample}/{plate}/Prepared",
        outdir   = OutDir + "/Results/MethScan/{sample}/{plate}",
    threads: 8
    conda: MethScanEnv
    shell:
        "methscan matrix --threads {threads} {input.vmrs} {params.prepared} {params.outdir} > {log} 2>&1"


##############################################################################################
### PCA / UMAP -> Leiden -> plots. All wells are included (empty, single- and multi-cell).

# The residual matrix is imputed, scaled and reduced to its leading PCs; the UMAP of those PCs
# is computed once here, so every plot shows the same embedding.
rule compute_pca:
    input:
        OutDir + "/Results/MethScan/{sample}/{plate}/mean_shrunken_residuals.csv.gz"
    output:
        pca  = OutDir + "/Results/PCA/{sample}_{plate}_pca.csv.gz",
        umap = OutDir + "/Results/PCA/{sample}_{plate}_umap.csv",
    log: OutDir + "/Logs/PCA/{sample}_{plate}.log"
    conda: REnv
    shell:
        r"""
        Rscript {RScripts}/ComputePCA.R --matrix {input} \
          --pca-out {output.pca} --umap-out {output.umap} > {log} 2>&1
        """

# Shared-nearest-neighbour graph in PC space, partitioned by Leiden. Labels only.
rule leiden_cluster:
    input:
        OutDir + "/Results/PCA/{sample}_{plate}_pca.csv.gz"
    output:
        OutDir + "/Results/Leiden/{sample}_{plate}_clusters.csv"
    log: OutDir + "/Logs/Leiden/{sample}_{plate}_cluster.log"
    conda: REnv
    shell:
        r"""
        Rscript {RScripts}/LeidenCluster.R --pca {input} \
          --prefix {wildcards.sample}_{wildcards.plate} --clusters-out {output} > {log} 2>&1
        """

# UMAP coloured by cluster, with each cluster's empty-well count in the legend.
rule plot_leiden_umap:
    input:
        umap       = OutDir + "/Results/PCA/{sample}_{plate}_umap.csv",
        clusters   = OutDir + "/Results/Leiden/{sample}_{plate}_clusters.csv",
        well_stats = OutDir + "/Results/WellStats/{sample}_{plate}_well_stats.csv",
    output:
        OutDir + "/Plots/Leiden/{sample}_{plate}_umap_clusters.png"
    log: OutDir + "/Logs/Leiden/{sample}_{plate}_umap.log"
    conda: REnv
    shell:
        r"""
        Rscript {RScripts}/PlotLeidenUMAP.R --umap {input.umap} --clusters {input.clusters} \
          --well-stats {input.well_stats} --prefix {wildcards.sample}_{wildcards.plate} \
          --output {output} > {log} 2>&1
        """

# Per-cluster CpG coverage: separates clusters of real cells from low-coverage empty wells.
rule plot_cpg_by_cluster:
    input:
        clusters   = OutDir + "/Results/Leiden/{sample}_{plate}_clusters.csv",
        well_stats = OutDir + "/Results/WellStats/{sample}_{plate}_well_stats.csv",
    output:
        OutDir + "/Plots/Leiden/{sample}_{plate}_cpg_coverage_by_cluster.png"
    log: OutDir + "/Logs/Leiden/{sample}_{plate}_cpg_boxplot.log"
    conda: REnv
    shell:
        r"""
        Rscript {RScripts}/PlotCpGByCluster.R --clusters {input.clusters} \
          --well-stats {input.well_stats} --prefix {wildcards.sample}_{wildcards.plate} \
          --output {output} > {log} 2>&1
        """

# The UMAP coloured four ways -- cell type, cell count, coverage, mean CpG methylation.
rule plot_clustering_panel:
    input:
        umap       = OutDir + "/Results/PCA/{sample}_{plate}_umap.csv",
        well_stats = OutDir + "/Results/WellStats/{sample}_{plate}_well_stats.csv",
    output:
        OutDir + "/Plots/Clustering/{sample}_{plate}_panel.png"
    log: OutDir + "/Logs/Clustering/{sample}_{plate}_panel.log"
    conda: REnv
    shell:
        r"""
        Rscript {RScripts}/PlotClusteringPanel.R --umap {input.umap} --well-stats {input.well_stats} \
          --sample {wildcards.sample} --plate {wildcards.plate} --output {output} > {log} 2>&1
        """


##############################################################################################
### Spike-ins

# One pass over the plate's spike-in VCFs: per-well lambda conversion (all cytosines and CH
# only -- lambda CpGs are partly methylated) and pUC19 CpG methylation, plus all spike plots.
rule spikein_qc:
    input:
        lambda wc: [pp(wc.sample, wc.plate, "spikein_done", t) for t in ("Lambda", "pUC19")]
    output:
        summary = OutDir + "/Results/SpikeIn/{sample}_{plate}_spikein_qc.tsv",
        plots   = expand(OutDir + "/Plots/SpikeIn/{{sample}}_{{plate}}_{n}.png", n=SPIKE_PLOTS),
    log: OutDir + "/Logs/SpikeIn/{sample}_{plate}.log"
    params:
        lambda_dir = lambda wc: pp(wc.sample, wc.plate, "spikein_dir", "Lambda"),
        puc19_dir  = lambda wc: pp(wc.sample, wc.plate, "spikein_dir", "pUC19"),
    conda: PyEnv
    shell:
        r"""
        python3 {PythonScripts}/SpikeInQC.py --lambda-dir {params.lambda_dir} --puc19-dir {params.puc19_dir} \
          --title "{wildcards.sample} {wildcards.plate}" --summary-out {output.summary} \
          --plot-prefix {OutDir}/Plots/SpikeIn/{wildcards.sample}_{wildcards.plate} > {log} 2>&1
        """
