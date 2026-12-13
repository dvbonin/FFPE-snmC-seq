# FFPE-snmC-seq — analysis code

Analysis code for the manuscript "DNA methylation profiling of single microdissected nuclei from FFPE archival tissue" (von Bonin et al.).

    git clone https://github.com/dvbonin/FFPE-snmC-seq

Single-nucleus methylome sequencing of laser-capture-microdissected Merkel cell
carcinoma and keratinocyte nuclei from FFPE tissue, from raw reads through to the
published figures.

## What is here

| Path | Contents |
|---|---|
| `Pipelines/B1_PP_USPrep/` | Preprocessing pipeline (Snakemake): trimming (fastp), one competitive bisulfite alignment against hg38 + lambda + pUC19 (biscuit), pair filter (MAPQ ≥ 40, AS ≥ 40), barcode correction and per-well split, deduplication (dupsifter), pileup, CpG beds and per-well read and methylation statistics. |
| `Pipelines/B1_Analysis_Combined/` | Analysis pipeline (Snakemake): per-well statistics, MethSCAn region calling, methylation matrices, PCA, Leiden clustering, spike-in QC, per plate. Reads the preprocessing output. The published PCA, Leiden clustering and UMAP are computed on both plates pooled, in `Scripts/Figures/Preprint/DataPrePrep` and `QC`. |
| `Scripts/Python/`, `Scripts/R/` | Scripts called by the two pipelines. |
| `Scripts/Figures/Preprint/` | One directory per figure or figure group, each with its own `RunAll` submitter. `RunAllFigures.sh` runs them all in order. |
| `Envs/` | Conda environments, with the package versions used. |
| `config.sh.example` | All machine-specific paths. |

## Order of execution

The figure directories depend on the pipelines, and the quality-control decision
gates most of them, so the order matters:

1. `Pipelines/B1_PP_USPrep` — preprocessing, per plate
2. `Pipelines/B1_Analysis_Combined` — per-well statistics and methylation matrices
3. `Scripts/Figures/Preprint/RunAllFigures.sh` — all figures, in this order:
   1. `DataPrePrep/Scripts/RunAll.sh pre-qc` — shared inputs: pooled MethSCAn matrix, gene annotations, reference CpG coordinates, bulk-plate and array data, raw read pairs per well
   2. `QC/Scripts/RunAll.sbatch` — the quality-control decision
   3. `DataPrePrep/Scripts/RunAll.sh post-qc` — single-cell pseudobulks, which pool only QC-passed wells, and the per-plate well summaries
   4. the remaining figure directories

```bash
source config.sh
(cd Pipelines/B1_PP_USPrep && sbatch PP_FullPlate_V3_Profile.sh)       # -> $SNMC_USPREP
(cd Pipelines/B1_Analysis_Combined && sbatch Analysis_Profile_V3.sh)   # -> $SNMC_ANALYSIS
(cd Scripts/Figures/Preprint && sbatch RunAllFigures.sh)               # -> $SNMC_PREPRINT
```

Each step starts after the previous one has finished. Figures are written as PNG and SVG.

The Leiden clustering (`igraph::cluster_leiden`) is run without a fixed seed, so
cluster labels can differ slightly between runs.

## Figures

| Directory | Figure content |
|---|---|
| `AssayComparison` | CpG coverage and read efficiency against published single-cell methylation assays |
| `CellTypeCounts` | CpG coverage per cell, by cell type |
| `CorrHeatmaps` | Correlation between single-cell pseudobulk, bulk plate, and public data |
| `CovBoxplots` | CpG coverage by number of cells per well |
| `ExpressionData` | Methylation metagenes by expression quartile |
| `MarkerGenes` | Promoter and gene-body methylation at marker genes |
| `Microarray` | Per-cell correlation to EPIC array references |
| `PubSeq` | Pseudobulk versus published bulk keratinocyte methylome |
| `QC` | Quality-control panels and threshold sweeps |
| `ReadCountHistogram` | Read counts per well |
| `SpikeIn` | Lambda and pUC19 spike-in conversion controls |
| `UsableReads` | Read survival through the pipeline |

**Panel layout variables.** `Shared/figure_style.{R,py}` read optional `SNMC_FIG_*`
environment variables that redraw a single panel at the size and with the furniture of
its slot in the assembled figure. All are unset by default, and `RunAllFigures.sh` sets
none of them.

| Variable | Effect |
|---|---|
| `SNMC_FIG_W`, `SNMC_FIG_H` | canvas width and height (inches) |
| `SNMC_FIG_NOTITLE`, `SNMC_FIG_NOSUPTITLE` | drop all titles / only the figure-level title |
| `SNMC_FIG_TITLE` | replace the plot title |
| `SNMC_FIG_NOLEGEND`, `SNMC_FIG_NO_LEGEND_TITLE` | drop the legend / its title |
| `SNMC_FIG_LEGEND_POS`, `SNMC_FIG_LEGEND_NCOL`, `SNMC_FIG_LEGEND_KEY` | legend position, columns, key size (pt) |
| `SNMC_FIG_COLLECT_GUIDES` | collect patchwork legends into one |
| `SNMC_FIG_COLOURBAR` | colour bar size, `width,height` in pt |
| `SNMC_FIG_NO_Y_AXIS`, `SNMC_FIG_NO_AXIS_TEXT` | drop the y axis / all tick labels |
| `SNMC_FIG_YTEXT_ANGLE` | y tick label angle |
| `SNMC_FIG_SHARED_XLABEL` | one shared x label for side-by-side subplots |
| `SNMC_FIG_UNIFORM_PT` | one text size (pt) for the whole panel |
| `SNMC_FIG_SHORT_LABELS` | abbreviated cell-type labels |

## Configuration

All machine-specific paths live in `config.sh`, and the pipelines take theirs from
their config and profile files. Copy the templates, set the values for your system,
and source `config.sh` before running anything:

```bash
cp config.sh.example config.sh
cp Pipelines/B1_PP_USPrep/Configs/Config_FullPlate_V3.yaml.example \
   Pipelines/B1_PP_USPrep/Configs/Config_FullPlate_V3.yaml
cp Pipelines/B1_PP_USPrep/Profile_V3/config.example.yaml \
   Pipelines/B1_PP_USPrep/Profile_V3/config.yaml
cp Pipelines/B1_Analysis_Combined/Configs/Config_Analysis_V3.yaml.example \
   Pipelines/B1_Analysis_Combined/Configs/Config_Analysis_V3.yaml
cp Pipelines/B1_Analysis_Combined/config.example.yaml \
   Pipelines/B1_Analysis_Combined/config.yaml
# edit the /path/to/... entries in all five copies
mkdir -p Pipelines/B1_PP_USPrep/Logs Pipelines/B1_Analysis_Combined/Logs Scripts/Figures/Preprint/Logs
source config.sh
```

`config.sh` defines where the code lives, where input data is read from, where output
is written, the reference and annotation locations, scratch space, and the conda
environments. SLURM exports these to the jobs, so sourcing it once per shell is enough.

**Environments.** The launchers run `conda activate snakemake`; create it with
`conda env create -f Envs/Snakemake.yaml -n snakemake`. Snakemake builds the pipeline
environments itself. The figure scripts use prebuilt environments; create them from
`Envs/` and point the `SNMC_ENV_*` variables in `config.sh` at them:

| Variable | Environment file |
|---|---|
| `SNMC_ENV_R` | `Envs/SNMC_CGI.yaml` |
| `SNMC_ENV_BIO` | `Envs/SNMC_Bio.yaml` |
| `SNMC_ENV_METHSCAN` | `Envs/SNMC_MethScan.yaml` |
| `SNMC_ENV_ARRAY` | `Envs/SNMC_Array.yaml` |
| `SNMC_ENV_PQ` | `Envs/SNMC_PQ.yaml` |
| `SNMC_ENV_LIFTOVER` | `Envs/SNMC_Liftover.yaml` |

Jobs are submitted with `sbatch`, and the `#SBATCH` lines (partition, QOS, log paths)
are read by SLURM before any shell runs, so they are edited directly. Running under a
different scheduler means adapting those calls. The code is published as the record of
what produced the figures rather than as a general-purpose tool.

## Input data and references

- **Raw reads** in `InDir` of the preprocessing config, named
  `FirstPrep_S<n>_P<plate>_C<chunk>_R{1,2}.fastq.gz`. Internal plates 3 and 4 are
  shown as P1 and P2 in the manuscript.
- **Bisulfite index** (biscuit): hg38 + lambda (NC_001416.1) + pUC19 (L09137.2)
  combined, set in the preprocessing config. The analysis pipeline reads no index.
- **Figure inputs** under `$SNMC_DATA/SNMC_B1/` (bulk plate, EPIC arrays, bulk RNA-seq,
  public keratinocyte methylome), under `$SNMC_REFS/` (GENCODE v50 annotation, hg38
  analysis set), and `Refs/Liftover/hg19ToHg38.over.chain.gz` in the repository folder
  (UCSC, https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz).

## Published methods in the assay comparison

`AssayComparison` downloads and counts the published data itself (GEO, SRA/ENA and
the NeMO Archive); nothing has to be staged by hand. Per method:

| Method | Source | Cells |
|---|---|---|
| scBS-seq (Smallwood et al. 2014) | GSE56879 CpG reports, SRP041257 | all single cells; controls, bulk samples and the two resequenced "(deeper)" libraries excluded |
| snmC-seq2 (Luo et al. 2018) | GSE112471 allc files, SRP136737 | every 4th sample in GSM order |
| snmC-seq3 (Tian et al. 2023) | NeMO `Ecker_Human_Methylome_2023` allc and FASTQ | 60 cells, seeded random sample; 4 not downloadable from NeMO (HTTP 403), 56 used |
| sci-MET v3 (Nichols et al. 2025) | GSE273592 NovaSeq amethyst object, ENA run counts | all 44,840 cells |

CpGs are strand-merged dinucleotides and reads are raw read pairs for every method.
sci-MET v3 deposits no per-cell read counts; it enters the read-efficiency panels as a
bound (total read pairs over cells), not as data.

## Data

Sequencing data: [accession, to be added]. Public datasets used:

| Dataset | Accession |
|---|---|
| Bulk keratinocyte WGBS (Roadmap E058) | GSE16368 (GSM1127056, GSM1127058) |
| Keratinocyte EPIC array reference | GSM4586444 |
| Merkel carcinoma cell line RNA-seq | GSE223275 |
| Keratinocyte RNA-seq | GSE107871 |
| scBS-seq | GSE56879 |
| snmC-seq2 | GSE112471 |
| snmC-seq3 | GSE215353 / NeMO `Ecker_Human_Methylome_2023` |
| sci-MET v3 | GSE273592 |

## Citation

[citation, to be added once the preprint is posted]

Repository: https://github.com/dvbonin/FFPE-snmC-seq
