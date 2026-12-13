library(optparse)
library(tidyverse)
library(data.table)

# Per-well stats table for the plotting scripts, one row per well, from the preprocessing
# Stats/ tables:
#   - PerWellStats: annotation (CellType, CellCount, well_class) and, per stream, the pairs
#     left after dedup -> DedupPairs_<stream>
#   - PerWellMethStats: methylation per context. MeanGlobMeth_* is the site-weighted mean
#     (each covered cytosine's M/(M+U), averaged over sites).
# passes_cpg_qc is left empty here; the figure-level QC fills it in.

option_list <- list(
  make_option("--well-stats", type = "character", help = "Stats/<sample>_<plate>_PerWellStats.tsv"),
  make_option("--meth-stats", type = "character", help = "Stats/<sample>_<plate>_PerWellMethStats.tsv"),
  make_option("--output",     type = "character", help = "Output per-well stats CSV")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(dirname(opt$output), recursive = TRUE, showWarnings = FALSE)

wells <- fread(opt[["well-stats"]], data.table = FALSE, na.strings = "") %>%
  select(WellPosition, CellType, CellCount, well_class, ends_with("_postdedup")) %>%
  rename_with(~ paste0("DedupPairs_", sub("_postdedup$", "", .x)), ends_with("_postdedup"))

meth <- fread(opt[["meth-stats"]], data.table = FALSE) %>%
  transmute(WellPosition     = well,
            CpGsCovered      = CG_n_sites,
            MeanGlobMeth_CpG = CG_mean_beta,
            MeanGlobMeth_CHG = CHG_mean_beta,
            MeanGlobMeth_CHH = CHH_mean_beta)

stats <- wells %>%
  left_join(meth, by = "WellPosition") %>%
  mutate(passes_cpg_qc = NA)

write_csv(stats, opt$output)
message("Wrote: ", opt$output, " (", nrow(stats), " wells, ", ncol(stats), " columns)")
