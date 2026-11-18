# OPTIONAL: export the standard (not mitochondria-volume-adjusted) MoTrPAC
# transcriptomics differential analysis tables to CSV.
# Needs R. Run from the project root:   Rscript scripts/download_motrpac_standard_da.R
#
# The Zenodo file used by default (TRNSCRPT_timeweise_dea.RData) comes from the
# MoTrPAC mitochondria paper. Use this script if you want the main-paper results
# for comparison.

options(timeout = 1e5)
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
if (!requireNamespace("MotrpacRatTraining6moData", quietly = TRUE)) {
  devtools::install_github("MoTrPAC/MotrpacRatTraining6moData")
}
library(MotrpacRatTraining6moData)

out_dir <- "data/raw/motrpac/standard_da"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Tissues that match the GTEx tissues used in this project
tissues <- c("SKMGN", "HEART", "LIVER", "WATSC", "LUNG", "KIDNEY")
for (t in tissues) {
  obj <- paste0("TRNSCRPT_", t, "_DA")
  if (exists(obj)) {
    df <- get(obj)
    write.csv(df, file.path(out_dir, paste0(obj, ".csv")), row.names = FALSE)
    message("wrote ", obj, " (", nrow(df), " rows)")
  } else {
    message("not found: ", obj)
  }
}
# Rat -> human gene mapping used by MoTrPAC
if (exists("RAT_TO_HUMAN_GENE")) {
  write.csv(RAT_TO_HUMAN_GENE, file.path(out_dir, "RAT_TO_HUMAN_GENE.csv"), row.names = FALSE)
}
