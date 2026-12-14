# Run from the repository root after copying this file and R/ into the repository:
#   Rscript run_selected_updates.R 2>&1 | tee results/selected_updates_run.log
# Required one-time R package for script 49: install.packages("metafor")

scripts <- c(
  "47_unified_cd8_rerun.R",
  "30_icb_validation.R",
  "36_gse21653_decomposition.R",
  "40_gse25066_validation.R",
  "48_unified_prognostic_increment.R",
  "49_chemotherapy_meta_analysis.R"
)
for (s in scripts) {
  message("\n===== ", s, " =====")
  source(file.path("R", s), local = FALSE)
}
message("\n===== 41_figure8_final.py =====")
python <- Sys.which("python3")
if (!nzchar(python)) python <- Sys.which("python")
if (!nzchar(python)) stop("Python 3 was not found; run python3 R/41_figure8_final.py manually.")
status <- system2(python, c("R/41_figure8_final.py"))
if (status != 0L) stop("Figure 8 generation failed; inspect the error above.")
message("\nAll selected updates finished. Use only the newly timestamped outputs for the manuscript.")
