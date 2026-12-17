# Runs the pipeline from the project root, once the hospital exports are in
# data/raw/ (file names and columns: see README).
# About a minute with 200 bootstrap resamples; N_BOOT=20 Rscript run_all.R for a quick pass.
#
# Each script runs in its own R session, as it would on its own.

scripts <- c(
  "R/01_build_cohort.R",
  "R/02_analysis.R"
)

rscript <- file.path(R.home("bin"), "Rscript")

for (f in scripts) {
  message("\n==> ", f)
  if (system2(rscript, f) != 0) stop(f, " failed")
}
