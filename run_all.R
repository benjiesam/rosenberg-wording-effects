# run_all.R
# Reproduces every table and figure. Run from the project root:
#   Rscript run_all.R
# Required packages: lavaan, semTools, psych, ggplot2

stopifnot(file.exists(file.path("data", "raw", "data.csv")))
dir.create(file.path("outputs", "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path("outputs", "figures"), recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(lavaan)
  library(semTools)
  library(psych)
  library(ggplot2)
})
set.seed(20261202)

for (f in sprintf("R/%s", c("01_clean.R", "02_descriptives.R", "03_cfa_wording.R",
                            "04_grm.R", "05_invariance.R"))) {
  cat("\n==== ", f, " ====\n", sep = "")
  source(f, echo = FALSE)
}

writeLines(capture.output(sessionInfo()), file.path("outputs", "sessionInfo.txt"))
cat("\nDone.\n")
