#!/usr/bin/env Rscript
## Paper 2 Quick Test — run from paper2_sim/
## Usage: Rscript test_minimal.R

if (!file.exists("R/dgp.R")) {
  if (file.exists("paper2_sim/R/dgp.R")) setwd("paper2_sim")
  else stop("Run from paper2_sim/ or its parent.")
}
source("R/run_sim.R")
run_quick_test()
