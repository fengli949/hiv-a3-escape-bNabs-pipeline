#!/usr/bin/env Rscript
# Runs the whole pipeline.  Usage:  Rscript run_all.R
# (test run on synthetic data:  HIV_DATA_DIR=data_test HIV_OUT_DIR=results_test Rscript run_all.R)
steps <- c("01_qc_align.R", "01b_cluster_baseline.R", "02_hypermut.R", "03_lassie.R", "04_apobec_vs_escape.R")
for (s in steps) { message("\n########## ", s, " ##########"); source(s, echo = FALSE) }
