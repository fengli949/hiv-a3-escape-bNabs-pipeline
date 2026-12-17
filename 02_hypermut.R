#!/usr/bin/env Rscript
# =============================================================================
# 02_hypermut.R
# APOBEC3 hypermutation screen: a re-implementation of the HYPERmut 2.0 logic
# (Rose & Korber 2000, Bioinformatics 16:400) of LANL. For each sequence vs. the
# participant's baseline (day 0) consensus OF ITS WEEK-0 CLUSTER (01b; K = 1 = pooled), the fraction of reference G's mutated
# to A in the APOBEC context GRD (R = A/G, D = A/G/T) is compared with the control
# context (GYN or GRC) by Fisher's exact test.
# The LANL web tool has no public API, so this runs locally. Per-participant files
# (reference first) are also written for cross-checking a subset at
#   https://www.hiv.lanl.gov/content/sequence/HYPERMUT/hypermut.html
# Outputs (results/02_hypermut): hypermut_table.csv, hypermut_summary.csv,
#   hypermut.pdf, lanl_web_input/<participant>.fasta, hypermut_data.rds
# =============================================================================
source("config.R"); source("functions.R")
f1b <- file.path(OUT_DIR, "01b_cluster", "cluster_data.rds")      # week-0 cluster references from 01b_cluster_baseline.R
AL <- if (file.exists(f1b)) readRDS(f1b)$AL else { message("01b_cluster_baseline.R output not found: using ONE pooled week-0 consensus per participant.")
  readRDS(file.path(OUT_DIR, "01_qc", "qc_data.rds"))$AL }
H <- CFG$hypermut
out <- dir_create(OUT_DIR, "02_hypermut"); webdir <- dir_create(out, "lanl_web_input")

res <- list()
for (p in names(AL)) {
  a <- AL[[p]]; M <- a$M; meta <- a$meta
  ref <- if (!is.null(a$ref_row)) a$ref_row else consensus_nt(M[meta$is_baseline, , drop = FALSE])   # pooled baseline (week 0) consensus
  refs <- if (!is.null(a$refs)) a$refs else matrix(ref, nrow = 1, dimnames = list("1", NULL))
  cl <- if (!is.null(meta$cluster)) as.integer(meta$cluster) else rep(1L, nrow(M))
  # each sequence is tested against the week-0 consensus of ITS OWN cluster
  hm <- bind_rows(lapply(sort(unique(cl)), function(k) { i <- which(cl == k)
    h <- hypermut2(M[i, , drop = FALSE], refs[as.character(k), ], H$alternative); h$.i <- i; h }))
  hm <- hm[order(hm$.i), ]; hm$.i <- NULL
  hm$hm_p_adj <- p.adjust(hm$hm_p, H$p_adjust)
  hm$hypermutated <- hm$hm_p_adj < H$p_cut & !is.na(hm$rate_ratio) & hm$rate_ratio > 1
  stopifnot(identical(hm$name, meta$name))
  meta <- cbind(meta, hm[, c("ga_a3", "pot_a3", "ga_ctrl", "pot_ctrl", "rate_a3", "rate_ctrl", "rate_ratio", "hm_p", "hm_p_adj", "hypermutated")])
  meta$cluster <- cl; AL[[p]]$meta <- meta; AL[[p]]$ref <- ref; AL[[p]]$refs <- refs
  AL[[p]]$keep <- meta$name[!(H$exclude_hypermutated & meta$hypermutated)]
  res[[p]] <- meta
  for (k in sort(unique(cl))) {     # one LANL input file per cluster (its consensus first)
    w <- rbind(REFERENCE_baseline_consensus = refs[as.character(k), ], M[cl == k, , drop = FALSE])
    rownames(w) <- make.unique(gsub("[^A-Za-z0-9_.-]", "_", rownames(w)))
    writeXStringSet(DNAStringSet(apply(w, 1, paste, collapse = "")), file.path(webdir, paste0(p, if (nrow(refs) > 1) paste0("_cluster", k) else "", ".fasta")))
  }
}
hm <- bind_rows(res)
write_csv(hm, file.path(out, "hypermut_table.csv"))
summ <- hm %>% group_by(participant, timepoint) %>%
  summarise(n = n(), n_hypermut = sum(hypermutated), frac_hypermut = mean(hypermutated),
            median_rate_a3 = median(rate_a3, na.rm = TRUE), median_rate_ctrl = median(rate_ctrl, na.rm = TRUE), .groups = "drop")
write_csv(summ, file.path(out, "hypermut_summary.csv")); print(as.data.frame(summ))
saveRDS(list(AL = AL), file.path(out, "hypermut_data.rds"))
message("Hypermutated: ", sum(hm$hypermutated), " / ", nrow(hm), " (excluded from main analysis: ", H$exclude_hypermutated, ")")

pdf(file.path(out, "hypermut.pdf"), width = 10, height = 6)
print(ggplot(hm, aes(rate_ctrl, rate_a3, colour = hypermutated)) + geom_abline(lty = 2, colour = "grey50") +
        geom_point(alpha = .6, size = 1) + facet_wrap(~participant) + scale_colour_manual(values = c("grey40", "firebrick")) +
        labs(x = "G->A rate, control context (GYN/GRC)", y = "G->A rate, APOBEC context (GRD)",
             title = "HYPERmut2-style test (dashed: equal rates)"))
print(ggplot(summ, aes(factor(timepoint), frac_hypermut)) + geom_col(fill = "firebrick") + facet_wrap(~participant, scales = "free_x") +
        labs(x = paste("Timepoint (", CFG$timepoint_unit, ")"), y = "Fraction hypermutated"))
dev.off()
