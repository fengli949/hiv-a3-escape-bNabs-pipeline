#!/usr/bin/env Rscript
# =============================================================================
# 03_lassie.R
# Per-participant LASSIE (Hraber et al., phraber/lassie): longitudinal loss of the
# BASELINE (day 0) residue at each Env site, selection of sites above a loss cutoff
# (paper: >40% for 10-1074, >5% for 3BNC117) and, optionally, of representative
# sequences (swarmset). Hypermutated sequences are excluded when
# CFG$hypermut$exclude_hypermutated is TRUE. Requires the patched LASSIE
# (run 00_install_lassie_patched.R once).
# Outputs (results/03_lassie): lassie_selected_sites.csv, lassie_tf_loss_long.csv,
#   lassie_swarm_sequences.csv, <participant>_variant_frequencies.pdf,
#   tf_loss_heatmap.pdf, <participant>_aa_alignment.fasta
# =============================================================================
source("config.R"); source("functions.R")
suppressPackageStartupMessages(library(lassie))
AL <- readRDS(file.path(OUT_DIR, "02_hypermut", "hypermut_data.rds"))$AL
for (p in names(AL)) if (is.null(AL[[p]]$refs)) { AL[[p]]$refs <- matrix(AL[[p]]$ref, nrow = 1, dimnames = list("1", NULL)); AL[[p]]$meta$cluster <- 1L }
L <- CFG$lassie
if (is.null(L$min_cluster_baseline)) L$min_cluster_baseline <- 10
out <- dir_create(OUT_DIR, "03_lassie")
parts <- read_csv(CFG$participants_csv, show_col_types = FALSE, col_types = cols(.default = "c"))
esc   <- read_escape(CFG)
bl    <- baseline_tp(bind_rows(lapply(AL, `[[`, "meta")), CFG)

sel_all <- list(); loss_all <- list(); swarm_all <- list()
pdf(file.path(out, "tf_loss_heatmap.pdf"), width = 9, height = 6)
# one LASSIE run per participant x week-0 cluster; the cluster consensus is that run's baseline (TF) sequence.
# Clusters with too few week-0 sequences or a single timepoint are skipped. K = 1: one run per participant.
units <- do.call(rbind, lapply(names(AL), function(p) data.frame(p = p, k = rownames(AL[[p]]$refs), stringsAsFactors = FALSE)))
for (u in seq_len(nrow(units))) {
  p <- units$p[u]; k <- units$k[u]
  a <- AL[[p]]; K <- nrow(a$refs); unit <- if (K > 1) paste0(p, "_c", k) else p; ref_k <- a$refs[k, ]
  message("== LASSIE: ", unit)
  m <- a$meta[a$meta$name %in% a$keep & a$meta$cluster == as.integer(k), ]
  if (nrow(m) == 0) next
  if (K > 1 && (sum(m$is_baseline) < L$min_cluster_baseline || length(unique(m$timepoint)) < 2)) {
    message("  skipped: ", sum(m$is_baseline), " week-0 sequences, ", length(unique(m$timepoint)), " timepoint(s) in this cluster"); next }
  bn <- parts$bnab[parts$participant == p]
  cutoff <- if (bn %in% names(L$tf_loss_cutoff)) L$tf_loss_cutoff[[bn]] else L$default_cutoff
  hx_aa <- codon_to_aa(matrix(codon_matrix(matrix(a$hxb2, nrow = 1))[1, ], nrow = 1))[1, ]
  numbering <- a$numbering          # HXB2 numbering of each alignment column (computed on the full HXB2 row)

  nt <- a$M[m$name, , drop = FALSE]
  aa <- codon_to_aa(codon_matrix(nt))
  base_aa <- codon_to_aa(matrix(codon_matrix(matrix(ref_k, nrow = 1))[1, ], nrow = 1))[1, ]
  # site eligibility as in the paper: <10% gaps and day-0 majority allele >= 50%
  gap_frac <- colMeans(aa == "-")
  b_aa <- aa[m$is_baseline, , drop = FALSE]
  day0_major <- apply(b_aa, 2, function(v) max(table(v)) / length(v))
  elig <- data.frame(aln = seq_len(ncol(aa)), gap_frac = gap_frac, day0_major_freq = day0_major,
                     eligible = gap_frac < L$max_gap_frac & day0_major >= L$min_day0_majority)
  # partially ambiguous codons (X): set to the baseline residue (conservative)
  for (j in seq_len(ncol(aa))) aa[aa[, j] == "X", j] <- base_aa[j]
  base_aa[base_aa == "X"] <- "-"

  nm <- paste0(tp_label(m$timepoint, CFG$timepoint_unit), ".", gsub("[^A-Za-z0-9_]", "_", m$seq_id))
  nm <- make.unique(nm, sep = "_")
  tf_name <- paste0(tp_label(bl[[p]], CFG$timepoint_unit), ".BASELINECONSENSUS")
  mat <- rbind(HXB2 = hx_aa, base_aa, aa)
  rownames(mat) <- c("HXB2", tf_name, nm)
  mat <- mat[c(1, 2, 2 + order(m$timepoint)), ]
  f <- file.path(out, paste0(unit, "_aa_alignment.fasta"))
  writeXStringSet(AAStringSet(apply(mat, 1, paste, collapse = "")), f, width = 100000)

  S <- tryCatch({
    sink(tempfile())
    r <- suppressMessages(swarmtools(aas_file = f, tf_name = tf_name,
                    timepoints_parser = create.timepoint.parser(".", 1),
                    refseq_name = "HXB2", tf_loss_cutoff = cutoff,
                    frequency_when_up = L$frequency_when_up))
    sink(); r }, error = function(e) { try(sink(), silent = TRUE); message("  LASSIE failed for ", p, ": ", conditionMessage(e)); NULL })
  if (is.null(S)) next

  ss <- S$selected_sites
  if (!is.null(ss) && nrow(ss) > 0) {
    ss$participant <- p; ss$cluster <- k; ss$n_cluster_seqs <- nrow(m); ss$bnab <- bn; ss$cutoff_used <- cutoff; ss$hxb2_site <- numbering$hxb2_site[ss$aln]; ss$label <- numbering$label[ss$aln]
    ss <- left_join(ss, elig, by = "aln")
    sel_all[[unit]] <- ss
  }
  tl <- as.data.frame(S$tf_loss); tl$aln <- seq_len(nrow(tl)); tl$tf_aa <- sub("[0-9]+$", "", rownames(S$tf_loss))
  tl <- pivot_longer(tl, -c(aln, tf_aa), names_to = "tp_label", values_to = "tf_loss_pct")
  tl$timepoint <- as.numeric(gsub("[^0-9]", "", tl$tp_label)) * ifelse(grepl("m[0-9]", tl$tp_label), -1, 1)
  tl <- tl %>% mutate(participant = p, cluster = k) %>%
    left_join(elig, by = "aln") %>% left_join(numbering[, c("codon", "label", "hxb2_site")], by = c("aln" = "codon"))
  loss_all[[unit]] <- tl

  esc_sites <- esc_sites_for(esc, p, bn)
  tl$escape_site <- is_escape_site(esc_sites, tl$hxb2_site, tl$label)
  show_aln <- unique(c(ss$aln, tl$aln[tl$escape_site]))
  hd <- tl %>% filter(aln %in% show_aln) %>%
    mutate(lab = factor(paste0(tf_aa, label), levels = unique(paste0(tf_aa, label)[order(aln)])))
  if (nrow(hd) > 0)
    print(ggplot(hd, aes(factor(timepoint), lab, fill = tf_loss_pct)) + geom_tile() +
            geom_text(data = hd %>% filter(escape_site) %>% distinct(lab), aes(x = 0.4, y = lab, label = "*"), inherit.aes = FALSE, colour = "red") +
            scale_fill_viridis_c(limits = c(0, 100), name = "% loss of\nbaseline aa") +
            labs(x = paste("Timepoint (", CFG$timepoint_unit, ")"), y = "HXB2 site (baseline aa)",
                 title = paste0(unit, " (", bn, "): LASSIE baseline-residue loss; * = escape/contact locus; cutoff ", cutoff, "%")))

  if (L$run_swarmset) tryCatch({
    sink(tempfile()); B <- suppressMessages(swarmset(S)); sink()
    swarm_all[[unit]] <- data.frame(participant = p, cluster = k, sequence = names(which(B$working_swarm$is_included)))
  }, error = function(e) { try(sink(), silent = TRUE); message("  swarmset failed: ", conditionMessage(e)) })

  tryCatch({
    pdf(file.path(out, paste0(unit, "_variant_frequencies.pdf")), width = 11, height = 8.5)
    report.variant.frequencies(S, min_variant_count = 2, is_time_in_weeks = CFG$timepoint_unit == "weeks")
    dev.off()
  }, error = function(e) { try(dev.off(), silent = TRUE); message("  variant-frequency plot failed: ", conditionMessage(e)) })
}
dev.off()
write_csv(bind_rows(sel_all),  file.path(out, "lassie_selected_sites.csv"))
write_csv(bind_rows(loss_all), file.path(out, "lassie_tf_loss_long.csv"))
if (length(swarm_all)) write_csv(bind_rows(swarm_all), file.path(out, "lassie_swarm_sequences.csv"))
message("LASSIE selected sites: ", nrow(bind_rows(sel_all)))
