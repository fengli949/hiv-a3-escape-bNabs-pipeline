#!/usr/bin/env Rscript
# =============================================================================
# 01_qc_align.R
# Sequence QC on codon-aligned nucleotide env alignments (one per participant), anchored on
# the baseline-consensus reference row (env length, coverage and ORF span come from it):
#   * ambiguous bases, low coverage
#   * indels, relative to the participant's baseline (day 0) consensus gap state:
#       deletions > max_del_frac and insertions > max_ins_frac of env length are
#       removed (paper: 3%), optional frameshift and indel-event rules
#   * premature stop codons
# Outputs (results/01_qc): qc_table.csv, qc_summary.csv, qc_summary.pdf,
#   qc_pass_alignments/<participant>.fasta, qc_data.rds
# =============================================================================
source("config.R"); source("functions.R")
out <- dir_create(OUT_DIR, "01_qc"); dir_create(out, "qc_pass_alignments")
Q <- CFG$qc
AL <- load_inputs(CFG)
bl <- baseline_tp(bind_rows(lapply(AL, `[[`, "meta")), CFG)

qc_all <- list(); AL_pass <- list()
for (p in names(AL)) {
  a <- AL[[p]]; M <- a$M; hxb2 <- a$hxb2; meta <- a$meta
  anchor <- if (!is.null(a$ref_row)) a$ref_row else hxb2     # reference row: baseline consensus (or HXB2)
  hx_cols <- which(anchor != "-"); env_len <- length(hx_cols)
  meta$is_baseline <- meta$timepoint == bl[[p]]
  if (!any(meta$is_baseline)) stop("No baseline sequences for ", p)

  nongap <- M != "-"
  frac_N <- rowSums(M == "N") / pmax(rowSums(nongap), 1)
  coverage <- rowMeans(nongap[, hx_cols, drop = FALSE])
  first_ng <- apply(nongap, 1, function(v) if (any(v)) min(which(v)) else NA_integer_)
  last_ng  <- apply(nongap, 1, function(v) if (any(v)) max(which(v)) else NA_integer_)

  # gap state of the baseline consensus; deviations inside the sequence span are indels
  brow <- which(meta$is_baseline)
  ref_gap <- colMeans(M[brow, , drop = FALSE] == "-") > 0.5
  n <- nrow(M); del_nt <- ins_nt <- events <- n_fs <- integer(n)
  idx <- seq_len(ncol(M))
  for (i in seq_len(n)) {
    if (is.na(first_ng[i])) { del_nt[i] <- ncol(M); next }
    inside <- idx >= first_ng[i] & idx <= last_ng[i]
    g <- M[i, ] == "-"
    dl <- g & !ref_gap & inside        # deletion relative to baseline
    ins <- !g & ref_gap & inside       # insertion relative to baseline
    rd <- rle(dl); ri <- rle(ins)
    ld <- rd$lengths[rd$values]; li <- ri$lengths[ri$values]
    del_nt[i] <- sum(ld); ins_nt[i] <- sum(li)
    events[i] <- length(ld) + length(li); n_fs[i] <- sum(ld %% 3 != 0) + sum(li %% 3 != 0)
  }

  cod <- codon_matrix(M); aa <- codon_to_aa(cod); ncodon <- ncol(aa)
  stops <- aa[, -ncodon, drop = FALSE] == "*"
  n_stops <- rowSums(stops)
  rc <- codon_matrix(matrix(consensus_nt(M[brow, , drop = FALSE]), nrow = 1))[1, ]
  trp <- integer(n)
  for (i in which(n_stops > 0)) { k <- which(stops[i, ]); trp[i] <- sum(rc[k] == "TGG" & cod[i, k] %in% c("TAG", "TGA")) }

  qc <- meta %>% mutate(
    frac_N = frac_N, coverage = coverage, del_frac = del_nt / env_len, ins_frac = ins_nt / env_len,
    indel_events = events, n_frameshift = n_fs, n_premature_stops = n_stops, stops_from_trp_GtoA = trp,
    fail_ambiguous = frac_N > Q$max_nonACGT_frac,
    fail_coverage  = coverage < Q$min_coverage,
    fail_indels    = del_frac > Q$max_del_frac | ins_frac > Q$max_ins_frac |
                     (!Q$allow_frameshift & n_frameshift > 0) |
                     (!is.null(Q$max_indel_events) & indel_events > ifelse(is.null(Q$max_indel_events), Inf, Q$max_indel_events)),
    fail_stops     = n_premature_stops > Q$max_internal_stops,
    pass = !(fail_ambiguous | fail_coverage | fail_indels | fail_stops))
  qc_all[[p]] <- qc

  pass <- qc$pass
  # prune codon columns that are gaps in the reference, in HXB2 and in EVERY QC-passing sequence
  # (junk created by defective sequences, e.g. frameshifted reads). Real insertions carried by even one
  # passing sequence are kept; HXB2-only columns (deletions in this participant) are kept for numbering.
  Mp <- M[pass, , drop = FALSE]; codp <- codon_matrix(Mp)
  hx_c <- codon_matrix(matrix(hxb2, nrow = 1))[1, ]
  ref_c <- if (!is.null(a$ref_row)) codon_matrix(matrix(a$ref_row, nrow = 1))[1, ] else rep("---", length(hx_c))
  dropc <- hx_c == "---" & ref_c == "---" & colSums(codp != "---") == 0
  nt_keep <- rep(!dropc, each = 3)
  AL_pass[[p]] <- a
  AL_pass[[p]]$M <- Mp[, nt_keep, drop = FALSE]; AL_pass[[p]]$hxb2 <- hxb2[nt_keep]
  AL_pass[[p]]$kept_codon <- !dropc          # lets later scripts map references back onto the full alignment (05)
  if (!is.null(a$ref_row)) AL_pass[[p]]$ref_row <- a$ref_row[nt_keep]
  nb <- a$numbering[!dropc, ]; nb$codon <- seq_len(nrow(nb)); nb$label <- label_columns(nb$hxb2_site); AL_pass[[p]]$numbering <- nb
  AL_pass[[p]]$meta <- qc[pass, ]
  if (any(dropc)) message("  ", p, ": pruned ", sum(dropc), " empty codon columns (", sum(dropc), " of ", length(dropc), ")")
  M <- Mp[, nt_keep, drop = FALSE]; hxb2 <- hxb2[nt_keep]; pass <- rep(TRUE, nrow(M))     # the written alignment is the pruned one
  if (!is.null(a$ref_row)) refs_out <- rbind(a$ref_row[nt_keep], hxb2) else refs_out <- matrix(hxb2, nrow = 1)
  rownames(refs_out) <- if (!is.null(a$ref_row)) c(CFG$reference_name, CFG$hxb2_name) else CFG$hxb2_name
  w <- rbind(refs_out, M); rn_ <- rownames(w); k_ <- (nrow(refs_out) + 1):nrow(w)
  rownames(w)[k_] <- make.unique(gsub("[^A-Za-z0-9_.|-]", "_", rn_[k_]))
  writeXStringSet(DNAStringSet(apply(w, 1, paste, collapse = "")), file.path(out, "qc_pass_alignments", paste0(p, ".fasta")))
  message(p, ": ", nrow(M), " / ", n, " sequences pass QC")
}
qc <- bind_rows(qc_all)
write_csv(qc, file.path(out, "qc_table.csv"))
summ <- qc %>% group_by(participant, timepoint) %>%
  summarise(n = n(), pass = sum(pass), fail_ambiguous = sum(fail_ambiguous), fail_coverage = sum(fail_coverage),
            fail_indels = sum(fail_indels), fail_stops = sum(fail_stops),
            stops_from_trp = sum(stops_from_trp_GtoA > 0), .groups = "drop")
write_csv(summ, file.path(out, "qc_summary.csv")); print(as.data.frame(summ))
saveRDS(list(AL = AL_pass), file.path(out, "qc_data.rds"))

long <- qc %>% select(participant, timepoint, fail_ambiguous, fail_coverage, fail_indels, fail_stops) %>%
  pivot_longer(starts_with("fail_"), names_to = "reason", values_to = "failed") %>%
  group_by(participant, timepoint, reason) %>% summarise(n_failed = sum(failed), .groups = "drop")
pdf(file.path(out, "qc_summary.pdf"), width = 10, height = 6)
print(ggplot(long, aes(factor(timepoint), n_failed, fill = sub("fail_", "", reason))) +
        geom_col() + facet_wrap(~participant, scales = "free") +
        labs(x = paste("Timepoint (", CFG$timepoint_unit, ")"), y = "Sequences failing criterion", fill = "Reason",
             title = "Sequences failing QC (a sequence can fail several criteria)"))
dev.off()
