#!/usr/bin/env Rscript
# =============================================================================
# 01b_cluster_baseline.R
# Replace the single pooled week-0 consensus by 1..K WEEK-0 CLUSTER CONSENSUS sequences.
#
#   0. Runs right after 01_qc_align.R and BEFORE the hypermutation test (02), so that every later step
#      can use the cluster consensus as the reference.
#   1. Take each participant's week-0 (baseline) sequences that passed QC. ONLY these are clustered
#      (later timepoints never influence the clusters). Because G->A differences do not enter the
#      distance, hypermutated sequences do not form clusters of their own.
#   2. Distance = Hamming fraction on sites that differ from the pooled week-0 consensus,
#      EXCLUDING G->A differences (so APOBEC-type edits cannot drive the clusters), then
#      DBSCAN (as parallel_clustering.py) or Ward hierarchical clustering. See config.R, CFG$cluster.
#   3. One codon-level majority consensus per cluster (= reference of that cluster).
#   4. Every sequence of the participant (later timepoints included) is assigned to the
#      week-0 cluster whose consensus it is closest to (same G->A-excluded distance).
#   5. 02 (hypermutation), 03 (LASSIE), 04 (A3 vs escape) and 05 (highlighter plots) then use the
#      consensus of each sequence's OWN cluster as its reference.
# K = 1 (no usable sub-structure, too few week-0 sequences, or cluster$enabled = FALSE) reproduces the
# old behaviour exactly: the reference is the BASELINE_CONSENSUS row.
#
# Outputs (results/01b_cluster/): cluster_data.rds (read by 02), cluster_summary.csv,
#   cluster_membership.csv, cluster_aa_differences.csv (amino acids that differ between cluster
#   consensuses, HXB2-numbered), eps_scan_<participant>.csv, consensus/<participant>_cluster_consensus.fasta,
#   cluster_overview.pdf
# =============================================================================
source("config.R"); source("functions.R")
suppressPackageStartupMessages(library(dbscan))
AL <- readRDS(file.path(OUT_DIR, "01_qc", "qc_data.rds"))$AL
CL <- CFG$cluster
out <- dir_create(OUT_DIR, "01b_cluster"); dir_create(out, "consensus")
esc <- read_escape(CFG); parts <- read_csv(CFG$participants_csv, show_col_types = FALSE, col_types = cols(.default = "c"))

isnt <- function(x) x == "A" | x == "C" | x == "G" | x == "T"
# 1 = both non-gap/non-N, different from the reference, and (optionally) not a G->A change
diff_mat <- function(Mq, ref, exclude_ga) {
  refm <- matrix(ref, nrow(Mq), ncol(Mq), byrow = TRUE)
  d <- isnt(Mq) & isnt(refm) & Mq != refm
  if (exclude_ga) d <- d & !(refm == "G" & Mq == "A")
  d
}
codon_consensus <- function(cod, gap_frac) {            # cod: n x ncodon codon strings -> consensus codons
  vapply(seq_len(ncol(cod)), function(j) {
    x <- cod[, j]; gapped <- grepl("-", x, fixed = TRUE)
    if (mean(gapped) > gap_frac) return("---")
    x <- x[grepl("^[ACGT]{3}$", x)]
    if (!length(x)) "---" else names(which.max(table(x)))
  }, character(1))
}
ntdiff <- function(a, b) sum(a != b & isnt(a) & isnt(b))

# returns list(label = integer cluster per row of Mw (NA = not kept), K, scan, used)
cluster_one <- function(Mw, ref, p) {
  n <- nrow(Mw); L <- ncol(Mw)
  B <- diff_mat(Mw, ref, CL$exclude_ga); storage.mode(B) <- "double"
  cs <- rowSums(B); D <- (outer(cs, cs, "+") - 2 * tcrossprod(B)) / L; diag(D) <- 0
  dimnames(D) <- list(rownames(Mw), rownames(Mw)); Dd <- as.dist(D)
  method <- CL$method
  if (method == "hclust") { hc <- hclust(Dd, "ward.D2"); grid <- 2:6 } else grid <- CL$eps_list
  lab <- lapply(grid, function(e) if (method == "hclust") cutree(hc, k = e) else {
    z <- dbscan(Dd, eps = e, minPts = CL$min_pts)$cluster; z[z == 0] <- -1L; z })
  big <- sapply(lab, function(z) { s <- table(z[z > 0]); sum(s >= CL$min_cluster_size) })
  scan <- data.frame(participant = p, method = method, param = grid, n_clusters = sapply(lab, function(z) length(unique(z[z > 0]))),
                     n_clusters_big = big, n_noise = sapply(lab, function(z) sum(z < 0)),
                     sizes = sapply(lab, function(z) { s <- sort(table(z[z > 0]), decreasing = TRUE)
                       paste(c(head(s, 8), if (length(s) > 8) "..."), collapse = "/") }))
  user <- if (is.list(CL$eps)) CL$eps[[p]] else CL$eps          # named list per participant, or one value / "auto"
  if (!is.null(user) && !identical(user, "auto")) pick <- which.min(abs(grid - as.numeric(user)))
  else {
    ok <- which(big >= CL$k_target[1] & big <= CL$k_target[2])
    pick <- if (length(ok)) ok[which.min(scan$n_noise[ok])] else which.min(abs(big - mean(CL$k_target)))
    if (!length(ok)) message("  ", p, ": no setting gives ", CL$k_target[1], "-", CL$k_target[2], " clusters of >= ",
                             CL$min_cluster_size, " sequences; closest: ", grid[pick], " (", big[pick], " clusters)")
  }
  z <- lab[[pick]]; sz <- sort(table(z[z > 0]), decreasing = TRUE)
  kept <- as.integer(names(sz)[sz >= CL$min_cluster_size])
  final <- rep(NA_integer_, n); for (i in seq_along(kept)) final[z == kept[i]] <- i
  if (length(kept) > 1 && CL$assign_noise) {          # noise / small clusters -> nearest kept cluster (single-link)
    core <- which(!is.na(final))
    for (i in which(is.na(final))) final[i] <- final[core[which.min(D[i, core])]]
  }
  list(label = final, K = length(kept), scan = scan, used = grid[pick], D = D)
}

res_membership <- list(); res_summary <- list(); res_aadiff <- list(); scans <- list(); mds <- list()
for (p in names(AL)) {
  a <- AL[[p]]; M <- a$M; meta <- a$meta
  pooled <- if (!is.null(a$ref_row)) a$ref_row else consensus_nt(M[meta$is_baseline, , drop = FALSE])   # pooled week-0 consensus
  ncod <- ncol(M) / 3
  base_ok <- which(meta$is_baseline)
  K <- 1L; lab_w <- NULL; used <- NA
  if (!isTRUE(CL$enabled)) message(p, ": clustering disabled (cluster$enabled = FALSE); using the pooled week-0 consensus")
  else if (length(base_ok) < CL$min_baseline_seqs) message(p, ": only ", length(base_ok), " usable week-0 sequences (< ", CL$min_baseline_seqs,
                                                           "); using the pooled week-0 consensus")
  else {
    cr <- cluster_one(M[base_ok, , drop = FALSE], pooled, p)
    scans[[p]] <- cr$scan; write_csv(cr$scan, file.path(out, paste0("eps_scan_", p, ".csv")))
    K <- cr$K; lab_w <- cr$label; used <- cr$used
    mds[[p]] <- tryCatch({ xy <- cmdscale(as.dist(cr$D), k = 2); data.frame(participant = p, x = xy[, 1], y = xy[, 2], cluster = lab_w) },
                         error = function(e) NULL)
    message(p, ": ", length(base_ok), " week-0 sequences -> K = ", K, " (", CL$method, " parameter ", used, ")")
  }
  # ---- reference of each cluster ---------------------------------------------------------
  if (K == 1) {
    refs <- matrix(pooled, nrow = 1)
  } else {
    cod_w <- codon_matrix(M[base_ok, , drop = FALSE])
    refs <- t(sapply(seq_len(K), function(k) strsplit(paste(codon_consensus(cod_w[lab_w == k, , drop = FALSE], CL$gap_frac), collapse = ""), "")[[1]]))
  }
  rownames(refs) <- as.character(seq_len(K))
  # ---- assign EVERY sequence to its nearest week-0 cluster consensus ---------------------------
  cluster <- rep(1L, nrow(M)); by <- rep("single_reference", nrow(M)); dmin <- rep(NA_real_, nrow(M))
  if (K > 1) {
    dd <- sapply(seq_len(K), function(k) rowSums(diff_mat(M, refs[k, ], CL$exclude_ga)) / ncol(M))
    dd <- matrix(dd, nrow = nrow(M)); cluster <- max.col(-dd, ties.method = "first"); dmin <- apply(dd, 1, min)
    by <- rep("nearest_consensus", nrow(M)); by[base_ok] <- "week0_clustering"
    cluster[base_ok] <- lab_w                          # week-0 clustered sequences keep their clustering label
  }
  AL[[p]]$ref <- pooled; AL[[p]]$refs <- refs; AL[[p]]$meta$cluster <- cluster; AL[[p]]$K <- K
  mem <- data.frame(participant = p, name = meta$name, timepoint = meta$timepoint,
                    cluster = cluster, assigned_by = by, dist_to_cluster_consensus = dmin)
  res_membership[[p]] <- mem
  # ---- summary + amino-acid differences between cluster consensuses ----------------------------
  refcod <- codon_matrix(matrix(pooled, nrow = 1))[1, ]
  paa <- codon_to_aa(matrix(refcod, nrow = 1))[1, ]; numbering <- a$numbering
  bn <- parts$bnab[parts$participant == p]; esc_sites <- esc_sites_for(esc, p, bn)
  sm <- lapply(seq_len(K), function(k) {
    rk <- refs[k, ]; kc <- codon_matrix(matrix(rk, nrow = 1))[1, ]; kaa <- codon_to_aa(matrix(kc, nrow = 1))[1, ]
    dif <- which(kaa != paa & kaa != "-" & paa != "-" & kaa != "X" & paa != "X")
    if (length(dif)) res_aadiff[[paste(p, k)]] <<- data.frame(participant = p, cluster = k, label = numbering$label[dif], hxb2_site = numbering$hxb2_site[dif],
        pooled_aa = paa[dif], cluster_aa = kaa[dif], at_escape_locus = is_escape_site(esc_sites, numbering$hxb2_site[dif], numbering$label[dif]))
    data.frame(participant = p, cluster = k, n_week0 = sum(mem$cluster == k & mem$timepoint == min(mem$timepoint)),
               n_total = sum(mem$cluster == k), nt_diff_vs_pooled = ntdiff(rk, pooled), aa_diff_vs_pooled = length(dif),
               n_escape_loci_differing = sum(is_escape_site(esc_sites, numbering$hxb2_site[dif], numbering$label[dif])))
  })
  res_summary[[p]] <- bind_rows(sm)
  # ---- aligned FASTA of references (HXB2 + pooled + clusters) ---------------------------------
  w <- rbind(HXB2 = a$hxb2, BASELINE_CONSENSUS_pooled = pooled, refs); rownames(w)[3:nrow(w)] <- paste0("CLUSTER", seq_len(K), "_CONSENSUS")
  writeXStringSet(DNAStringSet(apply(w, 1, paste, collapse = "")), file.path(out, "consensus", paste0(p, "_cluster_consensus.fasta")))
}
mem <- bind_rows(res_membership); sm <- bind_rows(res_summary)
write_csv(mem, file.path(out, "cluster_membership.csv")); write_csv(sm, file.path(out, "cluster_summary.csv"))
write_csv(bind_rows(res_aadiff), file.path(out, "cluster_aa_differences.csv"))
saveRDS(list(AL = AL), file.path(out, "cluster_data.rds"))
cat("\n=== Week-0 cluster consensus per participant ===\n"); print(as.data.frame(sm))
cat("\nSequences per cluster and timepoint:\n"); print(with(mem, table(participant, cluster)))

pdf(file.path(out, "cluster_overview.pdf"), width = 10, height = 6)
sh <- mem %>% group_by(participant, timepoint, cluster) %>% summarise(n = n(), .groups = "drop") %>%
  group_by(participant, timepoint) %>% mutate(share = n / sum(n)) %>% ungroup()
print(ggplot(sh, aes(factor(timepoint), share, fill = factor(cluster))) + geom_col() + facet_wrap(~participant, scales = "free_x") +
        labs(x = paste("Timepoint (", CFG$timepoint_unit, ")"), y = "Share of sequences", fill = "week-0 cluster",
             title = "Which week-0 cluster each sequence is closest to, over time"))
if (length(mds)) print(ggplot(bind_rows(mds), aes(x, y, colour = factor(cluster))) + geom_point(alpha = .6) + facet_wrap(~participant, scales = "free") +
                         labs(x = "MDS 1", y = "MDS 2", colour = "cluster", title = "Week-0 sequences: MDS of G->A-excluded distance"))
dev.off()
message("Cluster consensus sequences saved in ", file.path(out, "consensus"))
