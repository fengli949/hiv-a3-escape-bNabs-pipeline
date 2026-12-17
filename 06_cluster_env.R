# =============================================================================
# 06_cluster_env.R
# Cluster env sequences of ONE participant and build one consensus per cluster.
# R translation of parallel_clustering.py (DBSCAN on a G->A-excluded Hamming
# distance), extended with cluster-consensus building.
#
# Run in RStudio:
#   Sys.setenv(CLUSTER_FASTA = "~/path/2E3.fasta")     # aligned FASTA
#   source("06_cluster_env.R")
#
# Input : aligned FASTA containing a reference row (default name
#         BASELINE_CONSENSUS) and optionally an HXB2 row. The reference row is
#         found by NAME (Python used "first record"); HXB2 is kept only for
#         numbering and is not clustered.
# Output (in <out>/<participant>/):
#   eps_summary.csv                 clusters / noise per eps  -> pick your eps
#   eps_<x>/cluster_<k>_.fasta      members per cluster (-1 = noise), as Python
#   <name>_distance.csv             Hamming distance matrix (optional)
#   cluster_membership.csv          sequence -> cluster at the chosen eps
#   cluster_consensus.fasta         HXB2 + CLUSTER1..K consensus (aligned)
#   cluster_summary.pdf             eps scan + MDS map coloured by cluster
#
# WEEK-0 ONLY: clustering and consensus building use only the participant's
# baseline (earliest-timepoint) sequences, taken from sequence_metadata.csv
# (columns name, timepoint). Later-timepoint sequences are NOT clustered; each is
# only labelled with its nearest week-0 cluster consensus (later_assignment.csv).
#
# Differences from the Python original (deliberate):
#   * the `binary_data = Parallel()` line, which overwrote the binary matrix,
#     is gone; the matrix is computed vectorised (no joblib needed)
#   * hard-coded cluster path removed; everything is configurable below
#   * G->A exclusion is switchable (CLUSTER_EXCLUDE_GA, default TRUE = Python)
# =============================================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(dbscan)
})

# ------------------------------ settings -------------------------------------
env <- function(k, d) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else d }

FASTA      <- path.expand(env("CLUSTER_FASTA", "2E3.fasta"))
OUT_ROOT   <- path.expand(env("CLUSTER_OUT", file.path(dirname(FASTA), "cluster_result")))
REF_NAME   <- env("CLUSTER_REF", "BASELINE_CONSENSUS")  # reference row (by name)
HXB2_NAME  <- env("CLUSTER_HXB2", "HXB2")               # kept for numbering only
EXCLUDE_GA <- as.logical(env("CLUSTER_EXCLUDE_GA", "TRUE"))
MIN_PTS    <- as.integer(env("CLUSTER_MINPTS", "2"))    # sklearn min_samples
# Python's list started at 0.004, which is ABOVE the median pairwise distance of a
# low-diversity baseline (2E3: median 0.0039) and chains everything into one
# cluster. Finer values are added in front; adjust to your participant.
EPS_LIST   <- c(0.0004,0.0008,0.0012,0.0016,0.002,0.003,
                0.004,0.005,0.006,0.007,0.008,0.009,0.01,0.02,0.03,0.04,0.05,0.06)
# CLUSTER_METHOD: "dbscan" (as Python) or "hclust" (Ward on the same distance,
# scans k = 2..6 clusters; use when DBSCAN gives mostly noise / one big chain)
METHOD     <- tolower(env("CLUSTER_METHOD", "dbscan"))
if (nzchar(Sys.getenv("CLUSTER_EPS_LIST")))
  EPS_LIST <- as.numeric(strsplit(Sys.getenv("CLUSTER_EPS_LIST"), ",")[[1]])
EPS_CHOICE <- env("CLUSTER_EPS", "auto")                # "auto" or a number
K_TARGET   <- c(3L, 4L)                                 # wanted number of clusters
MIN_CLUSTER_SIZE <- as.integer(env("CLUSTER_MIN_SIZE", "5"))  # for auto choice
ASSIGN_NOISE <- as.logical(env("CLUSTER_ASSIGN_NOISE", "TRUE")) # noise -> nearest cluster
WRITE_DIST <- as.logical(env("CLUSTER_WRITE_DIST", "TRUE"))
META       <- path.expand(env("CLUSTER_META",
                  file.path(Sys.getenv("HIV_DATA_DIR", dirname(FASTA)), "sequence_metadata.csv")))
BASE_TP    <- env("CLUSTER_BASELINE_TP", "")            # "" = earliest timepoint of this file
WEEK0_ONLY <- as.logical(env("CLUSTER_WEEK0_ONLY", "TRUE"))
GAP_FRAC   <- 0.5      # codon is gap in consensus if > this fraction of members gapped

# ------------------------------ read + validate ------------------------------
if (!file.exists(FASTA)) {
  cand <- list.files(c(getwd(), Sys.getenv("HIV_DATA_DIR", ".")), pattern = "\\.(fasta|fa)$",
                     recursive = TRUE, full.names = TRUE)
  stop("FASTA not found: ", FASTA, "\nCurrent folder: ", getwd(),
       "\nSet the full path first, e.g.  Sys.setenv(CLUSTER_FASTA = \"~/Documents/hiv/2E3.fasta\")",
       if (length(cand)) paste0("\nFASTA files I can see:\n  ", paste(head(cand, 10), collapse = "\n  ")))
}
raw <- readBStringSet(FASTA)
if (length(raw) == 0) stop("FASTA is empty: ", FASTA)
nm  <- sub("[ \t].*$", "", names(raw))
seq <- toupper(as.character(raw))
seq <- gsub("U", "T", seq)
seq <- gsub("[^TCGA]", "-", seq)            # anything not TCGAU -> gap (as Python)
if (length(unique(nchar(seq))) != 1) stop("Sequences differ in length: not an MSA")
L <- nchar(seq[1])
names(seq) <- nm

if (!REF_NAME %in% nm) {
  message("Reference '", REF_NAME, "' not found; using the first record: ", nm[1])
  REF_NAME <- nm[1]
}
hx    <- seq[nm == HXB2_NAME][1]            # NA if absent
members <- nm[!nm %in% c(REF_NAME, HXB2_NAME)]
later <- character(0)
if (WEEK0_ONLY) {
  if (!file.exists(META)) stop("Need timepoints to restrict clustering to week 0, but no metadata file at ",
       META, "\nSet CLUSTER_META (columns name,timepoint) or HIV_DATA_DIR; ",
       "or CLUSTER_WEEK0_ONLY=FALSE to cluster everything.")
  md <- read.csv(META, colClasses = "character", check.names = FALSE)
  if (!all(c("name", "timepoint") %in% names(md))) stop("metadata needs columns name,timepoint")
  tp <- suppressWarnings(as.numeric(md$timepoint[match(members, md$name)]))
  if (anyNA(tp)) stop(sum(is.na(tp)), " sequences lack a timepoint in ", META, ", e.g. ", members[which(is.na(tp))[1]])
  b0 <- if (nzchar(BASE_TP)) as.numeric(BASE_TP) else min(tp)
  later   <- members[tp != b0]
  members <- members[tp == b0]
  message(sprintf("Week-0 filter: baseline timepoint = %g; clustering %d sequences, %d later-timepoint sequences set aside",
                  b0, length(members), length(later)))
  if (length(members) < 10) stop("Only ", length(members), " baseline sequences - too few to cluster")
}
S     <- do.call(rbind, strsplit(seq[members], ""))
rownames(S) <- members
ref   <- strsplit(seq[REF_NAME], "")[[1]]
n     <- nrow(S)
participant <- tools::file_path_sans_ext(basename(FASTA))
out_dir <- file.path(OUT_ROOT, participant)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
message(sprintf("%s: %d sequences x %d nt (reference: %s)", participant, n, L, REF_NAME))

# ------------------------------ binary difference matrix ---------------------
# 1 = both non-gap, different from reference, and (optionally) not a G->A change
binary_diff <- function(Smat, refchars) {
  Bm <- matrix(0L, nrow(Smat), L)
  for (j in seq_len(L)) {
    r <- refchars[j]
    if (r == "-") next
    s <- Smat[, j]
    d <- s != "-" & s != r
    if (EXCLUDE_GA && r == "G") d <- d & s != "A"
    Bm[, j] <- as.integer(d)
  }
  Bm
}
B <- binary_diff(S, ref)
keep_cols <- colSums(B) > 0
message(sprintf("Variable sites used: %d of %d (G->A %s)", sum(keep_cols), L,
                if (EXCLUDE_GA) "excluded" else "included"))

# ------------------------------ Hamming distance -----------------------------
# For 0/1 vectors: hamming = (|a| + |b| - 2 a.b) / L  (fraction, as sklearn)
Bm <- B; storage.mode(Bm) <- "double"
cs <- rowSums(Bm)
G  <- tcrossprod(Bm)
D  <- (outer(cs, cs, "+") - 2 * G) / L
diag(D) <- 0
dimnames(D) <- list(members, members)
if (WRITE_DIST) write.csv(D, file.path(out_dir, paste0(participant, "_distance.csv")))
Dd <- as.dist(D)

# ------------------------------ DBSCAN scan ----------------------------------
write_fasta <- function(x, file) writeXStringSet(BStringSet(x), file)

if (METHOD == "hclust") { hc <- hclust(Dd, "ward.D2"); EPS_LIST <- 2:6 }  # "eps" column = k
scan <- lapply(EPS_LIST, function(e) {
  if (METHOD == "hclust") cl <- cutree(hc, k = e)
  else {
    cl <- dbscan(Dd, eps = e, minPts = MIN_PTS)$cluster # 0 = noise
    cl[cl == 0] <- -1L                                  # sklearn label convention
  }
  edir <- file.path(out_dir, paste0("eps_", e))
  dir.create(edir, showWarnings = FALSE)
  for (k in sort(unique(cl))) {
    ids <- members[cl == k]
    write_fasta(seq[ids], file.path(edir, paste0("cluster_", k, "_.fasta")))
  }
  sz <- sort(table(cl[cl > 0]), decreasing = TRUE)
  list(eps = e, cl = cl,
       n_clusters = length(sz), n_noise = sum(cl == -1),
       n_big = sum(sz >= MIN_CLUSTER_SIZE),
       sizes = paste(c(head(sz, 8), if (length(sz) > 8) "..."), collapse = "/"))
})
eps_tab <- data.frame(
  eps = sapply(scan, `[[`, "eps"), n_clusters = sapply(scan, `[[`, "n_clusters"),
  n_clusters_ge_min = sapply(scan, `[[`, "n_big"),
  n_noise = sapply(scan, `[[`, "n_noise"), sizes = sapply(scan, `[[`, "sizes"))
names(eps_tab)[3] <- paste0("n_clusters_size>=", MIN_CLUSTER_SIZE)
write.csv(eps_tab, file.path(out_dir, "eps_summary.csv"), row.names = FALSE)
cat("\n=== ", toupper(METHOD), " scan (eps or k in first column; sizes largest first) ===\n")
print(eps_tab, row.names = FALSE)

# ------------------------------ choose eps -----------------------------------
if (tolower(EPS_CHOICE) == "auto") {
  ok <- which(eps_tab$n_clusters >= K_TARGET[1] & eps_tab$n_clusters <= K_TARGET[2])
  big_ok <- which(sapply(scan, `[[`, "n_big") >= K_TARGET[1] &
                  sapply(scan, `[[`, "n_big") <= K_TARGET[2])
  pick <- if (length(big_ok)) big_ok[which.min(eps_tab$n_noise[big_ok])]
          else if (length(ok)) ok[which.min(eps_tab$n_noise[ok])]
          else NA
  if (is.na(pick)) {
    pick <- which.min(abs(sapply(scan, `[[`, "n_big") - mean(K_TARGET)))
    message("\nNo eps gives ", K_TARGET[1], "-", K_TARGET[2],
            " clusters; using the closest (eps = ", eps_tab$eps[pick],
            "). Set CLUSTER_EPS or CLUSTER_EPS_LIST and re-run.")
  }
} else pick <- which.min(abs(eps_tab$eps - as.numeric(EPS_CHOICE)))
eps_used <- eps_tab$eps[pick]
cl <- scan[[pick]]$cl
message("\nChosen eps = ", eps_used)

# Relabel: keep clusters >= MIN_CLUSTER_SIZE, rank by size (1 = largest);
# small clusters and noise are optionally assigned to the nearest kept cluster.
sz   <- sort(table(cl[cl > 0]), decreasing = TRUE)
kept <- as.integer(names(sz)[sz >= MIN_CLUSTER_SIZE])
if (length(kept) == 0) kept <- as.integer(names(sz))[1]
final <- setNames(rep(NA_integer_, n), members)
for (i in seq_along(kept)) final[cl == kept[i]] <- i
unassigned <- is.na(final)
assigned_by <- ifelse(unassigned, "unassigned", "dbscan")
if (ASSIGN_NOISE && any(unassigned)) {
  core <- which(!unassigned)
  for (i in which(unassigned)) {
    final[i] <- final[core[which.min(D[i, core])]]
    assigned_by[i] <- "nearest_cluster"
  }
}
K <- max(final, na.rm = TRUE)

# ------------------------------ cluster consensus ----------------------------
# Codon-level majority (keeps reading frame). Codons with any gap/N are ignored
# in the vote; the codon becomes a gap if > GAP_FRAC of members are gapped there.
stopifnot(L %% 3 == 0)
ncod <- L / 3
cod_of <- function(chars) {              # chars: n x L matrix -> n x ncod codon strings
  idx <- matrix(seq_len(L), nrow = 3)
  apply(idx, 2, function(ix) paste0(chars[, ix[1]], chars[, ix[2]], chars[, ix[3]]))
}
C <- cod_of(S)
if (is.null(dim(C))) C <- matrix(C, nrow = n)
codon_consensus <- function(rows) {
  Cs <- C[rows, , drop = FALSE]
  vapply(seq_len(ncod), function(j) {
    x <- Cs[, j]
    gapped <- grepl("-", x, fixed = TRUE)
    if (mean(gapped) > GAP_FRAC) return("---")
    x <- x[!gapped]
    names(which.max(table(x)))
  }, character(1))
}
cons <- vapply(seq_len(K), function(k)
  paste(codon_consensus(which(final == k)), collapse = ""), character(1))
names(cons) <- sprintf("CLUSTER%d_CONSENSUS_n%d", seq_len(K), as.integer(table(factor(final, 1:K))))
pooled <- paste(codon_consensus(seq_len(n)), collapse = "")

out_cons <- c(if (!is.na(hx)) setNames(hx, HXB2_NAME), cons)
write_fasta(out_cons, file.path(out_dir, "cluster_consensus.fasta"))
for (k in seq_len(K))
  write_fasta(c(if (!is.na(hx)) setNames(hx, HXB2_NAME), cons[k]),
              file.path(out_dir, sprintf("cluster%d_consensus.fasta", k)))

mem <- data.frame(sequence = members, dbscan_label = cl, cluster = final,
                  assigned_by = assigned_by)
write.csv(mem, file.path(out_dir, "cluster_membership.csv"), row.names = FALSE)

# later-timepoint sequences: label only (not clustered, not used in consensus)
if (length(later)) {
  Sl <- do.call(rbind, strsplit(seq[later], ""))
  dl <- sapply(seq_len(K), function(k)
    rowSums(binary_diff(Sl, strsplit(cons[k], "")[[1]])) / L)
  dl <- matrix(dl, nrow = length(later))
  la <- data.frame(sequence = later, timepoint = tp[match(later, md$name[match(later, md$name)])],
                   nearest_cluster = max.col(-dl, ties.method = "first"),
                   dist_to_nearest = apply(dl, 1, min))
  la$timepoint <- as.numeric(md$timepoint[match(later, md$name)])
  write.csv(la, file.path(out_dir, "later_assignment.csv"), row.names = FALSE)
  cat("\nLater-timepoint sequences by nearest week-0 cluster:\n"); print(table(la$nearest_cluster))
}

# differences between consensuses (nt, excluding gap columns)
ntdiff <- function(a, b) { x <- strsplit(a, "")[[1]]; y <- strsplit(b, "")[[1]]
  sum(x != y & x != "-" & y != "-") }
cmp <- data.frame(cluster = seq_len(K), n = as.integer(table(factor(final, 1:K))),
                  nt_diff_vs_pooled = sapply(cons, ntdiff, b = pooled),
                  nt_diff_vs_BASELINE = sapply(cons, ntdiff, b = seq[REF_NAME]))
rownames(cmp) <- NULL
cat("\n=== Cluster consensus summary ===\n"); print(cmp, row.names = FALSE)
if (K > 1) {
  M <- outer(seq_len(K), seq_len(K), Vectorize(function(i, j) ntdiff(cons[i], cons[j])))
  dimnames(M) <- list(paste0("C", 1:K), paste0("C", 1:K))
  cat("\nPairwise nt differences between cluster consensuses:\n"); print(M)
}
write.csv(cmp, file.path(out_dir, "cluster_consensus_summary.csv"), row.names = FALSE)

# ------------------------------ figure ---------------------------------------
pdf(file.path(out_dir, "cluster_summary.pdf"), width = 10, height = 4.8)
op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
plot(eps_tab$eps, eps_tab$n_clusters, type = "b", log = "x", pch = 19,
     xlab = "DBSCAN eps (fraction of sites)", ylab = "number of clusters",
     main = "eps scan", ylim = c(0, max(eps_tab$n_clusters, 6)))
lines(eps_tab$eps, eps_tab$n_noise / n * max(eps_tab$n_clusters, 6), type = "b",
      col = "grey55", lty = 2, pch = 1)
abline(v = eps_used, col = "firebrick", lty = 3)
legend("topright", c("clusters", "noise (scaled)", "chosen eps"), bty = "n",
       col = c("black", "grey55", "firebrick"), lty = c(1, 2, 3), pch = c(19, 1, NA))
xy <- tryCatch(cmdscale(Dd, k = 2), error = function(e) matrix(0, n, 2))
pal <- c("#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#17becf", "#7f7f7f")
plot(xy, col = adjustcolor(pal[(final - 1) %% length(pal) + 1], 0.7),
     pch = ifelse(assigned_by == "dbscan", 19, 1), xlab = "MDS 1", ylab = "MDS 2",
     main = sprintf("%s, eps = %g, K = %d", participant, eps_used, K))
legend("topright", paste0("cluster ", 1:K, " (n=", cmp$n, ")"), bty = "n",
       col = pal[(seq_len(K) - 1) %% length(pal) + 1], pch = 19)
par(op); dev.off()

message("\nWrote results to: ", out_dir)
message("Consensus file : ", file.path(out_dir, "cluster_consensus.fasta"))
