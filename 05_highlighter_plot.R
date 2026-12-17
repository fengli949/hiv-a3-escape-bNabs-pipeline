#!/usr/bin/env Rscript
# =============================================================================
# 05_highlighter_plot.R
# "Highlighter" plot of one participant's alignment: one row per sequence, one tick at every
# nucleotide that differs from the REFERENCE = week-0 (baseline) consensus. Rows are grouped by
# timepoint (week 0 on top) and, within a timepoint, ordered by hierarchical clustering so that
# lineages sharing mutations sit together. Escape/contact loci (HXB2 numbering) are shaded.
#
# Two plots are written (PNG + PDF) to <results>/05_plots/:
#   <P>_highlighter_bases.*   ticks coloured by the nucleotide in the sequence (A green, C blue,
#                             G orange, T red; deletion black, insertion purple, N grey)
#   <P>_highlighter_apobec.*  substitutions coloured by APOBEC relevance: G->A in the APOBEC3 context
#                             GRD (red), G->A in the control context GYN/GRC (orange), all other
#                             substitutions (grey-blue); deletion black, insertion purple
# plus <P>_mismatch_summary.csv (per-sequence counts).
#
# Usage in RStudio (working directory = pipeline folder):
#   Sys.setenv(PLOT_PARTICIPANT = "1HC3"); source("05_highlighter_plot.R")
# Options (environment variables): PLOT_ALIGNMENT (path; default data/alignments/<P>.fasta),
#   PLOT_ONLY_QC_PASS = "TRUE" hides sequences that failed 01_qc_align.R (default shows every sequence in the file),
#   PLOT_ORDER = "cluster" | "mismatches" | "name",  PLOT_REGION = "start-end" in HXB2 aa (zoom, e.g. "260-480")
# =============================================================================
source("config.R"); source("functions.R")
P      <- Sys.getenv("PLOT_PARTICIPANT", "1HC3")
fa     <- Sys.getenv("PLOT_ALIGNMENT", file.path(DATA_DIR, "alignments", paste0(P, ".fasta")))
ORDER  <- Sys.getenv("PLOT_ORDER", "cluster")
REGION <- Sys.getenv("PLOT_REGION", "")
XAXIS  <- Sys.getenv("PLOT_XAXIS", "aa")
stopifnot(XAXIS %in% c("aa", "nt", "genome"))
out    <- dir_create(OUT_DIR, "05_plots")

# ---- read alignment, split off reference rows -------------------------------------------------
M <- read_alignment_matrix(fa)
hx_i <- which(rownames(M) == CFG$hxb2_name)
rf_i <- if (!is.null(CFG$reference_name)) which(rownames(M) == CFG$reference_name) else integer(0)
if (length(hx_i) != 1) stop("No '", CFG$hxb2_name, "' row in ", fa)
hxb2 <- M[hx_i, ]; Mq <- M[-c(hx_i, rf_i), , drop = FALSE]
meta <- get_meta(rownames(Mq), CFG)
meta <- meta[meta$participant == P, , drop = FALSE]
if (Sys.getenv("PLOT_ONLY_QC_PASS", "FALSE") == "TRUE") {          # hide sequences that failed 01_qc_align.R
  qf <- file.path(OUT_DIR, "01_qc", "qc_table.csv"); if (!file.exists(qf)) stop("Run 01_qc_align.R first (no ", qf, ")")
  qc <- read_csv(qf, show_col_types = FALSE, col_types = cols(.default = "c"), col_select = any_of(c("name", "pass")))
  meta <- meta[meta$name %in% qc$name[qc$pass == "TRUE"], , drop = FALSE]
}
if (!nrow(meta)) stop("No sequences of participant ", P, " in ", fa)
Mq <- Mq[meta$name, , drop = FALSE]
bl <- min(meta$timepoint)
ref <- if (length(rf_i) == 1) M[rf_i, ] else consensus_nt(Mq[meta$timepoint == bl, , drop = FALSE])
ref_label <- if (length(rf_i) == 1) "week-0 consensus (alignment reference)" else "week-0 consensus (computed)"

# trim to the reference span, keep HXB2 numbering from the FULL HXB2 row
span <- range(which(ref != "-")); cols <- span[1]:span[2]
numb_full <- hxb2_numbering(codon_to_aa(matrix(codon_matrix(matrix(hxb2, nrow = 1))[1, ], nrow = 1))[1, ])
cod_of_col <- (seq_along(hxb2) - 1) %/% 3 + 1
col_site <- numb_full$hxb2_site[cod_of_col]; col_label <- numb_full$label[cod_of_col]
col_phase <- ((seq_along(hxb2) - 1) %% 3) + 1                      # position within the codon (1-3) of each column
Mq <- Mq[, cols, drop = FALSE]; ref <- ref[cols]; col_site <- col_site[cols]; col_label <- col_label[cols]; col_phase <- col_phase[cols]
x_of <- seq_along(cols)                                  # plotted x = alignment column within the reference span

# ---- week-0 CLUSTER references (01b_cluster_baseline.R): each sequence is compared with the consensus of its own cluster ---
# PLOT_REF = "cluster" (default, if 01b was run and found K > 1) or "pooled" (single week-0 consensus)
refs_full <- NULL; row_cl <- rep(1L, nrow(Mq)); K <- 1L
f1b <- file.path(OUT_DIR, "01b_cluster", "cluster_data.rds")
if (Sys.getenv("PLOT_REF", "cluster") == "cluster" && file.exists(f1b)) {
  A1 <- readRDS(f1b)$AL[[P]]
  if (!is.null(A1) && !is.null(A1$refs) && nrow(A1$refs) > 1 && !is.null(A1$kept_codon)) {
    nt_mask <- rep(A1$kept_codon, each = 3)
    if (length(nt_mask) == length(cols) && sum(nt_mask) == ncol(A1$refs)) {
      K <- nrow(A1$refs); refs_full <- matrix("-", K, length(cols)); refs_full[, nt_mask] <- A1$refs; rownames(refs_full) <- rownames(A1$refs)
      mf <- file.path(OUT_DIR, "01b_cluster", "cluster_membership.csv")
      mem <- if (file.exists(mf)) read_csv(mf, show_col_types = FALSE) else NULL
      row_cl <- if (!is.null(mem)) mem$cluster[match(meta$name, mem$name)] else rep(NA_integer_, nrow(Mq))
      na <- which(is.na(row_cl))                      # sequences not in the QC-passed set: nearest cluster consensus (G->A excluded)
      if (length(na)) {
        isn <- function(x) x == "A" | x == "C" | x == "G" | x == "T"
        d <- sapply(seq_len(K), function(k) { rk <- matrix(refs_full[k, ], length(na), length(cols), byrow = TRUE); q <- Mq[na, , drop = FALSE]
          rowSums(isn(q) & isn(rk) & q != rk & !(rk == "G" & q == "A")) })
        row_cl[na] <- max.col(-matrix(d, nrow = length(na)), ties.method = "first")
      }
    } else message("Cluster references do not match this alignment's columns: using the pooled week-0 consensus.")
  }
}
if (nzchar(REGION)) {
  r <- as.integer(strsplit(REGION, "-")[[1]]); sel <- which(!is.na(col_site) & col_site >= r[1] & col_site <= r[2])
  if (!length(sel)) stop("PLOT_REGION outside the alignment")
  keep <- min(sel):max(sel); Mq <- Mq[, keep, drop = FALSE]; ref <- ref[keep]; if (!is.null(refs_full)) refs_full <- refs_full[, keep, drop = FALSE]; col_site <- col_site[keep]; col_label <- col_label[keep]; col_phase <- col_phase[keep]; x_of <- seq_along(keep)
}
nr <- nrow(Mq); nc <- ncol(Mq)

# ---- classify every cell vs the reference -----------------------------------------------------------
isnt <- function(x) x == "A" | x == "C" | x == "G" | x == "T"
if (is.null(refs_full)) {
  refm <- matrix(ref, nr, nc, byrow = TRUE)
  cls  <- matrix(g_context_class(ref), nr, nc, byrow = TRUE)               # A3 / ctrl / NA at reference G's
} else {                                                                   # reference = consensus of each row's own week-0 cluster
  refm <- refs_full[row_cl, , drop = FALSE]
  cls  <- matrix(NA_character_, nr, nc)
  for (k in seq_len(K)) { j <- which(row_cl == k); if (length(j)) cls[j, ] <- matrix(g_context_class(refs_full[k, ]), length(j), nc, byrow = TRUE) }
}
subst <- isnt(Mq) & isnt(refm) & (Mq != refm)
del   <- Mq == "-" & refm != "-"
ins   <- isnt(Mq) & refm == "-"
nn    <- Mq == "N"
ga_a3 <- subst & refm == "G" & Mq == "A" & cls %in% "A3"
ga_ct <- subst & refm == "G" & Mq == "A" & !(cls %in% "A3")

tick <- function(mask, type) { w <- which(mask, arr.ind = TRUE); if (!nrow(w)) NULL else data.frame(row = w[, 1], x = x_of[w[, 2]], type = type, stringsAsFactors = FALSE) }
base_df <- bind_rows(
  tick(subst & Mq == "A", "A"), tick(subst & Mq == "C", "C"), tick(subst & Mq == "G", "G"), tick(subst & Mq == "T", "T"),
  tick(del, "deletion"), tick(ins, "insertion"), tick(nn, "N (ambiguous)"))
apo_df <- bind_rows(
  tick(ga_a3, "G->A, APOBEC3 context (GRD)"), tick(ga_ct, "G->A, control context (GYN/GRC)"),
  tick(subst & !(ga_a3 | ga_ct), "other substitution"), tick(del, "deletion"), tick(ins, "insertion"))

# ---- row order: timepoint, then clustering / mismatch count within timepoint ---------------------------
mis <- subst | del | ins
meta$n_subst <- rowSums(subst); meta$n_GtoA_A3 <- rowSums(ga_a3); meta$n_GtoA_ctrl <- rowSums(ga_ct)
meta$n_del <- rowSums(del); meta$n_ins <- rowSums(ins); meta$n_N <- rowSums(nn)
meta$n_diff <- rowSums(mis); meta$cluster <- row_cl
ord <- integer(0)
for (tp in sort(unique(meta$timepoint))) {
  idx <- which(meta$timepoint == tp)
  o <- if (ORDER == "cluster" && length(idx) >= 3) idx[hclust(dist(mis[idx, , drop = FALSE] * 1, method = "manhattan"), "average")$order]
       else if (ORDER == "name") idx[order(meta$name[idx])] else idx[order(meta$n_diff[idx])]
  if (K > 1) o <- o[order(meta$cluster[o])]          # group by week-0 cluster, hclust order within
  ord <- c(ord, o)
}
meta$ypos <- NA_integer_; meta$ypos[ord] <- seq_along(ord)
tp_lab <- function(t) paste0(ifelse(CFG$timepoint_unit == "weeks", "week ", "day "), t, "  (n=", sum(meta$timepoint == t), ")")
lev <- c("escape loci", sapply(sort(unique(meta$timepoint)), tp_lab))
meta$panel <- factor(sapply(meta$timepoint, tp_lab), levels = lev)
tick_panel <- function(df) { df$panel <- meta$panel[df$row]; df$y <- meta$ypos[df$row]; df$panel <- factor(df$panel, levels = lev); df }
base_df <- tick_panel(base_df); apo_df <- tick_panel(apo_df)

write_csv(meta %>% select(-ypos, -panel), file.path(out, paste0(P, "_mismatch_summary.csv")))

# ---- escape loci annotation (HXB2 numbering) ----------------------------------------------------------------
parts <- read_csv(CFG$participants_csv, show_col_types = FALSE, col_types = cols(.default = "c"))
bn <- parts$bnab[parts$participant == P]
esc <- read_escape(CFG); sites <- if (length(bn) == 1) esc_sites_for(esc, P, bn) else character(0)
is_esc <- is_escape_site(sites, col_site, col_label)
esc_x <- x_of[is_esc]
esc_df <- if (length(esc_x)) data.frame(x = esc_x, lab = col_label[is_esc]) else NULL
esc_df <- if (!is.null(esc_df)) esc_df[!duplicated(esc_df$lab), ] else NULL

# x axis: labels in HXB2 aa numbers, HXB2 env nucleotide positions, or HXB2 genome coordinates
col_nt <- ifelse(is.na(col_site), NA_real_, (col_site - 1) * 3 + col_phase)        # HXB2 env nt position (1 = A of ATG)
if (XAXIS == "aa") { coord <- col_site; off <- 0; step <- if (nzchar(REGION)) 20 else 100; xlab <- "HXB2 gp160 position (aa)"
} else { coord <- col_nt; off <- if (XAXIS == "genome") 6224 else 0; step <- if (nzchar(REGION)) 60 else 250
         xlab <- if (XAXIS == "genome") "HXB2 genome coordinate (nt; env = 6225-8795)" else "HXB2 env nucleotide position (1 = A of ATG)" }
rng <- range(coord, na.rm = TRUE) + off
brk_sites <- seq(ceiling(rng[1] / step) * step, rng[2], by = step)
bx <- sapply(brk_sites, function(v) { j <- which(coord == v - off); if (length(j)) x_of[j[1]] + 0.5 else NA })
ok <- !is.na(bx)

make_plot <- function(df, fill_vals, title, subtitle) {
  g <- ggplot()
  if (!is.null(esc_df)) g <- g + geom_rect(data = data.frame(xmin = esc_df$x, xmax = esc_df$x + 3, panel = factor(lev[-1], levels = lev)[rep(seq_along(lev[-1]), each = nrow(esc_df))][seq_len(nrow(esc_df) * (length(lev) - 1))],
                                                         ymin = -Inf, ymax = Inf), aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "gold", alpha = .35, inherit.aes = FALSE)
  g <- g + geom_tile(data = df, aes(x = x + 0.5, y = y, fill = type), width = max(1, nc / 900), height = 1) +
    scale_fill_manual(values = fill_vals, name = NULL, drop = TRUE) +
    scale_x_continuous(breaks = bx[ok], labels = brk_sites[ok], limits = c(0, nc + 1), expand = c(0, 0)) +
    facet_grid(panel ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(x = paste0(xlab, "; ticks = differences from the reference (one tick = one nucleotide)"), y = NULL, title = title, subtitle = subtitle) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(),
          panel.spacing.y = unit(2, "pt"), strip.text.y.left = element_text(angle = 0, hjust = 1), strip.background = element_blank(),
          legend.position = "bottom", panel.border = element_rect(colour = "grey60", fill = NA, linewidth = .3))
  # fixed-height top panel for the escape-locus labels (free-y panels are sized by their y range)
  g <- g + geom_blank(data = data.frame(x = 0, y = c(0, 9), panel = factor("escape loci", levels = lev)), aes(x = x, y = y), inherit.aes = FALSE)
  if (!is.null(esc_df)) g <- g + geom_text(data = transform(esc_df, panel = factor("escape loci", levels = lev), y = 4.5), aes(x = x + 1.5, y = y, label = lab),
                                           angle = 90, size = 2.8, colour = "firebrick", hjust = .5, inherit.aes = FALSE)
  g
}
if (K > 1) ref_label <- paste0("its week-0 cluster consensus (K = ", K, "; rows grouped by cluster within each timepoint)")
cap <- paste0(P, if (length(bn) == 1) paste0(" (", bn, ")") else "", ": ", nr, " sequences vs ", ref_label, "; shaded = escape/contact loci")
pal_base <- c(A = "#2ca02c", C = "#1f77b4", G = "#ff7f0e", T = "#d62728", deletion = "black", insertion = "#9467bd", `N (ambiguous)` = "grey75")
pal_apo  <- c(`G->A, APOBEC3 context (GRD)` = "#d7191c", `G->A, control context (GYN/GRC)` = "#fdae61", `other substitution` = "#4575b4",
              deletion = "black", insertion = "#9467bd")
h <- max(4, min(24, 2.2 + 0.012 * nr + 0.35 * length(unique(meta$timepoint))))
for (nm in c("bases", "apobec")) {
  g <- if (nm == "bases") make_plot(base_df, pal_base, paste0(P, ": nucleotide differences from the week-0 (cluster) consensus"), cap)
       else make_plot(apo_df, pal_apo, paste0(P, ": APOBEC3-context G->A vs other differences"), cap)
  ggsave(file.path(out, paste0(P, "_highlighter_", nm, ".png")), g, width = 13, height = h, dpi = 300)
  ggsave(file.path(out, paste0(P, "_highlighter_", nm, ".pdf")), g, width = 13, height = h)
}
cat("\nPer timepoint: mean substitutions per sequence and share that are APOBEC-context G->A\n")
print(as.data.frame(meta %>% group_by(timepoint) %>% summarise(n = n(), mean_subst = round(mean(n_subst), 1),
        mean_GtoA_A3 = round(mean(n_GtoA_A3), 2), mean_GtoA_ctrl = round(mean(n_GtoA_ctrl), 2),
        pct_A3_of_subst = round(100 * sum(n_GtoA_A3) / max(sum(n_subst), 1), 1), .groups = "drop")))
message("Wrote plots to ", out)
