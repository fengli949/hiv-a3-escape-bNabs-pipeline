# =============================================================================
# functions.R -- shared helpers
# =============================================================================
suppressPackageStartupMessages({
  library(Biostrings); library(dplyr); library(tidyr); library(ggplot2); library(readr)
})
# Bioconductor packages (S4Vectors, IRanges, BiocGenerics, ...) define functions with the same names as dplyr
# verbs (first, desc, rename, slice, count, select, ...). Depending on which package was attached last, these
# can mask dplyr's versions and break the scripts (e.g. "unable to find an inherited method for function
# 'first'"). Pin the dplyr/tidyr versions in the global environment so that load order never matters.
.pin_dplyr <- function() {
  verbs <- c("first", "last", "nth", "desc", "rename", "slice", "count", "select", "filter", "mutate", "summarise", "summarize",
             "arrange", "group_by", "ungroup", "left_join", "right_join", "inner_join", "full_join", "bind_rows", "bind_cols",
             "distinct", "across", "case_when", "if_else", "n", "recode", "pull", "tibble", "everything", "any_of", "starts_with")
  ex <- getNamespaceExports("dplyr")
  for (f in verbs) if (f %in% ex) assign(f, getExportedValue("dplyr", f), envir = globalenv())
  for (f in c("pivot_longer", "pivot_wider", "complete", "nesting")) assign(f, getExportedValue("tidyr", f), envir = globalenv())
}
.pin_dplyr()
NT <- c("A", "C", "G", "T")
theme_set(theme_bw(base_size = 11))

dir_create <- function(...) { d <- file.path(...); dir.create(d, showWarnings = FALSE, recursive = TRUE); d }

# ---- I/O --------------------------------------------------------------------
read_alignment_matrix <- function(fasta) {
  x <- readDNAStringSet(fasta)
  if (length(unique(width(x))) != 1) stop("Sequences in ", fasta, " are not all the same length: need an alignment.")
  m <- do.call(rbind, strsplit(toupper(as.character(x)), ""))
  rownames(m) <- names(x)
  m[m == "U"] <- "T"
  m[!(m %in% c(NT, "-"))] <- "N"          # any IUPAC ambiguity / '.' / '?' -> N
  m
}

parse_headers <- function(nm, fields, sep) {
  sp <- strsplit(nm, sep, fixed = TRUE)
  bad <- lengths(sp) < length(fields)
  if (any(bad)) stop("Headers not in '", paste(fields, collapse = sep), "' format, e.g.: ", nm[which(bad)[1]])
  df <- as.data.frame(do.call(rbind, lapply(sp, `[`, seq_along(fields))), stringsAsFactors = FALSE)
  names(df) <- fields
  df$timepoint <- suppressWarnings(as.numeric(df$timepoint))
  if (anyNA(df$timepoint)) stop("Non-numeric timepoint in headers, e.g.: ", nm[which(is.na(df$timepoint))[1]])
  df$name <- nm
  df
}

# participant/timepoint for each sequence: metadata CSV if present, else FASTA headers
get_meta <- function(nm, CFG) {
  if (!is.null(CFG$metadata_csv) && file.exists(CFG$metadata_csv)) {
    md <- read_csv(CFG$metadata_csv, show_col_types = FALSE, col_types = cols(.default = "c"),
                   col_select = any_of(c("name", "accession", "participant", "timepoint")))   # skips origin_sequence etc.
    if (!all(c("name", "participant", "timepoint") %in% names(md))) stop("metadata_csv needs columns name,participant,timepoint")
    i <- match(nm, md$name)
    if (anyNA(i)) {   # fall back to an accession embedded in the sequence name (e.g. PX290969.1_clone3, PX290969)
      acc <- sub(".*?([A-Z]{1,2}[0-9]{5,8}).*", "\\1", nm, perl = TRUE)
      key <- if ("accession" %in% names(md)) md$accession else sub("\\.[0-9]+$", "", md$name)
      j <- match(acc, key); i[is.na(i)] <- j[is.na(i)]
    }
    if (anyNA(i)) stop(sum(is.na(i)), " sequence names are missing from metadata_csv, e.g.: ", nm[which(is.na(i))[1]])
    df <- data.frame(participant = md$participant[i], timepoint = suppressWarnings(as.numeric(md$timepoint[i])),
                     name = nm, stringsAsFactors = FALSE)
    df$seq_id <- nm
    if (anyNA(df$timepoint)) stop("Non-numeric/missing timepoint in metadata_csv, e.g. for ", nm[which(is.na(df$timepoint))[1]])
    df
  } else {
    d <- parse_headers(nm, CFG$header_fields, CFG$header_sep)
    if (!"seq_id" %in% names(d)) d$seq_id <- nm
    d
  }
}

# ---- alignment utilities ----------------------------------------------------
consensus_nt <- function(M) {
  syms <- c("A", "C", "G", "T", "-")
  cnt <- sapply(syms, function(s) colSums(M == s))
  if (is.null(dim(cnt))) cnt <- matrix(cnt, nrow = 1)
  syms[max.col(cnt, ties.method = "first")]
}

codon_matrix <- function(M) {
  nc <- ncol(M) / 3
  stopifnot(nc == round(nc))
  cod <- matrix(NA_character_, nrow(M), nc, dimnames = list(rownames(M), NULL))
  for (i in seq_len(nc)) cod[, i] <- paste0(M[, 3 * i - 2], M[, 3 * i - 1], M[, 3 * i])
  cod
}

codon_to_aa <- function(cod) {
  aa <- unname(GENETIC_CODE[as.vector(cod)])
  aa[as.vector(cod) == "---"] <- "-"
  aa[is.na(aa)] <- "X"                      # partial gap / ambiguous codon
  matrix(aa, nrow(cod), ncol(cod), dimnames = dimnames(cod))
}

# Label alignment columns from their HXB2 site (NA where HXB2 has a gap): HXB2 columns get their
# number; insertion columns relative to HXB2 get "<previous HXB2 site>_ins<k>" (the paper's "459+").
label_columns <- function(site) {
  last <- cummax(ifelse(is.na(site), 0L, as.integer(site)))
  ins_n <- ave(as.integer(is.na(site)), last, FUN = cumsum)
  ifelse(is.na(site), paste0(last, "_ins", ins_n), as.character(site))
}
# HXB2 numbering for each codon column of an alignment (from the HXB2 amino-acid row)
hxb2_numbering <- function(hxb2_aa) {
  site <- ifelse(hxb2_aa != "-", cumsum(hxb2_aa != "-"), NA_integer_)
  data.frame(codon = seq_along(hxb2_aa), hxb2_site = site, label = label_columns(site),
             hxb2_aa = hxb2_aa, stringsAsFactors = FALSE)
}

# Context of every G in a reference: "A3" = GRD (R = A/G, D = A/G/T), the
# APOBEC3G/F target context used by HYPERmut; "ctrl" = GYN or GRC (control).
g_context_class <- function(ref) {
  out <- rep(NA_character_, length(ref))
  keep <- which(ref %in% NT); u <- ref[keep]; L <- length(u)
  g <- which(u == "G" & seq_len(L) <= L - 2)
  n1 <- u[g + 1]; n2 <- u[g + 2]
  a3 <- n1 %in% c("A", "G") & n2 %in% c("A", "G", "T")
  out[keep[g]] <- ifelse(a3, "A3", "ctrl")
  out
}

# ---- HYPERmut2-style test (Rose & Korber 2000) -------------------------------
# For each query row of the aligned nt matrix M, compare the fraction of
# reference G's that are A in the query, between APOBEC (GRD) and control
# (GYN/GRC) contexts, with a Fisher exact test.
hypermut2 <- function(M, ref, alternative = "greater") {
  cls <- g_context_class(ref); gc <- which(!is.na(cls)); is_a3 <- cls[gc] == "A3"
  Q <- M[, gc, drop = FALSE]
  valid <- Q == "A" | Q == "C" | Q == "G" | Q == "T"
  mut <- Q == "A"
  a  <- rowSums(mut[, is_a3, drop = FALSE]);  pa <- rowSums(valid[, is_a3, drop = FALSE])
  b  <- rowSums(mut[, !is_a3, drop = FALSE]); pb <- rowSums(valid[, !is_a3, drop = FALSE])
  p <- vapply(seq_len(nrow(M)), function(i) {
    if (a[i] == 0 || pa[i] == 0 || pb[i] == 0) return(1)
    fisher.test(matrix(c(a[i], pa[i] - a[i], b[i], pb[i] - b[i]), 2, byrow = TRUE),
                alternative = alternative)$p.value
  }, numeric(1))
  data.frame(name = rownames(M),
             ga_a3 = a, pot_a3 = pa, ga_ctrl = b, pot_ctrl = pb,
             rate_a3 = ifelse(pa > 0, a / pa, NA), rate_ctrl = ifelse(pb > 0, b / pb, NA),
             rate_ratio = ifelse(pa > 0 & pb > 0 & b > 0, (a / pa) / (b / pb), NA),
             hm_p = p, stringsAsFactors = FALSE, row.names = NULL)
}

# ---- site-level opportunity table (what single-nt changes are possible?) -----
# rates: NULL or a 4x4 matrix (rows = from, cols = to) of relative mutation rates
codon_opportunity <- function(refcod, ref, rates = NULL) {
  cls <- g_context_class(ref)
  w <- function(from, to) if (is.null(rates)) 1 else rates[from, to]
  out <- vector("list", length(refcod))
  for (k in seq_along(refcod)) {
    rc <- refcod[k]
    if (!grepl("^[ACGT]{3}$", rc)) next
    rcs <- strsplit(rc, "")[[1]]; raa <- GENETIC_CODE[[rc]]
    n_ns <- 0; n_a3 <- 0; n_ct <- 0
    for (j in 1:3) for (alt in setdiff(NT, rcs[j])) {
      nc <- rcs; nc[j] <- alt; aa <- GENETIC_CODE[[paste(nc, collapse = "")]]
      if (aa == "*" || aa == raa) next
      ww <- w(rcs[j], alt)
      n_ns <- n_ns + ww
      if (rcs[j] == "G" && alt == "A") {
        if (identical(cls[3 * k - 3 + j], "A3")) n_a3 <- n_a3 + ww else n_ct <- n_ct + ww
      }
    }
    out[[k]] <- data.frame(codon = k, opp_nonsyn = n_ns, opp_ga_a3 = n_a3, opp_ga_ctrl = n_ct)
  }
  bind_rows(out)
}

read_rates <- function(CFG) {
  f <- CFG$mutation_rates_csv
  if (is.null(f) || !file.exists(f)) return(NULL)
  r <- read_csv(f, show_col_types = FALSE)
  if (!all(c("from", "to", "rate") %in% names(r))) stop("mutation_rates_csv needs columns from,to,rate")
  m <- matrix(NA_real_, 4, 4, dimnames = list(NT, NT))
  for (i in seq_len(nrow(r))) m[r$from[i], r$to[i]] <- r$rate[i]
  if (anyNA(m[row(m) != col(m)])) stop("mutation_rates_csv must give all 12 substitution rates")
  m
}

# ---- timepoint label for LASSIE (letters + digits, no '.') -------------------
tp_label <- function(tp, unit = "days") {
  pre <- if (unit == "weeks") "w" else "d"
  paste0(pre, ifelse(tp < 0, "m", ""), formatC(round(abs(tp)), width = 4, flag = "0"))
}

baseline_tp <- function(meta, CFG) {
  b <- tapply(meta$timepoint, meta$participant, min); b <- setNames(as.numeric(b), names(b))
  if (!is.null(CFG$baseline_timepoint)) for (p in names(CFG$baseline_timepoint)) b[p] <- CFG$baseline_timepoint[[p]]
  b
}

# Returns a list, one element per participant: list(M = query nt matrix, hxb2 = HXB2 nt row,
# ref_row = baseline-consensus reference row (or NULL), numbering = HXB2 numbering of each
# codon column, meta, file). Alignments are trimmed to the span of the reference row (the
# baseline consensus; or HXB2 if there is none). HXB2 numbering is computed on the FULL
# HXB2 row before trimming, so it stays correct whatever the reference is.
load_inputs <- function(CFG) {
  files <- Sys.glob(CFG$input_alignments)
  if (!length(files)) stop("No alignment files match: ", CFG$input_alignments)
  AL <- list(); rn <- CFG$reference_name
  for (f in files) {
    M <- read_alignment_matrix(f)
    if (ncol(M) %% 3 != 0) stop(basename(f), ": alignment length (", ncol(M), ") is not a multiple of 3; it must be a codon alignment.")
    hx <- which(rownames(M) == CFG$hxb2_name)
    if (length(hx) != 1) stop(basename(f), ": need exactly one row named '", CFG$hxb2_name, "' (used for HXB2 numbering).")
    ri <- if (!is.null(rn)) which(rownames(M) == rn) else integer(0)
    if (length(ri) > 1) stop(basename(f), ": more than one row named '", rn, "'.")
    hxb2 <- M[hx, ]; ref_row <- if (length(ri) == 1) M[ri, ] else NULL
    if (is.null(ref_row) && !is.null(rn)) message(basename(f), ": no '", rn, "' row; using the HXB2 span and a consensus of the baseline sequences.")
    Mq <- M[-c(hx, ri), , drop = FALSE]
    anchor <- if (!is.null(ref_row)) ref_row else hxb2
    span <- range(which(anchor != "-"))
    if ((span[1] - 1) %% 3 != 0) stop(basename(f), ": reference starts at column ", span[1], "; alignment is not in frame.")
    if ((span[2]) %% 3 != 0) stop(basename(f), ": reference ends at column ", span[2], "; not a whole number of codons.")
    cols <- span[1]:span[2]
    hx_aa_full <- codon_to_aa(matrix(codon_matrix(matrix(hxb2, nrow = 1))[1, ], nrow = 1))[1, ]
    numb <- hxb2_numbering(hx_aa_full)
    cod_idx <- ((span[1] - 1) / 3 + 1):(span[2] / 3)
    numbering <- numb[cod_idx, ]; numbering$codon <- seq_along(cod_idx)
    Mq <- Mq[, cols, drop = FALSE]
    meta <- get_meta(rownames(Mq), CFG)
    for (p in unique(meta$participant)) {
      if (p %in% names(AL)) stop("Participant ", p, " occurs in more than one alignment file.")
      rows <- which(meta$participant == p)
      AL[[p]] <- list(M = Mq[rows, , drop = FALSE], hxb2 = hxb2[cols], ref_row = if (!is.null(ref_row)) ref_row[cols] else NULL,
                      numbering = numbering, meta = meta[rows, , drop = FALSE], file = f)
    }
  }
  if (!is.null(CFG$max_timepoint)) AL <- lapply(AL, function(a) {
    k <- a$meta$timepoint <= CFG$max_timepoint
    a$M <- a$M[k, , drop = FALSE]; a$meta <- a$meta[k, , drop = FALSE]; a })
  AL
}

# bNAb-specific escape/contact loci for one participant
read_escape <- function(CFG) {
  e <- read_csv(CFG$escape_sites_csv, show_col_types = FALSE, col_types = cols(.default = "c"))
  if (!"participant" %in% names(e)) e$participant <- NA_character_
  e
}
esc_sites_for <- function(esc, p, bnab) {
  e <- esc[esc$bnab == bnab & (is.na(esc$participant) | esc$participant == "" | esc$participant == p), ]
  unique(as.character(e$site))
}
is_escape_site <- function(sites, hxb2_site, label) (as.character(hxb2_site) %in% sites) | (label %in% sites)
