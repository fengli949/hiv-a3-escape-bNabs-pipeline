#!/usr/bin/env Rscript
# =============================================================================
# 00b_make_alignments.R
# Builds the per-participant CODON alignments that 01_qc_align.R reads
# (data/alignments/<participant>.fasta, each with a row named HXB2).
#
# Method (same idea as the paper's "translate, align, back-translate" workflow):
#   1. take each sequence's coding frame from the GenBank CDS annotation
#      (cds_location / cds_codon_start in genbank_metadata_full.csv), else infer the
#      frame/strand with the fewest stop codons;
#   2. translate, add the HXB2 env protein, align the PROTEINS
#        engine "mafft"    : MAFFT (--auto), if installed (recommended; fast)
#        engine "star"     : pure R (Biostrings + pwalign, which new Biostrings needs for pairwise alignment): builds the participant's week-0
#                            consensus protein, aligns every sequence to it pairwise (insertions are
#                            left-justified in shared slots). Used automatically if MAFFT is absent.
#        engine "decipher" : DECIPHER::AlignTranslation (BiocManager::install("DECIPHER"); untested here)
#   3. thread each sequence's original codons back through the protein alignment.
# REFERENCE: with ALIGN_REFERENCE=baseline_consensus (default) a row named CFG$reference_name
# (BASELINE_CONSENSUS) is added = the participant's baseline (earliest timepoint, week 0) consensus,
# built per alignment column from the baseline sequences (majority amino acid, most common codon for it;
# columns where >50% of baseline sequences have a gap are gaps; anything outside the HXB2 env span
# is dropped). Columns where it is a gap are
# insertions relative to the participant's own baseline virus. An HXB2 row is ALWAYS kept, only so
# that columns can be given HXB2 numbers (your escape sites are in HXB2 coordinates).
# Sequences with premature stops / frameshifts are NOT removed here (done in 01).
# Inputs (data/): genbank_env_sequences_unaligned.fasta, sequence_metadata.csv
#   (columns name, participant), optional genbank_metadata_full.csv, hxb2_env_nt.fasta
#   (downloaded from NCBI K03455.1:6225..8795 if absent).
# Outputs: data/alignments/<participant>.fasta, data/alignments/alignment_report.csv
# Alignments in hypervariable loops (V1/V2, V4, V5) deserve a visual check (e.g. AliView),
# as the paper did by hand-editing its MUSCLE alignments.
# =============================================================================
source("config.R"); source("functions.R")
if (is.null(CFG$reference_name)) {
  warning("config.R has no 'reference_name' (outdated config.R?). Using 'BASELINE_CONSENSUS'. ",
          "Replace the WHOLE pipeline folder (except data/) with the latest zip so that all scripts match.", call. = FALSE)
  CFG$reference_name <- "BASELINE_CONSENSUS"
}
if (!all(vapply(c("label_columns", "hxb2_numbering", "baseline_tp", "get_meta"), exists, TRUE)))
  stop("functions.R is outdated. Replace the WHOLE pipeline folder (except data/) with the latest zip.")

AC <- list(
  fasta     = Sys.getenv("UNALIGNED_FASTA", file.path(DATA_DIR, "genbank_env_sequences_unaligned.fasta")),
  metadata  = file.path(DATA_DIR, "sequence_metadata.csv"),
  full_meta = file.path(DATA_DIR, "genbank_metadata_full.csv"),
  hxb2      = file.path(DATA_DIR, "hxb2_env_nt.fasta"),
  out_dir   = file.path(DATA_DIR, "alignments"),
  engine    = Sys.getenv("ALIGN_ENGINE", "auto"),               # auto | mafft | decipher
  threads   = as.integer(Sys.getenv("ALIGN_THREADS", "4")),
  check_hxb2 = Sys.getenv("CHECK_HXB2", "TRUE") == "TRUE",
  only      = Sys.getenv("ALIGN_PARTICIPANTS", ""),            # e.g. "1HC3,2E3" to run a subset
  # reference the alignment is anchored on: "baseline_consensus" (week-0 consensus; default) or "hxb2"
  reference = Sys.getenv("ALIGN_REFERENCE", "baseline_consensus"),
  ref_name  = CFG$reference_name
)
dir.create(AC$out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------- HXB2 env ----
get_hxb2 <- function() {
  if (!file.exists(AC$hxb2)) {
    key <- Sys.getenv("NCBI_API_KEY", ""); em <- Sys.getenv("NCBI_EMAIL", "")
    url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=K03455.1&rettype=fasta&retmode=text",
                  "&seq_start=6225&seq_stop=8795&tool=hiv_a3_pipeline",
                  if (nzchar(key)) paste0("&api_key=", key), if (nzchar(em)) paste0("&email=", em))
    message("Downloading HXB2 env (K03455.1:6225..8795) ...")
    download.file(url, AC$hxb2, quiet = TRUE, mode = "wb")
  }
  h <- as.character(readDNAStringSet(AC$hxb2)[[1]])
  if (AC$check_hxb2) {
    aa <- as.character(translate(DNAString(h), if.fuzzy.codon = "X"))
    ok <- nchar(h) == 2571 && startsWith(aa, "MRVKEKYQHLWRWGWRWGTM") && !grepl("\\*", sub("\\*$", "", aa))
    if (!ok) stop("HXB2 env sequence failed sanity checks (expected 2571 nt, 856 aa + stop, starting MRVKEKYQHLWRWGWRWGTM). Check ", AC$hxb2)
  }
  h
}

# ------------------------------------------------------- coding-frame choice ----
tr1 <- function(s) as.character(suppressWarnings(translate(DNAString(s), if.fuzzy.codon = "X")))
pick_cds <- function(s, cds_loc = NA, codon_start = NA) {
  if (!is.na(cds_loc) && grepl("^[<>]?[0-9]+\\.\\.[<>]?[0-9]+$", cds_loc)) {
    ab <- as.integer(strsplit(gsub("[<>]", "", cds_loc), "\\.\\.")[[1]])
    x <- substr(s, ab[1], ab[2]); cs <- suppressWarnings(as.integer(codon_start)); if (!is.na(cs) && cs > 1) x <- substr(x, cs, nchar(x))
    return(list(nt = substr(x, 1, nchar(x) %/% 3 * 3), how = "cds_annotation"))
  }
  best <- NULL
  for (strand in c("+", "-")) {
    x <- if (strand == "+") s else as.character(reverseComplement(DNAString(s)))
    for (f in 1:3) {
      y <- substr(x, f, nchar(x)); y <- substr(y, 1, nchar(y) %/% 3 * 3)
      aa <- tr1(y); ns <- nchar(gsub("[^*]", "", sub("\\*$", "", aa)))
      cand <- list(nt = y, stops = ns, len = nchar(y), how = paste0("inferred_frame", f, strand))
      if (is.null(best) || cand$stops < best$stops || (cand$stops == best$stops && cand$len > best$len)) best <- cand
    }
  }
  best[c("nt", "how")]
}

# --------------------------------------------------------- protein alignment ----
mafft_bin <- Sys.getenv("MAFFT_PATH", unname(Sys.which("mafft")))       # MAFFT_PATH=C:/path/to/mafft.bat if not on PATH
engine <- AC$engine
if (engine == "auto") engine <- if (nzchar(mafft_bin)) "mafft" else "star"
message("Alignment engine: ", engine)
if (engine == "mafft" && !nzchar(mafft_bin)) stop("mafft not found. Install MAFFT, set MAFFT_PATH, or use ALIGN_ENGINE=star (no installation needed).")
# pairwise aligner for the "star" engine: pairwiseAlignment() moved from Biostrings to the pwalign package
# (defunct in Biostrings >= 2.77.1). Use pwalign if installed, else Biostrings if it is older than 2.77.1.
PW_PKG <- if (requireNamespace("pwalign", quietly = TRUE)) "pwalign" else
          if (utils::packageVersion("Biostrings") < "2.77.1") "Biostrings" else NA_character_
if (engine == "star") {
  if (is.na(PW_PKG)) stop('The "star" aligner needs the pwalign package (your Biostrings >= 2.77.1 no longer contains pairwiseAlignment).\n',
                          '  Install it once with:  BiocManager::install("pwalign")   (or install MAFFT / use ALIGN_ENGINE=mafft)')
  message("Pairwise aligner: ", PW_PKG)
}
pw_get <- function(f) getExportedValue(PW_PKG, f)
if (engine == "decipher" && !requireNamespace("DECIPHER", quietly = TRUE)) stop('Install DECIPHER: BiocManager::install("DECIPHER")')

n_internal_stops <- function(cv) sum(unname(GENETIC_CODE[cv[-length(cv)]]) == "*", na.rm = TRUE)
mafft_run <- function(args, outf) {
  st <- system2(mafft_bin, args, stdout = outf, stderr = FALSE)
  if (st != 0 || !file.exists(outf) || file.size(outf) == 0) stop("mafft failed: mafft ", paste(args, collapse = " "))
  outf
}

# cod_list: named list of codon vectors; returns named character vector of aligned nt (HXB2 first)
align_codons <- function(cod_list, hx_cod, base_in_list = NULL) {
  all_cod <- c(list(HXB2 = hx_cod), cod_list)
  if (engine == "star") {
    return(align_star(cod_list, hx_cod, base_names = base_in_list, ref_mode = AC$reference))
  }
  if (engine == "mafft") {
    # stops and ambiguous codons -> X for alignment only; original codons are threaded back afterwards
    aa <- vapply(all_cod, function(cv) { a <- unname(GENETIC_CODE[cv]); a[is.na(a)] <- "X"; a[a == "*"] <- "X"; paste(a, collapse = "") }, "")
    nst <- vapply(all_cod, n_internal_stops, 0); nst["HXB2"] <- 0
    bb <- names(all_cod)[nst == 0]; defective <- names(all_cod)[nst > 0]
    if (length(bb) < 3) { bb <- names(all_cod); defective <- character(0) }
    # 1) align HXB2 + intact sequences first; 2) then ADD the sequences with premature stops, so that
    #    frameshifted/hypermutated junk cannot distort the alignment of the intact majority. Any junk
    #    columns this creates are pruned in 01_qc_align.R (columns empty in all QC-passing sequences).
    f1 <- tempfile(fileext = ".fa"); o1 <- tempfile(fileext = ".fa")
    writeXStringSet(AAStringSet(aa[bb]), f1)
    mafft_run(c("--auto", "--thread", AC$threads, "--quiet", shQuote(f1)), o1)
    if (length(defective)) {
      f2 <- tempfile(fileext = ".fa"); o2 <- tempfile(fileext = ".fa")
      writeXStringSet(AAStringSet(aa[defective]), f2)
      mafft_run(c("--auto", "--thread", AC$threads, "--quiet", "--add", shQuote(f2), shQuote(o1)), o2)
      o1 <- o2
    }
    al <- as.character(readAAStringSet(o1))[names(all_cod)]
    vapply(names(all_cod), function(n) {
      ch <- strsplit(al[[n]], "")[[1]]; res <- ch != "-"
      if (sum(res) != length(all_cod[[n]])) stop("back-translation mismatch for ", n, " (residues in alignment: ", sum(res), ", codons: ", length(all_cod[[n]]), ")")
      v <- rep("---", length(ch)); v[res] <- all_cod[[n]]; paste(v, collapse = "") }, "")
  } else {
    # DECIPHER aligns everything together (no keep-length add): premature-stop sequences may add extra columns
    dna <- DNAStringSet(vapply(all_cod, paste, "", collapse = ""))
    aln <- DECIPHER::AlignTranslation(dna, type = "DNAStringSet", verbose = FALSE)
    as.character(aln)[names(all_cod)]
  }
}


# ------------------------------------------------------------ "star" engine (pure R) ----
STAR_GAPOPEN <- 12; STAR_GAPEXT <- 1
# global pairwise alignment of a query protein (aa vector) to a reference protein (AAString);
# returns for each reference position the query index (or NA) and, for each slot k (= after
# reference position k; 0 = before the first), the query indices inserted there
map_to_ref <- function(q, ref_str, L) {
  aln <- pw_get("pairwiseAlignment")(AAString(paste(q, collapse = "")), ref_str, type = "global", substitutionMatrix = "BLOSUM62",
                                     gapOpening = STAR_GAPOPEN, gapExtension = STAR_GAPEXT)
  pa <- strsplit(as.character(pw_get("alignedPattern")(aln)), "")[[1]]; sa <- strsplit(as.character(pw_get("alignedSubject")(aln)), "")[[1]]
  r <- cumsum(sa != "-"); qi <- cumsum(pa != "-")
  pos <- rep(NA_integer_, L); m <- pa != "-" & sa != "-"; pos[r[m]] <- qi[m]
  ic <- pa != "-" & sa == "-"
  list(pos = pos, ins = split(qi[ic], factor(r[ic], levels = 0:L)))
}
to_aa_vec <- function(cv) { a <- unname(GENETIC_CODE[cv]); a[is.na(a)] <- "X"; a[a == "*"] <- "X"; a }

# consensus protein of the baseline sequences, built in the coordinates of the HXB2 protein:
# residue = majority amino acid; position dropped if >50% of baseline sequences lack it;
# an insertion (relative to HXB2) is added if the modal insertion string is present in >50%
build_consensus_aa <- function(aa_base, hx_aa) {
  L <- length(hx_aa); hx_str <- AAString(paste(hx_aa, collapse = ""))
  maps <- lapply(aa_base, function(a) map_to_ref(a, hx_str, L)); nb <- length(maps); out <- character(0)
  for (k in 1:L) {
    res <- vapply(seq_len(nb), function(i) { j <- maps[[i]]$pos[k]; if (is.na(j)) NA_character_ else aa_base[[i]][j] }, "")
    if (mean(!is.na(res)) > 0.5) { r <- res[!is.na(res) & res != "X"]; out <- c(out, if (length(r)) names(sort(table(r), decreasing = TRUE))[1] else "X") }
    if (k < L) {                                                   # insertion slot after position k (flank slots 0 and L ignored)
      st <- vapply(seq_len(nb), function(i) paste(aa_base[[i]][maps[[i]]$ins[[as.character(k)]]], collapse = ""), "")
      tb <- sort(table(st), decreasing = TRUE)
      if (names(tb)[1] != "" && tb[[1]] / nb > 0.5) out <- c(out, strsplit(names(tb)[1], "")[[1]])
    }
  }
  out
}

# all sequences + HXB2 aligned to a reference protein; returns named vector of aligned codon strings
align_star <- function(cod_list, hx_cod, base_names, ref_mode) {
  aa_list <- lapply(cod_list, to_aa_vec); hx_aa <- to_aa_vec(hx_cod)
  ref_aa <- if (ref_mode == "baseline_consensus") build_consensus_aa(aa_list[base_names], hx_aa) else hx_aa
  L <- length(ref_aa); ref_str <- AAString(paste(ref_aa, collapse = ""))
  all_cod <- c(list(HXB2 = hx_cod), cod_list); all_aa <- c(list(HXB2 = hx_aa), aa_list)
  maps <- lapply(all_aa, map_to_ref, ref_str = ref_str, L = L)
  # slot widths = longest insertion over all sequences (flank slots 0 and L are dropped = trimmed)
  W <- rep(0L, L); for (mp in maps) { ln <- lengths(mp$ins)[as.character(1:(L - 1))]; W[1:(L - 1)] <- pmax(W[1:(L - 1)], as.integer(ln)) }
  col_pos <- 1 + (0:(L - 1)) + c(0L, cumsum(W))[1:L]                 # column index of reference position r
  slot_start <- col_pos + 1L                                          # first column of slot r (insertions after position r)
  ncols <- col_pos[L] + 0L
  vapply(names(all_cod), function(n) {
    v <- rep("---", ncols); cod <- all_cod[[n]]; mp <- maps[[n]]
    ok <- !is.na(mp$pos); v[col_pos[ok]] <- cod[mp$pos[ok]]
    for (k in which(W[1:(L - 1)] > 0)) { ii <- mp$ins[[as.character(k)]]; if (length(ii)) v[slot_start[k] + seq_along(ii) - 1L] <- cod[ii] }
    paste(v, collapse = "")
  }, "")
}

# ------------------------------------------------- baseline consensus (codons) ----
make_consensus <- function(cm) {      # cm: character matrix, rows = baseline sequences, cols = codon columns
  vapply(seq_len(ncol(cm)), function(j) {
    col <- cm[, j]; gap <- col == "---"
    if (mean(gap) > 0.5) return("---")
    cc <- col[!gap]; aa <- unname(GENETIC_CODE[cc]); ok <- !is.na(aa)
    if (!any(ok)) return("---")                                    # only ambiguous codons
    cc <- cc[ok]; aa <- aa[ok]
    top <- names(sort(table(aa), decreasing = TRUE))[1]            # majority amino acid
    names(sort(table(cc[aa == top]), decreasing = TRUE))[1]        # its most common codon
  }, "")
}

# ---------------------------------------------------------------------- main ----
hx_nt <- get_hxb2()
md_t <- read_csv(AC$metadata, show_col_types = FALSE, col_types = cols(.default = "c"), col_select = any_of(c("participant", "timepoint")))
bl <- baseline_tp(transform(md_t, timepoint = as.numeric(timepoint)), CFG)      # earliest timepoint (week 0) per participant
hx_cod <- substring(hx_nt, seq(1, nchar(hx_nt), 3), seq(3, nchar(hx_nt), 3))
seqs <- as.character(readDNAStringSet(AC$fasta))
md <- read_csv(AC$metadata, show_col_types = FALSE, col_types = cols(.default = "c"),
               col_select = any_of(c("name", "accession", "participant", "timepoint")))
if (file.exists(AC$full_meta)) {
  fm <- read_csv(AC$full_meta, show_col_types = FALSE, col_types = cols(.default = "c"),
                 col_select = any_of(c("name", "cds_location", "cds_codon_start")))
  md <- left_join(md, fm, by = "name")
}
for (n in c("cds_location", "cds_codon_start")) if (!n %in% names(md)) md[[n]] <- NA_character_
miss <- setdiff(md$name, names(seqs)); if (length(miss)) stop(length(miss), " metadata names not in the FASTA, e.g. ", miss[1])
parts <- unique(md$participant)
if (nzchar(AC$only)) parts <- intersect(parts, strsplit(AC$only, ",")[[1]])

report <- list(); cons_store <- list()
for (p in parts) {
  m <- md[md$participant == p, ]
  message("== ", p, ": ", nrow(m), " sequences")
  cds <- lapply(seq_len(nrow(m)), function(i) pick_cds(seqs[[m$name[i]]], m$cds_location[i], m$cds_codon_start[i]))
  names(cds) <- m$name
  cod <- lapply(cds, function(z) substring(z$nt, seq(1, nchar(z$nt), 3), seq(3, nchar(z$nt), 3)))
  cod <- cod[lengths(cod) > 0]
  base_in <- intersect(m$name[as.numeric(m$timepoint) == bl[[p]]], names(cod))
  aln <- align_codons(cod, hx_cod, base_in)
  ref_len <- NA; n_base <- NA
  if (AC$reference == "baseline_consensus") {
    base_names <- intersect(m$name[as.numeric(m$timepoint) == bl[[p]]], names(aln))
    if (!length(base_names)) stop("No baseline sequences for ", p)
    cm <- do.call(rbind, lapply(aln[base_names], function(z) substring(z, seq(1, nchar(z), 3), seq(3, nchar(z), 3))))
    cons <- make_consensus(cm)
    hxc <- which(substring(aln[["HXB2"]], seq(1, nchar(aln[["HXB2"]]), 3), seq(3, nchar(aln[["HXB2"]]), 3)) != "---")
    cons[seq_along(cons) < min(hxc) | seq_along(cons) > max(hxc)] <- "---"     # drop any flank outside the HXB2 env span
    if (any(unname(GENETIC_CODE[cons[cons != "---"]]) == "*" & seq_along(cons[cons != "---"]) < sum(cons != "---")))
      warning(p, ": baseline consensus contains an internal stop codon; check the baseline sequences/alignment.")
    aln <- c(setNames(paste(cons, collapse = ""), AC$ref_name), aln)
    ref_len <- sum(cons != "---"); n_base <- length(base_names)
    ccod <- cons[cons != "---"]; caa <- unname(GENETIC_CODE[ccod]); caa[is.na(caa)] <- "X"
    cons_store[[p]] <- list(nt = paste(ccod, collapse = ""), aa = paste(caa, collapse = ""), n_base = n_base, tp = bl[[p]], len = ref_len)
  }
  ordr <- c(if (AC$reference == "baseline_consensus") AC$ref_name, "HXB2", m$name[m$name %in% names(aln)])
  outf <- file.path(AC$out_dir, paste0(p, ".fasta"))
  writeXStringSet(DNAStringSet(aln[ordr]), outf)
  hdr <- names(readDNAStringSet(outf))
  if (AC$reference == "baseline_consensus" && !(AC$ref_name %in% hdr)) stop("The week-0 consensus row is missing from ", outf)
  message("  wrote ", basename(outf), ": first records = ", paste(head(hdr, 3), collapse = ", "), " ... (", length(hdr), " records)")
  aa_stops <- vapply(cod, function(cv) sum(unname(GENETIC_CODE[cv[-length(cv)]]) == "*", na.rm = TRUE), 0)
  report[[p]] <- data.frame(participant = p, n_seq = length(cod), n_baseline_seq = n_base, ref_len_codons = ref_len,
                            engine = engine, aln_width_nt = nchar(aln[[1]]),
                            frame_from_annotation = sum(vapply(cds, `[[`, "", "how") == "cds_annotation"),
                            frame_inferred = sum(vapply(cds, `[[`, "", "how") != "cds_annotation"),
                            n_with_internal_stop = sum(aa_stops > 0), median_len_codons = median(lengths(cod)))
}
rep <- bind_rows(report); write_csv(rep, file.path(AC$out_dir, "alignment_report.csv")); print(as.data.frame(rep))
if (length(cons_store)) {     # the week-0 consensus as stand-alone FASTA files (ungapped nucleotide ORF and protein)
  cdir <- file.path(AC$out_dir, "consensus"); dir.create(cdir, showWarnings = FALSE)
  hdr <- vapply(names(cons_store), function(p) with(cons_store[[p]], sprintf("%s_week0_consensus baseline_timepoint=%s n_baseline_seqs=%d length_codons=%d", p, tp, n_base, len)), "")
  nt <- DNAStringSet(vapply(cons_store, `[[`, "", "nt")); names(nt) <- hdr
  aa <- AAStringSet(vapply(cons_store, `[[`, "", "aa")); names(aa) <- hdr
  writeXStringSet(nt, file.path(cdir, "week0_consensus_all_participants_nt.fasta")); writeXStringSet(aa, file.path(cdir, "week0_consensus_all_participants_aa.fasta"))
  for (p in names(cons_store)) {
    writeXStringSet(nt[names(cons_store) == p], file.path(cdir, paste0(p, "_week0_consensus_nt.fasta")))
    writeXStringSet(aa[names(cons_store) == p], file.path(cdir, paste0(p, "_week0_consensus_aa.fasta")))
  }
  message("Week-0 consensus sequences saved in ", cdir)
}
message("Wrote ", nrow(rep), " alignments to ", AC$out_dir, ". Next: source('run_all.R')")
