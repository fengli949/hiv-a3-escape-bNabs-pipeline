#!/usr/bin/env Rscript
# =============================================================================
# 00_fetch_genbank_metadata.R
# Downloads GenBank records for a block of accessions (default: PX290569-PX297297,
# the Romero et al. 2026 env sequences) from NCBI E-utilities and extracts ALL
# metadata into a table:
#   * every "Key :: Value" pair in the structured COMMENT (e.g. Patient cohort ::
#     MCA-885, Patient code :: 1HC3) and in /note qualifiers,
#   * every /qualifier of the `source` feature (collection_date, note, isolate,
#     host, country, ...),
#   * key CDS fields (gene, product, protein_id, codon_start, translation),
#   * the ORIGIN nucleotide sequence,
#   * LOCUS/ACCESSION/VERSION/DEFINITION/ORGANISM.
# It then derives the inputs of the APOBEC pipeline:
#   data/sequence_metadata.csv  (name, accession, participant, timepoint, ... , origin_sequence)
#   data/participants_from_genbank.csv  (participant, bnab inferred from the trial cohort)
# Timepoint = (collection_date - participant's earliest collection_date) / 7 weeks
# (earliest sample = baseline, day 0). CHECK the printed day offsets per participant.
#
# Usage:
#   Rscript 00_fetch_genbank_metadata.R
#   NCBI_API_KEY=xxxx NCBI_EMAIL=you@inst.edu Rscript 00_fetch_genbank_metadata.R   # faster
#   GB_FILE=my_records.gb Rscript 00_fetch_genbank_metadata.R   # parse a local GenBank file instead
# Downloaded batches are cached in <data>/genbank_raw/ so an interrupted run resumes.
# =============================================================================
source("config.R")   # DATA_DIR, CFG$timepoint_unit
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
invisible(Sys.setlocale("LC_TIME", "C"))     # English month abbreviations for dates

GB <- list(
  prefix = "PX", from = 290569, to = 297297, digits = 6,
  batch_size = 100,
  api_key = Sys.getenv("NCBI_API_KEY", ""), email = Sys.getenv("NCBI_EMAIL", ""),
  gb_file = Sys.getenv("GB_FILE", ""),
  out_dir = DATA_DIR,
  include_sequence_in_metadata = TRUE,      # origin_sequence column in sequence_metadata.csv
  # trial cohort (digits of "MCA-0885"/"MCA-885") -> bNAb, per Romero et al. 2026 Methods
  cohort_bnab = c("885" = "10-1074", "835" = "3BNC117")
)
dir.create(GB$out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------ download ----
fetch_batch <- function(ids, dest, retries = 6) {
  url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gb&retmode=text&tool=hiv_a3_pipeline",
                if (nzchar(GB$email)) paste0("&email=", GB$email), if (nzchar(GB$api_key)) paste0("&api_key=", GB$api_key),
                "&id=", paste(ids, collapse = ","))
  for (a in seq_len(retries)) {
    ok <- tryCatch({ options(timeout = 300); suppressWarnings(download.file(url, dest, quiet = TRUE, mode = "wb", method = "libcurl")); TRUE },
                   error = function(e) FALSE)
    if (ok && file.exists(dest) && file.size(dest) > 0 && any(readLines(dest, n = 5, warn = FALSE) != "") &&
        any(grepl("^//", readLines(dest, warn = FALSE)))) return(TRUE)
    Sys.sleep(2 ^ a)                         # back off (NCBI rate limit / transient errors)
  }
  FALSE
}

download_all <- function() {
  acc <- paste0(GB$prefix, formatC(seq(GB$from, GB$to), width = GB$digits, flag = "0"))
  rawdir <- file.path(GB$out_dir, "genbank_raw"); dir.create(rawdir, showWarnings = FALSE)
  batches <- split(acc, ceiling(seq_along(acc) / GB$batch_size))
  pause <- if (nzchar(GB$api_key)) 0.12 else 0.4        # <=10 req/s with a key, <=3 req/s without
  files <- character(0); failed <- character(0)
  for (i in seq_along(batches)) {
    dest <- file.path(rawdir, sprintf("batch_%05d.gb", i))
    if (!(file.exists(dest) && file.size(dest) > 0)) {
      if (!fetch_batch(batches[[i]], dest)) { failed <- c(failed, batches[[i]]); next }
      Sys.sleep(pause)
    }
    files <- c(files, dest)
    if (i %% 10 == 0) message("  downloaded batch ", i, " / ", length(batches))
  }
  if (length(failed)) warning(length(failed), " accessions failed to download; re-run to retry (batches are cached).")
  list(files = files, requested = acc)
}

# ------------------------------------------------------------------- parsing ----
clean_key <- function(x) gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(trimws(x))))

top_keys <- c("LOCUS", "DEFINITION", "ACCESSION", "VERSION", "DBLINK", "KEYWORDS", "SOURCE", "REFERENCE", "COMMENT", "FEATURES", "ORIGIN", "CONTIG", "BASE")
section_of <- function(L, key) {
  is_top <- grepl(paste0("^(", paste(top_keys, collapse = "|"), ")(\\s|$)"), L)
  s <- which(grepl(paste0("^", key, "(\\s|$)"), L) & is_top)
  if (!length(s)) return(character(0))
  s <- s[1]; nxt <- which(is_top & seq_along(L) > s); e <- if (length(nxt)) nxt[1] - 1 else length(L)
  out <- L[s:e]; out[1] <- sub(paste0("^", key, "\\s*"), "", out[1]); out
}

# "Key :: Value" pairs from free text lines
pairs_from_lines <- function(lines) {
  lines <- trimws(lines); lines <- lines[grepl("::", lines, fixed = TRUE) & !grepl("^##", lines)]
  res <- list()
  for (ln in lines) for (part in strsplit(ln, ";", fixed = TRUE)[[1]]) {
    if (!grepl("::", part, fixed = TRUE)) next                    # e.g. "subtype: B" is not a :: pair
    m <- regmatches(part, regexec("^\\s*(.+?)\\s*::\\s*(.*?)\\s*$", part))[[1]]
    if (length(m) == 3) res[[clean_key(m[2])]] <- m[3]
  }
  res
}

parse_features <- function(F_lines) {
  feats <- list(); cur <- NULL; q <- NULL; in_loc <- FALSE
  flush_q <- function() { if (!is.null(cur) && !is.null(q)) cur$q[[length(cur$q) + 1]] <<- q; q <<- NULL }
  flush_f <- function() { flush_q(); if (!is.null(cur)) feats[[length(feats) + 1]] <<- cur; cur <<- NULL }
  for (ln in F_lines) {
    if (grepl("^ {5}\\S", ln)) {                                   # new feature
      flush_f(); k <- sub("^ {5}(\\S+).*$", "\\1", ln); loc <- trimws(sub("^ {5}\\S+\\s*", "", ln))
      cur <- list(key = k, loc = loc, q = list()); in_loc <- TRUE
    } else if (grepl("^ {21}", ln) && !is.null(cur)) {
      t <- sub("^ {21}", "", ln)
      if (grepl("^/", t)) {                                        # new qualifier
        flush_q(); in_loc <- FALSE
        nm <- sub("^/([^=]+).*$", "\\1", t); val <- if (grepl("=", t, fixed = TRUE)) sub("^/[^=]+=", "", t) else "TRUE"
        q <- list(name = nm, val = val)
      } else if (in_loc) cur$loc <- paste0(cur$loc, trimws(t))
      else if (!is.null(q)) q$val <- paste0(q$val, if (q$name == "translation") "" else " ", t)
    }
  }
  flush_f(); feats
}
unquote <- function(x) gsub('^"|"$', "", x)

parse_record <- function(L) {
  loc <- L[grepl("^LOCUS", L)][1]
  r <- list(locus_name = sub("^LOCUS\\s+(\\S+).*", "\\1", loc),
            locus_length_bp = suppressWarnings(as.integer(sub(".*?(\\d+)\\s+bp.*", "\\1", loc))),
            locus_division = ifelse(grepl("\\b[A-Z]{3}\\s+\\d{2}-[A-Z]{3}-\\d{4}", loc), sub(".*\\b([A-Z]{3})\\s+\\d{2}-[A-Z]{3}-\\d{4}.*", "\\1", loc), NA),
            genbank_date = ifelse(grepl("\\d{2}-[A-Z]{3}-\\d{4}", loc), sub(".*?(\\d{2}-[A-Z]{3}-\\d{4}).*", "\\1", loc), NA))
  r$definition <- paste(trimws(section_of(L, "DEFINITION")), collapse = " ")
  r$accession  <- strsplit(trimws(paste(section_of(L, "ACCESSION"), collapse = " ")), "\\s+")[[1]][1]
  r$version    <- strsplit(trimws(paste(section_of(L, "VERSION"), collapse = " ")), "\\s+")[[1]][1]
  src <- section_of(L, "SOURCE"); org <- src[grepl("^\\s+ORGANISM", src)]
  r$organism <- if (length(org)) trimws(sub("^\\s+ORGANISM\\s+", "", org[1])) else NA
  cm <- section_of(L, "COMMENT")
  r$comment_text <- trimws(paste(trimws(cm), collapse = " "))
  prs <- pairs_from_lines(cm)
  feats <- parse_features(section_of(L, "FEATURES")[-1])
  for (f in feats) {
    qs <- f$q; if (!length(qs)) qs <- list()
    qn <- vapply(qs, `[[`, "", "name"); qv <- vapply(qs, function(z) unquote(z$val), "")
    if (f$key == "source" && is.null(r$src_location)) {
      r$src_location <- f$loc
      for (n in unique(qn)) r[[paste0("src_", clean_key(n))]] <- paste(qv[qn == n], collapse = "; ")
      prs <- c(prs, pairs_from_lines(qv[grepl("::", qv, fixed = TRUE)]))     # "Key :: Value" inside /note etc.
    }
    if (f$key == "CDS" && is.null(r$cds_location)) {
      r$cds_location <- f$loc
      for (n in c("gene", "product", "protein_id", "codon_start", "translation")) if (n %in% qn) r[[paste0("cds_", n)]] <- paste(qv[qn == n], collapse = "; ")
    }
  }
  prs <- prs[!duplicated(names(prs))]
  for (n in names(prs)) r[[n]] <- prs[[n]]                       # e.g. patient_cohort, patient_code
  o <- section_of(L, "ORIGIN")
  r$origin_sequence <- toupper(gsub("[^A-Za-z]", "", paste(o[-1], collapse = "")))
  r
}

parse_gb_files <- function(files) {
  recs <- list()
  for (f in files) {
    L <- readLines(f, warn = FALSE); end <- which(L == "//"); st <- c(1, head(end, -1) + 1)
    for (i in seq_along(end)) {
      blk <- L[st[i]:end[i]]; blk <- blk[nzchar(trimws(blk)) | TRUE]
      if (!any(grepl("^LOCUS", blk))) next
      rr <- tryCatch(parse_record(blk), error = function(e) { message("  parse error in ", f, " record ", i, ": ", conditionMessage(e)); NULL })
      if (!is.null(rr)) recs[[length(recs) + 1]] <- rr
    }
  }
  bind_rows(lapply(recs, function(x) as.data.frame(x, stringsAsFactors = FALSE)))
}

# ------------------------------------------------------------ date handling ----
parse_gb_date <- function(x) {
  d <- as.Date(x, format = "%d-%b-%Y")
  i <- which(is.na(d) & !is.na(x) & grepl("^[A-Za-z]{3}-\\d{4}$", x))     # "Nov-2015": mid-month
  if (length(i)) d[i] <- as.Date(paste0("15-", x[i]), format = "%d-%b-%Y")
  i <- which(is.na(d) & !is.na(x) & grepl("^\\d{4}$", x))                 # "2015": mid-year
  if (length(i)) d[i] <- as.Date(paste0(x[i], "-07-01"))
  d
}

# ---------------------------------------------------------------------- main ----
if (nzchar(GB$gb_file)) {
  files <- GB$gb_file; requested <- NULL
} else {
  dl <- download_all(); files <- dl$files; requested <- dl$requested
}
tab <- parse_gb_files(files)
if (!nrow(tab)) stop("No GenBank records parsed.")
if (!is.null(requested)) message("Parsed ", nrow(tab), " of ", length(requested), " requested accessions.")

for (n in c("patient_cohort", "patient_code", "src_collection_date", "src_note")) if (!n %in% names(tab)) tab[[n]] <- NA_character_
tab <- tab %>% mutate(
  collection_date = src_collection_date, note = src_note,
  subtype = ifelse(grepl("subtype", note, ignore.case = TRUE), sub(".*subtype:?\\s*([A-Za-z0-9_]+).*", "\\1", note, ignore.case = TRUE), NA),
  date_parsed = parse_gb_date(collection_date),
  cohort_num = sub("^0+", "", gsub("\\D", "", patient_cohort)),
  bnab = unname(GB$cohort_bnab[cohort_num]),
  name = version, accession = accession)
if (any(is.na(tab$date_parsed))) warning(sum(is.na(tab$date_parsed)), " records have a missing/unparseable collection_date; their timepoint will be NA.")
chk <- tab %>% filter(!is.na(locus_length_bp), nchar(origin_sequence) != locus_length_bp)
if (nrow(chk)) warning(nrow(chk), " records: ORIGIN length differs from LOCUS length (e.g. ", chk$accession[1], ").")

tab <- tab %>% group_by(patient_code) %>%
  mutate(timepoint_days = as.numeric(date_parsed - min(date_parsed, na.rm = TRUE)),
         timepoint_weeks = round(timepoint_days / 7)) %>% ungroup() %>%
  mutate(participant = patient_code, timepoint = if (CFG$timepoint_unit == "weeks") timepoint_weeks else timepoint_days)

# ---- outputs ----------------------------------------------------------------
lead <- c("name", "accession", "participant", "timepoint", "timepoint_days", "timepoint_weeks", "patient_cohort", "patient_code",
          "collection_date", "note", "subtype", "bnab")
all_cols <- c(lead, setdiff(setdiff(names(tab), lead), c("origin_sequence", "date_parsed", "cohort_num")), "origin_sequence")
full <- tab[, all_cols]
write_csv(full, file.path(GB$out_dir, "genbank_metadata_full.csv"))

seq_meta <- full[, c(lead, "definition", "src_isolate", "src_country", "src_host", if (GB$include_sequence_in_metadata) "origin_sequence")[
                    c(lead, "definition", "src_isolate", "src_country", "src_host", "origin_sequence") %in% c(names(full))]]
write_csv(seq_meta, file.path(GB$out_dir, "sequence_metadata.csv"))

# FASTA of the raw (unaligned) records, named accession.version
fa <- c(rbind(paste0(">", tab$name), tab$origin_sequence))
writeLines(fa, file.path(GB$out_dir, "genbank_env_sequences_unaligned.fasta"))

parts <- tab %>% distinct(participant, bnab, patient_cohort) %>% arrange(bnab, participant)
write_csv(parts %>% select(participant, bnab), file.path(GB$out_dir, "participants_from_genbank.csv"))
if (any(is.na(parts$bnab))) warning("Cohort(s) not mapped to a bNAb: ", paste(unique(parts$patient_cohort[is.na(parts$bnab)]), collapse = ", "),
                                    " (edit GB$cohort_bnab).")

# ---- report: check the timepoint assignment before using it ------------------
rep <- tab %>% group_by(participant, bnab) %>%
  summarise(n_seq = n(), first_date = min(date_parsed, na.rm = TRUE), day_offsets = paste(sort(unique(timepoint_days)), collapse = ","),
            weeks = paste(sort(unique(timepoint_weeks)), collapse = ","), .groups = "drop")
cat("\nPer-participant sampling (day offsets from each participant's EARLIEST collection date):\n")
print(as.data.frame(rep), right = FALSE)
cat("\nIf the earliest sample is not the pre-infusion day 0 sample, or a nominal week (1, 4, 8, ...) is off by more than a few days,\n",
    "edit 'timepoint' in data/sequence_metadata.csv by hand before running the pipeline.\n", sep = "")
if (!is.null(requested)) {
  miss <- setdiff(sub("\\.\\d+$", "", tab$accession), requested); got <- sub("\\.\\d+$", "", tab$accession)
  cat("\nRequested:", length(requested), "| retrieved:", length(unique(got)), "| missing:", length(setdiff(requested, got)), "\n")
  writeLines(setdiff(requested, got), file.path(GB$out_dir, "genbank_missing_accessions.txt"))
}
message("Wrote: genbank_metadata_full.csv, sequence_metadata.csv, genbank_env_sequences_unaligned.fasta, participants_from_genbank.csv in ", GB$out_dir)
