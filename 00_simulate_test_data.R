#!/usr/bin/env Rscript
# =============================================================================
# 00_simulate_test_data.R
# Builds a small SYNTHETIC GenBank-style dataset (unaligned env sequences named like
# accessions, sequence_metadata.csv, genbank_metadata_full.csv, fake "HXB2") to test the
# whole chain 00b_make_alignments.R -> run_all.R:
#   * 2 participants, 4 timepoints; each participant's founder has a DELETION and an
#     INSERTION relative to the fake HXB2, so HXB2 numbering is genuinely exercised
#   * planted APOBEC-context G->A escape substitution, a non-G->A one (multiply encoded)
#   * hypermutants, premature stops, big indels, frameshift, ambiguous bases, truncated reads,
#     a 5' flank on one participant (tests reading-frame inference)
#   HIV_DATA_DIR=data_test Rscript 00_simulate_test_data.R
# Not biologically meaningful: do NOT use these data for any inference.
# =============================================================================
source("config.R"); source("functions.R")
set.seed(42)
dir_create(DATA_DIR)
sense <- names(GENETIC_CODE)[GENETIC_CODE != "*"]
ncod_hx <- 250
hx_cod <- c("ATG", sample(sense, ncod_hx - 2, TRUE), "TAA")
hx <- strsplit(paste(hx_cod, collapse = ""), "")[[1]]
aa_of <- function(v, k) GENETIC_CODE[[paste(v[(3 * k - 2):(3 * k)], collapse = "")]]
makes_stop <- function(v, pos) aa_of(v, ceiling(pos / 3)) == "*"
ti <- c(A = "G", G = "A", C = "T", T = "C")

mutate_bg <- function(v, n, ga_boost = 4, skip_trp = FALSE, allow_stop = FALSE) {
  nc <- length(v) / 3; cls <- g_context_class(v)
  for (i in seq_len(n)) {
    w <- ifelse(v == "G" & !is.na(cls) & cls == "A3", ga_boost, ifelse(v == "G", 1.5, 1))
    w[1:3] <- 0; w[(3 * nc - 2):(3 * nc)] <- 0
    if (skip_trp) for (k in 2:(nc - 1)) if (aa_of(v, k) == "W") w[(3 * k - 2):(3 * k)] <- 0
    pos <- sample(length(v), 1, prob = w)
    nv <- v; nv[pos] <- ti[[v[pos]]]
    if (allow_stop || !makes_stop(nv, pos)) v <- nv
  }
  v
}
set_codon_change <- function(v, k, j, alt) { v[3 * k - 3 + j] <- alt; v }

# founder = fake HXB2 with a participant-specific deletion and insertion (returns nt vector + HXB2 position of each codon)
make_founder <- function(del, ins_after) {
  cod <- hx_cod; origin <- seq_along(cod)
  keep <- setdiff(seq_along(cod), del); cod <- cod[keep]; origin <- origin[keep]
  pos <- which(origin == ins_after); cod <- append(cod, sample(sense, 3), after = pos); origin <- append(origin, rep(NA, 3), after = pos)
  list(nt = strsplit(paste(cod, collapse = ""), "")[[1]], origin = origin)
}

parts <- data.frame(participant = c("P01", "P02"), bnab = c("10-1074", "3BNC117"))
fdef <- list(P01 = list(del = 80:83, ins = 150), P02 = list(del = 100:102, ins = 200))
tps <- c(0, 1, 4, 8); nper <- 25
f_a3 <- c(0, .10, .30, .60); f_oth <- c(0, .20, .50, .80); f_pre <- c(.25, .45, .70, .90)
all_seqs <- list(); esc <- list()
for (pi in seq_len(nrow(parts))) {
  p <- parts$participant[pi]
  fd <- make_founder(fdef[[p]]$del, fdef[[p]]$ins)
  founder <- mutate_bg(fd$nt, 40, ga_boost = 1.5); origin <- fd$origin
  nc <- length(founder) / 3; cls <- g_context_class(founder)
  # escape site 1: nonsynonymous G->A in an APOBEC (GRD) context at a codon that has an HXB2 number
  sA3 <- NA
  for (k in sample(40:140, 101)) {
    if (is.na(origin[k])) next
    for (j in 1:3) if (founder[3 * k - 3 + j] == "G" && identical(cls[3 * k - 3 + j], "A3")) {
      nv <- set_codon_change(founder, k, j, "A")
      if (aa_of(nv, k) != "*" && aa_of(nv, k) != aa_of(founder, k)) { sA3 <- c(k, j); break } }
    if (!anyNA(sA3)) break }
  # escape site 2: an amino-acid change reachable by TWO different single-nt encodings
  sO <- NA; variants <- NULL
  for (k in (sA3[1] + 10):(nc - 20)) {
    if (is.na(origin[k])) next
    rc <- paste(founder[(3 * k - 2):(3 * k)], collapse = ""); nb <- character(0)
    for (j in 1:3) for (alt in setdiff(NT, substr(rc, j, j))) { x <- strsplit(rc, "")[[1]]; x[j] <- alt; nb <- c(nb, paste(x, collapse = "")) }
    aas <- GENETIC_CODE[nb]; tab <- table(aas[aas != "*" & aas != GENETIC_CODE[[rc]]])
    if (any(tab >= 2)) { y <- names(tab)[tab >= 2][1]; variants <- nb[aas == y]; sO <- k; break } }
  # third site: a variant PREEXISTING at ~25% at baseline that expands (like 2E3 440E / 464E); not an escape locus in the escape list
  sP <- NA
  for (k in (sO + 5):(nc - 10)) { if (is.na(origin[k]) || k %in% c(sA3[1], sO)) next
    nv <- founder; nv[3 * k - 1] <- ti[[founder[3 * k - 1]]]
    if (aa_of(nv, k) != "*" && aa_of(nv, k) != aa_of(founder, k)) { sP <- k; break } }
  esc[[pi]] <- data.frame(bnab = parts$bnab[pi], site = c(origin[sA3[1]], origin[sO]), route = c("A3", "other"))
  for (ti_ in seq_along(tps)) {
    t <- tps[ti_]
    for (s in seq_len(nper)) {
      v <- if (t == 0) mutate_bg(founder, rpois(1, 0.7)) else mutate_bg(founder, rpois(1, 3 * t / 2))
      if (runif(1) < f_a3[ti_])  v <- set_codon_change(v, sA3[1], sA3[2], "A")
      if (runif(1) < f_oth[ti_]) v[(3 * sO - 2):(3 * sO)] <- strsplit(sample(variants, 1), "")[[1]]
      if (runif(1) < f_pre[ti_]) v[3 * sP - 1] <- ti[[founder[3 * sP - 1]]]
      all_seqs[[sprintf("%s|%d|s%02d", p, t, s)]] <- v
    }
    if (t > 0) {   # problem sequences
      base <- mutate_bg(founder, 5)
      hm  <- mutate_bg(base, 60, ga_boost = 40, allow_stop = TRUE)
      hm2 <- mutate_bg(base, 45, ga_boost = 60, skip_trp = TRUE)
      all_seqs[[sprintf("%s|%d|hm1", p, t)]] <- hm
      all_seqs[[sprintf("%s|%d|hm2", p, t)]] <- hm2
      stp <- base; k <- sample(20:200, 1); stp[(3 * k - 2):(3 * k)] <- c("T", "A", "A"); all_seqs[[sprintf("%s|%d|stop", p, t)]] <- stp
      ind <- base; for (k in seq(20, 160, by = 18)) ind[(3 * k - 2):(3 * k)] <- "-"; all_seqs[[sprintf("%s|%d|indels", p, t)]] <- ind   # 8 in-frame deletions (3.2%)
      fs <- base; fs[301] <- "-"; all_seqs[[sprintf("%s|%d|fs", p, t)]] <- fs
      nn <- base; nn[sample(length(nn), 60)] <- "N"; all_seqs[[sprintf("%s|%d|Ns", p, t)]] <- nn
      tr <- base; tr[1:(0.25 * length(tr))] <- "-"; all_seqs[[sprintf("%s|%d|trunc", p, t)]] <- tr
    }
  }
}
# ---- export as unaligned GenBank-style data ----------------------------------
nm <- names(all_seqs); part <- sapply(strsplit(nm, "|", fixed = TRUE), `[`, 1); tp <- sapply(strsplit(nm, "|", fixed = TRUE), `[`, 2)
un <- vapply(all_seqs, function(v) paste(v[v != "-"], collapse = ""), "")
acc <- sprintf("PX%06d.1", seq_along(un) + 290000)
un[part == "P02"] <- paste0("GGAATTCC", un[part == "P02"])        # 5' flank, no annotation for P02: frame must be inferred
names(un) <- acc
writeXStringSet(DNAStringSet(un), file.path(DATA_DIR, "genbank_env_sequences_unaligned.fasta"))
write_csv(data.frame(name = acc, accession = sub("\\.1$", "", acc), participant = part, timepoint = tp), file.path(DATA_DIR, "sequence_metadata.csv"))
write_csv(data.frame(name = acc, cds_location = ifelse(part == "P01", paste0("1..", nchar(un)), NA), cds_codon_start = ifelse(part == "P01", 1, NA)),
          file.path(DATA_DIR, "genbank_metadata_full.csv"))
writeLines(c(">HXB2_fake", paste(hx, collapse = "")), file.path(DATA_DIR, "hxb2_env_nt.fasta"))
write_csv(parts, file.path(DATA_DIR, "participants.csv"))
e <- bind_rows(esc); write_csv(e[, c("bnab", "site")], file.path(DATA_DIR, "escape_sites.csv"))
write_csv(data.frame(from = rep(NT, each = 4), to = rep(NT, 4))[rep(NT, each = 4) != rep(NT, 4), ] %>%
            mutate(rate = ifelse(paste0(from, to) %in% c("AG", "GA", "CT", "TC"), 3, 1)), file.path(DATA_DIR, "mutation_rates.csv"))
message("Simulated ", length(un), " sequences in ", DATA_DIR, "; planted escape sites (HXB2 numbering):")
print(e)
