#!/usr/bin/env Rscript
# =============================================================================
# 04_apobec_vs_escape.R
# Do APOBEC3-type G->A mutations contribute to the Env amino-acid changes at
# bNAb escape loci?
#
# Every codon of every QC-passed sequence is compared with the day-0 (week-0) consensus of
# the week-0 CLUSTER the sequence belongs to (01b_cluster_baseline.R; K = 1 = one pooled
# consensus). A substitution is therefore a change relative to that sequence's own lineage. A nonsynonymous codon change is classified by its nucleotide
# change(s):
#   A3_GtoA    all changed nt are G->A in the APOBEC context GRD (reference context)
#   ctrl_GtoA  all changed nt are G->A, but in the control context (GYN/GRC)
#   mixed_A3   some changed nt are A3-context G->A, others are not
#   other      no A3-context G->A
# Unique substitutions (participant x site x aa change) are followed over time and
# compared between escape loci and other sites; escape amino acids that arise from
# several different nucleotide changes ("multiply encoded", as in the paper) are
# tabulated with the route of each encoding.
# Run twice: main (hypermutated sequences excluded) and sensitivity (included).
# Outputs: results/04_apobec_escape/<main_excl_hypermutated|sensitivity_incl_hypermutated>/
# =============================================================================
source("config.R"); source("functions.R")
AL <- readRDS(file.path(OUT_DIR, "02_hypermut", "hypermut_data.rds"))$AL      # carries the week-0 cluster references (01b)
for (p in names(AL)) if (is.null(AL[[p]]$refs)) {       # 01b not run: ONE pooled week-0 consensus
  AL[[p]]$refs <- matrix(AL[[p]]$ref, nrow = 1, dimnames = list("1", NULL)); AL[[p]]$meta$cluster <- 1L }
A <- CFG$analysis
EXP_INC <- if (is.null(A$expanded_min_increase)) 0.20 else A$expanded_min_increase   # min rise (percentage points) to call a substitution expanded
parts <- read_csv(CFG$participants_csv, show_col_types = FALSE, col_types = cols(.default = "c"))
esc   <- read_escape(CFG)
rates <- read_rates(CFG)
meta_all <- bind_rows(lapply(AL, `[[`, "meta")); meta_all$hypermutated[is.na(meta_all$hypermutated)] <- FALSE
bl <- baseline_tp(meta_all, CFG)
numbering_all <- bind_rows(lapply(names(AL), function(p) cbind(participant = p, AL[[p]]$numbering, stringsAsFactors = FALSE)))
if (is.null(rates)) message("No mutation_rates_csv: all single-nt substitutions treated as equally likely in the opportunity model.")

flag_escape <- function(df) {   # df needs participant, bnab, hxb2_site, label
  mapply(function(p, b, s, l) is_escape_site(esc_sites_for(esc, p, b), s, l), df$participant, df$bnab, df$hxb2_site, df$label)
}
# can the amino-acid change be produced by ONE nt change, and by an A3-context G->A?
reachable <- function(rc, alt_aa, k, cls) {
  rcs <- strsplit(rc, "")[[1]]; one <- FALSE; a3 <- FALSE
  for (j in 1:3) for (alt in setdiff(NT, rcs[j])) {
    nc <- rcs; nc[j] <- alt
    if (GENETIC_CODE[[paste(nc, collapse = "")]] == alt_aa) {
      one <- TRUE
      if (rcs[j] == "G" && alt == "A" && identical(cls[3 * k - 3 + j], "A3")) a3 <- TRUE }
  }
  c(one_nt = one, a3_reachable = a3)
}

extract_events <- function(Mp, ref) {
  cod <- codon_matrix(Mp); refcod <- codon_matrix(matrix(ref, nrow = 1))[1, ]
  cls <- g_context_class(ref); out <- vector("list", length(refcod))
  for (k in seq_along(refcod)) {
    rc <- refcod[k]; if (!grepl("^[ACGT]{3}$", rc)) next
    qc <- cod[, k]; idx <- which(qc != rc & grepl("^[ACGT]{3}$", qc)); if (!length(idx)) next
    rcs <- strsplit(rc, "")[[1]]
    q <- do.call(rbind, strsplit(qc[idx], "")); if (length(idx) == 1) q <- matrix(q, 1)
    d <- sweep(q, 2, rcs, "!="); ga <- d & matrix(rcs == "G", nrow(q), 3, byrow = TRUE) & q == "A"
    a3m <- ga & matrix(cls[3 * k - 3 + 1:3] %in% "A3", nrow(q), 3, byrow = TRUE)
    n_diff <- rowSums(d); n_a3 <- rowSums(a3m); n_ga <- rowSums(ga)
    cl <- ifelse(n_a3 == n_diff, "A3_GtoA", ifelse(n_ga == n_diff, "ctrl_GtoA", ifelse(n_a3 > 0, "mixed_A3", "other")))
    out[[k]] <- data.frame(name = rownames(Mp)[idx], codon = k, ref_codon = rc, alt_codon = qc[idx],
                           ref_aa = GENETIC_CODE[[rc]], alt_aa = unname(GENETIC_CODE[qc[idx]]), n_diff = n_diff, mut_class = cl,
                           stringsAsFactors = FALSE)
  }
  res <- bind_rows(out); if (!nrow(res)) return(NULL)
  res %>% mutate(syn = ref_aa == alt_aa)
}

fisher_or <- function(tab) {
  r <- tryCatch(fisher.test(tab), error = function(e) NULL)
  if (is.null(r)) return(c(OR = NA, lo = NA, hi = NA, p = NA))
  c(OR = unname(r$estimate), lo = r$conf.int[1], hi = r$conf.int[2], p = r$p.value)
}

run_analysis <- function(include_hm, tag) {
  outd <- dir_create(OUT_DIR, "04_apobec_escape", tag)
  sink(file.path(outd, "summary.txt"), split = TRUE); on.exit(sink(), add = TRUE)
  cat("Analysis:", tag, "| hypermutated sequences included:", include_hm, "\n\n")
  m_all <- meta_all[include_hm | !meta_all$hypermutated, ] %>%
    group_by(participant, timepoint) %>% filter(n() >= A$min_seqs_per_timepoint) %>% ungroup()
  denom <- m_all %>% count(participant, timepoint, name = "n_tp")

  ev_all <- list(); opp_all <- list(); div_all <- list()
  isnt <- function(x) x == "A" | x == "C" | x == "G" | x == "T"
  for (p in unique(m_all$participant)) {
    mp <- m_all[m_all$participant == p, ]; Mp <- AL[[p]]$M[mp$name, , drop = FALSE]; refs <- AL[[p]]$refs
    cl <- as.integer(mp$cluster); ks <- sort(unique(cl))
    # each sequence is compared with the week-0 consensus of ITS cluster
    ev <- bind_rows(lapply(ks, function(k) { e <- extract_events(Mp[cl == k, , drop = FALSE], refs[k, ]); if (!is.null(e)) e$cluster <- k; e }))
    ev$participant <- p; ev_all[[p]] <- ev
    # opportunity model: cluster-specific, weighted by the share of the participant's sequences in each cluster
    o <- bind_rows(lapply(ks, function(k) { rk <- refs[k, ]
      ok <- codon_opportunity(codon_matrix(matrix(rk, nrow = 1))[1, ], rk, rates)
      ok[, c("opp_nonsyn", "opp_ga_a3", "opp_ga_ctrl")] <- ok[, c("opp_nonsyn", "opp_ga_a3", "opp_ga_ctrl")] * mean(cl == k); ok })) %>%
      group_by(codon) %>% summarise(across(c(opp_nonsyn, opp_ga_a3, opp_ga_ctrl), sum), .groups = "drop")
    o$participant <- p; opp_all[[p]] <- o
    refm <- refs[match(cl, rownames(refs)), , drop = FALSE]            # reference row for every sequence
    valid <- isnt(Mp) & isnt(refm)
    nt_div <- rowSums((Mp != refm) & valid) / rowSums(valid)
    aa <- codon_to_aa(codon_matrix(Mp)); raam <- codon_to_aa(codon_matrix(refm))
    va <- !(aa == "-" | aa == "X") & !(raam == "-" | raam == "X")
    aa_div <- rowSums((aa != raam) & va) / rowSums(va)
    div_all[[p]] <- data.frame(participant = p, name = mp$name, timepoint = mp$timepoint, nt_div = nt_div, aa_div = aa_div)
  }
  ev <- bind_rows(ev_all); opp <- bind_rows(opp_all); div <- bind_rows(div_all)
  write_csv(ev, file.path(outd, "codon_events_vs_baseline.csv.gz"))

  # ---- unique nonsynonymous substitutions over time -------------------------------------
  sub_tp <- ev %>% filter(!syn) %>% left_join(m_all[, c("name", "timepoint")], by = "name") %>%
    group_by(participant, codon, ref_aa, alt_aa, timepoint) %>%
    summarise(n = n(), n_a3 = sum(mut_class == "A3_GtoA"), n_ctrl = sum(mut_class == "ctrl_GtoA"),
              n_mixed = sum(mut_class == "mixed_A3"), .groups = "drop") %>%
    left_join(denom, by = c("participant", "timepoint")) %>% mutate(freq = n / n_tp)
  blt <- tibble(participant = names(bl), bl_tp = unname(bl))
  subs <- sub_tp %>% left_join(blt, by = "participant") %>%
    group_by(participant, codon, ref_aa, alt_aa) %>%
    summarise(n_total = sum(n), n_a3 = sum(n_a3), n_ctrl = sum(n_ctrl), n_mixed = sum(n_mixed),
              baseline_freq = sum(freq[timepoint == first(bl_tp)]),
              peak_post = suppressWarnings(max(c(0, freq[timepoint > first(bl_tp)]))),
              peak_time = ifelse(any(timepoint > first(bl_tp)), timepoint[timepoint > first(bl_tp)][which.max(freq[timepoint > first(bl_tp)])], NA),
              first_time = min(timepoint), .groups = "drop") %>%
    mutate(a3_frac = n_a3 / n_total,
           route = case_when(a3_frac > 0.5 ~ "A3_GtoA", (n_a3 + n_ctrl) / n_total > 0.5 ~ "other_GtoA", TRUE ~ "non-GtoA"),
           # EXPANDED = frequency rises by >= expanded_min_increase (percentage points, baseline -> post-baseline peak) and the
           # peak is >= expanded_min_peak_freq. This includes variants that PREEXIST at low-to-moderate frequency and are then
           # selected (e.g. 2E3 440E/464E); `preexisting` marks those (baseline > baseline_max_freq). new_expanded = old definition.
           preexisting = baseline_freq > A$baseline_max_freq,
           expanded = (peak_post - baseline_freq) >= EXP_INC & peak_post >= A$expanded_min_peak_freq,
           new_expanded = expanded & !preexisting) %>%
    left_join(numbering_all[, c("participant", "codon", "hxb2_site", "label")], by = c("participant", "codon")) %>%
    left_join(parts, by = "participant")
  # cluster whose consensus most of this substitution's sequences were compared with (for the reachability check)
  mcl <- ev %>% filter(!syn) %>% count(participant, codon, ref_aa, alt_aa, cluster) %>% arrange(desc(n)) %>%
    group_by(participant, codon, ref_aa, alt_aa) %>% summarise(main_cluster = first(cluster), .groups = "drop")
  subs <- left_join(subs, mcl, by = c("participant", "codon", "ref_aa", "alt_aa"))
  subs$in_escape <- flag_escape(subs)
  reach <- t(mapply(function(p, k, a, cl) { ref <- AL[[p]]$refs[as.character(cl), ]; rc <- codon_matrix(matrix(ref, nrow = 1))[1, k]
    reachable(rc, a, k, g_context_class(ref)) }, subs$participant, subs$codon, subs$alt_aa, subs$main_cluster))
  subs$one_nt_reachable <- as.logical(reach[, "one_nt"]); subs$a3_reachable <- as.logical(reach[, "a3_reachable"])
  write_csv(subs, file.path(outd, "substitutions.csv"))
  write_csv(sub_tp, file.path(outd, "substitution_trajectories.csv"))

  esc_tab <- subs %>% filter(in_escape, n_total >= 2) %>% arrange(participant, hxb2_site, desc(peak_post)) %>%
    select(participant, bnab, label, ref_aa, alt_aa, n_total, baseline_freq, peak_post, peak_time, expanded, preexisting,
           route, a3_frac, one_nt_reachable, a3_reachable)
  write_csv(esc_tab, file.path(outd, "escape_site_substitutions.csv"))
  cat("---- Substitutions at escape/contact loci (>=2 sequences) ----\n"); print(as.data.frame(esc_tab), digits = 3)

  # ---- per-participant overview: why does a participant (not) appear in the trajectory figure? ----------
  all_p <- unique(m_all$participant)
  plot_thr <- if (is.null(A$plot_min_peak_escape)) 0.05 else A$plot_min_peak_escape
  ov <- m_all %>% group_by(participant) %>% summarise(n_sequences = n(), timepoints = paste(sort(unique(timepoint)), collapse = ","), .groups = "drop") %>%
    left_join(subs %>% group_by(participant) %>% summarise(
      n_substitutions_ge2_seqs = sum(n_total >= 2), n_expanded = sum(expanded), n_expanded_preexisting = sum(expanded & preexisting),
      n_at_escape_loci = sum(in_escape & n_total >= 2), n_expanded_at_escape = sum(expanded & in_escape),
      max_rise_at_escape_loci = max(c(0, (peak_post - baseline_freq)[in_escape])),
      max_rise_anywhere = max(c(0, peak_post - baseline_freq)), .groups = "drop"), by = "participant") %>%
    mutate(across(where(is.numeric), ~ ifelse(is.na(.x), 0, .x)))
  write_csv(ov, file.path(outd, "participant_overview.csv"))
  cat("\n---- Per participant: sequences, sampled timepoints and substitutions passing the 'expanded' test (rise >=", 100 * EXP_INC,
      "points and peak >=", 100 * A$expanded_min_peak_freq, "%) ----\n"); print(as.data.frame(ov), digits = 3)

  # ---- multiply encoded amino-acid changes (cf. paper, Fig. 3A / 4) ---------------------------
  enc <- ev %>% filter(!syn) %>% group_by(participant, codon, ref_aa, alt_aa, alt_codon, mut_class) %>% summarise(n = n(), .groups = "drop")
  multi <- enc %>% group_by(participant, codon, ref_aa, alt_aa) %>%
    summarise(n_encodings = sum(n >= A$min_seqs_per_encoding),
              n_A3_encodings = sum(n >= A$min_seqs_per_encoding & mut_class == "A3_GtoA"),
              encodings = paste0(alt_codon, "(n=", n, ",", mut_class, ")", collapse = "; "), .groups = "drop") %>%
    left_join(subs %>% select(participant, codon, ref_aa, alt_aa, label, bnab, in_escape, baseline_freq, peak_post, expanded),
              by = c("participant", "codon", "ref_aa", "alt_aa")) %>%
    mutate(newly_appearing = baseline_freq == 0, multiply_encoded = n_encodings >= 2)
  write_csv(multi, file.path(outd, "multiply_encoded_substitutions.csv"))
  me <- multi %>% filter(multiply_encoded, newly_appearing) %>% arrange(desc(in_escape), participant, codon)
  cat("\n---- Newly appearing amino acids with >=2 distinct nt encodings (each in >=", A$min_seqs_per_encoding, "sequences) ----\n")
  if (nrow(me)) print(as.data.frame(me[, c("participant", "label", "ref_aa", "alt_aa", "in_escape", "encodings", "n_A3_encodings")]), digits = 3) else cat("none\n")

  # ---- Test 1: A3 share among substitutions, escape vs other sites -----------------------
  t1 <- function(d, label) {
    cat("\n----", label, "----\n")
    if (nrow(d) == 0) { cat("no substitutions\n"); return(invisible(NULL)) }
    tab <- table(escape = factor(d$in_escape, c(TRUE, FALSE)), A3 = factor(d$route == "A3_GtoA", c(TRUE, FALSE)))
    print(tab); cat("Fisher exact (pooled):", paste(names(f <- fisher_or(tab)), signif(f, 3), collapse = "  "), "\n")
    arr <- table(factor(d$route == "A3_GtoA", c(TRUE, FALSE)), factor(d$in_escape, c(TRUE, FALSE)), d$participant)
    ok <- apply(arr, 3, function(x) all(rowSums(x) > 0) && all(colSums(x) > 0))
    if (sum(ok) >= 2) { mh <- tryCatch(mantelhaen.test(arr[, , ok, drop = FALSE], exact = TRUE), error = function(e) NULL)
      if (!is.null(mh)) cat("Mantel-Haenszel stratified by participant: OR =", signif(mh$estimate, 3), " p =", signif(mh$p.value, 3), "\n")
    } else cat("Stratified test skipped (too few informative participants)\n")
  }
  t1(subs %>% filter(expanded), "Test 1a. EXPANDED substitutions (rise >= 20 points; includes preexisting variants): share that are A3-attributable (escape vs other loci)")
  t1(subs %>% filter(new_expanded), "Test 1a-new. NEW expanded substitutions only (baseline <= 5%): share that are A3-attributable (escape vs other loci)")
  t1(subs %>% filter(n_total >= 2), "Test 1b. ALL recurrent substitutions (>=2 sequences)")

  # ---- Test 2: A3 context vs opportunity among single-nt G->A substitutions ---------------
  cat("\n---- Test 2. Among G->A substitutions, is the A3 (GRD) context more frequent than expected from the available sites",
      if (is.null(rates)) "(uniform rates)" else "(weighted by supplied mutation rates)", "? ----\n")
  opp <- opp %>% left_join(parts, by = "participant") %>% left_join(numbering_all[, c("participant", "codon", "hxb2_site", "label")], by = c("participant", "codon"))
  opp$in_escape <- flag_escape(opp)
  t2 <- bind_rows(lapply(list(escape = TRUE, non_escape = FALSE), function(flag) {
    d <- subs %>% filter(in_escape == flag, n_total >= 2, route %in% c("A3_GtoA", "other_GtoA"))
    o <- opp %>% filter(in_escape == flag)
    pe <- sum(o$opp_ga_a3) / (sum(o$opp_ga_a3) + sum(o$opp_ga_ctrl))
    k <- sum(d$route == "A3_GtoA"); n <- nrow(d)
    bt <- if (n > 0 && is.finite(pe)) binom.test(k, n, pe)$p.value else NA
    data.frame(site_class = ifelse(flag, "escape", "non-escape"), n_GtoA_substitutions = n, n_A3 = k,
               observed_A3_share = ifelse(n > 0, k / n, NA), expected_A3_share = pe, binom_p = bt)
  }))
  print(t2, digits = 3); write_csv(t2, file.path(outd, "test2_context_vs_opportunity.csv"))

  # ---- longitudinal summaries --------------------------------------------------------------
  tcs <- ev %>% filter(!syn) %>% left_join(m_all[, c("name", "timepoint")], by = "name") %>%
    group_by(participant, timepoint, name) %>%
    summarise(n_nonsyn = n(), n_nonsyn_A3 = sum(mut_class == "A3_GtoA"), .groups = "drop") %>%
    right_join(div[, c("participant", "name", "timepoint")], by = c("participant", "name", "timepoint")) %>%
    mutate(across(c(n_nonsyn, n_nonsyn_A3), ~ ifelse(is.na(.x), 0, .x))) %>%
    group_by(participant, timepoint) %>%
    summarise(n_seq = n(), mean_nonsyn_per_seq = mean(n_nonsyn), mean_A3_nonsyn_per_seq = mean(n_nonsyn_A3),
              frac_nonsyn_A3 = sum(n_nonsyn_A3) / max(sum(n_nonsyn), 1), .groups = "drop")
  write_csv(tcs, file.path(outd, "longitudinal_nonsyn_summary.csv"))
  cat("\n---- Longitudinal: nonsynonymous changes per sequence and A3 share ----\n"); print(as.data.frame(tcs), digits = 3)

  pdf(file.path(outd, "figures.pdf"), width = 10, height = 6)
  dv <- div %>% pivot_longer(c(nt_div, aa_div), names_to = "level", values_to = "divergence") %>%
    mutate(level = recode(level, nt_div = "nucleotide", aa_div = "amino acid"))
  print(ggplot(dv, aes(timepoint, 100 * divergence, colour = level)) + geom_jitter(width = .15, alpha = .2, size = .6) +
          stat_summary(fun = mean, geom = "line", linewidth = 1) + stat_summary(fun = mean, geom = "point", size = 2) +
          facet_wrap(~participant) + labs(x = paste("Timepoint (", CFG$timepoint_unit, ")"), y = "% divergence from baseline consensus", colour = NULL,
                                          title = "Longitudinal divergence of env", subtitle = tag))
  hmr <- m_all %>% select(participant, timepoint, rate_a3, rate_ctrl) %>%
    pivot_longer(c(rate_a3, rate_ctrl), names_to = "context", values_to = "rate") %>%
    mutate(context = recode(context, rate_a3 = "APOBEC context (GRD)", rate_ctrl = "control (GYN/GRC)"))
  print(ggplot(hmr, aes(factor(timepoint), 100 * rate, fill = context)) + geom_boxplot(outlier.size = .5) + facet_wrap(~participant, scales = "free_x") +
          labs(x = paste("Timepoint (", CFG$timepoint_unit, ")"), y = "% of baseline G's now A", fill = NULL,
               title = "G->A rate by dinucleotide context over time", subtitle = tag))
  # substitutions drawn: all EXPANDED ones, plus new substitutions at escape loci that stay below the expansion
  # threshold but reach >= plot_min_peak_escape (low-frequency escape, e.g. 3BNC117); only the participant's OWN timepoints are used
  plot_set <- subs %>% filter(expanded | (in_escape & (peak_post - baseline_freq) >= plot_thr)) %>%
    select(participant, codon, ref_aa, alt_aa, in_escape, route, label, expanded)
  tr <- plot_set %>% inner_join(denom, by = "participant") %>%
    left_join(sub_tp %>% select(participant, codon, ref_aa, alt_aa, timepoint, freq), by = c("participant", "codon", "ref_aa", "alt_aa", "timepoint")) %>%
    mutate(freq = ifelse(is.na(freq), 0, freq), sub = paste0(ref_aa, label, alt_aa), participant = factor(participant, levels = all_p))
  blank <- bind_rows(denom %>% transmute(participant = factor(participant, levels = all_p), timepoint, freq = 0),
                     denom %>% group_by(participant) %>% summarise(timepoint = min(timepoint), .groups = "drop") %>% transmute(participant = factor(participant, levels = all_p), timepoint, freq = 1))
  empty <- data.frame(participant = factor(setdiff(all_p, as.character(tr$participant)), levels = all_p))
  g <- ggplot(tr, aes(timepoint, freq, group = sub, colour = route, linetype = in_escape, alpha = expanded)) +
    geom_blank(data = blank, aes(timepoint, freq), inherit.aes = FALSE) + geom_line(linewidth = .7) + geom_point(size = 1.2) +
    facet_wrap(~participant, scales = "free_x", drop = FALSE) +
    scale_colour_manual(values = c(A3_GtoA = "firebrick", other_GtoA = "darkorange", `non-GtoA` = "steelblue"), drop = FALSE) +
    scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "dotted"), breaks = c("TRUE", "FALSE"), labels = c("escape locus", "other site")) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = .55), breaks = c("TRUE", "FALSE"), labels = c("expanded", "escape locus, below expansion threshold")) +
    labs(x = paste("Timepoint (", CFG$timepoint_unit, ")"), y = "Frequency among sequences", colour = "nt route", linetype = "site class", alpha = "drawn because",
         title = "Expanded amino-acid substitutions vs week-0 (cluster) consensus",
         subtitle = paste0(tag, " | expanded: rises >= ", 100 * EXP_INC, " points (incl. preexisting variants)\nalso shown: escape-locus substitutions rising >= ", 100 * plot_thr, " points"))
  if (nrow(empty)) g <- g + geom_text(data = empty, aes(x = -Inf, y = Inf, label = "no substitution reaches these thresholds"),
                                      inherit.aes = FALSE, hjust = -0.05, vjust = 1.6, size = 3.2, colour = "grey35")
  print(g)
  exp_sub <- subs %>% filter(expanded) %>% mutate(site_class = ifelse(in_escape, "escape locus", "other site"))
  b <- exp_sub %>% count(site_class, route)
  # the A3_GtoA substitutions themselves (written to CSV and printed beside the A3 bars)
  a3_list <- exp_sub %>% filter(route == "A3_GtoA") %>%
    mutate(substitution = paste0(ref_aa, label, alt_aa)) %>%
    arrange(site_class, participant, hxb2_site) %>%
    select(site_class, participant, bnab, substitution, label, hxb2_site, ref_aa, alt_aa, main_cluster, n_total, n_a3, baseline_freq, peak_post, peak_time, preexisting, a3_reachable)
  write_csv(a3_list, file.path(outd, "expanded_A3_GtoA_substitutions.csv"))
  cat("\n---- Expanded substitutions whose nucleotide route is A3_GtoA (escape locus vs other site) ----\n"); print(as.data.frame(a3_list), digits = 3)
  fmt_a3 <- function(cls) { d <- a3_list[a3_list$site_class == cls, ]
    if (!nrow(d)) return(paste0(cls, " - A3_GtoA substitutions:\nnone"))
    v <- paste0(d$substitution, " (", d$participant, ")"); nmax <- 30
    paste0(cls, " - A3_GtoA substitutions (n = ", length(v), "):\n",
           paste(strwrap(paste0(paste(head(v, nmax), collapse = ", "), if (length(v) > nmax) paste0(", ... +", length(v) - nmax, " more (see CSV)") else ""), 40), collapse = "\n")) }
  a3_txt <- data.frame(x = 2.65, y = c(1, 0.5), lab = c(fmt_a3("escape locus"), fmt_a3("other site")))
  if (nrow(b) > 0) print(ggplot(b, aes(factor(site_class, levels = c("escape locus", "other site")), n, fill = route)) + geom_col(position = "fill") +
                           geom_text(aes(label = n), position = position_fill(vjust = .5)) +
                           geom_text(data = a3_txt, aes(x = x, y = y, label = lab), inherit.aes = FALSE, hjust = 0, vjust = 1, size = 3.1, colour = "firebrick", lineheight = .95) +
                           scale_x_discrete(expand = expansion(add = c(.6, 4.2))) +
                           scale_fill_manual(values = c(A3_GtoA = "firebrick", other_GtoA = "darkorange", `non-GtoA` = "steelblue")) +
                           labs(x = NULL, y = "Proportion of expanded substitutions", fill = "nt route", title = "Nucleotide route of expanded substitutions",
                                subtitle = paste0(tag, "\nred text = the A3_GtoA substitutions (amino acid at HXB2 site; participant)")))
  dev.off()
  invisible(list(subs = subs, esc_tab = esc_tab))
}

res_main <- run_analysis(FALSE, "main_excl_hypermutated")
res_sens <- run_analysis(TRUE,  "sensitivity_incl_hypermutated")
