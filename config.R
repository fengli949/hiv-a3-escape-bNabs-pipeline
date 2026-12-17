# =============================================================================
# config.R  -- edit this file, nothing else, to adapt the pipeline to your data
# Defaults follow Romero et al. 2026 PNAS (10-1074 / 3BNC117 SMRT-UMI env data).
# =============================================================================
DATA_DIR <- Sys.getenv("HIV_DATA_DIR", "data")
OUT_DIR  <- Sys.getenv("HIV_OUT_DIR",  "results")

CFG <- list(
  # ---- inputs ---------------------------------------------------------------
  # Codon-aligned nucleotide env alignments, each containing a row named HXB2
  # (as in the paper: aligned per participant to HXB2 with MUSCLE/AliView).
  # Either ONE FILE PER PARTICIPANT or one file with several participants.
  # A glob pattern is accepted.
  input_alignments  = file.path(DATA_DIR, "alignments", "*.fasta"),
  hxb2_name         = "HXB2",              # kept in every alignment for HXB2 NUMBERING of columns
  # Row holding the REFERENCE the alignment is anchored on: the participant's baseline
  # (week 0) consensus, written by 00b_make_alignments.R. Its span defines the env ORF,
  # "env length" (3% indel rule), coverage, and it is the baseline reference for the
  # hypermutation test, LASSIE and the codon-change calls. NULL/absent = fall back to the
  # HXB2 span and a consensus computed from the baseline sequences.
  reference_name    = "BASELINE_CONSENSUS",
  # Map sequence names -> participant & timepoint. EITHER provide a CSV with
  # columns  name,participant,timepoint  (names exactly as in the FASTA headers;
  # use this for GenBank-style names) OR leave the file absent and name the
  # sequences  participant|timepoint|seq_id.
  metadata_csv      = file.path(DATA_DIR, "sequence_metadata.csv"),
  header_fields     = c("participant", "timepoint", "seq_id"),
  header_sep        = "|",
  participants_csv  = file.path(DATA_DIR, "participants.csv"),    # participant,bnab
  # escape/contact loci, HXB2 gp160 numbering. Columns: bnab,site[,participant]
  # (participant blank = locus applies to every participant on that bNAb).
  # Insertion columns relative to HXB2 (the paper's "459+") are written 459_ins1.
  escape_sites_csv  = file.path(DATA_DIR, "escape_sites.csv"),
  # OPTIONAL nucleotide-specific mutation rates (columns from,to,rate), e.g. from
  # Zanini et al. 2017 (the paper's ref. 80). Absent = all substitutions equally likely.
  mutation_rates_csv = file.path(DATA_DIR, "mutation_rates.csv"),
  timepoint_unit    = "weeks",   # "weeks" or "days" (labels only; timepoints are numeric)
  # Use only timepoints <= this (the paper's selection scans used data through week 8,
  # while therapeutic bNAb concentrations persist). NULL = use all.
  max_timepoint     = NULL,

  # ---- 01 QC (defaults mirror the paper's filters) -----------------------------
  qc = list(
    max_nonACGT_frac   = 0.01,   # max fraction of ambiguous bases
    min_coverage       = 0.90,   # min fraction of HXB2 columns with sequence
    max_del_frac       = 0.03,   # paper: exclude internal deletions > 3% of env
    max_ins_frac       = 0.03,   # paper: exclude insertions > 3% of env
    max_indel_events   = NULL,   # optional extra rule: max number of indel events (NULL = off)
    allow_frameshift   = FALSE,  # drop sequences with any indel run not divisible by 3
    max_internal_stops = 0       # premature stop codons tolerated
  ),

  # ---- 02 HYPERmut2-style test ---------------------------------------------
  hypermut = list(
    p_cut = 0.05, alternative = "greater",
    p_adjust = "none",           # "none" mimics the LANL tool; "BH" is stricter
    exclude_hypermutated = TRUE  # excluded from main analysis, kept in a sensitivity run
  ),

  # ---- 03 LASSIE ------------------------------------------------------------
  # % loss of the baseline (day 0) residue to call a site selected. The paper used
  # >40% for 10-1074 and >5% for 3BNC117 (day 0 majority amino acid loss).
  lassie = list(
    tf_loss_cutoff    = c("10-1074" = 40, "3BNC117" = 5),
    default_cutoff    = 40,
    frequency_when_up = 10,
    run_swarmset      = TRUE,
    # paper's site eligibility: <10% gaps and day-0 majority allele >= 50%
    max_gap_frac = 0.10, min_day0_majority = 0.50,
    min_cluster_baseline = 10      # a week-0 cluster needs >= this many week-0 sequences (and 2 timepoints) to get its own LASSIE run
  ),

  # ---- 04 APOBEC vs escape --------------------------------------------------
  analysis = list(
    expanded_min_peak_freq = 0.20, # substitution must reach this frequency post-baseline
    expanded_min_increase  = 0.20, # ...and rise by at least this much (frequency points) from baseline to its post-baseline peak
                                   # (so variants PREEXISTING at 20-30% that then expand are included)
    baseline_max_freq      = 0.05, # baseline frequency above this = 'preexisting' (flag only; new_expanded = not preexisting)
    min_seqs_per_timepoint = 3,    # paper's MPL used > 3 sequences per timepoint
    min_seqs_per_encoding  = 2,    # multiply-encoded: each encoding seen in >= 2 sequences
    # trajectory figure only: also draw NEW substitutions at escape loci that peak below the expansion threshold
    # but at >= this frequency (low-frequency escape, e.g. 3BNC117). Does not affect the tests.
    plot_min_peak_escape   = 0.05
  ),

  # ---- 01b week-0 clustering -> cluster-specific reference consensus ---------------------
  # Only week-0 sequences are clustered (G->A differences excluded from the distance, as in
  # parallel_clustering.py). Mutations at later weeks are called against the consensus of the
  # cluster each sequence is closest to. enabled = FALSE (or K = 1) = one pooled week-0 consensus.
  cluster = list(
    enabled = TRUE,
    method  = "dbscan",            # "dbscan" (eps scan, as the Python script) or "hclust" (Ward, k = 2..6)
    exclude_ga = TRUE,             # G->A differences do not count in the distance
    min_pts = 2,                   # DBSCAN minPts (= sklearn min_samples)
    eps_list = c(0.0004, 0.0008, 0.0012, 0.0016, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008,
                 0.009, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06),   # fraction of sites; python list + finer values
    eps = "auto",                  # "auto" picks the setting giving k_target clusters; or a number, or a named list:
                                   #   eps = list("2E3" = 0.0016, "1HC3" = 0.005)   (for hclust: the number of clusters k)
    k_target = c(3, 4),            # wanted number of clusters (of >= min_cluster_size sequences)
    min_cluster_size = 5,          # smaller clusters / DBSCAN noise are merged into the nearest cluster
    assign_noise = TRUE,
    min_baseline_seqs = 30,        # fewer usable week-0 sequences -> pooled consensus (K = 1)
    gap_frac = 0.5                 # consensus codon is a gap if > this fraction of cluster members have a gap
  ),

  # baseline = earliest timepoint per participant (day 0). Override with a named list.
  baseline_timepoint = NULL
)
