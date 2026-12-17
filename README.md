# APOBEC3 G→A mutations vs. bNAb escape in longitudinal HIV env sequences

Built around Romero et al. 2026, *PNAS* 123:e2524021123 (SMRT-UMI env sequences from 10-1074 and
3BNC117 monotherapy trials; GenBank PX290569–PX297297). Question: do APOBEC3-type G→A mutations
contribute to the env amino-acid changes at bNAb escape loci?

## Pipeline

| Step | Script | What it does |
|---|---|---|
| −1 | `00_fetch_genbank_metadata.R` | Optional: pulls GenBank metadata + ORIGIN sequences for PX290569–PX297297 and writes `sequence_metadata.csv` |
| −0.5 | `00b_make_alignments.R` | Optional: codon-aligns the GenBank sequences per participant, anchored on the week-0 consensus (HXB2 row kept for numbering) |
| 0 | `00_install_lassie_patched.R` | One-time install of LASSIE, patched for R ≥ 4.2 (the 2019 code errors on modern R) |
| 1 | `01_qc_align.R` | Removes sequences with deletions or insertions > 3% of env (paper's rule), frameshifts, premature stops, ambiguous bases, low coverage; indels are measured against the day-0 consensus |
| 1b | `01b_cluster_baseline.R` | Clusters the week-0 sequences (DBSCAN on a G→A-excluded distance, as `parallel_clustering.py`) and builds one consensus per cluster; later sequences are assigned to the nearest week-0 cluster. All later steps use the consensus of each sequence's own cluster as reference |
| 2 | `02_hypermut.R` | HYPERmut2-style test (GRD vs GYN/GRC, Fisher exact) vs. day-0 consensus; flags hypermutants; writes input files for the LANL web tool |
| 3 | `03_lassie.R` | LASSIE per participant: loss of the day-0 residue (cutoff 40% for 10-1074, 5% for 3BNC117, as in the paper), selected sites, representative sequences, variant-frequency plots |
| 4 | `04_apobec_vs_escape.R` | Classifies every nonsynonymous change by nucleotide route; compares escape loci with other sites; multiply-encoded amino acids; longitudinal summaries |
| 5 | `05_highlighter_plot.R` | Highlighter plots of nucleotide differences from the (cluster) consensus, A3 context coloured |
| 6 | `06_cluster_env.R` | Standalone version of the week-0 clustering for one aligned FASTA (explore eps / k) |
| 7 | `07_structure_3bnc117.R` | Optional: maps A3_GtoA-attributed expanded substitutions onto the 3BNC117–gp120 structure (PDB 4JPV) |

`run_all.R` runs steps 1, 1b, 2, 3 and 4; steps 5–7 are run separately. Edit **`config.R`** only.


## Step −1 (optional): build `sequence_metadata.csv` from GenBank — `00_fetch_genbank_metadata.R`

Downloads records PX290569–PX297297 via NCBI E-utilities (batched, cached in `data/genbank_raw/`, resumable) and
extracts **all** metadata: every `Key :: Value` pair in the structured COMMENT (e.g. `Patient cohort :: MCA-885`,
`Patient code :: 1HC3`; also read from `/note` if that is where they are), every `source` qualifier
(`collection_date`, `note`, isolate, host, country, …), CDS fields, and the **ORIGIN sequence**.

```bash
NCBI_API_KEY=<key> NCBI_EMAIL=<you@inst.edu> Rscript 00_fetch_genbank_metadata.R   # key/email optional but faster/polite
GB_FILE=records.gb Rscript 00_fetch_genbank_metadata.R                               # or parse a GenBank file you saved
```
Writes to `data/`: `sequence_metadata.csv` (pipeline input; columns of the template, including `origin_sequence`),
`genbank_metadata_full.csv` (everything), `genbank_env_sequences_unaligned.fasta`, `participants_from_genbank.csv`
(bNAb inferred from the trial cohort: MCA-885 → 10-1074, MCA-835 → 3BNC117, per the paper's Methods).

* `timepoint` = weeks (or days, per `config.R`) since each participant's **earliest** collection date. The script
  prints the day offsets per participant: check that the earliest sample is the pre-infusion day 0 and that nominal
  weeks (1, 4, 8…) are sensible; otherwise edit `timepoint` by hand.
* The pipeline matches your alignment's sequence names to the metadata by exact name, or by an accession embedded
  in the name (e.g. `PX290969.1_clone3`).
* **Tested only on a mock GenBank file** in the standard flat-file layout: my sandbox cannot reach NCBI, so
  the download step and your real records' exact field names are untested. If a field comes out empty, look
  at `genbank_metadata_full.csv` (all `Key :: Value` pairs become columns) or send me one raw record.
* Set `GB$include_sequence_in_metadata <- FALSE` to leave the sequence out of `sequence_metadata.csv` (smaller file).

## Step −0.5: build the per-participant codon alignments — `00b_make_alignments.R`

Turns `data/genbank_env_sequences_unaligned.fasta` + `data/sequence_metadata.csv` into
`data/alignments/<participant>.fasta`, which is what step 1 reads. Each alignment contains:

* **`BASELINE_CONSENSUS`: the REFERENCE the alignment is anchored on = the participant's week-0 (earliest
  timepoint) consensus**, built per codon column from the baseline sequences (majority amino acid, most common
  codon for it; columns with >50% gaps are gaps; anything outside the HXB2 env span is dropped). Its span
  defines the env ORF, "env length" for the 3% indel rule and coverage; it is also the baseline reference for the
  hypermutation test, LASSIE and the codon-change calls (steps 1–4). Columns where it is a gap are insertions
  relative to the participant's own baseline virus.
* **`HXB2`**: kept only to give every column an HXB2 number (your escape sites are in HXB2 coordinates).
  Columns that are gaps in HXB2 are labelled `<site>_ins<k>` (e.g. `459_ins1`); columns present in HXB2 but absent
  from the participant's virus stay as all-gap columns so numbering remains correct.
* the sequences (names = accession.version).

The week-0 consensus is the **first record** of every `data/alignments/<participant>.fasta` (aligned, gapped) and is also saved
ungapped as stand-alone files in `data/alignments/consensus/` (`<participant>_week0_consensus_nt.fasta` and `_aa.fasta`,
plus `week0_consensus_all_participants_nt/aa.fasta`). The script checks the written file and stops if the row is missing.
**All scripts depend on each other: always replace the whole folder (keeping `data/`) when updating; an old `config.R`
or `functions.R` next to a new `00b_make_alignments.R` is the usual reason for a missing consensus row.**

How: (i) HXB2 env (K03455.1, nt 6225–8795) is downloaded if `data/hxb2_env_nt.fasta` is absent and sanity-checked;
(ii) each sequence's reading frame comes from the GenBank CDS annotation (else inferred: fewest stops, either strand);
(iii) proteins are aligned (HXB2 + intact sequences first, then sequences with premature stops are added so
junk cannot distort the alignment) and the original codons are threaded back; (iv) the baseline consensus row is
computed from the aligned baseline sequences. Step 1 later prunes codon columns that are empty in the reference, in
HXB2 and in every QC-passing sequence (junk from defective reads), keeping real insertions.
`ALIGN_REFERENCE=hxb2` reverts to an HXB2-anchored alignment (then set `reference_name = NULL` in `config.R` or
simply leave it: with no reference row the pipeline falls back to the HXB2 span and a baseline consensus).

```r
Sys.setenv(ALIGN_PARTICIPANTS = "1HC3")   # optional: try one participant first
source("00b_make_alignments.R")
Sys.unsetenv("ALIGN_PARTICIPANTS")        # then run all participants
source("00b_make_alignments.R")
```
* Engine (`ALIGN_ENGINE`, default `auto`):
  * **`mafft`**: used automatically if MAFFT is installed (or `MAFFT_PATH=/path/to/mafft` is set). Best for the
    hypervariable loops; tested here.
  * **`star`**: used automatically if MAFFT is absent. **Pure R.** Needs `pwalign` on recent Bioconductor
    (`BiocManager::install("pwalign")`; Biostrings ≥ 2.77.1 moved `pairwiseAlignment()` there; older Biostrings needs nothing). It builds the
    participant's week-0 consensus protein, then aligns every sequence pairwise to it (global, BLOSUM62, gap
    open 12 / extend 1); insertions relative to the consensus are left-justified in shared slots. Tested here; about
    0.05 s per env-length sequence (roughly 5–6 min for all ~7,000). Because each sequence is aligned only to the
    consensus, *different* insertions in the same loop are not aligned with each other: check V1/V2, V4 and V5.
  * **`decipher`**: `DECIPHER::AlignTranslation` (`BiocManager::install("DECIPHER")`); *not tested here*.
* **The reference is computed before QC** from all baseline sequences, including any later removed;
  with the usual dozens of baseline sequences, a few defective ones do not change a majority consensus.
* **Inspect the hypervariable loops (V1/V2, V4, V5)** in AliView or similar (the paper hand-edited its MUSCLE
  alignments): misaligned loops create spurious "mutations".
* `alignment_report.csv`: per participant, sequences, baseline sequences, reference length (codons), alignment width,
  frames from annotation vs inferred, sequences with internal stops.

## Plot: nucleotide differences from the week-0 consensus — `05_highlighter_plot.R`

Highlighter-style figure for one participant: a row per sequence, a tick at every difference from the week-0
consensus (the alignment's `BASELINE_CONSENSUS` row), rows grouped by timepoint and clustered within a timepoint so
lineages sharing mutations sit together; escape loci (HXB2 numbering) shaded and labelled.
```r
Sys.setenv(PLOT_PARTICIPANT = "1HC3"); source("05_highlighter_plot.R")
```
Writes `results/05_plots/<P>_highlighter_bases.png/.pdf` (ticks coloured by nucleotide) and
`<P>_highlighter_apobec.png/.pdf` (APOBEC3-context G→A red, control-context G→A orange, other substitutions blue),
plus `<P>_mismatch_summary.csv` and a per-timepoint table. Options: `PLOT_ONLY_QC_PASS="TRUE"` (hide sequences that failed
step 1), `PLOT_REGION="260-480"` (zoom, HXB2 aa), `PLOT_ORDER="cluster"|"mismatches"|"name"`,
`PLOT_XAXIS="aa"|"nt"|"genome"` (axis labels: HXB2 aa numbers (default), HXB2 env nucleotide positions, or HXB2 genome
coordinates; ticks are always single alignment nucleotides; escape-locus labels stay in aa numbers).

## Your inputs (`data/`)

1. `alignments/*.fasta`: **per-participant codon alignments, each with an `HXB2` env row** (for numbering) and,
   normally, a `BASELINE_CONSENSUS` reference row (made by step −0.5). One file per participant or several per file.
2. Sequence identity: either name sequences `participant|timepoint|seq_id`, or (GenBank accessions) fill
   `sequence_metadata.csv` (`name,participant,timepoint`; see the `.TEMPLATE`). Timepoints are numeric weeks;
   day 0 is the baseline.
3. `participants.csv` (**pre-filled** with the paper's 11 + 9 participants), `escape_sites.csv`
   (**pre-filled, see caveat below**).
4. Optional `mutation_rates.csv` (`from,to,rate`): nucleotide-specific rates such as Zanini et al. 2017
   (the paper's mutation-rate source). Copy the `.TEMPLATE` and fill it. Without it, all single-nt
   substitutions are treated as equally likely.

**Escape-loci caveat.** 10-1074 loci (325, 332, 334 primary; 328, 406 additional) come from the paper's text.
3BNC117 loci were read from the text and Figs. 4A/5 and are a union across participants, so check them against
SI Appendix Tables S9–S10 (the paper's five unplotted loci 90, 97, 145, 706, 754 are not included). Use the
optional `participant` column to make a locus participant-specific. Insertion columns relative to HXB2
(the paper's "459+") are `459_ins1`, `459_ins2`, …

## Run

```bash
Rscript 00_install_lassie_patched.R      # once
Rscript run_all.R
```
Smoke test on synthetic data (planted APOBEC mutations, hypermutants, indels, stops, a multiply-encoded site):
```bash
HIV_DATA_DIR=data_test HIV_OUT_DIR=results_test Rscript 00_simulate_test_data.R
HIV_DATA_DIR=data_test HIV_OUT_DIR=results_test Rscript run_all.R
```
Packages: Biostrings (+ pwalign for the `star` aligner with Biostrings ≥ 2.77.1), dplyr, tidyr, ggplot2, readr, seqinr, pixmap, shiny (LASSIE imports).

## Troubleshooting

* `unable to find an inherited method for function 'first'` (or a similar error from `count`, `desc`, `rename`, `slice`, `select`):
  a Bioconductor package masked a dplyr function. Fixed in `functions.R` (dplyr verbs are pinned); replace the whole folder
  with the latest zip, restart R (Session → Restart R) and re-run the failing step.
* `Rscript ...` lines are for a terminal; in the RStudio Console use `source("script.R")`.

## Reading the results (`results/04_apobec_escape/main_excl_hypermutated/`)

* `escape_site_substitutions.csv`: key table: per substitution at an escape locus, frequency over time, whether it
  expanded, its nucleotide route, and whether it is *reachable* by a single APOBEC-context G→A.
* `multiply_encoded_substitutions.csv` / `summary.txt`: newly appearing amino acids made by ≥2 different nt
  encodings (the paper's recurrence criterion), with the route of each encoding.
* `summary.txt`: Test 1 (A3 share at escape loci vs. elsewhere; Fisher + Mantel–Haenszel across participants) and
  Test 2 (is the GRD context over-represented among G→A substitutions relative to available sites).
* `sensitivity_incl_hypermutated/`: same, keeping hypermutated sequences.

## What the paper implies for your hypothesis (a prior, to be checked in your data)

From the codons labelled in the paper's Fig. 3A (AGT at 334, AAC at 332, GAT/GAC at 325):
* N332 loss mutations start from AAC/AAT, which contain no G, so they cannot arise by G→A at 332.
* S334N (the favoured 10-1074 change) is a G→A, but G is followed by T/C, i.e. the *control* context, not GRD.
  A G→A alone therefore isn't evidence of APOBEC3; that is exactly what the control-context comparison is for.
* Only D325N from GAT lies in a GRD context, and the paper highlights D325E (GAA/GAG, not G→A).
So APOBEC3 may explain little at the 10-1074 loci; 3BNC117 is more open. Please verify with your data.

## Caveats you should state

* **HYPERmut2 is re-implemented**, not called (LANL has no API). Logic follows Rose & Korber 2000; confirm a few
  sequences with `02_hypermut/lanl_web_input/`. Uncorrected p < 0.05 flags ~5% of non-hypermutated sequences by
  chance; set `p_adjust = "BH"` for stricter calling.
* **Attribution is statistical.** G→A in GRD is *consistent with* APOBEC3; RT errors also favour G→A. Test 2, the
  control context and (optionally) supplied mutation rates address this; none proves causation.
* Hypermutated genomes are usually defective, so the main analysis excludes them. If A3 helps escape in
  replicating virus, it acts through sub-lethal, non-hypermutating mutagenesis.
* Sequences within a lineage are not independent. Substitutions are counted once per participant; true
  independent origins need the paper's lineage/haplotype-network approach (their Fig. 3).
* The week-0 consensus (the alignment reference) replaces LASSIE's "transmitted founder"; "loss" means loss of the day-0 residue.
* The paper restricted selection scans to ≤ week 8 (`max_timepoint = 8` in `config.R`); later timepoints include reversion.

## Week-0 cluster consensus (step 01b)
`01b_cluster_baseline.R` runs right after 01 QC. It clusters each participant's week-0 sequences (QC-passed; G->A differences
excluded from the distance; DBSCAN as in `parallel_clustering.py`, or Ward with `cluster$method = "hclust"`), builds one
consensus per cluster and assigns every later sequence to its nearest week-0 cluster. All later steps use the consensus of
each sequence's own cluster as its reference: 02 hypermutation test, 03 LASSIE (one run per cluster; clusters with fewer than
`lassie$min_cluster_baseline` week-0 sequences or a single timepoint are skipped), 04 A3 vs escape, 05 highlighter plots
(`PLOT_REF = "pooled"` restores the single consensus). Settings: `CFG$cluster` in `config.R` (`enabled = FALSE` or K = 1 =
one pooled consensus). Check `results/01b_cluster/eps_scan_<participant>.csv`, `cluster_summary.csv` and `cluster_overview.pdf`
and set `cluster$eps = list("<participant>" = value)` where the automatic choice looks wrong.
Run order: 01 -> 01b -> 02 -> 03 -> 04 (`source("run_all.R")`), then 05.

## 3BNC117 structure screen (07_structure_3bnc117.R)
Maps the expanded A3_GtoA substitutions (escape-locus and other-site) of the 3BNC117 participants onto the 3BNC117-gp120
structure (PDB 4JPV): distance to the Fab, contact/second-shell/distal, CD4-binding-site region, sequon gain/loss, charge/volume
change. Needs `results/04_apobec_escape/<run>/expanded_A3_GtoA_substitutions.csv` (re-run 04 once). Hypothesis-generating only;
`mutants_to_test.csv` lists single mutants for TZM-bl 3BNC117 neutralization. `view_in_pymol.pml` colours the sites on the structure.
