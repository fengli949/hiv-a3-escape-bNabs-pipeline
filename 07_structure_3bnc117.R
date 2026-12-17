#!/usr/bin/env Rscript
# =============================================================================
# 07_structure_3bnc117.R
# Do the A3_GtoA-attributed expanded substitutions at "other sites" (outside the known escape loci)
# plausibly alter 3BNC117 binding?  Structure-based triage on the 3BNC117-gp120 complex (PDB 4JPV):
#
#   * where is each substitution relative to the antibody (min. distance to any Fab atom,
#     number of Fab atoms within 4 and 8 A; direct contact <= 4 A, second shell <= 8 A, distal > 8 A)
#   * percentile of that distance among ALL gp120 residues in the structure (is the site unusually close?)
#   * CD4-binding-site region it falls in (approximate HXB2 ranges, editable below)
#   * N-glycosylation sequon (N-X-S/T) created or destroyed, from the participant's cluster consensus
#   * change in charge, volume and hydropathy
#   * escape-locus substitutions of the same antibody are analysed side by side as the positive control
# This is a HYPOTHESIS-GENERATING screen. Only neutralization of site-directed mutants (TZM-bl) shows
# whether binding / sensitivity actually changes (suggested mutant list is written out).
#
# Input : results/04_apobec_escape/<main_excl_hypermutated|sensitivity_incl_hypermutated>/expanded_A3_GtoA_substitutions.csv
#         (written by 04_apobec_vs_escape.R; re-run 04 once if the file is missing)
#         the 3BNC117-gp120 structure: downloaded from RCSB (4JPV) on first use, or a local file
# Usage in RStudio (working directory = pipeline folder):
#   Sys.setenv(HIV_OUT_DIR = "results"); source("07_structure_3bnc117.R")
# Options (environment variables):
#   STRUCT_RUN   = "main_excl_hypermutated" (default) or "sensitivity_incl_hypermutated"
#   STRUCT_PDB   = local PDB file (default: download 4JPV into <results>/07_structure/)
#   STRUCT_BNAB  = antibody label in participants.csv (default "3BNC117")
#   STRUCT_GP120_CHAIN / STRUCT_AB_CHAINS = chain IDs if the automatic detection is wrong (e.g. "G" and "H,L")
#   STRUCT_CSV   = another CSV with columns site_class, participant, substitution, label, ref_aa, alt_aa, bnab
# Outputs in <results>/07_structure/: site_structure_table.csv, distance_plot.pdf,
#   mutants_to_test.csv, view_in_pymol.pml
# =============================================================================
source("config.R"); source("functions.R")
env <- function(k, d) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else d }
RUN   <- env("STRUCT_RUN", "main_excl_hypermutated")
BNAB  <- env("STRUCT_BNAB", "3BNC117")
PDBID <- env("STRUCT_PDB_ID", "4JPV")
out   <- dir_create(OUT_DIR, "07_structure")
csv   <- env("STRUCT_CSV", file.path(OUT_DIR, "04_apobec_escape", RUN, "expanded_A3_GtoA_substitutions.csv"))
if (!file.exists(csv)) stop("Missing ", csv, "\nRe-run 04_apobec_vs_escape.R (it writes this file), or set STRUCT_CSV.")
CONTACT_A <- 4; SHELL_A <- 8

# approximate HXB2 regions of the CD4-binding-site epitope (edit if you prefer other boundaries)
regions <- data.frame(region = c("loop D (C3)", "CD4-binding loop (C3-beta20/21)", "beta23-V4 / beta24 (C4)", "V5 / beta24-alpha5"),
                      from = c(275, 364, 420, 455), to = c(283, 373, 435, 472))
which_region <- function(x) { r <- regions$region[x >= regions$from & x <= regions$to]; if (length(r)) r[1] else "-" }

# ---- substitutions ---------------------------------------------------------------------------------
sb <- read_csv(csv, show_col_types = FALSE, col_types = cols(.default = "c"))
sb <- sb[sb$bnab == BNAB, , drop = FALSE]
if (!nrow(sb)) stop("No ", BNAB, " rows in ", csv, ". Antibodies present: ", paste(unique(read_csv(csv, show_col_types = FALSE)$bnab), collapse = ", "))
sb$site <- as.integer(gsub("[^0-9]", "", sb$hxb2_site)); sb$icode <- sub("^[0-9]+", "", sb$label)   # insertion letter, if any
message(nrow(sb), " expanded A3_GtoA substitution(s) in ", BNAB, " participants: ",
        paste(names(table(sb$site_class)), table(sb$site_class), sep = " = ", collapse = "; "))

# ---- structure ----------------------------------------------------------------------------------------
pdb <- env("STRUCT_PDB", file.path(out, paste0(PDBID, ".pdb")))
if (!file.exists(pdb)) {
  message("Downloading ", PDBID, " from RCSB ...")
  ok <- tryCatch(download.file(paste0("https://files.rcsb.org/download/", PDBID, ".pdb"), pdb, quiet = TRUE, mode = "wb"), error = function(e) 1)
  if (!file.exists(pdb) || !identical(as.integer(ok), 0L)) stop("Could not download the structure. Download ", PDBID, ".pdb from rcsb.org, then Sys.setenv(STRUCT_PDB = \"<path>\")")
}
ln <- readLines(pdb); ln <- ln[substr(ln, 1, 6) == "ATOM  " & substr(ln, 77, 78) != " H" & !grepl("^\\s*H", substr(ln, 13, 14))]
at <- data.frame(name = trimws(substr(ln, 13, 16)), alt = substr(ln, 17, 17), res = trimws(substr(ln, 18, 20)), chain = substr(ln, 22, 22),
                 resno = as.integer(substr(ln, 23, 26)), icode = trimws(substr(ln, 27, 27)),
                 x = as.numeric(substr(ln, 31, 38)), y = as.numeric(substr(ln, 39, 46)), z = as.numeric(substr(ln, 47, 54)), stringsAsFactors = FALSE)
at <- at[at$alt %in% c(" ", "A"), ]
xyz <- as.matrix(at[, c("x", "y", "z")])
dmin_to <- function(A, B) { # min distance from each row of A to the set B (both n x 3)
  vapply(seq_len(nrow(A)), function(i) sqrt(min((B[, 1] - A[i, 1])^2 + (B[, 2] - A[i, 2])^2 + (B[, 3] - A[i, 3])^2)), numeric(1)) }

# chains: gp120 = chain with residue numbers > 300 (Fab residue numbers stay < ~250); antibody = chains touching it
chs <- split(seq_len(nrow(at)), at$chain)
user_g <- env("STRUCT_GP120_CHAIN", ""); user_ab <- env("STRUCT_AB_CHAINS", "")
if (nzchar(user_g)) { g_chain <- user_g; ab_chains <- strsplit(user_ab, ",")[[1]]
} else {
  g_cand <- names(chs)[sapply(chs, function(i) max(at$resno[i]) > 300 & length(unique(at$resno[i])) > 150)]
  if (!length(g_cand)) stop("No gp120 chain detected (set STRUCT_GP120_CHAIN / STRUCT_AB_CHAINS). Chains: ", paste(names(chs), collapse = ","))
  best <- NULL
  for (g in g_cand) {            # pick the gp120 copy with the most antibody contacts
    others <- setdiff(names(chs), g)
    nc <- sapply(others, function(o) { A <- xyz[chs[[o]], , drop = FALSE]; G <- xyz[chs[[g]], , drop = FALSE]
      sub <- A[sample.int(nrow(A), min(nrow(A), 600)), , drop = FALSE]; sum(dmin_to(sub, G) < 5) })
    tot <- sum(nc[nc > 5]); if (is.null(best) || tot > best$tot) best <- list(g = g, ab = names(nc)[nc > 5], tot = tot)
  }
  g_chain <- best$g; ab_chains <- best$ab
}
message("gp120 chain: ", g_chain, ";  antibody chain(s): ", paste(ab_chains, collapse = ", "))
if (!length(ab_chains)) stop("No antibody chain in contact with gp120 found - set STRUCT_AB_CHAINS.")
G  <- at[at$chain == g_chain, ]; AB <- xyz[at$chain %in% ab_chains, , drop = FALSE]

# per-residue distance to the antibody for every gp120 residue (background + sites)
G$rid <- paste0(G$resno, G$icode)
Gx <- as.matrix(G[, c("x", "y", "z")])
d_atom <- dmin_to(Gx, AB)
n4 <- vapply(seq_len(nrow(Gx)), function(i) sum(((AB[, 1] - Gx[i, 1])^2 + (AB[, 2] - Gx[i, 2])^2 + (AB[, 3] - Gx[i, 3])^2) < CONTACT_A^2), numeric(1))
res_tab <- data.frame(rid = unique(G$rid))
res_tab$resno <- G$resno[match(res_tab$rid, G$rid)]; res_tab$icode <- G$icode[match(res_tab$rid, G$rid)]
res_tab$resn <- G$res[match(res_tab$rid, G$rid)]
res_tab$min_dist <- as.numeric(tapply(d_atom, G$rid, min)[res_tab$rid])
res_tab$n_ab_atoms_4A <- as.numeric(tapply(n4, G$rid, sum)[res_tab$rid])
bg <- res_tab$min_dist

# ---- sequence / physico-chemical features ---------------------------------------------------------------------
three2one <- c(ALA="A",ARG="R",ASN="N",ASP="D",CYS="C",GLN="Q",GLU="E",GLY="G",HIS="H",ILE="I",LEU="L",LYS="K",MET="M",PHE="F",PRO="P",SER="S",THR="T",TRP="W",TYR="Y",VAL="V")
kd  <- c(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
vol <- c(A=88.6,R=173.4,N=114.1,D=111.1,C=108.5,Q=143.8,E=138.4,G=60.1,H=153.2,I=166.7,L=166.7,K=168.6,M=162.9,F=189.9,P=112.7,S=89.0,T=116.1,W=227.8,Y=193.6,V=140.0)
chg <- c(K=1, R=1, D=-1, E=-1, H=0.1)
charge <- function(a) ifelse(a %in% names(chg), chg[a], 0)
sequon <- function(aa, i) { # is residue i part of an N-X-[ST] sequon (X != P)?
  n <- length(aa); chk <- function(j) j >= 1 && j + 2 <= n && aa[j] == "N" && aa[j + 1] != "P" && aa[j + 2] %in% c("S", "T")
  any(sapply(max(1, i - 2):i, chk)) }
f_hm <- file.path(OUT_DIR, "02_hypermut", "hypermut_data.rds")
AL <- if (file.exists(f_hm)) readRDS(f_hm)$AL else NULL
sequon_change <- function(p, lab, k, ref_aa, alt_aa) {
  if (is.null(AL) || is.null(AL[[p]]) || is.null(AL[[p]]$numbering)) return(NA_character_)
  a <- AL[[p]]; ref <- if (!is.null(a$refs) && as.character(k) %in% rownames(a$refs)) a$refs[as.character(k), ] else a$ref
  aa <- codon_to_aa(matrix(codon_matrix(matrix(ref, nrow = 1))[1, ], nrow = 1))[1, ]
  ci <- which(a$numbering$label == lab); if (length(ci) != 1) return(NA_character_)
  keep <- which(aa != "-"); pos <- match(ci, keep); if (is.na(pos)) return(NA_character_)
  s0 <- aa[keep]; s1 <- s0; s1[pos] <- alt_aa
  b <- sequon(s0, pos); a1 <- sequon(s1, pos)
  if (b && !a1) "sequon lost" else if (!b && a1) "sequon gained" else "no change"
}

# ---- build the table ----------------------------------------------------------------------------------------------
rows <- lapply(seq_len(nrow(sb)), function(i) {
  r <- sb[i, ]; m <- res_tab[res_tab$resno == r$site & res_tab$icode == r$icode, ]
  pdb_aa <- if (nrow(m)) unname(three2one[m$resn[1]]) else NA_character_
  data.frame(site_class = r$site_class, participant = r$participant, substitution = r$substitution, hxb2_site = r$site,
             ref_aa = r$ref_aa, alt_aa = r$alt_aa, region = which_region(r$site),
             in_structure = nrow(m) > 0, pdb_residue = pdb_aa,
             min_dist_to_Fab_A = if (nrow(m)) round(m$min_dist[1], 1) else NA_real_,
             n_Fab_atoms_within_4A = if (nrow(m)) m$n_ab_atoms_4A[1] else NA_real_,
             pct_gp120_residues_farther = if (nrow(m)) round(100 * mean(bg > m$min_dist[1]), 1) else NA_real_,
             sequon = sequon_change(r$participant, r$label, r$main_cluster, r$ref_aa, r$alt_aa),
             d_charge = unname(charge(r$alt_aa) - charge(r$ref_aa)), d_volume = unname(round(vol[r$alt_aa] - vol[r$ref_aa], 1)),
             d_hydropathy = unname(kd[r$alt_aa] - kd[r$ref_aa]),
             peak_post = round(as.numeric(r$peak_post), 2), n_total = as.integer(r$n_total), stringsAsFactors = FALSE) })
tab <- bind_rows(rows)
tab$structural_class <- ifelse(!tab$in_structure, "not resolved in structure (disordered/glycan?)",
                        ifelse(tab$min_dist_to_Fab_A <= CONTACT_A, "direct contact (<=4 A)",
                        ifelse(tab$min_dist_to_Fab_A <= SHELL_A, "second shell (4-8 A)", "distal (>8 A)")))
tab$assessment <- with(tab, ifelse(structural_class == "direct contact (<=4 A)", "likely to alter binding directly",
                            ifelse(structural_class == "second shell (4-8 A)" | region != "-" | sequon %in% c("sequon gained", "sequon lost"),
                                   "possible indirect effect - test", ifelse(!in_structure, "unresolved - test", "unlikely to act directly"))))
tab <- tab[order(tab$site_class, tab$min_dist_to_Fab_A), ]
write_csv(tab, file.path(out, "site_structure_table.csv"))
cat("\n=== A3_GtoA expanded substitutions vs the", BNAB, "epitope (", PDBID, ") ===\n"); print(as.data.frame(tab[, c("site_class", "participant", "substitution", "region", "min_dist_to_Fab_A", "n_Fab_atoms_within_4A", "structural_class", "sequon", "assessment")]), row.names = FALSE)
write_csv(tab[tab$site_class == "other site", c("participant", "substitution", "hxb2_site", "ref_aa", "alt_aa", "assessment")] %>%
            mutate(suggested_experiment = "pseudovirus with this single change (and with the escape mutation(s) of the same participant), TZM-bl 3BNC117 IC50/IC80 vs parental"),
          file.path(out, "mutants_to_test.csv"))

# ---- figure -----------------------------------------------------------------------------------------------------------------------
pdf(file.path(out, "distance_plot.pdf"), width = 9, height = 5.5)
p1 <- ggplot() + geom_histogram(data = res_tab, aes(min_dist), binwidth = 2, fill = "grey80") +
  geom_vline(xintercept = c(CONTACT_A, SHELL_A), linetype = 2, colour = "grey40") +
  labs(x = paste0("Distance to the ", BNAB, " Fab (A), minimum over atoms"), y = "gp120 residues in the structure",
       title = paste0("Where do the A3_GtoA-attributed substitutions sit relative to ", BNAB, "?"),
       subtitle = paste0(PDBID, "; grey = all gp120 residues; dashed = contact (", CONTACT_A, " A) and second shell (", SHELL_A, " A)"))
tp <- tab[!is.na(tab$min_dist_to_Fab_A), ]
if (nrow(tp)) p1 <- p1 + geom_point(data = tp, aes(min_dist_to_Fab_A, y = -3, colour = site_class), size = 3, shape = 17)
if (nrow(tp)) p1 <- p1 + geom_text(data = tp, aes(min_dist_to_Fab_A, y = -9, label = paste0(substitution, "\n", participant), colour = site_class),
                                   size = 2.6, vjust = 1, show.legend = FALSE) + scale_colour_manual(values = c(`escape locus` = "firebrick", `other site` = "darkorange"), name = NULL) +
  coord_cartesian(clip = "off") + theme(plot.margin = margin(5, 5, 30, 5))
print(p1); dev.off()

# ---- PyMOL script ---------------------------------------------------------------------------------------------------------------------
sel <- function(d) if (nrow(d)) paste0("(chain ", g_chain, " and resi ", paste(unique(paste0(d$hxb2_site)), collapse = "+"), ")") else NULL
pm <- c(paste0("fetch ", PDBID, ", async=0"), "hide everything", "show cartoon",
        paste0("color grey70, chain ", g_chain), paste0("color slate, chain ", paste(ab_chains, collapse = "+")),
        paste0("select epitope_contacts, chain ", g_chain, " within ", CONTACT_A, " of chain ", paste(ab_chains, collapse = "+")), "show sticks, epitope_contacts", "color lightblue, epitope_contacts")
e <- sel(tab[tab$site_class == "escape locus", ]); o <- sel(tab[tab$site_class == "other site", ])
if (!is.null(e)) pm <- c(pm, paste0("select escape_sites, ", e), "show spheres, escape_sites", "color firebrick, escape_sites")
if (!is.null(o)) pm <- c(pm, paste0("select other_A3_sites, ", o), "show spheres, other_A3_sites", "color orange, other_A3_sites")
pm <- c(pm, "bg_color white", "zoom epitope_contacts")
writeLines(pm, file.path(out, "view_in_pymol.pml"))
message("\nWrote ", out, ":  site_structure_table.csv, distance_plot.pdf, mutants_to_test.csv, view_in_pymol.pml")
