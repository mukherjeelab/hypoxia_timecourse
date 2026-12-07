# Export the 5'UTR sequences of the reporter panel, each from the transcript our cells express.
#
# Usage: Rscript code/finding_positive_controls/11_reporter_panel_utr5_export.R
# Needs: 08_reporter_panel_table.R run (the panel list is read from its CSV, so the two stay in step).
# Writes output/finding_positive_controls/11_reporter_panel_utr5.csv  (one row per gene x cell line)
#        output/finding_positive_controls/11_reporter_panel_utr5.fa   (one record per distinct sequence)
#
# Where the sequence comes from: GENCODE v49 5'UTR exon coordinates (txdb.gencode49.sqlite) read out
# of the hg38 genome (BSgenome) and spliced, 5'->3', ending at the base before the start codon.
# No sequence is transcribed by hand. Same route as 02_bcl2l12_5utr_check.Rmd.
#
# "Expressed transcript" = the transcript in each cell line's feature matrix: the most abundant
# isoform in that line's siCTRL normoxia RNA-seq. Two genes cannot use that pick:
# - HBB is not expressed in either line (0 reads; see POSITIVE_CONTROLS.md, ACTB), so there is no
#   expressed transcript. Its MANE Select is exported instead - it is Roiuk et al's reporter
#   negative control, included for the reporter regardless of our own data.
# - ACTB in MCF7-SIX1: the matrix lists ENST00000425660, which carries 0.1% of ACTB mRNA. That is
#   an artifact of the GENCODE v26 quantification / v49 annotation mismatch, not biology; the real
#   leader in both lines is the 84-nt MANE 5'UTR (POSITIVE_CONTROLS.md, ACTB). Overridden here,
#   and the override is asserted so it fails loudly if the matrix pick ever changes.
suppressPackageStartupMessages({
  library(tidyverse); library(here); library(GenomicFeatures)
  library(BSgenome.Hsapiens.UCSC.hg38); library(Biostrings)
})
out_dir <- here("output", "finding_positive_controls")

# --- panel ------------------------------------------------------------------------------------
panel <- read_csv(file.path(out_dir, "08_reporter_panel_table.csv"), show_col_types = FALSE) %>%
  dplyr::select(symbol, role, gene_id_clean)
anno <- read_tsv(here("accessories", "human", "gene_anno_hs_dm_v49_r111.tsv"),
                 col_names = c("gene_id", "symbol", "biotype", "species", "source"),
                 show_col_types = FALSE) %>% mutate(gene_id_clean = sub("\\..*", "", gene_id))
hbb_g <- anno %>% filter(symbol == "HBB", species == "human") %>%
  distinct(gene_id_clean) %>% pull()
stopifnot("one HBB gene id" = length(hbb_g) == 1)
panel <- bind_rows(panel, tibble(
  symbol = "HBB", gene_id_clean = hbb_g,
  role = "negative control (Roiuk et al); NOT expressed in either of our cell lines"))

# --- transcript picks -------------------------------------------------------------------------
mane <- read_csv(here("accessories", "human", "mane_select_v49.csv"),
                 col_names = c("gene_id_clean", "mane_tx", "mane_symbol"), show_col_types = FALSE) %>%
  filter(gene_id_clean %in% panel$gene_id_clean) %>% dplyr::select(gene_id_clean, mane_tx)
pick <- function(f, nm) readRDS(here("output", "translational_control_overview", f)) %>%
  filter(gene_id_clean %in% panel$gene_id_clean) %>%
  distinct(gene_id_clean, !!nm := transcript_id_clean)
m231 <- pick("feature_matrix_tco.rds", "tx_231")
mmcf <- pick("feature_matrix_tco_mcf7six1.rds", "tx_mcf")
stopifnot(!anyDuplicated(m231$gene_id_clean), !anyDuplicated(mmcf$gene_id_clean))

tx <- panel %>% left_join(m231, by = "gene_id_clean") %>%
  left_join(mmcf, by = "gene_id_clean") %>% left_join(mane, by = "gene_id_clean")

# every panel gene except HBB must have an expressed transcript in both lines
miss <- tx %>% filter(symbol != "HBB", is.na(tx_231) | is.na(tx_mcf))
if (nrow(miss)) print(miss %>% dplyr::select(symbol, tx_231, tx_mcf))
stopifnot("expressed transcript missing for a panel gene" = nrow(miss) == 0)

# documented overrides, each asserted against the value it replaces
stopifnot("ACTB MCF7-SIX1 matrix pick changed - re-check the override" =
            tx$tx_mcf[tx$symbol == "ACTB"] == "ENST00000425660")
tx$tx_mcf[tx$symbol == "ACTB"] <- tx$mane_tx[tx$symbol == "ACTB"]
tx$tx_231[tx$symbol == "HBB"] <- tx$mane_tx[tx$symbol == "HBB"]
tx$tx_mcf[tx$symbol == "HBB"] <- tx$mane_tx[tx$symbol == "HBB"]
overrides <- c(ACTB = "MCF7-SIX1 pick replaced by MANE (v26/v49 artifact; 0.1% of ACTB mRNA)",
               HBB  = "not expressed in either line; MANE Select used for both")

# --- sequence from annotation + genome ----------------------------------------------------------
txdb <- loadDb(here("accessories", "human", "txdb.gencode49.sqlite"))
utr_grl <- fiveUTRsByTranscript(txdb, use.names = TRUE)
cds_grl <- cdsBy(txdb, by = "tx", use.names = TRUE)
want <- unique(c(tx$tx_231, tx$tx_mcf))

sel <- function(grl) { k <- grl[sub("\\..*", "", names(grl)) %in% want]
                       names(k) <- sub("\\..*", "", names(k)); k }
utr_seq <- extractTranscriptSeqs(BSgenome.Hsapiens.UCSC.hg38, sel(utr_grl))
cds_seq <- extractTranscriptSeqs(BSgenome.Hsapiens.UCSC.hg38, sel(cds_grl))
stopifnot("a wanted transcript has no annotated 5'UTR" = all(want %in% names(utr_seq)))

info <- function(t) {
  u <- utr_seq[[t]]; c0 <- cds_seq[[t]]
  g <- as.character(seqnames(utr_grl[[grep(paste0("^", t, "\\."), names(utr_grl))[1]]])[1])
  tibble(transcript = t, utr5_length = length(u),
         utr5_gc = round(100 * letterFrequency(u, "GC") / length(u), 1),
         n_exons = length(utr_grl[[grep(paste0("^", t, "\\."), names(utr_grl))[1]]]),
         start_codon = as.character(subseq(c0, 1, 3)), chrom = g,
         utr5_seq = as.character(u))
}
seqs <- map_dfr(want, info)
stopifnot("a 5'UTR does not end at an AUG" = all(seqs$start_codon == "ATG"),
          "GC out of range" = all(seqs$utr5_gc >= 0 & seqs$utr5_gc <= 100),
          "zero-length 5'UTR" = all(seqs$utr5_length > 0))

# spot-check against values already recorded in POSITIVE_CONTROLS.md, independently derived
spot <- c(ENST00000646664 = 84L,   # ACTB  MANE, 84 nt
          ENST00000246784 = 143L)  # BCL2L12 expressed in both lines, 143 nt
hit <- intersect(names(spot), seqs$transcript)
stopifnot("recorded 5'UTR length not reproduced" =
            all(seqs$utr5_length[match(hit, seqs$transcript)] == spot[hit]))

# --- one row per gene x cell line -----------------------------------------------------------------
long <- tx %>%
  pivot_longer(c(tx_231, tx_mcf), names_to = "cell_line", values_to = "transcript") %>%
  mutate(cell_line = recode(cell_line, tx_231 = "MDA-MB-231", tx_mcf = "MCF7-SIX1"),
         note = unname(overrides[symbol]) %>% replace_na("expressed transcript from the feature matrix"),
         is_mane = transcript == mane_tx) %>%
  left_join(seqs, by = "transcript") %>%
  dplyr::select(symbol, role, cell_line, transcript, is_mane, utr5_length, utr5_gc, n_exons,
                chrom, note, utr5_seq) %>%
  arrange(match(symbol, panel$symbol), cell_line)

write_csv(long, file.path(out_dir, "11_reporter_panel_utr5.csv"))

# FASTA: one record per distinct gene + sequence, so a leader shared by both lines appears once
fa <- long %>% group_by(symbol, utr5_seq) %>%
  summarise(transcript = dplyr::first(transcript), lines = paste(cell_line, collapse = "+"),
            utr5_length = dplyr::first(utr5_length), utr5_gc = dplyr::first(utr5_gc), .groups = "drop") %>%
  arrange(match(symbol, panel$symbol))
ss <- DNAStringSet(fa$utr5_seq)
names(ss) <- sprintf("%s|%s|%s|%d nt|GC %.1f%%", fa$symbol, fa$transcript, fa$lines,
                     fa$utr5_length, fa$utr5_gc)
writeXStringSet(ss, file.path(out_dir, "11_reporter_panel_utr5.fa"), width = 60)

cat("\n", nrow(long), "rows,", nrow(fa), "distinct 5'UTR sequences\n\n")
print(as.data.frame(long %>% dplyr::select(symbol, cell_line, transcript, is_mane,
                                           utr5_length, utr5_gc, n_exons)), row.names = FALSE)
cat("\nWrote:\n ", file.path(out_dir, "11_reporter_panel_utr5.csv"),
    "\n ", file.path(out_dir, "11_reporter_panel_utr5.fa"), "\n")
