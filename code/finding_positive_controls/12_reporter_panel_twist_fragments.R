# Twist fragments for the reporter panel: vector homology + 5'UTR + NLuc start, one per DISTINCT
# 5'UTR. A leader expressed by both cell lines is ordered once.
#
# Usage: Rscript code/finding_positive_controls/12_reporter_panel_twist_fragments.R
# Needs: 11_reporter_panel_utr5_export.R run (reads its CSV; the 5'UTR sequences come from there,
#        GENCODE v49 coordinates read out of hg38 - nothing is typed by hand).
# Writes output/finding_positive_controls/12_reporter_panel_twist_fragments.csv
#        output/finding_positive_controls/12_reporter_panel_twist_fragments.fa
#
# Fragment layout, 5' -> 3':
#   [5' homology 20 nt] [5'UTR] [NLuc ATG -> EcoNI 73 nt] [3' homology 20 nt]
# The three constant pieces were given by Kate (2026-11-24) and are kept in the case she wrote
# them: homology arms lowercase-ish, insert uppercase, so the junctions stay visible by eye.
#
# Two things about the constant pieces, both asserted below rather than assumed:
# - The NLuc piece is 73 nt (not a multiple of 3), but NLuc + 3' homology is 93 nt and in frame,
#   translating MVFTLEDFVGDWRQTAGYNLDQVLEQGGVSS. So the two abut with no spacer.
# - They abut across an EcoNI site (CCTNNNNNAGG = CCTTGAACAGG), which is the cloning junction.
suppressPackageStartupMessages({
  library(tidyverse); library(here); library(Biostrings)
})
out_dir <- here("output", "finding_positive_controls")

HOM5 <- "agctcgtttagtgaaccgAT"
NLUC <- "atgGTCTTCACACTCGAAGATTTCGTTGGGGACTGGCGACAGACAGCCGGCTACAACCTGGACCAAGTCCTTG"
HOM3 <- "AACAGGGAGGTGTGTCCAGT"

# --- the constant pieces are what they are meant to be -----------------------------------------
orf <- DNAString(toupper(paste0(NLUC, HOM3)))
stopifnot("homology arms are not 20 nt" = nchar(HOM5) == 20 && nchar(HOM3) == 20,
          "NLuc + 3' homology is out of frame" = length(orf) %% 3 == 0,
          "NLuc peptide is not the expected N-terminus" =
            as.character(translate(orf)) == "MVFTLEDFVGDWRQTAGYNLDQVLEQGGVSS",
          "NLuc starts at an ATG" = toupper(substr(NLUC, 1, 3)) == "ATG",
          "EcoNI site is not at the NLuc / 3' homology junction" =
            length(matchPattern("CCTNNNNNAGG", orf, fixed = FALSE)) == 1)

# --- one row per distinct 5'UTR ----------------------------------------------------------------
u <- read_csv(file.path(out_dir, "11_reporter_panel_utr5.csv"), show_col_types = FALSE)

frag <- u %>%
  group_by(symbol, utr5_seq) %>%
  summarise(role = dplyr::first(role), transcript = paste(unique(transcript), collapse = "/"),
            cell_lines = paste(sort(unique(cell_line)), collapse = "+"),
            utr5_length = dplyr::first(utr5_length), utr5_gc = dplyr::first(utr5_gc),
            note = dplyr::first(note), .groups = "drop") %>%
  arrange(match(symbol, unique(u$symbol)), cell_lines) %>%
  group_by(symbol) %>%
  # a gene with two leaders gets the cell line in its id; one leader gets a bare id
  mutate(fragment_id = if (n() == 1) symbol
         else paste0(symbol, "_", recode(cell_lines, "MDA-MB-231" = "231", "MCF7-SIX1" = "MCF7"))) %>%
  ungroup() %>%
  mutate(hom5 = HOM5, nluc_econi = NLUC, hom3 = HOM3,
         fragment = paste0(hom5, utr5_seq, nluc_econi, hom3),
         fragment_length = nchar(fragment),
         fragment_gc = round(100 * as.numeric(letterFrequency(DNAStringSet(toupper(fragment)),
                                                              "GC")) / fragment_length, 1)) %>%
  dplyr::select(fragment_id, symbol, role, cell_lines, transcript, utr5_length, utr5_gc,
                fragment_length, fragment_gc, note, hom5, utr5_seq, nluc_econi, hom3, fragment)

# --- the assembled fragment is the three pieces and nothing else -------------------------------
stopifnot("fragment is not the sum of its pieces" =
            all(frag$fragment_length == 20 + frag$utr5_length + 73 + 20),
          "a fragment lost its 5' homology" = all(startsWith(frag$fragment, HOM5)),
          "a fragment lost its 3' homology" = all(endsWith(frag$fragment, HOM3)),
          "a 5'UTR appears in more than one fragment" = !anyDuplicated(frag$fragment),
          "non-ACGT base in a fragment" =
            !any(str_detect(toupper(frag$fragment), "[^ACGT]")))

write_csv(frag, file.path(out_dir, "12_reporter_panel_twist_fragments.csv"))
ss <- DNAStringSet(toupper(frag$fragment))
names(ss) <- sprintf("%s|%s|%d nt|GC %.1f%%", frag$fragment_id, frag$cell_lines,
                     frag$fragment_length, frag$fragment_gc)
writeXStringSet(ss, file.path(out_dir, "12_reporter_panel_twist_fragments.fa"), width = 60)

# --- synthesis flags, reported not enforced ----------------------------------------------------
short <- frag %>% filter(fragment_length < 300)
if (nrow(short)) cat("\nBelow Twist's 300 nt gene-fragment minimum - these need padding or a\n",
                     "different synthesis product:\n  ",
                     paste(sprintf("%s (%d nt)", short$fragment_id, short$fragment_length),
                           collapse = ", "), "\n", sep = "")
hi <- frag %>% filter(fragment_gc > 65)
if (nrow(hi)) cat("\nGC above 65%, the usual hard-to-synthesise band:\n  ",
                  paste(sprintf("%s (%.1f%%)", hi$fragment_id, hi$fragment_gc), collapse = ", "),
                  "\n", sep = "")

cat("\n", nrow(frag), "fragments from", nrow(u), "gene x cell-line rows\n\n")
print(as.data.frame(frag %>% dplyr::select(fragment_id, cell_lines, transcript, utr5_length,
                                           fragment_length, fragment_gc)), row.names = FALSE)
cat("\nWrote:\n ", file.path(out_dir, "12_reporter_panel_twist_fragments.csv"),
    "\n ", file.path(out_dir, "12_reporter_panel_twist_fragments.fa"), "\n")
