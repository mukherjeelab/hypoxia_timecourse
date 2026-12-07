# Twist fragments for the 5'UTR reporter panel, with the 3' homology arm extended so that every
# fragment clears Twist's 300 nt gene-fragment minimum.
#
# Usage: Rscript code/finding_positive_controls/13_reporter_panel_twist_fragments_long_arms.R
# Needs: 11_reporter_panel_utr5_export.R run (5'UTR sequences).
# Writes output/finding_positive_controls/13_reporter_panel_twist_fragments_long_arms.csv (detail)
#        output/finding_positive_controls/13_twist_upload_long_arms.csv  (name + sequence only)
#        output/finding_positive_controls/13_reporter_panel_twist_fragments_long_arms.fa
# Does NOT overwrite 12_*, which Kate has edited by hand.
#
# Layout, 5' -> 3':  [5' homology 20 nt] [5'UTR] [NanoLuc nt 1 .. 73+arm3]
#
# The EcoNI site (CCTNN^NNNAGG) lies at NanoLuc nt 69-79 and cuts after nt 73. So the vector end
# the fragment must match begins at NanoLuc nt 74, and the 3' homology arm is simply NanoLuc
# 74 onward - lengthening it means carrying further along the same CDS, nothing new is invented.
# The extension is taken from the parent plasmid's own NanoLuc CDS (639 nt), not retyped.
#
# Arm choice: 20 nt where the fragment already clears 300 nt, and a single longer arm for the six
# that do not. BSG sets the floor (39 nt 5'UTR), needing 148 nt more; ARM3_LONG rounds that up to
# a whole number of codons. One long arm rather than six per-fragment minimums: six different 3'
# ends is six things to check at the bench, and all six land in the same 300-500 nt price band.
# The six that already clear 300 keep the short arm - extending them would push them into the
# 501-1000 band for nothing.
suppressPackageStartupMessages({
  library(tidyverse); library(here); library(Biostrings)
})
out_dir <- here("output", "finding_positive_controls")

HOM5      <- "agctcgtttagtgaaccgAT"
NLUC73    <- "atgGTCTTCACACTCGAAGATTTCGTTGGGGACTGGCGACAGACAGCCGGCTACAACCTGGACCAAGTCCTTG"
ARM3_SHORT <- 20L    # NanoLuc 74-93, as given
ARM3_LONG  <- 170L   # NanoLuc 74-243, i.e. 81 codons of NanoLuc in all
MIN_NT     <- 300L   # Twist gene-fragment minimum

# --- NanoLuc from the parent plasmid ------------------------------------------------------------
pl <- read_csv(here("accessories", "transcribed_plasmids_parsed.csv"), show_col_types = FALSE) %>%
  filter(construct == "parent_bidir")
stopifnot("parent_bidir not found in the parsed plasmid table" = nrow(pl) == 1)
NLUC <- toupper(pl$cds)

stopifnot("the given 73-nt piece is not the start of the parent NanoLuc CDS" =
            substr(NLUC, 1, 73) == toupper(NLUC73),
          "the given 20-nt 3' arm is not NanoLuc 74-93" =
            substr(NLUC, 74, 93) == "AACAGGGAGGTGTGTCCAGT",
          "NanoLuc is too short for the long arm" = nchar(NLUC) >= 73 + ARM3_LONG,
          "EcoNI does not cut where the 73-nt piece ends" = {
            m <- matchPattern("CCTNNNNNAGG", DNAString(NLUC), fixed = FALSE)
            length(m) >= 1 && 69 %in% start(m)   # CCTNN^NNNAGG at 69 cuts after nt 73
          })

# --- assemble -------------------------------------------------------------------------------------
u <- read_csv(file.path(out_dir, "11_reporter_panel_utr5.csv"), show_col_types = FALSE)

frag <- u %>%
  group_by(symbol, utr5_seq) %>%
  summarise(role = dplyr::first(role), transcript = paste(unique(transcript), collapse = "/"),
            cell_lines = paste(sort(unique(cell_line)), collapse = "+"),
            utr5_length = dplyr::first(utr5_length), utr5_gc = dplyr::first(utr5_gc),
            note = dplyr::first(note), .groups = "drop") %>%
  arrange(match(symbol, unique(u$symbol)), cell_lines) %>%
  group_by(symbol) %>%
  mutate(fragment_id = if (n() == 1) symbol
         else paste0(symbol, "_", recode(cell_lines, "MDA-MB-231" = "231", "MCF7-SIX1" = "MCF7"))) %>%
  ungroup() %>%
  # short arm wherever it already suffices, long arm otherwise
  mutate(arm3_length = if_else(20 + utr5_length + 73 + ARM3_SHORT >= MIN_NT,
                               ARM3_SHORT, ARM3_LONG),
         hom5 = HOM5,
         nanoluc = substring(NLUC, 1, 73 + arm3_length),
         hom3 = substring(NLUC, 74, 73 + arm3_length),
         fragment = paste0(hom5, utr5_seq, nanoluc),
         fragment_length = nchar(fragment),
         fragment_gc = round(100 * as.numeric(letterFrequency(DNAStringSet(toupper(fragment)),
                                                              "GC")) / fragment_length, 1),
         arm3_set = if_else(arm3_length == ARM3_SHORT, "short (as given)", "extended")) %>%
  dplyr::select(fragment_id, symbol, role, cell_lines, transcript, utr5_length, utr5_gc,
                arm3_set, arm3_length, fragment_length, fragment_gc, note,
                hom5, utr5_seq, nanoluc, hom3, fragment)

# --- the assembled fragment is the pieces and nothing else ------------------------------------------
stopifnot("fragment is not the sum of its pieces" =
            all(frag$fragment_length == 20 + frag$utr5_length + 73 + frag$arm3_length),
          "a fragment lost its 5' homology" = all(startsWith(frag$fragment, HOM5)),
          "a fragment does not end in NanoLuc sequence" =
            all(map2_lgl(frag$fragment, frag$nanoluc, ~ endsWith(.x, .y))),
          "a 3' arm is not a run of NanoLuc starting at nt 74" =
            all(frag$hom3 == substring(NLUC, 74, 73 + frag$arm3_length)),
          "a fragment is below the Twist minimum" = all(frag$fragment_length >= MIN_NT),
          "non-ACGT base in a fragment" = !any(str_detect(toupper(frag$fragment), "[^ACGT]")),
          "two fragments are identical" = !anyDuplicated(frag$fragment))

write_csv(frag, file.path(out_dir, "13_reporter_panel_twist_fragments_long_arms.csv"))
write_csv(frag %>% transmute(utr5_name = fragment_id, twist_sequence = toupper(fragment)),
          file.path(out_dir, "13_twist_upload_long_arms.csv"))
ss <- DNAStringSet(toupper(frag$fragment))
names(ss) <- sprintf("%s|%s|%d nt|GC %.1f%%|3' arm %d nt", frag$fragment_id, frag$cell_lines,
                     frag$fragment_length, frag$fragment_gc, frag$arm3_length)
writeXStringSet(ss, file.path(out_dir, "13_reporter_panel_twist_fragments_long_arms.fa"), width = 60)

hi <- frag %>% filter(fragment_gc > 65)
if (nrow(hi)) cat("\nGC above 65%, the usual hard-to-synthesise band:\n  ",
                  paste(sprintf("%s (%.1f%%)", hi$fragment_id, hi$fragment_gc), collapse = ", "),
                  "\n", sep = "")

cat("\n", nrow(frag), "fragments, all >=", MIN_NT, "nt\n\n")
print(as.data.frame(frag %>% dplyr::select(fragment_id, utr5_length, arm3_set, arm3_length,
                                           fragment_length, fragment_gc)), row.names = FALSE)
cat("\nWrote:\n ", file.path(out_dir, "13_reporter_panel_twist_fragments_long_arms.csv"),
    "\n ", file.path(out_dir, "13_twist_upload_long_arms.csv"),
    "\n ", file.path(out_dir, "13_reporter_panel_twist_fragments_long_arms.fa"), "\n")
