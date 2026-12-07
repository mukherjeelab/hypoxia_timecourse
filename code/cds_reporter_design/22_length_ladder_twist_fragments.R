# Twist fragments for the length ladder: vector homology + ORF, one per rung.
#
# Usage: Rscript code/cds_reporter_design/22_length_ladder_twist_fragments.R
# Needs: 17_pest_hibit_ladder.Rmd knit (reads its sequence CSV, the same file 21_ exports from).
# Writes output/cds_reporter_design/22_length_ladder_twist_fragments.csv
#        output/cds_reporter_design/22_length_ladder_twist_fragments.fa
#
# Fragment layout, 5' -> 3':
#   [5' homology + Kozak 32 nt] [ORF incl. terminal stop] [PacI + 3' homology 25 nt]
#
# This is the counterpart of 12_reporter_panel_twist_fragments.R, which does the same for the
# 5'UTR panel. Difference: there the variable piece is the 5'UTR and the ORF is constant; here the
# ORF is the variable piece and both flanks are constant.
#
# The two constant flanks were given by Kate (2026-11-24) and are kept in the case she wrote them,
# so the junctions stay visible by eye. What they are, each asserted below rather than assumed:
# - The 5' arm ends `gccacc`, which with the ORF's ATG makes the Kozak context GCCACCATGG. It
#   carries no ATG of its own, so nothing upstream competes with the real start codon.
# - The 3' arm starts `TTAATTAA`, a PacI site, and follows the ORF's own terminal stop.
#
# Firefly is NOT a rung and is dropped here, the same way 21_ drops it: different vector UTRs, a
# non-human ORF and 2.8x the CDS length, so it is cloned on its own terms.
suppressPackageStartupMessages({
  library(tidyverse); library(here); library(Biostrings)
})
out_dir <- here("output", "cds_reporter_design")

HOM5 <- "taccgcgggcccgggatccaccggtcgccacc"   # ends in the Kozak gccacc, abuts the ATG
HOM3 <- "TTAATTAAAGCCATACACATTAGAG"          # PacI (TTAATTAA) then homology

# --- the constant flanks are what they are meant to be ------------------------------------------
stopifnot("a flank has a non-ACGT base" = !any(str_detect(toupper(c(HOM5, HOM3)), "[^ACGT]")),
          "the 5' arm does not end in the Kozak gccacc" = str_ends(tolower(HOM5), "gccacc"),
          "the 5' arm carries an ATG, which would compete with the real start codon" =
            !str_detect(toupper(HOM5), "ATG"),
          "the 3' arm does not start with a PacI site" = str_starts(toupper(HOM3), "TTAATTAA"))

# --- the ladder, re-verified from the bases rather than from 17_'s columns -----------------------
lad <- read_csv(file.path(out_dir, "17_pest_hibit_ladder_sequences_upto3x_expressed.csv"),
                show_col_types = FALSE) %>%
  filter(!is.na(gfp_copies)) %>% mutate(gfp_copies = as.integer(gfp_copies)) %>%
  arrange(gfp_copies)
stopifnot("expected four rungs after dropping firefly" = nrow(lad) == 4,
          "rungs are not 0-3 eGFP copies" = identical(lad$gfp_copies, 0:3))

orf <- lad$cds_ordered
prot <- map_chr(orf, ~ as.character(translate(DNAString(.x))))
stopifnot("an ORF has a non-ACGT base" = all(str_detect(orf, "^[ACGT]+$")),
          "an ORF does not start with ATG" = all(str_starts(orf, "ATG")),
          "an ORF is out of frame" = all(nchar(orf) %% 3 == 0),
          "an ORF length disagrees with nt_ordered" = all(nchar(orf) == lad$nt_ordered),
          "an ORF does not end in a stop codon" = all(str_ends(prot, "\\*")),
          "an ORF carries an internal stop codon" = all(str_count(prot, "\\*") == 1))

# --- assemble ------------------------------------------------------------------------------------
frag <- lad %>%
  mutate(fragment_id = paste0("lengthladder_", gfp_copies, "xGFP"),
         hom5_kozak = HOM5, orf_with_stop = cds_ordered, paci_hom3 = HOM3,
         fragment = paste0(hom5_kozak, orf_with_stop, paci_hom3),
         fragment_length = nchar(fragment),
         fragment_gc = round(100 * as.numeric(letterFrequency(DNAStringSet(toupper(fragment)),
                                                              "GC")) / fragment_length, 1)) %>%
  dplyr::select(fragment_id, construct, gfp_copies, cds_length, nt_ordered, protein_aa,
                gc_pct, gc3_pct, fragment_length, fragment_gc,
                hom5_kozak, orf_with_stop, paci_hom3, fragment)

# --- the assembled fragment is the three pieces and nothing else ---------------------------------
stopifnot("fragment is not the sum of its pieces" =
            all(frag$fragment_length == nchar(HOM5) + frag$nt_ordered + nchar(HOM3)),
          "a fragment lost its 5' arm" = all(startsWith(frag$fragment, HOM5)),
          "a fragment lost its 3' arm" = all(endsWith(frag$fragment, HOM3)),
          "a fragment does not carry the Kozak GCCACCATGG across the 5' junction" =
            all(str_detect(toupper(frag$fragment), fixed("GCCACCATGG"))),
          "the PacI site is not unique in a fragment" =
            all(str_count(toupper(frag$fragment), fixed("TTAATTAA")) == 1),
          "non-ACGT base in a fragment" = !any(str_detect(toupper(frag$fragment), "[^ACGT]")),
          "two fragments are identical" = !anyDuplicated(frag$fragment))

write_csv(frag, file.path(out_dir, "22_length_ladder_twist_fragments.csv"))
ss <- DNAStringSet(toupper(frag$fragment))
names(ss) <- sprintf("%s|%s|%d nt|GC %.1f%%", frag$fragment_id, frag$construct,
                     frag$fragment_length, frag$fragment_gc)
writeXStringSet(ss, file.path(out_dir, "22_length_ladder_twist_fragments.fa"), width = 60)

# --- synthesis flags, reported not enforced -------------------------------------------------------
short <- frag %>% filter(fragment_length < 300)
long  <- frag %>% filter(fragment_length > 1800)
if (nrow(short)) cat("\nBelow Twist's 300 nt gene-fragment minimum:\n  ",
                     paste(sprintf("%s (%d nt)", short$fragment_id, short$fragment_length),
                           collapse = ", "), "\n", sep = "")
if (nrow(long)) cat("\nAbove Twist's 1,800 nt gene-fragment maximum - these need a clonal gene\n",
                    "or a split synthesis:\n  ",
                    paste(sprintf("%s (%d nt)", long$fragment_id, long$fragment_length),
                          collapse = ", "), "\n", sep = "")

cat("\n", nrow(frag), "fragments\n\n")
print(as.data.frame(frag %>% dplyr::select(fragment_id, construct, nt_ordered, protein_aa,
                                           fragment_length, fragment_gc)), row.names = FALSE)
cat("\nWrote:\n ", file.path(out_dir, "22_length_ladder_twist_fragments.csv"),
    "\n ", file.path(out_dir, "22_length_ladder_twist_fragments.fa"), "\n")
