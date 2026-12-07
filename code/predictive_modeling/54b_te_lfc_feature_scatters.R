# One dot per mRNA: si3d TE LFC vs a sequence feature, normoxia 1+4hr and hypoxia 1hr side by side.
# Same layout as 54_te_lfc_gc3_scatter.pdf, extended to GC2, GC3, CDS length and UTR lengths.
# Features come from feature_matrix_positional_gc.rds (01v_), 10,172 transcripts.
# Run: Rscript code/predictive_modeling/54b_te_lfc_feature_scatters.R
suppressPackageStartupMessages({library(tidyverse); library(here)})

fm <- readRDS(here("output", "predictive_modeling", "feature_matrix_positional_gc.rds"))
stopifnot("matrix has duplicate genes" = !anyDuplicated(fm$gene_id_clean))
# 01v_ drops cds_gc (drop_aggregate_gc), so take it from the base matrix 01v_ was built from.
base_gc <- readRDS(here("output", "predictive_modeling", "feature_matrix_external_stability.rds")) %>%
  dplyr::select(transcript_id_clean, cds_gc)
stopifnot("cds_gc base does not cover every transcript" = all(fm$transcript_id_clean %in% base_gc$transcript_id_clean),
          "cds_gc already present" = !"cds_gc" %in% names(fm))
fm <- left_join(fm, base_gc, by = "transcript_id_clean")

read_te <- function(f, label) {
  d <- read_csv(here("output", f), show_col_types = FALSE) %>%
    mutate(gene_id_clean = sub("\\..*", "", gene_id))
  # Columns are log2(sictrl / si3d) despite the filename; EIF3D's own rna_lfc must be strongly positive.
  eif3d <- d$rna_lfc[d$gene_id_clean == "ENSG00000100353"]
  stopifnot("EIF3D missing" = length(eif3d) == 1, "contrast direction flipped" = eif3d > 2)
  d %>% transmute(gene_id_clean, te_lfc, condition = label)
}
te <- bind_rows(
  read_te("translation_categories_si3d_vs_sictrl_normoxia_1and4hr.csv", "Normoxia"),
  read_te("translation_categories_si3d_vs_sictrl_hypoxia_1hr.csv", "Hypoxia - 1 hr")
) %>% mutate(condition = factor(condition, levels = c("Normoxia", "Hypoxia - 1 hr")))

features <- list(
  gc1  = list(col = "gc1",              x = "GC1, first codon position GC content (%)",  pct = TRUE),
  gc2 = list(col = "gc2",              x = "GC2, second codon position GC content (%)", pct = TRUE),
  gc3  = list(col = "gc3",              x = "GC3, third codon position GC content (%)",  pct = TRUE),
  cdsgc = list(col = "cds_gc",          x = "CDS GC content (%)",                        pct = TRUE),
  cds  = list(col = "log2_cds_length",  x = "log2 CDS length (nt)",                     pct = FALSE),
  utr5 = list(col = "log2_utr5_length", x = "log2 5' UTR length (nt)",                  pct = FALSE),
  utr3 = list(col = "log2_utr3_length", x = "log2 3' UTR length (nt)",                  pct = FALSE),
  utr5gc = list(col = "utr5_gc",        x = "5' UTR GC content (%)",                    pct = TRUE),
  utr3gc = list(col = "utr3_gc",        x = "3' UTR GC content (%)",                    pct = TRUE)
)

# Firefly reporter (the normaliser) as a vertical reference line. It has no TE LFC, only an x value.
# Its CDS runs ATG..stop like the matrix's cds_sequence, so 01v_'s positional GC applies unchanged.
gc_at_position <- function(s, position) {
  s <- toupper(s); n <- nchar(s) %/% 3L
  b <- substr(rep.int(s, n), seq.int(position, n * 3L, 3L), seq.int(position, n * 3L, 3L))
  sum(b %in% c("G", "C")) * 100 / n
}
ff <- read_csv(here("accessories", "transcribed_plasmids_parsed.csv"), show_col_types = FALSE) %>%
  filter(construct == "firefly")
stopifnot("expected exactly one firefly row" = nrow(ff) == 1,
          "firefly CDS must start ATG and end in a stop" =
            substr(ff$cds, 1, 3) == "ATG" && substr(ff$cds, nchar(ff$cds) - 2, nchar(ff$cds)) %in% c("TAA", "TAG", "TGA"))
firefly_x <- c(gc1 = gc_at_position(ff$cds, 1), gc2 = gc_at_position(ff$cds, 2), gc3 = gc_at_position(ff$cds, 3),
               cds = log2(nchar(ff$cds)), utr5 = log2(nchar(ff$utr5)), utr3 = log2(nchar(ff$utr3)))
stopifnot("firefly GC3 disagrees with the parsed CSV" = abs(firefly_x[["gc3"]] - ff$gc3_pct) < 0.1,
          "firefly 5'UTR should be 207 nt" = nchar(ff$utr5) == 207)
cat("firefly:", paste(sprintf("%s=%.2f", names(firefly_x), firefly_x), collapse = " "), "\n")
firefly_colour <- "#CC79A7"  # Okabe-Ito reddish purple; orange/sky blue are reserved for eIF3d/eIF3e

for (nm in names(features)) {
  f <- features[[nm]]
  d <- fm %>% transmute(gene_id_clean, x = .data[[f$col]]) %>%
    inner_join(te, by = "gene_id_clean") %>% filter(!is.na(x), !is.na(te_lfc))
  if (f$pct) stopifnot("GC out of [0,100]" = all(d$x >= 0 & d$x <= 100))
  stopifnot("non-finite values" = all(is.finite(d$x) & is.finite(d$te_lfc)))
  st <- d %>% group_by(condition) %>%
    summarise(rho = round(cor(x, te_lfc, method = "spearman"), 2), n = n(), .groups = "drop")
  cat(nm, ":", paste(sprintf("%s rho=%.2f n=%d", st$condition, st$rho, st$n), collapse = " | "), "\n")
  p <- ggplot(d, aes(x, te_lfc)) +
    geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed", linewidth = 0.5) +
    geom_point(size = 0.5, alpha = 0.2, colour = "grey40") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#E69F00", linewidth = 0.9) +
    geom_text(data = st, aes(x = Inf, y = Inf, label = paste0("rho=", rho, "\nn=", n)),
              colour = "black", hjust = 1.1, vjust = 1.3, size = 4.5, inherit.aes = FALSE) +
    facet_wrap(~ condition, nrow = 1) +
    labs(x = f$x, y = "TE LFC (positive = eIF3d promotes)") +
    theme_classic(base_size = 16) +
    coord_cartesian(ylim = c(-1, 2))  # not ylim(): that would drop rows before the lm fit
  if (nm == "gc3") p <- p +  # firefly reference only on the GC3 plot
    geom_vline(xintercept = firefly_x[["gc3"]], colour = firefly_colour, linewidth = 0.8) +
    annotate("text", x = firefly_x[["gc3"]], y = -1, label = "firefly", colour = firefly_colour,
             hjust = -0.1, vjust = 0, size = 4.5)
  ggsave(here("plots", sprintf("54b_te_lfc_%s_scatter_mda231.pdf", nm)), p, width = 8, height = 4)
}
