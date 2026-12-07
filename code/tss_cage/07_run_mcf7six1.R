# Run the TSS / CAGE pass on MCF7-SIX1 si3d hypoxia 1hr.
#
# Same notebooks as the MDA-MB-231 pass, re-pointed by params:
#   - transcripts: MCF7-SIX1's own dominant isoforms (feature_matrix_tco_mcf7six1.rds)
#   - positive set: mcf7six1_hypoxia_3d_promotes_TE_1hr_lfc0.5.csv
#   - comparator: an MCF7-SIX1 expressed background built here from the promotes-positive
#     DE table written by translational_control_overview/10m_mcf7six1_outcome_prep.Rmd
# Each HTML and plot gets a "_mcf7six1" suffix so the MDA-MB-231 outputs are not overwritten.
#
# Run from the repo root:
#   RSTUDIO_PANDOC=/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools \
#     Rscript code/tss_cage/07_run_mcf7six1.R

library(here)

tag      <- "_mcf7six1"
pos_csv  <- "mcf7six1_hypoxia_3d_promotes_TE_1hr_lfc0.5.csv"
bg_csv   <- "mcf7six1_si3d_hypoxia_expressed_background_pool.csv"
tss_csv  <- "tss_table_mcf7six1.csv"
fm_rds   <- "translational_control_overview/feature_matrix_tco_mcf7six1.rds"

knit <- function(nb, params) {
  rmarkdown::render(
    here("code", "tss_cage", paste0(nb, ".Rmd")),
    params = params,
    output_file = paste0(nb, tag, ".html"),
    envir = new.env(),
    quiet = TRUE
  )
}

knit("02_tss_table", list(feature_matrix = fm_rds, out_csv = tss_csv))

knit("03_expressed_background_pool_si3d", list(
  pos_geneset_csv = pos_csv,
  de_csv = "translation_categories_si3d_vs_sictrl_mcf7six1_hypoxia_1hr.csv",
  out_csv = bg_csv,
  gs_name = "mcf7six1_si3d_hypoxia_expressed_background_pool",
  direction_check = "mcf7six1"
))

knit("04_tss_breadth_vs_targets", list(
  pos_geneset_csv = pos_csv, bg_geneset_csv = bg_csv, tss_csv = tss_csv, plot_tag = tag
))

knit("05_cap_proximal_sequence", list(
  pos_geneset_csv = pos_csv, bg_geneset_csv = bg_csv, tss_csv = tss_csv,
  feature_matrix = fm_rds, plot_tag = tag
))

knit("06_figures", list(
  pos_geneset_csv = pos_csv, bg_geneset_csv = bg_csv, tss_csv = tss_csv,
  feature_matrix = fm_rds, plot_tag = tag, cell_line = "MCF7-SIX1",
  expect_n_pos = NA, expect_n_bg = NA, expect_cap_pct = NA
))
