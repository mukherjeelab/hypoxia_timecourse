# One-time download of refTSS v4.1 (human, hg38).
#
# Source: https://reftss.riken.jp/
#   Abugessaisa et al. 2019, J Mol Biol 431(13), doi:10.1016/j.jmb.2019.04.045,
#   PMID 31075273. (That paper describes refTSS v1; the site now serves v4.1.)
# Downloaded 2026-12-04. Files land in accessories/reftss/.
#
# Run once:  Rscript code/tss_cage/01_download_reftss.R

library(here)

dest <- here("accessories", "reftss")
dir.create(dest, showWarnings = FALSE, recursive = TRUE)

base <- "https://reftss.riken.jp/datafiles/current/human"

files <- c(
  "refTSS_v4.1_human_coordinate.hg38.bed.txt.gz",  # region coordinates + widths
  "refTSS_v4.1_human_hg38_annotation.txt.gz",      # nearest-transcript assignment
  "refTSS_v4.1_human_hg38_studies.count.gz"        # n source datasets per region
)

# The TATA/CpG annotation file is deliberately NOT downloaded - see README.md.

for (f in files) {
  out <- file.path(dest, f)
  if (file.exists(out)) {
    cat("already present:", f, "\n")
    next
  }
  cat("downloading:", f, "\n")
  download.file(file.path(base, f), out, mode = "wb", quiet = TRUE)
}

# Every file must be a readable gzip of the expected length. refTSS v4.1 human has
# 241,049 regions; all three files are one row per region plus a header.
expected_rows <- 241049L
for (f in files) {
  n <- length(readLines(gzfile(file.path(dest, f)))) - 1L
  cat(sprintf("%-50s %d rows\n", f, n))
  stopifnot("refTSS file row count is not 241,049 - wrong version or truncated download?" =
              n == expected_rows)
}

cat("\nrefTSS v4.1 hg38 ready in", dest, "\n")
