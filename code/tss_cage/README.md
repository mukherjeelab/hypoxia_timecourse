# TSS / CAGE pass: does the start of the 5'UTR matter for eIF3d recognition?

**Question.** eIF3d binds the cap directly (Lee et al. 2016, *Nature* 536:96). If eIF3d
recognizes the 5' end of an mRNA, the specificity should sit in the first few nucleotides
after the cap. Every 5'UTR feature in this repo is computed from the **GENCODE annotated**
transcript start, which is an annotation, not a measurement of where MDA-MB-231 cells
actually start transcription. This folder brings in public TSS data to ask two things:

1. **Breadth** — do eIF3d-promoted mRNAs come from promoters with a tightly defined start,
   or from broad promoters that produce a population of 5' ends? A broad promoter would
   blur any cap-proximal sequence rule.
2. **Cap-proximal sequence** — at the measured TSS, is the +1 nucleotide, a TOP-like
   pyrimidine start, or a TISU element enriched in the promoted set?

**Gene set under test:** `output/genesets/hypoxia_3d_promotes_TE_1hr_lfc0.5.csv`,
1,604 genes — eIF3d-promoted TE at hypoxia 1hr in MDA-MB-231.

## Data source

**refTSS v4.1, human, hg38.** <https://reftss.riken.jp/> — downloaded 2026-12-04 by
`01_download_reftss.R` into `accessories/reftss/`. Per the refTSS Manual (section 3.1),
refTSS "creates pooled files of multiple FASTQ files at the study (dataset) level and
performs TSS cluster calling"; the clustering algorithm and thresholds are not stated on
the site. Inputs, read from the `Methods` column of the studies file: mostly CAGE-family
assays (CAGE, NETCAGE, C1CAGE, SLIC_CAGE), plus RAMPAGE, ReCappable-seq, oligo-capping,
TIF-seq2, STRIPE-seq and TSS-seq, **and** `TSS_database` (annotation, no assay; 18,086
regions). Support is counted per study, maximum 17.

Citation, as the refTSS site asks and as checked against the PubMed record on 2026-12-04:
Abugessaisa I, Noguchi S, Hasegawa A, Kondo A, Kawaji H, Carninci P, Kasukawa T.
refTSS: A Reference Data Set for Human and Mouse Transcription Start Sites.
*J Mol Biol* 2019;431(13):2407-2422. doi:10.1016/j.jmb.2019.04.045, PMID 31075273.
That paper describes refTSS v1; no v3/v4 paper is named on the site, so cite it with the
version and URL. Three files are used:

| File | Used for |
|---|---|
| `refTSS_v4.1_human_coordinate.hg38.bed.txt.gz` | 241,049 TSS region coordinates and widths |
| `refTSS_v4.1_human_hg38_annotation.txt.gz` | nearest-transcript assignment per region |
| `refTSS_v4.1_human_hg38_studies.count.gz` | how many source datasets support each region |

`refTSS_v4.1_human_hg38_tata_annotation.txt.gz` was downloaded and then **discarded**: only
1,474 of 241,049 regions carry a TATA call, and its `CpG%`/`GC%` are computed over the
region itself (median width 13 nt), so CpG% is 0 for nearly every row. Promoter CpG and GC
are computed here from `BSgenome.Hsapiens.UCSC.hg38` over a fixed window instead.

## Two limitations to keep in front of you

**refTSS is a consensus across cell types, not MDA-MB-231.** Breadth measured here is "how
variable is this promoter's start across human samples", which is correlated with but not
identical to breadth in our cells.

**Correction (2026-12-04): refTSS does ship expression values, but not for MDA-MB-231.**
The region BED has none (`score` is 1 in all 241,049 rows), but refTSS v4.1 also serves a
separate human table linking regions to FANTOM5 phase 1+2 CAGE TPM by coordinate:
`datafiles/4.1/human/refTSS_v4.1_hg38.fair+new_CAGE_peaks_phase1and2_tpm.osc.txt.gz`
(805 MB, 1,829 sample columns, hg38 - no liftover needed). Its header, read 2026-12-04, has
**no MDA-MB-231 column**. Breast samples present include `breast carcinoma cell line:MCF7`
(CNhs11943), an MCF7 EGF1/HRG time course, and `MDA-MB-453`. An earlier version of this
README proposed "the FANTOM5 MDA-MB-231 CAGE library" as the follow-up; that library's
existence was never checked and it is not in this table, so treat it as unverified. The
MCF7 columns are a possible route to within-sample breadth for the MCF7-SIX1 work.

**refTSS region width is not the classic CAGE interquantile width.** The classic
sharp-vs-broad promoter distinction is from Carninci et al. 2006, *Nat Genet*
38(6):626-35, doi:10.1038/ng1789 (TATA-enriched promoters initiating at a well-defined
site vs broad, CpG-rich ones). CAGE breadth is normally quantified as an interquantile
width of the tag distribution within a cluster in a single sample - that methodological
detail is stated here from general practice and was **not** traced to a source, so do not
quote a specific quantile range from this file. refTSS
width is the span of a cross-study cluster, so it mixes real promoter breadth with
between-study variability. Because of that, `02_` carries three breadth measures rather
than one (region width, how many regions sit in the promoter, and the span they cover) and
`04_` reports all three, so a conclusion does not rest on the weakest definition. A
worked warning: the 1,474 regions with a TATA call are *wider* here (median 55 nt) than
those without (13 nt), the opposite of the published sharp-TATA result — which is exactly
what you would expect if this width is cluster dispersion rather than within-sample
breadth.

**NOT FILTERED, KNOWN: 172 of the 9,955 measured starts have no experimental support.**
refTSS is a consensus that folds annotation-derived promoter resources in alongside
experimental 5'-end assays. Checking the `Methods` column of
`refTSS_v4.1_human_hg38_studies.count.gz` against the regions actually used: 9,720 (97.6%)
have CAGE-family support (CAGE / NETCAGE / C1CAGE), 9,783 (98.3%) have support from some
experimental 5'-end assay, and **172 (1.7%) are `TSS_database` only - annotation, no
assay**. For those 172 transcripts, "measured vs annotated" compares an annotation to an
annotation, which is circular. At 1.7% this cannot move any result reported here, so the
regions are deliberately left unfiltered, but the `Methods` column is available and a run
that wants only assay-backed starts should join it in. Reproduce the counts with:

```r
st <- readr::read_tsv("accessories/reftss/refTSS_v4.1_human_hg38_studies.count.gz")
t  <- readr::read_csv("output/tss_cage/tss_table_mdamb231.csv")
table(dplyr::left_join(t, st, by = c("refTSS_ID" = "refTSSID"))$Methods == "TSS_database")
```

A second, more interesting limitation sits behind the same column: the assay mix is not
uniform. NETCAGE, RAMPAGE, STRIPE-seq, ReCappable-seq, oligo-capping and TSS-seq have
different 5'-end biases from CAGE, and regions differ in which of them support them.
Splitting by assay would shrink the usable set substantially and has not been done.

## Pipeline order

| Notebook | Does | Writes |
|---|---|---|
| `01_download_reftss.R` | one-time download | `accessories/reftss/` |
| `02_tss_table.Rmd` | assigns refTSS regions to our transcripts by coordinate; builds the per-transcript TSS table | `output/tss_cage/tss_table_mdamb231.csv` |
| `03_expressed_background_pool_si3d.Rmd` | the si3d expressed background pool (the si3d counterpart of `predictive_modeling/02c_`) | `output/genesets/si3d_expressed_background_pool.csv` |
| `04_tss_breadth_vs_targets.Rmd` | the breadth question, against the background with a null band | plots |
| `05_cap_proximal_sequence.Rmd` | +1 nucleotide, TOP-like start, TISU at the measured TSS | plots |
| `06_figures.Rmd` | presentation figures for `04_`/`05_`; asserts the reported 231 numbers | `plots/tss06_*.pdf` |
| `07_run_mcf7six1.R` | re-runs `02_`-`06_` on MCF7-SIX1 via params; every output suffixed `_mcf7six1` | as above |

Run them in order. `02_` needs `accessories/human/txdb.gencode49.sqlite`
(`predictive_modeling/00_build_txdb_v49.R`).

## What the first pass found (2026-12-04)

1,405 of the 1,604 promoted genes and 8,544 of the 10,253 background genes have a refTSS
region, so every number below is on those.

**Promoter breadth: the promoted set is BROADER, not sharper** - the opposite of the
hypothesis the pass was built to test. All three breadth measures agree, all sit outside
the unmatched *and* the CpG/GC-matched null band, and all add to a logistic model that
already has promoter CpG o/e and GC:

| measure | promoted | matched null | matched p | adds given promoter class |
|---|---|---|---|---|
| region width (median nt) | 83 | 74 | 0.005 | p = 2e-06 |
| regions in promoter (mean) | 2.91 | 2.64 | 0.005 | p = 5e-05 |
| region span (median nt) | 236 | 185 | 0.005 | p < 1e-15 |

The effect is real but **small**: a 14% shift in median width. It is not promoter class -
the promoted set is only marginally different on promoter CpG o/e (0.855 vs 0.840) and GC
(63.0 vs 64.8), and matching on both leaves the breadth difference intact.

**Cap-proximal sequence: +1 is purine-shifted, and the TOP/TISU classes are depleted.**

| | promoted | null centre | z | p |
|---|---|---|---|---|
| purine at +1 | 64.1% | 59.5% | +3.61 | 0.001 |
| A at +1 | 18.8% | 16.0% | +3.21 | 0.003 |
| TOP-like start | 16.9% | 19.5% | -2.70 | 0.014 |
| TISU match | 0.65% | 1.53% (background) | - | 0.009 (Fisher) - **see caveat** |

The **TISU row is not yet usable**: its consensus string was hand-typed rather than parsed
from Elfakess & Dikstein 2008, which is the same failure that produced the `01h_` Kozak PWM
bug. Check it against the paper (PMC2518114) before the number counts.

**Using the measured start makes the 5'UTR length difference slightly sharper**, not
weaker: promoted 5'UTRs are *longer* than background either way (annotated 148 vs 126 nt,
p = 1.8e-11; measured 187 vs 161 nt, p = 2.3e-13). Only 1.0% of transcripts give a
negative corrected length and are dropped.

**How to read this together.** Broader promoters, longer 5'UTRs, and depletion of the two
canonical cap-proximal-initiation classes (TOP, TISU) all point the same way: the promoted
set is *not* the set with tightly defined, short, cap-proximal 5' ends. That argues against
a sequence rule read off the first few nucleotides, and the one positive signal (+1
purine/A) is both small and not separable from m6Am from sequence alone. The breadth result
also carries the refTSS limitation above. Within-sample breadth in MDA-MB-231 would need
MDA-MB-231 CAGE, which the refTSS-linked FANTOM5 table does not contain (see the
correction above).

## MCF7-SIX1 replication (2026-12-04)

`07_run_mcf7six1.R`: MCF7-SIX1's own dominant isoforms (`feature_matrix_tco_mcf7six1.rds`),
the 853-gene si3d hypoxia 1hr promoted set, and an MCF7-SIX1 expressed background built by
`03_` from the promotes-positive DE table (10,782 genes, `direction_check = "mcf7six1"`,
since that table has no `rna_lfc`). After intersecting with the TSS table: 820 promoted,
10,237 background.

**Only the 5'UTR length result replicates.** Promoted 5'UTRs are longer, more strongly than
in 231 (annotated 226.5 vs 134 nt, measured 256.5 vs 169 nt, both p < 2.2e-16).

- **Breadth does not replicate.** Region width (73 vs 73) and span sit inside both null bands
  and add nothing given promoter class (LRT p = 0.43 / 0.82). Region count is higher
  unmatched (2.96 vs 2.72, p = 0.001) but borderline matched: p = 0.075 in `04_` and 0.020 in
  `06_`, which differ only in RNG draw order - so it is not robust.
- **No +1 purine shift and no TOP-like depletion** (all inside the null band; 4-way +1
  chi-square p = 0.87).
- **Promoter class differs in the opposite direction from 231**: promoted promoters are
  GC-richer (68.3 vs 64.8%) where 231's were GC-poorer (63.0 vs 64.8%).
- TISU: 0 of 815 promoted vs 1.4% background - same unsourced consensus caveat as above.
- Caveat specific to MCF7-SIX1: its RNA-seq was quantified on GENCODE v26, and 252 genes'
  v49 transcript picks fall to a minor isoform because the dominant v26 one was retired, so
  their annotated start can be wrong. Not corrected here.

## Comparator

The comparator is the **expressed background pool** (`03_`): every gene DESeq2 could test
in the si3d hypoxia 1hr contrast, minus every gene in the promoted set, with **no screening
on effect size**. The screened negative-control set is not used here — it is selected for
having no eIF3d effect and is markedly GC-rich, so part of any separation against it is a
property of the screen rather than of the biology. Against the background pool the
comparator is drawn from the same population as the target set, so repeated draws give a
**null band** — what N random expressed mRNAs look like — and that band, not zero, is what
a claim has to clear.

## Which TSS is "the" TSS

The region file carries no expression values, and the separate FANTOM5 TPM table (see
the correction above) has no MDA-MB-231 sample, so there is no measured dominant start in
our cells. `02_` picks, for each transcript, the refTSS region whose **midpoint is nearest
the GENCODE annotated TSS**, among same-strand regions overlapping +/-500 nt of it,
breaking ties toward the region supported by more studies. The base used as the measured
start (for +1 nucleotide and measured 5'UTR length) is the **5'-most base of that region**,
not its midpoint or a peak. This is a choice, not a measurement.
