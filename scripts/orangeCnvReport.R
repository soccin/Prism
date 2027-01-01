# ORANGE CNV report: every copy number record of the ORANGE JSON (section
# purple: somaticGainsDels, germlineGainsDels, armCopyNumberAbberations) of
# every sample, with the fields as ORANGE wrote them, plus columns from the
# PURPLE rows each record is built from. Description:
# Prism/docs/CNV_REPORT.md.
#
#   Rscript --vanilla Prism/scripts/orangeCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
#
# OUT_DIR (oncoanalyser output) defaults to out, DB_DIR to res/prism/db,
# CNV_DIR to res/prism/cnv. Reads OUT_DIR/<group>/orange/<sample>.orange.json,
# DB_DIR/samples.tsv and these PURPLE files in OUT_DIR/<group>/purple/:
# driver.catalog.somatic.tsv, cnv.gene.tsv, chromosome_arm.tsv, purity.tsv,
# purple.qc; driver.catalog.germline.tsv and germline_amp_del.tsv of the
# samples with a matched normal only; and the driver gene panel PURPLE
# used, located from PURPLE's task scripts in OUT_DIR/logs/<group>/.
# Writes CNV_DIR/orange_cnv_report.xlsx, sheets: somatic_gains_dels,
# germline_gains_dels, driver_gene_panel, arm_gains_losses, samples, about,
# glossary.
#
# What ORANGE 5.0.1 selects (source at tag orange-v5.0.1,
# PurpleDataLoader, PurpleInterpreter, GermlineGainDeletionFactory):
#   somaticGainsDels    somatic driver catalog rows of type AMP, PARTIAL_AMP,
#                       DEL, HET_DEL or LOH, reportedStatus not NOT_REPORTED,
#                       that have a cnv.gene.tsv row (gene and transcript)
#   germlineGainsDels   germline driver catalog rows of type
#                       GERMLINE_DELETION or GERMLINE_AMP, reportedStatus
#                       REPORTED, with a REPORTED germline_amp_del.tsv row of
#                       the gene and a cnv.gene.tsv row; null without a
#                       germline PURPLE run (tumor-only groups)
#   armCopyNumberAbberations
#                       chromosome_arm.tsv arms whose mean copy number is
#                       above 1.25 or below 0.75 x the expected ploidy
# The run stops if the JSON and the PURPLE files disagree on any of this.
# After these checks the gain/deletion records of genes in PAR1 or PAR2 are
# left out (user decision 2026-12-05; sheet about, par_genes), and so are the
# somatic gain/deletion and arm records on chrX and chrY of tumors without a
# matched normal (user decision 2026-12-11; sheet about, xy_without_normal).

suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
})

# Load column_widths() from the folder of this script (getSDIR() of
# ~/.Rprofile does not exist under Rscript --vanilla).
# R writes a space in the path as ~+~.
script_file <- commandArgs(trailingOnly = FALSE) |>
  str_subset("^--file=") |>
  str_remove("^--file=") |>
  str_replace_all(fixed("~+~"), " ")
if (length(script_file) != 1) stop("Run this script with Rscript, not with source()", call. = FALSE)
source(path(path_dir(script_file), "xlsxWidths.R"))

args <- commandArgs(trailingOnly = TRUE)
oa_dir <- if (length(args) > 0) args[1] else "out"
db_dir <- if (length(args) > 1) args[2] else "res/prism/db"
cnv_dir <- if (length(args) > 2) args[3] else "res/prism/cnv"

fail <- \(...) stop(..., call. = FALSE)
join_set <- \(x) if (length(x) == 0) NA_character_ else str_c(sort(unique(x)), collapse = ";")
# JSON numbers are the PURPLE TSV values; compare with a tolerance for
# the decimal to binary conversion.
same_num <- \(a, b) abs(as.numeric(a) - as.numeric(b)) < 1e-6
# Every test must be TRUE for every one of the n rows (NA fails; a test of
# the wrong length, such as one on a missing column, fails).
check_all <- function(label, n, ...) {
  tests <- list(...)
  bad <- names(tests)[!map_lgl(tests, \(t) length(t) == n && all(t %in% TRUE))]
  if (length(bad) > 0) fail(label, ": ORANGE values differ from the PURPLE files in: ", str_c(bad, collapse = ", "))
}
# ORANGE DriverInterpretation.interpret (orange-datamodel).
interpret <- \(likelihood) case_when(likelihood >= 0.8 ~ "HIGH", likelihood >= 0.2 ~ "MEDIUM", .default = "LOW")

samples <- read_tsv(path(db_dir, "samples.tsv"), col_types = cols(.default = "c"), na = character(),
                    show_col_types = FALSE) |>
  mutate(has_normal = normal_id != "", json = path(oa_dir, group_id, "orange", str_c(sample_id, ".orange.json")))
absent <- samples$json[!file_exists(samples$json)]
if (length(absent) > 0) fail("ORANGE JSON not found: ", str_c(absent, collapse = ", "))

# ---- PURPLE files -------------------------------------------------------

read_purple <- function(suffix, rows = samples) {
  rows |>
    select(group_id, sample_id) |>
    pmap(\(group_id, sample_id) {
      f <- path(oa_dir, group_id, "purple", str_c(sample_id, ".purple.", suffix))
      if (!file_exists(f)) fail("PURPLE file not found: ", f)
      read_tsv(f, col_types = cols(.default = "c"), na = character(), show_col_types = FALSE, progress = FALSE) |>
        mutate(group_id = group_id, sample_id = sample_id, .before = 1)
    }) |>
    list_rbind()
}
paired <- samples |> filter(has_normal)

cat_som <- read_purple("driver.catalog.somatic.tsv")
cnv_gene <- read_purple("cnv.gene.tsv")
# Without a matched normal in the cohort there are no germline PURPLE files:
# tables with no rows and the columns read below. With one, a missing file
# stops the run.
any_normal <- nrow(paired) > 0
no_rows <- \(cols) map(set_names(cols), \(x) character()) |> as_tibble()
if (any_normal) {
  cat_germ <- read_purple("driver.catalog.germline.tsv", paired)
  amp_del <- read_purple("germline_amp_del.tsv", paired)
} else {
  message("no group with a matched normal: no germline PURPLE files to read")
  cat_germ <- no_rows(c("sample_id", "gene", "transcript", "driver", "reportedStatus", "driverLikelihood",
                        "likelihoodMethod", "isCanonical", "category"))
  amp_del <- no_rows(c(
    "sample_id", "gene", "chromosome", "chromosomeBand", "regionStart", "regionEnd", "depthWindowCount", "exonStart",
    "exonEnd", "isPartial", "detectionMethod", "germlineStatus", "tumorStatus", "germlineCopyNumber",
    "tumorCopyNumber", "filter", "cohortFrequency", "reportedStatus"
  ))
}
arm_tab <- read_purple("chromosome_arm.tsv") |> mutate(across(meanCopyNumber:maxCopyNumber, as.numeric))
purity <- read_purple("purity.tsv") |>
  transmute(sample_id, purity = as.numeric(purity), ploidy = as.numeric(ploidy), gender)
qc <- samples |>
  select(group_id, sample_id) |>
  pmap(\(group_id, sample_id) {
    read_tsv(path(oa_dir, group_id, "purple", str_c(sample_id, ".purple.qc")), col_names = c("key", "value"),
             col_types = "cc", show_col_types = FALSE) |>
      mutate(sample_id = sample_id)
  }) |>
  list_rbind() |>
  pivot_wider(names_from = key, values_from = value) |>
  transmute(sample_id, amber_gender = AmberGender, purple_qc_status = QCStatus, deleted_genes = as.integer(DeletedGenes))
if (nrow(purity) != nrow(samples) || !all(purity$gender %in% c("MALE", "FEMALE"))) {
  fail("purity.tsv: not one row per sample, or a gender other than MALE or FEMALE")
}
if (anyDuplicated(cnv_gene[c("sample_id", "gene", "transcriptId")])) fail("cnv.gene.tsv: gene and transcript not unique")

# The driver gene panel PURPLE used: the file name from PURPLE's command
# (command.sh, -driver_gene_panel) and its source from the task's staging
# link (command.run, ln -s SOURCE NAME), in every group.
panel_src <- samples |>
  pmap_chr(\(group_id, ...) {
    logs <- path(oa_dir, "logs", group_id, str_c("purple.", group_id, ".command.", c("sh", "run")))
    if (!all(file_exists(logs))) fail("PURPLE task scripts not found: ", str_c(logs, collapse = ", "))
    staged <- read_file(logs[1]) |> str_match("-driver_gene_panel\\s+(\\S+)") |> _[, 2]
    if (is.na(staged)) fail(logs[1], ": no -driver_gene_panel argument")
    src <- read_lines(logs[2]) |> str_match(str_glue("^\\s*ln -s (\\S+) {str_escape(staged)}$")) |> _[, 2] |> na.omit()
    if (length(src) != 1) fail(logs[2], ": no single staging link for ", staged)
    src
  }) |>
  unique()
if (length(panel_src) != 1) fail("groups used different driver gene panels: ", str_c(panel_src, collapse = ", "))
if (!file_exists(panel_src)) fail("driver gene panel not found: ", panel_src)
panel <- read_tsv(panel_src, na = character(), show_col_types = FALSE, progress = FALSE)
if (anyDuplicated(panel$gene)) fail("driver gene panel: a gene is listed twice")

# The cnv.gene.tsv values ORANGE uses for a gene: relative and minor allele
# copy number, and the arm (p or q by the gene's band) whose mean copy
# number it reports as armCopyNumber.
gene_cols <- cnv_gene |>
  transmute(sample_id, gene, transcript = transcriptId, chrom_short = str_remove(chromosome, "^chr"),
            arm = if_else(str_starts(chromosomeBand, "p"), "P", "Q"),
            cnv_gene_start = as.integer(start), cnv_gene_end = as.integer(end),
            cnv_gene_minCopyNumber = as.numeric(minCopyNumber), cnv_gene_maxCopyNumber = as.numeric(maxCopyNumber),
            relativeMinCopyNumber = as.numeric(relativeMinCopyNumber),
            minMinorAlleleCopyNumber = as.numeric(minMinorAlleleCopyNumber),
            somaticRegions = as.integer(somaticRegions), minRegions = as.integer(minRegions),
            minRegionStart = as.integer(minRegionStart), minRegionEnd = as.integer(minRegionEnd),
            minRegionStartSupport, minRegionEndSupport, minRegionMethod,
            depthWindowCount = as.integer(depthWindowCount),
            cnv_gene_driverType = driverType, cnv_gene_reportedStatus = reportedStatus) |>
  left_join(arm_tab |> select(sample_id, chrom_short = chromosome, arm, arm_mean = meanCopyNumber),
            by = c("sample_id", "chrom_short", "arm"), relationship = "many-to-one")

# ---- ORANGE JSON -------------------------------------------------------

# One table per JSON list; nested objects become prefix_field columns.
js <- samples |>
  pmap(\(group_id, sample_id, has_normal, json, ...) {
    j <- jsonlite::fromJSON(json, flatten = TRUE)
    if (j$sampleId != sample_id) fail(json, ": sampleId is ", j$sampleId)
    p <- j$purple
    germline_null <- is.null(p$germlineGainsDels)
    if (germline_null == has_normal) fail(json, ": germlineGainsDels is ", if (germline_null) "null" else "present",
                                          " for a group ", if (has_normal) "with" else "without", " a normal")
    key <- \(x) {
      if (length(x) == 0) return(NULL)
      as_tibble(x) |>
        rename_with(\(n) str_replace(n, "\\.", "_")) |>
        mutate(group_id = group_id, sample_id = sample_id, .before = 1)
    }
    list(somatic = key(p$somaticGainsDels), germline = key(p$germlineGainsDels), arms = key(p$armCopyNumberAbberations))
  })
pick_part <- \(p) map(js, p) |> list_rbind()
# A section that is empty in every sample (for example a cohort with no copy
# number events) becomes a table with no rows and the fields this script reads,
# so every check and sheet still runs, with 0 records.
gain_del_fields <- tibble(
  group_id = character(), sample_id = character(), driver_gene = character(), driver_transcript = character(),
  driver_type = character(), driver_driverLikelihood = double(), driver_likelihoodMethod = character(),
  driver_isCanonical = logical(), driver_category = character(), driver_reportedStatus = character(),
  driver_driverInterpretation = character(), chromosome = character(), chromosomeBand = character(),
  geneRange = character(), exonStart = integer(), exonEnd = integer(), minCopyNumber = double(),
  maxCopyNumber = double(), relativeCopyNumber = double(), armCopyNumber = double(),
  minMinorAlleleCopies = double(), tpm = double(), tpmPercentile = double(), tpmFoldChange = double(),
  plotFilename = character()
)
EMPTY_PART <- list(
  somatic = gain_del_fields |> mutate(germlineAmpDelFields = logical()),
  germline = gain_del_fields |>
    mutate(germlineAmpDelFields_germlineStatus = character(), germlineAmpDelFields_somaticStatus = character(),
           germlineAmpDelFields_germlineMinCopyNumber = double()),
  arms = tibble(group_id = character(), sample_id = character(), chromosome = character(), arm = character(),
                type = character(), copyNumber = double(), relativeCopyNumber = double(),
                driverInterpretation = character())
)
pick_or_empty <- \(p) {
  x <- pick_part(p)
  if (nrow(x) == 0) EMPTY_PART[[p]] else x
}
somatic <- pick_or_empty("somatic")
germline <- pick_or_empty("germline")
arms <- pick_or_empty("arms")

# ---- somaticGainsDels ---------------------------------------------------

cn_types <- c("AMP", "PARTIAL_AMP", "DEL", "HET_DEL", "LOH")
sel_som <- cat_som |> filter(driver %in% cn_types, reportedStatus != "NOT_REPORTED")
no_gene <- anti_join(sel_som, gene_cols, by = c("sample_id", "gene", "transcript"))
if (nrow(no_gene) > 0) fail("somatic catalog copy number rows without a cnv.gene.tsv row (ORANGE drops them): not handled")
som_by <- c("sample_id", driver_gene = "gene", driver_transcript = "transcript", driver_type = "driver")
if (anyDuplicated(sel_som[c("sample_id", "gene", "transcript", "driver")]) ||
    nrow(somatic) != nrow(sel_som) || nrow(anti_join(somatic, sel_som, by = som_by)) > 0) {
  fail("somaticGainsDels are not the somatic driver catalog copy number rows that are not NOT_REPORTED")
}
if (!all(is.na(somatic$germlineAmpDelFields))) fail("somaticGainsDels: germlineAmpDelFields is not null")

# Other copy number rows of the catalog for the same gene and transcript
# (for example LOH next to AMP).
other_types <- sel_som |>
  select(sample_id, gene, transcript, driver) |>
  left_join(cat_som |> filter(driver %in% cn_types) |>
              select(sample_id, gene, transcript, other = driver, other_status = reportedStatus),
            by = c("sample_id", "gene", "transcript"), relationship = "many-to-many") |>
  summarize(catalog_other_types = join_set(str_c(other, ":", other_status)[other != driver]),
            .by = c(sample_id, gene, transcript, driver))
somatic_j <- somatic |>
  left_join(sel_som |> select(sample_id, gene, transcript, driver, cat_chromosome = chromosome,
                              cat_band = chromosomeBand, cat_min = minCopyNumber, cat_max = maxCopyNumber,
                              cat_likelihood = driverLikelihood, cat_method = likelihoodMethod,
                              cat_canonical = isCanonical, cat_category = category, cat_status = reportedStatus,
                              biallelic),
            by = som_by, relationship = "one-to-one") |>
  left_join(gene_cols, by = c("sample_id", driver_gene = "gene", driver_transcript = "transcript"),
            relationship = "many-to-one")
check_all(
  "somaticGainsDels", nrow(somatic_j),
  chromosome = somatic_j$chromosome == somatic_j$cat_chromosome,
  chromosomeBand = somatic_j$chromosomeBand == somatic_j$cat_band,
  minCopyNumber = same_num(somatic_j$minCopyNumber, pmax(0, as.numeric(somatic_j$cat_min))),
  maxCopyNumber = same_num(somatic_j$maxCopyNumber, pmax(0, as.numeric(somatic_j$cat_max))),
  driver_driverLikelihood = same_num(somatic_j$driver_driverLikelihood, somatic_j$cat_likelihood),
  driver_likelihoodMethod = somatic_j$driver_likelihoodMethod == somatic_j$cat_method,
  driver_isCanonical = somatic_j$driver_isCanonical == (somatic_j$cat_canonical == "true"),
  driver_category = somatic_j$driver_category == somatic_j$cat_category,
  driver_reportedStatus = somatic_j$driver_reportedStatus == somatic_j$cat_status,
  driver_driverInterpretation = somatic_j$driver_driverInterpretation == interpret(somatic_j$driver_driverLikelihood),
  relativeCopyNumber = same_num(somatic_j$relativeCopyNumber, somatic_j$relativeMinCopyNumber),
  minMinorAlleleCopies = same_num(somatic_j$minMinorAlleleCopies, somatic_j$minMinorAlleleCopyNumber),
  armCopyNumber = same_num(somatic_j$armCopyNumber, somatic_j$arm_mean),
  geneRange = somatic_j$geneRange == if_else(somatic_j$driver_type == "AMP", "FULL", "PARTIAL"),
  exonStart = is.na(somatic_j$exonStart),
  exonEnd = is.na(somatic_j$exonEnd)
)
somatic_out <- somatic_j |>
  left_join(other_types, by = som_by, relationship = "one-to-one") |>
  transmute(
    group_id, sample_id, driver_gene, driver_type, chromosome, chromosomeBand, geneRange,
    minCopyNumber, maxCopyNumber, relativeCopyNumber, armCopyNumber, minMinorAlleleCopies,
    driver_transcript, driver_isCanonical, driver_category, driver_driverLikelihood, driver_likelihoodMethod,
    driver_driverInterpretation, driver_reportedStatus, exonStart, exonEnd, tpm, tpmPercentile, tpmFoldChange,
    plotFilename,
    # added from PURPLE
    arm, biallelic = biallelic == "true", catalog_other_types, cnv_gene_start, cnv_gene_end,
    cnv_gene_minCopyNumber, cnv_gene_maxCopyNumber, somaticRegions, minRegions, minRegionStart, minRegionEnd,
    minRegionStartSupport, minRegionEndSupport, minRegionMethod, depthWindowCount,
    cnv_gene_driverType, cnv_gene_reportedStatus
  )

# ---- germlineGainsDels --------------------------------------------------

amp_rep <- amp_del |> filter(reportedStatus == "REPORTED")
if (!all(amp_rep$filter == "PASS")) fail("germline_amp_del.tsv: a REPORTED row without filter PASS")
# ORANGE matches the REPORTED germline_amp_del rows by gene name and uses
# the first (file order) for chromosome, band, statuses, exons and range.
# The Inf and -Inf defaults change no value; without them min() and max()
# warn when no row is REPORTED.
amp_by_gene <- amp_rep |>
  mutate(across(c(germlineCopyNumber, tumorCopyNumber), as.numeric)) |>
  summarize(amp_del_rows = n(), first_chromosome = first(chromosome), first_band = first(chromosomeBand),
            first_germline_status = first(germlineStatus), first_tumor_status = first(tumorStatus),
            first_partial = first(isPartial) == "true", any_partial = any(isPartial == "true"),
            first_exon_start = as.integer(first(exonStart)), first_exon_end = as.integer(first(exonEnd)),
            first_tumor_cn = first(tumorCopyNumber), min_tumor_cn = min(tumorCopyNumber, Inf),
            max_tumor_cn = max(tumorCopyNumber, -Inf), min_germline_cn = min(germlineCopyNumber, Inf),
            regionStart = as.integer(first(regionStart)), regionEnd = as.integer(first(regionEnd)),
            amp_del_depthWindowCount = as.integer(first(depthWindowCount)), detectionMethod = first(detectionMethod),
            cohortFrequency = as.integer(first(cohortFrequency)), amp_del_filter = join_set(filter),
            .by = c(sample_id, gene))
germ_types <- c("GERMLINE_DELETION", "GERMLINE_AMP")
sel_germ_all <- cat_germ |> filter(driver %in% germ_types, reportedStatus == "REPORTED")
sel_germ <- sel_germ_all |>
  semi_join(amp_by_gene, by = c("sample_id", "gene")) |>
  semi_join(gene_cols, by = c("sample_id", "gene", "transcript"))
if (nrow(sel_germ) != nrow(sel_germ_all)) {
  fail("REPORTED germline catalog rows without a REPORTED germline_amp_del.tsv row or a cnv.gene.tsv row (ORANGE drops them): not handled")
}
germ_by <- c("sample_id", driver_gene = "gene", driver_transcript = "transcript", driver_type = "driver")
if (anyDuplicated(sel_germ[c("sample_id", "gene", "transcript", "driver")]) ||
    nrow(germline) != nrow(sel_germ) || nrow(anti_join(germline, sel_germ, by = germ_by)) > 0) {
  fail("germlineGainsDels are not the REPORTED germline catalog GERMLINE_DELETION and GERMLINE_AMP rows")
}
germline_j <- germline |>
  left_join(sel_germ |> select(sample_id, gene, transcript, driver, cat_likelihood = driverLikelihood,
                               cat_method = likelihoodMethod, cat_canonical = isCanonical, cat_category = category,
                               cat_status = reportedStatus),
            by = germ_by, relationship = "one-to-one") |>
  left_join(amp_by_gene, by = c("sample_id", driver_gene = "gene"), relationship = "many-to-one") |>
  left_join(gene_cols, by = c("sample_id", driver_gene = "gene", driver_transcript = "transcript"),
            relationship = "many-to-one") |>
  mutate(exp_max = if_else(any_partial, pmax(cnv_gene_maxCopyNumber, first_tumor_cn), first_tumor_cn),
         exp_max = if_else(amp_del_rows > 1, pmax(exp_max, max_tumor_cn), exp_max))
check_all(
  "germlineGainsDels", nrow(germline_j),
  chromosome = germline_j$chromosome == germline_j$first_chromosome,
  chromosomeBand = germline_j$chromosomeBand == germline_j$first_band,
  germlineAmpDelFields_germlineStatus = germline_j$germlineAmpDelFields_germlineStatus == germline_j$first_germline_status,
  germlineAmpDelFields_somaticStatus = germline_j$germlineAmpDelFields_somaticStatus == germline_j$first_tumor_status,
  germlineAmpDelFields_germlineMinCopyNumber = same_num(germline_j$germlineAmpDelFields_germlineMinCopyNumber,
                                                        germline_j$min_germline_cn),
  minCopyNumber = same_num(germline_j$minCopyNumber, germline_j$min_tumor_cn),
  maxCopyNumber = same_num(germline_j$maxCopyNumber, germline_j$exp_max),
  geneRange = germline_j$geneRange == if_else(germline_j$first_partial, "PARTIAL", "FULL"),
  exonStart = germline_j$exonStart == germline_j$first_exon_start,
  exonEnd = germline_j$exonEnd == germline_j$first_exon_end,
  relativeCopyNumber = same_num(germline_j$relativeCopyNumber, germline_j$relativeMinCopyNumber),
  minMinorAlleleCopies = same_num(germline_j$minMinorAlleleCopies, germline_j$minMinorAlleleCopyNumber),
  armCopyNumber = same_num(germline_j$armCopyNumber, germline_j$arm_mean),
  driver_driverLikelihood = same_num(germline_j$driver_driverLikelihood, germline_j$cat_likelihood),
  driver_likelihoodMethod = germline_j$driver_likelihoodMethod == germline_j$cat_method,
  driver_isCanonical = germline_j$driver_isCanonical == (germline_j$cat_canonical == "true"),
  driver_category = germline_j$driver_category == germline_j$cat_category,
  driver_reportedStatus = germline_j$driver_reportedStatus == germline_j$cat_status,
  driver_driverInterpretation = germline_j$driver_driverInterpretation == interpret(germline_j$driver_driverLikelihood)
)
germline_out <- germline_j |>
  transmute(
    group_id, sample_id, driver_gene, germlineAmpDelFields_germlineStatus, germlineAmpDelFields_somaticStatus,
    driver_type, chromosome, chromosomeBand, geneRange, exonStart, exonEnd,
    germlineAmpDelFields_germlineMinCopyNumber, minCopyNumber, maxCopyNumber, relativeCopyNumber, armCopyNumber,
    minMinorAlleleCopies, driver_transcript, driver_isCanonical, driver_category, driver_driverLikelihood,
    driver_likelihoodMethod, driver_driverInterpretation, driver_reportedStatus, tpm, tpmPercentile, tpmFoldChange,
    plotFilename,
    # added from PURPLE germline_amp_del.tsv
    amp_del_rows, regionStart, regionEnd, amp_del_depthWindowCount, detectionMethod, cohortFrequency, amp_del_filter
  )

not_in_panel <- setdiff(c(somatic_out$driver_gene, germline_out$driver_gene), panel$gene)
if (length(not_in_panel) > 0) fail("ORANGE gain/deletion genes not in the driver gene panel: ", str_c(not_in_panel, collapse = ", "))

# ---- pseudoautosomal genes left out (user decision 2026-12-05) ------------

# PURPLE 4.4 gives all of chrX one germline copy in a male sample, PAR1 and
# PAR2 included, so copy number calls of genes there are not reliable
# (Prism/docs/SV_CNV_ISSUES.md 1.2). Every gain/deletion record of a gene
# with any base of any cnv.gene.tsv transcript in PAR1 or PAR2 (GRCh38) is
# left out, in every sample, after the checks above. Arm records are kept.
# The same regions are in scripts/prismCnvReport.R.
par_regions <- tribble(
  ~chromosome, ~par_start, ~par_end,
  "chrX", 10001, 2781479,
  "chrX", 155701383, 156030895,
  "chrY", 10001, 2781479,
  "chrY", 56887903, 57217415
)
par_hits <- cnv_gene |>
  distinct(chromosome, gene, start = as.numeric(start), end = as.numeric(end)) |>
  inner_join(par_regions, by = "chromosome", relationship = "many-to-many") |>
  filter(start <= par_end, end >= par_start)
par_genes <- sort(unique(par_hits$gene))
if (length(par_genes) == 0) fail("cnv.gene.tsv: no gene in PAR1 or PAR2 (chromosome names not chrX, chrY?)")
# Records are matched by gene name: a PAR gene name must not be used on
# another chromosome.
par_off_xy <- cnv_gene |> filter(gene %in% par_genes, !chromosome %in% c("chrX", "chrY"))
if (nrow(par_off_xy) > 0) fail("cnv.gene.tsv: a PAR gene name is also used outside chrX and chrY: ", par_off_xy$gene[1])
n_par_somatic <- sum(somatic_out$driver_gene %in% par_genes)
n_par_germline <- sum(germline_out$driver_gene %in% par_genes)
somatic_out <- somatic_out |> filter(!driver_gene %in% par_genes)
germline_out <- germline_out |> filter(!driver_gene %in% par_genes)
panel <- panel |> mutate(par_gene = gene %in% par_genes)

# ---- chrX and chrY of tumors without a normal left out (user decision 2026-12-11)

# A tumor without a matched normal has both sex calls (purple.qc AmberGender,
# purity.tsv gender) from the tumor alone, and the calls on chrX and chrY
# depend on the sex: PURPLE's chrX amplification threshold, its LOH and DEL
# calls for a male's single chrX and chrY copy, ORANGE's expected ploidy of
# the arms. The user: "I do not want to convolve indeterminate sex assignment
# with real events." The somatic gain/deletion records on chrX or chrY of
# such a tumor are left out, after the checks above and after the PAR step (a
# PAR gene record is counted under par_genes only); so are its chrX and chrY
# arm records, after the arm check below. Germline records exist only for
# tumors with a normal (checked when the JSON is read). The same rule is in
# scripts/prismCnvReport.R.
no_normal <- samples |> filter(!has_normal) |> pull(sample_id)
if (any(germline_out$sample_id %in% no_normal)) fail("germlineGainsDels: a record of a sample without a normal (not handled)")
if (!all(somatic_out$chromosome %in% str_c("chr", c(1:22, "X", "Y")))) {
  fail("somaticGainsDels: a chromosome other than chr1-22, chrX, chrY")
}
n_xy_somatic <- sum(somatic_out$sample_id %in% no_normal & somatic_out$chromosome %in% c("chrX", "chrY"))
somatic_out <- somatic_out |> filter(!(sample_id %in% no_normal & chromosome %in% c("chrX", "chrY")))

# ---- armCopyNumberAbberations ---------------------------------------------

# PurpleInterpreter.buildArmAbberations: expected ploidy is the sample
# ploidy, halved for X and Y if purity.tsv gender is MALE; Y is skipped if
# FEMALE. GAIN: mean > 1.25 x expected; LOSS: mean < 0.75 x expected.
# driverInterpretation HIGH beyond 1.4 or 0.6 x expected (ChrArmCopyNumber).
arm_calc <- arm_tab |>
  left_join(purity, by = "sample_id", relationship = "many-to-one") |>
  filter(!(chromosome == "Y" & gender == "FEMALE")) |>
  mutate(expected_ploidy = if_else(chromosome %in% c("X", "Y") & gender == "MALE", ploidy * 0.5, ploidy),
         exp_type = case_when(meanCopyNumber > (1 + 0.25) * expected_ploidy ~ "GAIN",
                              meanCopyNumber < (1 - 0.25) * expected_ploidy ~ "LOSS"),
         exp_interp = if_else(meanCopyNumber > (1 + 0.4) * expected_ploidy | meanCopyNumber < (1 - 0.4) * expected_ploidy,
                              "HIGH", "LOW"),
         exp_relative = if_else(expected_ploidy > 0, meanCopyNumber / expected_ploidy, 0),
         chromosome = str_c("chr", chromosome)) |>
  filter(!is.na(exp_type))
arm_by <- c("sample_id", "chromosome", "arm", type = "exp_type")
if (nrow(arms) != nrow(arm_calc) || nrow(anti_join(arms, arm_calc, by = arm_by)) > 0) {
  fail("armCopyNumberAbberations are not the arms ORANGE's rule selects from chromosome_arm.tsv")
}
arms_j <- arms |> left_join(arm_calc |> select(-group_id), by = arm_by, relationship = "one-to-one")
check_all(
  "armCopyNumberAbberations", nrow(arms_j),
  copyNumber = same_num(arms_j$copyNumber, arms_j$medianCopyNumber),
  relativeCopyNumber = same_num(arms_j$relativeCopyNumber, arms_j$exp_relative),
  driverInterpretation = arms_j$driverInterpretation == arms_j$exp_interp
)
arms_out <- arms_j |>
  select(group_id, sample_id, chromosome, arm, type, copyNumber, relativeCopyNumber, driverInterpretation,
         meanCopyNumber, minCopyNumber, maxCopyNumber, expected_ploidy)
# The chrX and chrY arm records of tumors without a normal are left out
# (xy_without_normal, above).
n_xy_arms <- sum(arms_out$sample_id %in% no_normal & arms_out$chromosome %in% c("chrX", "chrY"))
arms_out <- arms_out |> filter(!(sample_id %in% no_normal & chromosome %in% c("chrX", "chrY")))

# ---- samples and about ------------------------------------------------

n_by <- \(df, name) count(df, sample_id, name = name)
# One column per type for every sample, also when no sample has a record.
som_types <- samples |>
  select(sample_id) |>
  cross_join(tibble(driver_type = cn_types)) |>
  left_join(count(somatic_out, sample_id, driver_type), by = c("sample_id", "driver_type")) |>
  mutate(n = replace_na(n, 0L)) |>
  pivot_wider(names_from = driver_type, values_from = n, names_prefix = "somatic_")
samples_out <- samples |>
  select(group_id, sample_id, has_normal) |>
  left_join(purity, by = "sample_id") |>
  left_join(qc, by = "sample_id") |>
  left_join(n_by(somatic_out, "somatic_gains_dels"), by = "sample_id") |>
  left_join(som_types, by = "sample_id") |>
  left_join(n_by(cat_som |> filter(driver %in% cn_types), "somatic_catalog_cn_rows"), by = "sample_id") |>
  left_join(n_by(germline_out, "germline_gains_dels"), by = "sample_id") |>
  left_join(germline_out |> count(sample_id, germline_status = germlineAmpDelFields_germlineStatus) |>
              pivot_wider(names_from = germline_status, values_from = n, names_prefix = "germline_"),
            by = "sample_id") |>
  left_join(n_by(arms_out |> filter(type == "GAIN"), "arm_gains"), by = "sample_id") |>
  left_join(n_by(arms_out |> filter(type == "LOSS"), "arm_losses"), by = "sample_id") |>
  mutate(across(c(somatic_gains_dels, starts_with("somatic_"), somatic_catalog_cn_rows, arm_gains, arm_losses),
                \(x) replace_na(x, 0L)),
         across(c(germline_gains_dels, starts_with("germline_")), \(x) if_else(has_normal, replace_na(x, 0L), NA_integer_)))

n_sex_differ <- sum(samples_out$gender != samples_out$amber_gender)
# What sheet about says of the germline records. Without a matched normal in
# the cohort there was nothing to count: no number, not 0 (user decision
# 2026-12-30).
germ_text <- if (any_normal) {
  list(
    not_listed = str_glue("Not listed: {sum(amp_del$reportedStatus != 'REPORTED')} germline_amp_del.tsv rows that are not REPORTED, {sum(amp_del$filter != 'PASS')} of them with a filter other than PASS; and {n_par_germline} records of genes in PAR1 or PAR2 (par_genes)."),
    amplifications = str_glue("This run: {sum(germline_out$germlineAmpDelFields_germlineStatus == 'AMPLIFICATION')} of {nrow(germline_out)} records are germline amplifications typed GERMLINE_DELETION."),
    par = str_glue("Left out: {n_par_somatic} somatic and {n_par_germline} germline records.")
  )
} else {
  list(
    not_listed = "This run: no group has a matched normal, so there are no germline files and nothing to count.",
    amplifications = "This run has no germline records: no group has a matched normal.",
    par = str_glue("Left out: {n_par_somatic} somatic records; this run has no germline records (no group has a matched normal).")
  )
}
about <- tribble(
  ~item, ~definition, ~records,
  "source", "ORANGE 5.0.1 JSON, OUT_DIR/<group>/orange/<sample>.orange.json, section purple. One row per record, with the fields as ORANGE wrote them (nested fields as prefix_field); the columns after them are added by this report from the PURPLE files (see glossary). Source code read at tags orange-v5.0.1 and purple-v4.4.", NA,
  "somatic_gains_dels", as.character(str_glue("PURPLE somatic driver catalog rows of type AMP, PARTIAL_AMP, DEL, HET_DEL or LOH with a reportedStatus other than NOT_REPORTED, that have a cnv.gene.tsv row of the same gene and transcript (PurpleDataLoader, PurpleInterpreter.somaticGainsDelsFromDrivers). Driver panel genes only. The run checks that the JSON holds exactly these rows. Not listed: {sum(cat_som$driver %in% cn_types & cat_som$reportedStatus == 'NOT_REPORTED')} NOT_REPORTED copy number rows of the catalog (panel genes whose panel entry does not report that type), {n_par_somatic} records of genes in PAR1 or PAR2 (par_genes), and {n_xy_somatic} records on chrX or chrY of tumors without a normal (xy_without_normal).")), nrow(somatic_out),
  "PURPLE somatic rules", "PURPLE 4.4 (AmplificationDrivers, DeletionDrivers), per cnv.gene.tsv row of a panel gene. AMP: minimum copy number above ploidy x the panel amplificationRatio (halved for chrX if AMBER calls the sample male); PARTIAL_AMP: only the maximum above it; a gene that misses the threshold but passes 0.85 x the threshold gets the same type with likelihood 0. With QC WARN_HIGH_COPY_NUMBER_NOISE an amplification needs an SV at one end of the minimum region. DEL: minimum copy number below 0.5; HET_DEL (autosomes): minimum / ploidy below the panel hetDeletionThreshold; LOH: minimum minor allele copy number below 0.5, if not DEL or HET_DEL. With QC WARN_DELETED_GENES or WARN_HIGH_COPY_NUMBER_NOISE a deletion or LOH needs SVs at both ends of the minimum region, or under 10 Mb with an SV at one end and a centromere or telomere at the other. REPORTED if the panel reports that type for the gene (reportAmplification, reportDeletion, reportHetDeletion, reportLoh), else NOT_REPORTED.", NA,
  "cnv_gene_driverType", "PURPLE writes the type of each catalog row into the gene's cnv.gene.tsv row, amplifications first, then deletions and LOH, so a gene with both an AMP and an LOH row shows LOH in cnv.gene.tsv. The catalog, not cnv.gene.tsv, is the full list; catalog_other_types shows the other rows.", NA,
  "germline_gains_dels", as.character(str_glue("PURPLE germline driver catalog rows of type GERMLINE_DELETION or GERMLINE_AMP with reportedStatus REPORTED that have a REPORTED germline_amp_del.tsv row of the gene and a cnv.gene.tsv row (GermlineGainDeletionFactory). Null in the JSON of tumor-only groups, which have no germline PURPLE run. The run checks that the JSON holds exactly these rows. {germ_text$not_listed}")), if (any_normal) nrow(germline_out) else NA_integer_,
  "PURPLE germline rules", "PURPLE 4.4 (GermlineStatusCalcs, GermlineAmpDelFinder). Each copy number region gets a germline status from the normal's read depth ratio; a region with HOM_DELETION, HET_DELETION or AMPLIFICATION (extended by 500 bases at an end without a germline SV) that overlaps an exon gives one germline_amp_del.tsv row per gene. filter: LOW_DEPTH_NO_SVS (fewer than 2 depth windows and no SV at either end), INCONSISTENT_CN (deletions only: the tumor copy number exceeds the major allele copy number of the overlapping copy number segment by more than max(0.5, 0.2 x that major allele copy number)), COHORT_FREQ (the region's count in Hartwig's file cohort_germline_amp_del_freq.38.csv is 4 or more), else PASS. Only PASS rows of panel genes get a reportedStatus and a catalog row. REPORTED: an amplification if the panel's reportGermlineAmplification is TRUE; a deletion if reportGermlineDeletion is ANY or VARIANT_NOT_LOST, or WILDTYPE_LOST and the deletion is homozygous.", NA,
  "driver_type GERMLINE_DELETION", as.character(str_glue("PURPLE 4.4 gives every germline catalog row from germline_amp_del.tsv the type GERMLINE_DELETION, also for germline amplifications (GermlineAmpDelFinder: .driver(DriverType.GERMLINE_DELETION); GERMLINE_AMP exists but is not used). ORANGE copies the type. germlineAmpDelFields_germlineStatus says what the event is. {germ_text$amplifications}")), NA,
  "driver_gene_panel", as.character(str_glue("The driver gene panel of this run, as written: {path_file(panel_src)}, {nrow(panel)} genes, one row per gene. oncoanalyser 3.0.0 hands it to its SAGE, PAVE, PURPLE, LINX, Isofox (not run here), bam-tools and QSEE steps; the parameter driver_gene_panel replaces it. PURPLE makes somatic and germline copy number catalog rows only for these genes, and its report* columns decide REPORTED (sheet about, PURPLE rules). Source path, read from PURPLE's task script (out/logs/<group>/purple.<group>.command.run, the same in every group): {panel_src}. The run checks that every gene of the two gain/deletion sheets is in it. Added column par_gene: genes in PAR1 or PAR2 (par_genes).")), nrow(panel),
  "par_genes", as.character(str_glue("Left out of this report (user decision of 2026-12-05): the gain/deletion records of every gene in a pseudoautosomal region, in every sample, because their copy number cannot be called reliably at this time. PURPLE 4.4 gives all of chrX one germline copy in a male sample, PAR1 and PAR2 included, although these regions have two copies (one on chrX, one on chrY). A gene is left out when any base of any of its cnv.gene.tsv transcripts is in PAR1 (chrX and chrY 10,001-2,781,479) or PAR2 (chrX 155,701,383-156,030,895, chrY 56,887,903-57,217,415), GRCh38. The checks against the PURPLE files run on every record before this step. {germ_text$par} The panel genes concerned have par_gene TRUE in sheet driver_gene_panel. Arm records are kept (except chrX and chrY of tumors without a normal, xy_without_normal); the chrX p arm includes PAR1.")), NA,
  "xy_without_normal", as.character(str_glue("Left out of this report (user decision of 2026-12-11): the somatic gain/deletion records and the arm records on chrX or chrY of every tumor without a matched normal (has_normal FALSE). In such a tumor both sex calls come from the tumor alone (sex), and the calls on chrX and chrY depend on the sex: PURPLE's chrX amplification threshold, its LOH and DEL calls for a male's single chrX and chrY copy, ORANGE's expected ploidy of the arms. The user: 'I do not want to convolve indeterminate sex assignment with real events.' Applies to {length(no_normal)} of the {nrow(samples)} samples. Tumors with a normal keep their chrX and chrY records, except the gain/deletion records of PAR genes. The checks against the PURPLE files run on every record before this step, and the PAR step before it, so a PAR gene record of these tumors is counted under par_genes only. Left out: {n_xy_somatic} somatic gain/deletion records and {n_xy_arms} arm records. No germline records: they exist only for tumors with a normal. The SV and SNV reports keep chrX and chrY of every tumor.")), NA,
  "arm_gains_losses", as.character(str_glue("Chromosome arms of chromosome_arm.tsv whose mean copy number is above 1.25 (GAIN) or below 0.75 (LOSS) x the expected ploidy: the sample ploidy, halved for chrX and chrY if purity.tsv gender is MALE; chrY is skipped if FEMALE (PurpleInterpreter.buildArmAbberations). driverInterpretation HIGH beyond 1.4 or 0.6 x the expected ploidy, else LOW. The arm is selected by its mean, but copyNumber is the median (ORANGE error; meanCopyNumber is added). The run recomputes the list and checks it. After that check, {n_xy_arms} records on chrX or chrY of tumors without a normal are left out (xy_without_normal).")), nrow(arms_out),
  "geneRange", "ORANGE error in somatic_gains_dels: geneRange is FULL for AMP and PARTIAL for every other type, also for a deletion of the whole gene. In germline_gains_dels it is FULL or PARTIAL from germline_amp_del.tsv isPartial of the gene's first row.", NA,
  "sex", as.character(str_glue("PURPLE's amplification threshold for chrX uses AMBER's sex (purple.qc AmberGender, column amber_gender); ORANGE's arm calls use purity.tsv gender (column gender). They differ in {n_sex_differ} sample(s) of this run. For a tumor without a normal both come from the tumor alone; that is why its chrX and chrY records are left out (xy_without_normal).")), NA,
  "link", "Added columns: somatic records from the catalog row (biallelic, catalog_other_types) and the cnv.gene.tsv row of the gene and transcript (cnv_gene_*, the minimum region and its support); germline records from the REPORTED germline_amp_del.tsv rows of the gene (first row in file order, as ORANGE uses it); arms from the chromosome_arm.tsv row and the expected ploidy.", NA
)

# ---- write ---------------------------------------------------------------

sheets <- list(
  somatic_gains_dels = somatic_out,
  germline_gains_dels = germline_out,
  driver_gene_panel = panel,
  arm_gains_losses = arms_out,
  samples = samples_out,
  about = about
)

glossary_text <- c(
  # keys
  group_id = "oncoanalyser group (one tumor, with its normal if any).",
  sample_id = "Tumor sample ID (ORANGE sampleId).",
  # ORANGE gain/deletion fields
  driver_gene = "ORANGE driver.gene: the gene (driver catalog gene).",
  driver_type = "ORANGE driver.type: driver catalog type. Somatic: AMP, PARTIAL_AMP, DEL, HET_DEL or LOH (rules: sheet about). Germline: always GERMLINE_DELETION in PURPLE 4.4, also for germline amplifications (sheet about).",
  chromosome = "ORANGE: chromosome. Somatic: driver catalog chromosome; germline: first germline_amp_del.tsv row of the gene; arms: chromosome_arm.tsv chromosome with chr added.",
  chromosomeBand = "ORANGE: cytoband. Somatic: driver catalog chromosomeBand; germline: first germline_amp_del.tsv row of the gene.",
  geneRange = "ORANGE: FULL or PARTIAL. Somatic: FULL for AMP, PARTIAL for every other type (ORANGE error: also for a whole-gene deletion). Germline: from isPartial of the first germline_amp_del.tsv row of the gene.",
  minCopyNumber = "ORANGE. Somatic: driver catalog minCopyNumber (= cnv.gene.tsv minCopyNumber), negative values set to 0. Germline: lowest tumorCopyNumber of the gene's REPORTED germline_amp_del.tsv rows. arm_gains_losses (added): chromosome_arm.tsv minCopyNumber.",
  maxCopyNumber = "ORANGE. Somatic: driver catalog maxCopyNumber, negative values set to 0. Germline: tumorCopyNumber of the first germline_amp_del.tsv row; if any row is partial, at least the cnv.gene.tsv maxCopyNumber; with several rows, the highest tumorCopyNumber. arm_gains_losses (added): chromosome_arm.tsv maxCopyNumber.",
  relativeCopyNumber = "ORANGE. Gains/deletions: cnv.gene.tsv relativeMinCopyNumber (minimum copy number / ploidy). Arms: mean copy number / expected ploidy.",
  armCopyNumber = "ORANGE: mean copy number (chromosome_arm.tsv meanCopyNumber) of the arm holding the gene (P if the gene's cnv.gene.tsv band starts with p, else Q).",
  minMinorAlleleCopies = "ORANGE: cnv.gene.tsv minMinorAlleleCopyNumber: lowest minor allele copy number over the gene.",
  driver_transcript = "ORANGE driver.transcript: driver catalog transcript.",
  driver_isCanonical = "ORANGE driver.isCanonical: TRUE if the transcript is the canonical one.",
  driver_category = "ORANGE driver.category: TSG or ONCO (panel likelihoodType; ONCO for every amplification).",
  driver_driverLikelihood = "ORANGE driver.driverLikelihood: driver catalog driverLikelihood. AMP, PARTIAL_AMP: 1, or 0 for a gene that passes only 0.85 x the threshold; DEL 1; HET_DEL, LOH 0; germline 1.",
  driver_likelihoodMethod = "ORANGE driver.likelihoodMethod: driver catalog likelihoodMethod (AMP, DEL, GERMLINE).",
  driver_driverInterpretation = "ORANGE driver.driverInterpretation: HIGH if driverLikelihood is 0.8 or more, MEDIUM if 0.2 or more, else LOW.",
  driver_reportedStatus = "ORANGE driver.reportedStatus: always REPORTED here.",
  exonStart = "ORANGE: first exon of the transcript in the region. Somatic: always empty (null). Germline: germline_amp_del.tsv exonStart of the first row.",
  exonEnd = "ORANGE: last exon of the transcript in the region. Somatic: always empty (null). Germline: germline_amp_del.tsv exonEnd of the first row.",
  tpm = "ORANGE: gene expression (Isofox); empty: no RNA data (null).",
  tpmPercentile = "ORANGE: expression percentile in Isofox's cohort; empty: no RNA data (null).",
  tpmFoldChange = "ORANGE: expression / cohort median; empty: no RNA data (null).",
  plotFilename = "ORANGE: LINX plot (reportable folder) of the cluster of the gene's first LINX drivers.tsv entry with a gain event (for AMP, PARTIAL_AMP) or a deletion or LOH event (for DEL); empty for HET_DEL, LOH, if there is no such entry or plot, and for germline records.",
  germlineAmpDelFields_germlineStatus = "ORANGE germlineAmpDelFields.germlineStatus: germline_amp_del.tsv germlineStatus of the first row: the event in the normal (HOM_DELETION, HET_DELETION or AMPLIFICATION). This, not driver_type, says whether it is a gain or a loss.",
  germlineAmpDelFields_somaticStatus = "ORANGE germlineAmpDelFields.somaticStatus: germline_amp_del.tsv tumorStatus of the first row: the germline status, except a HET_DELETION whose tumor copy number is below 0.5 becomes HOM_DELETION.",
  germlineAmpDelFields_germlineMinCopyNumber = "ORANGE germlineAmpDelFields.germlineMinCopyNumber: lowest germlineCopyNumber (2 x the normal's read depth ratio) of the gene's REPORTED germline_amp_del.tsv rows.",
  # added to somatic
  arm = "Arm, P or Q. somatic_gains_dels (added): the arm of armCopyNumber. arm_gains_losses: ORANGE field.",
  biallelic = "Added: driver catalog biallelic (TRUE for DEL).",
  catalog_other_types = "Added: other copy number rows of the somatic driver catalog for the same gene and transcript, as type:reportedStatus, joined with ;. Empty: none.",
  cnv_gene_start = "Added: cnv.gene.tsv start of the gene.",
  cnv_gene_end = "Added: cnv.gene.tsv end of the gene.",
  cnv_gene_minCopyNumber = "Added: cnv.gene.tsv minCopyNumber, as PURPLE wrote it (can be negative).",
  cnv_gene_maxCopyNumber = "Added: cnv.gene.tsv maxCopyNumber, as PURPLE wrote it.",
  somaticRegions = "Added: cnv.gene.tsv somaticRegions: copy number segments overlapping the gene.",
  minRegions = "Added: cnv.gene.tsv minRegions: separate runs of segments at the gene's minimum copy number.",
  minRegionStart = "Added: cnv.gene.tsv minRegionStart: start of the first segment at the gene's minimum copy number.",
  minRegionEnd = "Added: cnv.gene.tsv minRegionEnd: end of the last segment at the minimum.",
  minRegionStartSupport = "Added: cnv.gene.tsv minRegionStartSupport: what starts the first segment at the minimum (an SV type: BND, INV, DEL, SGL, INS, INF, DUP, MULTIPLE; or CENTROMERE, TELOMERE, EXCL, UNKNOWN or NONE).",
  minRegionEndSupport = "Added: cnv.gene.tsv minRegionEndSupport: what ends the last segment at the minimum.",
  minRegionMethod = "Added: cnv.gene.tsv minRegionMethod: how PURPLE set the copy number of the last segment at the minimum (BAF_WEIGHTED, STRUCTURAL_VARIANT, NON_DIPLOID, LONG_ARM and others).",
  depthWindowCount = "Added: cnv.gene.tsv depthWindowCount: read depth windows (1 kb) in the segments at the minimum.",
  cnv_gene_driverType = "Added: cnv.gene.tsv driverType: the last copy number type PURPLE set for the gene (sheet about, cnv_gene_driverType).",
  cnv_gene_reportedStatus = "Added: cnv.gene.tsv reportedStatus of that type.",
  # added to germline
  amp_del_rows = "Added: number of REPORTED germline_amp_del.tsv rows of the gene (regions); ORANGE uses the first.",
  regionStart = "Added: germline_amp_del.tsv regionStart of the first row.",
  regionEnd = "Added: germline_amp_del.tsv regionEnd of the first row.",
  amp_del_depthWindowCount = "Added: germline_amp_del.tsv depthWindowCount of the first row: read depth windows in the region.",
  detectionMethod = "Added: germline_amp_del.tsv detectionMethod of the first row.",
  cohortFrequency = "Added: germline_amp_del.tsv cohortFrequency of the first row: samples of Hartwig's cohort file with the region.",
  amp_del_filter = "Added: germline_amp_del.tsv filter of the gene's REPORTED rows (always PASS: only PASS rows can be REPORTED).",
  # driver gene panel (DriverGenePanel.38.tsv columns, as written)
  gene = "Panel: gene symbol.",
  reportMissense = "Panel: report somatic missense variants (TRUE/FALSE).",
  reportNonsense = "Panel: report somatic nonsense variants.",
  reportSplice = "Panel: report somatic splice variants.",
  reportDeletion = "Panel: PURPLE reports a somatic DEL (minimum copy number below 0.5) of the gene.",
  reportHetDeletion = "Panel: PURPLE reports a somatic HET_DEL of the gene (FALSE for every gene of this panel).",
  hetDeletionThreshold = "Panel: HET_DEL when minimum copy number / ploidy is below this (autosomes).",
  reportLoh = "Panel: PURPLE reports a somatic LOH of the gene.",
  reportDisruption = "Panel: LINX reports a disruptive breakend in the gene.",
  reportAmplification = "Panel: PURPLE reports a somatic AMP or PARTIAL_AMP of the gene.",
  amplificationRatio = "Panel: AMP when minimum copy number is above ploidy x this (halved on chrX for a male sample).",
  reportSomaticHotspot = "Panel: report somatic hotspot variants.",
  likelihoodType = "Panel: TSG or ONCO; the driver category of the gene's deletion, LOH and germline rows (amplifications are always ONCO).",
  reportGermlineVariant = "Panel: germline variant reporting mode (NONE, ANY, VARIANT_NOT_LOST).",
  reportGermlineHotspot = "Panel: germline hotspot reporting mode (NONE, ANY, VARIANT_NOT_LOST).",
  reportGermlineDisruption = "Panel: germline disruption reporting mode (NONE, ANY, VARIANT_NOT_LOST).",
  reportGermlineDeletion = "Panel: germline deletion reporting mode. PURPLE reports a germline deletion if ANY or VARIANT_NOT_LOST, or if WILDTYPE_LOST and the deletion is homozygous; never if NONE.",
  reportGermlineAmplification = "Panel: PURPLE reports a germline amplification of the gene (TRUE/FALSE).",
  additionalReportedTranscripts = "Panel: transcripts reported in addition to the canonical one; empty: none.",
  reportPGX = "Panel: report pharmacogenomic results for the gene.",
  reportHighExpression = "Panel: report high expression (RNA).",
  reportNovelSpliceJunction = "Panel: report novel splice junctions (RNA).",
  par_gene = "Added: TRUE if the gene has a base in PAR1 or PAR2; its gain/deletion records are left out of this report (sheet about, par_genes).",
  # arms
  type = "ORANGE: GAIN or LOSS.",
  copyNumber = "ORANGE: chromosome_arm.tsv medianCopyNumber of the arm (the arm is selected by its mean; see meanCopyNumber).",
  driverInterpretation = "ORANGE: HIGH if the mean is above 1.4 or below 0.6 x the expected ploidy, else LOW.",
  meanCopyNumber = "Added: chromosome_arm.tsv meanCopyNumber: the value ORANGE tests.",
  expected_ploidy = "Added: sample ploidy, halved for chrX and chrY if purity.tsv gender is MALE.",
  # samples
  has_normal = "TRUE if the group has a matched normal (germline records exist only then). Without one, the chrX and chrY records are left out (sheet about, xy_without_normal).",
  purity = "purity.tsv purity.",
  ploidy = "purity.tsv ploidy.",
  gender = "purity.tsv gender: the sex ORANGE uses for the arm calls.",
  amber_gender = "purple.qc AmberGender: the sex PURPLE uses for the chrX amplification threshold.",
  purple_qc_status = "purple.qc QCStatus (WARN_DELETED_GENES and WARN_HIGH_COPY_NUMBER_NOISE change the somatic rules; sheet about).",
  deleted_genes = "purple.qc DeletedGenes: genes (not chrY) with minimum copy number below 0.5.",
  somatic_gains_dels = "Number of ORANGE somatic gain/deletion records of the sample.",
  somatic_AMP = "Of these, type AMP.",
  somatic_PARTIAL_AMP = "Of these, type PARTIAL_AMP.",
  somatic_DEL = "Of these, type DEL.",
  somatic_HET_DEL = "Of these, type HET_DEL.",
  somatic_LOH = "Of these, type LOH.",
  somatic_catalog_cn_rows = "Copy number rows of the somatic driver catalog, REPORTED and NOT_REPORTED, for scale.",
  germline_gains_dels = "Number of ORANGE germline gain/deletion records; empty for tumor-only groups (null in the JSON).",
  germline_AMPLIFICATION = "Of these, germlineStatus AMPLIFICATION.",
  germline_HET_DELETION = "Of these, germlineStatus HET_DELETION.",
  germline_HOM_DELETION = "Of these, germlineStatus HOM_DELETION.",
  arm_gains = "Number of arms ORANGE calls GAIN.",
  arm_losses = "Number of arms ORANGE calls LOSS.",
  # about
  item = "Record type or term described on that row.",
  definition = "Definition of the item.",
  records = str_c("Number of rows of that sheet (ORANGE records of that type, all samples; genes for driver_gene_panel).",
                  if (any_normal) "" else " Empty for germline_gains_dels: no group has a matched normal."),
  # glossary
  columnName = "Column name.",
  sheets = "Sheets that have the column.",
  description = "What the column holds. 'ORANGE:' a field of the ORANGE JSON as written (source at orange-v5.0.1); 'Added:' a column this report adds from the PURPLE files; 'Panel:' a column of the driver gene panel file as written."
)
glossary_cols <- c("columnName", "sheets", "description")
glossary <- imap(c(sheets, list(glossary = set_names(vector("list", 3), glossary_cols))),
                 \(d, nm) tibble(columnName = names(d), sheet = nm)) |>
  bind_rows() |>
  group_by(columnName) |>
  summarize(sheets = str_c(sheet, collapse = ", "), first = min(cur_group_rows()), .groups = "drop") |>
  arrange(first) |>
  select(-first)
missing <- setdiff(glossary$columnName, names(glossary_text))
if (length(missing) > 0) fail("glossary: no description for ", str_c(missing, collapse = ", "))
# Germline status columns exist only for statuses present in the run.
unused <- setdiff(names(glossary_text), glossary$columnName) |> str_subset("^germline_(HET|HOM|AMP)", negate = TRUE)
if (length(unused) > 0) fail("glossary: description for no column: ", str_c(unused, collapse = ", "))
sheets$glossary <- glossary |> mutate(description = unname(glossary_text[columnName]))

dir_create(cnv_dir)
wb <- openxlsx::createWorkbook()
openxlsx::modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
for (nm in names(sheets)) {
  openxlsx::addWorksheet(wb, nm)
  has_filter <- !nm %in% c("about", "glossary")
  openxlsx::writeData(wb, nm, sheets[[nm]], withFilter = has_filter,
                      headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::freezePane(wb, nm, firstRow = TRUE)
  openxlsx::setColWidths(wb, nm, cols = seq_along(sheets[[nm]]),
                         widths = column_widths(sheets[[nm]], filter = has_filter))
}
for (nm in c("about", "glossary")) {
  openxlsx::setColWidths(wb, nm, cols = 2 + (nm == "glossary"), widths = 100)
  openxlsx::addStyle(wb, nm, openxlsx::createStyle(wrapText = TRUE, valign = "top"),
                     rows = seq_len(nrow(sheets[[nm]]) + 1), cols = seq_along(sheets[[nm]]), gridExpand = TRUE)
}
# Explicit window size: without it Excel for Mac opens the file full screen.
wb$workbook$bookViews <- str_c('<bookViews><workbookView xWindow="4000" yWindow="3000" ',
                               'windowWidth="32000" windowHeight="20000"/></bookViews>')
xlsx_file <- path(cnv_dir, "orange_cnv_report.xlsx")
openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)

print(about |> filter(!is.na(records)) |> select(item, records))
message("-> ", xlsx_file)
