# Prism CNV report: the somatic copy number events of every gene of PURPLE's
# gene table (cnv.gene.tsv), in every tumor, by PURPLE 4.4's copy number
# driver rules applied to all genes, not only to the genes of the driver gene
# panel, and with no REPORTED selection. Genes in PAR1 and PAR2 are left out
# (user decision 2026-12-05), and so are the chrX and chrY genes and arms of
# tumors without a matched normal (user decision 2026-12-11). Description:
# Prism/docs/CNV_REPORT.md.
#
#   Rscript --vanilla Prism/scripts/prismCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
#
# OUT_DIR (oncoanalyser output) defaults to out, DB_DIR to res/prism/db,
# CNV_DIR to res/prism/cnv. Reads DB_DIR/samples.tsv, these PURPLE files in
# OUT_DIR/<group>/purple/: cnv.gene.tsv, driver.catalog.somatic.tsv,
# chromosome_arm.tsv, purity.tsv, purple.qc; and the driver gene panel and
# Ensembl data cache PURPLE used, located from PURPLE's task scripts in
# OUT_DIR/logs/<group>/. Writes CNV_DIR/prism_cnv_report.xlsx (sheets genes,
# events_hc, arms, samples, all_events, about, glossary) and
# CNV_DIR/prism_cnv_gene_events.csv (the all_events sheet).
#
# Sheets (user decisions 2026-12-05): genes counts the tumors with AMP or DEL
# of each gene in events_hc; events_hc holds the AMP rows above
# the threshold and the DEL rows, of protein-coding genes (Ensembl biotype
# of the canonical transcript), that PURPLE's QC rule keeps; all_events holds
# every record of every gene and type.
#
# PURPLE's rules (source at tag purple-v4.4: AmplificationDrivers,
# DeletionDrivers, PurpleCommon, SegmentSupport), per cnv.gene.tsv row:
#   AMP          minCopyNumber > ploidy x amplificationRatio, halved on chrX
#                if purple.qc AmberGender is MALE
#   PARTIAL_AMP  only maxCopyNumber above that threshold
#                a gene that passes only 0.85 x the threshold gets the same
#                type with likelihood 0 (amp_candidate here)
#   DEL          minCopyNumber < 0.5
#   HET_DEL      autosomes, not DEL: minCopyNumber / ploidy < hetDeletionThreshold
#   LOH          not DEL or HET_DEL: minMinorAlleleCopyNumber < 0.5
# PURPLE runs these only for panel genes and drops some records by QC status;
# here that QC rule is a column (purple_qc_rule) in all_events and a filter
# only for events_hc and genes. For the panel
# genes the run checks that the records PURPLE's rules keep are exactly the
# copy number rows of PURPLE's somatic driver catalog, and stops otherwise.
# Germline copy number is not in this report (user decision 2026-12-05).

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
# Numbers written by PURPLE as text; compare with a tolerance for the decimal
# to binary conversion.
same_num <- \(a, b) abs(as.numeric(a) - as.numeric(b)) < 1e-6

# PURPLE 4.4 constants (purple-v4.4).
MAX_COPY_NUMBER_DEL <- 0.5     # DeletionDrivers.MAX_COPY_NUMBER_DEL
LOH_MINOR_ALLELE_CN <- 0.5     # PurpleCommon.LOH_MINOR_ALLEL_CN
AMP_CANDIDATE_RATIO <- 0.85    # PurpleCommon.DRIVER_AMPLIFICATION_CANDIDATE_PLOIDY_RATIO
SHORT_DEL_LENGTH <- 10000000   # DeletionDrivers.SHORT_DEL_LENGTH
# SegmentSupport: the values with isSV TRUE, and the others.
SV_SUPPORT <- c("BND", "INV", "DEL", "SGL", "INS", "INF", "DUP", "MULTIPLE")
OTHER_SUPPORT <- c("CENTROMERE", "TELOMERE", "NONE", "EXCL", "UNKNOWN")
MERE <- c("CENTROMERE", "TELOMERE")
CN_TYPES <- c("AMP", "PARTIAL_AMP", "DEL", "HET_DEL", "LOH")
CHROMOSOMES <- str_c("chr", c(1:22, "X", "Y"))
XLSX_MAX_ROWS <- 1048575

# Pseudoautosomal regions, GRCh38 (user decision 2026-12-05): PURPLE 4.4
# gives all of chrX one germline copy in a male sample, PAR1 and PAR2
# included, so copy number calls of genes there are not reliable
# (Prism/docs/SV_CNV_ISSUES.md 1.2). Every record of a gene with any base of
# any cnv.gene.tsv transcript in these regions is left out, in every sample,
# after the check against the catalog. Arm rows are kept. The same regions
# are in scripts/orangeCnvReport.R.
par_regions <- tribble(
  ~chromosome, ~par_start, ~par_end,
  "chrX", 10001, 2781479,
  "chrX", 155701383, 156030895,
  "chrY", 10001, 2781479,
  "chrY", 56887903, 57217415
)

samples <- read_tsv(path(db_dir, "samples.tsv"), col_types = cols(.default = "c"), na = character(),
                    show_col_types = FALSE) |>
  mutate(has_normal = normal_id != "")

# ---- PURPLE files -------------------------------------------------------

read_purple <- function(suffix) {
  samples |>
    select(group_id, sample_id) |>
    pmap(\(group_id, sample_id) {
      f <- path(oa_dir, group_id, "purple", str_c(sample_id, ".purple.", suffix))
      if (!file_exists(f)) fail("PURPLE file not found: ", f)
      read_tsv(f, col_types = cols(.default = "c"), na = character(), show_col_types = FALSE, progress = FALSE) |>
        mutate(group_id = group_id, sample_id = sample_id, .before = 1)
    }) |>
    list_rbind()
}

cnv_gene <- read_purple("cnv.gene.tsv")
cat_som <- read_purple("driver.catalog.somatic.tsv")
arm_tab <- read_purple("chromosome_arm.tsv") |> mutate(across(meanCopyNumber:maxCopyNumber, as.numeric))
purity <- read_purple("purity.tsv") |>
  transmute(sample_id, purity = as.numeric(purity), ploidy = as.numeric(ploidy), purple_gender = gender)
qc <- samples |>
  select(group_id, sample_id) |>
  pmap(\(group_id, sample_id) {
    read_tsv(path(oa_dir, group_id, "purple", str_c(sample_id, ".purple.qc")), col_names = c("key", "value"),
             col_types = "cc", show_col_types = FALSE) |>
      mutate(sample_id = sample_id)
  }) |>
  list_rbind() |>
  pivot_wider(names_from = key, values_from = value) |>
  transmute(sample_id, amber_gender = AmberGender, purple_qc_status = QCStatus)

genders <- c("MALE", "FEMALE", "MALE_KLINEFELTER")
if (nrow(purity) != nrow(samples) || nrow(qc) != nrow(samples) || anyNA(purity$ploidy) ||
    !all(c(purity$purple_gender, qc$amber_gender) %in% genders)) {
  fail("purity.tsv or purple.qc: not one row per sample, no ploidy, or a sex other than ", str_c(genders, collapse = ", "))
}
sample_info <- samples |>
  select(group_id, sample_id, has_normal) |>
  left_join(purity, by = "sample_id", relationship = "one-to-one") |>
  left_join(qc, by = "sample_id", relationship = "one-to-one") |>
  mutate(
    qc_flags = str_split(purple_qc_status, ","),
    # AmplificationDrivers: an amplification needs an SV at one end with
    # WARN_HIGH_COPY_NUMBER_NOISE. DeletionDrivers: a DEL, HET_DEL or LOH
    # needs SV support with WARN_DELETED_GENES or WARN_HIGH_COPY_NUMBER_NOISE.
    amp_rule_applies = map_lgl(qc_flags, \(f) "WARN_HIGH_COPY_NUMBER_NOISE" %in% f),
    del_rule_applies = map_lgl(qc_flags, \(f) any(c("WARN_DELETED_GENES", "WARN_HIGH_COPY_NUMBER_NOISE") %in% f))
  ) |>
  select(-qc_flags)

# ---- driver gene panel ----------------------------------------------------

# An input PURPLE used: the staged name from PURPLE's command (command.sh,
# -<arg>) and its source from the task's staging link (command.run, ln -s
# SOURCE NAME). It must be the same in every group.
purple_input <- function(arg) {
  src <- samples |>
    pmap_chr(\(group_id, ...) {
      logs <- path(oa_dir, "logs", group_id, str_c("purple.", group_id, ".command.", c("sh", "run")))
      if (!all(file_exists(logs))) fail("PURPLE task scripts not found: ", str_c(logs, collapse = ", "))
      staged <- read_file(logs[1]) |> str_match(str_glue("(?:^|\\s)-{arg}\\s+(\\S+)")) |> _[, 2]
      if (is.na(staged)) fail(logs[1], ": no -", arg, " argument")
      src <- read_lines(logs[2]) |> str_match(str_glue("^\\s*ln -s (\\S+) {str_escape(staged)}$")) |> _[, 2] |> na.omit()
      if (length(src) != 1) fail(logs[2], ": no single staging link for ", staged)
      src
    }) |>
    unique()
  if (length(src) != 1) fail("groups used different -", arg, ": ", str_c(src, collapse = ", "))
  if (!file_exists(src)) fail("-", arg, " not found: ", src)
  src
}

panel_src <- purple_input("driver_gene_panel")
panel <- read_tsv(panel_src, col_types = cols(.default = "c"), na = character(), show_col_types = FALSE,
                  progress = FALSE)
if (anyDuplicated(panel$gene)) fail("driver gene panel: a gene is listed twice")
# The thresholds are per gene in the panel. Genes outside the panel get the
# panel's value, so it must be the same for every panel gene.
amp_ratio <- unique(as.numeric(panel$amplificationRatio))
het_del_threshold <- unique(as.numeric(panel$hetDeletionThreshold))
if (length(amp_ratio) != 1 || length(het_del_threshold) != 1 || anyNA(c(amp_ratio, het_del_threshold))) {
  fail("driver gene panel: amplificationRatio or hetDeletionThreshold differs between genes (not handled)")
}
report_flag <- c(AMP = "reportAmplification", PARTIAL_AMP = "reportAmplification", DEL = "reportDeletion",
                 HET_DEL = "reportHetDeletion", LOH = "reportLoh")
panel_reports <- panel |>
  select(gene, all_of(unique(report_flag))) |>
  pivot_longer(-gene, names_to = "flag", values_to = "value") |>
  inner_join(enframe(report_flag, name = "event", value = "flag"), by = "flag", relationship = "many-to-many") |>
  transmute(gene, event, panel_reports_event = value == "TRUE")
if (!all(panel[unique(report_flag)] |> unlist() %in% c("TRUE", "FALSE"))) fail("driver gene panel: report flag not TRUE or FALSE")

# ---- gene table -----------------------------------------------------------

genes <- cnv_gene |>
  transmute(
    group_id, sample_id, gene, transcript = transcriptId, is_canonical = isCanonical == "true",
    chromosome, band = chromosomeBand, gene_start = as.integer(start), gene_end = as.integer(end),
    min_copy_number = as.numeric(minCopyNumber), max_copy_number = as.numeric(maxCopyNumber),
    min_minor_allele_copy_number = as.numeric(minMinorAlleleCopyNumber),
    relative_min_copy_number = as.numeric(relativeMinCopyNumber),
    somatic_regions = as.integer(somaticRegions), min_regions = as.integer(minRegions),
    min_region_start = as.integer(minRegionStart), min_region_end = as.integer(minRegionEnd),
    min_region_start_support = minRegionStartSupport, min_region_end_support = minRegionEndSupport,
    min_region_method = minRegionMethod, depth_window_count = as.integer(depthWindowCount)
  )
if (anyDuplicated(genes[c("sample_id", "gene", "transcript")])) fail("cnv.gene.tsv: gene and transcript not unique")
if (!all(cnv_gene$isCanonical %in% c("true", "false"))) fail("cnv.gene.tsv: isCanonical not true or false")
if (!all(genes$chromosome %in% CHROMOSOMES)) fail("cnv.gene.tsv: a chromosome other than chr1-22, chrX, chrY")
if (anyNA(select(genes, where(is.numeric)))) fail("cnv.gene.tsv: a number column holds a value that is not a number")
bad_support <- setdiff(c(genes$min_region_start_support, genes$min_region_end_support), c(SV_SUPPORT, OTHER_SUPPORT))
if (length(bad_support) > 0) fail("cnv.gene.tsv: unknown segment support ", str_c(bad_support, collapse = ", "))

# ---- gene biotype ---------------------------------------------------------

# A gene's biotype is the Ensembl biotype of its canonical transcript in the
# Ensembl data cache PURPLE used (ensembl_trans_exon_data.csv BioType); that
# transcript is the gene's canonical cnv.gene.tsv row. events_hc and
# genes keep protein_coding genes only (user decision 2026-12-05).
ensembl_dir <- purple_input("ensembl_data_dir")
trans_biotype <- read_csv(path(ensembl_dir, "ensembl_trans_exon_data.csv"), col_types = cols(.default = "c"),
                          col_select = c(TransName, BioType), na = character(), show_col_types = FALSE,
                          progress = FALSE) |>
  distinct()
if (anyDuplicated(trans_biotype$TransName)) fail("Ensembl data: a transcript with two biotypes")
gene_biotype <- genes |>
  filter(is_canonical) |>
  distinct(gene, transcript) |>
  left_join(trans_biotype, by = c("transcript" = "TransName"), relationship = "many-to-one")
if (anyDuplicated(gene_biotype$gene)) fail("cnv.gene.tsv: a gene with two canonical transcripts")
no_canonical <- setdiff(genes$gene, gene_biotype$gene)
if (length(no_canonical) > 0) fail("cnv.gene.tsv: genes with no canonical row: ", str_c(head(no_canonical), collapse = ", "))
no_biotype <- gene_biotype |> filter(is.na(BioType))
if (nrow(no_biotype) > 0) fail("canonical transcripts not in the Ensembl data (", nrow(no_biotype), "): ",
                               str_c(head(no_biotype$transcript), collapse = ", "))
gene_biotype <- gene_biotype |> select(gene, gene_biotype = BioType)

genes <- genes |>
  left_join(sample_info |> select(sample_id, has_normal, ploidy, amber_gender, purple_gender, purple_qc_status,
                                  amp_rule_applies, del_rule_applies),
            by = "sample_id", relationship = "many-to-one") |>
  mutate(
    in_driver_panel = gene %in% panel$gene,
    start_sv = min_region_start_support %in% SV_SUPPORT,
    end_sv = min_region_end_support %in% SV_SUPPORT,
    amp_threshold = ploidy * amp_ratio * if_else(amber_gender == "MALE" & chromosome == "chrX", 0.5, 1)
  )

# ---- events by PURPLE's rules -------------------------------------------

# AmplificationDrivers.calcDriverType, first at the threshold, then at 0.85 x
# the threshold (candidate, likelihood 0).
amps <- genes |>
  mutate(
    full = case_when(min_copy_number > amp_threshold ~ "AMP", max_copy_number > amp_threshold ~ "PARTIAL_AMP"),
    candidate = case_when(min_copy_number > amp_threshold * AMP_CANDIDATE_RATIO ~ "AMP",
                          max_copy_number > amp_threshold * AMP_CANDIDATE_RATIO ~ "PARTIAL_AMP"),
    event = coalesce(full, candidate),
    amp_candidate = is.na(full),
    purple_qc_rule = case_when(!amp_rule_applies ~ "not applied", start_sv | end_sv ~ "met", .default = "not met")
  ) |>
  filter(!is.na(event)) |>
  select(-full, -candidate)

# DeletionDrivers.findDeletions: DEL, else HET_DEL (autosomes), else LOH.
dels <- genes |>
  mutate(
    event = case_when(
      min_copy_number < MAX_COPY_NUMBER_DEL ~ "DEL",
      ploidy > 0 & chromosome %in% str_c("chr", 1:22) & min_copy_number / ploidy < het_del_threshold ~ "HET_DEL",
      min_minor_allele_copy_number < LOH_MINOR_ALLELE_CN ~ "LOH"
    ),
    amp_candidate = NA,
    short = min_region_end - min_region_start + 1 < SHORT_DEL_LENGTH,
    one_sv_and_mere = (min_region_start_support %in% MERE & end_sv) | (min_region_end_support %in% MERE & start_sv),
    purple_qc_rule = case_when(!del_rule_applies ~ "not applied",
                               (start_sv & end_sv) | (short & one_sv_and_mere) ~ "met",
                               .default = "not met")
  ) |>
  filter(!is.na(event)) |>
  select(-short, -one_sv_and_mere)

events <- bind_rows(amps, dels)

# ---- check: panel genes against PURPLE's somatic driver catalog -----------

cat_cn <- cat_som |>
  filter(driver %in% CN_TYPES) |>
  transmute(sample_id, gene, transcript, event = driver, cat_likelihood = as.numeric(driverLikelihood),
            cat_status = reportedStatus, cat_min = minCopyNumber, cat_max = maxCopyNumber)
key <- c("sample_id", "gene", "transcript", "event")
if (anyDuplicated(cat_cn[key])) fail("somatic driver catalog: a gene, transcript and type twice in a sample")
kept_panel <- events |> filter(in_driver_panel, purple_qc_rule != "not met")
show_rows <- \(df) df |> head(5) |> select(all_of(key)) |> format_tsv() |> str_trim()
not_made <- anti_join(cat_cn, kept_panel, by = key)
if (nrow(not_made) > 0) fail("catalog rows not made by the rules here (", nrow(not_made), "):\n", show_rows(not_made))
extra <- anti_join(kept_panel, cat_cn, by = key)
if (nrow(extra) > 0) fail("records of panel genes not in the catalog (", nrow(extra), "):\n", show_rows(extra))
dropped_in_cat <- events |> filter(in_driver_panel, purple_qc_rule == "not met") |> semi_join(cat_cn, by = key)
if (nrow(dropped_in_cat) > 0) fail("records the QC rule drops are in the catalog (", nrow(dropped_in_cat), ")")
checked <- kept_panel |>
  left_join(cat_cn, by = key, relationship = "one-to-one") |>
  left_join(panel_reports, by = c("gene", "event"), relationship = "many-to-one") |>
  mutate(exp_likelihood = case_when(event %in% c("AMP", "PARTIAL_AMP") ~ if_else(amp_candidate, 0, 1),
                                    event == "DEL" ~ 1, .default = 0))
bad <- c(
  driverLikelihood = !all(same_num(checked$cat_likelihood, checked$exp_likelihood) %in% TRUE),
  reportedStatus = !all((checked$cat_status == if_else(checked$panel_reports_event, "REPORTED", "NOT_REPORTED")) %in% TRUE),
  minCopyNumber = !all(same_num(checked$cat_min, checked$min_copy_number) %in% TRUE),
  maxCopyNumber = !all(same_num(checked$cat_max, checked$max_copy_number) %in% TRUE)
)
if (any(bad)) fail("catalog values differ from the rules here in: ", str_c(names(bad)[bad], collapse = ", "))
n_checked <- nrow(checked)

events <- events |>
  left_join(cat_cn |> select(all_of(key), cat_status), by = key, relationship = "one-to-one") |>
  mutate(in_purple_catalog = !is.na(cat_status), in_orange_report = cat_status %in% "REPORTED")

# ---- pseudoautosomal genes left out (user decision 2026-12-05) ------------

par_genes <- genes |>
  distinct(chromosome, gene, gene_start, gene_end) |>
  inner_join(par_regions, by = "chromosome", relationship = "many-to-many") |>
  filter(gene_start <= par_end, gene_end >= par_start) |>
  distinct(gene) |>
  pull(gene) |>
  sort()
if (length(par_genes) == 0) fail("cnv.gene.tsv: no gene in PAR1 or PAR2 (chromosome names not chrX, chrY?)")
# Records are matched by gene name: a PAR gene name must not be used on
# another chromosome.
par_off_xy <- genes |> filter(gene %in% par_genes, !chromosome %in% c("chrX", "chrY"))
if (nrow(par_off_xy) > 0) fail("cnv.gene.tsv: a PAR gene name is also used outside chrX and chrY: ", par_off_xy$gene[1])
par_dropped <- events |> filter(gene %in% par_genes)
events <- events |> filter(!gene %in% par_genes)

# ---- chrX and chrY of tumors without a normal left out (user decision 2026-12-11)

# A tumor without a matched normal has both sex calls (purple.qc AmberGender,
# purity.tsv gender) from the tumor alone, and the calls on chrX and chrY
# depend on the sex: PURPLE's chrX amplification threshold, the LOH and DEL
# rows of a male's single chrX and chrY copy (male_sex_chromosome), ORANGE's
# expected ploidy of the arms. The user: "I do not want to convolve
# indeterminate sex assignment with real events." Every record on chrX or
# chrY of such a tumor is left out, after the check against the catalog and
# after the PAR step (a PAR gene record is counted under par_genes only); so
# are its chrX and chrY rows of sheet arms. Tumors with a normal keep them.
# The SV and SNV reports keep chrX and chrY of every tumor. The same rule is
# in scripts/orangeCnvReport.R.
if (anyNA(events$has_normal)) fail("all_events: has_normal is NA (a tumor not in samples.tsv?)")
xy_dropped <- events |> filter(!has_normal, chromosome %in% c("chrX", "chrY"))
events <- events |> filter(has_normal | !chromosome %in% c("chrX", "chrY"))
n_xy_tumors <- sum(!sample_info$has_normal)
if (nrow(events) > XLSX_MAX_ROWS) fail("all_events has more rows than an Excel sheet holds: ", nrow(events))

# ---- sheet all_events -------------------------------------------------------

all_events <- events |>
  left_join(gene_biotype, by = "gene", relationship = "many-to-one") |>
  mutate(
    # One germline copy of chrX and chrY outside the PAR in a male: PURPLE's
    # LOH rule then holds for every gene there, and one lost copy is a DEL.
    male_sex_chromosome = amber_gender == "MALE" & chromosome %in% c("chrX", "chrY"),
    min_copy_number_over_ploidy = min_copy_number / ploidy,
    chrom_order = match(chromosome, CHROMOSOMES),
    event = factor(event, levels = CN_TYPES)
  ) |>
  arrange(sample_id, chrom_order, gene_start, gene, transcript, event) |>
  transmute(
    group_id, sample_id, has_normal, gene, event = as.character(event), chromosome, band, gene_start, gene_end,
    transcript, is_canonical, gene_biotype, in_driver_panel, in_purple_catalog, in_orange_report, purple_qc_rule,
    amp_candidate, male_sex_chromosome, min_copy_number, max_copy_number, min_minor_allele_copy_number,
    relative_min_copy_number, min_copy_number_over_ploidy, sample_ploidy = ploidy, amp_threshold,
    somatic_regions, min_regions, min_region_start, min_region_end, min_region_start_support,
    min_region_end_support, min_region_method, depth_window_count, amber_gender, purple_gender, purple_qc_status
  )

# ---- sheet events_hc (user decisions 2026-12-05) -----------------------

# The main event table: AMP rows above amp_threshold (no candidates) and DEL
# rows, of protein-coding genes, that PURPLE's QC rule keeps. Every other
# record is in all_events only. In events_hc and genes the band carries the
# chromosome (1p36.33) and there is no chromosome column (user decision).
full_band <- \(chromosome, band) str_c(str_remove(chromosome, "^chr"), band)
events_hc <- all_events |>
  filter(gene_biotype == "protein_coding", (event == "AMP" & !amp_candidate) | event == "DEL",
         purple_qc_rule != "not met") |>
  select(-gene_biotype, -amp_candidate) |>
  mutate(band = full_band(chromosome, band), .after = event) |>
  select(-chromosome)

# ---- sheet genes: tumors per gene in events_hc -------------------------

gene_pos <- genes |>
  filter(is_canonical, !gene %in% par_genes) |>
  distinct(gene, chromosome, band, gene_start, gene_end)
if (anyDuplicated(gene_pos$gene)) {
  fail("cnv.gene.tsv: a gene with two canonical positions: ", str_c(unique(gene_pos$gene[duplicated(gene_pos$gene)]), collapse = ", "))
}
# One row per gene and tumor: a gene with two transcripts counts once. AMP
# and DEL of one gene in one tumor (only possible with two transcripts) would
# make total_count less than amp_count + del_count, so it stops the run.
gene_tumor <- events_hc |> distinct(gene, sample_id, has_normal, event)
both <- gene_tumor |> count(gene, sample_id) |> filter(n > 1)
if (nrow(both) > 0) fail("a gene with both AMP and DEL in one tumor (not handled): ", both$gene[1], " in ", both$sample_id[1])
counts <- gene_tumor |>
  summarize(total_count = n(), amp_count = sum(event == "AMP"), del_count = sum(event == "DEL"),
            n_with_normal = sum(has_normal), .by = gene)
gene_sheet <- gene_pos |>
  inner_join(counts, by = "gene", relationship = "one-to-one") |>
  mutate(in_driver_panel = gene %in% panel$gene, chrom_order = match(chromosome, CHROMOSOMES),
         with_normal = str_c(n_with_normal, "/", total_count)) |>
  arrange(desc(total_count), chrom_order, gene_start, gene) |>
  mutate(band = full_band(chromosome, band)) |>
  select(gene, band, gene_start, gene_end, in_driver_panel, total_count, amp_count, del_count, with_normal)
bad_band <- setdiff(c(events_hc$band, gene_sheet$band), str_subset(c(events_hc$band, gene_sheet$band),
                                                                    "^([0-9]+|X|Y)[pq][0-9.]+$"))
if (length(bad_band) > 0) fail("cnv.gene.tsv: a cytoband not of the form p36.33: ", str_c(head(bad_band), collapse = ", "))
missing_pos <- setdiff(gene_tumor$gene, gene_sheet$gene)
if (length(missing_pos) > 0) fail("genes with an event but no canonical row: ", str_c(missing_pos, collapse = ", "))
# Every count is a number of distinct tumors: recount from events_hc by
# another route.
recount <- events_hc |>
  group_by(gene) |>
  summarize(re_total = n_distinct(sample_id), re_amp = n_distinct(sample_id[event == "AMP"]),
            re_del = n_distinct(sample_id[event == "DEL"]), re_normal = n_distinct(sample_id[has_normal]),
            .groups = "drop")
rechecked <- gene_sheet |>
  left_join(recount, by = "gene", relationship = "one-to-one") |>
  mutate(same = total_count == re_total & amp_count == re_amp & del_count == re_del &
           with_normal == str_c(re_normal, "/", re_total) & total_count == amp_count + del_count)
if (nrow(recount) != nrow(gene_sheet) || !all(rechecked$same %in% TRUE)) fail("genes: counts differ from a recount")

# ---- sheet arms ------------------------------------------------------------

# ORANGE 5.0.1, PurpleInterpreter.buildArmAbberations: expected ploidy is the
# sample ploidy, halved for chrX and chrY if purity.tsv gender is MALE; chrY
# is skipped if FEMALE. GAIN: mean > 1.25 x expected; LOSS: mean < 0.75 x
# expected. HIGH beyond 1.4 or 0.6 x expected (ChrArmCopyNumber).
arms <- arm_tab |>
  left_join(sample_info |> select(sample_id, has_normal, ploidy, purple_gender), by = "sample_id",
            relationship = "many-to-one") |>
  mutate(
    chromosome = str_c("chr", chromosome),
    expected_ploidy = if_else(chromosome %in% c("chrX", "chrY") & purple_gender == "MALE", ploidy * 0.5, ploidy),
    relative_copy_number = if_else(expected_ploidy > 0, meanCopyNumber / expected_ploidy, 0),
    orange_call = case_when(
      chromosome == "chrY" & purple_gender == "FEMALE" ~ NA_character_,
      meanCopyNumber > 1.25 * expected_ploidy ~ "GAIN",
      meanCopyNumber < 0.75 * expected_ploidy ~ "LOSS"
    ),
    orange_interpretation = case_when(
      is.na(orange_call) ~ NA_character_,
      meanCopyNumber > 1.4 * expected_ploidy | meanCopyNumber < 0.6 * expected_ploidy ~ "HIGH",
      .default = "LOW"
    ),
    chrom_order = match(chromosome, CHROMOSOMES)
  )
if (anyNA(arms$chrom_order) || anyNA(arms$meanCopyNumber)) fail("chromosome_arm.tsv: unknown chromosome or no mean")
arms <- arms |>
  arrange(sample_id, chrom_order, arm) |>
  transmute(group_id, sample_id, has_normal, chromosome, arm, mean_copy_number = meanCopyNumber,
            median_copy_number = medianCopyNumber, arm_min_copy_number = minCopyNumber,
            arm_max_copy_number = maxCopyNumber, sample_ploidy = ploidy, purple_gender, expected_ploidy,
            relative_copy_number, orange_call, orange_interpretation)
# The chrX and chrY rows of tumors without a normal are left out (sheet
# about, xy_without_normal), before the samples sheet counts the calls.
if (anyNA(arms$has_normal)) fail("arms: has_normal is NA (a tumor not in samples.tsv?)")
n_xy_arms <- sum(!arms$has_normal & arms$chromosome %in% c("chrX", "chrY"))
arms <- arms |> filter(has_normal | !chromosome %in% c("chrX", "chrY"))

# ---- sheet samples -------------------------------------------------------------

n_by <- \(df, name) count(df, sample_id, name = name)
type_counts <- all_events |>
  mutate(event = factor(event, levels = CN_TYPES)) |>
  count(sample_id, event, .drop = FALSE) |>
  pivot_wider(names_from = event, values_from = n, names_prefix = "rows_", values_fill = 0L)
samples_out <- sample_info |>
  select(group_id, sample_id, has_normal, purity, ploidy, purple_gender, amber_gender, purple_qc_status) |>
  left_join(n_by(cnv_gene, "gene_table_rows"), by = "sample_id") |>
  left_join(n_by(events_hc, "events_hc_rows"), by = "sample_id") |>
  left_join(n_by(all_events, "all_event_rows"), by = "sample_id") |>
  left_join(type_counts, by = "sample_id") |>
  left_join(n_by(all_events |> filter(amp_candidate %in% TRUE), "rows_amp_candidate"), by = "sample_id") |>
  left_join(n_by(all_events |> filter(purple_qc_rule == "not met"), "rows_qc_rule_not_met"), by = "sample_id") |>
  left_join(n_by(all_events |> filter(in_purple_catalog), "rows_in_purple_catalog"), by = "sample_id") |>
  left_join(n_by(all_events |> filter(in_orange_report), "rows_in_orange_report"), by = "sample_id") |>
  left_join(n_by(arms |> filter(orange_call %in% "GAIN"), "arm_gains"), by = "sample_id") |>
  left_join(n_by(arms |> filter(orange_call %in% "LOSS"), "arm_losses"), by = "sample_id") |>
  mutate(across(c(events_hc_rows, all_event_rows, starts_with("rows_"), arm_gains, arm_losses),
                \(x) replace_na(x, 0L)))

# ---- about -------------------------------------------------------------------

n_type <- \(ev) sum(all_events$event == ev)
n_coding <- sum(gene_biotype$gene_biotype == "protein_coding")
about <- tribble(
  ~item, ~definition, ~records,
  "source", "PURPLE 4.4 files of every tumor: cnv.gene.tsv (one row per gene and transcript, genome-wide), chromosome_arm.tsv, purity.tsv, purple.qc; the somatic driver catalog for the check only. Gene biotypes from the Ensembl data cache PURPLE used (ensembl_trans_exon_data.csv). Germline copy number is not in this report (user decision of 2026-12-05). Source code read at tags purple-v4.4 and orange-v5.0.1.", NA,
  "rule", as.character(str_glue("PURPLE 4.4's copy number driver rules (AmplificationDrivers, DeletionDrivers), applied to every row of cnv.gene.tsv. PURPLE applies them only to the {nrow(panel)} genes of the driver gene panel; here they are applied to all genes. AMP: minimum copy number above ploidy x {amp_ratio} (the panel's amplificationRatio, the same for every panel gene), halved on chrX if purple.qc AmberGender is MALE (amp_threshold). PARTIAL_AMP: only the maximum above it. A gene that passes only 0.85 x the threshold gets the same type (amp_candidate TRUE; PURPLE gives it driver likelihood 0). DEL: minimum copy number below 0.5. HET_DEL (chr1-22): not DEL and minimum copy number / ploidy below {het_del_threshold} (the panel's hetDeletionThreshold). LOH: not DEL or HET_DEL and minimum minor allele copy number below 0.5. A gene can have two rows in a tumor: an amplification type and a deletion type (for example PARTIAL_AMP and DEL, or AMP and LOH). Not applied: PURPLE's selection of panel genes and its REPORTED status. PURPLE's QC rule is a column in all_events (purple_qc_rule) and a filter only for events_hc and genes.")), NA,
  "purple_qc_rule", "PURPLE drops some records by the tumor's QC status (purple.qc QCStatus). all_events keeps them and marks them 'not met'; events_hc and genes leave them out (user decision of 2026-12-05). With WARN_HIGH_COPY_NUMBER_NOISE an AMP or PARTIAL_AMP needs an SV at one end of the gene's minimum region. With WARN_DELETED_GENES or WARN_HIGH_COPY_NUMBER_NOISE a DEL, HET_DEL or LOH needs SVs at both ends of the minimum region, or a region under 10 Mb with an SV at one end and a centromere or telomere at the other. SV: segment support BND, INV, DEL, SGL, INS, INF, DUP or MULTIPLE (SegmentSupport.isSV). Values: 'not applied' (the tumor has no such QC status), 'met', 'not met' (PURPLE would not make this record).", sum(all_events$purple_qc_rule == "not met"),
  "check", as.character(str_glue("For the genes of the driver gene panel, the records the rules keep (purple_qc_rule not 'not met') must be exactly the AMP, PARTIAL_AMP, DEL, HET_DEL and LOH rows of PURPLE's somatic driver catalog (sample, gene, transcript, type), with the same driver likelihood (0 for an amp_candidate, HET_DEL and LOH), reportedStatus (REPORTED if the panel reports that type for the gene) and copy numbers; the run stops otherwise. Checked before the PAR genes (par_genes) and the chrX and chrY records of tumors without a normal (xy_without_normal) are left out: {n_checked} catalog rows.")), n_checked,
  "gene_biotype", as.character(str_glue("The Ensembl biotype of the gene's canonical transcript (the transcript of its canonical cnv.gene.tsv row) in the Ensembl data cache PURPLE used (ensembl_trans_exon_data.csv, BioType); column gene_biotype of all_events. protein_coding: {n_coding} of the {nrow(gene_biotype)} genes of cnv.gene.tsv. Not protein_coding, so only in all_events: lncRNA (including the LINC genes), miRNA, snRNA, pseudogenes, immunoglobulin and T-cell receptor gene segments (IG_*_gene, TR_*_gene) and others. Ensembl labels some readthrough genes (one transcript through two neighboring genes, named GENE1-GENE2) and a few genes with LINC names protein_coding; they are kept (user decision of 2026-12-05).")), n_coding,
  "events_hc", as.character(str_glue("The main event table (user decisions of 2026-12-05): the rows of all_events of protein-coding genes (gene_biotype protein_coding) with event AMP above amp_threshold (amp_candidate FALSE) or DEL, and purple_qc_rule not 'not met'. Same columns as all_events, without gene_biotype, amp_candidate and chromosome (band carries the chromosome: 1p36.33). Only in all_events: PARTIAL_AMP, amplification candidates, HET_DEL, LOH, genes that are not protein-coding, and the records PURPLE's QC rule drops. AMP {sum(events_hc$event == 'AMP')}, DEL {sum(events_hc$event == 'DEL')}.")), nrow(events_hc),
  "genes", "One row per gene with at least one row in events_hc (no tumor-count cutoff), sorted by total_count, high to low, then in genome order (position of the canonical transcript). total_count: distinct tumors with an AMP or DEL row of the gene in events_hc; amp_count: of these, the tumors with AMP; del_count: the tumors with DEL. A gene with two transcripts counts once per tumor. No tumor has both AMP and DEL of one gene (checked), so total_count = amp_count + del_count. with_normal: n/m, where n of the m tumors of total_count have a matched normal. Counts of other types, of other genes or with the records PURPLE's QC rule drops: filter all_events.", nrow(gene_sheet),
  "all_events", as.character(str_glue("Every record, except those of PAR genes (par_genes) and those on chrX and chrY of tumors without a normal (xy_without_normal): one row per tumor, gene, transcript and event type, for every gene of cnv.gene.tsv the rule gives a type, the records PURPLE's QC rule drops included. cnv.gene.tsv has one row per gene (canonical transcript) and a second row for a transcript the driver gene panel names (CDKN2A in this panel), so such a gene can have two rows per type. AMP {n_type('AMP')}, PARTIAL_AMP {n_type('PARTIAL_AMP')}, DEL {n_type('DEL')}, HET_DEL {n_type('HET_DEL')}, LOH {n_type('LOH')}. Also in prism_cnv_gene_events.csv.")), nrow(all_events),
  "in_purple_catalog", "TRUE if PURPLE's somatic driver catalog has the row: a panel gene whose record PURPLE's QC rule keeps. in_orange_report: of these, the rows with reportedStatus REPORTED, which ORANGE lists (res/prism/cnv/orange_cnv_report.xlsx, sheet somatic_gains_dels).", sum(all_events$in_purple_catalog),
  "male_sex_chromosome", "In a tumor AMBER calls male, chrX outside the PAR and chrY have one germline copy. PURPLE's rules do not allow for this except in the AMP threshold: the minor allele copy number there is 0 (PURPLE uses no allele frequencies there), so every such gene that is not DEL gets LOH, and the loss of one copy gives DEL. Column male_sex_chromosome marks these rows. They are all from tumors with a matched normal: the chrX and chrY records of the other tumors are left out (xy_without_normal).", sum(all_events$male_sex_chromosome),
  "par_genes", as.character(str_glue("Left out of this report (user decision of 2026-12-05): the records of every gene in a pseudoautosomal region, in every sample, because their copy number cannot be called reliably at this time. PURPLE 4.4 gives all of chrX one germline copy in a male sample, PAR1 and PAR2 included, although these regions have two copies (one on chrX, one on chrY). A gene is left out when any base of any of its cnv.gene.tsv transcripts is in PAR1 (chrX and chrY 10,001-2,781,479) or PAR2 (chrX 155,701,383-156,030,895, chrY 56,887,903-57,217,415), GRCh38: {length(par_genes)} genes. The check against the catalog runs before this step. Left out: {nrow(par_dropped)} rows of all_events. Arm rows are kept (except chrX and chrY of tumors without a normal, xy_without_normal); the chrX p arm includes PAR1.")), nrow(par_dropped),
  "xy_without_normal", as.character(str_glue("Left out of this report (user decision of 2026-12-11): every record on chrX or chrY of a tumor without a matched normal (has_normal FALSE), the gene records of all_events and the rows of arms. In such a tumor both sex calls come from the tumor alone (sex), and the calls on chrX and chrY depend on the sex: PURPLE's chrX amplification threshold (rule), the LOH and DEL rows of a male's single chrX and chrY copy (male_sex_chromosome), ORANGE's expected ploidy of the arms (arms). The user: 'I do not want to convolve indeterminate sex assignment with real events.' Applies to {n_xy_tumors} of the {nrow(sample_info)} tumors. Tumors with a normal keep their chrX and chrY records, except those of the PAR genes. The check against the catalog runs before this step, and the PAR step before it, so a PAR gene record of these tumors is counted under par_genes only. Left out: {nrow(xy_dropped)} rows of all_events and {n_xy_arms} rows of arms. The SV and SNV reports keep chrX and chrY of every tumor.")), nrow(xy_dropped),
  "arms", "Every row of chromosome_arm.tsv of every tumor (mean, median, minimum and maximum copy number of the arm), with the call ORANGE makes from it (orange_call): GAIN if the mean is above 1.25 x the expected ploidy, LOSS if below 0.75 x; expected ploidy is the sample ploidy, halved for chrX and chrY if purity.tsv gender is MALE; no call for chrY if FEMALE (ORANGE 5.0.1, PurpleInterpreter). ORANGE reports the median as the arm's copy number, although it selects by the mean. Left out: the chrX and chrY rows of tumors without a normal (xy_without_normal).", nrow(arms),
  "sex", as.character(str_glue("Two sex calls: purple.qc AmberGender (amber_gender), used by PURPLE's chrX amplification threshold and by male_sex_chromosome; purity.tsv gender (purple_gender), COBALT's call for a tumor with a normal and AMBER's without, used by ORANGE's arm calls. They differ in {sum(samples_out$purple_gender != samples_out$amber_gender)} tumor(s) of this run. For a tumor without a normal both come from the tumor alone; that is why its chrX and chrY records are left out (xy_without_normal).")), NA,
  "not included", "Germline copy number (germline_amp_del.tsv; user decision of 2026-12-05). Copy number segments as events of their own (cnv.somatic.tsv): a gene row gives the segment at the gene's minimum (min_region_*), not the extent of the event (Prism/docs/SV_CNV_ISSUES.md 1.4, 1.5).", NA
)

# ---- write ---------------------------------------------------------------------

sheets <- list(
  genes = gene_sheet,
  events_hc = events_hc,
  arms = arms,
  samples = samples_out,
  all_events = all_events,
  about = about
)

rows_text <- c(
  set_names(as.character(str_glue("Rows of all_events of the tumor with type {CN_TYPES}, amp_candidate rows included.")),
            str_c("rows_", CN_TYPES)),
  rows_amp_candidate = "Rows of all_events of the tumor with amp_candidate TRUE (AMP or PARTIAL_AMP)."
)
glossary_text <- c(
  # genes
  gene = "Gene name (cnv.gene.tsv gene).",
  chromosome = "Chromosome.",
  band = "Cytoband (cnv.gene.tsv chromosomeBand). On genes and events_hc with the chromosome in front (1p36.33), and those sheets have no chromosome column; on all_events as PURPLE writes it (p36.33).",
  gene_start = "Start of the transcript (cnv.gene.tsv start); on sheet genes, of the canonical transcript.",
  gene_end = "End of the transcript (cnv.gene.tsv end); on sheet genes, of the canonical transcript.",
  total_count = "Tumors with an AMP or DEL row of the gene in events_hc (amp_count + del_count).",
  amp_count = "Tumors with an AMP row of the gene in events_hc (whole gene above amp_threshold).",
  del_count = "Tumors with a DEL row of the gene in events_hc.",
  with_normal = "n/m: n of the m tumors of total_count have a matched normal.",
  # keys
  group_id = "oncoanalyser group (one tumor, with its normal if any).",
  sample_id = "Tumor sample ID.",
  has_normal = "TRUE if the group has a matched normal. A tumor without one has no chrX or chrY rows (sheet about, xy_without_normal).",
  # events_hc, all_events
  event = "Copy number type by PURPLE's rules (sheet about, rule): AMP, PARTIAL_AMP, DEL, HET_DEL or LOH; AMP or DEL in events_hc.",
  transcript = "Ensembl transcript (cnv.gene.tsv transcriptId).",
  is_canonical = "TRUE if the transcript is the canonical one (cnv.gene.tsv isCanonical).",
  gene_biotype = "Ensembl biotype of the gene's canonical transcript in the Ensembl data PURPLE used (sheet about); events_hc and genes keep protein_coding only.",
  in_driver_panel = "TRUE if the gene is in the driver gene panel PURPLE used.",
  in_purple_catalog = "TRUE if PURPLE's somatic driver catalog has this record (sheet about).",
  in_orange_report = "TRUE if the catalog row is REPORTED, so ORANGE lists it (orange_cnv_report.xlsx).",
  purple_qc_rule = "Whether the record meets the SV support PURPLE requires for tumors with some QC statuses: not applied, met, not met (sheet about).",
  amp_candidate = "AMP and PARTIAL_AMP: TRUE if the gene passes only 0.85 x amp_threshold (PURPLE gives it driver likelihood 0). Empty for DEL, HET_DEL and LOH.",
  male_sex_chromosome = "TRUE for a gene on chrX or chrY in a tumor AMBER calls male: one germline copy (sheet about). Only tumors with a matched normal have chrX and chrY rows (sheet about, xy_without_normal).",
  min_copy_number = "Lowest copy number over the gene (cnv.gene.tsv minCopyNumber, as PURPLE wrote it; can be negative).",
  max_copy_number = "Highest copy number over the gene (cnv.gene.tsv maxCopyNumber).",
  min_minor_allele_copy_number = "Lowest minor allele copy number over the gene (cnv.gene.tsv minMinorAlleleCopyNumber).",
  relative_min_copy_number = "cnv.gene.tsv relativeMinCopyNumber (PURPLE's minimum copy number relative to ploidy).",
  min_copy_number_over_ploidy = "min_copy_number / sample_ploidy: the value of the HET_DEL rule.",
  sample_ploidy = "Tumor ploidy (purity.tsv ploidy).",
  amp_threshold = "Copy number above which the gene is amplified: sample_ploidy x the panel's amplificationRatio, halved on chrX if amber_gender is MALE.",
  somatic_regions = "Copy number segments overlapping the gene (cnv.gene.tsv somaticRegions).",
  min_regions = "Separate runs of segments at the gene's minimum copy number (cnv.gene.tsv minRegions).",
  min_region_start = "Start of the first segment at the gene's minimum copy number (cnv.gene.tsv minRegionStart).",
  min_region_end = "End of the last segment at the minimum (cnv.gene.tsv minRegionEnd).",
  min_region_start_support = "What starts the first segment at the minimum: an SV type (BND, INV, DEL, SGL, INS, INF, DUP, MULTIPLE), CENTROMERE, TELOMERE, EXCL, UNKNOWN or NONE (cnv.gene.tsv minRegionStartSupport).",
  min_region_end_support = "What ends the last segment at the minimum (cnv.gene.tsv minRegionEndSupport).",
  min_region_method = "How PURPLE set the copy number of the last segment at the minimum (cnv.gene.tsv minRegionMethod).",
  depth_window_count = "Read depth windows (1 kb) in the segments at the minimum (cnv.gene.tsv depthWindowCount).",
  amber_gender = "purple.qc AmberGender: the sex PURPLE uses for the chrX amplification threshold.",
  purple_gender = "purity.tsv gender: COBALT's sex call for a tumor with a normal, AMBER's without; ORANGE uses it for the arm calls.",
  purple_qc_status = "purple.qc QCStatus.",
  # arms
  arm = "Chromosome arm, P or Q.",
  mean_copy_number = "chromosome_arm.tsv meanCopyNumber: the value ORANGE tests.",
  median_copy_number = "chromosome_arm.tsv medianCopyNumber: the value ORANGE reports as the arm's copy number.",
  arm_min_copy_number = "chromosome_arm.tsv minCopyNumber.",
  arm_max_copy_number = "chromosome_arm.tsv maxCopyNumber.",
  expected_ploidy = "Sample ploidy, halved for chrX and chrY if purple_gender is MALE.",
  relative_copy_number = "mean_copy_number / expected_ploidy.",
  orange_call = "GAIN or LOSS as ORANGE calls the arm (sheet about, arms); empty: no call.",
  orange_interpretation = "ORANGE's driver interpretation of a called arm: HIGH if the mean is above 1.4 or below 0.6 x expected_ploidy, else LOW.",
  # samples
  purity = "purity.tsv purity.",
  ploidy = "purity.tsv ploidy.",
  gene_table_rows = "Rows of cnv.gene.tsv (genes and transcripts PURPLE assessed).",
  events_hc_rows = "Rows of events_hc of the tumor.",
  all_event_rows = "Rows of all_events of the tumor.",
  rows_text,
  rows_qc_rule_not_met = "Rows of all_events of the tumor with purple_qc_rule 'not met'.",
  rows_in_purple_catalog = "Rows of all_events of the tumor with in_purple_catalog TRUE.",
  rows_in_orange_report = "Rows of all_events of the tumor with in_orange_report TRUE.",
  arm_gains = "Arms with orange_call GAIN.",
  arm_losses = "Arms with orange_call LOSS.",
  # about
  item = "Record type or term described on that row.",
  definition = "Definition of the item.",
  records = "Number of rows or records the item concerns.",
  # glossary
  columnName = "Column name.",
  sheets = "Sheets that have the column.",
  description = "What the column holds."
)
glossary_cols <- c("columnName", "sheets", "description")
glossary <- imap(c(sheets, list(glossary = set_names(vector("list", 3), glossary_cols))),
                 \(d, nm) tibble(columnName = names(d), sheet = nm)) |>
  bind_rows() |>
  group_by(columnName) |>
  summarize(sheets = str_c(sheet, collapse = ", "), first = min(cur_group_rows()), .groups = "drop") |>
  arrange(first) |>
  select(-first)
undescribed <- setdiff(glossary$columnName, names(glossary_text))
if (length(undescribed) > 0) fail("glossary: no description for ", str_c(undescribed, collapse = ", "))
unused <- setdiff(names(glossary_text), glossary$columnName)
if (length(unused) > 0) fail("glossary: description for no column: ", str_c(unused, collapse = ", "))
if (anyDuplicated(names(glossary_text))) fail("glossary: a column described twice")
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
xlsx_file <- path(cnv_dir, "prism_cnv_report.xlsx")
openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)
csv_file <- path(cnv_dir, "prism_cnv_gene_events.csv")
write_csv(all_events, csv_file, na = "")

print(about |> filter(!is.na(records)) |> select(item, records))
message("-> ", xlsx_file, " and ", csv_file)
