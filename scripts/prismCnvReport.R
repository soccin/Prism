# Prism CNV report: the somatic copy number events of every gene of PURPLE's
# gene table (cnv.gene.tsv), in every tumor, by PURPLE 4.4's copy number
# driver rules applied to all genes, not only to the genes of the driver gene
# panel, and with no REPORTED selection. Genes in PAR1 and PAR2 are left out
# (user decision 2026-12-05). Description: Prism/docs/CNV_REPORT.md.
#
#   Rscript --vanilla Prism/scripts/prismCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
#
# OUT_DIR (oncoanalyser output) defaults to out, DB_DIR to res/prism/db,
# CNV_DIR to res/prism/cnv. Reads DB_DIR/samples.tsv, these PURPLE files in
# OUT_DIR/<group>/purple/: cnv.gene.tsv, driver.catalog.somatic.tsv,
# chromosome_arm.tsv, purity.tsv, purple.qc; and the driver gene panel PURPLE
# used, located from PURPLE's task scripts in OUT_DIR/logs/<group>/. Writes
# CNV_DIR/prism_cnv_report.xlsx (sheets gene_events, genes, arms, samples,
# about, glossary) and CNV_DIR/prism_cnv_gene_events.csv.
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
# here that QC rule is a column (purple_qc_rule), not a filter. For the panel
# genes the run checks that the records PURPLE's rules keep are exactly the
# copy number rows of PURPLE's somatic driver catalog, and stops otherwise.
# Germline copy number is not in this report (user decision 2026-12-05).

suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
})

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
# are in scripts/orangeCnvReport.R and scripts/cohortReport.R.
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

# The panel PURPLE used: the file name from PURPLE's command (command.sh,
# -driver_gene_panel) and its source from the task's staging link
# (command.run, ln -s SOURCE NAME), in every group.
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
if (nrow(events) > XLSX_MAX_ROWS) fail("gene_events has more rows than an Excel sheet holds: ", nrow(events))

# ---- sheet gene_events -------------------------------------------------------

gene_events <- events |>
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
    transcript, is_canonical, in_driver_panel, in_purple_catalog, in_orange_report, purple_qc_rule, amp_candidate,
    male_sex_chromosome, min_copy_number, max_copy_number, min_minor_allele_copy_number,
    relative_min_copy_number, min_copy_number_over_ploidy, sample_ploidy = ploidy, amp_threshold,
    somatic_regions, min_regions, min_region_start, min_region_end, min_region_start_support,
    min_region_end_support, min_region_method, depth_window_count, amber_gender, purple_gender, purple_qc_status
  )

# ---- sheet genes: distinct tumors per gene and event type -----------------

gene_pos <- genes |>
  filter(is_canonical, !gene %in% par_genes) |>
  distinct(gene, chromosome, band, gene_start, gene_end)
if (anyDuplicated(gene_pos$gene)) {
  fail("cnv.gene.tsv: a gene with two canonical positions: ", str_c(unique(gene_pos$gene[duplicated(gene_pos$gene)]), collapse = ", "))
}
# AMP and PARTIAL_AMP rows that pass only 0.85 x the threshold are counted
# apart from those above it, so that tumors_AMP means above the threshold.
COUNT_TYPES <- c("AMP", "AMP_candidate", "PARTIAL_AMP", "PARTIAL_AMP_candidate", "DEL", "HET_DEL", "LOH")
gene_tumor <- gene_events |>
  mutate(count_type = if_else(amp_candidate %in% TRUE, str_c(event, "_candidate"), event)) |>
  distinct(gene, sample_id, has_normal, count_type)
counts <- gene_tumor |>
  mutate(count_type = factor(count_type, levels = COUNT_TYPES)) |>
  summarize(all = n_distinct(sample_id), with_normal = n_distinct(sample_id[has_normal]),
            .by = c(gene, count_type)) |>
  complete(gene, count_type, fill = list(all = 0L, with_normal = 0L)) |>
  pivot_wider(names_from = count_type, values_from = c(all, with_normal),
              names_glue = "tumors_{count_type}_{.value}") |>
  rename_with(\(n) str_remove(n, "_all$"))
gene_sheet <- gene_pos |>
  inner_join(counts, by = "gene", relationship = "one-to-one") |>
  mutate(in_driver_panel = gene %in% panel$gene, chrom_order = match(chromosome, CHROMOSOMES)) |>
  arrange(chrom_order, gene_start, gene) |>
  select(gene, chromosome, band, gene_start, gene_end, in_driver_panel,
         all_of(as.vector(rbind(str_c("tumors_", COUNT_TYPES), str_c("tumors_", COUNT_TYPES, "_with_normal")))))
missing_pos <- setdiff(gene_tumor$gene, gene_sheet$gene)
if (length(missing_pos) > 0) fail("genes with an event but no canonical row: ", str_c(missing_pos, collapse = ", "))
# Every count is a number of distinct tumors: recount from the key gene and
# tumor, which must be unique per count type.
if (anyDuplicated(gene_tumor[c("gene", "sample_id", "count_type")])) fail("gene and tumor not unique per count type")
recount <- gene_tumor |> count(gene, count_type) |>
  pivot_wider(names_from = count_type, values_from = n, values_fill = 0L)
for (ct in COUNT_TYPES) {
  re <- if (ct %in% names(recount)) recount[[ct]][match(gene_sheet$gene, recount$gene)] else rep(0L, nrow(gene_sheet))
  if (anyNA(re) || any(gene_sheet[[str_c("tumors_", ct)]] != re)) fail("genes: tumors_", ct, " differs from a recount")
}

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

# ---- sheet samples -------------------------------------------------------------

n_by <- \(df, name) count(df, sample_id, name = name)
type_counts <- gene_events |>
  mutate(event = factor(event, levels = CN_TYPES)) |>
  count(sample_id, event, .drop = FALSE) |>
  pivot_wider(names_from = event, values_from = n, names_prefix = "rows_", values_fill = 0L)
samples_out <- sample_info |>
  select(group_id, sample_id, has_normal, purity, ploidy, purple_gender, amber_gender, purple_qc_status) |>
  left_join(n_by(cnv_gene, "gene_table_rows"), by = "sample_id") |>
  left_join(n_by(gene_events, "gene_event_rows"), by = "sample_id") |>
  left_join(type_counts, by = "sample_id") |>
  left_join(n_by(gene_events |> filter(amp_candidate %in% TRUE), "rows_amp_candidate"), by = "sample_id") |>
  left_join(n_by(gene_events |> filter(purple_qc_rule == "not met"), "rows_qc_rule_not_met"), by = "sample_id") |>
  left_join(n_by(gene_events |> filter(in_purple_catalog), "rows_in_purple_catalog"), by = "sample_id") |>
  left_join(n_by(gene_events |> filter(in_orange_report), "rows_in_orange_report"), by = "sample_id") |>
  left_join(n_by(arms |> filter(orange_call %in% "GAIN"), "arm_gains"), by = "sample_id") |>
  left_join(n_by(arms |> filter(orange_call %in% "LOSS"), "arm_losses"), by = "sample_id") |>
  mutate(across(c(gene_event_rows, starts_with("rows_"), arm_gains, arm_losses), \(x) replace_na(x, 0L)))

# ---- about -------------------------------------------------------------------

n_type <- \(ev) sum(gene_events$event == ev)
about <- tribble(
  ~item, ~definition, ~records,
  "source", "PURPLE 4.4 files of every tumor: cnv.gene.tsv (one row per gene and transcript, genome-wide), chromosome_arm.tsv, purity.tsv, purple.qc; the somatic driver catalog for the check only. Germline copy number is not in this report (user decision of 2026-12-05). Source code read at tags purple-v4.4 and orange-v5.0.1.", NA,
  "rule", as.character(str_glue("PURPLE 4.4's copy number driver rules (AmplificationDrivers, DeletionDrivers), applied to every row of cnv.gene.tsv. PURPLE applies them only to the {nrow(panel)} genes of the driver gene panel; here they are applied to all genes. AMP: minimum copy number above ploidy x {amp_ratio} (the panel's amplificationRatio, the same for every panel gene), halved on chrX if purple.qc AmberGender is MALE (amp_threshold). PARTIAL_AMP: only the maximum above it. A gene that passes only 0.85 x the threshold gets the same type (amp_candidate TRUE; PURPLE gives it driver likelihood 0). DEL: minimum copy number below 0.5. HET_DEL (chr1-22): not DEL and minimum copy number / ploidy below {het_del_threshold} (the panel's hetDeletionThreshold). LOH: not DEL or HET_DEL and minimum minor allele copy number below 0.5. A gene can have two rows in a tumor: an amplification type and a deletion type (for example PARTIAL_AMP and DEL, or AMP and LOH). Not applied: PURPLE's selection of panel genes, its REPORTED status, and its QC rule (purple_qc_rule).")), NA,
  "purple_qc_rule", "PURPLE drops some records by the tumor's QC status (purple.qc QCStatus); here they are kept and marked. With WARN_HIGH_COPY_NUMBER_NOISE an AMP or PARTIAL_AMP needs an SV at one end of the gene's minimum region. With WARN_DELETED_GENES or WARN_HIGH_COPY_NUMBER_NOISE a DEL, HET_DEL or LOH needs SVs at both ends of the minimum region, or a region under 10 Mb with an SV at one end and a centromere or telomere at the other. SV: segment support BND, INV, DEL, SGL, INS, INF, DUP or MULTIPLE (SegmentSupport.isSV). Values: 'not applied' (the tumor has no such QC status), 'met', 'not met' (PURPLE would not make this record).", sum(gene_events$purple_qc_rule == "not met"),
  "check", as.character(str_glue("For the genes of the driver gene panel, the records the rules keep (purple_qc_rule not 'not met') must be exactly the AMP, PARTIAL_AMP, DEL, HET_DEL and LOH rows of PURPLE's somatic driver catalog (sample, gene, transcript, type), with the same driver likelihood (0 for an amp_candidate, HET_DEL and LOH), reportedStatus (REPORTED if the panel reports that type for the gene) and copy numbers; the run stops otherwise. Checked before the PAR genes are left out: {n_checked} catalog rows.")), n_checked,
  "gene_events", as.character(str_glue("One row per tumor, gene, transcript and event type, for every gene of cnv.gene.tsv the rule gives a type. cnv.gene.tsv has one row per gene (canonical transcript) and a second row for a transcript the driver gene panel names (CDKN2A in this panel), so such a gene can have two rows per type. AMP {n_type('AMP')}, PARTIAL_AMP {n_type('PARTIAL_AMP')}, DEL {n_type('DEL')}, HET_DEL {n_type('HET_DEL')}, LOH {n_type('LOH')}. Also in prism_cnv_gene_events.csv.")), nrow(gene_events),
  "in_purple_catalog", "TRUE if PURPLE's somatic driver catalog has the row: a panel gene whose record PURPLE's QC rule keeps. in_orange_report: of these, the rows with reportedStatus REPORTED, which ORANGE lists (res/prism/cnv/orange_cnv_report.xlsx, sheet somatic_gains_dels).", sum(gene_events$in_purple_catalog),
  "male_sex_chromosome", "In a tumor AMBER calls male, chrX outside the PAR and chrY have one germline copy. PURPLE's rules do not allow for this except in the AMP threshold: the minor allele copy number there is 0 (PURPLE uses no allele frequencies there), so every such gene that is not DEL gets LOH, and the loss of one copy gives DEL. Column male_sex_chromosome marks these rows.", sum(gene_events$male_sex_chromosome),
  "genes", as.character(str_glue("One row per gene with at least one row in gene_events (no tumor-count cutoff), at the position of its canonical transcript, in genome order. tumors_<TYPE>: distinct tumors with that type (a gene with two transcripts counts once per tumor); tumors_<TYPE>_with_normal: of these, the tumors with a matched normal. tumors_AMP and tumors_PARTIAL_AMP count only rows above amp_threshold; rows that pass only 0.85 x amp_threshold are counted in tumors_AMP_candidate and tumors_PARTIAL_AMP_candidate ({sum(gene_events$amp_candidate %in% TRUE)} rows of gene_events). Every count includes rows with purple_qc_rule 'not met'. There is no count over all types together.")), nrow(gene_sheet),
  "par_genes", as.character(str_glue("Left out of this report (user decision of 2026-12-05): the records of every gene in a pseudoautosomal region, in every sample, because their copy number cannot be called reliably at this time. PURPLE 4.4 gives all of chrX one germline copy in a male sample, PAR1 and PAR2 included, although these regions have two copies (one on chrX, one on chrY). A gene is left out when any base of any of its cnv.gene.tsv transcripts is in PAR1 (chrX and chrY 10,001-2,781,479) or PAR2 (chrX 155,701,383-156,030,895, chrY 56,887,903-57,217,415), GRCh38: {length(par_genes)} genes. The check against the catalog runs before this step. Left out: {nrow(par_dropped)} rows of gene_events. Arm rows are kept; the chrX p arm includes PAR1.")), nrow(par_dropped),
  "arms", "Every row of chromosome_arm.tsv of every tumor (mean, median, minimum and maximum copy number of the arm), with the call ORANGE makes from it (orange_call): GAIN if the mean is above 1.25 x the expected ploidy, LOSS if below 0.75 x; expected ploidy is the sample ploidy, halved for chrX and chrY if purity.tsv gender is MALE; no call for chrY if FEMALE (ORANGE 5.0.1, PurpleInterpreter). ORANGE reports the median as the arm's copy number, although it selects by the mean.", nrow(arms),
  "sex", as.character(str_glue("Two sex calls: purple.qc AmberGender (amber_gender), used by PURPLE's chrX amplification threshold and by male_sex_chromosome; purity.tsv gender (purple_gender), COBALT's call for a tumor with a normal and AMBER's without, used by ORANGE's arm calls. They differ in {sum(samples_out$purple_gender != samples_out$amber_gender)} tumor(s) of this run.")), NA,
  "not included", "Germline copy number (germline_amp_del.tsv; user decision of 2026-12-05). Copy number segments as events of their own (cnv.somatic.tsv): a gene row gives the segment at the gene's minimum (min_region_*), not the extent of the event (Prism/docs/SV_CNV_ISSUES.md 1.4, 1.5).", NA
)

# ---- write ---------------------------------------------------------------------

sheets <- list(
  gene_events = gene_events,
  genes = gene_sheet,
  arms = arms,
  samples = samples_out,
  about = about
)

count_label <- c(AMP = "an AMP row above amp_threshold", AMP_candidate = "an AMP row with amp_candidate TRUE",
                 PARTIAL_AMP = "a PARTIAL_AMP row above amp_threshold",
                 PARTIAL_AMP_candidate = "a PARTIAL_AMP row with amp_candidate TRUE",
                 DEL = "a DEL row", HET_DEL = "a HET_DEL row", LOH = "an LOH row")
count_text <- c(
  set_names(as.character(str_glue("Tumors with {count_label[COUNT_TYPES]} of the gene in gene_events.")),
            str_c("tumors_", COUNT_TYPES)),
  set_names(as.character(str_glue("Of tumors_{COUNT_TYPES}, the tumors with a matched normal.")),
            str_c("tumors_", COUNT_TYPES, "_with_normal")),
  set_names(as.character(str_glue("Rows of gene_events of the tumor with type {CN_TYPES}, amp_candidate rows included.")),
            str_c("rows_", CN_TYPES)),
  rows_amp_candidate = "Rows of gene_events of the tumor with amp_candidate TRUE (AMP or PARTIAL_AMP)."
)
glossary_text <- c(
  # keys
  group_id = "oncoanalyser group (one tumor, with its normal if any).",
  sample_id = "Tumor sample ID.",
  has_normal = "TRUE if the group has a matched normal.",
  # gene_events
  gene = "Gene name (cnv.gene.tsv gene).",
  event = "Copy number type by PURPLE's rules (sheet about, rule): AMP, PARTIAL_AMP, DEL, HET_DEL or LOH.",
  chromosome = "Chromosome.",
  band = "Cytoband (cnv.gene.tsv chromosomeBand).",
  gene_start = "Start of the transcript (cnv.gene.tsv start).",
  gene_end = "End of the transcript (cnv.gene.tsv end).",
  transcript = "Ensembl transcript (cnv.gene.tsv transcriptId).",
  is_canonical = "TRUE if the transcript is the canonical one (cnv.gene.tsv isCanonical).",
  in_driver_panel = "TRUE if the gene is in the driver gene panel PURPLE used.",
  in_purple_catalog = "TRUE if PURPLE's somatic driver catalog has this record (sheet about).",
  in_orange_report = "TRUE if the catalog row is REPORTED, so ORANGE lists it (orange_cnv_report.xlsx).",
  purple_qc_rule = "Whether the record meets the SV support PURPLE requires for tumors with some QC statuses: not applied, met, not met (sheet about).",
  amp_candidate = "AMP and PARTIAL_AMP: TRUE if the gene passes only 0.85 x amp_threshold (PURPLE gives it driver likelihood 0). Empty for DEL, HET_DEL and LOH.",
  male_sex_chromosome = "TRUE for a gene on chrX or chrY in a tumor AMBER calls male: one germline copy (sheet about).",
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
  min_region_start_support = "What starts the first segment at the minimum: an SV type, CENTROMERE, TELOMERE, MULTIPLE or NONE (cnv.gene.tsv minRegionStartSupport).",
  min_region_end_support = "What ends the last segment at the minimum (cnv.gene.tsv minRegionEndSupport).",
  min_region_method = "How PURPLE set the copy number of the last segment at the minimum (cnv.gene.tsv minRegionMethod).",
  depth_window_count = "Read depth windows (1 kb) in the segments at the minimum (cnv.gene.tsv depthWindowCount).",
  amber_gender = "purple.qc AmberGender: the sex PURPLE uses for the chrX amplification threshold.",
  purple_gender = "purity.tsv gender: COBALT's sex call for a tumor with a normal, AMBER's without; ORANGE uses it for the arm calls.",
  purple_qc_status = "purple.qc QCStatus.",
  # genes
  count_text,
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
  gene_event_rows = "Rows of gene_events of the tumor.",
  rows_qc_rule_not_met = "Rows of gene_events of the tumor with purple_qc_rule 'not met'.",
  rows_in_purple_catalog = "Rows of gene_events of the tumor with in_purple_catalog TRUE.",
  rows_in_orange_report = "Rows of gene_events of the tumor with in_orange_report TRUE.",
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
  openxlsx::writeData(wb, nm, sheets[[nm]], withFilter = !nm %in% c("about", "glossary"),
                      headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::freezePane(wb, nm, firstRow = TRUE)
  # Widths from the header and the first rows: "auto" over every row of
  # gene_events is slow.
  widths <- map_int(names(sheets[[nm]]), \(col) {
    vals <- c(col, format(head(sheets[[nm]][[col]], 1000)))
    min(60L, max(8L, max(nchar(vals), na.rm = TRUE) + 2L))
  })
  openxlsx::setColWidths(wb, nm, cols = seq_along(sheets[[nm]]), widths = widths)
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
write_csv(gene_events, csv_file, na = "")

print(about |> filter(!is.na(records)) |> select(item, records))
message("-> ", xlsx_file, " and ", csv_file)
