# Unified SV + CNV report: the somatic SV events of the SV report and the
# somatic copy number records of the ORANGE CNV report in one workbook, at
# two levels: genes (cohort counts and one row per gene and tumor) and
# genomic coordinates (one row per record). Description:
# Prism/docs/SV_CNV_REPORT.md; open issues: Prism/docs/SV_CNV_ISSUES.md.
#
#   Rscript --vanilla Prism/scripts/svCnvReport.R [OUT_DIR] [SV_DIR] [CNV_DIR] [SV_CNV_DIR]
#
# OUT_DIR (oncoanalyser output) defaults to out, SV_DIR to res/prism/sv,
# CNV_DIR to res/prism/cnv, SV_CNV_DIR to res/prism/sv_cnv. Run svReport.R
# and orangeCnvReport.R first. Reads
#   SV_DIR/prism_sv_events.csv    every PASS somatic SV event
#   SV_DIR/prism_sv_report.xlsx   sheets fusions_real (the two genes of
#                                 each fusion name) and genes (checked
#                                 against the counts made here)
#   CNV_DIR/orange_cnv_report.xlsx  sheets somatic_gains_dels,
#                                 arm_gains_losses, driver_gene_panel,
#                                 samples
#   OUT_DIR/<group>/purple/<sample>.purple.cnv.somatic.tsv
#                                 only for the centromere position and the
#                                 length of each chromosome (arm bounds)
# Writes SV_CNV_DIR/prism_sv_cnv_report.xlsx (sheets genes, gene_by_tumor,
# records, about, glossary) and one CSV for each of the first three
# sheets. Germline records are left out.
#
# The ORANGE CNV report stands in for the planned prism_cnv_report; its
# limits are listed in sheet about and in SV_CNV_ISSUES.md.
#
# Counting (user decisions of 2026-11-25). Every gene count is a number
# of distinct tumors, made from sheet gene_by_tumor, whose key (gene,
# sample_id) is unique. A gene is altered in a tumor when it is disrupted
# by an SV, a partner in a LINX fusion of two different genes, or has an
# ORANGE AMP, PARTIAL_AMP, DEL or LOH record there; a gene only at or
# near a breakend is not altered. The SV events at the ends of a copy
# number segment are listed with it and add no count. Sheet genes lists
# every gene with a record and has no tumor-count cutoff (user decision
# of 2026-11-25, replacing a 2-tumor rule); filter on the count columns.

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(fs)
})

args <- commandArgs(trailingOnly = TRUE)
oa_dir <- if (length(args) > 0) args[1] else "out"
sv_dir <- if (length(args) > 1) args[2] else "res/prism/sv"
cnv_dir <- if (length(args) > 2) args[3] else "res/prism/cnv"
res_dir <- if (length(args) > 3) args[4] else "res/prism/sv_cnv"

fail <- \(...) stop(..., call. = FALSE)
join_set <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) NA_character_ else str_c(sort(unique(x)), collapse = ";")
}
split_set <- \(x) str_split(x, ";") |> map(\(v) v[!is.na(v)])
need_cols <- function(d, cols, label) {
  absent <- setdiff(cols, names(d))
  if (length(absent) > 0) fail(label, ": column not found: ", str_c(absent, collapse = ", "))
}
chrom_levels <- str_c("chr", c(1:22, "X", "Y"))
cnv_kinds <- c("AMP", "PARTIAL_AMP", "DEL", "LOH")
# The panel column that makes PURPLE report a record of each kind.
kind_flag <- c(AMP = "reportAmplification", PARTIAL_AMP = "reportAmplification", DEL = "reportDeletion",
               LOH = "reportLoh")

events_csv <- path(sv_dir, "prism_sv_events.csv")
sv_xlsx <- path(sv_dir, "prism_sv_report.xlsx")
cnv_xlsx <- path(cnv_dir, "orange_cnv_report.xlsx")
absent <- c(events_csv, sv_xlsx, cnv_xlsx) |> discard(file_exists)
if (length(absent) > 0) fail("input not found: ", str_c(absent, collapse = ", "))

# ---- inputs -----------------------------------------------------------

sv <- read_csv(events_csv, na = "", guess_max = Inf, show_col_types = FALSE, progress = FALSE)
flag_cols <- c("flag_own_normal", "flag_other_patients", "flag_population", "flag_linx_artifact", "flag_region")
need_cols(sv, c("group_id", "sample_id", "event_key", "sv_type", "start_chrom", "start_pos", "start_orient",
                "end_chrom", "end_pos", "end_orient", "length", "start_gene", "start_disrupted_gene",
                "start_driver_disruption", "end_gene", "end_disrupted_gene", "end_driver_disruption", "fusions",
                "reported_fusions", "cluster_type", "cluster_size", "tumor_fragments", "start_af", "end_af",
                "normal_split_reads", "other_patients_with_event", flag_cols, "n_flags", "high_confidence"),
          "prism_sv_events.csv")
if (anyDuplicated(sv$event_key) || anyNA(sv$event_key)) fail("prism_sv_events.csv: event_key not unique")
if (!is.logical(sv$high_confidence) || anyNA(sv$high_confidence)) {
  fail("prism_sv_events.csv: high_confidence is not TRUE or FALSE on every row")
}
if (anyNA(sv$start_chrom) || anyNA(sv$start_pos)) fail("prism_sv_events.csv: event without a start position")

fusion_names <- read_excel(sv_xlsx, sheet = "fusions_real") |> select(name, gene_5p, gene_3p)
sv_genes_sheet <- read_excel(sv_xlsx, sheet = "genes")
if (anyDuplicated(fusion_names$name) || any(str_detect(c(fusion_names$gene_5p, fusion_names$gene_3p), ";"))) {
  fail("fusions_real: a fusion name is listed twice or has more than one 5' or 3' gene")
}

samples <- read_excel(cnv_xlsx, sheet = "samples") |> select(group_id, sample_id, has_normal)
som <- read_excel(cnv_xlsx, sheet = "somatic_gains_dels")
arms <- read_excel(cnv_xlsx, sheet = "arm_gains_losses")
panel <- read_excel(cnv_xlsx, sheet = "driver_gene_panel")
need_cols(som, c("group_id", "sample_id", "driver_gene", "driver_type", "driver_transcript", "chromosome",
                 "minCopyNumber", "maxCopyNumber", "relativeCopyNumber", "minMinorAlleleCopies", "minRegionStart",
                 "minRegionEnd", "minRegionStartSupport", "minRegionEndSupport", "minRegionMethod",
                 "depthWindowCount"), "somatic_gains_dels")
need_cols(arms, c("group_id", "sample_id", "chromosome", "arm", "type", "copyNumber", "relativeCopyNumber",
                  "driverInterpretation", "meanCopyNumber"), "arm_gains_losses")
need_cols(panel, c("gene", "likelihoodType", "par_gene", unname(kind_flag)), "driver_gene_panel")
if (!is.logical(panel$par_gene) || anyNA(panel$par_gene)) fail("driver_gene_panel: par_gene is not TRUE or FALSE on every row")
if (any(som$driver_gene %in% panel$gene[panel$par_gene])) fail("somatic_gains_dels: a record of a PAR gene (left out upstream)")
if (anyDuplicated(samples$sample_id)) fail("samples: a tumor is listed twice")
if (!all(c(sv$sample_id, som$sample_id, arms$sample_id) %in% samples$sample_id)) {
  fail("a record of a tumor that is not in sheet samples of the ORANGE CNV report")
}
if (!all(c(sv$start_chrom, sv$end_chrom[!is.na(sv$end_chrom)], som$chromosome, arms$chromosome) %in% chrom_levels)) {
  fail("a chromosome other than chr1 to chr22, chrX, chrY")
}
other_kinds <- setdiff(som$driver_type, cnv_kinds)
if (length(other_kinds) > 0) {
  fail("ORANGE record type with no decision on whether it makes a gene altered: ", str_c(other_kinds, collapse = ", "))
}
if (!all(som$driver_gene %in% panel$gene)) fail("an ORANGE record of a gene that is not in the driver gene panel")
# A record of a kind exists only for genes the panel reports that kind
# for; the gene counts rely on it (empty = not reported for the gene).
som_flag <- som |>
  left_join(panel |> select(gene, all_of(unique(unname(kind_flag)))), by = c("driver_gene" = "gene"),
            relationship = "many-to-one") |>
  mutate(flag = pmap_lgl(pick(driver_type, all_of(unique(unname(kind_flag)))),
                         \(driver_type, ...) list(...)[[kind_flag[[driver_type]]]]))
if (!all(som_flag$flag %in% TRUE)) fail("an ORANGE record of a kind the panel does not report for its gene")

# Arm bounds. PURPLE starts the first segment of the q arm at the
# centromere position (segmentStartSupport CENTROMERE; purple-v4.4,
# PurpleSupportSegmentFactory.addCentromere) and ends the last segment at
# the chromosome length.
segments <- samples |>
  pmap(\(group_id, sample_id, ...) {
    f <- path(oa_dir, group_id, "purple", str_c(sample_id, ".purple.cnv.somatic.tsv"))
    if (!file_exists(f)) fail("PURPLE file not found: ", f)
    read_tsv(f, col_types = cols_only(chromosome = "c", start = "d", end = "d", segmentStartSupport = "c"),
             show_col_types = FALSE, progress = FALSE) |>
      mutate(sample_id = sample_id)
  }) |>
  list_rbind() |>
  mutate(chrom = if_else(str_starts(chromosome, "chr"), chromosome, str_c("chr", chromosome)))
chrom_bounds <- segments |>
  group_by(sample_id, chrom) |>
  summarize(n_cen = sum(segmentStartSupport == "CENTROMERE"),
            centromere = start[match("CENTROMERE", segmentStartSupport)], chrom_end = max(end), .groups = "drop")
if (!all(chrom_bounds$n_cen == 1)) fail("cnv.somatic.tsv: a chromosome without exactly one centromere segment start")
chrom_bounds <- chrom_bounds |> distinct(chrom, centromere, chrom_end)
if (anyDuplicated(chrom_bounds$chrom)) fail("cnv.somatic.tsv: centromere or chromosome length differs between tumors")
arm_of <- \(chrom, pos) if_else(pos < chrom_bounds$centromere[match(chrom, chrom_bounds$chrom)], "P", "Q")

# ---- SV: genes of each event ---------------------------------------------

gene_at <- function(cols, kind) {
  sv |>
    select(group_id, sample_id, event_key, hc = high_confidence, all_of(cols)) |>
    pivot_longer(all_of(cols), values_to = "gene") |>
    filter(!is.na(gene)) |>
    mutate(gene = split_set(gene)) |>
    unnest(gene) |>
    distinct(group_id, sample_id, event_key, hc, gene) |>
    mutate(kind = kind)
}
event_fusions <- sv |>
  filter(!is.na(fusions)) |>
  select(group_id, sample_id, event_key, hc = high_confidence, name = fusions) |>
  mutate(name = split_set(name)) |>
  unnest(name)
# A fusion name that is not in fusions_real joins a gene with itself; the
# SV report leaves those out of fusions_real and of the gene counts.
same_gene <- event_fusions |> filter(!name %in% fusion_names$name)
is_self <- \(n) str_sub(n, 1, str_length(n) %/% 2) == str_sub(n, str_length(n) %/% 2 + 2) & str_length(n) %% 2 == 1
if (!all(is_self(same_gene$name))) {
  fail("a fusion of two different genes on an event is not in fusions_real: rerun svReport.R")
}
fusion_long <- event_fusions |>
  inner_join(fusion_names, by = "name", relationship = "many-to-one") |>
  pivot_longer(c(gene_5p, gene_3p), names_to = NULL, values_to = "gene") |>
  mutate(kind = "fusion")
sv_gene <- bind_rows(
  gene_at(c("start_gene", "end_gene"), "at_breakend"),
  gene_at(c("start_disrupted_gene", "end_disrupted_gene"), "disrupted"),
  fusion_long
)
sv_gt <- sv_gene |>
  group_by(group_id, sample_id, gene) |>
  summarize(
    sv_disrupted_all = any(kind == "disrupted"), sv_disrupted_hc = any(kind == "disrupted" & hc),
    sv_fusion_all = any(kind == "fusion"), sv_fusion_hc = any(kind == "fusion" & hc),
    sv_at_breakend_all = any(kind == "at_breakend"), sv_at_breakend_hc = any(kind == "at_breakend" & hc),
    sv_fusions = join_set(name[kind == "fusion"]),
    sv_events = join_set(event_key), sv_hc_events = join_set(event_key[hc]),
    .groups = "drop"
  )

# ---- CNV: one row per distinct segment, linked to the SV events ------------

som <- som |>
  mutate(cnv_key = as.character(str_glue("{sample_id}:{chromosome}:{minRegionStart}-{minRegionEnd}")))
one <- \(x) n_distinct(x) == 1
cnv_seg <- som |>
  group_by(group_id, sample_id, cnv_key, chrom = chromosome, start = minRegionStart, end = minRegionEnd) |>
  summarize(
    consistent = one(minCopyNumber) && one(relativeCopyNumber) && one(minRegionStartSupport) &&
      one(minRegionEndSupport) && one(minRegionMethod) && one(depthWindowCount),
    type = join_set(driver_type),
    copy_number = first(minCopyNumber), relative_copy_number = first(relativeCopyNumber),
    cnv_genes = join_set(driver_gene),
    cnv_gene_types = tibble(g = driver_gene, t = driver_type) |>
      distinct() |>
      arrange(g, t) |>
      summarize(t = str_c(t, collapse = "+"), .by = g) |>
      pull(t) |>
      str_c(collapse = ";"),
    start_support = first(minRegionStartSupport), end_support = first(minRegionEndSupport),
    cnv_method = first(minRegionMethod), depth_window_count = first(depthWindowCount),
    .groups = "drop"
  )
if (!all(cnv_seg$consistent)) fail("ORANGE records on one segment differ in copy number, support, method or windows")
cnv_seg <- cnv_seg |> select(-consistent)
overlapping <- cnv_seg |>
  inner_join(cnv_seg, by = join_by(sample_id, chrom, cnv_key < cnv_key, overlaps(start, end, start, end)))
if (nrow(overlapping) > 0) fail("two different ORANGE minimum regions of one tumor overlap")

# A segment end and a breakend are the same point when they are in the
# same tumor, on the same chromosome and at most 1 base apart (observed:
# PURPLE's segment boundary is at the breakend or the base next to it).
breakends <- bind_rows(
  sv |> select(sample_id, chrom = start_chrom, pos = start_pos, event_key, hc = high_confidence),
  sv |> filter(!is.na(end_pos)) |> select(sample_id, chrom = end_chrom, pos = end_pos, event_key, hc = high_confidence)
)
links <- bind_rows(
  cnv_seg |> transmute(sample_id, chrom, cnv_key, side = "start", at = start, support = start_support),
  cnv_seg |> transmute(sample_id, chrom, cnv_key, side = "end", at = end, support = end_support)
) |>
  mutate(lo = at - 1, hi = at + 1) |>
  left_join(breakends, by = join_by(sample_id, chrom, lo <= pos, hi >= pos), relationship = "many-to-many")
sv_support <- c("BND", "DEL", "DUP", "INV", "INS", "SGL", "MULTIPLE")
link_ends <- links |>
  group_by(cnv_key, side, support) |>
  summarize(events = n_distinct(event_key, na.rm = TRUE), event = join_set(event_key),
            event_hc = if (all(is.na(hc))) NA else any(hc, na.rm = TRUE), .groups = "drop")
links <- links |> filter(!is.na(event_key))
end_cols <- link_ends |>
  select(cnv_key, side, event, event_hc) |>
  pivot_wider(names_from = side, values_from = c(event, event_hc), names_glue = "{side}_{.value}")
cnv_seg <- cnv_seg |> left_join(end_cols, by = "cnv_key", relationship = "one-to-one")
sv_bounds <- links |>
  left_join(cnv_seg |> select(cnv_key, cnv_genes), by = "cnv_key", relationship = "many-to-one") |>
  group_by(event_key) |>
  summarize(bounds_cnv = join_set(cnv_key), bounds_cnv_genes = join_set(unlist(split_set(cnv_genes))),
            .groups = "drop")

# ---- CNV: one row per gene and tumor ---------------------------------------

cnv_gt <- som |>
  left_join(links |> summarize(ev = list(event_key), ev_hc = list(event_key[hc]), .by = cnv_key), by = "cnv_key",
            relationship = "many-to-one") |>
  group_by(group_id, sample_id, gene = driver_gene) |>
  summarize(
    cnv_types = join_set(driver_type), cnv_transcripts = join_set(driver_transcript),
    cnv_min_copy_number = min(minCopyNumber), cnv_max_copy_number = max(maxCopyNumber),
    cnv_min_minor_allele_copies = min(minMinorAlleleCopies),
    cnv_records = join_set(cnv_key),
    cnv_bounding_events = join_set(unlist(ev)), cnv_bounding_hc_events = join_set(unlist(ev_hc)),
    .groups = "drop"
  )

# ---- gene_by_tumor ---------------------------------------------------------

sv_flags <- str_subset(names(sv_gt), "^sv_.*_(all|hc)$")
gene_by_tumor <- full_join(sv_gt, cnv_gt, by = c("group_id", "sample_id", "gene"), relationship = "one-to-one") |>
  mutate(across(all_of(sv_flags), \(x) coalesce(x, FALSE)),
         altered_all = sv_disrupted_all | sv_fusion_all | !is.na(cnv_types),
         altered_hc = sv_disrupted_hc | sv_fusion_hc | !is.na(cnv_types),
         in_driver_panel = gene %in% panel$gene,
         role = panel$likelihoodType[match(gene, panel$gene)]) |>
  left_join(samples |> select(sample_id, has_normal), by = "sample_id", relationship = "many-to-one") |>
  select(group_id, sample_id, has_normal, gene, role, in_driver_panel, altered_hc, altered_all,
         all_of(sv_flags), cnv_types, sv_fusions, cnv_min_copy_number, cnv_max_copy_number,
         cnv_min_minor_allele_copies, cnv_transcripts, cnv_records, cnv_bounding_events, cnv_bounding_hc_events,
         sv_events, sv_hc_events) |>
  arrange(gene, sample_id)
if (anyDuplicated(gene_by_tumor[c("gene", "sample_id")])) fail("gene_by_tumor: gene and tumor not unique")
if (anyNA(gene_by_tumor$gene) || any(gene_by_tumor$gene == "")) fail("gene_by_tumor: a row without a gene")

# ---- genes -----------------------------------------------------------------

n_tumors <- nrow(samples)
has_kind <- \(types, kind) map_lgl(split_set(types), \(t) kind %in% t)
genes_all <- gene_by_tumor |>
  group_by(gene, role, in_driver_panel) |>
  summarize(
    tumors_hc_altered = n_distinct(sample_id[altered_hc]), tumors_all_altered = n_distinct(sample_id[altered_all]),
    tumors_hc_disrupted = n_distinct(sample_id[sv_disrupted_hc]),
    tumors_all_disrupted = n_distinct(sample_id[sv_disrupted_all]),
    tumors_hc_fusion = n_distinct(sample_id[sv_fusion_hc]), tumors_all_fusion = n_distinct(sample_id[sv_fusion_all]),
    tumors_hc_at_breakend = n_distinct(sample_id[sv_at_breakend_hc]),
    tumors_all_at_breakend = n_distinct(sample_id[sv_at_breakend_all]),
    tumors_AMP = n_distinct(sample_id[has_kind(cnv_types, "AMP")]),
    tumors_PARTIAL_AMP = n_distinct(sample_id[has_kind(cnv_types, "PARTIAL_AMP")]),
    tumors_DEL = n_distinct(sample_id[has_kind(cnv_types, "DEL")]),
    tumors_LOH = n_distinct(sample_id[has_kind(cnv_types, "LOH")]),
    samples_altered = join_set(sample_id[altered_all]), samples_any_record = join_set(sample_id),
    .groups = "drop"
  )
# A copy number count is empty when ORANGE cannot report that kind for the
# gene: the gene is not on the panel, or the panel does not report it; or
# when the ORANGE CNV report leaves the gene out (PAR1 or PAR2).
for (k in cnv_kinds) {
  col <- str_c("tumors_", k)
  i <- match(genes_all$gene, panel$gene)
  reportable <- panel[[kind_flag[[k]]]][i] %in% TRUE & !(panel$par_gene[i] %in% TRUE)
  if (any(genes_all[[col]][!reportable] > 0)) fail("genes: a ", k, " count for a gene ORANGE cannot report it for")
  genes_all[[col]][!reportable] <- NA_integer_
}
count_cols <- str_subset(names(genes_all), "^tumors_")
# Sheet genes holds every gene with a record; no tumor-count cutoff.
genes <- genes_all |>
  arrange(desc(tumors_hc_altered), desc(tumors_all_altered), gene)
if (!setequal(genes$gene, gene_by_tumor$gene) || anyDuplicated(genes$gene)) {
  fail("genes: the sheet does not hold every gene of gene_by_tumor exactly once")
}

# Checks on the counts. The altered count is a number of tumors, never a
# sum of the per-kind counts (which share tumors).
altered_kinds_all <- c("tumors_all_disrupted", "tumors_all_fusion", str_c("tumors_", cnv_kinds))
altered_kinds_hc <- c("tumors_hc_disrupted", "tumors_hc_fusion", str_c("tumors_", cnv_kinds))
row_max <- \(cols) do.call(pmax, c(as.list(genes_all[cols]), na.rm = TRUE))
row_sum <- \(cols) rowSums(genes_all[cols], na.rm = TRUE)
if (!all(genes_all$tumors_all_altered <= n_tumors, genes_all$tumors_hc_altered <= genes_all$tumors_all_altered,
         genes_all$tumors_all_altered >= row_max(altered_kinds_all),
         genes_all$tumors_all_altered <= row_sum(altered_kinds_all),
         genes_all$tumors_hc_altered >= row_max(altered_kinds_hc),
         genes_all$tumors_hc_altered <= row_sum(altered_kinds_hc))) {
  fail("genes: an altered count outside the range its per-kind counts allow")
}
# SV counts must equal the SV report's genes sheet, and the genes that
# reach 2 tumors in an SV count must be exactly that sheet's genes.
sv_counts <- str_subset(count_cols, "disrupted|fusion|at_breakend")
mine <- genes_all |>
  filter(if_any(all_of(sv_counts), \(x) x >= 2)) |>
  select(gene, all_of(sv_counts)) |>
  arrange(gene)
theirs <- sv_genes_sheet |>
  select(gene, all_of(sv_counts)) |>
  mutate(across(-gene, as.integer)) |>
  arrange(gene)
if (!isTRUE(all.equal(as.data.frame(mine), as.data.frame(theirs)))) {
  fail("the SV gene counts differ from sheet genes of prism_sv_report.xlsx")
}
# Copy number counts must equal the ORANGE sheet: gene and tumor pairs
# per kind, and every record on exactly one segment row.
cnv_expect <- som |> distinct(sample_id, driver_gene, driver_type) |> count(driver_type) |> deframe()
cnv_got <- colSums(genes_all[str_c("tumors_", cnv_kinds)], na.rm = TRUE) |> set_names(cnv_kinds)
if (!identical(unname(cnv_got[names(cnv_expect)]), as.numeric(unname(cnv_expect))) ||
      sum(cnv_got) != sum(cnv_expect)) {
  fail("the copy number gene counts differ from sheet somatic_gains_dels")
}
if (sum(lengths(split_set(cnv_seg$cnv_genes))) != nrow(distinct(som, cnv_key, driver_gene))) {
  fail("records: the segment rows do not hold every ORANGE gene record once")
}

# ---- records ---------------------------------------------------------------

same_chrom <- !is.na(sv$end_chrom) & sv$end_chrom == sv$start_chrom
sv_rec <- sv |>
  left_join(sv_bounds, by = "event_key", relationship = "one-to-one") |>
  mutate(record = "SV", record_key = event_key, type = sv_type, chrom = start_chrom, start = start_pos,
         end = if_else(same_chrom, end_pos, NA), chrom2 = if_else(same_chrom, NA, end_chrom),
         pos2 = if_else(same_chrom, NA, end_pos))
if (any(sv_rec$end < sv_rec$start, na.rm = TRUE)) fail("an SV event on one chromosome with end before start")
cnv_rec <- cnv_seg |>
  mutate(record = "CNV", record_key = cnv_key, length = end - start + 1)
arm_rec <- arms |>
  left_join(chrom_bounds, by = c("chromosome" = "chrom"), relationship = "many-to-one") |>
  transmute(group_id, sample_id, record = "ARM",
            record_key = as.character(str_glue("{sample_id}:{chromosome}:{arm}")), type, chrom = chromosome, arm,
            start = if_else(arm == "P", 1, centromere), end = if_else(arm == "P", centromere - 1, chrom_end),
            length = end - start + 1, copy_number = copyNumber, relative_copy_number = relativeCopyNumber,
            arm_mean_copy_number = meanCopyNumber, arm_interpretation = driverInterpretation)
if (anyNA(arm_rec$start) || anyNA(arm_rec$end) || !all(arm_rec$arm %in% c("P", "Q"))) {
  fail("an arm record without arm bounds")
}
records <- bind_rows(arm_rec, cnv_rec, sv_rec) |>
  select(-any_of("has_normal")) |>
  left_join(samples |> select(sample_id, has_normal), by = "sample_id", relationship = "many-to-one") |>
  mutate(arm = coalesce(arm, arm_of(chrom, start)), record = fct(record, c("ARM", "CNV", "SV"))) |>
  arrange(sample_id, fct(chrom, chrom_levels), start, record) |>
  mutate(record = as.character(record)) |>
  select(group_id, sample_id, has_normal, record, record_key, type, chrom, arm, start, end, chrom2, pos2, length,
         copy_number, relative_copy_number, arm_mean_copy_number, arm_interpretation,
         cnv_genes, cnv_gene_types, start_support, end_support, cnv_method, depth_window_count,
         start_event, start_event_hc, end_event, end_event_hc,
         start_orient, end_orient, start_gene, start_disrupted_gene, start_driver_disruption,
         end_gene, end_disrupted_gene, end_driver_disruption, fusions, reported_fusions,
         bounds_cnv, bounds_cnv_genes, cluster_type, cluster_size, tumor_fragments, start_af, end_af,
         normal_split_reads, other_patients_with_event, all_of(flag_cols), n_flags, high_confidence)
if (anyDuplicated(records$record_key)) fail("records: record_key not unique")
if (nrow(records) != nrow(sv) + nrow(cnv_seg) + nrow(arms)) fail("records: a record was lost or repeated")
# The links read from the CNV rows and from the SV rows must be the same.
pairs_cnv <- records |>
  filter(record == "CNV") |>
  transmute(cnv = record_key, ev = map2(split_set(start_event), split_set(end_event), union)) |>
  unnest(ev) |>
  arrange(cnv, ev)
pairs_sv <- records |>
  filter(record == "SV", !is.na(bounds_cnv)) |>
  transmute(ev = record_key, cnv = split_set(bounds_cnv)) |>
  unnest(cnv) |>
  select(cnv, ev) |>
  arrange(cnv, ev)
if (!identical(pairs_cnv, pairs_sv)) fail("records: the SV to CNV links differ between the CNV rows and the SV rows")

# ---- about -----------------------------------------------------------------

seg_ends <- link_ends |> mutate(sv_supported = support %in% sv_support)
n_sv_ends <- sum(seg_ends$sv_supported)
pairs <- gene_by_tumor |> filter(!is.na(cnv_types))
about <- tribble(
  ~item, ~text, ~records,
  "source", "Somatic SV events: SV_DIR/prism_sv_events.csv and sheets fusions_real and genes of prism_sv_report.xlsx (scripts/svReport.R). Somatic copy number records: sheets somatic_gains_dels, arm_gains_losses, driver_gene_panel and samples of CNV_DIR/orange_cnv_report.xlsx (scripts/orangeCnvReport.R). Arm bounds: PURPLE cnv.somatic.tsv. Germline records are left out. Description: Prism/docs/SV_CNV_REPORT.md; open issues: Prism/docs/SV_CNV_ISSUES.md.", NA,
  "surrogate", "The ORANGE CNV report stands in for the planned prism_cnv_report. Its copy number side is limited to what ORANGE reports: genes of the driver gene panel, and for each gene only the kinds the panel reports for it. Everything said about copy number here has that limit.", NA,
  "tumors", "Tumors (sample_id) of the cohort; every gene count is a number of these.", n_tumors,
  "records", "Sheet records, one row per record: SV (a PASS somatic SV event), CNV (a copy number segment holding one or more ORANGE gene records) or ARM (an ORANGE arm gain or loss). Sorted by tumor, chromosome, start, then ARM, CNV, SV. An SV event is one row, placed at its start breakend; its other breakend is in end (same chromosome) or chrom2/pos2 (another chromosome), so sorting by position does not bring an event to its second breakend.", nrow(records),
  "records_SV", "PASS somatic SV events, every row of prism_sv_events.csv, with the high-confidence flags.", nrow(sv),
  "records_SV_high_confidence", "Of those, high-confidence events (no flag).", sum(sv$high_confidence),
  "records_CNV", "Distinct copy number segments. ORANGE gives each gene record the PURPLE segment with the lowest copy number in the gene (cnv.gene.tsv minRegionStart/End; it can be far larger than the gene). Records of one tumor on the same segment are one row with their genes in cnv_genes. Two limits: a gain or loss holding no reported panel gene has no row; and for AMP, PARTIAL_AMP and LOH records the segment is the gene's lowest-copy-number segment, not the whole gained or LOH region.", nrow(cnv_seg),
  "orange_gene_records", "ORANGE somatic gain and deletion records behind the CNV rows (sheet somatic_gains_dels).", nrow(som),
  "orange_gene_tumor_pairs", "Gene and tumor pairs of those records (a gene with records for two transcripts in one tumor is one pair).", nrow(pairs),
  "records_ARM", "ORANGE arm gains and losses. start and end are the arm bounds PURPLE uses (p arm: 1 to centromere - 1; q arm: centromere to chromosome end).", nrow(arms),
  "links", "A CNV row names the PASS SV events with a breakend at its start (start_event) and at its end (end_event): same tumor, same chromosome, at most 1 base from the segment end. An SV row names the CNV rows it bounds (bounds_cnv). The link changes no flag and adds no gene count.", nrow(pairs_cnv),
  "cnv_ends_sv_support", "CNV segment ends (two per CNV row) whose PURPLE support is an SV type.", n_sv_ends,
  "cnv_ends_sv_support_linked", "Of those, ends linked to a PASS SV event.", sum(seg_ends$sv_supported & seg_ends$events > 0),
  "cnv_ends_sv_support_linked_hc", "Of those, ends linked to a high-confidence event.", sum(seg_ends$sv_supported & seg_ends$event_hc %in% TRUE),
  "cnv_ends_other_support_linked", "Ends with another support (NONE, CENTROMERE, TELOMERE) that still have a PASS breakend within 1 base.", sum(!seg_ends$sv_supported & seg_ends$events > 0),
  "cnv_ends_several_events", "Ends linked to more than one event (all listed, joined with ;).", sum(seg_ends$events > 1),
  "gene_by_tumor", "Sheet gene_by_tumor, one row per gene and tumor with any record: the gene at or near a breakend, disrupted, in a fusion of two different genes, or with an ORANGE copy number record. The key (gene, sample_id) is unique; every count of sheet genes is made from these rows.", nrow(gene_by_tumor),
  "gene_by_tumor_altered", "Rows with altered_all TRUE.", sum(gene_by_tumor$altered_all),
  "gene_by_tumor_sv_and_cnv", "Rows with a copy number record and the gene also named on a PASS SV event of that tumor.", sum(!is.na(gene_by_tumor$cnv_types) & !is.na(gene_by_tumor$sv_events)),
  "altered", "A gene is altered in a tumor when one of these holds there: an SV disrupts it (LINX), it is the 5' or 3' partner of a LINX fusion of two different genes, or ORANGE has an AMP, PARTIAL_AMP, DEL or LOH record for it. A gene only at or near a breakend is not altered. Each tumor counts once per gene however many records it has. tumors_all_altered uses every PASS event, tumors_hc_altered only high-confidence events; copy number records have no confidence tier and count in both. The per-kind counts share tumors and must not be added up.", NA,
  "genes", "Sheet genes, one row per gene with any record (the genes of gene_by_tumor). There is no tumor-count cutoff: filter on the count columns, for example tumors_all_altered of 2 or more.", nrow(genes),
  "genes_altered", "Genes of sheet genes with tumors_all_altered of 1 or more.", sum(genes$tumors_all_altered >= 1),
  "genes_2_altered", "Genes of sheet genes with tumors_all_altered of 2 or more.", sum(genes$tumors_all_altered >= 2),
  "empty_copy_number_count", "In sheet genes a copy number count (tumors_AMP, tumors_PARTIAL_AMP, tumors_DEL, tumors_LOH) is empty when ORANGE cannot report that kind for the gene: the gene is not on the driver gene panel, or the panel does not report the kind for it (reportAmplification, reportDeletion, reportLoh), or the gene is in PAR1 or PAR2 (par_genes). Empty means not assessed; 0 means assessed and none reported.", NA,
  "par_genes", str_c("Copy number records of genes in the pseudoautosomal regions PAR1 and PAR2 are left out of the ORANGE CNV report (user decision of 2026-12-05; its sheet about, par_genes), so here they add no CNV row and no copy number count, and their copy number counts are empty. Their SV events are kept and counted. PAR genes of the driver gene panel: ", join_set(panel$gene[panel$par_gene]), "."), sum(panel$par_gene),
  "same_gene_fusions", "LINX fusions of a gene with itself are not fusions here, as in the SV report: they stay in column fusions of the SV rows and are left out of sv_fusions and of the fusion and altered counts.", nrow(distinct(same_gene, sample_id, name))
) |>
  mutate(records = as.integer(records))

# ---- glossary and workbook -------------------------------------------------

sheets <- list(genes = genes, gene_by_tumor = gene_by_tumor, records = records, about = about)
glossary_text <- c(
  # genes
  gene = "Gene symbol (LINX for SV, ORANGE for copy number).",
  role = "Driver gene panel likelihoodType (ONCO or TSG); empty if the gene is not on the panel.",
  in_driver_panel = "TRUE if the gene is on the driver gene panel of the run. ORANGE reports copy number only for panel genes.",
  tumors_hc_altered = "Tumors in which the gene is altered, using only high-confidence SV events and every copy number record (sheet about, altered). Each tumor once.",
  tumors_all_altered = "Tumors in which the gene is altered, using every PASS SV event and every copy number record (sheet about, altered). Each tumor once. Not the sum of the per-kind counts.",
  tumors_hc_disrupted = "Tumors with a high-confidence event that disrupts the gene (start_disrupted_gene or end_disrupted_gene).",
  tumors_all_disrupted = "As tumors_hc_disrupted, over all PASS events.",
  tumors_hc_fusion = "Tumors with a high-confidence event in a LINX fusion of two different genes with the gene as 5' or 3' partner.",
  tumors_all_fusion = "As tumors_hc_fusion, over all PASS events.",
  tumors_hc_at_breakend = "Tumors with a high-confidence event that has the gene at or near a breakend (start_gene or end_gene). Not part of the altered counts.",
  tumors_all_at_breakend = "As tumors_hc_at_breakend, over all PASS events.",
  tumors_AMP = "Tumors with an ORANGE AMP record of the gene. Empty: not assessed for the gene (sheet about, empty_copy_number_count).",
  tumors_PARTIAL_AMP = "Tumors with an ORANGE PARTIAL_AMP record of the gene. Empty as for tumors_AMP.",
  tumors_DEL = "Tumors with an ORANGE DEL record of the gene. Empty as for tumors_AMP.",
  tumors_LOH = "Tumors with an ORANGE LOH record of the gene. Empty as for tumors_AMP.",
  samples_altered = "The tumors of tumors_all_altered; sorted, joined with ;.",
  samples_any_record = "Tumors with any record of the gene, including at a breakend only; sorted, joined with ;.",
  # gene_by_tumor
  group_id = "Group (patient or cell line).",
  sample_id = "Tumor sample ID.",
  has_normal = "TRUE if the group has a matched normal.",
  altered_hc = "TRUE if the gene is altered in the tumor using only high-confidence SV events: sv_disrupted_hc, sv_fusion_hc, or a copy number record.",
  altered_all = "TRUE if the gene is altered in the tumor: sv_disrupted_all, sv_fusion_all, or a copy number record.",
  sv_disrupted_all = "TRUE if a PASS event of the tumor disrupts the gene.",
  sv_disrupted_hc = "TRUE if a high-confidence event of the tumor disrupts the gene.",
  sv_fusion_all = "TRUE if a PASS event of the tumor is in a LINX fusion of two different genes with the gene as partner.",
  sv_fusion_hc = "As sv_fusion_all, for a high-confidence event.",
  sv_at_breakend_all = "TRUE if a PASS event of the tumor has the gene at or near a breakend.",
  sv_at_breakend_hc = "As sv_at_breakend_all, for a high-confidence event.",
  cnv_types = "ORANGE copy number record types of the gene in the tumor (AMP, PARTIAL_AMP, DEL, LOH); sorted, joined with ;. Empty: no record.",
  sv_fusions = "LINX fusions of two different genes with the gene as partner in the tumor; sorted, joined with ;.",
  cnv_min_copy_number = "ORANGE minCopyNumber: lowest copy number in the gene (lowest over the records if several).",
  cnv_max_copy_number = "ORANGE maxCopyNumber: highest copy number in the gene (highest over the records if several).",
  cnv_min_minor_allele_copies = "ORANGE minMinorAlleleCopies: lowest minor allele copy number in the gene.",
  cnv_transcripts = "Transcripts of the ORANGE records; more than one when the panel reports a second transcript of the gene.",
  cnv_records = "record_key of the CNV rows of sheet records that hold the gene's records.",
  cnv_bounding_events = "event_key of the PASS SV events with a breakend at an end of those CNV segments. They need not name the gene, and they add no count.",
  cnv_bounding_hc_events = "Those of cnv_bounding_events that are high confidence.",
  sv_events = "event_key of the PASS events that name the gene (at a breakend, disrupted or in a fusion); joined with ;.",
  sv_hc_events = "Those of sv_events that are high confidence.",
  # records
  record = "SV, CNV or ARM (sheet about, records).",
  record_key = "Row key. SV: event_key (sample_id:VCF ID of the start breakend). CNV: sample_id:chromosome:start-end. ARM: sample_id:chromosome:arm.",
  type = "SV: LINX type (BND, DEL, DUP, INV, INS, SGL). CNV: the ORANGE types of the genes on the segment, joined with ;. ARM: GAIN or LOSS.",
  chrom = "Chromosome (SV: of the start breakend).",
  arm = "P or Q, by the centromere position PURPLE uses (SV: of the start breakend; CNV: of the segment start).",
  start = "SV: start breakend position. CNV: first base of the segment. ARM: first base of the arm.",
  end = "SV: end breakend position when it is on the same chromosome; empty for a single breakend or another chromosome. CNV: last base of the segment. ARM: last base of the arm.",
  chrom2 = "SV: chromosome of the end breakend when it differs from chrom.",
  pos2 = "SV: position of the end breakend when it is on another chromosome.",
  length = "SV: length from the SV report (same-chromosome events). CNV and ARM: end - start + 1.",
  copy_number = "CNV: ORANGE minCopyNumber of the genes on the segment (the segment's copy number). ARM: ORANGE copyNumber, which is the arm's median copy number.",
  relative_copy_number = "ORANGE relativeCopyNumber. CNV: the gene's lowest copy number over the tumor ploidy. ARM: copyNumber over the expected ploidy.",
  arm_mean_copy_number = "ARM: mean copy number of the arm (PURPLE chromosome_arm.tsv), the value ORANGE's gain and loss rule uses.",
  arm_interpretation = "ARM: ORANGE driverInterpretation (HIGH or LOW).",
  cnv_genes = "CNV: genes with an ORANGE record on the segment; sorted, joined with ;.",
  cnv_gene_types = "CNV: the record types of those genes, in the order of cnv_genes, joined with ; (several types of one gene joined with +).",
  start_support = "CNV: PURPLE support of the segment start (minRegionStartSupport): an SV type, MULTIPLE, CENTROMERE, TELOMERE or NONE.",
  end_support = "CNV: PURPLE support of the segment end (minRegionEndSupport).",
  cnv_method = "CNV: PURPLE method for the segment's copy number (minRegionMethod).",
  depth_window_count = "CNV: read depth windows of the segment (depthWindowCount).",
  start_event = "CNV: event_key of the PASS SV events with a breakend within 1 base of the segment start; joined with ;.",
  start_event_hc = "CNV: TRUE if any event of start_event is high confidence, FALSE if none; empty without an event.",
  end_event = "CNV: as start_event, for the segment end.",
  end_event_hc = "CNV: as start_event_hc, for the segment end.",
  start_orient = "SV: orientation of the start breakend (1 or -1).",
  end_orient = "SV: orientation of the end breakend.",
  start_gene = "SV: genes at or near the start breakend (LINX geneStart).",
  start_disrupted_gene = "SV: genes LINX marks disrupted at the start breakend.",
  start_driver_disruption = "SV: genes with a LINX reported driver disruption at the start breakend.",
  end_gene = "SV: genes at or near the end breakend.",
  end_disrupted_gene = "SV: genes LINX marks disrupted at the end breakend.",
  end_driver_disruption = "SV: genes with a LINX reported driver disruption at the end breakend.",
  fusions = "SV: every LINX fusion of the event, including fusions of a gene with itself.",
  reported_fusions = "SV: those of fusions that LINX reports.",
  bounds_cnv = "SV: record_key of the CNV rows that have a breakend of this event at an end.",
  bounds_cnv_genes = "SV: genes of those CNV rows. The event need not name them itself.",
  cluster_type = "SV: LINX cluster type.",
  cluster_size = "SV: number of SVs in the LINX cluster.",
  tumor_fragments = "SV: tumor fragments supporting the event.",
  start_af = "SV: allele fraction at the start breakend.",
  end_af = "SV: allele fraction at the end breakend.",
  normal_split_reads = "SV: split reads in the matched normal (SV report).",
  other_patients_with_event = "SV: other patients with the same event (SV report).",
  flag_own_normal = "SV: flag of the SV report (Prism/docs/SV_REPORT.md, section 6).",
  flag_other_patients = "SV: flag of the SV report.",
  flag_population = "SV: flag of the SV report.",
  flag_linx_artifact = "SV: flag of the SV report.",
  flag_region = "SV: flag of the SV report.",
  n_flags = "SV: number of flags set.",
  high_confidence = "SV: TRUE if no flag is set.",
  # about
  item = "What the row describes.",
  text = "Definition or note.",
  records = "Count for the item in this run, where one applies.",
  # glossary
  columnName = "Column name.",
  sheets = "Sheets that have the column.",
  description = "What the column holds. 'SV:', 'CNV:' and 'ARM:' say which rows of sheet records fill it."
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
unused <- setdiff(names(glossary_text), glossary$columnName)
if (length(unused) > 0) fail("glossary: description for no column: ", str_c(unused, collapse = ", "))
sheets$glossary <- glossary |> mutate(description = unname(glossary_text[columnName]))

dir_create(res_dir)
wb <- openxlsx::createWorkbook()
openxlsx::modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
for (nm in names(sheets)) {
  openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, nm, sheets[[nm]], withFilter = !nm %in% c("about", "glossary"),
                      headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::freezePane(wb, nm, firstRow = TRUE)
  openxlsx::setColWidths(wb, nm, cols = seq_along(sheets[[nm]]), widths = "auto")
}
# Columns that hold lists are 14 characters wide; filter or widen to read.
for (nm in c("genes", "gene_by_tumor", "records")) {
  list_cols <- intersect(names(sheets[[nm]]), c(
    "samples_altered", "samples_any_record", "sv_fusions", "cnv_records", "cnv_bounding_events",
    "cnv_bounding_hc_events", "sv_events", "sv_hc_events", "cnv_genes", "cnv_gene_types", "start_event", "end_event",
    "start_gene", "start_disrupted_gene", "start_driver_disruption", "end_gene", "end_disrupted_gene",
    "end_driver_disruption", "fusions", "reported_fusions", "bounds_cnv", "bounds_cnv_genes",
    "other_patients_with_event"
  ))
  openxlsx::setColWidths(wb, nm, cols = match(list_cols, names(sheets[[nm]])), widths = 14)
}
for (nm in c("about", "glossary")) {
  openxlsx::setColWidths(wb, nm, cols = 2 + (nm == "glossary"), widths = 100)
  openxlsx::addStyle(wb, nm, openxlsx::createStyle(wrapText = TRUE, valign = "top"),
                     rows = seq_len(nrow(sheets[[nm]]) + 1), cols = seq_along(sheets[[nm]]), gridExpand = TRUE)
}
# Explicit window size: without it Excel for Mac opens the file full screen.
wb$workbook$bookViews <- str_c('<bookViews><workbookView xWindow="4000" yWindow="3000" ',
                               'windowWidth="32000" windowHeight="20000"/></bookViews>')
xlsx_file <- path(res_dir, "prism_sv_cnv_report.xlsx")
openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)
for (nm in c("genes", "gene_by_tumor", "records")) {
  write_csv(sheets[[nm]], path(res_dir, str_c("prism_sv_cnv_", nm, ".csv")), na = "")
}

print(about |> filter(!is.na(records)) |> select(item, records), n = Inf)
message("-> ", xlsx_file)
