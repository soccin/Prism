# ORANGE SNV report: every somatic small variant record of the ORANGE JSON
# (section purple: somaticVariants, and the MUTATION records of
# somaticDrivers) of every sample, with the fields as ORANGE wrote them, plus
# columns from the PURPLE files each record is built from. Description:
# Prism/docs/SNV_REPORT.md.
#
#   Rscript --vanilla Prism/scripts/orangeSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
#
# OUT_DIR (oncoanalyser output) defaults to out, DB_DIR to res/prism/db,
# SNV_DIR to res/prism/snv. Reads OUT_DIR/<group>/orange/<sample>.orange.json,
# DB_DIR/samples.tsv, these PURPLE files in OUT_DIR/<group>/purple/:
# somatic.vcf.gz, driver.catalog.somatic.tsv, purity.tsv; the SAGE variant
# plots in OUT_DIR/<group>/sage/visualiser/; and the driver gene panel PURPLE
# used, located from PURPLE's task scripts in OUT_DIR/logs/<group>/. Writes
# SNV_DIR/orange_snv_report.xlsx, sheets: somatic_variants, mutation_drivers,
# driver_gene_panel, samples, about, glossary.
#
# What ORANGE 5.0.1 selects (source at tag orange-v5.0.1, PurpleDataLoader,
# PurpleInterpreter, PurpleVariantFactory):
#   somaticVariants   records of purple.somatic.vcf.gz with FILTER PASS and the
#                     INFO flag REPORTED (SmallVariantFactory.passOnlyInstance),
#                     on chr1-22, chrX, chrY, with a tumor read count above 0
#   somaticDrivers    somatic driver catalog rows with a reportedStatus other
#                     than NOT_REPORTED; this report lists the MUTATION rows
#                     (the copy number rows: orange_cnv_report.xlsx)
# The run stops if the JSON and the PURPLE files disagree on any of this.
# No germline records: the JSON's germlineVariants and germlineDrivers are not
# read (user decision 2026-12-07: germline reporting needs IRB approval).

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
snv_dir <- if (length(args) > 2) args[3] else "res/prism/snv"

fail <- \(...) stop(..., call. = FALSE)
# JSON numbers are the PURPLE values; compare with a tolerance for the
# decimal to binary conversion.
same_num <- \(a, b) abs(as.numeric(a) - as.numeric(b)) < 1e-6
# Every test must be TRUE for every one of the n rows (NA fails; a test of
# the wrong length, such as one on a missing column, fails).
check_all <- function(label, n, ...) {
  tests <- list(...)
  bad <- names(tests)[!map_lgl(tests, \(t) length(t) == n && all(t %in% TRUE))]
  if (length(bad) > 0) fail(label, ": ORANGE values differ from the PURPLE files in: ", str_c(bad, collapse = ", "))
}
# Equal, or both missing.
same_or_na <- \(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
# ORANGE DriverInterpretation.interpret (orange-datamodel).
interpret <- \(likelihood) case_when(likelihood >= 0.8 ~ "HIGH", likelihood >= 0.2 ~ "MEDIUM", .default = "LOW")
# JSON null becomes NA; a JSON list becomes one value joined with ;.
nz <- \(x, na = NA) if (is.null(x)) na else x
join_list <- \(x) if (length(x) == 0) NA_character_ else str_c(unlist(x), collapse = ";")

CHROMOSOMES <- str_c("chr", c(1:22, "X", "Y"))
# hmf-common VariantEffect: PAVE effect name -> ORANGE effect name; any other
# name is OTHER.
EFFECT_NAMES <- c(
  stop_gained = "STOP_GAINED", stop_lost = "STOP_LOST", start_lost = "START_LOST", frameshift_variant = "FRAMESHIFT",
  splice_acceptor_variant = "SPLICE_ACCEPTOR", splice_donor_variant = "SPLICE_DONOR",
  inframe_insertion = "INFRAME_INSERTION", inframe_deletion = "INFRAME_DELETION", missense_variant = "MISSENSE",
  phased_inframe_insertion = "PHASED_INFRAME_INSERTION", phased_inframe_deletion = "PHASED_INFRAME_DELETION",
  phased_missense = "PHASED_MISSENSE", synonymous_variant = "SYNONYMOUS", phased_synonymous = "PHASED_SYNONYMOUS",
  intron_variant = "INTRONIC", `5_prime_UTR_variant` = "FIVE_PRIME_UTR", `3_prime_UTR_variant` = "THREE_PRIME_UTR",
  upstream_gene_variant = "UPSTREAM_GENE", non_coding_transcript_exon_variant = "NON_CODING_TRANSCRIPT"
)
# ORANGE PurpleVariantEffect (orange-datamodel, orange-v5.0.1), in the order
# the enum declares. PurpleTranscriptImpact.effects is a Set of this enum, so
# the JSON lists each effect once, in this order, not in PAVE's order.
ORANGE_EFFECT_ORDER <- c(
  "STOP_GAINED", "STOP_LOST", "START_LOST", "FRAMESHIFT", "SPLICE_ACCEPTOR", "SPLICE_DONOR", "INFRAME_INSERTION",
  "INFRAME_DELETION", "MISSENSE", "PHASED_MISSENSE", "PHASED_INFRAME_INSERTION", "PHASED_INFRAME_DELETION",
  "SYNONYMOUS", "PHASED_SYNONYMOUS", "INTRONIC", "FIVE_PRIME_UTR", "THREE_PRIME_UTR", "UPSTREAM_GENE",
  "NON_CODING_TRANSCRIPT", "OTHER"
)
stopifnot(all(EFFECT_NAMES %in% ORANGE_EFFECT_ORDER))
# PAVE effects (joined with &) -> ORANGE effects, each once, in ORANGE's order.
map_effects <- \(x) map_chr(str_split(x, "&"), \(e) {
  str_c(intersect(ORANGE_EFFECT_ORDER, coalesce(unname(EFFECT_NAMES[e]), "OTHER")), collapse = ";")
})
# Fields of an ORANGE 5.0.1 PurpleVariant, PurpleTranscriptImpact and
# PurpleDriver (orange-datamodel). A JSON record with other fields stops the
# run, so no field is dropped unseen.
VARIANT_FIELDS <- c("type", "gene", "chromosome", "position", "ref", "alt", "driverLikelihood", "worstCodingEffect",
                    "canonicalImpact", "otherImpacts", "hotspot", "tumorDepth", "rnaDepth", "adjustedCopyNumber",
                    "adjustedVAF", "minorAlleleCopyNumber", "variantCopyNumber", "biallelic", "biallelicProbability",
                    "genotypeStatus", "repeatCount", "subclonalLikelihood", "somaticLikelihood", "localPhaseSets",
                    "clinvarPathogenicity", "gnomadFrequency", "plotFilename", "reported")
IMPACT_FIELDS <- c("transcript", "hgvsCodingImpact", "hgvsProteinImpact", "affectedCodon", "affectedExon",
                   "inSpliceRegion", "effects", "codingEffect", "reported")
DRIVER_FIELDS <- c("gene", "transcript", "type", "driverLikelihood", "likelihoodMethod", "reportedStatus",
                   "driverInterpretation", "isCanonical", "category")

samples <- read_tsv(path(db_dir, "samples.tsv"), col_types = cols(.default = "c"), na = character(),
                    show_col_types = FALSE) |>
  mutate(has_normal = normal_id != "", json = path(oa_dir, group_id, "orange", str_c(sample_id, ".orange.json")))
absent <- samples$json[!file_exists(samples$json)]
if (length(absent) > 0) fail("ORANGE JSON not found: ", str_c(absent, collapse = ", "))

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
cat_som <- read_purple("driver.catalog.somatic.tsv")
purity <- read_purple("purity.tsv")
if (nrow(purity) != nrow(samples)) fail("purity.tsv: not one row per sample")

# The driver gene panel PURPLE used: the staged name from PURPLE's command
# (command.sh, -driver_gene_panel) and its source from the task's staging
# link (command.run, ln -s SOURCE NAME), the same in every group.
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

# ---- PURPLE somatic VCF ---------------------------------------------------

# The VCF body as text columns, header lines skipped.
read_vcf <- function(file) {
  if (!file_exists(file)) fail("PURPLE file not found: ", file)
  n_skip <- sum(str_starts(read_lines(file, n_max = 20000), "##"))
  read_tsv(file, skip = n_skip, col_types = cols(.default = "c"), na = character(), quote = "", comment = "",
           show_col_types = FALSE, progress = FALSE) |>
    rename(CHROM = `#CHROM`)
}
info_get <- \(info, key) str_match(info, str_glue("(?:^|;){key}=([^;]*)"))[, 2]
info_flag <- \(info, key) str_detect(info, str_glue("(?:^|;){key}(?:;|$)"))
fmt_get <- \(format, value, key) map2_chr(str_split(format, ":"), str_split(value, ":"), \(k, v) {
  i <- match(key, k)
  if (is.na(i) || i > length(v)) NA_character_ else v[i]
})

# Per sample: the number of PASS records, and every record with the REPORTED
# flag with its tumor (and, for the genotype ORANGE reports, normal) column.
vcf_parts <- samples |>
  pmap(\(group_id, sample_id, normal_id, has_normal, ...) {
    vcf <- read_vcf(path(oa_dir, group_id, "purple", str_c(sample_id, ".purple.somatic.vcf.gz")))
    if (!sample_id %in% names(vcf) || (has_normal && !normal_id %in% names(vcf))) {
      fail(sample_id, ": somatic VCF has no column for the tumor or its normal")
    }
    other_chrom <- setdiff(vcf$CHROM, CHROMOSOMES)
    if (length(other_chrom) > 0) fail(sample_id, ": somatic VCF records on ", str_c(other_chrom, collapse = ", "), " (not handled)")
    vcf$tumor <- vcf[[sample_id]]
    vcf$normal <- if (has_normal) vcf[[normal_id]] else NA_character_
    reported <- vcf |>
      filter(info_flag(INFO, "REPORTED")) |>
      select(CHROM, POS, REF, ALT, QUAL, FILTER, INFO, FORMAT, tumor, normal) |>
      mutate(group_id = group_id, sample_id = sample_id, has_normal = has_normal, .before = 1)
    list(counts = tibble(sample_id, pass_variants = sum(vcf$FILTER == "PASS")), reported = reported)
  })
vcf_counts <- map(vcf_parts, "counts") |> list_rbind()
vcf_rep <- map(vcf_parts, "reported") |> list_rbind()
rm(vcf_parts)
if (any(vcf_rep$FILTER != "PASS")) fail("REPORTED on a record with FILTER other than PASS (PURPLE sets it on PASS records only)")
if (any(str_detect(vcf_rep$ALT, ","))) fail("REPORTED record with more than one ALT allele (not handled)")
if (any(str_detect(vcf_rep$INFO, "(?:^|;)NT[=;]|(?:^|;)NT$"))) fail("REPORTED record with INFO NT (ORANGE's NTFilter; not handled)")

# The values ORANGE derives from each record (SmallVariantFactory,
# VariantContextDecorator, PurpleVariantFactory).
impact_str <- info_get(vcf_rep$INFO, "IMPACT")
if (anyNA(impact_str) || any(str_count(impact_str, ",") != 9)) fail("REPORTED record without a 10-field IMPACT")
impact <- str_split_fixed(impact_str, ",", 10)
tumor_ad <- str_split(fmt_get(vcf_rep$FORMAT, vcf_rep$tumor, "AD"), ",") |> map(as.integer)
tumor_dp <- as.integer(fmt_get(vcf_rep$FORMAT, vcf_rep$tumor, "DP"))
normal_gt <- fmt_get(vcf_rep$FORMAT, vcf_rep$normal, "GT")
pave_ti <- info_get(vcf_rep$INFO, "PAVE_TI")
reportable_tr <- info_get(vcf_rep$INFO, "REPORTABLE_TRANSCRIPTS")
# PAVE_TI items: GeneId|GeneName|Transcript|Effects|SpliceRegion|HGVS.c|
# HGVS.p|RefSeqId|Exon|Codon. ORANGE takes exon and codon from the first item
# of the canonical transcript, else 0.
exon_codon <- map2(pave_ti, impact[, 2], \(ti, tr) {
  if (is.na(ti)) return(c(0L, 0L))
  hit <- detect(str_split(str_split_1(ti, ","), "\\|"), \(it) length(it) >= 3 && it[3] == tr)
  if (is.null(hit) || length(hit) < 10) c(0L, 0L) else as.integer(hit[9:10])
})
# OtherReportableEffects: items separated by --, fields by | (GeneName|
# Transcript|HGVS.c|HGVS.p|Effects|CodingEffect, or without GeneName); ORANGE
# keeps those whose transcript is in REPORTABLE_TRANSCRIPTS.
other_impacts <- map2_chr(impact[, 8], reportable_tr, \(other, reportable) {
  if (other == "") return(NA_character_)
  reportable <- if (is.na(reportable)) character() else str_split_1(reportable, "\\|")
  items <- str_split(str_split_1(other, "--"), "\\|") |> keep(\(it) length(it) >= 5)
  items <- map(items, \(it) if (length(it) == 6) it[-1] else it) |> keep(\(it) it[1] %in% reportable)
  if (length(items) == 0) NA_character_ else str_c(map_chr(items, \(it) str_c(it[1], it[2], it[3], map_effects(it[4]), sep = "|")), collapse = ";")
})
vcf_exp <- vcf_rep |>
  transmute(
    group_id, sample_id, has_normal, chromosome = CHROM, position = as.integer(POS), ref = REF, alt = ALT,
    exp_type = case_when(nchar(REF) != nchar(ALT) ~ "INDEL", nchar(REF) == 1 ~ "SNP", .default = "MNP"),
    exp_gene = impact[, 1], exp_transcript = impact[, 2], exp_effects = map_effects(impact[, 3]),
    exp_coding_effect = impact[, 4], exp_splice_region = impact[, 5] == "true", exp_hgvs_coding = impact[, 6],
    exp_hgvs_protein = impact[, 7], exp_other_impacts = other_impacts, exp_worst = impact[, 9],
    exp_exon = map_int(exon_codon, 1), exp_codon = map_int(exon_codon, 2),
    exp_hotspot = case_when(info_flag(INFO, "HOTSPOT") ~ "HOTSPOT", info_flag(INFO, "NEAR_HOTSPOT") ~ "NEAR_HOTSPOT",
                            .default = "NON_HOTSPOT"),
    exp_alt_reads = map_int(tumor_ad, \(x) if (length(x) > 1) x[2] else NA_integer_),
    exp_total_reads = pmax(coalesce(tumor_dp, 0L), map_int(tumor_ad, sum)),
    exp_cn = coalesce(as.numeric(info_get(INFO, "PURPLE_CN")), 0),
    exp_vaf = coalesce(as.numeric(info_get(INFO, "PURPLE_AF")), 0),
    exp_macn = coalesce(as.numeric(info_get(INFO, "PURPLE_MACN")), 0),
    exp_vcn = coalesce(as.numeric(info_get(INFO, "PURPLE_VCN")), 0),
    exp_biallelic = info_flag(INFO, "BIALLELIC"),
    exp_biallelic_prob = coalesce(as.numeric(info_get(INFO, "BIALLELIC_PROB")), if_else(exp_biallelic, 1, 0)),
    # GenotypeStatus of the normal's GT; UNKNOWN without a normal.
    exp_genotype = case_when(
      !has_normal ~ "UNKNOWN",
      str_detect(normal_gt, "^0[/|]0$") ~ "HOM_REF",
      str_detect(normal_gt, "^(0[/|]1|1[/|]0)$") ~ "HET",
      str_detect(normal_gt, "^1[/|]1$") ~ "HOM_ALT",
      .default = "UNKNOWN"
    ),
    exp_repeat_count = coalesce(as.integer(info_get(INFO, "REP_C")), 0L),
    exp_subclonal = coalesce(as.numeric(info_get(INFO, "SUBCL")), 0),
    exp_somatic_lh = coalesce(info_get(INFO, "SOM_LH"), "UNKNOWN"),
    lps = info_get(INFO, "LPS"),
    # Added columns, as the VCF has them.
    vcf_TIER = info_get(INFO, "TIER"), vcf_QUAL = as.numeric(QUAL), vcf_tumor_AF = as.numeric(fmt_get(FORMAT, tumor, "AF")),
    vcf_MAPPABILITY = as.numeric(info_get(INFO, "MAPPABILITY")), vcf_GND_FREQ = as.numeric(info_get(INFO, "GND_FREQ")),
    vcf_PON_COUNT = as.integer(info_get(INFO, "PON_COUNT")), vcf_CLNSIG = info_get(INFO, "CLNSIG"), vcf_LPS = lps,
    vcf_KT = info_get(INFO, "KT")
  )
rm(vcf_rep)
vcf_key <- c("sample_id", "chromosome", "position", "ref", "alt")
if (anyDuplicated(vcf_exp[vcf_key])) fail("somatic VCF: two REPORTED records with the same position and alleles")

# localPhaseSets (PurpleVariantFactory.findPhasedVariantIds): the LPS ids the
# variant shares with another variant of ORANGE's list (REPORTED records)
# within 1,000 bases on the same chromosome; null if none.
lps_long <- vcf_exp |>
  filter(!is.na(lps)) |>
  select(all_of(vcf_key), lps) |>
  mutate(id = str_split(lps, ",")) |>
  unnest(id) |>
  select(-lps)
shared <- lps_long |>
  inner_join(lps_long, by = c("sample_id", "chromosome", "id"), suffix = c("", "_o"), relationship = "many-to-many") |>
  filter(abs(position - position_o) <= 1000, !(position == position_o & ref == ref_o & alt == alt_o)) |>
  summarize(exp_lps = str_c(sort(unique(as.integer(id))), collapse = ";"), .by = all_of(vcf_key))
vcf_exp <- vcf_exp |> left_join(shared, by = vcf_key, relationship = "one-to-one")

# driverLikelihood: the first somatic driver catalog row (file order) of type
# MUTATION and the variant's gene that is not NOT_REPORTED; 0 if none.
cat_used <- cat_som |>
  filter(driver == "MUTATION", reportedStatus != "NOT_REPORTED") |>
  slice_head(n = 1, by = c(sample_id, gene)) |>
  transmute(sample_id, exp_gene = gene, catalog_transcript = transcript, catalog_likelihood = as.numeric(driverLikelihood),
            catalog_likelihoodMethod = likelihoodMethod, catalog_reportedStatus = reportedStatus)
cat_rows <- cat_som |> filter(driver == "MUTATION") |> count(sample_id, exp_gene = gene, name = "catalog_rows")
vcf_exp <- vcf_exp |>
  left_join(cat_used, by = c("sample_id", "exp_gene"), relationship = "many-to-one") |>
  left_join(cat_rows, by = c("sample_id", "exp_gene"), relationship = "many-to-one") |>
  mutate(catalog_rows = replace_na(catalog_rows, 0L))

# plotFilename: the first SAGE plot (file name .sage.GENE_chrN_POS_REF_ALT...
# .html.gz) of the variant; null if none.
plots <- samples |>
  select(group_id, sample_id) |>
  pmap(\(group_id, sample_id) {
    d <- path(oa_dir, group_id, "sage", "visualiser")
    tibble(sample_id = sample_id, plot = if (dir_exists(d)) path_file(dir_ls(d, glob = "*.html.gz")) else character())
  }) |>
  list_rbind()

# ---- ORANGE JSON -------------------------------------------------------

variant_row <- function(v) {
  if (!setequal(names(v), VARIANT_FIELDS)) fail("ORANGE somaticVariants: fields not as in ORANGE 5.0.1: ", str_c(names(v), collapse = ", "))
  ci <- v$canonicalImpact
  if (!setequal(names(ci), IMPACT_FIELDS)) fail("ORANGE canonicalImpact: fields not as in ORANGE 5.0.1")
  other <- if (length(v$otherImpacts) == 0) NA_character_ else
    str_c(map_chr(v$otherImpacts, \(o) str_c(o$transcript, nz(o$hgvsCodingImpact, ""), nz(o$hgvsProteinImpact, ""),
                                             join_list(o$effects), sep = "|")), collapse = ";")
  tibble(
    type = v$type, gene = v$gene, chromosome = v$chromosome, position = as.integer(v$position), ref = v$ref, alt = v$alt,
    driverLikelihood = v$driverLikelihood, worstCodingEffect = v$worstCodingEffect,
    canonicalImpact_transcript = ci$transcript, canonicalImpact_hgvsCodingImpact = nz(ci$hgvsCodingImpact),
    canonicalImpact_hgvsProteinImpact = nz(ci$hgvsProteinImpact), canonicalImpact_affectedCodon = as.integer(ci$affectedCodon),
    canonicalImpact_affectedExon = as.integer(ci$affectedExon), canonicalImpact_inSpliceRegion = ci$inSpliceRegion,
    canonicalImpact_effects = join_list(ci$effects), canonicalImpact_codingEffect = ci$codingEffect,
    canonicalImpact_reported = ci$reported, otherImpacts = other, hotspot = v$hotspot,
    tumorDepth_totalReadCount = as.integer(v$tumorDepth$totalReadCount),
    tumorDepth_alleleReadCount = as.integer(v$tumorDepth$alleleReadCount),
    rnaDepth = if (is.null(v$rnaDepth)) NA_character_ else "present",
    adjustedCopyNumber = v$adjustedCopyNumber, adjustedVAF = v$adjustedVAF,
    minorAlleleCopyNumber = v$minorAlleleCopyNumber, variantCopyNumber = v$variantCopyNumber, biallelic = v$biallelic,
    biallelicProbability = v$biallelicProbability, genotypeStatus = v$genotypeStatus, repeatCount = as.integer(v$repeatCount),
    subclonalLikelihood = v$subclonalLikelihood, somaticLikelihood = v$somaticLikelihood,
    localPhaseSets = join_list(v$localPhaseSets),
    clinvarPathogenicity = if (is.null(v$clinvarPathogenicity)) NA_character_ else as.character(v$clinvarPathogenicity),
    gnomadFrequency = nz(v$gnomadFrequency, NA_real_), plotFilename = nz(v$plotFilename, NA_character_),
    reported = v$reported
  )
}
driver_row <- function(d) {
  if (!setequal(names(d), DRIVER_FIELDS)) fail("ORANGE somaticDrivers: fields not as in ORANGE 5.0.1")
  as_tibble(d)
}
js <- samples |>
  pmap(\(group_id, sample_id, json, ...) {
    j <- jsonlite::fromJSON(json, simplifyVector = FALSE)
    if (j$sampleId != sample_id) fail(json, ": sampleId is ", j$sampleId)
    p <- j$purple
    key <- \(df) if (is.null(df) || nrow(df) == 0) NULL else mutate(df, group_id = group_id, sample_id = sample_id, .before = 1)
    ch <- p$characteristics
    list(
      variants = key(map(p$somaticVariants, variant_row) |> list_rbind()),
      drivers = key(map(p$somaticDrivers, driver_row) |> list_rbind()),
      characteristics = tibble(
        sample_id = sample_id, tumorMutationalBurdenPerMb = ch$tumorMutationalBurdenPerMb,
        tumorMutationalBurdenStatus = ch$tumorMutationalBurdenStatus, tumorMutationalLoad = ch$tumorMutationalLoad,
        tumorMutationalLoadStatus = ch$tumorMutationalLoadStatus, microsatelliteIndelsPerMb = ch$microsatelliteIndelsPerMb,
        microsatelliteStatus = ch$microsatelliteStatus
      )
    )
  })
somatic <- map(js, "variants") |> list_rbind()
drivers_all <- map(js, "drivers") |> list_rbind()
characteristics <- map(js, "characteristics") |> list_rbind()
if (is.null(somatic) || is.null(drivers_all)) fail("somaticVariants or somaticDrivers empty in every sample: not handled")

# ---- somaticVariants ------------------------------------------------------

# ORANGE's list: the PASS records with REPORTED (all REPORTED records are
# PASS, checked above) with a tumor allele read count and a read count above 0.
sel_var <- vcf_exp |> filter(!is.na(exp_alt_reads), exp_total_reads > 0)
if (nrow(sel_var) != nrow(vcf_exp)) fail("REPORTED records without tumor read counts (ORANGE drops them): not handled")
if (anyDuplicated(somatic[vcf_key]) || nrow(somatic) != nrow(sel_var) ||
    nrow(anti_join(somatic, sel_var, by = vcf_key)) > 0) {
  fail("somaticVariants are not the PASS records of the somatic VCF with the REPORTED flag")
}
# A JSON plot name must be one of the variant's plots; no name only if it
# has none.
plot_check <- somatic |>
  transmute(sample_id, chromosome, position, ref, alt, plotFilename,
            prefix = str_c(".sage.", gene, "_", chromosome, "_", position, "_", ref, "_", alt)) |>
  left_join(plots, by = "sample_id", relationship = "many-to-many") |>
  summarize(plot_ok = {
    found <- plot[!is.na(plot) & str_detect(plot, fixed(prefix[1]))]
    if (is.na(plotFilename[1])) length(found) == 0 else path_file(plotFilename[1]) %in% found
  }, .by = all_of(vcf_key))
# Phase set ids compared as sets (ORANGE collects them in a hash set).
sort_ids <- \(x) map_chr(x, \(s) if (is.na(s)) NA_character_ else str_c(sort(as.integer(str_split_1(s, ";"))), collapse = ";"))
somatic_j <- somatic |>
  left_join(sel_var |> select(-group_id), by = vcf_key, relationship = "one-to-one") |>
  left_join(plot_check, by = vcf_key, relationship = "one-to-one")
check_all(
  "somaticVariants", nrow(somatic_j),
  type = somatic_j$type == somatic_j$exp_type,
  gene = somatic_j$gene == somatic_j$exp_gene,
  driverLikelihood = same_num(somatic_j$driverLikelihood, coalesce(somatic_j$catalog_likelihood, 0)),
  worstCodingEffect = somatic_j$worstCodingEffect == somatic_j$exp_worst,
  canonicalImpact_transcript = somatic_j$canonicalImpact_transcript == somatic_j$exp_transcript,
  canonicalImpact_hgvsCodingImpact = somatic_j$canonicalImpact_hgvsCodingImpact == somatic_j$exp_hgvs_coding,
  canonicalImpact_hgvsProteinImpact = somatic_j$canonicalImpact_hgvsProteinImpact == somatic_j$exp_hgvs_protein,
  canonicalImpact_affectedCodon = somatic_j$canonicalImpact_affectedCodon == somatic_j$exp_codon,
  canonicalImpact_affectedExon = somatic_j$canonicalImpact_affectedExon == somatic_j$exp_exon,
  canonicalImpact_inSpliceRegion = somatic_j$canonicalImpact_inSpliceRegion == somatic_j$exp_splice_region,
  canonicalImpact_effects = somatic_j$canonicalImpact_effects == somatic_j$exp_effects,
  canonicalImpact_codingEffect = somatic_j$canonicalImpact_codingEffect == somatic_j$exp_coding_effect,
  canonicalImpact_reported = somatic_j$canonicalImpact_reported,
  otherImpacts = same_or_na(somatic_j$otherImpacts, somatic_j$exp_other_impacts),
  hotspot = somatic_j$hotspot == somatic_j$exp_hotspot,
  tumorDepth_totalReadCount = somatic_j$tumorDepth_totalReadCount == somatic_j$exp_total_reads,
  tumorDepth_alleleReadCount = somatic_j$tumorDepth_alleleReadCount == somatic_j$exp_alt_reads,
  rnaDepth = is.na(somatic_j$rnaDepth),
  adjustedCopyNumber = same_num(somatic_j$adjustedCopyNumber, somatic_j$exp_cn),
  adjustedVAF = same_num(somatic_j$adjustedVAF, somatic_j$exp_vaf),
  minorAlleleCopyNumber = same_num(somatic_j$minorAlleleCopyNumber, somatic_j$exp_macn),
  variantCopyNumber = same_num(somatic_j$variantCopyNumber, somatic_j$exp_vcn),
  biallelic = somatic_j$biallelic == somatic_j$exp_biallelic,
  biallelicProbability = same_num(somatic_j$biallelicProbability, somatic_j$exp_biallelic_prob),
  genotypeStatus = somatic_j$genotypeStatus == somatic_j$exp_genotype,
  repeatCount = somatic_j$repeatCount == somatic_j$exp_repeat_count,
  subclonalLikelihood = same_num(somatic_j$subclonalLikelihood, somatic_j$exp_subclonal),
  somaticLikelihood = somatic_j$somaticLikelihood == somatic_j$exp_somatic_lh,
  localPhaseSets = same_or_na(sort_ids(somatic_j$localPhaseSets), somatic_j$exp_lps),
  clinvarPathogenicity = is.na(somatic_j$clinvarPathogenicity),
  gnomadFrequency = is.na(somatic_j$gnomadFrequency),
  plotFilename = somatic_j$plot_ok,
  reported = somatic_j$reported
)
somatic_out <- somatic_j |>
  arrange(sample_id, match(chromosome, CHROMOSOMES), position) |>
  select(group_id, sample_id, gene, type, chromosome, position, ref, alt, driverLikelihood:reported,
         # added from PURPLE
         catalog_transcript, catalog_likelihoodMethod, catalog_reportedStatus, catalog_rows,
         vcf_TIER, vcf_QUAL, vcf_tumor_AF, vcf_MAPPABILITY, vcf_GND_FREQ, vcf_PON_COUNT, vcf_CLNSIG, vcf_LPS, vcf_KT)

# ---- somaticDrivers -------------------------------------------------------

drv_key <- c("sample_id", "gene", "transcript", type = "driver")
sel_drv <- cat_som |> filter(reportedStatus != "NOT_REPORTED")
if (anyDuplicated(sel_drv[c("sample_id", "gene", "transcript", "driver")]) || nrow(drivers_all) != nrow(sel_drv) ||
    nrow(anti_join(drivers_all, sel_drv, by = drv_key)) > 0) {
  fail("somaticDrivers are not the somatic driver catalog rows that are not NOT_REPORTED")
}
mut_j <- drivers_all |>
  filter(type == "MUTATION") |>
  left_join(sel_drv |> rename(cat_likelihood = driverLikelihood, cat_method = likelihoodMethod,
                              cat_status = reportedStatus, cat_canonical = isCanonical, cat_category = category),
            by = c("group_id", drv_key), relationship = "one-to-one")
check_all(
  "somaticDrivers MUTATION", nrow(mut_j),
  driverLikelihood = same_num(mut_j$driverLikelihood, mut_j$cat_likelihood),
  likelihoodMethod = mut_j$likelihoodMethod == mut_j$cat_method,
  reportedStatus = mut_j$reportedStatus == mut_j$cat_status,
  driverInterpretation = mut_j$driverInterpretation == interpret(mut_j$driverLikelihood),
  isCanonical = mut_j$isCanonical == (mut_j$cat_canonical == "true"),
  category = mut_j$category == mut_j$cat_category
)
n_var_gene <- somatic_out |> count(sample_id, gene, name = "somatic_variants")
drivers_out <- mut_j |>
  left_join(n_var_gene, by = c("sample_id", "gene"), relationship = "many-to-one") |>
  transmute(group_id, sample_id, gene, transcript, type, driverLikelihood, likelihoodMethod, reportedStatus,
            driverInterpretation, isCanonical, category,
            # added from the catalog row
            chromosome, chromosomeBand, missense = as.integer(missense), nonsense = as.integer(nonsense),
            splice = as.integer(splice), inframe = as.integer(inframe), frameshift = as.integer(frameshift),
            biallelic = biallelic == "true", minCopyNumber = as.numeric(minCopyNumber),
            maxCopyNumber = as.numeric(maxCopyNumber), somatic_variants = replace_na(somatic_variants, 0L))
not_in_panel <- setdiff(c(somatic_out$gene, drivers_out$gene), panel$gene)
if (length(not_in_panel) > 0) fail("ORANGE genes not in the driver gene panel: ", str_c(not_in_panel, collapse = ", "))

# ---- samples ---------------------------------------------------------------

char_j <- characteristics |>
  left_join(purity |> select(sample_id, tmbPerMb, tmbStatus, tml, tmlStatus, msIndelsPerMb, msStatus),
            by = "sample_id", relationship = "one-to-one")
check_all(
  "characteristics", nrow(char_j),
  tumorMutationalBurdenPerMb = same_num(char_j$tumorMutationalBurdenPerMb, char_j$tmbPerMb),
  tumorMutationalBurdenStatus = char_j$tumorMutationalBurdenStatus == char_j$tmbStatus,
  tumorMutationalLoad = same_num(char_j$tumorMutationalLoad, char_j$tml),
  tumorMutationalLoadStatus = char_j$tumorMutationalLoadStatus == char_j$tmlStatus,
  microsatelliteIndelsPerMb = same_num(char_j$microsatelliteIndelsPerMb, char_j$msIndelsPerMb),
  microsatelliteStatus = char_j$microsatelliteStatus == char_j$msStatus
)
n_by <- \(df, name) count(df, sample_id, name = name)
samples_out <- samples |>
  select(group_id, sample_id, has_normal) |>
  left_join(purity |> transmute(sample_id, purity = as.numeric(purity), ploidy = as.numeric(ploidy)), by = "sample_id") |>
  left_join(characteristics, by = "sample_id") |>
  left_join(vcf_counts, by = "sample_id") |>
  left_join(n_by(somatic_out, "somatic_variants"), by = "sample_id") |>
  left_join(n_by(drivers_out, "mutation_drivers"), by = "sample_id") |>
  left_join(n_by(cat_som |> filter(driver == "MUTATION"), "catalog_mutation_rows"), by = "sample_id") |>
  mutate(across(c(somatic_variants, mutation_drivers, catalog_mutation_rows), \(x) replace_na(x, 0L)))

# ---- about -------------------------------------------------------------------

n_phased <- sum(!is.na(somatic_out$localPhaseSets))
about <- tribble(
  ~item, ~definition, ~records,
  "source", "ORANGE 5.0.1 JSON, OUT_DIR/<group>/orange/<sample>.orange.json, section purple. One row per record, with the fields as ORANGE wrote them (nested fields as prefix_field, lists joined with ;); the columns after them are added by this report from the PURPLE files (see glossary). Source code read at tags orange-v5.0.1 and purple-v4.4.", NA,
  "somatic_variants", "ORANGE purple.somaticVariants: the records of PURPLE's somatic VCF (purple.somatic.vcf.gz) with FILTER PASS and the INFO flag REPORTED, on chr1-22, chrX and chrY, with a tumor read count above 0 (PurpleDataLoader, SmallVariantFactory.passOnlyInstance). Driver gene panel genes only. The run checks that the JSON holds exactly these records and recomputes every field from the VCF record and the catalog.", nrow(somatic_out),
  "PURPLE REPORTED rule", "PURPLE 4.4 (SomaticStream.checkReportability, SomaticVariantDrivers, ReportablePredicate) sets REPORTED on a PASS variant of a panel gene whose panel entry reports somatic variants, if the variant is a hotspot (HOTSPOT flag) and the panel's reportSomaticHotspot is TRUE, or if an effect of its canonical transcript (or of a transcript the panel adds, additionalReportedTranscripts) is of a type the panel reports for the gene: missense and inframe (reportMissense), nonsense, frameshift, start or stop lost (reportNonsense), splice donor or acceptor (reportSplice). A PASS variant with a protein-changing effect in the same local phase set as a REPORTED variant with a phased inframe or phased missense effect is also REPORTED (SomaticStream.checkPhasedReportableVariants).", NA,
  "driverLikelihood", "Of a somatic variant: the driverLikelihood of the first somatic driver catalog row (file order) of type MUTATION and the variant's gene that is not NOT_REPORTED (PurpleInterpreter.buildPurpleVariants); 0 if there is none. It is a value per gene, not per variant: all variants of the gene in the sample have it.", NA,
  "mutation_drivers", "ORANGE purple.somaticDrivers records of type MUTATION: the somatic driver catalog rows of type MUTATION with a reportedStatus other than NOT_REPORTED, one per gene and transcript. The run checks that somaticDrivers holds exactly the catalog rows that are not NOT_REPORTED (all types) and that each MUTATION record has the catalog values. The copy number records (AMP, PARTIAL_AMP, DEL, HET_DEL, LOH) are in orange_cnv_report.xlsx.", nrow(drivers_out),
  "PURPLE mutation catalog rules", "PURPLE 4.4 (SomaticVariantDriverFinder, OncoDrivers, TsgDrivers) makes a MUTATION row per sample and panel gene that has a PASS variant that is a hotspot, has a protein-changing canonical effect or is in a canonical splice region. The row is REPORTED if a variant of the gene is REPORTED. likelihoodMethod and driverLikelihood: SPLICE_REGION, 0, if no variant is a hotspot or has a coding effect on the transcript; HOTSPOT, 1, if one is a hotspot; for a TSG, BIALLELIC, 1, if a protein-changing variant other than a missense SNV is biallelic; for an ONCO gene, INFRAME, 1, for an inframe indel with a repeat count of 7 or less; else DNDS, a probability from Hartwig's dNdS model of the gene and the sample's variant counts. missense, nonsense, splice, inframe, frameshift: the gene's variants by canonical effect.", NA,
  "localPhaseSets", as.character(str_glue("ORANGE lists the local phase set ids (SAGE INFO LPS) a variant shares with another variant of ORANGE's own list within 1,000 bases; empty if none, also when the variant has phase sets shared only with variants ORANGE does not list (vcf_LPS has them all). This run: {n_phased} records.")), n_phased,
  "otherImpacts", "ORANGE lists the effects on other transcripts PAVE reports for the gene (the panel's additionalReportedTranscripts) whose transcript is in INFO REPORTABLE_TRANSCRIPTS, written here as transcript|hgvsCodingImpact|hgvsProteinImpact|effects, joined with ;. ORANGE copies affectedCodon, affectedExon, inSpliceRegion and codingEffect of such an entry from the canonical impact, so they are not shown.", sum(!is.na(somatic_out$otherImpacts)),
  "characteristics", "Sheet samples: the tumor mutational burden and microsatellite fields of ORANGE purple.characteristics, as written; the run checks them against purity.tsv (tmbPerMb, tmbStatus, tml, tmlStatus, msIndelsPerMb, msStatus).", NA,
  "driver_gene_panel", as.character(str_glue("The driver gene panel of this run, as written: {path_file(panel_src)}, {nrow(panel)} genes, one row per gene. PURPLE sets REPORTED and makes MUTATION catalog rows only for these genes (reportMissense, reportNonsense, reportSplice, reportSomaticHotspot, likelihoodType). Source path, read from PURPLE's task script (out/logs/<group>/purple.<group>.command.run, the same in every group): {panel_src}. The run checks that every gene of the two record sheets is in it.")), nrow(panel),
  "not included", "Germline small variants and germline drivers (ORANGE purple.germlineVariants, purple.germlineDrivers; user decision of 2026-12-07: germline reporting needs IRB approval); the JSON's germline lists are not read. Variants with FILTER other than PASS. RNA read counts (no RNA data in this run; rnaDepth is null).", NA,
  "link", "Added columns: from the driver catalog row ORANGE takes driverLikelihood from (catalog_*), and from the variant's VCF record (vcf_*). The Prism SNV report (prism_snv_report.xlsx) marks these variants with driver TRUE.", NA
)

# ---- write ---------------------------------------------------------------

sheets <- list(
  somatic_variants = somatic_out,
  mutation_drivers = drivers_out,
  driver_gene_panel = panel,
  samples = samples_out,
  about = about
)

glossary_text <- c(
  # keys
  group_id = "oncoanalyser group (one tumor, with its normal if any).",
  sample_id = "Tumor sample ID (ORANGE sampleId).",
  # ORANGE somatic variant fields
  gene = "ORANGE: the gene (PAVE IMPACT gene). driver_gene_panel: gene symbol.",
  type = "ORANGE. somatic_variants: SNP, MNP or INDEL (from the REF and ALT lengths). mutation_drivers: driver type, MUTATION.",
  chromosome = "somatic_variants: ORANGE chromosome. mutation_drivers (added): driver catalog chromosome (of the gene's first variant).",
  position = "ORANGE: position (VCF POS).",
  ref = "ORANGE: reference allele.",
  alt = "ORANGE: alternate allele.",
  driverLikelihood = "ORANGE. somatic_variants: the likelihood of the gene's first MUTATION catalog row that is not NOT_REPORTED, else 0 (sheet about). mutation_drivers: driver catalog driverLikelihood.",
  worstCodingEffect = "ORANGE: the most severe coding effect over the gene's transcripts PAVE assessed (IMPACT WorstCodingEffect): NONSENSE_OR_FRAMESHIFT, SPLICE, MISSENSE, SYNONYMOUS, NONE.",
  canonicalImpact_transcript = "ORANGE canonicalImpact.transcript: the canonical Ensembl transcript (IMPACT Transcript).",
  canonicalImpact_hgvsCodingImpact = "ORANGE canonicalImpact.hgvsCodingImpact: HGVS coding change (c.).",
  canonicalImpact_hgvsProteinImpact = "ORANGE canonicalImpact.hgvsProteinImpact: HGVS protein change (p.).",
  canonicalImpact_affectedCodon = "ORANGE canonicalImpact.affectedCodon: codon of the canonical transcript (PAVE_TI), 0 if none.",
  canonicalImpact_affectedExon = "ORANGE canonicalImpact.affectedExon: exon of the canonical transcript (PAVE_TI), 0 if none.",
  canonicalImpact_inSpliceRegion = "ORANGE canonicalImpact.inSpliceRegion: TRUE if in a splice region of the canonical transcript (IMPACT SpliceRegion).",
  canonicalImpact_effects = "ORANGE canonicalImpact.effects: the PAVE effects on the canonical transcript, as ORANGE names them (MISSENSE, STOP_GAINED, FRAMESHIFT, SPLICE_ACCEPTOR, INTRONIC and others), joined with ;. ORANGE holds them as a set: each effect once, in the order of its PurpleVariantEffect enum (STOP_GAINED before FRAMESHIFT), not in PAVE's order.",
  canonicalImpact_codingEffect = "ORANGE canonicalImpact.codingEffect: coding effect on the canonical transcript (IMPACT CanonicalCodingEffect): MISSENSE (missense and inframe), NONSENSE_OR_FRAMESHIFT, SPLICE, SYNONYMOUS, NONE.",
  canonicalImpact_reported = "ORANGE canonicalImpact.reported: the variant's REPORTED flag (always TRUE here).",
  otherImpacts = "ORANGE otherImpacts: effects on other reported transcripts of the gene, as transcript|hgvsCodingImpact|hgvsProteinImpact|effects, joined with ;; effects in ORANGE's order, each once, as in canonicalImpact_effects. Empty: none (sheet about).",
  hotspot = "ORANGE: HOTSPOT (at a position of Hartwig's known hotspot list), NEAR_HOTSPOT (within 5 bases of one) or NON_HOTSPOT (VCF INFO HOTSPOT, NEAR_HOTSPOT).",
  tumorDepth_totalReadCount = "ORANGE tumorDepth.totalReadCount: tumor read depth, the larger of FORMAT DP and the sum of FORMAT AD.",
  tumorDepth_alleleReadCount = "ORANGE tumorDepth.alleleReadCount: tumor reads with the alternate allele (FORMAT AD).",
  rnaDepth = "ORANGE rnaDepth: RNA read counts; empty: no RNA data (null).",
  adjustedCopyNumber = "ORANGE: copy number of the tumor at the variant (PURPLE_CN; can be slightly below 0, a fitted value around 0).",
  adjustedVAF = "ORANGE: PURPLE's estimate of the fraction of the tumor's copies at this position that carry the variant (PURPLE_AF), not capped: above 1 when the reads show more of the variant than tumor cells alone can explain, common at low purity, and very large where the copy number is near or below 0 (formula: SNV_REPORT.md, section 3.7; the Prism SNV report, sheet about).",
  minorAlleleCopyNumber = "ORANGE: minor allele copy number at the variant (PURPLE_MACN).",
  variantCopyNumber = "ORANGE: copies of the variant allele in the tumor (PURPLE_VCN).",
  biallelic = "somatic_variants: ORANGE biallelic, TRUE if PURPLE finds no remaining wild-type copy (INFO BIALLELIC). mutation_drivers (added): driver catalog biallelic, TRUE if any variant of the gene is biallelic.",
  biallelicProbability = "ORANGE: probability that the variant is biallelic (BIALLELIC_PROB).",
  genotypeStatus = "ORANGE: genotype of the matched normal at the variant (HOM_REF: the normal does not carry it); UNKNOWN without a normal.",
  repeatCount = "ORANGE: repeat count of the sequence at the variant (REP_C), 0 if none.",
  subclonalLikelihood = "ORANGE: likelihood that the variant is subclonal (SUBCL), 0 if not written.",
  somaticLikelihood = "ORANGE: PURPLE's somatic likelihood (SOM_LH), HIGH, MEDIUM or LOW, from the variant allele frequency against the copy number, written in tumor-only runs only; UNKNOWN with a normal.",
  localPhaseSets = "ORANGE: local phase set ids shared with another variant of this list within 1,000 bases, joined with ;. Empty: none (sheet about).",
  clinvarPathogenicity = "ORANGE: ClinVar significance, written for germline variants only; empty (null) for somatic variants.",
  gnomadFrequency = "ORANGE: gnomAD frequency, written for germline variants only; empty (null) for somatic variants (vcf_GND_FREQ has the VCF value).",
  plotFilename = "ORANGE: SAGE read plot of the variant (OUT_DIR/<group>/sage/visualiser/), as ORANGE names it.",
  reported = "ORANGE: the variant's REPORTED flag (always TRUE here).",
  # added to somatic variants
  catalog_transcript = "Added: transcript of the catalog row ORANGE takes driverLikelihood from; empty if none.",
  catalog_likelihoodMethod = "Added: likelihoodMethod of that row (DNDS, HOTSPOT, BIALLELIC, INFRAME, SPLICE_REGION).",
  catalog_reportedStatus = "Added: reportedStatus of that row.",
  catalog_rows = "Added: MUTATION rows of the gene in the sample's somatic driver catalog (one per transcript).",
  vcf_TIER = "Added: SAGE tier of the variant (INFO TIER: HOTSPOT, PANEL, HIGH_CONFIDENCE, LOW_CONFIDENCE).",
  vcf_QUAL = "Added: VCF QUAL.",
  vcf_tumor_AF = "Added: tumor variant allele frequency as SAGE wrote it (FORMAT AF).",
  vcf_MAPPABILITY = "Added: mappability of the region (INFO MAPPABILITY).",
  vcf_GND_FREQ = "Added: gnomAD population frequency (INFO GND_FREQ); empty: not in gnomAD.",
  vcf_PON_COUNT = "Added: samples of Hartwig's panel of normals with the variant (INFO PON_COUNT); empty: none.",
  vcf_CLNSIG = "Added: ClinVar significance PAVE wrote (INFO CLNSIG); empty: not in ClinVar.",
  vcf_LPS = "Added: every local phase set id of the variant (INFO LPS), joined with a comma.",
  vcf_KT = "Added: kataegis cluster id (INFO KT); empty: none.",
  # mutation drivers
  transcript = "ORANGE: driver catalog transcript.",
  likelihoodMethod = "ORANGE: driver catalog likelihoodMethod (sheet about).",
  reportedStatus = "ORANGE: driver catalog reportedStatus.",
  driverInterpretation = "ORANGE: HIGH if driverLikelihood is 0.8 or more, MEDIUM if 0.2 or more, else LOW.",
  isCanonical = "ORANGE: TRUE if the transcript is the canonical one.",
  category = "ORANGE: TSG or ONCO (panel likelihoodType).",
  chromosomeBand = "Added: driver catalog chromosomeBand.",
  missense = "Added: driver catalog count of the gene's missense SNVs and MNVs.",
  nonsense = "Added: driver catalog count of nonsense SNVs and MNVs.",
  splice = "Added: driver catalog count of splice donor and acceptor variants.",
  inframe = "Added: driver catalog count of inframe indels.",
  frameshift = "Added: driver catalog count of frameshift indels.",
  minCopyNumber = "Added: driver catalog minCopyNumber (lowest copy number over the transcript).",
  maxCopyNumber = "Added: driver catalog maxCopyNumber.",
  somatic_variants = "Number of ORANGE somatic variant records. samples: of the sample. mutation_drivers: of the gene in the sample.",
  # driver gene panel (DriverGenePanel.38.tsv columns, as written)
  reportMissense = "Panel: report somatic missense and inframe variants (TRUE/FALSE).",
  reportNonsense = "Panel: report somatic nonsense and frameshift variants.",
  reportSplice = "Panel: report somatic splice donor and acceptor variants.",
  reportDeletion = "Panel: PURPLE reports a somatic DEL of the gene.",
  reportHetDeletion = "Panel: PURPLE reports a somatic HET_DEL of the gene.",
  hetDeletionThreshold = "Panel: HET_DEL when minimum copy number / ploidy is below this.",
  reportLoh = "Panel: PURPLE reports a somatic LOH of the gene.",
  reportDisruption = "Panel: LINX reports a disruptive breakend in the gene.",
  reportAmplification = "Panel: PURPLE reports a somatic AMP or PARTIAL_AMP of the gene.",
  amplificationRatio = "Panel: AMP when minimum copy number is above ploidy x this.",
  reportSomaticHotspot = "Panel: report somatic hotspot variants.",
  likelihoodType = "Panel: TSG or ONCO; the category of the gene's catalog rows and the likelihood rules used (sheet about).",
  reportGermlineVariant = "Panel: germline variant reporting mode (panel setting; no germline data in this report).",
  reportGermlineHotspot = "Panel: germline hotspot reporting mode (panel setting).",
  reportGermlineDisruption = "Panel: germline disruption reporting mode (panel setting).",
  reportGermlineDeletion = "Panel: germline deletion reporting mode (panel setting).",
  reportGermlineAmplification = "Panel: germline amplification reporting (panel setting).",
  additionalReportedTranscripts = "Panel: transcripts reported in addition to the canonical one; empty: none.",
  reportPGX = "Panel: report pharmacogenomic results for the gene.",
  reportHighExpression = "Panel: report high expression (RNA).",
  reportNovelSpliceJunction = "Panel: report novel splice junctions (RNA).",
  # samples
  has_normal = "TRUE if the group has a matched normal.",
  purity = "purity.tsv purity.",
  ploidy = "purity.tsv ploidy.",
  tumorMutationalBurdenPerMb = "ORANGE characteristics: somatic variants per megabase (purity.tsv tmbPerMb).",
  tumorMutationalBurdenStatus = "ORANGE characteristics: HIGH or LOW (purity.tsv tmbStatus).",
  tumorMutationalLoad = "ORANGE characteristics: somatic missense variants in the genome (purity.tsv tml).",
  tumorMutationalLoadStatus = "ORANGE characteristics: HIGH or LOW (purity.tsv tmlStatus).",
  microsatelliteIndelsPerMb = "ORANGE characteristics: indels in microsatellite regions per megabase (purity.tsv msIndelsPerMb).",
  microsatelliteStatus = "ORANGE characteristics: MSS or MSI (purity.tsv msStatus).",
  pass_variants = "Records of the somatic VCF with FILTER PASS.",
  mutation_drivers = "Number of ORANGE MUTATION driver records of the sample.",
  catalog_mutation_rows = "MUTATION rows of the somatic driver catalog, REPORTED and NOT_REPORTED, for scale.",
  # about
  item = "Record type or term described on that row.",
  definition = "Definition of the item.",
  records = "Number of rows of that sheet, or of records the item concerns.",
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
undescribed <- setdiff(glossary$columnName, names(glossary_text))
if (length(undescribed) > 0) fail("glossary: no description for ", str_c(undescribed, collapse = ", "))
unused <- setdiff(names(glossary_text), glossary$columnName)
if (length(unused) > 0) fail("glossary: description for no column: ", str_c(unused, collapse = ", "))
if (anyDuplicated(names(glossary_text))) fail("glossary: a column described twice")
sheets$glossary <- glossary |> mutate(description = unname(glossary_text[columnName]))

dir_create(snv_dir)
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
xlsx_file <- path(snv_dir, "orange_snv_report.xlsx")
openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)

print(about |> filter(!is.na(records)) |> select(item, records))
message("-> ", xlsx_file)
