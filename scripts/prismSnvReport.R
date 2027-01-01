# Prism SNV report: the somatic small variants (SNVs, MNVs, indels) that
# change a protein, in every tumor, with PURPLE's driver flag as a column
# instead of a filter. Description: Prism/docs/SNV_REPORT.md.
#
#   Rscript --vanilla Prism/scripts/prismSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
#
# OUT_DIR (oncoanalyser output) defaults to out, DB_DIR to res/prism/db,
# SNV_DIR to res/prism/snv. Reads DB_DIR/samples.tsv; these PURPLE files in
# OUT_DIR/<group>/purple/: somatic.vcf.gz, driver.catalog.somatic.tsv,
# cnv.gene.tsv, purity.tsv; the driver gene panel PURPLE used and the Ensembl
# data cache PAVE used, located from the task scripts in OUT_DIR/logs/<group>/.
# Writes SNV_DIR/prism_snv_report.xlsx (sheets genes, events_hc, samples,
# about, glossary) and SNV_DIR/prism_snv_events.csv (events_hc).
#
# Rows (user decisions 2026-12-07): the PASS records of PURPLE's somatic VCF
# whose effect on the gene's canonical transcript (PAVE IMPACT
# CanonicalCodingEffect) is MISSENSE (missense and inframe),
# NONSENSE_OR_FRAMESHIFT or SPLICE, in genes whose canonical transcript has
# Ensembl biotype protein_coding. No driver gene panel filter: column driver
# is PURPLE's REPORTED flag (exactly the variants ORANGE lists). Tumor-only
# samples are kept and annotated (has_normal, somatic_likelihood). No germline
# variants and no values of the normal sample (user decision 2026-12-07:
# germline reporting needs IRB approval).
#
# Checks against PURPLE 4.4 (source at tag purple-v4.4: SomaticStream,
# SomaticVariantDrivers, SomaticVariantDriverFinder, OncoDrivers, TsgDrivers,
# ReportablePredicate, DriverImpact): the REPORTED flag of every PASS record is
# recomputed from the driver gene panel and the VCF, and every MUTATION row of
# the somatic driver catalog from the variants; the run stops on any
# difference.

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
# Numbers written by PURPLE as text; compare with a tolerance for the decimal
# to binary conversion.
same_num <- \(a, b) abs(as.numeric(a) - as.numeric(b)) < 1e-6

CHROMOSOMES <- str_c("chr", c(1:22, "X", "Y"))
XLSX_MAX_ROWS <- 1048575
# CodingEffect.hasProteinImpact: the canonical coding effects of the rows.
PROTEIN_EFFECTS <- c("NONSENSE_OR_FRAMESHIFT", "SPLICE", "MISSENSE")
MAX_INDEL_DRIVER_REPEAT_COUNT <- 7 # PurpleConstants
# CodingEffect.effect: the PAVE effects of each type the panel can report
# (reportMissense, reportNonsense, reportSplice).
EFFECT_TYPE <- c(
  missense_variant = "MISSENSE", inframe_insertion = "MISSENSE", inframe_deletion = "MISSENSE",
  phased_inframe_insertion = "MISSENSE", phased_inframe_deletion = "MISSENSE", phased_missense = "MISSENSE",
  frameshift_variant = "NONSENSE_OR_FRAMESHIFT", stop_gained = "NONSENSE_OR_FRAMESHIFT",
  stop_lost = "NONSENSE_OR_FRAMESHIFT", start_lost = "NONSENSE_OR_FRAMESHIFT",
  splice_acceptor_variant = "SPLICE", splice_donor_variant = "SPLICE"
)
# TRUE where an effect list (PAVE effects joined with &) holds an effect of
# the type.
has_type <- \(effects, type) {
  str_detect(effects, str_glue("(?:^|&)(?:{str_c(names(EFFECT_TYPE)[EFFECT_TYPE == type], collapse = '|')})(?:&|$)"))
}
# SomaticStream.hasPhasedEffect: a substring test on the canonical effects.
PHASED_EFFECT <- "phased_inframe_insertion|phased_inframe_deletion|phased_missense"
# DriverImpact.select: the variant class from the variant type and the
# canonical coding effect.
driver_impact <- \(type, ce) case_when(
  type == "INDEL" & ce == "NONSENSE_OR_FRAMESHIFT" ~ "FRAMESHIFT",
  ce == "NONSENSE_OR_FRAMESHIFT" ~ "NONSENSE",
  type != "INDEL" & ce == "MISSENSE" ~ "MISSENSE",
  ce == "SPLICE" ~ "SPLICE",
  type == "INDEL" & ce == "MISSENSE" ~ "INFRAME",
  .default = "UNKNOWN"
)
CLASSES <- c("MISSENSE", "NONSENSE", "FRAMESHIFT", "INFRAME", "SPLICE")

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
cat_mut <- read_purple("driver.catalog.somatic.tsv") |> filter(driver == "MUTATION")
purity <- read_purple("purity.tsv")
if (nrow(purity) != nrow(samples)) fail("purity.tsv: not one row per sample")
cnv_tx <- read_purple("cnv.gene.tsv") |>
  transmute(sample_id, gene, transcript = transcriptId, is_canonical = isCanonical)
if (!all(cnv_tx$is_canonical %in% c("true", "false"))) fail("cnv.gene.tsv: isCanonical not true or false")

# An input of a task: the staged name from the task's command (command.sh,
# -<arg>) and its source from the task's staging link (command.run, ln -s
# SOURCE NAME). It must be the same in every group.
task_input <- function(task, arg) {
  src <- samples |>
    pmap_chr(\(group_id, ...) {
      logs <- path(oa_dir, "logs", group_id, str_c(task, ".", group_id, ".command.", c("sh", "run")))
      if (!all(file_exists(logs))) fail(task, " task scripts not found: ", str_c(logs, collapse = ", "))
      staged <- read_file(logs[1]) |> str_match(str_glue("(?:^|\\s)-{arg}\\s+(\\S+)")) |> _[, 2]
      if (is.na(staged)) fail(logs[1], ": no -", arg, " argument")
      src <- read_lines(logs[2]) |> str_match(str_glue("^\\s*ln -s (\\S+) {str_escape(staged)}$")) |> _[, 2] |> na.omit()
      if (length(src) != 1) fail(logs[2], ": no single staging link for ", staged)
      src
    }) |>
    unique()
  if (length(src) != 1) fail("groups used different -", arg, " in ", task, ": ", str_c(src, collapse = ", "))
  if (!file_exists(src)) fail(task, " -", arg, " not found: ", src)
  src
}

# ---- driver gene panel ----------------------------------------------------

panel_src <- task_input("purple", "driver_gene_panel")
if (task_input("pave_somatic", "driver_gene_panel") != panel_src) fail("PAVE and PURPLE used different driver gene panels")
panel <- read_tsv(panel_src, col_types = cols(.default = "c"), na = character(), show_col_types = FALSE,
                  progress = FALSE)
if (anyDuplicated(panel$gene)) fail("driver gene panel: a gene is listed twice")
som_flags <- c("reportMissense", "reportNonsense", "reportSplice", "reportSomaticHotspot")
if (!all(unlist(panel[som_flags]) %in% c("TRUE", "FALSE")) || !all(panel$likelihoodType %in% c("ONCO", "TSG"))) {
  fail("driver gene panel: a somatic report flag not TRUE or FALSE, or likelihoodType not ONCO or TSG")
}
# ReportablePredicate: the panel genes that report somatic variants
# (DriverGene.reportSomatic), with their category.
panel_som <- panel |>
  mutate(across(all_of(som_flags), \(x) x == "TRUE")) |>
  filter(reportMissense | reportNonsense | reportSplice | reportSomaticHotspot) |>
  select(gene, category = likelihoodType, all_of(som_flags))

# ---- Ensembl data ---------------------------------------------------------

# The Ensembl data cache PAVE annotated the variants with. A gene's biotype is
# that of its canonical transcript, the transcript of PAVE's IMPACT; its band
# is written with the chromosome in front (1p36.33).
ensembl_dir <- task_input("pave_somatic", "ensembl_data_dir")
read_ens <- \(f, cols) read_csv(path(ensembl_dir, f), col_types = cols(.default = "c"), col_select = all_of(cols),
                                na = character(), show_col_types = FALSE, progress = FALSE)
ens_genes <- read_ens("ensembl_gene_data.csv", c("GeneId", "GeneName", "Chromosome", "GeneStart", "GeneEnd", "KaryotypeBand"))
if (anyDuplicated(ens_genes$GeneId)) fail("Ensembl data: a gene ID listed twice")
ens_trans <- read_ens("ensembl_trans_exon_data.csv", c("GeneId", "CanonicalTranscriptId", "TransId", "TransName", "BioType")) |>
  distinct() |>
  inner_join(ens_genes, by = "GeneId", relationship = "many-to-one") |>
  transmute(transcript = TransName, ens_canonical = CanonicalTranscriptId == TransId, ens_gene = GeneName,
            gene_biotype = BioType, band = str_c(Chromosome, KaryotypeBand), ens_chromosome = str_c("chr", Chromosome),
            gene_start = as.integer(GeneStart), gene_end = as.integer(GeneEnd))
if (anyDuplicated(ens_trans$transcript)) fail("Ensembl data: a transcript name listed twice")

# ---- PURPLE somatic VCF, per tumor ----------------------------------------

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

# PAVE's other reportable effects (IMPACT field 8): items separated by --,
# fields by |: [GeneName|]Transcript|HGVS.c|HGVS.p|Effects|CodingEffect
# (AltTranscriptReportableInfo.parse; an item with fewer fields is skipped).
parse_alt <- function(idx, other) {
  tibble(idx = idx, other = other) |>
    filter(other != "") |>
    mutate(item = str_split(other, "--")) |>
    unnest(item) |>
    mutate(f = str_split(item, "\\|")) |>
    filter(lengths(f) >= 5) |>
    mutate(f = map(f, \(x) if (length(x) == 6) x[-1] else x),
           alt_transcript = map_chr(f, 1), alt_effects = map_chr(f, 4), alt_coding_effect = map_chr(f, 5)) |>
    select(idx, alt_transcript, alt_effects, alt_coding_effect)
}

# One tumor: the PASS records with the values the checks and the report use.
# Returns the protein-changing records (rows of the report, all biotypes),
# the records PURPLE's driver code works on (for the catalog check) and
# counts.
process_sample <- function(group_id, sample_id, has_normal, ...) {
  vcf <- read_vcf(path(oa_dir, group_id, "purple", str_c(sample_id, ".purple.somatic.vcf.gz")))
  if (!sample_id %in% names(vcf)) fail(sample_id, ": somatic VCF has no column for the tumor")
  if (any(vcf$FILTER %in% c("", "."))) fail(sample_id, ": somatic VCF records with FILTER . (PURPLE counts them as PASS; not handled)")
  other_chrom <- setdiff(vcf$CHROM, CHROMOSOMES)
  if (length(other_chrom) > 0) fail(sample_id, ": somatic VCF records on ", str_c(other_chrom, collapse = ", "), " (not handled)")
  if (any(info_flag(vcf$INFO[vcf$FILTER != "PASS"], "REPORTED"))) fail(sample_id, ": REPORTED on a record that is not PASS")
  # PURPLE works on the PASS records in VCF order; skipping the others leaves
  # its phased rule unchanged (it skips them).
  vcf$tumor <- vcf[[sample_id]]
  pass <- vcf |> filter(FILTER == "PASS") |> select(CHROM, POS, REF, ALT, QUAL, INFO, FORMAT, tumor)
  rm(vcf)
  if (any(str_detect(pass$ALT, ","))) fail(sample_id, ": PASS record with more than one ALT allele (not handled)")
  impact_str <- coalesce(info_get(pass$INFO, "IMPACT"), "")
  if (any(impact_str != "" & str_count(impact_str, ",") != 9)) fail(sample_id, ": PASS record with an IMPACT of other than 10 fields")
  imp <- str_split_fixed(impact_str, ",", 10)
  if (!all(imp[, 5] %in% c("true", "false", ""))) fail(sample_id, ": IMPACT CanonicalSpliceRegion not true or false")
  v <- pass |>
    mutate(
      idx = row_number(), chromosome = CHROM, position = as.integer(POS), ref = REF, alt = ALT,
      variant_type = case_when(nchar(REF) != nchar(ALT) ~ "INDEL", nchar(REF) == 1 ~ "SNP", .default = "MNP"),
      gene = imp[, 1], transcript = imp[, 2], effects = imp[, 3], coding_effect = imp[, 4],
      splice_region = imp[, 5] == "true", hgvs_coding = imp[, 6], hgvs_protein = imp[, 7], other_effects = imp[, 8],
      hotspot_flag = info_flag(INFO, "HOTSPOT"), reported_vcf = info_flag(INFO, "REPORTED"),
      biallelic = info_flag(INFO, "BIALLELIC"), repeat_count = coalesce(as.integer(info_get(INFO, "REP_C")), 0L),
      lps = info_get(INFO, "LPS"), protein = coding_effect %in% PROTEIN_EFFECTS
    )
  rm(pass)
  alt <- parse_alt(v$idx, v$other_effects)
  alt_by_var <- alt |>
    summarize(alt_all_effects = str_c(alt_effects, collapse = "&"),
              alt_protein = any(alt_coding_effect %in% PROTEIN_EFFECTS), .by = idx)
  v <- v |>
    left_join(alt_by_var, by = "idx", relationship = "one-to-one") |>
    mutate(alt_protein = replace_na(alt_protein, FALSE))

  # SomaticVariantDrivers.checkSomaticVariant, ReportablePredicate: a PASS
  # record of a panel gene that reports somatic variants is a candidate if it
  # is a hotspot, changes the protein (canonical coding effect) or is in a
  # canonical splice region; a candidate is REPORTED if it is a hotspot and the
  # panel reports somatic hotspots, or if an effect on the canonical or on an
  # other reportable transcript is of a type the panel reports for the gene.
  cand <- v |>
    inner_join(panel_som, by = "gene", relationship = "many-to-one") |>
    mutate(
      all_effects = if_else(is.na(alt_all_effects), effects, str_c(effects, "&", alt_all_effects)),
      candidate = hotspot_flag | protein | splice_region,
      reportable = (hotspot_flag & reportSomaticHotspot) | (reportMissense & has_type(all_effects, "MISSENSE")) |
        (reportNonsense & has_type(all_effects, "NONSENSE_OR_FRAMESHIFT")) | (reportSplice & has_type(all_effects, "SPLICE"))
    ) |>
    filter(candidate)
  reported <- v$idx %in% cand$idx[cand$reportable]
  member <- rep(NA_character_, nrow(v))
  member[cand$idx] <- cand$category

  # SomaticStream.checkPhasedReportableVariants: from each REPORTED record
  # with a phased effect, walk back and forward over the PASS records with a
  # protein-changing canonical effect, skipping REPORTED ones, and set
  # REPORTED on each that shares a local phase set (LPS) id; stop at the first
  # that does not. The record joins the driver list of the record it is phased
  # with.
  lps_ids <- str_split(v$lps, ",")
  eligible <- which(v$protein)
  added <- tibble(idx = integer(), category = character())
  for (i in which(str_detect(v$effects, PHASED_EFFECT) & !is.na(v$lps))) {
    if (!reported[i]) next
    for (js in list(rev(eligible[eligible < i]), eligible[eligible > i])) {
      for (j in js) {
        if (reported[j]) next
        if (is.na(v$lps[j]) || !any(lps_ids[[j]] %in% lps_ids[[i]])) break
        reported[j] <- TRUE
        if (!is.na(member[i])) {
          if (!is.na(member[j]) && member[j] != member[i]) fail(sample_id, ": a phased record joins a second driver category (not handled)")
          added <- add_row(added, idx = j, category = member[i])
          member[j] <- member[i]
        }
      }
    }
  }
  differ <- v |> filter(reported != reported_vcf)
  if (nrow(differ) > 0) {
    fail(sample_id, ": REPORTED differs from PURPLE's rule in ", nrow(differ), " records, first ",
         differ$chromosome[1], ":", differ$position[1], " ", differ$gene[1])
  }

  # The variants of each driver list (SomaticVariantDriverFinder
  # mDriverVariants; a phased record that is also a candidate is in it twice).
  gene_vars <- bind_rows(cand |> select(idx, category), added) |>
    left_join(v |> select(idx, gene, transcript, variant_type, coding_effect, hotspot_flag, biallelic, repeat_count,
                          protein, alt_protein),
              by = "idx", relationship = "many-to-one") |>
    left_join(cand |> select(idx, reportable), by = "idx", relationship = "many-to-one") |>
    mutate(reportable = replace_na(reportable, FALSE), sample_id = sample_id)
  gene_alt <- alt |> filter(idx %in% gene_vars$idx) |> mutate(sample_id = sample_id)

  # The rows of the report: protein-changing records, all biotypes. Values
  # of the tumor sample only.
  rows <- v |>
    filter(protein) |>
    mutate(
      tumor_ad = str_split(fmt_get(FORMAT, tumor, "AD"), ","),
      tumor_alt_reads = map_int(tumor_ad, \(x) if (length(x) > 1) as.integer(x[2]) else NA_integer_),
      tumor_depth = pmax(coalesce(as.integer(fmt_get(FORMAT, tumor, "DP")), 0L),
                         map_int(tumor_ad, \(x) sum(as.integer(x)))),
      tumor_vaf = as.numeric(fmt_get(FORMAT, tumor, "AF")),
      driver = reported_vcf,
      hotspot = case_when(hotspot_flag ~ "HOTSPOT", info_flag(INFO, "NEAR_HOTSPOT") ~ "NEAR_HOTSPOT",
                          .default = "NON_HOTSPOT"),
      clinvar = info_get(INFO, "CLNSIG"),
      purity_adjusted_vaf = as.numeric(info_get(INFO, "PURPLE_AF")),
      copy_number = as.numeric(info_get(INFO, "PURPLE_CN")),
      variant_copy_number = as.numeric(info_get(INFO, "PURPLE_VCN")),
      minor_allele_copy_number = as.numeric(info_get(INFO, "PURPLE_MACN")),
      biallelic_probability = as.numeric(info_get(INFO, "BIALLELIC_PROB")),
      subclonal_likelihood = as.numeric(info_get(INFO, "SUBCL")),
      somatic_likelihood = info_get(INFO, "SOM_LH"),
      gnomad_freq = as.numeric(info_get(INFO, "GND_FREQ")),
      pon_count = as.integer(info_get(INFO, "PON_COUNT")),
      mappability = as.numeric(info_get(INFO, "MAPPABILITY")),
      tier = info_get(INFO, "TIER"),
      qual = as.numeric(QUAL),
      repeat_count = as.integer(info_get(INFO, "REP_C")),
      kataegis = info_get(INFO, "KT"),
      group_id = group_id, sample_id = sample_id, has_normal = has_normal
    ) |>
    select(-c(CHROM, POS, REF, ALT, QUAL, INFO, FORMAT, tumor, tumor_ad))
  counts <- tibble(sample_id = sample_id, pass_variants = nrow(v), reported_variants = sum(v$reported_vcf),
                   phased_reported = nrow(added), protein_changing_variants = nrow(rows))
  list(rows = rows, gene_vars = gene_vars, gene_alt = gene_alt, counts = counts)
}

parts <- samples |> pmap(process_sample)
rows_all <- map(parts, "rows") |> list_rbind()
gene_vars <- map(parts, "gene_vars") |> list_rbind()
gene_alt <- map(parts, "gene_alt") |> list_rbind()
vcf_counts <- map(parts, "counts") |> list_rbind()
rm(parts)

# ---- check: MUTATION rows of PURPLE's somatic driver catalog --------------

# SomaticVariantDriverFinder.findDrivers, per tumor, driver list and gene: a
# row per cnv.gene.tsv transcript of the gene if the gene has one, or if a
# variant has a coding effect on that transcript (hasTranscriptCodingEffect:
# a protein-changing canonical effect, or the coding effect PAVE gives for
# that other transcript).
gene_tx <- cnv_tx |>
  semi_join(panel_som, by = "gene") |>
  add_count(sample_id, gene, name = "gene_rows")
var_tx <- gene_vars |>
  semi_join(panel_som, by = c("gene", "category")) |>
  inner_join(gene_tx, by = c("sample_id", "gene"), suffix = c("", "_row"), relationship = "many-to-many") |>
  left_join(gene_alt |> summarize(alt_tx_protein = any(alt_coding_effect %in% PROTEIN_EFFECTS),
                                  .by = c(sample_id, idx, alt_transcript)),
            by = c("sample_id", "idx", "transcript_row" = "alt_transcript"), relationship = "many-to-one") |>
  mutate(tx_coding = if_else(transcript == transcript_row, protein, replace_na(alt_tx_protein, FALSE)),
         class = driver_impact(variant_type, coding_effect))
expected <- var_tx |>
  summarize(
    include = first(gene_rows) == 1 | any(tx_coding),
    has_coding = any(hotspot_flag) | any(tx_coding),
    reportedStatus = if_else(has_coding & any(reportable), "REPORTED", "NOT_REPORTED"),
    # TsgDrivers, OncoDrivers: the likelihood method, in this order.
    likelihoodMethod = case_when(
      !has_coding ~ "SPLICE_REGION",
      any(hotspot_flag) ~ "HOTSPOT",
      first(category) == "TSG" & any((protein | alt_protein) & biallelic &
                                       !(variant_type != "INDEL" & coding_effect == "MISSENSE")) ~ "BIALLELIC",
      first(category) == "ONCO" & any(variant_type == "INDEL" & coding_effect == "MISSENSE" &
                                        repeat_count <= MAX_INDEL_DRIVER_REPEAT_COUNT) ~ "INFRAME",
      .default = "DNDS"
    ),
    missense = sum(class == "MISSENSE"), nonsense = sum(class == "NONSENSE"), splice = sum(class == "SPLICE"),
    inframe = sum(class == "INFRAME"), frameshift = sum(class == "FRAMESHIFT"),
    biallelic = any(biallelic), isCanonical = first(is_canonical), category = first(category),
    .by = c(sample_id, gene, transcript_row)
  ) |>
  filter(include) |>
  rename(transcript = transcript_row)
cat_key <- c("sample_id", "gene", "transcript")
if (anyDuplicated(cat_mut[cat_key])) fail("somatic driver catalog: a MUTATION row twice")
show_rows <- \(df) df |> head(5) |> select(all_of(cat_key)) |> format_tsv() |> str_trim()
not_made <- anti_join(cat_mut, expected, by = cat_key)
if (nrow(not_made) > 0) fail("catalog MUTATION rows not made by the rules here (", nrow(not_made), "):\n", show_rows(not_made))
extra <- anti_join(expected, cat_mut, by = cat_key)
if (nrow(extra) > 0) fail("MUTATION rows made by the rules here not in the catalog (", nrow(extra), "):\n", show_rows(extra))
cat_j <- cat_mut |>
  left_join(expected, by = cat_key, suffix = c("", "_exp"), relationship = "one-to-one") |>
  mutate(likelihood = as.numeric(driverLikelihood))
checks <- c(
  reportedStatus = all(cat_j$reportedStatus == cat_j$reportedStatus_exp),
  likelihoodMethod = all(cat_j$likelihoodMethod == cat_j$likelihoodMethod_exp),
  driverLikelihood = all(if_else(cat_j$likelihoodMethod == "DNDS", cat_j$likelihood >= 0 & cat_j$likelihood <= 1,
                                 same_num(cat_j$likelihood, if_else(cat_j$likelihoodMethod == "SPLICE_REGION", 0, 1)))),
  missense = all(as.integer(cat_j$missense) == cat_j$missense_exp),
  nonsense = all(as.integer(cat_j$nonsense) == cat_j$nonsense_exp),
  splice = all(as.integer(cat_j$splice) == cat_j$splice_exp),
  inframe = all(as.integer(cat_j$inframe) == cat_j$inframe_exp),
  frameshift = all(as.integer(cat_j$frameshift) == cat_j$frameshift_exp),
  biallelic = all((cat_j$biallelic == "true") == cat_j$biallelic_exp),
  isCanonical = all(cat_j$isCanonical == cat_j$isCanonical_exp),
  category = all(cat_j$category == cat_j$category_exp)
)
checks[is.na(checks)] <- FALSE
if (!all(checks)) fail("catalog MUTATION rows differ from the rules here in: ", str_c(names(checks)[!checks], collapse = ", "))
n_cat_checked <- nrow(cat_j)

# ---- rows: biotype, band, driver likelihood -----------------------------

rows_all <- rows_all |>
  left_join(ens_trans, by = "transcript", relationship = "many-to-one")
bad_tx <- rows_all |> filter(is.na(ens_gene) | !ens_canonical | ens_gene != gene | ens_chromosome != chromosome)
if (nrow(bad_tx) > 0) {
  fail("IMPACT transcript not the canonical transcript of the gene in the Ensembl data (", nrow(bad_tx), "), first ",
       bad_tx$gene[1], " ", bad_tx$transcript[1])
}
rows_all <- rows_all |>
  left_join(cat_mut |> transmute(sample_id, gene, transcript, driver_likelihood = as.numeric(driverLikelihood),
                                 driver_likelihood_method = likelihoodMethod),
            by = cat_key, relationship = "many-to-one") |>
  mutate(in_driver_panel = gene %in% panel$gene, variant_class = driver_impact(variant_type, coding_effect))
if (any(rows_all$variant_class == "UNKNOWN")) fail("a protein-changing record without a variant class")

# ---- sheet events_hc (user decisions 2026-12-07) -------------------------

rows_hc <- rows_all |> filter(gene_biotype == "protein_coding")
events_hc <- rows_hc |>
  arrange(sample_id, match(chromosome, CHROMOSOMES), position, ref, alt) |>
  transmute(
    group_id, sample_id, has_normal, gene, band, chromosome, position, ref, alt, variant_type, variant_class, driver,
    in_driver_panel, driver_likelihood, driver_likelihood_method, coding_effect, effects, hgvs_coding, hgvs_protein,
    transcript, splice_region, other_reportable_effects = na_if(other_effects, ""), hotspot, clinvar, tumor_depth,
    tumor_alt_reads, tumor_vaf, purity_adjusted_vaf, copy_number, variant_copy_number, minor_allele_copy_number,
    biallelic, biallelic_probability, subclonal_likelihood, somatic_likelihood, gnomad_freq, pon_count, mappability,
    tier, qual, local_phase_set = lps, repeat_count, kataegis
  )
if (nrow(events_hc) > XLSX_MAX_ROWS) fail("events_hc has more rows than an Excel sheet holds: ", nrow(events_hc))
if (anyDuplicated(events_hc[c("sample_id", "chromosome", "position", "ref", "alt")])) fail("events_hc: a variant twice in a tumor")
excluded <- rows_all |> filter(gene_biotype != "protein_coding")
excluded_by_biotype <- excluded |> count(gene_biotype, sort = TRUE)
# ORANGE's variants (REPORTED) that are not rows.
n_reported <- sum(vcf_counts$reported_variants)
n_reported_out <- n_reported - sum(events_hc$driver)

# ---- sheet genes: tumors per gene in events_hc ----------------------------

# Position and band of the gene of the rows' canonical transcript.
gene_pos <- rows_hc |> distinct(gene, band, chromosome, gene_start, gene_end)
if (anyDuplicated(gene_pos$gene)) fail("events_hc: a gene name with two positions (not handled)")
gene_tumor <- events_hc |>
  summarize(driver = any(driver), classes = list(unique(variant_class)), n_variants = n(),
            .by = c(gene, sample_id, has_normal))
counts <- gene_tumor |>
  summarize(total_count = n(), driver_count = sum(driver),
            missense_count = sum(map_lgl(classes, \(x) "MISSENSE" %in% x)),
            nonsense_count = sum(map_lgl(classes, \(x) "NONSENSE" %in% x)),
            frameshift_count = sum(map_lgl(classes, \(x) "FRAMESHIFT" %in% x)),
            inframe_count = sum(map_lgl(classes, \(x) "INFRAME" %in% x)),
            splice_count = sum(map_lgl(classes, \(x) "SPLICE" %in% x)),
            variant_count = sum(n_variants), n_with_normal = sum(has_normal), .by = gene)
gene_sheet <- gene_pos |>
  inner_join(counts, by = "gene", relationship = "one-to-one") |>
  mutate(in_driver_panel = gene %in% panel$gene, with_normal = str_c(n_with_normal, "/", total_count)) |>
  arrange(desc(total_count), match(chromosome, CHROMOSOMES), gene_start, gene) |>
  select(gene, band, gene_start, gene_end, in_driver_panel, total_count, driver_count, missense_count, nonsense_count,
         frameshift_count, inframe_count, splice_count, variant_count, with_normal)
if (nrow(gene_sheet) != n_distinct(events_hc$gene)) fail("genes: a gene of events_hc without a position")
bad_band <- setdiff(c(events_hc$band, gene_sheet$band), str_subset(c(events_hc$band, gene_sheet$band),
                                                                   "^([0-9]+|X|Y)[pq][0-9.]+$"))
if (length(bad_band) > 0) fail("Ensembl data: a cytoband not of the form 1p36.33: ", str_c(head(bad_band), collapse = ", "))
# Every count is a number of distinct tumors (variant_count: rows): recount
# from events_hc by another route.
recount <- events_hc |>
  group_by(gene) |>
  summarize(
    total_count = n_distinct(sample_id), driver_count = n_distinct(sample_id[driver]),
    missense_count = n_distinct(sample_id[variant_class == "MISSENSE"]),
    nonsense_count = n_distinct(sample_id[variant_class == "NONSENSE"]),
    frameshift_count = n_distinct(sample_id[variant_class == "FRAMESHIFT"]),
    inframe_count = n_distinct(sample_id[variant_class == "INFRAME"]),
    splice_count = n_distinct(sample_id[variant_class == "SPLICE"]),
    variant_count = n(), with_normal = str_c(n_distinct(sample_id[has_normal]), "/", n_distinct(sample_id)),
    .groups = "drop"
  )
count_cols <- setdiff(names(recount), "gene")
rechecked <- gene_sheet |> inner_join(recount, by = "gene", suffix = c("", "_re"), relationship = "one-to-one")
same_count <- map_lgl(count_cols, \(col) all(rechecked[[col]] == rechecked[[str_c(col, "_re")]]))
if (nrow(rechecked) != nrow(gene_sheet) || nrow(recount) != nrow(gene_sheet) || !all(same_count)) {
  fail("genes: counts differ from a recount in: ", str_c(count_cols[!same_count], collapse = ", "))
}

# ---- sheet samples -------------------------------------------------------

n_by <- \(df, name) count(df, sample_id, name = name)
samples_out <- samples |>
  select(group_id, sample_id, has_normal) |>
  left_join(purity |> transmute(sample_id, purity = as.numeric(purity), ploidy = as.numeric(ploidy),
                                tmb_per_mb = as.numeric(tmbPerMb), tmb_status = tmbStatus, tml = as.numeric(tml),
                                tml_status = tmlStatus, ms_indels_per_mb = as.numeric(msIndelsPerMb),
                                ms_status = msStatus),
            by = "sample_id", relationship = "one-to-one") |>
  left_join(vcf_counts |> select(-phased_reported), by = "sample_id", relationship = "one-to-one") |>
  left_join(n_by(events_hc, "events_hc_rows"), by = "sample_id") |>
  left_join(n_by(filter(events_hc, driver), "driver_rows"), by = "sample_id") |>
  left_join(n_by(cat_mut, "catalog_mutation_rows"), by = "sample_id") |>
  mutate(across(c(events_hc_rows, driver_rows, catalog_mutation_rows), \(x) replace_na(x, 0L))) |>
  relocate(protein_changing_variants, events_hc_rows, .after = pass_variants) |>
  relocate(reported_variants, .after = driver_rows)

# ---- about -------------------------------------------------------------------

n_class <- \(cl) sum(events_hc$variant_class == cl)
excluded_text <- str_c(str_glue("{excluded_by_biotype$gene_biotype} {excluded_by_biotype$n}"), collapse = ", ")
n_phased <- sum(vcf_counts$phased_reported)
paf <- events_hc$purity_adjusted_vaf
n_paf_gt1 <- sum(paf > 1, na.rm = TRUE)
n_paf_gt1_tonly <- sum(paf > 1 & !events_hc$has_normal, na.rm = TRUE)
n_paf_gt15 <- sum(paf > 1.5, na.rm = TRUE)
n_paf_gt10 <- sum(paf > 10, na.rm = TRUE)
n_cn_le0 <- sum(events_hc$copy_number <= 0, na.rm = TRUE)
n_cn_le0_gt10 <- sum(events_hc$copy_number <= 0 & paf > 10, na.rm = TRUE)
about <- tribble(
  ~item, ~definition, ~records,
  "source", "PURPLE 4.4 files of every tumor: the somatic VCF (purple.somatic.vcf.gz: SAGE calls annotated by PAVE and PURPLE), purity.tsv; the somatic driver catalog for driver_likelihood and the check; cnv.gene.tsv for the check. Gene biotypes and bands from the Ensembl data cache PAVE used (ensembl_trans_exon_data.csv, ensembl_gene_data.csv). Source code read at tags purple-v4.4 and orange-v5.0.1. No germline variants and no values of the normal sample (user decision of 2026-12-07: germline reporting needs IRB approval).", NA,
  "events_hc", as.character(str_glue("The main table (user decisions of 2026-12-07): every somatic variant with FILTER PASS whose effect on the canonical transcript of its gene (PAVE IMPACT CanonicalCodingEffect) changes the protein: MISSENSE (missense and inframe), NONSENSE_OR_FRAMESHIFT (nonsense, frameshift, start or stop lost) or SPLICE (splice donor or acceptor), in a gene whose canonical transcript has Ensembl biotype protein_coding. No driver gene panel filter. Variant classes (variant_class): missense {n_class('MISSENSE')}, nonsense {n_class('NONSENSE')}, frameshift {n_class('FRAMESHIFT')}, inframe {n_class('INFRAME')}, splice {n_class('SPLICE')}. Also in prism_snv_events.csv.")), nrow(events_hc),
  "not protein_coding", as.character(str_glue("Protein-changing PASS variants left out because the gene's canonical transcript has another Ensembl biotype (Ensembl can give a splice or coding effect for these): {excluded_text}.")), nrow(excluded),
  "driver", as.character(str_glue("PURPLE's REPORTED flag of the variant: the variants ORANGE lists (orange_snv_report.xlsx, sheet somatic_variants). PURPLE 4.4 (SomaticStream, SomaticVariantDrivers, ReportablePredicate) sets it on a PASS variant of a driver gene panel gene whose panel entry reports somatic variants, if the variant is a hotspot (INFO HOTSPOT) and the panel's reportSomaticHotspot is TRUE, or if an effect on the canonical transcript (or on a transcript the panel adds, additionalReportedTranscripts) is of a type the panel reports for the gene: missense and inframe (reportMissense), nonsense, frameshift, start or stop lost (reportNonsense), splice donor or acceptor (reportSplice). A protein-changing PASS variant in the same local phase set as a REPORTED variant with a phased inframe or phased missense effect is also REPORTED ({n_phased} in this run). REPORTED variants in this run: {n_reported}; not in events_hc: {n_reported_out}.")), sum(events_hc$driver),
  "check", as.character(str_glue("The run recomputes the REPORTED flag of every PASS variant of every tumor by the rule above and the MUTATION rows of PURPLE's somatic driver catalog by PURPLE's rules (SomaticVariantDriverFinder, OncoDrivers, TsgDrivers): which rows exist (sample, gene, transcript), reportedStatus, likelihoodMethod, the variant counts, biallelic, isCanonical, category, and driverLikelihood where the method fixes it (0 for SPLICE_REGION, 1 for HOTSPOT, BIALLELIC, INFRAME). It stops on any difference. Catalog rows checked: {n_cat_checked}.")), n_cat_checked,
  "driver_likelihood", "The driverLikelihood of the somatic driver catalog row of the gene's canonical transcript in the tumor; empty if there is none (a gene outside the driver gene panel, or a panel gene that reports no somatic variants). It is a value per gene and tumor, not per variant. driver_likelihood_method: how PURPLE set it. HOTSPOT, 1: a variant of the gene is a hotspot. BIALLELIC, 1 (TSG genes): a protein-changing variant other than a missense SNV or MNV is biallelic. INFRAME, 1 (ONCO genes): an inframe indel with a repeat count of 7 or less. DNDS: a probability from Hartwig's dNdS model of the gene and the tumor's variant counts. SPLICE_REGION, 0: no variant of the gene changes the protein. A catalog row is REPORTED only if a variant of the gene is REPORTED.", NA,
  "purity_adjusted_vaf", as.character(str_glue("PURPLE's purity-adjusted allele frequency (INFO PURPLE_AF), kept as PURPLE wrote it. PURPLE 4.4 (PurityAdjuster.purityAdjustedVAF, SomaticPurityEnrichment) computes purity_adjusted_vaf = VAF x (purity x CN + N x (1 - purity)) / (purity x max(CN, 0.001)), where VAF is the tumor's observed allele frequency (tumor_alt_reads / tumor_depth), CN is PURPLE's tumor copy number at the variant (copy_number), purity is the tumor's purity (sheet samples) and N is the normal copy number of the chromosome (about 2 on autosomes). It estimates the fraction of the tumor's copies at that position that carry the variant, so the expected range is 0 to 1, but PURPLE does not cap it. Values above 1 mean the reads show more of the variant than tumor cells alone can explain at that purity and copy number. Two things make it large. (1) Low purity: the read signal is divided by the purity, so small differences in VAF or copy number grow. For example, a variant on one of two copies in every cell of the sample, normal cells included (as a germline heterozygous variant is), has VAF 0.5; at purity 0.18 and copy number 2 that gives 0.5 x 2 / 0.36 = 2.8. (2) Copy number near or below 0: the division by max(CN, 0.001) gives values in the tens to thousands; where CN is below 0, PURPLE sets variant_copy_number to 0. This run: {n_paf_gt1} rows above 1 ({n_paf_gt1_tonly} of them in tumors without a matched normal), {n_paf_gt15} above 1.5, {n_paf_gt10} above 10; {n_cn_le0} rows with copy_number at or below 0 ({n_cn_le0_gt10} of them above 10). No row is removed or changed for this.")), n_paf_gt1,
  "genes", "One row per gene with at least one row in events_hc (no tumor-count cutoff), sorted by total_count, high to low, then in genome order. total_count: distinct tumors with a row of the gene in events_hc; driver_count: of these, the tumors with a driver row; missense_count to splice_count: the tumors with a row of that variant_class (a tumor with two classes counts in both, so these need not add up to total_count); variant_count: rows of the gene in events_hc; with_normal: n/m, where n of the m tumors of total_count have a matched normal. Counts are recounted by a second method; the run stops on a difference.", nrow(gene_sheet),
  "tumor-only", as.character(str_glue("Tumors without a matched normal (has_normal FALSE, {sum(!samples$has_normal)} of {nrow(samples)}) are kept. Without a normal, SAGE cannot remove germline variants by the normal's reads; PURPLE then gives each PASS variant a somatic likelihood from its allele frequency against the copy number (somatic_likelihood, HIGH, MEDIUM or LOW; empty with a normal). gnomad_freq (population frequency) and pon_count (Hartwig's panel of normals) help judge such variants. No variant is removed for this.")), sum(!samples$has_normal),
  "not included", "Germline variants (user decision of 2026-12-07; no germline VCF is read). Values of the normal sample (read counts, genotype). Variants with FILTER other than PASS. Variants without a protein-changing canonical effect (synonymous, intronic, UTR, upstream, non-coding), also when an effect on another transcript changes the protein. Variants of genes whose canonical transcript is not protein_coding (row 'not protein_coding').", NA
)

# ---- write ---------------------------------------------------------------------

sheets <- list(
  genes = gene_sheet,
  events_hc = events_hc,
  samples = samples_out,
  about = about
)

glossary_text <- c(
  # genes
  gene = "Gene name (PAVE IMPACT gene).",
  band = "Cytoband of the gene with the chromosome in front (1p36.33), from the Ensembl data PAVE used.",
  gene_start = "Start of the gene (Ensembl GeneStart).",
  gene_end = "End of the gene (Ensembl GeneEnd).",
  in_driver_panel = "TRUE if the gene is in the driver gene panel PURPLE used.",
  total_count = "Tumors with a row of the gene in events_hc.",
  driver_count = "Tumors with a row of the gene in events_hc with driver TRUE.",
  missense_count = "Tumors with a row of the gene with variant_class MISSENSE.",
  nonsense_count = "Tumors with a row of the gene with variant_class NONSENSE.",
  frameshift_count = "Tumors with a row of the gene with variant_class FRAMESHIFT.",
  inframe_count = "Tumors with a row of the gene with variant_class INFRAME.",
  splice_count = "Tumors with a row of the gene with variant_class SPLICE.",
  variant_count = "Rows of the gene in events_hc (variants, over all tumors).",
  with_normal = "n/m: n of the m tumors of total_count have a matched normal.",
  # keys
  group_id = "oncoanalyser group (one tumor, with its normal if any).",
  sample_id = "Tumor sample ID.",
  has_normal = "TRUE if the group has a matched normal.",
  # events_hc
  chromosome = "Chromosome.",
  position = "Position (VCF POS, GRCh38).",
  ref = "Reference allele.",
  alt = "Alternate allele.",
  variant_type = "SNP, MNP or INDEL (from the lengths of ref and alt).",
  variant_class = "PURPLE's class of the variant (DriverImpact) from variant_type and coding_effect: MISSENSE (missense SNV or MNV), NONSENSE (nonsense SNV or MNV, also start or stop lost), FRAMESHIFT (indel), INFRAME (inframe indel), SPLICE.",
  driver = "TRUE if PURPLE flagged the variant REPORTED; ORANGE lists exactly these (sheet about).",
  driver_likelihood = "Driver likelihood of the gene in the tumor from PURPLE's somatic driver catalog (sheet about); empty if the catalog has no row.",
  driver_likelihood_method = "How PURPLE set driver_likelihood: DNDS, HOTSPOT, BIALLELIC, INFRAME, SPLICE_REGION (sheet about).",
  coding_effect = "Effect on the canonical transcript (PAVE IMPACT CanonicalCodingEffect): MISSENSE (missense and inframe), NONSENSE_OR_FRAMESHIFT, SPLICE.",
  effects = "PAVE effects on the canonical transcript, as written, joined with & (for example missense_variant, stop_gained, frameshift_variant, splice_donor_variant, phased_missense).",
  hgvs_coding = "HGVS coding change on the canonical transcript (c.).",
  hgvs_protein = "HGVS protein change on the canonical transcript (p.).",
  transcript = "Canonical Ensembl transcript of the gene (PAVE IMPACT).",
  splice_region = "TRUE if the variant is in a splice region of the canonical transcript.",
  other_reportable_effects = "PAVE effects on transcripts the driver gene panel adds for the gene (additionalReportedTranscripts), as written: items separated by --, fields by | (gene|transcript|HGVS.c|HGVS.p|effects|coding effect); empty: none.",
  hotspot = "HOTSPOT (at a position of Hartwig's known hotspot list), NEAR_HOTSPOT (within 5 bases of one) or NON_HOTSPOT (VCF INFO HOTSPOT, NEAR_HOTSPOT).",
  clinvar = "ClinVar significance PAVE wrote (INFO CLNSIG); empty: not in ClinVar.",
  tumor_depth = "Tumor read depth at the variant: the larger of FORMAT DP and the sum of FORMAT AD (as ORANGE computes it).",
  tumor_alt_reads = "Tumor reads with the alternate allele (FORMAT AD).",
  tumor_vaf = "Tumor variant allele frequency as SAGE wrote it (FORMAT AF).",
  purity_adjusted_vaf = "PURPLE's estimate of the fraction of the tumor's copies at this position that carry the variant: the tumor's observed allele frequency (tumor_alt_reads / tumor_depth) corrected for the normal cells in the sample (purity) and for copy_number (INFO PURPLE_AF, as written, not capped). Expected between 0 and 1. Above 1: the reads show more of the variant than tumor cells alone can explain, common at low purity; values in the tens to thousands come from copy_number near or below 0 (sheet about, purity_adjusted_vaf).",
  copy_number = "PURPLE's tumor copy number at the variant (INFO PURPLE_CN, as written; can be slightly below 0, a fitted value around 0).",
  variant_copy_number = "Copies of the variant allele in the tumor: purity_adjusted_vaf x copy_number, set to 0 where that is below 0 (INFO PURPLE_VCN).",
  minor_allele_copy_number = "Minor allele copy number at the variant (INFO PURPLE_MACN).",
  biallelic = "TRUE if PURPLE finds no remaining wild-type copy (INFO BIALLELIC).",
  biallelic_probability = "Probability that the variant is biallelic (INFO BIALLELIC_PROB).",
  subclonal_likelihood = "Likelihood that the variant is subclonal (INFO SUBCL).",
  somatic_likelihood = "PURPLE's somatic likelihood (INFO SOM_LH: HIGH, MEDIUM, LOW), written for tumors without a normal only; empty with a normal (sheet about, tumor-only).",
  gnomad_freq = "gnomAD population frequency (INFO GND_FREQ); empty: not in gnomAD.",
  pon_count = "Samples of Hartwig's panel of normals with the variant (INFO PON_COUNT); empty: none.",
  mappability = "Mappability of the region (INFO MAPPABILITY).",
  tier = "SAGE tier of the variant (INFO TIER: HOTSPOT, PANEL, HIGH_CONFIDENCE, LOW_CONFIDENCE).",
  qual = "VCF QUAL.",
  local_phase_set = "Local phase set ids of the variant (INFO LPS), joined with a comma: variants with a shared id were seen on the same reads; empty: none.",
  repeat_count = "Repeat count of the sequence at the variant (INFO REP_C); empty: none.",
  kataegis = "Kataegis cluster id (INFO KT); empty: none.",
  # samples
  purity = "purity.tsv purity.",
  ploidy = "purity.tsv ploidy.",
  tmb_per_mb = "Somatic variants per megabase (purity.tsv tmbPerMb).",
  tmb_status = "HIGH or LOW (purity.tsv tmbStatus).",
  tml = "Somatic missense variants in the genome (purity.tsv tml).",
  tml_status = "HIGH or LOW (purity.tsv tmlStatus).",
  ms_indels_per_mb = "Indels in microsatellite regions per megabase (purity.tsv msIndelsPerMb).",
  ms_status = "MSS or MSI (purity.tsv msStatus).",
  pass_variants = "Records of the somatic VCF with FILTER PASS.",
  protein_changing_variants = "PASS records with a protein-changing canonical effect, all gene biotypes.",
  events_hc_rows = "Rows of events_hc of the tumor.",
  driver_rows = "Rows of events_hc of the tumor with driver TRUE.",
  reported_variants = "Records of the somatic VCF with the REPORTED flag (ORANGE's list of the tumor).",
  catalog_mutation_rows = "MUTATION rows of the tumor's somatic driver catalog, REPORTED and NOT_REPORTED.",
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
xlsx_file <- path(snv_dir, "prism_snv_report.xlsx")
openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)
csv_file <- path(snv_dir, "prism_snv_events.csv")
write_csv(events_hc, csv_file, na = "")

print(about |> filter(!is.na(records)) |> select(item, records))
message("-> ", xlsx_file, " and ", csv_file)
