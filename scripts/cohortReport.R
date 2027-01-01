#!/usr/bin/env Rscript
# Prism: cohort report from a finished oncoanalyser run. Called by
# cohortReport.sh; see that script for the usage and the output layout.
#
#   Rscript cohortReport.R --out-dir OUT --res-dir RES [--manifest CSV]
#       [--version STR]
#
# Reads the per-sample result tables under OUT and writes RES/prism_report.xlsx
# plus one CSV per table in RES/data: the genome-wide results of each sample
# (purity, ploidy, mutational burden, microsatellite status, HR status,
# viruses, DPYD status, quality checks), the virus, QC warning, mutational
# signature and HLA tables, and counts over the cohort. It applies no
# significance test and no filter on sample class. Mutations, copy number
# events and structural variants are not in this report (user decision
# 2026-12-11): the SV, CNV and SNV reports hold them (svReport.R,
# prismCnvReport.R, prismSnvReport.R and the ORANGE reports).
#
# Stops if a sample has no Virus Interpreter file, because without it the
# sample would read as one without a virus. It then writes the groups, the
# cause and the steps to fix it as RES/cohort_report.FIX.txt, and no report.

suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
  library(openxlsx)
})

# ---- arguments ---------------------------------------------------------

parse_args <- function(args) {
  opts <- list(
    out_dir = NULL, res_dir = NULL, manifest = NULL, version = "unknown"
  )
  i <- 1
  while (i <= length(args)) {
    key <- args[i] |> str_remove("^--") |> str_replace_all("-", "_")
    if (!key %in% names(opts) || i == length(args)) {
      stop(str_glue("Bad argument: {args[i]}"), call. = FALSE)
    }
    opts[[key]] <- args[i + 1]
    i <- i + 2
  }
  if (is.null(opts$out_dir) || is.null(opts$res_dir)) {
    stop("--out-dir and --res-dir are required", call. = FALSE)
  }
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
out_dir <- path_abs(opts$out_dir)
res_dir <- path_abs(opts$res_dir)
data_dir <- path(res_dir, "data")
dir_create(data_dir)

# ---- helpers -----------------------------------------------------------

log_msg <- function(...) {
  message(format(Sys.time(), "%H:%M:%S"), " ", str_glue(..., .envir = parent.frame()))
}

# Every table is read as text; numeric columns are converted where used.
read_chr <- function(file, ...) {
  read_tsv(
    file, col_types = cols(.default = col_character()), quote = "",
    na = character(), show_col_types = FALSE, lazy = FALSE, ...
  )
}

# Read FILE for each sample (FILE is a column of TBL), skipping samples
# without it, and bind the rows with sample_name in front.
read_per_sample <- function(tbl, file_col, reader = read_chr) {
  tbl |>
    filter(file_exists(.data[[file_col]])) |>
    select(sample_name, file = all_of(file_col)) |>
    pmap(\(sample_name, file) {
      reader(file) |> mutate(sample_name = sample_name, .before = 1)
    }) |>
    list_rbind()
}

first_file <- function(dir, glob) {
  if (!dir_exists(dir)) {
    return(NA_character_)
  }
  found <- dir_ls(dir, glob = glob, type = "file")
  if (length(found) == 0) NA_character_ else as.character(found[1])
}

pct <- function(n, total) {
  if_else(total > 0, round(100 * n / total, 1), NA_real_)
}

collapse_unique <- function(x, sep = ";") {
  x <- sort(unique(x[!is.na(x) & x != ""]))
  if (length(x) == 0) NA_character_ else str_c(x, collapse = sep)
}

# ---- samples -----------------------------------------------------------

group_dirs <- dir_ls(out_dir, type = "directory")
samples <- tibble(group_dir = as.character(group_dirs)) |>
  mutate(
    group = path_file(group_dir),
    purity_file = map_chr(
      group_dir, \(d) first_file(path(d, "purple"), "*.purple.purity.tsv")
    )
  ) |>
  filter(!is.na(purity_file)) |>
  mutate(
    sample_name = purity_file |> path_file() |> str_remove("\\.purple\\.purity\\.tsv$"),
    purple_qc_file = path(group_dir, "purple", str_c(sample_name, ".purple.qc")),
    virus_file = path(group_dir, "virusinterpreter", str_c(sample_name, ".virus.annotated.tsv")),
    chord_file = path(group_dir, "chord", str_c(sample_name, ".chord.prediction.tsv")),
    sigs_file = path(group_dir, "sigs", str_c(sample_name, ".sig.allocation.tsv")),
    lilac_file = path(group_dir, "lilac", str_c(sample_name, ".lilac.tsv")),
    peach_file = map_chr(
      group_dir, \(d) first_file(path(d, "peach"), "*.peach.haplotypes.best.tsv")
    )
  )
if (nrow(samples) == 0) {
  stop(str_glue("No groups with a PURPLE purity file in {out_dir}"), call. = FALSE)
}
log_msg("{nrow(samples)} samples in {out_dir}")

# ---- virus files -------------------------------------------------------

# Every sample needs its Virus Interpreter file (user decision 2026-12-31).
# The file exists, with a header and no rows, for a sample in which no virus
# was found; a missing file means that the result is not known. The error
# message only points to the file that explains it.
fix_file <- path(res_dir, "cohort_report.FIX.txt")

virus_fix_text <- function(no_virus) {
  # This script is in the folder scripts of Prism (getSDIR() of ~/.Rprofile
  # does not exist under Rscript --vanilla).
  prism_dir <- commandArgs(trailingOnly = FALSE) |>
    str_subset("^--file=") |>
    str_remove("^--file=") |>
    path_abs() |>
    path_dir() |>
    path_dir()
  job <- Sys.getenv("SLURM_JOB_ID")
  manifest_arg <- if (is.null(opts$manifest)) "" else str_glue(" -m {path_abs(opts$manifest)}")
  c(
    str_glue("cohortReport stopped on {format(Sys.time(), '%Y-%m-%d %H:%M')}, ",
             "{if (job == '') 'not run as a SLURM job' else str_c('job ', job)}. No report was written."),
    "",
    str_glue("{nrow(no_virus)} of {nrow(samples)} samples have no Virus Interpreter file."),
    "Group, and the file expected:",
    "",
    str_c("  ", no_virus$group, "\n    ", no_virus$virus_file),
    "",
    "Cause: one of two. The pipeline writes this file for every tumor, also",
    "when it finds no virus.",
    "  - The pipeline run did not finish for these groups.",
    "  - The run was made without this step (for example with",
    "    --processes_exclude virusinterpreter) or for a sequencing platform",
    "    other than Illumina, for which the pipeline does not run it.",
    "",
    "To fix:",
    "  1. Resume the pipeline run, with the same samplesheet and the work folder",
    "     of that run (line NXF_WORK= in its log, oncoanalyser.<jobid>.out):",
    str_glue("       cd {path_dir(out_dir)}"),
    str_glue("       sbatch {prism_dir}/runOncoanalyser.sh INPUT.csv WORK_DIR"),
    "  2. When it has finished, check that the files above exist.",
    "  3. Run the post-processing again:",
    str_glue("       sbatch {prism_dir}/postOA.sh{manifest_arg} {out_dir}"),
    "     or only this report:",
    str_glue("       sbatch {prism_dir}/cohortReport.sh{manifest_arg} {out_dir}")
  )
}

no_virus <- samples |> filter(!file_exists(virus_file))
if (nrow(no_virus) > 0) {
  write_lines(virus_fix_text(no_virus), fix_file)
  # Short: R cuts an error message at 1,000 characters.
  stop(
    "cohortReport stopped: ", nrow(no_virus), " of ", nrow(samples),
    " samples have no Virus Interpreter file.\n",
    "No report was written. Which groups and how to fix it:\n  ", fix_file,
    call. = FALSE
  )
}

purity <- read_per_sample(samples, "purity_file")
samples <- samples |>
  left_join(
    purity |> transmute(sample_name, matched_normal = runMode == "TUMOR_GERMLINE"),
    by = "sample_name"
  )

# Manifest: sample_class and any other sample-level column.
manifest_cols <- character()
if (!is.null(opts$manifest)) {
  manifest <- read_csv(
    opts$manifest, col_types = cols(.default = col_character()),
    show_col_types = FALSE
  )
  if (!all(c("sample_id", "sample_class") %in% names(manifest))) {
    stop("The manifest needs the columns sample_id and sample_class", call. = FALSE)
  }
  manifest <- manifest |>
    rename(sample_name = sample_id) |>
    filter(sample_name %in% samples$sample_name)
  missing <- setdiff(samples$sample_name, manifest$sample_name)
  if (length(missing) > 0) {
    stop(
      "Samples not in the manifest: ", str_c(missing, collapse = ", "),
      call. = FALSE
    )
  }
  if (any(duplicated(manifest$sample_name))) {
    stop("The manifest lists a sample more than once", call. = FALSE)
  }
  if (any(is.na(manifest$sample_class) | manifest$sample_class == "")) {
    stop("The manifest has samples without a sample_class", call. = FALSE)
  }
  manifest_cols <- setdiff(names(manifest), c("sample_name", "sample_class"))
  samples <- samples |> left_join(manifest, by = "sample_name")
} else {
  samples <- samples |> mutate(sample_class = "Tumor")
}

sample_key <- samples |> select(sample_name, sample_class, matched_normal)
classes <- sort(unique(samples$sample_class))

add_class <- function(df) {
  df |>
    left_join(sample_key, by = "sample_name") |>
    relocate(sample_class, matched_normal, .after = sample_name)
}

# ---- viruses, signatures, HLA, QC, DPYD --------------------------------

log_msg("per-sample tables")
viruses <- read_per_sample(samples, "virus_file")
if (nrow(viruses) > 0) {
  viruses <- viruses |>
    transmute(
      sample_name, virus = name, interpretation,
      integrations = as.numeric(integrations),
      percent_covered = as.numeric(percentageCovered),
      mean_coverage = as.numeric(meanCoverage),
      expected_clonal_coverage = as.numeric(expectedClonalCoverage),
      qc_status = qcStatus, hmf_driver = reported == "true",
      driver_likelihood = driverLikelihood
    )
} else {
  viruses <- tibble(
    sample_name = character(), virus = character(),
    interpretation = character()
  )
}

signatures <- read_per_sample(samples, "sigs_file")
if (nrow(signatures) > 0) {
  signatures <- signatures |>
    transmute(
      sample_name, signature, allocation = as.numeric(allocation),
      percent = round(100 * as.numeric(percent), 2)
    )
}

hla <- read_per_sample(samples, "lilac_file")
if (nrow(hla) > 0) {
  hla <- hla |>
    transmute(
      sample_name, hla_gene = Genes, allele = Allele,
      ref_fragments = as.numeric(RefTotal),
      tumor_fragments = as.numeric(TumorTotal),
      tumor_copy_number = as.numeric(TumorCopyNumber),
      somatic_missense = as.numeric(SomaticMissense),
      somatic_nonsense_or_frameshift = as.numeric(SomaticNonsenseOrFrameshift),
      somatic_splice = as.numeric(SomaticSplice),
      somatic_inframe_indel = as.numeric(SomaticInframeIndel)
    )
}

qc <- samples |>
  mutate(file = map_chr(
    group_dir, \(d) first_file(path(d, "qsee"), "*.qsee.status.tsv.gz")
  )) |>
  read_per_sample("file")
if (nrow(qc) > 0) {
  qc <- qc |>
    filter(str_detect(QcStatus, "WARN|FAIL")) |>
    transmute(
      sample_name, qc_sample = SampleId, qc_sample_type = SampleType,
      tool = SourceTool, metric = FeatureName,
      value = as.numeric(FeatureValue), qc_status = QcStatus,
      flagged_when = FailCondition
    )
}

purple_qc <- samples |>
  filter(file_exists(purple_qc_file)) |>
  select(sample_name, purple_qc_file) |>
  pmap(\(sample_name, purple_qc_file) {
    read_chr(purple_qc_file, col_names = c("key", "value")) |>
      mutate(sample_name = sample_name)
  }) |>
  list_rbind() |>
  filter(key %in% c("QCStatus", "Contamination", "TincLevel", "LohPercent")) |>
  pivot_wider(names_from = key, values_from = value)

dpyd <- read_per_sample(samples, "peach_file")
if (nrow(dpyd) > 0) {
  dpyd <- dpyd |>
    filter(gene == "DPYD") |>
    summarize(
      dpyd_haplotypes = str_c(haplotype, " x", count, collapse = "; "),
      dpyd_function = collapse_unique(`function`, "; "),
      .by = sample_name
    )
} else {
  dpyd <- tibble(
    sample_name = character(), dpyd_haplotypes = character(),
    dpyd_function = character()
  )
}

chord <- read_per_sample(samples, "chord_file")
if (nrow(chord) > 0) {
  chord <- chord |>
    transmute(sample_name, hr_status, p_hrd = as.numeric(p_hrd))
} else {
  chord <- tibble(sample_name = character(), hr_status = character(), p_hrd = numeric())
}

virus_per_sample <- viruses |>
  summarize(
    viruses = collapse_unique(virus, "; "),
    ebv = any(interpretation == "EBV"),
    .by = sample_name
  )

# ---- samples sheet -----------------------------------------------------

samples_sheet <- samples |>
  select(sample_name, sample_class, matched_normal, group, all_of(manifest_cols)) |>
  left_join(
    purity |> transmute(
      sample_name,
      purity = as.numeric(purity), ploidy = as.numeric(ploidy),
      min_purity = as.numeric(minPurity), max_purity = as.numeric(maxPurity),
      min_ploidy = as.numeric(minPloidy), max_ploidy = as.numeric(maxPloidy),
      purple_fit = status,
      whole_genome_duplication = wholeGenomeDuplication == "true",
      ms_status = msStatus, ms_indels_per_mb = as.numeric(msIndelsPerMb),
      tmb_per_mb = as.numeric(tmbPerMb), tmb_status = tmbStatus,
      tml = as.numeric(tml), tml_status = tmlStatus,
      sv_tmb = as.numeric(svTumorMutationalBurden)
    ),
    by = "sample_name"
  ) |>
  left_join(
    purple_qc |> transmute(
      sample_name, purple_qc = QCStatus,
      contamination = as.numeric(Contamination),
      tumor_in_normal = as.numeric(TincLevel),
      loh_fraction = as.numeric(LohPercent)
    ),
    by = "sample_name"
  ) |>
  left_join(chord, by = "sample_name") |>
  left_join(virus_per_sample, by = "sample_name") |>
  left_join(dpyd, by = "sample_name") |>
  mutate(
    # Every sample has a virus file (checked above): no row means no virus.
    ebv = replace_na(ebv, FALSE),
    dpyd_haplotypes = replace_na(dpyd_haplotypes, "not assessed"),
    dpyd_function = replace_na(dpyd_function, "not assessed")
  )

# ---- cohort summary ----------------------------------------------------

summarize_group <- function(df, group_label) {
  flag <- function(metric, x) {
    tibble(
      metric = metric, n = sum(x, na.rm = TRUE), N = sum(!is.na(x)),
      pct = pct(n, N)
    )
  }
  num <- function(metric, x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) {
      return(tibble(metric = metric, N = 0L))
    }
    tibble(
      metric = metric, N = length(x), median = signif(median(x), 6), min = min(x),
      max = max(x)
    )
  }
  assessed <- df$dpyd_function != "not assessed"
  bind_rows(
    tibble(metric = "samples", n = nrow(df), N = nrow(samples_sheet), pct = pct(n, N)),
    flag("matched normal", df$matched_normal),
    flag("whole genome duplication", df$whole_genome_duplication),
    flag("MSI", df$ms_status == "MSI"),
    flag("TMB high", df$tmb_status == "HIGH"),
    flag("TML high", df$tml_status == "HIGH"),
    flag("HR deficient (CHORD; N = samples with a CHORD result)",
         if_else(is.na(df$hr_status), NA, df$hr_status == "HR_deficient")),
    flag("EBV detected", df$ebv),
    flag("any virus detected", !is.na(df$viruses)),
    flag("DPYD assessed (needs a matched normal)", assessed),
    flag("DPYD normal function (N = assessed)",
         if_else(assessed, df$dpyd_function == "Normal Function", NA)),
    flag("PURPLE QC PASS", df$purple_qc == "PASS"),
    num("purity", df$purity),
    num("ploidy", df$ploidy),
    num("TMB per Mb", df$tmb_per_mb),
    num("MS indels per Mb", df$ms_indels_per_mb),
    num("SV count (PURPLE)", df$sv_tmb)
  ) |>
    mutate(group = group_label, .after = metric)
}

summary_full <- bind_rows(
  summarize_group(samples_sheet, "all samples"),
  map(classes, \(cl) {
    summarize_group(
      samples_sheet |> filter(sample_class == cl),
      str_glue("sample_class: {cl}")
    )
  }),
  summarize_group(samples_sheet |> filter(matched_normal), "matched normal: yes"),
  summarize_group(samples_sheet |> filter(!matched_normal), "matched normal: no")
) |>
  mutate(metric = fct_inorder(metric)) |>
  arrange(metric) |>
  mutate(metric = as.character(metric))

# Wide form for reading: one row per yes/no metric, one column per
# sample class, each cell "n of N (pct%)". summary_full keeps the
# numeric metrics and the matched-normal groups.
cohort_summary <- summary_full |>
  filter(!is.na(n), !str_detect(group, "^matched normal:")) |>
  mutate(
    group = str_remove(group, "^sample_class: "),
    value = if_else(N == 0, "0 of 0", as.character(str_glue("{n} of {N} ({pct}%)")))
  ) |>
  select(metric, group, value) |>
  pivot_wider(names_from = group, values_from = value)

# ---- manifest and glossary ----------------------------------------------

# Text with values from this run filled in.
g <- function(...) as.character(str_glue(..., .envir = parent.frame()))

# manifest: what each sheet holds. One entry per sheet the report can have.
manifest_text <- tribble(
  ~sheet, ~one_row_is, ~contents,
  "manifest", "a sheet",
  g(
    "This sheet: what each sheet holds. Report made by Prism ({opts$version}) ",
    "on {Sys.Date()} from nf-core/oncoanalyser results of {nrow(samples)} ",
    "tumor samples, {sum(samples$matched_normal)} run with a matched normal ",
    "and {sum(!samples$matched_normal)} without. The report gives the ",
    "genome-wide results of each sample, its viruses, quality warnings, ",
    "mutational signatures and HLA alleles, and counts of the sample results ",
    "over the cohort; it applies no significance test and leaves no sample ",
    "out. Mutations, copy number events and structural variants are not in ",
    "this report: they are in the Prism SNV, CNV and SV reports ",
    "(prism_snv_report.xlsx, prism_cnv_report.xlsx and prism_sv_report.xlsx, ",
    "in the folders snv, cnv and sv next to the folder of this workbook). ",
    "The same tables are in data/ as CSV files for use in code; in Excel open ",
    "this workbook, because Excel can change text values to dates or numbers ",
    "when it opens a CSV."
  ),
  "samples", "a tumor sample",
  "The sample's class and whether it has a matched normal, then its genome-wide results: purity and ploidy, whole genome duplication, microsatellite status, mutational burden (with PURPLE's count of structural variants), homologous recombination status, viruses, DPYD status and quality checks.",
  "cohort_summary", "a yes/no measure",
  "How many samples have each sample-level feature (whole genome duplication, MSI, high mutational burden, EBV, DPYD status and others), for all samples and for each sample class. Each cell reads 'n of N (pct%)'.",
  "viruses", "a virus found in a sample",
  "Viral sequence found in the tumor reads: the virus, how much of its genome is covered and how deeply, and the number of integration sites in the human genome.",
  "qc", "a quality warning for a sample",
  "The quality measures that the pipeline's QC tool flags as WARN or FAIL, for the tumor or its normal, with the value and the condition that set the flag. Measures that pass are not listed.",
  "signatures", "a mutational signature in a sample",
  "The number and percent of each sample's somatic variants assigned to each mutational signature. Only samples with a matched normal have this result.",
  "hla", "an HLA allele in a sample",
  "The HLA class I and class II alleles of each sample, with read support, the copy number of the allele in the tumor and the number of somatic variants in it.",
  "summary_full", "a measure in a group of samples",
  "The counts of cohort_summary as numbers, also for the samples with and without a matched normal, and the median, minimum and maximum of the numeric measures (purity, ploidy, TMB per Mb, MS indels per Mb, SV count (PURPLE)).",
  "glossary", "a column",
  "The meaning of every column in every sheet of this workbook. A column that is in more than one sheet is explained once."
)

# glossary: every column, once. Columns named after a sample class or a
# manifest column are listed under a placeholder name.
glossary_text <- tribble(
  ~column, ~description,
  # sample
  "sample_name", "Name of the tumor sample.",
  "sample_class", "Class of the sample, from the sample manifest given to the report (for example Tumor or CellLine). Tumor for every sample when no manifest is given.",
  "matched_normal", "TRUE if the sample was run with a matched normal sample. Without one, somatic calls can include germline variants that the filters did not remove, and DPYD status, HR status and signatures are not available.",
  "group", "Group name of the sample in the pipeline run (the name of its result folder).",
  "purity", "Estimated fraction of tumor cells in the sample (PURPLE).",
  "ploidy", "Estimated average copy number of the tumor genome (PURPLE).",
  "min_purity", "Lowest purity among the fits PURPLE scores as close to the best fit.",
  "max_purity", "Highest purity among the fits PURPLE scores as close to the best fit.",
  "min_ploidy", "Lowest ploidy among the fits PURPLE scores as close to the best fit.",
  "max_ploidy", "Highest ploidy among the fits PURPLE scores as close to the best fit.",
  "purple_fit", "How PURPLE arrived at the purity and ploidy: NORMAL (from copy number), HIGHLY_DIPLOID, SOMATIC (from somatic variant allele frequencies) or NO_TUMOR.",
  "whole_genome_duplication", "TRUE if PURPLE calls a whole genome duplication.",
  "ms_status", "Microsatellite status from PURPLE: MSI (unstable) or MSS (stable).",
  "ms_indels_per_mb", "Number of indels in microsatellite regions per megabase; the measure behind ms_status.",
  "tmb_per_mb", "Tumor mutational burden: somatic variants per megabase (PURPLE).",
  "tmb_status", "HIGH or LOW tumor mutational burden, as called by PURPLE.",
  "tml", "Tumor mutational load: the number of somatic missense variants in the sample (PURPLE).",
  "tml_status", "HIGH or LOW tumor mutational load, as called by PURPLE.",
  "sv_tmb", "Number of structural variants in the sample, as counted by PURPLE.",
  "purple_qc", "PURPLE's quality status for the sample: PASS, or the warnings and failures raised.",
  "contamination", "Estimated fraction of reads from another person in the tumor sample (0 if none found).",
  "tumor_in_normal", "Estimated level of tumor DNA in the matched normal sample.",
  "loh_fraction", "Fraction of the genome with loss of heterozygosity (PURPLE).",
  "hr_status", "Homologous recombination status from CHORD: HR_proficient, HR_deficient or cannot_be_determined. Empty without a matched normal.",
  "p_hrd", "CHORD's probability that the sample is homologous recombination deficient (0 to 1).",
  "viruses", "The viruses found in the sample; details in the viruses sheet.",
  "ebv", "TRUE if Epstein-Barr virus was found in the sample.",
  "dpyd_haplotypes", "DPYD haplotypes of the patient with the number of copies of each (PEACH). 'not assessed' without a matched normal, because the genotype is read from the normal sample.",
  "dpyd_function", "Function of the DPYD haplotypes (for example Normal Function). 'not assessed' without a matched normal.",
  "<manifest column>", "Any other column of the sample manifest, copied as given.",
  # summaries
  "metric", "The measure the row is about. In qc: the name of the quality measure.",
  "all samples", "The count over all samples, as 'n of N (pct%)'.",
  "<sample_class>", "One column per sample class: the count within that class, as 'n of N (pct%)'.",
  "sample_group", "The set of samples the row counts: all samples, one sample class, or the samples with or without a matched normal.",
  "n", "Number of samples with the feature.",
  "N", "Number of samples the feature could be counted in.",
  "pct", "100 x n / N.",
  "median", "Median of a numeric measure over the samples of the group.",
  "min", "Lowest value of a numeric measure over the samples of the group.",
  "max", "Highest value of a numeric measure over the samples of the group.",
  # viruses
  "virus", "Name of the virus reference the reads match.",
  "interpretation", "The pipeline's label for viruses it tracks (for example EBV); null for others.",
  "integrations", "Number of sites where viral sequence is joined to the human genome.",
  "percent_covered", "Percent of the virus genome covered by reads.",
  "mean_coverage", "Mean read depth over the virus genome.",
  "expected_clonal_coverage", "Read depth expected for one copy of the virus in every tumor cell, given the sample's purity and depth.",
  "qc_status", "In viruses: quality status of the virus call. In qc: WARN or FAIL.",
  "hmf_driver", "TRUE if the pipeline reports the virus (column reported of the Virus Interpreter table). Every row of viruses was found by the pipeline; FALSE does not mean that the virus was not found.",
  "driver_likelihood", "The pipeline's estimate that the virus is a driver: HIGH, LOW or UNKNOWN.",
  # qc
  "qc_sample", "The sample the quality measure was taken on: the tumor or its matched normal.",
  "qc_sample_type", "TUMOR or NORMAL.",
  "tool", "The pipeline tool the measure comes from.",
  "value", "Value of the quality measure.",
  "flagged_when", "The condition on the value that sets the flag.",
  # signatures
  "signature", "Name of the mutational signature (Sig1 to Sig30 are the COSMIC version 2 signatures; MISALLOC is the part that fits none).",
  "allocation", "Number of the sample's somatic variants assigned to the signature.",
  "percent", "allocation as a percent of the sample's variants.",
  # hla
  "hla_gene", "MHC_CLASS_1 for the HLA-A, -B and -C alleles; the gene name for class II alleles.",
  "allele", "The HLA allele.",
  "ref_fragments", "Number of read fragments of the reference sample assigned to the allele.",
  "tumor_fragments", "Number of tumor read fragments assigned to the allele.",
  "tumor_copy_number", "Copy number of the allele in the tumor.",
  "somatic_missense", "Number of somatic missense variants in the allele.",
  "somatic_nonsense_or_frameshift", "Number of somatic nonsense or frameshift variants in the allele.",
  "somatic_splice", "Number of somatic splice variants in the allele.",
  "somatic_inframe_indel", "Number of somatic inframe indels in the allele.",
  # manifest and glossary
  "sheet", "Name of the sheet.",
  "one_row_is", "What one row of the sheet stands for.",
  "rows", "Number of rows in the sheet, without the header.",
  "columns", "Number of columns in the sheet.",
  "contents", "What the sheet holds.",
  "column", "Name of the column. Names in angle brackets stand for a set of columns: one per sample class, or one per other column of the sample manifest.",
  "description", "What the column means.",
  "sheets", "The sheets that have the column."
)

# The glossary entry a column of a sheet is listed under.
glossary_key <- function(sheet, column) {
  case_when(
    sheet == "cohort_summary" & !column %in% c("metric", "all samples") ~ "<sample_class>",
    sheet == "samples" & column %in% manifest_cols ~ "<manifest column>",
    .default = column
  )
}

# sheets: every sheet the manifest lists other than itself, by the name
# used in manifest_text. The manifest's own row comes first, because it
# describes the report; the other rows follow the order of the sheets.
make_manifest <- function(sheets) {
  sizes <- tibble(
    sheet = names(sheets),
    rows = map_int(sheets, nrow),
    columns = map_int(sheets, ncol)
  )
  manifest_text |>
    filter(sheet %in% c("manifest", sizes$sheet)) |>
    left_join(sizes, by = "sheet") |>
    mutate(
      rows = if_else(sheet == "manifest", n(), rows),
      columns = if_else(sheet == "manifest", 5L, columns)
    ) |>
    arrange(match(sheet, c("manifest", sizes$sheet))) |>
    select(sheet, one_row_is, rows, columns, contents)
}

make_glossary <- function(sheets) {
  used <- imap(sheets, \(df, name) tibble(sheet = name, column = names(df))) |>
    list_rbind() |>
    mutate(column = glossary_key(sheet, column)) |>
    distinct() |>
    summarize(sheets = str_c(sheet, collapse = ", "), .by = column)
  missing <- setdiff(used$column, glossary_text$column)
  if (length(missing) > 0) {
    warning(
      "Columns without a glossary entry: ", str_c(missing, collapse = ", "),
      call. = FALSE
    )
  }
  used |>
    left_join(glossary_text, by = "column") |>
    mutate(
      description = replace_na(description, "(no definition)"),
      order = match(column, glossary_text$column)
    ) |>
    arrange(order) |>
    select(column, description, sheets)
}

# ---- write -------------------------------------------------------------

log_msg("writing")

# Sheet order: the tables a reader can use directly, the supporting
# tables, the full summary, then the manifest and the glossary.
sheets <- list(
  samples = samples_sheet,
  cohort_summary = cohort_summary,
  viruses = viruses |> add_class(),
  qc = if (nrow(qc) > 0) add_class(qc) else qc,
  signatures = if (nrow(signatures) > 0) add_class(signatures) else signatures,
  hla = if (nrow(hla) > 0) add_class(hla) else hla,
  summary_full = summary_full |> rename(sample_group = group)
)

# The manifest and the glossary cover every sheet, their own included.
manifest_cols_tbl <- tibble(
  sheet = character(), one_row_is = character(), rows = integer(),
  columns = integer(), contents = character()
)
glossary_cols_tbl <- tibble(
  column = character(), description = character(), sheets = character()
)
glossary <- make_glossary(c(
  sheets,
  list(manifest = manifest_cols_tbl, glossary = glossary_cols_tbl)
))
manifest <- make_manifest(c(sheets, list(glossary = glossary)))
sheets <- c(sheets, list(manifest = manifest, glossary = glossary))

iwalk(sheets, \(df, name) {
  write_csv(df, path(data_dir, str_c(name, ".csv")), na = "")
})

header_style <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9")
wrap_style <- createStyle(wrapText = TRUE, valign = "top")
# Column widths of the sheets that hold text.
TEXT_WIDTHS <- list(
  manifest = c(30, 34, 9, 9, 120),
  glossary = c(32, 110, 60)
)
# Limits of the widths set from the content, in characters.
MIN_COL_WIDTH <- 6
MAX_COL_WIDTH <- 50

# Number of characters a value takes in a cell. Numbers are counted with
# 6 significant digits, as a cell of ordinary width shows them.
display_nchar <- function(x) {
  if (is.numeric(x)) {
    x <- signif(x, 6)
  }
  n <- nchar(as.character(x))
  n[is.na(x)] <- 0L
  n
}

# Column widths from the content: the 95th percentile of the cell lengths,
# so that a few long values do not set the width, or the header with room
# for the filter button if that is longer. An xlsx file stores a width as a
# number, so this is an estimate from character counts, not Excel's own
# fit to the font.
auto_widths <- function(df) {
  content <- map_dbl(df, \(x) {
    n <- display_nchar(x)
    n <- n[n > 0]
    if (length(n) == 0) 0 else ceiling(quantile(n, 0.95, names = FALSE)) + 2
  })
  header <- nchar(names(df)) + 4
  pmin(pmax(content, header, MIN_COL_WIDTH), MAX_COL_WIDTH) |> unname()
}

write_workbook <- function(sheets, file) {
  wb <- createWorkbook()
  modifyBaseFont(wb, fontSize = 10, fontName = "Arial")
  iwalk(sheets, \(df, name) {
    addWorksheet(wb, name)
    writeData(wb, name, df, headerStyle = header_style)
    freezePane(wb, name, firstRow = TRUE)
    if (name %in% names(TEXT_WIDTHS)) {
      setColWidths(wb, name, cols = seq_len(ncol(df)), widths = TEXT_WIDTHS[[name]])
      addStyle(
        wb, name, wrap_style, rows = seq_len(nrow(df)) + 1,
        cols = seq_len(ncol(df)), gridExpand = TRUE
      )
    } else {
      if (nrow(df) > 0) {
        addFilter(wb, name, rows = 1, cols = seq_len(ncol(df)))
      }
      setColWidths(wb, name, cols = seq_len(ncol(df)), widths = auto_widths(df))
    }
    log_msg("  {name}: {nrow(df)} rows")
  })
  # Explicit window size, so Excel does not open the workbook full screen.
  wb$workbook$bookViews <- str_c(
    '<bookViews><workbookView xWindow="4000" yWindow="3000" ',
    'windowWidth="32000" windowHeight="20000" firstSheet="0" ',
    'activeTab="0"/></bookViews>'
  )
  saveWorkbook(wb, file, overwrite = TRUE)
}

report <- path(res_dir, "prism_report.xlsx")
write_workbook(sheets, report)
log_msg("Report: {report}")
log_msg("Tables: {data_dir}")
