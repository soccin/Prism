# SV report for people: the PASS somatic SV events of the cohort with
# LINX's genes and fusions, four evidence flags, and a high-confidence
# set (no flag). Reads the SV table that postOA.sh writes
# (sv_cohort_filtered.parquet) and, for the number of groups and normals,
# samples.tsv next to it. Full description, with the LINX rules behind
# each gene column: Prism/docs/SV_REPORT.md.
#
#   Rscript --vanilla Prism/scripts/svReport.R [DB_DIR] [OUT_DIR] [OA_DIR]
#
# DB_DIR defaults to res/prism/db, OUT_DIR to res/prism/sv, OA_DIR (the
# oncoanalyser output, for the Ensembl data cache LINX used, located from
# LINX's task scripts in OA_DIR/logs/<group>/) to out. Writes
#   prism_sv_report.xlsx   sheets: recurrent_gene, hc_fusions, genes,
#                          events_hc, events_all, rule, glossary (every
#                          column of every sheet, once per column name)
#   prism_sv_events.csv    the events_all sheet
#
# User decisions of 2026-12-05: genes lists protein-coding genes only;
# the fusion sheet lists fusions with at least one protein-coding partner,
# with the cytoband of each partner; events_hc lists high-confidence
# events with at least one protein-coding gene in a gene column.
# Protein-coding: the Ensembl biotype of the gene's canonical transcript
# in LINX's Ensembl data cache. events_all keeps every PASS event.
#
# User decisions of 2026-11-23: a LINX fusion with the same gene at both
# ends joins two parts of one gene (treated by the user as a cryptic
# splice product), not two genes, and is left out of the fusion sheet
# and of the fusion counts of genes (kept on the events sheets); the
# genes sheet lists only genes with 2 or more tumors in at least one
# count and has a samples column.
# User decision of 2026-12-09: the fusion sheet (fusions_real until
# 2026-12-07, then putative_fusions, one row per fusion name) is replaced
# by fusion_events: one row per LINX fusion per tumor, with LINX's phased
# value, join_type (what the joined transcript would encode, from LINX's
# coding context of each breakend and phased), the transcripts and exons
# joined, the break positions, and the SV(s) behind it. For a fusion made
# by two SVs, sv_type, tumor_fragments and high_confidence are one value
# per SV joined with ":" (5' SV first) and event_key the two keys joined
# with ";". LINX fusions are predicted from the DNA, with no reading frame
# requirement (Prism/docs/LINX_FUSION_DEFS.md).
# User decision of 2026-12-10: first sheet recurrent_gene, the tumors in
# which each fusion partner gene (any biotype) is in a coding_in_frame
# fusion and in any fusion, each gene counted once per tumor; genes with 2
# or more tumors in at least one count.
# User decisions of 2027-01-01: fusion_events is replaced by hc_fusions, the
# same columns for the fusions of two genes, at least one protein-coding,
# that LINX reports, or that are high confidence (at least one of the
# fusion's SVs is a high-confidence event; this replaces the value per SV)
# and, for a fusion that is not an enhancer fusion, pass the checks LINX
# makes before it reports a fusion, without LINX's condition that a gene is
# on Hartwig's known fusion lists. The events sheets name the fusions on the
# sheet (hc_fusions) and the others with the reasons (not_hc_fusions);
# recurrent_gene and genes count the tumors with an hc_fusions row of the
# gene. Rule: Prism/docs/SV_REPORT.md section 7.
#
# Genes come from LINX only: start_gene/end_gene are LINX svs.tsv
# geneStart/geneEnd (genes whose span contains the breakend, or with a
# transcript LINX kept starting 1 to 10,000 bases after it in the
# direction of transcription); *_disrupted_gene: genes whose canonical
# transcript LINX marks disruptive at that breakend; *_driver_disruption:
# genes LINX reports as driver disruptions at that breakend. Fusions are
# LINX fusion.tsv names, each listed once per event.
#
# Flags (user decisions of 2026-11-23 and 2026-12-30; a flag is evidence,
# not proof):
#   flag_other_patients  the same event in another group: two-breakend
#                        events, both breakends within 50 bases (same
#                        orientations, one SV) in another group's somatic
#                        calls (PURPLE SV VCF records other than INFERRED,
#                        so PASS and PON) or germline calls
#                        (xs_pair_*_groups_w50 > 0); one-breakend events,
#                        the breakend within 50 bases
#                        (start_xs_*_groups_w50 > 0). Empty in a cohort of
#                        one group: there is no other patient, so the flag
#                        is not defined, neither TRUE nor FALSE (user
#                        decision of 2026-12-30)
#   flag_population      a population SV site matching both breakpoints
#                        within 100 bases (gnomAD-SV v4.1, 1000 Genomes,
#                        dbVar nstd166, nstd200; any FILTER; *_bp100_n > 0)
#   flag_linx_artifact   LINX cluster category ARTIFACT
#   flag_region          a breakend in GIAB low mappability, the ENCODE
#                        blacklist, the Hartwig SV blacklist or Hartwig
#                        unmappable regions
# high_confidence: no flag set, among the flags that are defined (three in
# a cohort of one group, else four). No flag tests the patient's own normal: the
# flag for split reads in its BAM (flag_own_normal) and the BAM part of
# flag_other_patients were removed with the BAM recount on 2026-12-30.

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
db_dir <- if (length(args) > 0) args[1] else "res/prism/db"
out_dir <- if (length(args) > 1) args[2] else "res/prism/sv"
oa_dir <- if (length(args) > 2) args[3] else "out"
dir_create(out_dir)

sv <- nanoparquet::read_parquet(path(db_dir, "sv_cohort_filtered.parquet")) |> as_tibble()

# Every SV table column the report reads. A missing one stops the run:
# in the region test a missing column would otherwise count as "not in
# the track" for every event.
both_ends <- \(x) c(str_c("start_", x), str_c("end_", x))
required <- c(
  "group_id", "sample_id", "event_key", "normal_id", "n_breakends", "in_linx", "filter", "linx_type",
  "start_chrom", "start_pos", "start_orient", "end_chrom", "end_pos", "end_orient", "length",
  both_ends(c("linx_bnd_n", "linx_bnd_gene", "gene_role", "linx_bnd_canonical", "linx_bnd_disruptive",
              "linx_bnd_reportedStatus", "linx_bnd_id", "linx_bnd_transcriptId", "linx_bnd_codingType",
              "linx_bnd_biotype", "linx_bnd_regionType")),
  "linx_fusion_name", "linx_fusion_reported", "linx_fusion_phased", "fusion_gene_5p", "fusion_gene_3p",
  "linx_fusion_side", "linx_fusion_fivePrimeBreakendId", "linx_fusion_threePrimeBreakendId",
  "linx_fusion_fusedExonUp", "linx_fusion_fusedExonDown", "linx_fusion_fivePrimeCoords",
  "linx_fusion_threePrimeCoords", "linx_fusion_reportedType", "linx_fusion_reportableReasons",
  "linx_fusion_skippedExonsUp", "linx_fusion_skippedExonsDown", "linx_fusion_chainLinks",
  "linx_fusion_chainTerminated",
  "xs_pair_somatic_groups_w50", "xs_pair_germline_groups_w50", "start_xs_somatic_groups_w50",
  "start_xs_germline_groups_w50", "xs_pair_somatic_group_list_w50", "xs_pair_germline_group_list_w50",
  "gnomad_sv_bp100_n", "kgp_sv_bp100_n", "dbvar_nstd166_bp100_n", "dbvar_nstd200_bp100_n",
  both_ends(str_c("region_", c("giab_lowmappability", "encode_blacklist", "hmf_sv_prep_blacklist", "hmf_unmap"))),
  "linx_geneStart", "linx_geneEnd", "linx_cluster_category", "linx_cluster_resolvedType",
  "linx_cluster_clusterCount", "tumor_VF", "start_info_PURPLE_AF", "end_info_PURPLE_AF"
)
absent <- setdiff(required, names(sv))
if (length(absent) > 0) stop("SV table columns not found: ", str_c(absent, collapse = ", "), call. = FALSE)
if (anyNA(sv$filter)) stop("events without a FILTER value", call. = FALSE)

# The groups of the cohort (samples.tsv has one row per group, also for a
# group without an SV). With one group there is no other patient, and
# flag_other_patients is not defined.
samples <- read_tsv(path(db_dir, "samples.tsv"), col_types = cols(.default = "c"), na = character(),
                    show_col_types = FALSE)
unlisted <- setdiff(sv$group_id, samples$group_id)
if (length(unlisted) > 0) stop("groups not in samples.tsv: ", str_c(unlisted, collapse = ", "), call. = FALSE)
n_groups <- nrow(samples)
n_normals <- sum(samples$normal_id != "")
has_others <- n_groups > 1

pass <- sv |> filter(filter == "PASS")
if (!all(pass$in_linx)) stop("PASS events not in LINX", call. = FALSE)
if (anyDuplicated(pass$event_key)) stop("event_key not unique", call. = FALSE)

pos0 <- \(x) !is.na(x) & x > 0
join_set <- \(x) if (length(x) == 0) NA_character_ else str_c(sort(unique(x)), collapse = ";")
# Unpack the list columns named in TYPES, one row per element. The types are
# stated because a list column that is empty in every event (a cohort with no
# LINX fusion, or no SV in a gene) has none, and the steps after it need one.
unnest_as <- \(df, types) unnest(df, all_of(names(types)), ptype = types)

# ---- Ensembl data LINX used: biotype and cytoband per gene ---------------

# An input of LINX: the staged name from LINX's command (command.sh,
# -<arg>) and its source from the task's staging link (command.run, ln -s
# SOURCE NAME); it must be the same in every group.
linx_input <- function(arg) {
  src <- unique(sv$group_id) |>
    map_chr(\(group_id) {
      logs <- path(oa_dir, "logs", group_id, str_c("linx_somatic.", group_id, ".command.", c("sh", "run")))
      if (!all(file_exists(logs))) stop("LINX task scripts not found: ", str_c(logs, collapse = ", "), call. = FALSE)
      staged <- read_file(logs[1]) |> str_match(str_glue("(?:^|\\s)-{arg}\\s+(\\S+)")) |> _[, 2]
      if (is.na(staged)) stop(logs[1], ": no -", arg, " argument", call. = FALSE)
      src <- read_lines(logs[2]) |> str_match(str_glue("^\\s*ln -s (\\S+) {str_escape(staged)}$")) |> _[, 2] |> na.omit()
      if (length(src) != 1) stop(logs[2], ": no single staging link for ", staged, call. = FALSE)
      src
    }) |>
    unique()
  if (length(src) != 1) stop("groups used different -", arg, ": ", str_c(src, collapse = ", "), call. = FALSE)
  if (!file_exists(src)) stop("-", arg, " not found: ", src, call. = FALSE)
  src
}
ensembl_dir <- linx_input("ensembl_data_dir")
# LINX's known fusion data can name a region instead of a gene as a fusion
# partner (FIVE_PRIME_RANGE or THREE_PRIME_RANGE in column Overrides, for
# example C19MC); such a name is not in the Ensembl data, has no band and is
# not protein-coding.
known_fusions <- read_csv(linx_input("known_fusion_file"), col_types = cols(.default = "c"), na = character(),
                          show_col_types = FALSE, progress = FALSE)
fusion_regions <- c(known_fusions$FiveGene[str_detect(known_fusions$Overrides, "FIVE_PRIME_RANGE")],
                    known_fusions$ThreeGene[str_detect(known_fusions$Overrides, "THREE_PRIME_RANGE")]) |>
  unique()
read_ens <- \(f, cols) read_csv(path(ensembl_dir, f), col_types = cols(.default = "c"), col_select = all_of(cols),
                                na = character(), show_col_types = FALSE, progress = FALSE)
# One row per exon, with its transcript's values.
ens_exons <- read_ens("ensembl_trans_exon_data.csv",
                      c("GeneId", "CanonicalTranscriptId", "Strand", "TransId", "TransName", "BioType", "TransStart",
                        "TransEnd", "ExonStart", "ExonEnd")) |>
  mutate(across(c(Strand, TransStart, TransEnd, ExonStart, ExonEnd), as.integer))
# A gene's biotype is that of its canonical transcript; its band is written
# with the chromosome in front (1p36.33).
ens_genes <- read_ens("ensembl_gene_data.csv", c("GeneId", "GeneName", "Chromosome", "KaryotypeBand")) |>
  left_join(ens_exons |>
              filter(CanonicalTranscriptId == TransId) |>
              distinct(GeneId, biotype = BioType),
            by = "GeneId", relationship = "one-to-one") |>
  transmute(gene = GeneName, biotype, band = str_c(Chromosome, KaryotypeBand))
if (anyDuplicated(ens_genes$gene)) stop("Ensembl data: a gene name used twice", call. = FALSE)
if (anyNA(ens_genes$biotype)) stop("Ensembl data: a gene without a canonical transcript biotype", call. = FALSE)
coding_genes <- ens_genes$gene[ens_genes$biotype == "protein_coding"]
gene_band <- set_names(ens_genes$band, ens_genes$gene)
# Every gene name in a cell of the form "A;B": all protein-coding? any?
split_genes <- \(x) str_split(replace_na(x, ""), ";") |> map(\(g) g[g != ""])
any_coding <- \(x) map_lgl(split_genes(x), \(g) any(g %in% coding_genes))

# ---- genes per breakend (LINX breakend.tsv lists, aligned by position) ---

bnd_long <- map(c("start", "end"), \(s) {
  pass |>
    select(event_key, gene = str_c(s, "_linx_bnd_gene"), role = str_c(s, "_gene_role"),
           canonical = str_c(s, "_linx_bnd_canonical"), disruptive = str_c(s, "_linx_bnd_disruptive"),
           reported = str_c(s, "_linx_bnd_reportedStatus")) |>
    unnest_as(list(gene = character(), role = character(), canonical = logical(), disruptive = logical(),
                   reported = character())) |>
    mutate(side = s)
}) |>
  bind_rows()
# One row per LINX transcript row, none lost or padded, and no missing
# value in the fields the gene columns are made from (a missing value
# would drop the gene without notice).
if (nrow(bnd_long) != sum(pass$start_linx_bnd_n, pass$end_linx_bnd_n, na.rm = TRUE)) {
  stop("LINX breakend lists do not unpack to one row per transcript row", call. = FALSE)
}
if (bnd_long |> select(gene, canonical, disruptive, reported) |> map_lgl(anyNA) |> any()) {
  stop("missing values in the LINX breakend lists (gene, canonical, disruptive or reportedStatus)", call. = FALSE)
}

side_genes <- bnd_long |>
  group_by(event_key, side) |>
  summarize(
    disrupted_gene = join_set(gene[canonical & disruptive]),
    driver_disruption = join_set(gene[reported == "REPORTED"]),
    .groups = "drop"
  ) |>
  # Both sides declared (factor levels, names_expand): the columns of a side
  # exist also when no event has a gene there.
  mutate(side = forcats::fct(side, levels = c("start", "end"))) |>
  pivot_wider(names_from = side, values_from = c(disrupted_gene, driver_disruption), names_glue = "{side}_{.value}",
              names_expand = TRUE)

gene_role <- bnd_long |>
  filter(!is.na(role)) |>
  distinct(gene, role)
if (anyDuplicated(gene_role$gene)) stop("a gene with two driver panel roles", call. = FALSE)

# ---- fusions per event, each once ----------------------------------------

fusion_long <- pass |>
  select(group_id, sample_id, event_key, name = linx_fusion_name, reported = linx_fusion_reported,
         phased = linx_fusion_phased, gene_5p = fusion_gene_5p, gene_3p = fusion_gene_3p) |>
  unnest_as(list(name = character(), reported = logical(), phased = character(), gene_5p = character(),
                 gene_3p = character()))
if (fusion_long |> select(name, reported, gene_5p, gene_3p) |> map_lgl(anyNA) |> any()) {
  stop("fusion without a name, reported value, or 5' or 3' gene", call. = FALSE)
}
# One entry per fusion name and event is kept below; that loses nothing
# only if the entries of one name on one event agree.
n_entries <- \(...) nrow(distinct(fusion_long, ...))
if (n_entries(event_key, name, reported, gene_5p, gene_3p) != n_entries(event_key, name)) {
  stop("entries of one LINX fusion name on one event differ in reported or in the 5' or 3' gene", call. = FALSE)
}
fusion_long <- fusion_long |> distinct(group_id, sample_id, event_key, name, .keep_all = TRUE)

# The events sheets list every LINX fusion of the event (user decision,
# 2026-11-23).
event_fusions <- fusion_long |>
  group_by(event_key) |>
  summarize(fusions = join_set(name), reported_fusions = join_set(name[reported]), .groups = "drop")

# A LINX fusion whose 5' and 3' breakends are in the same gene joins two
# parts of one gene (an intragenic rearrangement; the user treats these
# as cryptic splice products), not two genes (user decision,
# 2026-11-23): it is left out of hc_fusions and of the fusion counts of
# genes (counted in the rule sheet), and kept on the events sheets.
same_gene <- fusion_long |> filter(gene_5p == gene_3p)
fusion_long <- fusion_long |> filter(gene_5p != gene_3p)

# ---- events with flags ---------------------------------------------------

any_of_cols <- \(df, cols) reduce(map(cols, \(c) pos0(df[[c]])), `|`)
in_region <- \(df, s) {
  reduce(map(str_c(s, c("_region_giab_lowmappability", "_region_encode_blacklist",
                         "_region_hmf_sv_prep_blacklist", "_region_hmf_unmap")),
             \(c) coalesce(df[[c]], FALSE)), `|`)
}

# An event was found in another group (a count above 0), was not found
# (counts of 0), or could not be looked for (both counts empty): TRUE,
# FALSE or empty.
in_others <- \(a, b) if_else(is.na(a) & is.na(b), NA, pos0(a) | pos0(b))

events <- pass |>
  mutate(
    has_normal = !is.na(normal_id) & normal_id != "",
    flag_other_patients = if_else(
      n_breakends == 2,
      in_others(xs_pair_somatic_groups_w50, xs_pair_germline_groups_w50),
      in_others(start_xs_somatic_groups_w50, start_xs_germline_groups_w50)
    ),
    flag_population = any_of_cols(pick(everything()), c("gnomad_sv_bp100_n", "kgp_sv_bp100_n",
                                                        "dbvar_nstd166_bp100_n", "dbvar_nstd200_bp100_n")),
    flag_linx_artifact = coalesce(linx_cluster_category == "ARTIFACT", FALSE),
    flag_region = in_region(pick(everything()), "start") | in_region(pick(everything()), "end"),
    other_patients_with_event = map2_chr(xs_pair_somatic_group_list_w50, xs_pair_germline_group_list_w50,
                                         \(a, b) join_set(c(a, b))),
    start_gene = map_chr(linx_geneStart, join_set),
    end_gene = map_chr(linx_geneEnd, join_set)
  ) |>
  # The flags that are set; one that is not defined is not counted.
  mutate(n_flags = coalesce(flag_other_patients, FALSE) + flag_population + flag_linx_artifact + flag_region,
         high_confidence = n_flags == 0) |>
  left_join(side_genes, by = "event_key", relationship = "one-to-one") |>
  left_join(event_fusions, by = "event_key", relationship = "one-to-one") |>
  transmute(
    group_id, sample_id, event_key, sv_type = linx_type,
    start_chrom, start_pos, start_orient, end_chrom, end_pos, end_orient, length,
    start_gene, start_disrupted_gene, start_driver_disruption,
    end_gene, end_disrupted_gene, end_driver_disruption,
    fusions, reported_fusions,
    cluster_type = linx_cluster_resolvedType, cluster_size = linx_cluster_clusterCount,
    tumor_fragments = tumor_VF, start_af = start_info_PURPLE_AF, end_af = end_info_PURPLE_AF,
    has_normal, other_patients_with_event,
    flag_other_patients, flag_population, flag_linx_artifact, flag_region,
    n_flags, high_confidence
  )
stopifnot(nrow(events) == nrow(pass), !anyNA(events$high_confidence))
# Empty for every event of a cohort of one group, and for no other.
if (any(is.na(events$flag_other_patients) == has_others)) {
  stop("flag_other_patients is not empty exactly in a cohort of one group (", n_groups, " groups in samples.tsv)",
       call. = FALSE)
}

# ---- every LINX fusion, one row per fusion per tumor ---------------------

# The SV table lists each fusion on the event of its 5' breakend (side 5p)
# and on the event of its 3' breakend (side 3p): the same event for a
# fusion made by one SV, two events for a fusion made by a chain of SVs.
# A fusion is identified by its tumor and its two LINX breakend IDs.
fusion_entries <- pass |>
  select(group_id, sample_id, event_key, side = linx_fusion_side, name = linx_fusion_name,
         id_5p = linx_fusion_fivePrimeBreakendId, id_3p = linx_fusion_threePrimeBreakendId,
         reported = linx_fusion_reported, phased = linx_fusion_phased,
         fused_exon_5p = linx_fusion_fusedExonUp, fused_exon_3p = linx_fusion_fusedExonDown,
         coords_5p = linx_fusion_fivePrimeCoords, coords_3p = linx_fusion_threePrimeCoords,
         linx_type = linx_fusion_reportedType, linx_reasons = linx_fusion_reportableReasons,
         skipped_5p = linx_fusion_skippedExonsUp, skipped_3p = linx_fusion_skippedExonsDown,
         chain_links = linx_fusion_chainLinks, chain_terminated = linx_fusion_chainTerminated,
         gene_5p = fusion_gene_5p, gene_3p = fusion_gene_3p) |>
  unnest_as(list(side = character(), name = character(), id_5p = integer(), id_3p = integer(), reported = logical(),
                 phased = character(), fused_exon_5p = integer(), fused_exon_3p = integer(),
                 coords_5p = character(), coords_3p = character(), linx_type = character(),
                 linx_reasons = character(), skipped_5p = integer(), skipped_3p = integer(), chain_links = integer(),
                 chain_terminated = logical(), gene_5p = character(), gene_3p = character())) |>
  left_join(events |> select(event_key, sv_type, tumor_fragments, high_confidence, has_normal),
            by = "event_key", relationship = "many-to-one")
fusion_id <- c("group_id", "sample_id", "id_5p", "id_3p")
fusion_linx <- c("name", "reported", "phased", "fused_exon_5p", "fused_exon_3p", "coords_5p", "coords_3p",
                 "linx_type", "linx_reasons", "skipped_5p", "skipped_3p", "chain_links", "chain_terminated",
                 "gene_5p", "gene_3p")
fusion_missing <- fusion_entries |> select(all_of(c(fusion_id, fusion_linx))) |> map_lgl(anyNA)
if (any(fusion_missing)) {
  stop("LINX fusion entries with a missing value in ", str_c(names(which(fusion_missing)), collapse = ", "), call. = FALSE)
}
# Every fusion has exactly one 5p and one 3p entry, both on PASS events (an
# entry whose other side is not PASS would be missing here), and the two
# entries agree on every LINX value.
entries_per_side <- count(fusion_entries, across(all_of(c(fusion_id, "side"))))$n
entries_per_fusion <- count(fusion_entries, across(all_of(fusion_id)))$n
if (!all(fusion_entries$side %in% c("5p", "3p")) || any(entries_per_side != 1) || any(entries_per_fusion != 2)) {
  stop("a LINX fusion without exactly one 5' and one 3' entry on PASS events", call. = FALSE)
}
n_linx_values <- nrow(distinct(fusion_entries, across(all_of(c(fusion_id, fusion_linx)))))
if (n_linx_values != length(entries_per_fusion)) {
  stop("the 5' and 3' entries of a LINX fusion differ in a LINX value", call. = FALSE)
}

# Transcript, its biotype, and coding and region context of each fusion
# breakend: LINX breakend.tsv transcriptId, biotype, codingType and
# regionType of fivePrimeBreakendId / threePrimeBreakendId, from the breakend
# lists of the PASS events (IDs are unique per tumor).
fusion_bnd <- map(c("start", "end"), \(s) {
  pass |>
    select(sample_id, id = str_c(s, "_linx_bnd_id"), transcript = str_c(s, "_linx_bnd_transcriptId"),
           coding = str_c(s, "_linx_bnd_codingType"), biotype = str_c(s, "_linx_bnd_biotype"),
           region = str_c(s, "_linx_bnd_regionType")) |>
    unnest_as(list(id = integer(), transcript = character(), coding = character(), biotype = character(),
                   region = character()))
}) |>
  bind_rows()
if (anyDuplicated(fusion_bnd |> select(sample_id, id))) stop("LINX breakend ID not unique in a tumor", call. = FALSE)
bnd_of <- \(s) fusion_bnd |> rename_with(\(x) str_c(x, "_", s), c(transcript, coding, biotype, region))

# join_type: what the joined transcript would encode, from LINX's coding
# context of each breakend and LINX's phased value (rules: Prism/docs/
# SV_REPORT.md section 5.6; LINX's fusion rules: Prism/docs/
# LINX_FUSION_DEFS.md). Listed in this order.
join_levels <- c("coding_in_frame", "coding_exon_skipping", "coding_out_of_frame", "promoter_swap",
                 "after_5p_stop", "enhancer", "other")
pair_value <- \(one_sv, v5, v3, sep) if_else(one_sv, as.character(v5), str_c(v5, sep, v3))
coords_ok <- \(x) str_detect(x, "^[^:]+:[0-9]+:-?1$")
if (!all(coords_ok(fusion_entries$coords_5p) & coords_ok(fusion_entries$coords_3p))) {
  stop("LINX fusion coordinates not of the form chrom:position:orientation", call. = FALSE)
}

# Both sides declared, as for side_genes: the _5p and _3p columns exist also
# in a cohort with no fusion.
fusion_all <- fusion_entries |>
  mutate(side = forcats::fct(side, levels = c("5p", "3p"))) |>
  pivot_wider(names_from = side, values_from = c(event_key, sv_type, tumor_fragments, high_confidence, has_normal),
              names_glue = "{.value}_{side}", names_expand = TRUE) |>
  left_join(bnd_of("5p"), by = c("sample_id", id_5p = "id"), relationship = "many-to-one") |>
  left_join(bnd_of("3p"), by = c("sample_id", id_3p = "id"), relationship = "many-to-one")
if (anyNA(fusion_all$coding_5p) || anyNA(fusion_all$coding_3p)) {
  stop("LINX fusion breakend ID not in the breakend lists of the PASS events", call. = FALSE)
}
if (any(fusion_all$has_normal_5p != fusion_all$has_normal_3p)) stop("the two SVs of a fusion differ in has_normal", call. = FALSE)

# One row per fusion per tumor: a tumor has each fusion name once.
if (anyDuplicated(fusion_all |> select(sample_id, name))) {
  stop("a tumor with two LINX fusions of one name; the sheet needs a rule for it", call. = FALSE)
}

# ---- hc_fusions: which fusions are on the sheet, and why not --------------

# User decisions of 2027-01-01. A fusion is on the sheet if a and b hold, and
# either r holds or c and d hold:
#   a  two different genes (2026-11-23)
#   b  at least one protein-coding partner (2026-12-05)
#   r  LINX reports it (reported TRUE)
#   c  high confidence: at least one of its SVs is a high-confidence event
#   d  no LINX check fails; not applied to an enhancer fusion, which has no
#      fused transcript
# The LINX checks are those of FusionReportability.determineReportability
# (linx-v2.3.1) with the limits for a fusion that is not a known pair, for
# every gene. LINX's names are kept. Two of its checks need no code: LINX
# leaves fusions that fail NEG_SPLICE_ACC_DISTANCE or INVALID_TRAVERSAL out
# of fusion.tsv (FusionDisruptionAnalyser.persistFusion).
max_pre_gene <- 10000L # FusionConstants.MAX_UPSTREAM_DISTANCE_OTHER
max_chain_links <- 4L # FusionConstants.FUSION_MAX_CHAIN_LINKS
linx_checks <- c("UNPHASED_NOT_KNOWN", "EXON_SKIPPING", "PRE_GENE_DISTANCE", "SGL_NOT_KNOWN", "CHAIN_TERMINATED",
                 "CHAIN_LINKS", "NMD", "NON_DISRUPTIVE_CHAIN")
reason_codes <- c(linx_checks, "NOT_HIGH_CONFIDENCE", "SAME_GENE", "NO_PROTEIN_CODING_GENE")

if (any(str_detect(fusion_all$name, "[=,;]"))) stop("a LINX fusion name with =, comma or ;", call. = FALSE)
unknown_phased <- setdiff(fusion_all$phased, c("INFRAME", "SKIPPED_EXONS", "OUT_OF_FRAME"))
unknown_region <- setdiff(fusion_all$region_3p, c("EXONIC", "INTRONIC", "UPSTREAM", "DOWNSTREAM"))
if (length(unknown_phased) > 0) stop("LINX phased not known: ", str_c(unknown_phased, collapse = ", "), call. = FALSE)
if (length(unknown_region) > 0) {
  stop("LINX regionType of a 3' breakend not known: ", str_c(unknown_region, collapse = ", "), call. = FALSE)
}

ens_tx <- ens_exons |> distinct(transcript_3p = TransName, strand_3p = Strand, tx_start = TransStart, tx_end = TransEnd)
if (anyDuplicated(ens_tx$transcript_3p)) stop("Ensembl data: a transcript name with two positions or strands", call. = FALSE)
chrom_of <- \(x) str_remove(x, ":.*$")
pos_of <- \(x) as.integer(str_extract(x, "(?<=:)[0-9]+(?=:)"))

fusion_checks <- fusion_all |>
  left_join(ens_tx, by = "transcript_3p", relationship = "many-to-one") |>
  mutate(
    # GeneFusion.isEnhancer. PROMISCUOUS_ENHANCER_TARGET is another type: a
    # 3' partner defined by position (C19MC, TERT), made by SpecialFusions.
    enhancer = linx_type %in% c("ENHANCER_KNOWN_PAIR", "ENHANCER_PROMISCUOUS"),
    enhancer_target = linx_type == "PROMISCUOUS_ENHANCER_TARGET",
    pos_5p = pos_of(coords_5p), pos_3p = pos_of(coords_3p),
    # Bases from the 3' break to the start of the 3' transcript: above 0 in
    # front of it (BreakendTransData.getDistanceUpstream).
    dist_3p = if_else(strand_3p == 1L, tx_start - pos_3p, pos_3p - tx_end)
  )
if (any(fusion_checks$enhancer != (fusion_checks$coding_5p == "ENHANCER"))) {
  stop("LINX reportedType and the codingType of the 5' breakend disagree on which fusions are enhancer fusions",
       call. = FALSE)
}
# A 3' partner that is a region and not a gene has no transcript, so its
# distance and biotype cannot be tested. LINX always writes such a fusion as
# OUT_OF_FRAME (SpecialFusions.formEnhancerTargetFusion), so it fails d
# whatever they would be; checked here.
no_tx <- is.na(fusion_checks$dist_3p) | is.na(fusion_checks$biotype_3p)
is_region <- fusion_checks$enhancer_target & fusion_checks$gene_3p %in% fusion_regions
if (any(no_tx & !fusion_checks$enhancer & !is_region)) {
  stop("the 3' transcript of a LINX fusion is not in the Ensembl data, or has no biotype in breakend.tsv", call. = FALSE)
}
if (any(fusion_checks$enhancer_target & fusion_checks$phased != "OUT_OF_FRAME")) {
  stop("a LINX enhancer target fusion that is not OUT_OF_FRAME; the sheet needs a rule for it", call. = FALSE)
}
# The distance is from coordinates, the region type is LINX's. Not for an
# enhancer target, where LINX sets UPSTREAM without looking at the position.
if (any((fusion_checks$dist_3p > 0) != (fusion_checks$region_3p == "UPSTREAM") & !fusion_checks$enhancer_target,
        na.rm = TRUE)) {
  stop("the 3' break of a LINX fusion is in front of the transcript by position but not by regionType, or the reverse",
       call. = FALSE)
}

# Chained fusions with both breaks in one intron of the 5' transcript
# (DisruptionFinder.isNonDisruptiveChainedPair). An intron is numbered by the
# exons that end before the position (in genome order).
chained <- fusion_checks |> filter(!enhancer, chain_links > 0)
if (!all(chained$transcript_5p %in% ens_exons$TransName)) {
  stop("the 5' transcript of a chained LINX fusion is not in the Ensembl data", call. = FALSE)
}
one_intron <- chained |>
  filter(chrom_of(coords_5p) == chrom_of(coords_3p)) |>
  select(sample_id, name, transcript_5p, pos_5p, pos_3p) |>
  inner_join(ens_exons |> select(TransName, ExonStart, ExonEnd), by = c(transcript_5p = "TransName"),
             relationship = "many-to-many") |>
  group_by(sample_id, name) |>
  summarize(
    in_exon = any((pos_5p >= ExonStart & pos_5p <= ExonEnd) | (pos_3p >= ExonStart & pos_3p <= ExonEnd)),
    before_5p = sum(ExonEnd < pos_5p), before_3p = sum(ExonEnd < pos_3p), n_exons = n(),
    .groups = "drop"
  ) |>
  filter(!in_exon, before_5p == before_3p, before_5p > 0, before_5p < n_exons)

# One TRUE or FALSE column per reason code.
fusion_checks <- fusion_checks |>
  mutate(
    UNPHASED_NOT_KNOWN = phased == "OUT_OF_FRAME",
    EXON_SKIPPING = skipped_5p > 0 | skipped_3p > 0,
    PRE_GENE_DISTANCE = coalesce(dist_3p > max_pre_gene, FALSE),
    SGL_NOT_KNOWN = sv_type_5p == "SGL" | sv_type_3p == "SGL",
    CHAIN_TERMINATED = chain_terminated,
    CHAIN_LINKS = chain_links > max_chain_links,
    NMD = coalesce(biotype_3p == "nonsense_mediated_decay", FALSE),
    NON_DISRUPTIVE_CHAIN = str_c(sample_id, name, sep = "=") %in% str_c(one_intron$sample_id, one_intron$name, sep = "="),
    across(all_of(linx_checks), \(x) x & !enhancer),
    high_confidence = high_confidence_5p | high_confidence_3p,
    NOT_HIGH_CONFIDENCE = !high_confidence,
    SAME_GENE = gene_5p == gene_3p,
    NO_PROTEIN_CODING_GENE = !(gene_5p %in% coding_genes | gene_3p %in% coding_genes),
    two_genes_coding = !SAME_GENE & !NO_PROTEIN_CODING_GENE,
    passes_linx = !if_any(all_of(linx_checks)),
    on_sheet = two_genes_coding & (reported | (high_confidence & passes_linx))
  )
if (fusion_checks |> select(all_of(reason_codes), on_sheet) |> map_lgl(anyNA) |> any()) {
  stop("a LINX fusion with a missing value in the hc_fusions rule", call. = FALSE)
}

# Agreement with LINX, where LINX made its checks with the same limits: a
# promiscuous gene that is not a high impact gene. The checks that fail must
# be LINX's own reportableReasons, so a reported fusion has none. Left out of
# the comparison: LINX's protein domain check and its two further reasons for
# an out-of-frame fusion, which the report does not make, and EXON_SKIPPING
# for a transcript with a known exon range, where LINX allows it.
promiscuous <- \(type, col, keep) known_fusions[[col]][known_fusions$Type == type & keep]
high_impact <- str_to_upper(known_fusions$HighImpactPromiscuous) == "TRUE"
has_range <- known_fusions$KnownExonTranscript != ""
linx_agrees <- fusion_checks |>
  filter(linx_type %in% c("PROMISCUOUS_5", "PROMISCUOUS_3", "PROMISCUOUS_BOTH"),
         !gene_5p %in% promiscuous("PROMISCUOUS_5", "FiveGene", high_impact),
         !gene_3p %in% promiscuous("PROMISCUOUS_3", "ThreeGene", high_impact)) |>
  mutate(
    allowed_skip = transcript_5p %in% promiscuous("PROMISCUOUS_5", "KnownExonTranscript", has_range) |
      transcript_3p %in% promiscuous("PROMISCUOUS_3", "KnownExonTranscript", has_range),
    ours = pmap(pick(all_of(linx_checks)), \(...) linx_checks[c(...)]),
    linx = str_split(linx_reasons, ";") |>
      map(\(r) setdiff(r, c("OK", "PROTEIN_DOMAINS", "UNPHASED_5P_UTR", "UNPHASED_SHORT"))),
    across(c(ours, linx), \(x) map2(x, allowed_skip, \(r, skip) if (skip) setdiff(r, "EXON_SKIPPING") else r)),
    agrees = map2_lgl(ours, linx, setequal)
  )
if (!all(linx_agrees$agrees)) {
  stop("the LINX checks differ from LINX's reportableReasons for ", sum(!linx_agrees$agrees), " fusion(s), the first: ",
       linx_agrees$name[!linx_agrees$agrees][1], call. = FALSE)
}

# The set the sheet is selected from: fusions of two different genes with at
# least one protein-coding partner.
fusion_set <- fusion_checks |>
  filter(two_genes_coding) |>
  mutate(
    one_sv = event_key_5p == event_key_3p,
    join_type = case_when(
      coding_5p == "ENHANCER" ~ "enhancer",
      coding_5p == "CODING" & coding_3p == "CODING" & phased == "INFRAME" ~ "coding_in_frame",
      coding_5p == "CODING" & coding_3p == "CODING" & phased == "SKIPPED_EXONS" ~ "coding_exon_skipping",
      coding_5p == "CODING" & coding_3p == "CODING" & phased == "OUT_OF_FRAME" ~ "coding_out_of_frame",
      coding_5p %in% c("UTR_5P", "NON_CODING") & coding_3p == "UTR_5P" ~ "promoter_swap",
      coding_5p == "UTR_3P" ~ "after_5p_stop",
      .default = "other"
    ) |>
      forcats::fct(levels = join_levels),
    band_5p = unname(gene_band[gene_5p]), band_3p = unname(gene_band[gene_3p]),
    break_5p = str_remove(coords_5p, ":-?1$"), break_3p = str_remove(coords_3p, ":-?1$"),
    sv_type = pair_value(one_sv, sv_type_5p, sv_type_3p, ":"),
    tumor_fragments = pair_value(one_sv, tumor_fragments_5p, tumor_fragments_3p, ":"),
    event_key = pair_value(one_sv, event_key_5p, event_key_3p, ";"),
    has_normal = has_normal_5p
  ) |>
  arrange(join_type, name, sample_id) |>
  mutate(join_type = as.character(join_type))
# LINX writes exon 0 only where no splice junction is described: enhancer
# fusions and partners that are regions (C19MC). Anywhere else it would be
# an unexplained value.
exon0 <- (fusion_set$fused_exon_5p == 0 | fusion_set$fused_exon_3p == 0) &
  !(fusion_set$enhancer | fusion_set$gene_5p %in% fusion_regions | fusion_set$gene_3p %in% fusion_regions)
if (any(exon0)) stop("fused exon 0 in a fusion that is not an enhancer or region fusion", call. = FALSE)

hc_fusions <- fusion_set |>
  filter(on_sheet) |>
  select(
    group_id, sample_id, name, gene_5p, gene_3p, band_5p, band_3p, join_type, phased,
    transcript_5p, fused_exon_5p, transcript_3p, fused_exon_3p, break_5p, break_3p,
    sv_type, tumor_fragments, high_confidence, reported, has_normal, event_key
  )

# ---- events: the fusions on the sheet, and the others with the reasons ----

# All reasons that apply, in the order of reason_codes. A fusion LINX reports
# is off the sheet only by a or b (r replaces c and d), so only those count.
fusion_reasons <- fusion_checks |>
  filter(!on_sheet) |>
  mutate(across(all_of(c(linx_checks, "NOT_HIGH_CONFIDENCE")), \(x) x & !reported)) |>
  select(sample_id, name, event_key_5p, event_key_3p, all_of(reason_codes)) |>
  pivot_longer(all_of(reason_codes), names_to = "reason", values_to = "fails") |>
  filter(fails)
# One row per fusion and event: a fusion made by two SVs is on both.
per_event <- \(d) d |>
  pivot_longer(c(event_key_5p, event_key_3p), names_to = NULL, values_to = "event_key") |>
  distinct()
event_hc <- fusion_checks |>
  filter(on_sheet) |>
  select(name, event_key_5p, event_key_3p) |>
  per_event() |>
  group_by(event_key) |>
  summarize(hc_fusions = join_set(name), .groups = "drop")
event_not_hc <- fusion_reasons |>
  group_by(sample_id, name, event_key_5p, event_key_3p) |>
  summarize(entry = str_c(reason, collapse = ","), .groups = "drop") |>
  mutate(entry = str_c(name, "=", entry)) |>
  per_event() |>
  arrange(name) |>
  group_by(event_key) |>
  summarize(not_hc_fusions = str_c(entry, collapse = ";"), .groups = "drop")
events <- events |>
  left_join(event_hc, by = "event_key", relationship = "one-to-one") |>
  left_join(event_not_hc, by = "event_key", relationship = "one-to-one") |>
  relocate(hc_fusions, not_hc_fusions, .after = reported_fusions)
# Every name of fusions is in exactly one of the two columns.
named <- map2(split_genes(events$hc_fusions), split_genes(events$not_hc_fusions), \(h, n) c(h, str_remove(n, "=.*$")))
if (nrow(events) != nrow(pass) || !all(map2_lgl(named, split_genes(events$fusions), \(a, b) identical(sort(a), sort(b))))) {
  stop("an event whose fusions are not each in exactly one of hc_fusions and not_hc_fusions", call. = FALSE)
}

# ---- genes and fusions, counted in tumors (sample_id) --------------------

# hc: the hit counts for the _hc_ counts. At a breakend or disrupted: a
# high-confidence event. In a fusion: a fusion on hc_fusions (user decision
# 2027-01-01); its events are listed in hc_events if they are high confidence.
hc_keys <- events$event_key[events$high_confidence]
fusion_hits <- fusion_long |>
  left_join(fusion_checks |> select(sample_id, name, on_sheet), by = c("sample_id", "name"), relationship = "many-to-one")
gene_hits <- bind_rows(
  events |> select(sample_id, event_key, g = start_gene) |> mutate(kind = "at_breakend"),
  events |> select(sample_id, event_key, g = end_gene) |> mutate(kind = "at_breakend"),
  events |> select(sample_id, event_key, g = start_disrupted_gene) |> mutate(kind = "disrupted"),
  events |> select(sample_id, event_key, g = end_disrupted_gene) |> mutate(kind = "disrupted"),
  fusion_hits |> select(sample_id, event_key, g = gene_5p, on_sheet) |> mutate(kind = "fusion"),
  fusion_hits |> select(sample_id, event_key, g = gene_3p, on_sheet) |> mutate(kind = "fusion")
) |>
  filter(!is.na(g)) |>
  separate_longer_delim(g, ";") |>
  distinct() |>
  mutate(hc_event = event_key %in% hc_keys, hc = if_else(kind == "fusion", on_sheet, hc_event))
stopifnot(!anyNA(gene_hits$hc))

count_tumors <- \(d, k, only_hc) n_distinct(d$sample_id[d$kind == k & (d$hc | !only_hc)])
gene_counts <- gene_hits |>
  rename(gene = g) |>
  group_by(gene) |>
  group_modify(\(d, key) tibble(
    tumors_hc_disrupted = count_tumors(d, "disrupted", TRUE),
    tumors_all_disrupted = count_tumors(d, "disrupted", FALSE),
    tumors_hc_fusion = count_tumors(d, "fusion", TRUE),
    tumors_all_fusion = count_tumors(d, "fusion", FALSE),
    tumors_hc_at_breakend = count_tumors(d, "at_breakend", TRUE),
    tumors_all_at_breakend = count_tumors(d, "at_breakend", FALSE),
    samples = join_set(d$sample_id),
    hc_events = join_set(d$event_key[d$hc & d$hc_event])
  )) |>
  ungroup() |>
  # Only protein-coding genes (user decision 2026-12-05).
  filter(gene %in% coding_genes)
genes <- gene_counts |>
  # Only genes with 2 or more tumors in at least one count (user decision).
  filter(if_any(starts_with("tumors_"), \(x) x >= 2)) |>
  left_join(gene_role, by = "gene", relationship = "one-to-one") |>
  relocate(role, .after = gene) |>
  arrange(desc(tumors_hc_disrupted), desc(tumors_hc_fusion), desc(tumors_hc_at_breakend), gene)

# ---- recurrent_gene: tumors per fusion partner gene -----------------------

# User decisions of 2026-12-10 and 2027-01-01: every gene that is gene_5p or
# gene_3p of a fusion of fusion_set (any biotype), counted once per tumor
# however many fusions it is in there, over the fusions on hc_fusions, over
# the coding_in_frame fusions (phased INFRAME and both breaks in coding
# sequence) and over all of them; genes with 2 or more tumors in at least one
# count.
partner_counts <- bind_rows(
  fusion_set |> select(sample_id, join_type, on_sheet, gene = gene_5p),
  fusion_set |> select(sample_id, join_type, on_sheet, gene = gene_3p)
) |>
  mutate(in_frame = join_type == "coding_in_frame") |>
  group_by(gene) |>
  summarize(
    tumors_hc = n_distinct(sample_id[on_sheet]),
    tumors_coding_in_frame = n_distinct(sample_id[in_frame]),
    tumors_all = n_distinct(sample_id),
    samples_hc = join_set(sample_id[on_sheet]),
    samples_coding_in_frame = join_set(sample_id[in_frame]),
    samples_all = join_set(sample_id),
    .groups = "drop"
  )
recurrent_gene <- partner_counts |>
  filter(if_any(starts_with("tumors_"), \(x) x >= 2)) |>
  mutate(band = unname(gene_band[gene]), .after = gene) |>
  arrange(desc(tumors_hc), desc(tumors_coding_in_frame), desc(tumors_all), gene)
# The fusion counts of every protein-coding gene are over the same fusions in
# both sheets; compared before either is cut to 2 or more tumors.
same_count <- partner_counts |>
  filter(gene %in% coding_genes) |>
  full_join(gene_counts |> select(gene, tumors_hc_fusion, tumors_all_fusion), by = "gene", relationship = "one-to-one") |>
  mutate(across(starts_with("tumors_"), \(x) coalesce(x, 0L)))
if (any(same_count$tumors_all != same_count$tumors_all_fusion | same_count$tumors_hc != same_count$tumors_hc_fusion)) {
  stop("the fusion counts of recurrent_gene and genes differ (tumors_all and tumors_all_fusion, or tumors_hc and ",
       "tumors_hc_fusion)", call. = FALSE)
}

# Every gene name the report shows must be in LINX's Ensembl data (a fusion
# partner may also be a region of LINX's known fusion data), so that the
# protein-coding selection and the bands cannot miss a gene silently.
gene_cols <- c("start_gene", "start_disrupted_gene", "start_driver_disruption",
               "end_gene", "end_disrupted_gene", "end_driver_disruption")
unknown <- c(setdiff(unlist(map(gene_cols, \(cl) split_genes(events[[cl]]))), ens_genes$gene),
             setdiff(c(fusion_long$gene_5p, fusion_long$gene_3p), c(ens_genes$gene, fusion_regions)))
if (length(unknown) > 0) {
  stop("gene names not in the Ensembl data (", length(unknown), "): ", str_c(head(unknown), collapse = ", "), call. = FALSE)
}

# High-confidence events with a protein-coding gene in a gene column
# (user decision 2026-12-05).
has_coding <- reduce(map(gene_cols, \(cl) any_coding(events[[cl]])), `|`)
events_hc <- events |> filter(high_confidence & has_coding)

# ---- rule sheet: definitions and what each flag removes ------------------

flag_cols <- c("flag_other_patients", "flag_population", "flag_linx_artifact", "flag_region")
flag_defined <- set_names(c(has_others, TRUE, TRUE, TRUE), flag_cols)
other_patients_text <- if (has_others) {
  str_glue(
    "This cohort: {n_groups} groups, {n_normals} with a matched normal. Every event was compared with the somatic ",
    "calls of the {n_groups - 1} other group(s), and with the germline calls of the other groups that have a ",
    "normal", if (n_normals == 0) " (none here)." else ".",
    if (n_normals == 1) " For the group with the only normal there are no such germline calls." else ""
  )
} else {
  "Not defined: this cohort has one group; no event was compared with another patient. The flag is empty, neither TRUE nor FALSE."
}
flag_text <- c(
  flag_other_patients = "Same event in another group. Two-breakend events: both breakends within 50 bases (same orientations, one SV) in another group's somatic calls (PURPLE SV VCF records other than INFERRED, so PASS and PON) or germline calls. One-breakend events: the breakend within 50 bases (same orientation) in those calls." |>
    str_c(" ", other_patients_text),
  flag_population = "Population SV site matching both breakpoints within 100 bases: gnomAD-SV v4.1, 1000 Genomes, dbVar nstd166 or nstd200 (any FILTER).",
  flag_linx_artifact = "LINX puts the event in a cluster of category ARTIFACT (LINX resolved type LOW_VAF, DUP_BE, PAIR_INF or SGL_MAPPED_INF; rules in Prism/docs/SV_REPORT.md).",
  flag_region = "A breakend in GIAB low mappability, the ENCODE blacklist, the Hartwig SV blacklist or Hartwig unmappable regions."
)
# Definition of each reason code of not_hc_fusions, without its count.
reason_text <- c(
  UNPHASED_NOT_KNOWN = "LINX check: the reading frame is not kept, also not by skipping exons (phased OUT_OF_FRAME). NOT_KNOWN is LINX's wording: LINX allows this for known fusion pairs only.",
  EXON_SKIPPING = "LINX check: the fusion is in frame only if one or more exons are skipped, on either side.",
  PRE_GENE_DISTANCE = str_glue("LINX check: the 3' break is more than {format(max_pre_gene, big.mark = ',')} bases in front of the 3' transcript. Not tested for a 3' partner that is a region and has no transcript (for example C19MC); LINX writes those fusions as OUT_OF_FRAME, so they always have UNPHASED_NOT_KNOWN."),
  SGL_NOT_KNOWN = "LINX check: an SV of the fusion is a single breakend (SGL). NOT_KNOWN as in UNPHASED_NOT_KNOWN.",
  CHAIN_TERMINATED = "LINX check: another SV of the chain interrupts the 5' or 3' transcript (fusion.tsv chainTerminated).",
  CHAIN_LINKS = str_glue("LINX check: the chain between the two breaks has more than {max_chain_links} links."),
  NMD = "LINX check: the biotype of the 3' transcript is nonsense_mediated_decay.",
  NON_DISRUPTIVE_CHAIN = "LINX check: the fusion is made by a chain, and both breaks are in the same intron of the 5' transcript.",
  NOT_HIGH_CONFIDENCE = "No SV of the fusion is a high-confidence event (condition c of hc_fusions).",
  SAME_GENE = "The 5' and 3' gene are the same (condition a of hc_fusions; item same_gene_fusions).",
  NO_PROTEIN_CODING_GENE = "Neither partner gene is protein-coding (condition b of hc_fusions; item protein_coding)."
)
stopifnot(identical(names(reason_text), reason_codes))
reason_rows <- tibble(item = reason_codes) |>
  mutate(
    fusions = map_int(item, \(code) sum(fusion_reasons$reason == code)),
    events = map_int(item, \(code) {
      hit <- fusion_reasons |> filter(reason == code)
      n_distinct(c(hit$event_key_5p, hit$event_key_3p))
    }),
    definition = str_glue("Reason code of not_hc_fusions. {reason_text[item]} This run: {fusions} fusions.")
  ) |>
  select(item, definition, pass_events_flagged = events)
only_one <- events$n_flags == 1
rule <- tibble(
  item = c(flag_cols, "high_confidence"),
  definition = c(flag_text[flag_cols], str_glue(
    "A high-confidence event is a PASS somatic SV with no sign of being an artifact: it isn't seen in ",
    if (has_others) "other patients or in " else "", "population SV databases, isn't called an artifact by LINX, and isn't in a hard-to-map region. In this ",
    "cohort {sum(events$high_confidence)} of {nrow(events)} PASS events qualify. Technically: no flag set",
    if (has_others) ". " else str_c(
      " among the three that are defined here (flag_population, flag_linx_artifact, flag_region). This cohort has ",
      "one group, so whether an event is also in other patients was not tested. "
    ),
    "No flag ",
    "tests the patient's own normal; the only test against it is ESVEE's germline test, made before this report and ",
    "only in groups with a matched normal (has_normal TRUE). A flag is evidence, not proof; the flags are a rule ",
    "chosen for this report (2026-11-23, changed 2026-12-30)."
  )),
  # A flag that is not defined has no counts: empty, not 0.
  pass_events_flagged = c(map_int(flag_cols, \(c) if (flag_defined[[c]]) sum(events[[c]]) else NA_integer_),
                          sum(events$high_confidence)),
  flagged_by_this_flag_only = c(
    map_int(flag_cols, \(c) if (flag_defined[[c]]) sum(events[[c]] & only_one) else NA_integer_), NA_integer_
  )
) |>
  add_row(item = "pass_events", definition = "Somatic SV events with FILTER PASS (PURPLE), all analyzed by LINX.",
          pass_events_flagged = nrow(events), .before = 1) |>
  add_row(item = "genes", definition = "start_gene/end_gene: LINX svs.tsv geneStart/geneEnd (genes whose span contains the breakend, or with a transcript starting 1 to 10,000 bases after it in the direction of transcription; any biotype). *_disrupted_gene: canonical transcript marked disruptive by LINX. *_driver_disruption: LINX reported driver disruption. Gene and fusion counts are tumors (sample_id). Sheet genes lists only protein-coding genes (item protein_coding) with 2 or more tumors in at least one of its six counts. Details: Prism/docs/SV_REPORT.md.") |>
  add_row(item = "same_gene_fusions",
          definition = str_glue(
            "LINX fusions whose 5' and 3' breakends are in the same gene (gene_5p = gene_3p) join two parts of one gene ",
            "(intragenic rearrangements; treated as cryptic splice products by user decision), not two genes: they are ",
            "left out of hc_fusions and of the fusion counts of genes (the genes still count as disrupted and at a ",
            "breakend), and kept in ",
            "the fusions columns of the events sheets. This run: {n_distinct(same_gene$sample_id, same_gene$name)} such ",
            "fusions in {n_distinct(same_gene$sample_id)} tumors."
          ),
          pass_events_flagged = n_distinct(same_gene$event_key)) |>
  add_row(item = "protein_coding",
          definition = str_glue(
            "User decision of 2026-12-05. A gene is protein-coding if the Ensembl biotype of its canonical transcript ",
            "in the Ensembl data cache LINX used (ensembl_trans_exon_data.csv) is protein_coding ({length(coding_genes)} ",
            "genes). Not protein_coding: lncRNA (including the LINC genes), miRNA, pseudogenes, immunoglobulin and ",
            "T-cell receptor gene segments (IG_*_gene, TR_*_gene) and others. Sheet genes lists protein-coding genes ",
            "only; recurrent_gene lists partner genes of any biotype. A fusion is on hc_fusions only if at least one ",
            "partner is protein-coding ({nrow(fusion_set)} of {sum(!fusion_checks$SAME_GENE)} fusions of two genes, ",
            "counted per tumor). events_hc ",
            "lists the high-confidence events with a protein-coding gene in ",
            "start_gene, end_gene, *_disrupted_gene or *_driver_disruption ({nrow(events_hc)} of ",
            "{sum(events$high_confidence)}). events_all keeps every PASS event."
          ),
          pass_events_flagged = nrow(events_hc)) |>
  add_row(item = "hc_fusions",
          definition = str_glue(
            "User decision of 2027-01-01. One row per LINX fusion per tumor: two genes that one SV, or a chain of two ",
            "SVs, joins so that one transcript could run from the 5' gene into the 3' gene, plausible from the DNA and ",
            "high confidence. LINX predicts this from the DNA; no RNA is used, and a row does not mean that the fusion ",
            "is expressed or is a driver. A fusion is on the sheet if (a) its two genes differ and (b) at least one is ",
            "protein-coding, and either (r) LINX reports it (reported TRUE) or (c) at least one of its SVs is a ",
            "high-confidence event and (d) it passes the checks LINX makes before it reports a fusion, with LINX's ",
            "limits for a fusion that is not a known pair, for every gene. LINX's first condition, a gene on Hartwig's ",
            "known fusion lists, is not used, and LINX's protein domain check is not made. d is not applied to enhancer ",
            "fusions (join_type enhancer), which have no fused transcript; filter them out with join_type. The reason ",
            "codes in the rows below say why a fusion is not on the sheet (events sheets, column not_hc_fusions). ",
            "This run: {nrow(fusion_checks)} LINX fusions; {sum(fusion_checks$SAME_GENE)} fail a, ",
            "{sum(!fusion_checks$SAME_GENE & fusion_checks$NO_PROTEIN_CODING_GENE)} more fail b, {nrow(fusion_set)} ",
            "left. Of these, {sum(!fusion_set$enhancer)} are not enhancer fusions: ",
            "{sum(!fusion_set$enhancer & fusion_set$passes_linx)} pass d, ",
            "{sum(!fusion_set$enhancer & fusion_set$passes_linx & fusion_set$high_confidence)} pass c and d. ",
            "{sum(fusion_set$enhancer)} are enhancer fusions: {sum(fusion_set$enhancer & fusion_set$high_confidence)} ",
            "pass c. {sum(fusion_set$reported)} are reported by LINX, ",
            "{sum(fusion_set$reported & !(fusion_set$high_confidence & fusion_set$passes_linx))} of them on the sheet ",
            "for that reason alone. Rows: {nrow(hc_fusions)}; ",
            str_c(map_chr(join_levels, \(j) str_c(j, " ", sum(hc_fusions$join_type == j))), collapse = ", "),
            ". {sum(str_detect(hc_fusions$event_key, ';'))} are made by two SVs."
          ),
          pass_events_flagged = sum(!is.na(events$hc_fusions))) |>
  bind_rows(reason_rows) |>
  add_row(item = "recurrent_gene",
          definition = str_glue(
            "User decisions of 2026-12-10 and 2027-01-01. Each gene that is a 5' or 3' partner in a LINX fusion of two ",
            "genes with at least one protein-coding partner (any biotype; {nrow(fusion_set)} fusions, conditions a and b ",
            "of hc_fusions), counted once per tumor however many fusions it is in there. Three counts: tumors_hc (only ",
            "the fusions on sheet hc_fusions), tumors_coding_in_frame (only coding_in_frame fusions: phased INFRAME and ",
            "both breaks in coding sequence, a predicted chimeric protein) and tumors_all (all of them). The last two ",
            "also count fusions that are not on hc_fusions; no sheet lists those one per row, the events sheets name ",
            "them in not_hc_fusions. Lists genes with 2 or more tumors in at least one count: ",
            "{nrow(recurrent_gene)} of {nrow(partner_counts)} partner genes; ",
            "{sum(recurrent_gene$tumors_hc >= 2)} with 2 or more tumors in tumors_hc, ",
            "{sum(recurrent_gene$tumors_coding_in_frame >= 2)} in tumors_coding_in_frame. ",
            "For a protein-coding gene, tumors_hc equals tumors_hc_fusion and tumors_all equals tumors_all_fusion of ",
            "sheet genes."
          ))

# ---- write ---------------------------------------------------------------

sheets <- list(
  recurrent_gene = recurrent_gene,
  hc_fusions = hc_fusions,
  genes = genes,
  events_hc = events_hc,
  events_all = events,
  rule = rule
)

# Glossary: one row per column name, with the sheets that have it. The
# run stops if a column has no description or a description no column.
glossary_text <- c(
  # events_hc, events_all
  group_id = "oncoanalyser group (one tumor, with its normal if any).",
  sample_id = "Tumor sample ID. Gene and fusion counts are numbers of distinct sample_id.",
  event_key = "Unique ID of the SV event: sample_id:VCF ID of the start breakend. hc_fusions: the SV event that makes the fusion; for a fusion made by two SVs, the two keys joined with ; (5' SV first).",
  sv_type = "LINX SV type: DEL, DUP, INV, INS, BND (translocation) or SGL (single breakend: only one side mapped). hc_fusions: for a fusion made by two SVs, one type per SV joined with : (5' SV first).",
  start_chrom = "Chromosome of the start breakend (PURPLE SV VCF CHROM).",
  start_pos = "Position of the start breakend (PURPLE SV VCF POS).",
  start_orient = "Orientation of the start breakend: 1 if the VCF ALT starts with the reference base, else -1 (as ESVEE and LINX).",
  end_chrom = "Chromosome of the end breakend; empty for single breakends (SGL).",
  end_pos = "Position of the end breakend; empty for single breakends (SGL).",
  end_orient = "Orientation of the end breakend (as start_orient); empty for single breakends.",
  length = "end_pos - start_pos for events with both breakends on one chromosome; empty otherwise.",
  start_gene = "LINX svs.tsv geneStart: genes whose span contains the start breakend, or with a transcript LINX kept starting 1 to 10,000 bases after it in the direction of transcription (any biotype); sorted, several joined with ;. Empty: LINX names no gene. Not the nearest gene: see Prism/docs/SV_REPORT.md.",
  start_disrupted_gene = "Genes whose canonical transcript LINX marks disruptive at the start breakend (breakend.tsv canonical and disruptive TRUE); sorted, several joined with ;.",
  start_driver_disruption = "Genes LINX reports as a driver disruption at the start breakend (breakend.tsv reportedStatus REPORTED: disruptive, a driver gene panel gene with disruption reporting on, its canonical or panel-listed transcript).",
  end_gene = "As start_gene, for the end breakend (LINX svs.tsv geneEnd). For a single breakend (SGL, no end position) LINX fills it from the alignments of the inserted sequence (PURPLE SV VCF INFO INSALN), not from a breakend.",
  end_disrupted_gene = "As start_disrupted_gene, for the end breakend.",
  end_driver_disruption = "As start_driver_disruption, for the end breakend.",
  fusions = "LINX fusions this event takes part in (fusion.tsv name, 5' gene_3' gene; @IGH etc. for enhancer partners), each once, including fusions of a gene with itself (rule sheet, same_gene_fusions); sorted, several joined with ;. A fusion made by two SVs of a chain is listed on both events. Each name is in exactly one of hc_fusions and not_hc_fusions. Use this column, not the gene columns, to find the events of a fusion: a fusion's 3' break can be up to 100,000 bases in front of its 3' gene, and start_gene and end_gene name a gene only up to 10,000 bases.",
  reported_fusions = "Those of fusions that LINX reports (fusion.tsv reported TRUE).",
  hc_fusions = "Those of fusions that are on sheet hc_fusions (rule sheet, item hc_fusions); sorted, several joined with ;. Empty: none.",
  not_hc_fusions = "Those of fusions that are not on sheet hc_fusions, each with every reason that applies: NAME=REASON,REASON; sorted by name, several joined with ;. The reason codes are items of the rule sheet; those that come from a LINX check have LINX's names (fusion.tsv reportableReasons). Empty: none.",
  cluster_type = "LINX resolved type of the event's cluster (clusters.tsv resolvedType), e.g. DEL, DUP, UNBAL_TRANS, LINE, COMPLEX, LOW_VAF.",
  cluster_size = "Number of SVs in the event's LINX cluster (clusters.tsv clusterCount).",
  tumor_fragments = "Tumor fragments supporting the event (PURPLE SV VCF FORMAT VF, tumor). hc_fusions: for a fusion made by two SVs, one value per SV joined with : (5' SV first).",
  start_af = "PURPLE purity-adjusted allele fraction at the start breakend (INFO PURPLE_AF).",
  end_af = "PURPLE purity-adjusted allele fraction at the end breakend; empty for single breakends.",
  has_normal = "TRUE if the group has a matched normal.",
  other_patients_with_event = "Other groups with the same two-breakend event (both breakends within 50 bases, same orientations, one SV) in their somatic calls (PASS and PON records) or germline calls; sorted, several joined with ;. Empty for one-breakend events, also when flag_other_patients is set, and for every event of a cohort of one group.",
  flag_other_patients = "See sheet rule, item flag_other_patients. Empty for every event of a cohort of one group: there is no other patient to compare with, so the flag is not defined, neither TRUE nor FALSE.",
  flag_population = "See sheet rule, item flag_population.",
  flag_linx_artifact = "See sheet rule, item flag_linx_artifact.",
  flag_region = "See sheet rule, item flag_region.",
  n_flags = "Number of flags set: 0 to 4; 0 to 3 where flag_other_patients is not defined (empty), which is not counted.",
  high_confidence = "TRUE if no flag is set (n_flags = 0), among the flags that are defined: four, or three where flag_other_patients is empty. Sheet events_hc holds those with a protein-coding gene in a gene column (sheet rule, protein_coding). hc_fusions: one value per fusion, TRUE if at least one of its SVs is a high-confidence event; FALSE only for a fusion that is on the sheet because LINX reports it.",
  # genes
  gene = "Gene name (Ensembl, as LINX writes it).",
  role = "Driver gene panel role (ONCO or TSG); empty if the gene is not on the panel, or has no LINX breakend.tsv row (a gene only in start_gene/end_gene; Prism/docs/SV_REPORT.md 5.5).",
  tumors_hc_disrupted = "Tumors with a high-confidence event whose breakend disrupts the gene's canonical transcript (start/end_disrupted_gene).",
  tumors_all_disrupted = "As tumors_hc_disrupted, over all PASS events.",
  tumors_hc_fusion = "Tumors with an hc_fusions row that has the gene as gene_5p or gene_3p (rule sheet, item hc_fusions). Equal to tumors_hc of sheet recurrent_gene.",
  tumors_all_fusion = "Tumors with any LINX fusion of two different genes with the gene as 5' or 3' partner (the gene at the fusion's breakend), also fusions that are not on sheet hc_fusions (rule sheet, same_gene_fusions).",
  tumors_hc_at_breakend = "Tumors with a high-confidence event that has the gene in start_gene or end_gene.",
  tumors_all_at_breakend = "As tumors_hc_at_breakend, over all PASS events.",
  samples = "Tumors (sample_id) behind the row's all-PASS counts (gene disrupted, in a fusion or at a breakend); sorted, joined with ;.",
  hc_events = "event_key of the high-confidence events behind the row's counts (gene disrupted, in a fusion on sheet hc_fusions, or at a breakend); joined with ;.",
  # recurrent_gene
  band = "Cytoband of the gene, as band_5p. No band for a region partner (for example C19MC).",
  tumors_hc = "Tumors with an hc_fusions row that has the gene as gene_5p or gene_3p. A tumor counts once however many such fusions it has. For a protein-coding gene equal to tumors_hc_fusion of sheet genes.",
  tumors_coding_in_frame = "Tumors with a coding_in_frame fusion (phased INFRAME, both breaks in coding sequence: a predicted chimeric protein) with the gene as 5' or 3' partner, counted once per tumor. Over the LINX fusions of two genes with at least one protein-coding partner, also those that are not on sheet hc_fusions.",
  tumors_all = "As tumors_coding_in_frame, over every join_type. For a protein-coding gene equal to tumors_all_fusion of sheet genes.",
  samples_hc = "Tumors (sample_id) behind tumors_hc; sorted, joined with ;.",
  samples_coding_in_frame = "Tumors (sample_id) behind tumors_coding_in_frame; sorted, joined with ;.",
  samples_all = "Tumors (sample_id) behind tumors_all; sorted, joined with ;.",
  # fusions
  name = "LINX fusion name: 5' gene_3' gene, or @IGH, @IGK etc. for an enhancer 5' partner. A fusion LINX predicts from the DNA (fusion.tsv): the SV's two ends lie in two genes arranged so that one transcript could run from the 5' gene into the 3' gene; reading frame not required, no RNA evidence (Prism/docs/LINX_FUSION_DEFS.md).",
  gene_5p = "Gene at the fusion's 5' breakend (LINX breakend.tsv gene of fivePrimeBreakendId).",
  gene_3p = "Gene at the fusion's 3' breakend (LINX breakend.tsv gene of threePrimeBreakendId).",
  band_5p = "Cytoband of gene_5p, with the chromosome in front (1p36.33), from the Ensembl data LINX used (ensembl_gene_data.csv Chromosome and KaryotypeBand). No band for a partner that is a region of LINX's known fusion data (for example C19MC).",
  band_3p = "Cytoband of gene_3p, as band_5p.",
  reported = "TRUE if LINX reports the fusion (fusion.tsv reported): the gene pair or a partner is in Hartwig's known fusion data and LINX's further rules (frame, distance, chain) pass. Reported fusions are the ones the ORANGE report shows.",
  join_type = str_c(
    "What the joined transcript would encode, from LINX's coding context of the break in each transcript ",
    "(breakend.tsv codingType: inside the coding region, before it (5'UTR or in front of the gene), after it, or a ",
    "transcript with no coding region) and phased. ",
    "coding_in_frame: both breaks inside the coding region, reading frame kept: a predicted chimeric protein. ",
    "coding_exon_skipping: both inside the coding region, in frame only if one or more exons are spliced out. ",
    "coding_out_of_frame: both inside the coding region, frame not kept. ",
    "promoter_swap: 5' break before the 5' gene's coding region (5'UTR) or in a non-coding transcript, 3' break ",
    "before the 3' gene's coding region: the whole 3' protein would be made from the 5' gene's promoter; no ",
    "chimeric protein. ",
    "after_5p_stop: 5' break after the 5' gene's coding region: the 5' protein is complete; no chimeric protein. ",
    "enhancer: an immunoglobulin (IGH, IGK, IGL), T-cell receptor (TRA, TRB, TRD) or BCL11B enhancer region ",
    "placed next to the 3' gene (name @IGH_<gene> etc.); no fused transcript. ",
    "other: any other combination (LINX allows some only for known fusion pairs). ",
    "All predicted from the DNA; rules in Prism/docs/SV_REPORT.md section 5.6; LINX's fusion rules in Prism/docs/LINX_FUSION_DEFS.md."
  ),
  phased = "LINX fusion.tsv phased: INFRAME, SKIPPED_EXONS (in frame only if exons are skipped) or OUT_OF_FRAME. LINX also writes INFRAME when neither side joins coding sequence (promoter_swap, enhancer): read it with join_type.",
  transcript_5p = "Ensembl transcript of gene_5p that LINX chose for the fusion (breakend.tsv transcriptId of the 5' breakend); not always the canonical one. For an enhancer fusion LINX writes the enhancer region (@IGH etc.).",
  fused_exon_5p = "Last exon of transcript_5p in the fused transcript (fusion.tsv fusedExonUp; exon number in transcript_5p, after any exons LINX skips to keep the frame). For enhancer fusions LINX writes 1, and the value describes no splice junction.",
  transcript_3p = "Ensembl transcript of gene_3p that LINX chose for the fusion (breakend.tsv transcriptId of the 3' breakend); not always the canonical one.",
  fused_exon_3p = "First exon of transcript_3p in the fused transcript (fusion.tsv fusedExonDown; exon number in transcript_3p, after any skipped exons). For a 3' break in front of the gene, exon 2 (plus any skipped exons): the first exon has no splice acceptor. 0 only for enhancer fusions and region partners (C19MC), where no splice junction is described.",
  break_5p = "Position of the fusion's 5' breakend, chromosome:position (fusion.tsv fivePrimeCoords without the orientation). For a single breakend (sv_type SGL) one of break_5p and break_3p is not a called breakpoint: it is where LINX aligned the SV's unmapped inserted sequence (PURPLE SV VCF INFO INSALN).",
  break_3p = "Position of the fusion's 3' breakend, chromosome:position (fusion.tsv threePrimeCoords without the orientation). Single breakends: see break_5p.",
  # rule
  item = "Flag, count or term described on that row.",
  definition = "Definition of the item.",
  pass_events_flagged = "Number of PASS events with the flag set; empty for a flag that is not defined in this cohort (high_confidence row: events with no flag; pass_events row: all PASS events; same_gene_fusions row: PASS events with such a fusion; protein_coding row: events in events_hc; hc_fusions row: PASS events with a fusion on that sheet; reason code rows: PASS events with a fusion that has the reason; genes and recurrent_gene rows: empty).",
  flagged_by_this_flag_only = "Number of PASS events with this flag and no other; empty for a flag that is not defined in this cohort.",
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
missing <- setdiff(glossary$columnName, names(glossary_text))
unused <- setdiff(names(glossary_text), glossary$columnName)
if (length(missing) > 0) stop("glossary: no description for ", str_c(missing, collapse = ", "), call. = FALSE)
if (length(unused) > 0) stop("glossary: description for no column: ", str_c(unused, collapse = ", "), call. = FALSE)
sheets$glossary <- glossary |> mutate(description = unname(glossary_text[columnName]))

wb <- openxlsx::createWorkbook()
openxlsx::modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
for (nm in names(sheets)) {
  openxlsx::addWorksheet(wb, nm)
  has_filter <- !nm %in% c("rule", "glossary")
  openxlsx::writeData(wb, nm, sheets[[nm]], withFilter = has_filter,
                      headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::freezePane(wb, nm, firstRow = TRUE)
  openxlsx::setColWidths(wb, nm, cols = seq_along(sheets[[nm]]),
                         widths = column_widths(sheets[[nm]], filter = has_filter))
}
for (nm in c("events_hc", "events_all")) {
  openxlsx::setColWidths(wb, nm, cols = match(gene_cols, names(sheets[[nm]])), widths = 12)
}
openxlsx::setColWidths(wb, "rule", cols = 2, widths = 100)
openxlsx::addStyle(wb, "rule", openxlsx::createStyle(wrapText = TRUE, valign = "top"),
                   rows = seq_len(nrow(rule) + 1), cols = 1:4, gridExpand = TRUE)
openxlsx::setColWidths(wb, "glossary", cols = 3, widths = 100)
openxlsx::addStyle(wb, "glossary", openxlsx::createStyle(wrapText = TRUE, valign = "top"),
                   rows = seq_len(nrow(sheets$glossary) + 1), cols = 1:3, gridExpand = TRUE)
# Explicit window size: without it Excel for Mac opens the file full screen.
wb$workbook$bookViews <- str_c('<bookViews><workbookView xWindow="4000" yWindow="3000" ',
                               'windowWidth="32000" windowHeight="20000"/></bookViews>')
xlsx_file <- path(out_dir, "prism_sv_report.xlsx")
openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)
write_csv(events, path(out_dir, "prism_sv_events.csv"), na = "")

message("PASS events: ", nrow(events), "; high confidence: ", sum(events$high_confidence))
print(rule |> select(item, pass_events_flagged, flagged_by_this_flag_only))
message("-> ", xlsx_file, " and ", path(out_dir, "prism_sv_events.csv"))
