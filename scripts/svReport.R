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
#   prism_sv_report.xlsx   sheets: recurrent_gene, fusion_events, genes,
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
              "linx_bnd_reportedStatus", "linx_bnd_id", "linx_bnd_transcriptId", "linx_bnd_codingType")),
  "linx_fusion_name", "linx_fusion_reported", "linx_fusion_phased", "fusion_gene_5p", "fusion_gene_3p",
  "linx_fusion_side", "linx_fusion_fivePrimeBreakendId", "linx_fusion_threePrimeBreakendId",
  "linx_fusion_fusedExonUp", "linx_fusion_fusedExonDown", "linx_fusion_fivePrimeCoords",
  "linx_fusion_threePrimeCoords",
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
# A gene's biotype is that of its canonical transcript; its band is written
# with the chromosome in front (1p36.33).
ens_genes <- read_ens("ensembl_gene_data.csv", c("GeneId", "GeneName", "Chromosome", "KaryotypeBand")) |>
  left_join(read_ens("ensembl_trans_exon_data.csv", c("GeneId", "CanonicalTranscriptId", "TransId", "BioType")) |>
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
# 2026-11-23): it is left out of fusion_events and of the fusion counts of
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

# ---- genes and fusions, counted in tumors (sample_id) --------------------

hc_keys <- events$event_key[events$high_confidence]
gene_hits <- bind_rows(
  events |> select(sample_id, event_key, g = start_gene) |> mutate(kind = "at_breakend"),
  events |> select(sample_id, event_key, g = end_gene) |> mutate(kind = "at_breakend"),
  events |> select(sample_id, event_key, g = start_disrupted_gene) |> mutate(kind = "disrupted"),
  events |> select(sample_id, event_key, g = end_disrupted_gene) |> mutate(kind = "disrupted"),
  fusion_long |> select(sample_id, event_key, g = gene_5p) |> mutate(kind = "fusion"),
  fusion_long |> select(sample_id, event_key, g = gene_3p) |> mutate(kind = "fusion")
) |>
  filter(!is.na(g)) |>
  separate_longer_delim(g, ";") |>
  distinct() |>
  mutate(hc = event_key %in% hc_keys)

count_tumors <- \(d, k, only_hc) n_distinct(d$sample_id[d$kind == k & (d$hc | !only_hc)])
genes <- gene_hits |>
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
    hc_events = join_set(d$event_key[d$hc])
  )) |>
  ungroup() |>
  # Only genes with 2 or more tumors in at least one count (user decision),
  # and only protein-coding genes (user decision 2026-12-05).
  filter(if_any(starts_with("tumors_"), \(x) x >= 2), gene %in% coding_genes) |>
  left_join(gene_role, by = "gene", relationship = "one-to-one") |>
  relocate(role, .after = gene) |>
  arrange(desc(tumors_hc_disrupted), desc(tumors_hc_fusion), desc(tumors_hc_at_breakend), gene)

# ---- fusion_events: one row per LINX fusion per tumor --------------------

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
         gene_5p = fusion_gene_5p, gene_3p = fusion_gene_3p) |>
  unnest_as(list(side = character(), name = character(), id_5p = integer(), id_3p = integer(), reported = logical(),
                 phased = character(), fused_exon_5p = integer(), fused_exon_3p = integer(),
                 coords_5p = character(), coords_3p = character(), gene_5p = character(), gene_3p = character())) |>
  left_join(events |> select(event_key, sv_type, tumor_fragments, high_confidence, has_normal),
            by = "event_key", relationship = "many-to-one")
fusion_id <- c("group_id", "sample_id", "id_5p", "id_3p")
fusion_linx <- c("name", "reported", "phased", "fused_exon_5p", "fused_exon_3p", "coords_5p", "coords_3p",
                 "gene_5p", "gene_3p")
if (fusion_entries |> select(all_of(c(fusion_id, fusion_linx))) |> map_lgl(anyNA) |> any()) {
  stop("LINX fusion entries with a missing ID, name, reported, phased, fused exon, coordinate or gene", call. = FALSE)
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

# Transcript and coding context of each fusion breakend: LINX breakend.tsv
# transcriptId and codingType of fivePrimeBreakendId / threePrimeBreakendId,
# from the breakend lists of the PASS events (IDs are unique per tumor).
fusion_bnd <- map(c("start", "end"), \(s) {
  pass |>
    select(sample_id, id = str_c(s, "_linx_bnd_id"), transcript = str_c(s, "_linx_bnd_transcriptId"),
           coding = str_c(s, "_linx_bnd_codingType")) |>
    unnest_as(list(id = integer(), transcript = character(), coding = character()))
}) |>
  bind_rows()
if (anyDuplicated(fusion_bnd |> select(sample_id, id))) stop("LINX breakend ID not unique in a tumor", call. = FALSE)
bnd_of <- \(s) fusion_bnd |> rename_with(\(x) str_c(x, "_", s), c(transcript, coding))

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

# Fusions of two different genes with at least one protein-coding partner
# (user decisions 2026-11-23 and 2026-12-05).
fusion_two_genes <- fusion_all |> filter(gene_5p != gene_3p)
fusion_events <- fusion_two_genes |>
  filter(gene_5p %in% coding_genes | gene_3p %in% coding_genes) |>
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
    high_confidence = pair_value(one_sv, high_confidence_5p, high_confidence_3p, ":"),
    event_key = pair_value(one_sv, event_key_5p, event_key_3p, ";"),
    has_normal = has_normal_5p
  ) |>
  arrange(join_type, name, sample_id) |>
  transmute(
    group_id, sample_id, name, gene_5p, gene_3p, band_5p, band_3p, join_type = as.character(join_type), phased,
    transcript_5p, fused_exon_5p, transcript_3p, fused_exon_3p, break_5p, break_3p,
    sv_type, tumor_fragments, high_confidence, reported, has_normal, event_key
  )
# LINX writes exon 0 only where no splice junction is described: enhancer
# fusions and partners that are regions (C19MC). Anywhere else it would be
# an unexplained value.
exon0 <- (fusion_events$fused_exon_5p == 0 | fusion_events$fused_exon_3p == 0) &
  !(fusion_events$join_type == "enhancer" |
      fusion_events$gene_5p %in% fusion_regions | fusion_events$gene_3p %in% fusion_regions)
if (any(exon0)) stop("fused exon 0 in a fusion that is not an enhancer or region fusion", call. = FALSE)
# One row per fusion per tumor: a tumor has each fusion name once.
if (anyDuplicated(fusion_events |> select(sample_id, name))) {
  stop("a tumor with two LINX fusions of one name; the sheet needs a rule for it", call. = FALSE)
}

# ---- recurrent_gene: tumors per fusion partner gene -----------------------

# User decision of 2026-12-10: every gene that is gene_5p or gene_3p of a
# fusion_events row (any biotype), counted once per tumor however many
# fusions it is in there, over the coding_in_frame fusions (phased INFRAME
# and both breaks in coding sequence) and over all fusions; genes with 2 or
# more tumors in at least one count.
recurrent_gene <- bind_rows(
  fusion_events |> select(sample_id, join_type, gene = gene_5p),
  fusion_events |> select(sample_id, join_type, gene = gene_3p)
) |>
  mutate(in_frame = join_type == "coding_in_frame") |>
  group_by(gene) |>
  summarize(
    tumors_coding_in_frame = n_distinct(sample_id[in_frame]),
    tumors_all = n_distinct(sample_id),
    samples_coding_in_frame = join_set(sample_id[in_frame]),
    samples_all = join_set(sample_id),
    .groups = "drop"
  ) |>
  filter(if_any(starts_with("tumors_"), \(x) x >= 2)) |>
  mutate(band = unname(gene_band[gene]), .after = gene) |>
  arrange(desc(tumors_coding_in_frame), desc(tumors_all), gene)
# A protein-coding gene's fusion count in genes is over the same fusions.
same_count <- inner_join(recurrent_gene, genes, by = "gene", relationship = "one-to-one")
if (any(same_count$tumors_all != same_count$tumors_all_fusion)) {
  stop("recurrent_gene tumors_all differs from genes tumors_all_fusion", call. = FALSE)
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
            "left out of fusion_events and of the fusion counts of genes (the genes still count as disrupted and at a ",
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
            "only; recurrent_gene lists partner genes of any biotype. fusion_events lists the fusions of two genes with at least one protein-coding partner ",
            "({nrow(fusion_events)} of {nrow(fusion_two_genes)} fusions of two genes, counted per tumor). events_hc ",
            "lists the high-confidence events with a protein-coding gene in ",
            "start_gene, end_gene, *_disrupted_gene or *_driver_disruption ({nrow(events_hc)} of ",
            "{sum(events$high_confidence)}). events_all keeps every PASS event."
          ),
          pass_events_flagged = nrow(events_hc)) |>
  add_row(item = "fusion_events",
          definition = str_glue(
            "One row per LINX fusion per tumor: two genes that one SV, or a chain of two SVs, joins so that one ",
            "transcript could run from the 5' gene into the 3' gene. LINX predicts this from the DNA; no RNA is used ",
            "and the reading frame is not required. join_type says what the joined transcript would encode (see ",
            "glossary). This run: ",
            str_c(map_chr(join_levels, \(j) str_c(j, " ", sum(fusion_events$join_type == j))), collapse = ", "),
            ". {sum(fusion_events$reported)} are reported by LINX. {sum(str_detect(fusion_events$event_key, ';'))} ",
            "are made by two SVs."
          )) |>
  add_row(item = "recurrent_gene",
          definition = str_glue(
            "User decision of 2026-12-10. Each gene that is a 5' or 3' partner in fusion_events (any biotype), ",
            "counted once per tumor however many fusions it is in there. Two counts: tumors_coding_in_frame (only ",
            "coding_in_frame fusions: phased INFRAME and both breaks in coding sequence, a predicted chimeric protein) ",
            "and tumors_all (all fusion_events rows). Lists genes with 2 or more tumors in at least one count: ",
            "{nrow(recurrent_gene)} of {n_distinct(c(fusion_events$gene_5p, fusion_events$gene_3p))} partner genes; ",
            "{sum(recurrent_gene$tumors_coding_in_frame >= 2)} with 2 or more tumors in tumors_coding_in_frame. ",
            "For a protein-coding gene, tumors_all equals tumors_all_fusion of sheet genes."
          ))

# ---- write ---------------------------------------------------------------

sheets <- list(
  recurrent_gene = recurrent_gene,
  fusion_events = fusion_events,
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
  event_key = "Unique ID of the SV event: sample_id:VCF ID of the start breakend. fusion_events: the SV event that makes the fusion; for a fusion made by two SVs, the two keys joined with ; (5' SV first).",
  sv_type = "LINX SV type: DEL, DUP, INV, INS, BND (translocation) or SGL (single breakend: only one side mapped). fusion_events: for a fusion made by two SVs, one type per SV joined with : (5' SV first).",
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
  fusions = "LINX fusions this event takes part in (fusion.tsv name, 5' gene_3' gene; @IGH etc. for enhancer partners), each once, including fusions of a gene with itself (left out of fusion_events; see rule sheet, same_gene_fusions); sorted, several joined with ;. A fusion made by two SVs of a chain is listed on both events.",
  reported_fusions = "Those of fusions that LINX reports (fusion.tsv reported TRUE).",
  cluster_type = "LINX resolved type of the event's cluster (clusters.tsv resolvedType), e.g. DEL, DUP, UNBAL_TRANS, LINE, COMPLEX, LOW_VAF.",
  cluster_size = "Number of SVs in the event's LINX cluster (clusters.tsv clusterCount).",
  tumor_fragments = "Tumor fragments supporting the event (PURPLE SV VCF FORMAT VF, tumor). fusion_events: for a fusion made by two SVs, one value per SV joined with : (5' SV first).",
  start_af = "PURPLE purity-adjusted allele fraction at the start breakend (INFO PURPLE_AF).",
  end_af = "PURPLE purity-adjusted allele fraction at the end breakend; empty for single breakends.",
  has_normal = "TRUE if the group has a matched normal.",
  other_patients_with_event = "Other groups with the same two-breakend event (both breakends within 50 bases, same orientations, one SV) in their somatic calls (PASS and PON records) or germline calls; sorted, several joined with ;. Empty for one-breakend events, also when flag_other_patients is set, and for every event of a cohort of one group.",
  flag_other_patients = "See sheet rule, item flag_other_patients. Empty for every event of a cohort of one group: there is no other patient to compare with, so the flag is not defined, neither TRUE nor FALSE.",
  flag_population = "See sheet rule, item flag_population.",
  flag_linx_artifact = "See sheet rule, item flag_linx_artifact.",
  flag_region = "See sheet rule, item flag_region.",
  n_flags = "Number of flags set: 0 to 4; 0 to 3 where flag_other_patients is not defined (empty), which is not counted.",
  high_confidence = "TRUE if no flag is set (n_flags = 0), among the flags that are defined: four, or three where flag_other_patients is empty. Sheet events_hc holds those with a protein-coding gene in a gene column (sheet rule, protein_coding). fusion_events: the value of the fusion's SV event; for a fusion made by two SVs, one value per SV joined with : (5' SV first).",
  # genes
  gene = "Gene name (Ensembl, as LINX writes it).",
  role = "Driver gene panel role (ONCO or TSG); empty if the gene is not on the panel, or has no LINX breakend.tsv row (a gene only in start_gene/end_gene; Prism/docs/SV_REPORT.md 5.5).",
  tumors_hc_disrupted = "Tumors with a high-confidence event whose breakend disrupts the gene's canonical transcript (start/end_disrupted_gene).",
  tumors_all_disrupted = "As tumors_hc_disrupted, over all PASS events.",
  tumors_hc_fusion = "Tumors with a high-confidence event in a LINX fusion with the gene as 5' or 3' partner (fusion_gene_5p/3p: the gene at the fusion's breakend). Fusions of two different genes only (rule sheet, same_gene_fusions).",
  tumors_all_fusion = "As tumors_hc_fusion, over all PASS events.",
  tumors_hc_at_breakend = "Tumors with a high-confidence event that has the gene in start_gene or end_gene.",
  tumors_all_at_breakend = "As tumors_hc_at_breakend, over all PASS events.",
  samples = "Tumors (sample_id) behind the row's all-PASS counts (gene disrupted, in a fusion or at a breakend); sorted, joined with ;.",
  hc_events = "event_key of the high-confidence events behind the row's counts (gene disrupted, in a fusion or at a breakend); joined with ;.",
  # recurrent_gene
  band = "Cytoband of the gene, as band_5p. No band for a region partner (for example C19MC).",
  tumors_coding_in_frame = "Tumors with a coding_in_frame row of fusion_events (phased INFRAME, both breaks in coding sequence: a predicted chimeric protein) with the gene as gene_5p or gene_3p. A tumor counts once however many such fusions it has.",
  tumors_all = "Tumors with any fusion_events row with the gene as gene_5p or gene_3p, counted once per tumor. For a protein-coding gene equal to tumors_all_fusion of sheet genes.",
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
  pass_events_flagged = "Number of PASS events with the flag set; empty for a flag that is not defined in this cohort (high_confidence row: events with no flag; pass_events row: all PASS events; same_gene_fusions row: PASS events with such a fusion; protein_coding row: events in events_hc; genes, fusion_events and recurrent_gene rows: empty).",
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
