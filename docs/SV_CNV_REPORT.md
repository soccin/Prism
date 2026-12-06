# Unified SV + CNV report: `scripts/svCnvReport.R`

One workbook that holds the somatic structural variants and the somatic
copy number records of the cohort together, at two levels:

- **genes**: what happened to each gene, per tumor and over the cohort;
- **genomic coordinates**: every record with its positions.

The SV side is the SV report (`SV_REPORT.md`). The copy number side is
the ORANGE CNV report (`CNV_REPORT.md`), used as a stand-in until the
Prism CNV report exists (user decision of 2026-11-25). Everything this
report says about copy number is limited to what ORANGE reports; the
limits and the other open points are in `SV_CNV_ISSUES.md`.

Contents:

1. Running it
2. The workbook
3. Sheet `records`: the coordinate level
4. Linking copy number segments to SV events
5. Sheet `gene_by_tumor`
6. Sheet `genes` and the counting rule
7. Checks
8. Results of this run

## 1. Running it

```
Rscript --vanilla Prism/scripts/svCnvReport.R [OUT_DIR] [SV_DIR] [CNV_DIR] [SV_CNV_DIR]
```

Defaults: `out`, `res/prism/sv`, `res/prism/cnv`, `res/prism/sv_cnv`.
Run `svReport.R` and `orangeCnvReport.R` first. Seconds.

| Input | Used for |
|---|---|
| `SV_DIR/prism_sv_events.csv` | every PASS somatic SV event, with its genes, fusions and flags |
| `SV_DIR/prism_sv_report.xlsx`, sheet `fusions_real` | the 5' and 3' gene of each fusion name |
| `SV_DIR/prism_sv_report.xlsx`, sheet `genes` | a check: the SV gene counts made here must equal it |
| `CNV_DIR/orange_cnv_report.xlsx`, sheets `somatic_gains_dels`, `arm_gains_losses`, `driver_gene_panel`, `samples` | the copy number records, the panel, the tumors |
| `OUT_DIR/<group>/purple/<sample>.purple.cnv.somatic.tsv` | only the centromere position and length of each chromosome (arm bounds) |

The script reads the two finished reports, not the pipeline files, so
it cannot disagree with them. When the Prism CNV report replaces the
ORANGE one, the copy number input is the part to change.

Outputs, in `SV_CNV_DIR`:

- `prism_sv_cnv_report.xlsx`
- `prism_sv_cnv_genes.csv`, `prism_sv_cnv_gene_by_tumor.csv`,
  `prism_sv_cnv_records.csv`: the first three sheets.

Germline records are left out (user decision): the SV report is somatic
only, and a germline record must not count as a tumor alteration.

## 2. The workbook

| Sheet | One row is | Rows (this run) |
|---|---|---|
| `genes` | a gene with any record | 12,026 |
| `gene_by_tumor` | a gene in a tumor, with any record | 19,185 |
| `records` | an SV event, a copy number segment or an arm gain or loss | 20,401 |
| `about` | an item: a definition, a limit, a count | 26 |
| `glossary` | a column, the sheets that have it, what it holds | 95 |

Cells with several values hold them sorted and joined with `;`. The
script stops if a column has no glossary description or a description
matches no column.

## 3. Sheet `records`: the coordinate level

One row per record. `record` says which kind:

| `record` | One row is | `type` | Rows |
|---|---|---|---|
| `SV` | a PASS somatic SV event (every row of `prism_sv_events.csv`) | LINX type: BND, DEL, DUP, INV, INS, SGL | 20,190 |
| `CNV` | a copy number segment holding one or more ORANGE gene records | the ORANGE types of its genes: AMP, PARTIAL_AMP, DEL, LOH | 71 |
| `ARM` | an ORANGE arm gain or loss | GAIN, LOSS | 140 |

Rows are sorted by tumor, chromosome, `start`, then ARM, CNV, SV, so an
arm record comes before the segments and events on that arm.
`record_key` is the row key: the SV report's `event_key`,
`sample_id:chromosome:start-end` for a segment,
`sample_id:chromosome:arm` for an arm.

**SV rows.** An event is one row, placed at its start breakend
(`chrom`, `start`). The end breakend is in `end` when it is on the same
chromosome, and in `chrom2`, `pos2` when it is on another one; a single
breakend has neither. Sorting by position therefore does not bring an
event to its second breakend (issue 2.1 of `SV_CNV_ISSUES.md`). Every
PASS event is listed, with the five flags and `high_confidence` of the
SV report as columns; nothing is filtered.

**CNV rows.** ORANGE's somatic records are per gene. The only position
ORANGE gives a record is the PURPLE segment with the lowest copy number
in the gene (`cnv.gene.tsv` `minRegionStart`, `minRegionEnd`: the
bounds of a segment of `cnv.somatic.tsv`, not clipped to the gene;
`GeneCopyNumberBuilder`, purple-v4.4). That segment is the CNV row.
Gene records of one tumor on the same segment are one row, with the
genes in `cnv_genes` and their types in the same order in
`cnv_gene_types`. The script stops if records on one segment differ in
copy number, support, method or window count, or if two segments of a
tumor overlap. `copy_number` is the segment's copy number (ORANGE
`minCopyNumber`).

Two limits follow from using ORANGE (sheet `about`, item `records_CNV`):

- a gain or loss that holds no reported panel gene has no row;
- for AMP, PARTIAL_AMP and LOH records the segment is the gene's
  lowest-copy-number segment, not the whole gained or LOH region.

**ARM rows.** `start` and `end` are the arm bounds PURPLE uses: the p
arm is 1 to centromere - 1, the q arm centromere to chromosome end.
The centromere is the start of the segment PURPLE marks `CENTROMERE`
(`PurpleSupportSegmentFactory.addCentromere`, purple-v4.4); the script
reads it from `cnv.somatic.tsv` and stops if it differs between tumors.
`copy_number` is ORANGE's `copyNumber`, which is the arm's median;
`arm_mean_copy_number` is the mean, which ORANGE's rule uses
(`CNV_REPORT.md`, section 4.4).

`arm` (P or Q) is filled for every row from the same centromere
positions.

## 4. Linking copy number segments to SV events

LINX names a gene on an SV only when the gene is at or near a breakend
(`SV_REPORT.md`, section 5.1). An SV that removes or gains a whole gene
does not name it. The link is made by position instead.

**Rule.** A segment end and a breakend are the same point when they are
in the same tumor, on the same chromosome and at most 1 base apart.
The 1 base is what the data show, not a rule read in the PURPLE source:
over all segments of the first run of the cohort (2026-11-25; not
redone on the current run), 22,000 of the 22,010 segment starts with SV
support are within 1 base of a PASS breakend (`SV_CNV_ISSUES.md`, issue
2.8).

- A CNV row names the PASS events at its start (`start_event`) and at
  its end (`end_event`), and whether any of them is high confidence
  (`start_event_hc`, `end_event_hc`).
- An SV row names the CNV rows it bounds (`bounds_cnv`) and their genes
  (`bounds_cnv_genes`).
- `gene_by_tumor` lists the bounding events of a gene's segments in
  `cnv_bounding_events`, separate from the events that name the gene
  (`sv_events`).

The link changes no flag and adds no gene count. An event that bounds a
deletion is the same alteration as the deletion.

`start_support` and `end_support` are PURPLE's own statement of what
supports each segment end (an SV type, `MULTIPLE`, `CENTROMERE`,
`TELOMERE` or `NONE`). In this run every end with SV support is linked
to a PASS event, and no end with another support is.

## 5. Sheet `gene_by_tumor`

One row per gene and tumor with any record. The key (`gene`,
`sample_id`) is unique; the script stops otherwise. Every count of
sheet `genes` is made from these rows.

| Columns | Hold |
|---|---|
| `sv_disrupted_all`, `sv_disrupted_hc` | a PASS / high-confidence event of the tumor disrupts the gene |
| `sv_fusion_all`, `sv_fusion_hc` | such an event is in a LINX fusion of two different genes with the gene as partner |
| `sv_at_breakend_all`, `sv_at_breakend_hc` | such an event has the gene at or near a breakend |
| `cnv_types` | the ORANGE record types of the gene in the tumor |
| `altered_all`, `altered_hc` | the gene is altered in the tumor (section 6) |
| `cnv_min_copy_number`, `cnv_max_copy_number`, `cnv_min_minor_allele_copies` | ORANGE's copy numbers of the gene |
| `cnv_records`, `cnv_bounding_events`, `cnv_bounding_hc_events` | the gene's CNV rows and the events at their ends |
| `sv_fusions`, `sv_events`, `sv_hc_events` | the fusions and events that name the gene |

A gene with ORANGE records for two transcripts in one tumor is one row
(`cnv_transcripts` lists both).

Fusions of a gene with itself are not fusions here, as in the SV report
(`SV_REPORT.md`, section 3): they stay in `fusions` of the SV rows and
are left out of `sv_fusions` and of the fusion and altered counts.

## 6. Sheet `genes` and the counting rule

One row per gene. Every count is a number of distinct tumors.

**Altered** (user decision of 2026-11-25). A gene is altered in a tumor
when at least one of these holds there:

- an SV disrupts it (LINX);
- it is the 5' or 3' partner of a LINX fusion of two different genes;
- ORANGE has an AMP, PARTIAL_AMP, DEL or LOH record for it.

A gene that is only at or near a breakend is not altered; it keeps its
own `at_breakend` counts.

**No double counting.**

- The unit is the tumor. A tumor with a deletion and two SVs in one
  gene is one row of `gene_by_tumor` and counts once.
- The SV events at the ends of a copy number segment add no count.
- The per-kind counts share tumors, so they must not be added up. Only
  `tumors_all_altered` and `tumors_hc_altered` say in how many tumors
  the gene is altered.

| Column | Tumors in which |
|---|---|
| `tumors_all_altered` | the gene is altered, using every PASS event |
| `tumors_hc_altered` | the gene is altered, using only high-confidence events |
| `tumors_*_disrupted`, `tumors_*_fusion`, `tumors_*_at_breakend` | as in sheet `genes` of the SV report |
| `tumors_AMP`, `tumors_PARTIAL_AMP`, `tumors_DEL`, `tumors_LOH` | ORANGE has a record of that type |

Copy number records have no confidence tier, so they count in both
altered columns.

**Empty is not zero.** A copy number count is empty when ORANGE cannot
report that kind for the gene: the gene is not on the driver gene
panel, or the panel does not report the kind for it
(`reportAmplification`, `reportDeletion`, `reportLoh`), or the gene is
in PAR1 or PAR2 (`par_gene` on sheet `driver_gene_panel` of the ORANGE
CNV report): since 2026-12-05 the ORANGE CNV report leaves the copy
number records of those genes out (`CNV_REPORT.md` 3.6,
`SV_CNV_ISSUES.md` 1.2). Their SV events are kept and counted. Empty
means not assessed; 0 means assessed and none reported. The script
stops if a record exists for a kind the panel does not report for its
gene, or for a PAR gene.
`in_driver_panel` and `role` (the panel's ONCO or TSG) are columns.

**Which genes.** Every gene with a record is listed: the genes of
`gene_by_tumor`. There is no tumor-count cutoff (user decision of
2026-11-25: with 14 tumors a 2-tumor rule may be too strict, and it
replaced an earlier 2-tumor rule). Filter on the count columns, for
example `tumors_all_altered` of 2 or more. Sorted by
`tumors_hc_altered`, then `tumors_all_altered` (both descending), then name.

`samples_altered` lists the tumors of `tumors_all_altered`;
`samples_any_record` every tumor with a record of the gene.

A record type other than AMP, PARTIAL_AMP, DEL or LOH (HET_DEL, which
the panel of this run reports for no gene) stops the script: whether it
makes a gene altered has not been decided.

## 7. Checks

The script stops on any of these:

- an input file or column is missing; `event_key` repeats; a record
  belongs to a tumor that is not in sheet `samples`; a chromosome other
  than chr1 to chr22, chrX, chrY;
- `high_confidence` is not TRUE or FALSE on every row; an event has no
  start position; an SV on one chromosome ends before it starts;
- sheet `samples` lists a tumor twice; `fusions_real` lists a name
  twice or gives a fusion more than one 5' or 3' gene;
- a chromosome in `cnv.somatic.tsv` does not have exactly one
  centromere segment start; an arm record has no arm bounds;
- a `gene_by_tumor` row has no gene;
- a fusion of two different genes on an event is not in `fusions_real`;
- an ORANGE record of a gene outside the panel, of a kind the panel does
  not report for the gene, of a PAR gene, or of a type with no decision;
  the panel sheet has no `par_gene` column, or it is not TRUE or FALSE
  on every row;
- records on one segment disagree; two segments of a tumor overlap;
- (`gene`, `sample_id`) repeats in `gene_by_tumor`;
- an altered count is above the number of tumors, below the largest of
  its per-kind counts, above their sum, or `tumors_hc_altered` is above
  `tumors_all_altered`;
- sheet `genes` does not hold every gene of `gene_by_tumor` exactly
  once;
- the SV counts differ from sheet `genes` of the SV report, or the genes
  reaching 2 tumors in an SV count are not exactly that sheet's genes;
- the copy number counts differ from the gene and tumor pairs per type
  of sheet `somatic_gains_dels`; a gene record is on no segment row or
  on two;
- `records` loses or repeats a record; the links read from the CNV rows
  differ from the links read from the SV rows;
- the centromere or length of a chromosome differs between tumors;
- the glossary and the columns differ.

Checks made once, outside the script, on the first run of the cohort
(2026-11-25; not redone on the current run):

- **Independent recount.** `tumors_all_altered` and `tumors_hc_altered`
  were recomputed for all 8,249 genes from the two input reports by a
  different route (a set of tumors per gene, filled event by event).
  No difference. Rerun after sheet `genes` was changed to list every
  gene: no difference.
- **Negative tests.** The script was run on an unchanged copy of its
  inputs and on 11 changed copies. The unchanged copy gave byte-identical
  CSVs. Every changed copy stopped with the expected message: a repeated
  event, a removed disrupted gene, an unknown fusion, flipped
  `high_confidence`, a HET_DEL record, a gene outside the panel, a kind
  the panel does not report, inconsistent records on a segment, a
  missing tumor, a missing column, overlapping segments.

## 8. Results of this run

2026-12-05, second pipeline run of the cohort, 14 tumors (8 with a
matched normal). The copy number side is after the PAR rule (the 6
CRLF2 records are not in the ORANGE CNV report).

| Item | Count |
|---|---|
| SV rows (PASS events) | 20,190 |
| of those high confidence | 8,697 |
| CNV rows (segments) | 71 |
| ORANGE gene records behind them | 85 (83 gene and tumor pairs) |
| ARM rows | 140 |
| Segment ends with SV support | 123 of 142 |
| of those linked to a PASS event | 123 |
| of those linked to a high-confidence event | 82 |
| SV events that bound a segment | 110 |
| of those that name none of the segment's genes | 78 |
| Rows of `gene_by_tumor` | 19,185 |
| of those altered (all PASS) | 11,654 |
| of those altered (high confidence) | 6,045 |
| Gene and tumor pairs with a copy number record that an SV also names | 29 of 83 |
| Genes on sheet `genes` (every gene with a record) | 12,026 |
| of those altered in 1 or more tumors (all PASS) | 7,616 |
| of those altered in 2 or more tumors (all PASS) | 2,563 |
| of those altered in 2 or more tumors (high confidence) | 909 |
| of those with 2 or more tumors in at least one count | 4,130 |

Of the 4,130 genes with 2 or more tumors in at least one count, 80 are
not on the SV report's `genes` sheet: 8 reach 2 tumors in a copy number
count and 72 only in the combined altered count.

CNV rows by type: DEL 31, AMP 20, PARTIAL_AMP 12, LOH 8. 9 of the 14
tumors have a CNV
row; 56 of the 71 rows are in the 6 tumors without a matched normal.
