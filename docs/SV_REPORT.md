# SV report: `scripts/svReport.R`

The SV report is the workbook people read about the somatic structural
variants (SVs) of a cohort: the events, the genes LINX puts at their
breakends, the fusions of two genes LINX calls, and for each event four
flags of evidence that it may not be a real tumor event. Events with no
flag are the high-confidence set. The gene sheet counts tumors over the
high-confidence events and over all PASS events side by side; the fusion
sheet, `hc_fusions`, lists the fusions that are plausible from the DNA
and high confidence, and the fusions LINX reports, in each tumor; and
the first sheet counts the tumors in which each fusion partner gene is
in a fusion.

Every statement about a Hartwig tool below was checked in its source
code at the tag the run used (LINX `linx-v2.3.1`, hmftools repository)
and, where possible, against this run's files. Where the tool's README
says something else, this is marked **README differs**. Interpretations
that are the user's, not the tool's, are marked as user decisions.
This document was checked against the code by an independent review on
2026-11-23 and corrected where it differed. Numbers are from the second
pipeline run of the cohort (SV table and report of `postOA.sh` job
2794927, 2026-12-30), except where a passage names an earlier job or
date, or says it is from the first run (SV table of job 13376226,
2026-11-23 to 2026-11-25): those measurements were made by hand and
were not redone. Numbers marked "15 groups" are from the first report
with the sheet `hc_fusions` (test job 3318511, 2027-01-01), on the SV
table of a later run with 15 groups (built 2026-12-31). The two runs
differ, so their numbers cannot be compared with each other.

Until 2026-12-30 the report had a fifth flag, `flag_own_normal`, and a
BAM part in `flag_other_patients`, both from Prism's BAM recount (6.7).
Records of earlier reports (section 9) have the numbers of that time.

Contents:

1. Why the report exists
2. Running it
3. The workbook
4. Which events
5. Genes and fusions: what LINX provides
6. High-confidence events: the four flags
7. The recurrent_gene, genes and hc_fusions sheets
8. How the SV table (Parquet) is built
9. Checks
10. Issues we had making it
11. Results of this run
12. Open points
13. The ORANGE SV report (`scripts/orangeSvReport.R`)

## 1. Why the report exists

The request for the cohort analysis asked for two things about SVs:

1. summaries of how often each gene is hit, by fusion, disruption or
   other event, sortable by frequency; and
2. the genomic addresses of the breakpoints behind recurrent
   disruptions across samples, to decide whether they are artifacts.
   The request named genes that came up as frequent targets (ERBB4,
   CRLF2, CUX1).

LINX answers the first part only in part, and the second not at all:
it annotates each SV, but nothing in its output says whether the same
break is in another patient, in the patient's own normal, in a
population SV call set, or in a region where reads map poorly. Earlier
in this project we also found patient-specific artifact translocations
that the SV panel of normals (applied by ESVEE) and the callers'
thresholds do not remove.

So there are two files, with two jobs:

| File | Job | Who reads it |
|---|---|---|
| `res/prism/db/sv_cohort_filtered.parquet` (the SV table, 401 columns, `postOA.sh`) | Evidence store: every PURPLE SV record with everything PURPLE, ESVEE and LINX wrote for it, plus the evidence Prism computes (other patients, population sets, region tracks) | Analysts; this script |
| `res/prism/sv/prism_sv_report.xlsx` (this report) | The answer: events, genes, fusions, with a stated confidence rule | Biologists, clinicians |

The report reads the SV table and, for the number of groups and
normals, `samples.tsv` next to it. Its gene and fusion columns could
have been taken from the LINX files directly; its flags could not,
because three of the four flags use evidence that only Prism computes.

## 2. Running it

```
Rscript --vanilla Prism/scripts/svReport.R [DB_DIR] [OUT_DIR] [OA_DIR]
```

`postOA.sh` runs it after building the SV table (section 8). To run it
alone, run it from the project folder after `postOA.sh`. `DB_DIR`
defaults to `res/prism/db`, `OUT_DIR` to `res/prism/sv`, `OA_DIR` (the
oncoanalyser output) to `out`. From `OA_DIR/logs/<group>/` it reads
LINX's task scripts (`linx_somatic.<group>.command.sh` and `.run`) to
find the Ensembl data cache and known fusion file LINX used
(`-ensembl_data_dir`, `-known_fusion_file`), for gene biotypes and
bands (section 3). It takes under a minute and little memory. A rerun
replaces both outputs. Rerun it after every rebuild of the SV table
outside `postOA.sh`.

Outputs:

- `res/prism/sv/prism_sv_report.xlsx`: the workbook (section 3).
- `res/prism/sv/prism_sv_events.csv`: the `events_all` sheet as CSV.

It needs `Rscript` with the R packages `tidyverse`, `fs`, `nanoparquet`
and `openxlsx`. The workbook is written with an explicit window size,
Arial font, a frozen header row on every sheet and filters on the five
data sheets. Column widths are set from the header and all rows, at most
60 units; the six gene list columns of `events_hc` and `events_all` have
a fixed width of 12 (`prism_methods.md` section 8).

## 3. The workbook

| Sheet | One row is | Rows (15 groups) |
|---|---|---|
| `recurrent_gene` | a gene that is a partner in a LINX fusion of two different genes with at least one protein-coding partner (any biotype), in 2 or more tumors by at least one count | 499 |
| `hc_fusions` | a LINX fusion in one tumor (predicted from the DNA; 5.6) that LINX reports, or that is high confidence and passes LINX's checks (section 7) | 431 |
| `genes` | a protein-coding gene named at a breakend, disrupted, or in a fusion, in 2 or more tumors by at least one count | 3,395 |
| `events_hc` | a high-confidence event (no flag) with a protein-coding gene in a gene column | 7,711 |
| `events_all` | a PASS somatic SV event, with its flags | 22,229 |
| `rule` | a flag, term, exclusion or reason code, with its definition and count | 22 |
| `glossary` | a column name, the sheets that have it, and what it holds | 72 |

The fusion sheet was named `fusions_real` until 2026-12-07, when the
user renamed it `putative_fusions` (user decision). "real" meant only
"two different genes", not validated. On 2026-12-09 the user replaced
it with `fusion_events` (user decision): one row per LINX fusion per
tumor instead of one row per fusion name with tumor counts, with the
frame, what the join would encode, the transcripts and exons joined,
the break positions and the SV events behind it (section 7). The same
fusions are kept: the rows are the (tumor, name) pairs of the old
sheet. Passages below that record earlier checks keep the old names.
On 2026-12-10 the user added `recurrent_gene` as the first sheet
(section 7).

On 2027-01-01 the user replaced `fusion_events` with `hc_fusions` (user
decisions). The old sheet had every LINX fusion of two genes, more than
1,600 in one tumor, while ORANGE lists only the fusions LINX reports,
which need a gene on Hartwig's known fusion lists. `hc_fusions` is
between the two: the fusions that are plausible from the DNA and high
confidence, for every gene, and the fusions LINX reports. The decisions:

- A fusion is high confidence if at least one of its SVs is a
  high-confidence event. This replaces the value per SV of 2026-12-09.
- A fusion LINX reports is on the sheet whatever its flags are and
  whatever LINX's strict limits say: sensitivity for known pairs comes
  first.
- Enhancer fusions stay on the sheet if they are high confidence.
- Each fusion that is not on the sheet stays on the events sheets, with
  the reasons, in the new column `not_hc_fusions`.
- `recurrent_gene` has a count of the tumors with an `hc_fusions` row,
  and `tumors_hc_fusion` of `genes` counts the same.
- No protein domain check, and no LINX run with other known fusion lists
  (section 7, "Differences from LINX").

Passages below that record earlier checks keep the name `fusion_events`.

Three choices made by the user on 2026-11-23 shape these sheets:

- **Same-gene fusions are not counted as fusions.** A LINX fusion whose
  5' and 3' breakends are in the same gene (`gene_5p` = `gene_3p`) joins
  two parts of one gene, not two genes; the user treats these as
  cryptic splice products, not fusions. (LINX itself calls no splicing:
  it has already dropped same-gene pairs of different transcripts,
  non-coding pairs and pairs within one intron,
  `FusionFinder.isIrrelevantSameGene`; what remains joins two exons or
  introns of one transcript through an SV, an intragenic
  rearrangement. This run: 102 fusions from 72 DEL, 31 DUP and 4 INV
  events, none reported.) They are left out of
  `hc_fusions`, also if LINX reports them (user decision of 2027-01-01;
  LINX can report one of its EXON_DEL_DUP list), and of the fusion counts of `genes`, and kept in the
  `fusions` and `reported_fusions` columns of the events sheets, which
  list every LINX fusion of the event. This run: 102 such fusions on 107
  PASS events in 12 tumors (row `same_gene_fusions` of `rule`). These
  genes still count as disrupted and at a breakend.
- **`genes` lists only genes with 2 or more tumors** in at least one of
  its six counts.
- **`genes` has a `samples` column** (before `hc_events`): the tumors
  behind the all-PASS counts. (The per-name fusion sheet had one too
  until it was replaced on 2026-12-09; the fusion sheet now has the
  tumor on every row.)

Three more, made by the user on 2026-12-05 (row `protein_coding` of
`rule`):

- **Protein-coding genes only.** A gene is protein-coding if the
  Ensembl biotype of its canonical transcript in the Ensembl data cache
  LINX used (`ensembl_trans_exon_data.csv`) is protein_coding (19,281
  genes). lncRNA (including the LINC genes), miRNA, pseudogenes and the
  immunoglobulin and T-cell receptor gene segments (`IG_*_gene`,
  `TR_*_gene`) are not. `genes` lists protein-coding genes only.
  (`recurrent_gene`, added 2026-12-10, lists fusion partner genes of
  any biotype, by user decision.)
- **The fusion sheet (now `hc_fusions`) keeps a fusion only with at least
  one protein-coding partner**, so enhancer fusions (`@IGH`, `@BCL11B` etc., whose 5' gene
  is an immunoglobulin segment or a LINC gene) stay when their 3' gene
  codes. It has the cytoband of each partner, `band_5p` and `band_3p`,
  with the chromosome in front (`14q32.33`), from the same Ensembl data
  (`ensembl_gene_data.csv` `Chromosome` and `KaryotypeBand`). A partner
  that LINX's known fusion data defines as a region, not a gene
  (`FIVE_PRIME_RANGE`/`THREE_PRIME_RANGE`, for example C19MC), has no
  band and is not protein-coding.
- **`events_hc` keeps the high-confidence events with a protein-coding
  gene** in `start_gene`, `end_gene`, `*_disrupted_gene` or
  `*_driver_disruption`. `events_all` and the CSV keep every PASS
  event.

In the events sheets the six gene columns are 12 characters wide; the
other columns are sized to their content.

The glossary describes every column of every sheet once (a column on
several sheets has one row listing them, joined with ", " in sheet
order). The script stops if a column has no description or a
description matches no column, so no column can be added or removed
without the glossary; whether a description's text is right is checked
by reading, as in this document.

In the other sheets, cells with several values (genes, fusions, event
keys, groups, samples) hold them sorted and joined with `;`. In
`hc_fusions`, a fusion made by two SVs has the two event keys in
`event_key` joined with `;`, and one value per SV in `sv_type` and
`tumor_fragments` joined with `:`, 5' SV first (user decision of
2026-12-09); `high_confidence` is one value per fusion (user decision of
2027-01-01). An empty
cell means none, except where a test does not apply: for example
`other_patients_with_event` is empty for every one-breakend event, and
`end_*` columns are empty for single breakends unless LINX filled them
(section 5.3).

## 4. Which events

One row per SV event of PURPLE's somatic SV VCF with FILTER `PASS`. In
the SV table the FILTER values are:

| FILTER | Events | In the report |
|---|---|---|
| PASS | 20,190 | yes |
| INFERRED | 7,396 | no: copy-number breakpoints PURPLE inferred from read depth, not SV calls |
| PON | 1,196 | no: matched the SV panel of normals, a filter ESVEE applies (`-pon_sv_file`, `-pon_sgl_file` in `esvee.*.command.sh`); PURPLE keeps the label; LINX does not analyze them |

The table has no event with more than one FILTER value. LINX analyzed
every PASS event (the script stops otherwise). An event is one row of
the SV table: a two-breakend SV (DEL, DUP, INV, INS, BND) or a single
breakend (SGL, only one side mapped). `sv_type` is LINX's type.

| sv_type | PASS events | High confidence |
|---|---|---|
| BND (translocation) | 11,480 | 5,365 |
| DEL | 2,347 | 1,118 |
| DUP | 1,555 | 634 |
| INS | 134 | 29 |
| INV | 881 | 643 |
| SGL | 3,793 | 1,050 |

`event_key` (`sample_id:VCF ID of the start breakend`) is unique over
the cohort and is the row key. LINX's own `svId` is numbered within a
sample; join to LINX files on `sample_id` and `svId` (in the SV table:
`linx_svId`).

## 5. Genes and fusions: what LINX provides

All gene and fusion columns of the report come from LINX. On the events
sheets they are unchanged apart from sorting and de-duplication, and
`hc_fusions` and `not_hc_fusions` divide the fusions by the rule of
section 7; the gene fusion counts leave out same-gene fusions; the `genes` sheet keeps only protein-coding
genes with 2 or more tumors in at least one count, and
`recurrent_gene` only partner genes with 2 or more tumors in at
least one count (section 3). No other gene annotation is used
(decision of 2026-11-23: no annotator is written here). It is
therefore essential to know exactly what LINX annotates. LINX was run
with `-ensembl_data_dir`, `-known_fusion_file` and `-driver_gene_panel`
and no option that changes the distances below
(`linx_somatic.*.command.sh`).

The counts in 5.1 to 5.4 and in the first row of the table in 5.5 were
measured by hand on the first run of the cohort (2026-11-23) and not
redone on the current run. They illustrate LINX's rules, which do not
depend on the run.

### 5.1 Which genes LINX attaches to a breakend

Source: `EnsemblDataCache.findGeneRegions` (hmf-common) and
`BreakendGenePrep.setSvGeneData` / `findGeneAnnotationsBySv` (LINX).

- Genes come from Hartwig's Ensembl file
  (`common/ensembl_data/ensembl_gene_data.csv`, 39,500 genes, every
  biotype: protein coding, lncRNA, pseudogenes, snRNA and others).
- A gene is attached when the breakend lies in the gene's span, or up
  to 100,000 bases before its 5' end, taking the strand into account
  (forward strand: from GeneStart - 100,000 to GeneEnd; reverse strand:
  from GeneStart to GeneEnd + 100,000). The 100,000 is LINX's
  `fusion_gene_distance` default (`FusionCommon.DEFAULT_PRE_GENE_PROMOTOR_DISTANCE`),
  used because fusion finding is on.
- There is no window on the 3' side in general: a breakend 1 base past
  a gene's 3' end is not attached to that gene. Two exceptions are
  configured in LINX:
  - Downstream windows for a few genes from the known fusion file (the
    README names BCL2 and MYC; `SpecialFusions`, then
    `EnsemblDataCache.findGeneRegions`). Breakends found that way have
    region type `DOWNSTREAM` (43 transcript rows in the cohort, 31 on
    PASS events).
  - A 250,000-base window (`MAX_UPSTREAM_DISTANCE_ENHANCER_KNOWN`) when
    the breakend lies within 250,000 bases before the 5' end of a 3'
    gene of a known IG-enhancer pair. The larger window is then used for
    every gene near that breakend, not only for that gene
    (`BreakendGenePrep.getPreGeneDistance`).
- No distance from the breakend to the gene's 5' end is written. The
  only distance in `breakend.tsv` is `nextSpliceDistance` (in the SV
  table `{side}_linx_bnd_nextSpliceDistance`): the distance to the next
  splice acceptor or donor in the direction the breakend faces. For a
  breakend before a gene and facing it, that is the distance to the
  start of the transcript's second exon (its first splice acceptor),
  not to the gene.

The README agrees on 100 kb ("within 100kb upstream of the 1st base of
the transcript").

### 5.2 `breakend.tsv`: one row per breakend and transcript

Source: `FusionDisruptionAnalyser.buildTranscriptList`,
`BreakendGenePrep.createBreakendTranscriptData`,
`DisruptionFinder.matchesDisruptionTranscript`.

For each attached gene LINX writes:

- the canonical transcript;
- for a driver gene panel gene with disruption reporting on, also the
  transcripts the panel lists for it (`additionalReportedTranscripts`;
  `DisruptionFinder.getDisruptionGeneTranscripts`);
- any other transcript used in a fusion.

A transcript gets no row when the breakend lies past its 3' end.
Single breakends: genes attached to the end of a single breakend
through the alignments of its inserted sequence (5.3) get rows only
when they are in a fusion ("by default don't include SGL alt-mappings"
in `buildTranscriptList`; 4 PASS single breakends have end rows), and
single or inferred breakends that LINX linked to each other
(SGL_MAPPED_INF, 6.4) get no rows. In the cohort 64,474 of the 64,996
rows are canonical. `regionType` is
EXONIC or INTRONIC (in the transcript), UPSTREAM (before it, within the
window of 5.1), DOWNSTREAM (special windows only), or IG: a record LINX
creates for the immunoglobulin enhancer partner of an enhancer fusion,
with a transcript named after the region (`@IGH` and the like;
`FusionFinder.generateEnhancerTranscript`), not a real transcript.
`disruptive` and `reportedStatus` are defined in `ACTUAL_METHODS.md`
(LINX section; both checked in the code).

**README differs:** it says one record per canonical transcript plus
records for non-canonical transcripts in a fusion; the code also writes
the panel-listed transcripts of driver genes.

### 5.3 `svs.tsv` `geneStart` / `geneEnd`: one gene list per breakend

Source: `SvVarData.getGeneInBreakend`, `BreakendGeneData.breakendWithinGene`
(`PRE_TRANSCRIPT_DISTANCE = 10000`).

From the genes attached in 5.1, after LINX has removed transcripts that
are neither canonical, disruptive nor usable in a fusion, a gene is
listed when:

- the breakend lies in the gene's span (GeneStart to GeneEnd, ends
  included); or
- one of its remaining transcripts starts 1 to 10,000 bases after the
  breakend in the direction of transcription (forward strand:
  TransStart - position; reverse strand: position - TransEnd). A
  transcript is skipped for this test when the breakend faces into the
  gene and a splice acceptor of another gene lies between the breakend
  and the transcript (`hasNegativePrevSpliceAcceptorDistance`).

Several genes are joined with `;` by LINX. For a single breakend (SGL)
`geneEnd` is filled from the alignments of its inserted sequence (PURPLE
SV VCF INFO `INSALN`, parsed by `SglMapping`), not from a breakend
position: 332 PASS single breakends have a `geneEnd`.

**README differs:** it says "Gene(s) overlapping start breakend of SV".
Checked on the first run: of the PASS breakends whose LINX rows are all
UPSTREAM, 2,530 of the 2,667 with a `geneStart`/`geneEnd` are within
10 kb of a listed gene's 5' end, and 5,092 of the 5,155 without one are
farther (distance measured to the gene's 5' end, not the transcript's,
so a few exceptions are expected).

### 5.4 What LINX does not provide

- **No nearest gene.** LINX names genes a break could disrupt or fuse,
  not the closest gene. Of the 22,361 breakends of PASS events with a
  position: 8,240 (36.8%) are in a protein-coding gene (canonical
  transcript INTRONIC or EXONIC); 5,974 (26.7%) are only upstream (up to
  100 kb) of a protein-coding gene; 3,533 (15.8%) have only non-coding
  genes; 4,614 (20.6%) have no gene at all.
- **No distance** to the gene (only `nextSpliceDistance`, 5.1).
- **Nothing on the 3' side** of a gene, except the few configured
  downstream windows (5.1).
- **Genes wholly inside a DEL or DUP** are in no per-breakend column:
  the breakend rows cover genes at the two ends only. The one place
  they can appear is LINX's `drivers.tsv` (SV table
  `linx_cluster_driver_gene`), which links PURPLE driver genes to the
  SV cluster that explains their copy number change; the first run has 9
  such links on single-SV PASS DEL or DUP clusters (for example a
  deletion with MTAP, CDKN2A and CDKN2B as drivers, none at its
  breakends). The report does not show `linx_cluster_driver_*`.
  Gene-level copy number is in PURPLE's gene copy number files.

### 5.5 The report's gene and fusion columns

| Column | From |
|---|---|
| `start_gene`, `end_gene` | `svs.tsv` `geneStart`, `geneEnd` (5.3), each gene once, sorted. Usually one gene: of the 22,361 PASS breakends, 11,087 have one, 1,587 two or more, 9,687 none (LINX lists one gene twice at one breakend) |
| `start_disrupted_gene`, `end_disrupted_gene` | `breakend.tsv` rows with `canonical` and `disruptive` TRUE |
| `start_driver_disruption`, `end_driver_disruption` | `breakend.tsv` rows with `reportedStatus` REPORTED |
| `fusions`, `reported_fusions` | `fusion.tsv` `name` (and `reported`) of every fusion the event takes part in, each once, including fusions whose 5' and 3' gene are the same (section 3) |
| `hc_fusions`, `not_hc_fusions` | the names of `fusions`, divided: those on sheet `hc_fusions`, and the others, each with the reasons (`NAME=REASON,REASON`; section 7) |
| `role` (genes sheet) | driver gene panel `likelihoodType` (ONCO, TSG), via the SV table's `*_gene_role`, which exists only for genes with `breakend.tsv` rows. A panel gene seen only in `start_gene`/`end_gene` (for example a single breakend's insert-alignment gene) would get an empty role; in this run there are 2, MSH6 and MTAP, both counted only at a breakend, not disrupted or in a fusion (checked against `DriverGenePanel.38.tsv`) |

A fusion is listed once per event. In the SV table each fusion appears
once for its 5' breakend's SV and once for its 3' breakend's SV
(`linx_fusion_side`), so a fusion made by one SV appears twice on that
SV's row (2,069 fusions) and a fusion made by two chained SVs once on
each (89 fusions); see issue 5 in section 10. Fusion names are unique
within a sample in `fusion.tsv` (2,158 names, 2,158 rows), so keeping
one entry per name and event loses nothing. LINX names an enhancer
5' partner by its region (`@BCL11B_LRP12`); the gene at that breakend is in
the `hc_fusions` sheet's `gene_5p` (from the SV table's
`fusion_gene_5p`). Same-gene fusions are recognized by these breakend
genes (`gene_5p` = `gene_3p`), not by the name, so an enhancer fusion
is never one.

**To link a fusion to its events, use `event_key` of `hc_fusions`, or the
name in `fusions` on the events sheets.** Do not use the gene columns: a
fusion's 3' gene is often missing from `start_gene` and `end_gene`. LINX
fills those with genes up to 10,000 bases after the breakend (5.3), but
it looks for the 3' gene of a fusion up to 100,000 bases after it (5.1).
It is not in `*_disrupted_gene` either, because a break in front of a
gene does not disrupt it. A fusion whose 3' break is more than 10,000
bases in front of the 3' transcript has the reason `PRE_GENE_DISTANCE`
and is on `hc_fusions` only if it is an enhancer fusion or LINX reports
it.

### 5.6 What a LINX fusion is

A row of `fusion.tsv` is a fusion predicted from the DNA, with no
reading frame requirement; the rules are in `LINX_FUSION_DEFS.md`. In
this run every LINX log has `fusion config: requirePhaseMatch(false)
allowExonSkipping(true)`, and no fusion of the report is a known pair.

Since 2026-12-09 the fusion sheet shows LINX's frame
(`phased`) and `join_type`, what the joined transcript would encode,
from LINX's `breakend.tsv` `codingType` of the fusion's 5' and 3'
transcripts (`BreakendTransData.setCodingType`: CODING if the break is
between the transcript's coding start and end, UTR_5P before the coding
start, UTR_3P after the coding end, NON_CODING if the transcript has no
coding region; ENHANCER for an enhancer region) and `phased`:

| `join_type` | 5' side | 3' side | `phased` | All fusions of two genes (15 groups) | Of these on `hc_fusions` |
|---|---|---|---|---|---|
| `coding_in_frame` (predicted chimeric protein) | CODING | CODING | INFRAME | 704 | 267 |
| `coding_exon_skipping` | CODING | CODING | SKIPPED_EXONS | 847 | 1 |
| `coding_out_of_frame` | CODING | CODING | OUT_OF_FRAME | 93 | 0 |
| `promoter_swap` (whole 3' protein, 5' promoter) | UTR_5P or NON_CODING | UTR_5P | any (INFRAME 502, OUT_OF_FRAME 1) | 503 | 137 |
| `after_5p_stop` (5' protein complete) | UTR_3P | any | any (SKIPPED_EXONS 141, INFRAME 26, OUT_OF_FRAME 9) | 176 | 14 |
| `enhancer` (no fused transcript) | ENHANCER | any | any (all INFRAME here) | 27 | 12 |
| `other` (any other combination) | | | | 1 | 0 |

The fusions of two genes are those with at least one protein-coding
partner (conditions a and b of section 7). Only a fusion LINX reports can
be on `hc_fusions` with skipped exons or out of frame. The one `other`
fusion has a region as 3' partner (C19MC; `LINX_FUSION_DEFS.md`, enhancer
targets).

LINX writes INFRAME also where neither side joins coding sequence:
it compares the phases of the two sides, and both are -1 (no coding
frame) at untranslated or non-coding positions (`FusionFinder`
`transcriptPairHasFusion`; `CodingBaseData.PHASE_NONE`); a 5' break
after the stop codon has phase -2 (`BreakendTransData`
`POST_CODING_PHASE`), so its label does not describe a frame. In the
run with 14 groups, 568 of the 1,445 coding-to-coding fusions have the 3' break before the 3'
transcript of a gene whose coding start is in exon 1. 13 are reported, all
PROMISCUOUS_5 or PROMISCUOUS_3: 8 coding_in_frame, 4 promoter_swap, 1
coding_exon_skipping.

## 6. High-confidence events: the four flags

An event is **high confidence when none of the four flags is set**
(user decisions of 2026-11-23 and 2026-12-30). A flag is evidence that
the event may not be a real tumor event; it is not proof, and a real
event can carry one. No event is removed: `events_all` holds every PASS
event with its flags, and `events_hc` is the subset with `n_flags` = 0
and a protein-coding gene in a gene column (section 3).

| Flag | Set when | SV table columns | Computed by |
|---|---|---|---|
| `flag_other_patients` | the same event in another group's calls | `xs_pair_somatic_groups_w50`, `xs_pair_germline_groups_w50` (two-breakend events); `start_xs_somatic_groups_w50`, `start_xs_germline_groups_w50` (one-breakend events) > 0 | Prism cross-sample matching (`svCohort.R`) |
| `flag_population` | a population SV site matches both breakpoints | `{gnomad_sv,kgp_sv,dbvar_nstd166,dbvar_nstd200}_bp100_n` > 0 | Prism population matching (`svCohort.R`, `popSvSites.sh`) |
| `flag_linx_artifact` | LINX puts the event in a cluster of category ARTIFACT | `linx_cluster_category` = ARTIFACT | LINX |
| `flag_region` | a breakend in a low-mappability or blacklisted region | `{start,end}_region_{giab_lowmappability,encode_blacklist,hmf_sv_prep_blacklist,hmf_unmap}` TRUE | Prism region tracks (`svCohort.R`, `fetchTracks.sh`) |

An empty value of an SV table column (for example the population match
of a one-breakend event) counts as not found. One flag can itself be
empty: in a cohort of one group `flag_other_patients` is not defined
(6.2). `n_flags` then counts the other three flags, and an event is
high confidence when none of those three is set. The exact
definitions of the SV table columns are in `prism_methods.md`
section 1.2; the essentials follow.

### 6.1 Removed

`flag_own_normal` (split reads for the break in the group's own normal
BAM) was removed on 2026-12-30 with the BAM recount (6.7). The numbers
of the other sections are kept.

### 6.2 `flag_other_patients`

The other groups' calls are three sets per group: **somatic**, every
record of PURPLE's `purple.sv.vcf.gz` except FILTER INFERRED (so PASS
and PON records); **germline**, every record of
`purple.sv.germline.vcf.gz` (matched groups only); and unfiltered
ESVEE calls, which this flag does not use.

- Two-breakend events: another group has two records of one SV
  (linked by `MATEID`), one within 50 bases of the event's start and
  one within 50 bases of its end, each with the same orientation, in
  its somatic or germline set.
- One-breakend events: another group has a record within 50 bases of
  the breakend, with the same orientation, in those sets.

Positions only are compared: no confidence interval, homology or
inserted sequence. A real event that occurs at the same position in
several tumors is flagged as well. `other_patients_with_event` lists
the groups found by the two-breakend match only. Set on 3,356 events.

What the flag can say depends on the cohort (user decisions of
2026-12-30):

- **One group.** There is no other patient, so the flag is not defined.
  It is empty for every event, neither TRUE nor FALSE; it does not
  count in `n_flags` and is not used for `high_confidence`. Its row on
  the `rule` sheet says so and has no counts, and the high-confidence
  definition there names the three tests that ran. The same events are
  high confidence as before this change, when the flag was FALSE.
- **Several groups, none with a normal.** The flag is TRUE or FALSE
  from the other groups' somatic calls alone; there are no germline
  calls. FALSE does not say that the event is absent from other
  patients' normal samples.
- **Several groups, one with a normal.** The same holds for the events
  of the group with the normal: no other group has germline calls.

The `rule` sheet gives the number of groups and of groups with a normal
that were compared.

### 6.3 `flag_population`

A site of a population SV call set matches when one of its breakpoints
is within 100 bases of the event's start and its other breakpoint
within 100 bases of the event's end (same chromosome, either way
round), and its type is allowed for the event's VCF `SVTYPE`: DEL with
DEL, CNV or BND sites; DUP with DUP, CNV or BND; INV with INV or BND;
INS with INS; BND with BND or CTX. Any FILTER counts. The sets are
gnomAD-SV v4.1, the 1000 Genomes high-coverage set (3,202 samples),
gnomAD-SV v2.1 (dbVar nstd166) and CCDG (dbVar nstd200), all short-read.
One-breakend events are never flagged (the rule needs two breakpoints).
101,132 gnomAD BND records carry no second chromosome position; their
second breakpoint is taken as their `END`, which equals `POS` in 98,515
of them (`prism_methods.md`, Population SV call sets). Set on 1,213
events.

### 6.4 `flag_linx_artifact`

Source: `ClusterClassification.getClusterCategory` and
`isFilteredResolvedType`, `SvFiltering.filterBreakends`,
`SimpleClustering.hasLowJcn` (`LOW_JCN_THRESHOLD = 0.75`). LINX gives a
cluster the category ARTIFACT when its resolved type is one of four
types. Each is assigned to single SVs before clustering; the SV is put
in a cluster of its own and kept out of all further clustering and
chaining (`ClusterAnalyser`: `applyFilters`, `clusterExcludedVariants`).
In this run every ARTIFACT cluster has one SV (7,641 events with any
FILTER, 5,101 of them PASS; the other 2,540 are INFERRED, type
PAIR_INF).

| Resolved type | Rule in the code | PASS events |
|---|---|---|
| LOW_VAF, BND or SGL | LINX's junction copy number maximum (`jcnMax`, written as `svs.tsv` `junctionCopyNumberMax`) below 0.75; no poly-A/poly-T LINE motif at a breakend and inserted-sequence repeat class not `LINE/L1`; and every breakend at least 5,000 bases from the next breakend on both sides (all breakends LINX analyzed in the sample) | 4,372 BND, 666 SGL |
| LOW_VAF, INV | the inversion's two breakends are neighbors on the chromosome (no other breakend between them) and at most 100 bases apart, and `jcnMax` below 0.75 or the allele fraction at the start breakend (copy number change / copy number) below 0.05 | 42 |
| DUP_BE | a single breakend (SGL) at most 1 base from the next breakend, with the same orientation; or a two-breakend SV with an inserted sequence of at least 30 bases (`MIN_TEMPLATED_INSERTION_LENGTH`) whose two breakends each lie at most 1 base from a breakend of another SV (same orientation), where those two other SVs are linked by assembly at their other breakends, the ends of an assembled templated insertion (`checkCandidateSpanningVariant`): a duplicate call of that insertion | 21 (all SGL) |
| PAIR_INF | two neighboring inferred breakends with opposite orientations and matching junction copy number | 0 (inferred breakends are not PASS) |
| SGL_MAPPED_INF | a single breakend with an alignment of its inserted sequence within 1,000 bases of an inferred breakend, same orientation, is merged with it (`ClusteringPrep.linkSglMappedInferreds`); both the single and the inferred breakend get this type | 0 |

Checked on the first run of the cohort (not redone on the current
run): all 4,197 LOW_VAF BND and SGL events have
`junctionCopyNumberMax` below 0.75 (largest 0.7498) and no other
breakend within 5,000 bases (smallest gap 5,065); all 24 LOW_VAF
inversions are at most 94 bases long. The reverse is not exact: 499
PASS BND and SGL events also pass the copy-number and distance tests
but are not LOW_VAF. 287 of them ended in LINE clusters, which agrees
with the LINE exemption but does not prove it (the exemption is tested
per SV before clustering; the LINE type is given later); the other 212
(UNBAL_TRANS 83, COMPLEX 73, PAIR_OTHER 31, SGL 20, others 5) were not
traced (the poly-A/T test reads the inserted sequence, which was not
re-tested here).

**README differs** ("Artefact filtering"): it gives copy number change
below 0.5 at both breakends and VAF below 0.05 at both ends, and more
than 5,000 bases; the code tests the junction copy number maximum below
0.75, the VAF at the start breakend only, and at least 5,000 bases. It
says the filtered variants get resolved type ARTIFACT; ARTIFACT is the
category, the resolved type is one of the four above. It does not
mention DUP_BE or SGL_MAPPED_INF.

What `jcnMax` measures: LINX estimates the junction copy number from up
to three observations, the copy number change at each breakend and a
read-count estimate (PURPLE's junction copy number scaled by a Poisson
interval on the tumor fragment count of the start breakend, VCF `VF`),
weighted by their uncertainties; `jcnMax` is the upper end of that
estimate (`SvCNData.setSvCopyNumberData`,
`CnJcnCalcs.calcAdjustedJcnValues`). So LOW_VAF is LINX's judgment that
an isolated SV has too little copy-number change and read support
combined. Set on 5,101 events (5,080 LOW_VAF, 21 DUP_BE).

### 6.5 `flag_region`

A breakend is in a track when its position lies in one of the track's
intervals: a single base, no window, after every interval is turned
into 1-based coordinates with both ends included (BED files: start + 1;
Hartwig's `unmap_regions.38.tsv` is already 1-based). Four tracks:

| Track | Source |
|---|---|
| `giab_lowmappability` | GIAB v3.6 GRCh38 low mappability (`GRCh38_lowmappabilityall.bed.gz`) |
| `encode_blacklist` | ENCODE blacklist v2 (hg38) |
| `hmf_sv_prep_blacklist` | Hartwig `dna/sv/sv_prep_blacklist.38.bed` (no task of this run reads it) |
| `hmf_unmap` | Hartwig `common/unmap_regions.38.tsv` (the file ESVEE was given) |

Downloads, versions and md5 sums: `prism_methods.md`, Coordinates and
region tracks. Set on 5,171 events.

### 6.6 What each flag removes

| Flag | Events flagged | Flagged by this flag only |
|---|---|---|
| `flag_region` | 5,171 | 2,617 |
| `flag_linx_artifact` | 5,101 | 3,634 |
| `flag_other_patients` | 3,356 | 1,639 |
| `flag_population` | 1,213 | 469 |
| no flag (high confidence) | 8,839 of 20,190 | |

Number of flags per event: 0 for 8,839; 1 for 8,359; 2 for 2,498; 3 for
490; 4 for 4.

With the recount (reports before 2026-12-30) 8,697 events were high
confidence, `flag_other_patients` was set on 3,664 events and
`flag_own_normal` on 28; the other three flags were set on the same
events as now.

### 6.7 Limits of the rule

- No flag tests the patient's own normal. In matched groups ESVEE's
  germline test did that before the report (section 12); tumor-only
  groups (6 of 14) have no such test. Single breakends cannot get
  `flag_population`. These events face fewer tests, so "no flag" means
  less for them: high confidence is 7,131 of 14,961 events in
  tumor-only groups and 1,708 of 5,229 in matched groups.
- In a cohort of one group no test compares an event with another
  patient (6.2), so "no flag" rests on three tests and a recurrent
  artifact is not caught. In a cohort without a normal, or for the
  only group with one, the comparison is with somatic calls only.
- Until 2026-12-30 Prism counted reads in every BAM at every breakend
  (the BAM recount). It was removed because it took 3 to 16 minutes per
  BAM and found no split read in the event's own tumor for about half of
  the two-breakend PASS events, so a count of 0 in another BAM said
  nothing (`prism_methods.md` section 1.4, Removal of the BAM recount).
- The other-patient and population tests compare positions within 50 or
  100 bases; they do not compare sequence.
- Only the LINX test uses the event's own tumor evidence (copy number
  change and tumor fragment count, through `jcnMax`, and only for
  isolated BND, SGL and short INV events). The other three flags look
  at other samples, population sets and the reference. The report shows
  `tumor_fragments`, `start_af` and `end_af` but sets no threshold on
  them.

The next four limits were measured in the review of 2026-11-25, on the
first run of the cohort (SV table of job 13376226, 12,216 PASS events,
9 groups with a matched normal) with the five flags of that time, and
were not redone on the current run; group names are left out of this
document. They do not change what the script does; they say how much
"no flag" proves.

- **ESVEE's own count in the normal is not read.** The PURPLE SV VCF
  has the normal's fragment counts (SV table `normal_VF`), made by the
  same assembly as the tumor's. 282 PASS events of matched groups have
  `normal_VF` above 0 (1 or 2 fragments in all but 7). 86 of them are
  high confidence (68 two-breakend events, 18 single breakends); 71 of
  those 86 carry PURPLE's `TINC_RECOVERED` ("Variant recovered from
  germline filters by TINC detection": PURPLE kept them as somatic and
  put the normal's fragments down to tumor DNA in the normal; 4 groups
  have such events). Of the 34 events with a split read in the own
  normal by the BAM recount, 15 have `normal_VF` above 0 and 19 do not:
  the two counts see different events.
- **A two-breakend event that shares one breakend with another group is
  not flagged.** The call match needs the pair for a two-breakend event
  and one breakend for a single breakend (6.2). 1,051 of the 3,632
  high-confidence two-breakend events have one breakend within 50 bases
  (same orientation) of a record in another group's somatic or germline
  set; for 1,019 it is a germline record, and for 712 the position is
  the same base. 811 are translocations; the shared end of those at a
  germline record lies in a SINE in 279 and in a simple repeat in 257
  of 787. One tumor-only group has 363 of its 587 high-confidence
  two-breakend events at another group's germline record; the three
  cell lines have 26 to 39 each. If breakends were spread evenly over
  the genome, about 1 event in 70 would be at one (431,057 germline
  records in 9 groups; an estimate, not a test).

  What the shared record is (recomputed from the germline VCFs; the
  matches equal the table's `xs_germline_groups_w50` at all 7,264
  breakends). It is not the same event in another patient, and mostly
  not a single breakend: for 479 of the 1,019 events the other groups'
  records at that breakend are ends of two-breakend calls only, for 366
  both kinds, for 174 single breakends only. The mate of such a
  two-breakend record lies on another chromosome than the event's other
  breakend in 1,534 of 1,789 matches (86%), and never within 50 bases
  of it. So the same base is a junction end in other patients' normal
  samples, joined there to another place. "Germline set" means calls in
  normal samples, not inherited variants: 132,126 of its 431,057
  records (31%) are BND, about 7,300 translocations per normal. In the
  largest tumor-only group the raw allele fraction at these events has
  a median of 0.16 (0.14 at its other events), not the 0.5 of an
  inherited heterozygous variant.

  What the patient's own normal shows (matched groups; from the BAM
  recount, whose columns the table no longer has; "clipped" here:
  `bam_normal_clip_n` of 3 or more and at least 10% of
  `bam_normal_depth`, a threshold set for this check): the shared
  breakend is clipped in the own normal in 265 of 506 cases (52%), the
  other breakend of the same events in 52 of 492 (11%), and the
  breakends of high-confidence events with no shared breakend in 672 of
  2,670 (25%; by group 2% to 7% in four groups and 15% to 43% in
  five). In the tumor the shared breakend is clipped by the same
  measure in 87% and the other breakend of the same events in 20%. So
  the direct evidence is in the patient's own normal, not in the other
  patients: reads end at that base in the normal too, without a split
  read to the tumor's mate breakend (the event would otherwise have
  carried `flag_own_normal`).
- **Insertions called as a translocation or a single breakend cannot
  match a population site.** The population rule pairs BND events with
  BND or CTX sites and does not test single breakends (6.3), so an
  insertion that ESVEE reports as a junction to a repeat copy elsewhere
  is never compared with the population sets' INS records. Against the
  296,184 PASS INS sites of gnomAD-SV v4.1: 190 high-confidence BND and
  SGL events have a breakend within 50 bases of one. That is 14.7% of
  the high-confidence translocations and 12.3% of the high-confidence
  single breakends of tumor-only groups, 4.2% and 2.0% in matched
  groups; 0.95% of the genome lies within 50 bases of such a site.
- **The LINX artifact flag depends on the purity PURPLE fits.** LOW_VAF
  tests the junction copy number, which is purity adjusted (VCF header,
  `PURPLE_JCN`: "Purity adjusted copy number of variant junction"). The
  four groups PURPLE fits at purity 0.18 to 0.21 hold 1,395 of the
  1,883 high-confidence translocations. Their high-confidence
  translocations have a median of 6 to 16 tumor fragments and a median
  raw allele fraction (VCF FORMAT `AF`) of 0.05 to 0.14. In a group
  fitted at purity 0.90, translocations with the same raw support
  (median 8 fragments, allele fraction 0.065) have a median junction
  copy number of 0.15, and 92% of its PASS translocations are LOW_VAF.
  The two matched groups with the fewest PASS translocations (11 and
  13) have 4 and 2 that are high confidence. Whether the many
  high-confidence translocations of the low-purity groups are real was
  not established; section 1 records that this project found
  patient-specific artifact translocations that thresholds do not
  remove. 313 of the 519 high-confidence events with a LINX fusion are
  translocations in five groups (those four and one fitted at purity
  0.46).

## 7. The recurrent_gene, genes and hc_fusions sheets

Counts are numbers of tumors: distinct `sample_id` (one tumor per group
in this cohort).

`recurrent_gene` (user decisions of 2026-12-10 and 2027-01-01; the first
sheet): one row per gene that is the 5' or 3' partner of a LINX fusion of
two different genes with at least one protein-coding partner, of any
biotype (so immunoglobulin segments at enhancer fusions are included).
A gene is counted once per tumor, however many fusions it is in there
and on whichever side. Columns:

| Column | What it holds |
|---|---|
| `gene`, `band` | the gene and its cytoband (as `band_5p`) |
| `tumors_hc` | tumors with an `hc_fusions` row of the gene |
| `tumors_coding_in_frame` | tumors with a `coding_in_frame` fusion of the gene (`phased` INFRAME and both breaks in coding sequence: a predicted chimeric protein) |
| `tumors_all` | tumors with any such fusion of the gene |
| `samples_hc`, `samples_coding_in_frame`, `samples_all` | the tumors behind each count, sorted, joined with `;` |

`tumors_coding_in_frame` and `tumors_all` also count fusions that are not
on `hc_fusions`. No sheet lists those one per row; the events sheets name
them in `not_hc_fusions`.

It keeps genes with 2 or more tumors in at least one count (as
`genes`), sorted by `tumors_hc`, then `tumors_coding_in_frame`, then
`tumors_all` (all largest first), then gene name (A to Z). For a
protein-coding gene, `tumors_hc` equals `tumors_hc_fusion` of `genes` and
`tumors_all` equals `tumors_all_fusion`: the script compares them for
every protein-coding partner gene, also those in one tumor, and stops if
they differ. 15 groups: 499 genes of the 3,427 partner genes; 35 have 2
or more tumors in `tumors_hc`, 103 in `tumors_coding_in_frame`.

In `genes` each count is made twice, over high-confidence events
(`_hc_`) and over all PASS events (`_all_`).

`genes` (one row per protein-coding gene with 2 or more tumors in at
least one of the six counts), sorted by `tumors_hc_disrupted`, then
`tumors_hc_fusion`, then `tumors_hc_at_breakend` (counts largest
first), then gene name (A to Z):

| Kind | A tumor counts when one of its events |
|---|---|
| `disrupted` | has the gene in `start_disrupted_gene` or `end_disrupted_gene` |
| `fusion` | takes part in a LINX fusion of two different genes with the gene as `gene_5p` or `gene_3p` |
| `at_breakend` | has the gene in `start_gene` or `end_gene` |

`tumors_hc_fusion` is not limited to high-confidence events: since
2027-01-01 (user decision) it counts the tumors with an `hc_fusions` row
of the gene. Before, it counted the tumors in which a high-confidence
event takes part in any fusion of the gene.

`samples` lists the tumors behind any of the all-PASS counts;
`hc_events` lists the high-confidence events behind any of the counts.
For a fusion these are the high-confidence events of its `hc_fusions`
row, so a fusion that is there only because LINX reports it adds none.

`hc_fusions` (user decisions of 2026-12-09 and 2027-01-01): one row per
LINX fusion per tumor, a `fusion.tsv` row. A tumor has each fusion name
once (the script stops otherwise).

**Rule.** A fusion is on the sheet if a and b hold, and either r holds or
c and d hold:

| | Condition | User decision |
|---|---|---|
| a | its two genes are different | 2026-11-23 |
| b | at least one partner is protein-coding | 2026-12-05 |
| r | LINX reports it (`reported` TRUE) | 2027-01-01 |
| c | high confidence: at least one of its SVs is a high-confidence event (section 6) | 2027-01-01 |
| d | no LINX check fails; not applied to enhancer fusions | 2027-01-01 |

Condition d uses the checks LINX makes before it reports a fusion
(`LINX_FUSION_DEFS.md`, "Reported fusions"), with LINX's limits for a
fusion that is not a known pair, for every gene. LINX's first condition,
a gene on the known fusion lists (`NOT_KNOWN`), is left out. The checks
describe a fused transcript. An enhancer fusion has none, so d is not
applied to it; to leave enhancer fusions out, filter on `join_type`.

**Reason codes** of `not_hc_fusions` (events sheets). All that apply are
listed, in this order:

| Code | The fusion is not on the sheet because | From | Fusions (15 groups) |
|---|---|---|---|
| `UNPHASED_NOT_KNOWN` | `phased` is OUT_OF_FRAME | d | 153 |
| `EXON_SKIPPING` | an exon is skipped on either side (`skippedExonsUp`, `skippedExonsDown`) | d | 987 |
| `PRE_GENE_DISTANCE` | the 3' break is more than 10,000 bases in front of the 3' transcript | d | 894 |
| `SGL_NOT_KNOWN` | an SV of the fusion is a single breakend | d | 5 |
| `CHAIN_TERMINATED` | another SV of the chain interrupts a transcript (`chainTerminated`) | d | 209 |
| `CHAIN_LINKS` | more than 4 chain links (`chainLinks`) | d | 0 |
| `NMD` | the 3' transcript's biotype is nonsense_mediated_decay | d | 35 |
| `NON_DISRUPTIVE_CHAIN` | chained, both breaks in the same intron of the 5' transcript | d | 0 |
| `NOT_HIGH_CONFIDENCE` | no SV of the fusion is a high-confidence event | c | 868 |
| `SAME_GENE` | the 5' and 3' gene are the same | a | 97 |
| `NO_PROTEIN_CODING_GENE` | neither partner is protein-coding | b | 8 |

- The codes of d are LINX's names (`fusion.tsv` `reportableReasons`), so
  that they can be compared with LINX's own reasons. "NOT_KNOWN" in two
  of them is LINX's wording: LINX allows the case for known pairs.
- An enhancer fusion can have only the last three. A fusion LINX reports
  can have only the last two, because r replaces c and d.
- `NON_DISRUPTIVE_CHAIN` is expected to be 0: LINX leaves such fusions out
  of `fusion.tsv`. The check is made because LINX's rule could change.
- The distance is measured from the break to the start of the 3'
  transcript LINX chose, with the positions in the Ensembl data LINX used.
  A 3' partner that is a region without a transcript (C19MC) has no
  distance and no biotype, so `PRE_GENE_DISTANCE` and `NMD` are not tested.
  LINX always writes such a fusion as OUT_OF_FRAME, so it fails d anyway.

**Counts:**

| Step | 15 groups | One tumor |
|---|---|---|
| LINX `fusion.tsv` | 2,456 | 1,626 |
| fail a | 97 | 6 |
| fail b (and not a) | 8 | 5 |
| left | 2,351 | 1,615 |
| not enhancer fusions | 2,324 | 1,586 |
| of these, pass d | 658 | 426 |
| of these, pass c and d | 416 | 288 |
| enhancer fusions | 27 | 29 |
| of these, pass c | 12 | 20 |
| reported by LINX (r) | 6 | 3 |
| of these, on the sheet by r alone | 3 | 1 |
| **rows of `hc_fusions`** | **431** | **309** |

"One tumor" is a second cohort, a single tumor with many SVs. The 431
rows are in 13 of the 15 tumors.

**Differences from LINX.** A row means that a fused transcript (or, for
an enhancer fusion, an enhancer next to the gene) is plausible from the
DNA. It does not mean that the fusion is expressed or is a driver.

- LINX writes one fusion per SV, or pair of SVs: the one with its highest
  score (`FusionReportability.calcFusionPriority`). The score does not use
  the distance to the gene. So for a gene that is not on the lists LINX
  can write a fusion that fails d and discard one that would pass. Such
  fusions are missing here, and their number is not known. An exact answer
  needs a LINX run with every gene on the lists (user decision of
  2027-01-01: not done).
- LINX has wider limits for known pairs and high impact genes. They are
  not used here; r keeps the fusions LINX reports.
- LINX's protein domain check is not made (user decision of 2027-01-01).
  LINX rejects a fusion whose 3' gene loses, for example, its protein
  kinase domain; such a fusion can be on the sheet.

**Columns**, chosen so that a biologist can see what is joined and check
it. Sorted by `join_type` in the order of the table in 5.6, then name,
then tumor:

| Column | What it holds |
|---|---|
| `group_id`, `sample_id` | the tumor |
| `name`, `gene_5p`, `gene_3p`, `band_5p`, `band_3p` | the fusion and its two genes with their cytobands (section 3) |
| `join_type` | what the joined transcript would encode (5.6) |
| `phased` | LINX `fusion.tsv` `phased` |
| `transcript_5p`, `transcript_3p` | the Ensembl transcripts LINX chose (`breakend.tsv` `transcriptId` of the fusion's breakends; not always canonical; for an enhancer, the region name, e.g. `@IGH`) |
| `fused_exon_5p`, `fused_exon_3p` | last 5' exon and first 3' exon of the fused transcript (`fusion.tsv` `fusedExonUp`, `fusedExonDown`, after any skipped exons; a 3' break in front of the gene joins exon 2 plus any skipped exons; LINX writes 1 or 0 for enhancer and region partners) |
| `break_5p`, `break_3p` | the two break positions, `chrom:position` (`fusion.tsv` coordinates without the orientation) |
| `sv_type`, `tumor_fragments` | of the SV event(s) behind the fusion, as on `events_all` |
| `high_confidence` | TRUE if at least one of the SV events is high confidence; FALSE only on a row that is there by r |
| `reported` | LINX `fusion.tsv` `reported` |
| `has_normal` | the group has a matched normal |
| `event_key` | the SV event(s) behind the fusion, to look up in `events_all` |

On the sheet the transcript and exon columns are in the order
`transcript_5p`, `fused_exon_5p`, `transcript_3p`, `fused_exon_3p`.

A fusion made by a chain of two SVs has the two keys in `event_key`,
joined with `;`, and one value per SV in `sv_type` and `tumor_fragments`,
joined with `:`, 5' SV first. 15 groups: 23 rows are made by two SVs;
`high_confidence` is TRUE in 428 rows and FALSE in 3.

For a fusion of a single breakend (`sv_type` SGL), one of `break_5p`
and `break_3p` is not a called breakpoint: LINX places that side at an
alignment of the SV's unmapped inserted sequence (VCF `INSALN`; read
into `SvVarData`, genes searched there in
`BreakendGenePrep.setSvGeneData`). Such a fusion fails d
(`SGL_NOT_KNOWN`), so it is on the sheet only if it is an enhancer fusion
or LINX reports it. 15 groups: 3 rows.

In a cohort without LINX fusions, `hc_fusions` and `recurrent_gene`
have their header and no rows, the fusion counts in `genes` and in the
`rule` sheet are 0, and the four fusion columns of the events sheets are
empty. 0 is the correct count: LINX ran on every tumor and
found no fusion. In a cohort in which every fusion is within one gene
the two sheets are also empty; the events sheets list those fusions and
the `rule` sheet counts them (`same_gene_fusions`).
Every check of section 9 still runs. `recurrent_gene` and `genes` need 2
or more tumors, so they have no rows in a cohort of one tumor, with or
without fusions.

## 8. How the SV table (Parquet) is built

The report's only input is `res/prism/db/sv_cohort_filtered.parquet`,
written by `postOA.sh`. Full definitions are in `prism_methods.md`
section 1; this is the outline.

Inputs made first, once per cluster:

| Step | Writes |
|---|---|
| `scripts/fetchTracks.sh` | region tracks (GIAB v3.6, ENCODE blacklist v2, UCSC RepeatMasker and centromeres) and the four population SV call sets, with `tracks.tsv` (URL, date, md5) |
| `scripts/popSvSites.sh` (job) | one site table per population call set (`bcftools query`, every record kept) |

`postOA.sh` (one job, which then also runs this report and the other
reports) runs four steps into `res/prism/db/`:

1. **`scripts/postOA.R`** stacks each per-sample LINX table of every
   group into `data/linx_<mode>_<table>.tsv.gz`, lines copied as LINX
   wrote them, with `group_id` and `sample_id` in front; writes
   `samples.tsv`.
2. **`scripts/svCohort.R`** builds the SV table: one row per event of
   PURPLE's somatic `purple.sv.vcf.gz`, all FILTER values, nothing left
   out. It joins every VCF INFO and FORMAT field, the ESVEE
   `breakend.tsv` row (VCF ID = ESVEE `Id`), the LINX tables (on
   `vcfIdStart`; transcripts, fusions, links and cluster drivers as
   lists), the driver gene panel role of each gene, the 5' and 3' gene
   of each fusion, the region tracks, the same breakend or pair in
   other groups' calls, and the population site matches. It unpacks the
   table for analysis (fixed pairs split, repeated columns dropped,
   fields equal on both breakends stored once per event), checking each
   step on every row. It compares the column dictionary with the
   reviewed copy `docs/sv_cohort_filtered.columns.csv`; if they differ
   it writes the new one as `sv_cohort_filtered.columns.new.csv`, and
   the cause and the remedy as `sv_cohort_filtered.columns.FIX.txt`, and
   stops, writing neither the table nor `sv_cohort_filtered.columns.tsv`
   (both are written only after the check passes).
3. **`scripts/tsvToParquet.py`** writes the typed Parquet copy, types
   from the dictionary; any value that does not fit stops it.
4. **`docs/scripts/checkSvCohort.R`** rebuilds every PURPLE VCF record,
   ESVEE row and LINX row from the table and compares them with the
   source files, recomputes the gene roles and fusion genes, and checks
   every Parquet cell against the TSV. Any failure fails the step and
   the job.

After a change to the computed columns, `docs/scripts/spotCheckSvCohort.R`
recomputes the region, cross-sample and population columns of a random
sample by a second method (bcftools) and compares. Last run: job
2794940, 27,960 of 27,960 values equal, on the table of `postOA.sh` job
2794927.

In R, `Prism/examples/readSvCohort.R` loads the table with helpers for
the list columns (`sv_flatten()` joins every list with `|`).

## 9. Checks

`svReport.R` stops:

- if a column it reads is missing from the SV table (in the region
  test a missing column would otherwise count as "not in the track"),
  or an event has no FILTER value;
- if a group of the SV table is not in `samples.tsv`, or
  `flag_other_patients` is empty for an event of a cohort with other
  groups, or not empty in a cohort of one group;
- if a PASS event is not in LINX, or `event_key` is not unique;
- if the LINX transcript lists do not unpack to one row per
  `breakend.tsv` row, or hold a missing `gene`, `canonical`,
  `disruptive` or `reportedStatus` value;
- if a fusion has no name, `reported` value, or 5' or 3' gene;
- if the entries of one fusion name on one event differ in `reported`
  or in the 5' or 3' gene (one entry per name and event is kept);
- for every LINX fusion: if an entry lacks a breakend ID, name,
  `reported`, `phased`, fused exon, coordinate, gene, `reportedType`,
  `reportableReasons`, skipped exon count, `chainLinks` or
  `chainTerminated`; if a fusion
  does not have exactly one 5' and one 3' entry on PASS events of one
  tumor (a fusion with an SV that is not PASS would stop it), or its
  two entries differ in a LINX value; if a fusion breakend ID is not in
  the PASS events' breakend lists, or a LINX breakend ID is not unique
  among them in its tumor; if a
  fusion's coordinates are not `chrom:position:orientation`; if its two
  SVs differ in `has_normal`; if a fused exon is 0 outside enhancer and
  region fusions; if a tumor has two fusions of one name;
- for the rule of `hc_fusions` (section 7):
  - if `phased` or the `regionType` of a 3' breakend has an unknown value;
  - if the 3' transcript of a gene fusion is not in the Ensembl data
    exactly once, or has no biotype (except a region partner, which must
    be OUT_OF_FRAME), or the 5' transcript of a chained one is not in it;
  - if the fusions with an enhancer as 5' partner by `codingType` are not
    those with an enhancer `reportedType`;
  - if the 3' break is in front of the 3' transcript by position but not
    by LINX's `regionType`, or the reverse (enhancer targets excepted:
    LINX sets their region type without using the position);
  - if the checks of d differ from LINX's own `reportableReasons`, for the
    fusions LINX checked with the same limits (a promiscuous gene that is
    not high impact). Not compared: `PROTEIN_DOMAINS`, `UNPHASED_5P_UTR`,
    `UNPHASED_SHORT`, and `EXON_SKIPPING` for a transcript with a known
    exon range. This covers 21 fusions in the cohort of 15 groups and 12
    in the cohort of one tumor;
  - if a name in `fusions` is not in exactly one of `hc_fusions` and
    `not_hc_fusions` of its event, or a fusion name holds `=`, `,` or `;`;
- if a protein-coding gene's `tumors_all` or `tumors_hc` in
  `recurrent_gene` differs from its `tumors_all_fusion` or
  `tumors_hc_fusion` in `genes` (compared before either sheet is cut to 2
  or more tumors);
- if a gene has two driver gene panel roles;
- if LINX's task scripts are missing, do not give `-ensembl_data_dir`
  or `-known_fusion_file`, or do not stage each by exactly one link;
  if the Ensembl data and known fusion file they name are missing or
  differ between groups; if the Ensembl data lists a `GeneId` twice
  in `ensembl_gene_data.csv` or gives a gene two canonical transcript
  biotypes (the join of the two files is one to one), uses a gene name
  twice or has a gene without a canonical transcript biotype;
  if a gene name the report shows is not in the Ensembl data (a fusion
  partner may also be a region of the known fusion data);
- if the events sheet does not have one row per PASS event, or a
  `high_confidence` value is missing;
- if a column of any sheet has no glossary description, or a
  description matches no column.

The two checks below were made on the first run of the cohort and were
not redone on the current run.

Checked by hand on 2026-11-23 (scripts in the session scratch folder,
not part of the repo): the LINX rules of section 5 and 6.4 against the
LINX source and this run's data, as reported there; no missing values
in the LINX transcript lists the report reads; fusion names unique per
sample in `fusion.tsv`, and each name listed on an event either twice
(both sides, same `reported` value) or once (chained); the numbers in
sections 3, 4, 6 and 7 recomputed from the written workbook.

Reviewed on 2026-11-25 (scripts in the session scratch folder, not
part of the repo): every sheet was recomputed with separate code from
the TSV copy of the SV table (not the Parquet file) and compared cell
by cell with the workbook: `events_all` 12,216 x 34, `events_hc`
4,180 x 34, `genes` 2,435 x 10 (roles taken from
`DriverGenePanel.38.tsv`), `fusions_real` 1,066 x 8 and the events CSV,
no cell different. Recomputed and equal: the sheet rows and same-gene
fusion counts of section 3, the tables of sections 4 and 6.6, the
counts of sections 5.5, 7 and 11, the first limit of 6.7, and the PASS
counts by resolved type in 6.4 (the other numbers of 6.4 and of
section 5 were not recomputed). The checks for missing columns, a
missing FILTER value, the transcript lists and the fusion entries were
added then; the workbook written with them is identical to the one
before, and a test table without one region column stops the script.
The same review measured the limits at the end of section 6.7.

Checked on 2026-12-05 (script in the session scratch folder, not part
of the repo), against a copy of the workbook made before the
protein-coding change and against the Ensembl data read by another
route (canonical biotype grouped by Ensembl gene): `genes` equals the
earlier `genes` without the genes that are not protein_coding (3,252
of 4,050); `fusions_real` equals the earlier sheet without the fusions
with no protein-coding partner (2,034 of 2,046) plus the two band
columns, each band equal to the Ensembl band of its gene; `events_hc`
equals the earlier sheet without the events with no protein-coding
gene in a gene column (6,211 of 8,697); `events_all` is unchanged.

Checked on 2026-12-07 (report job 17556318; script in the session
scratch folder, not part of the repo), against a copy of the workbook
made before the rename: the sheets are the same in the same order,
with `fusions_real` named `putative_fusions`; every sheet is cell for
cell equal (2,034 x 10 fusions, 3,252 x 10 genes, 6,211 x 34 and
20,190 x 34 events, rule 10 x 4) apart from the sheet name in the
rule and glossary texts and the glossary description of `name`; the
events CSV is byte for byte equal, so `orange_sv_report.xlsx` was not
rebuilt.

Checked on 2026-12-09 (report job 18229522, written to a staging folder
because the delivered workbook was open, copied to `res/prism/sv/` on
2026-12-10; script `verifyFusionEvents.R` in
`/scratch/core001/bic/socci/fusionEvents/`, not part of the repo),
against a copy of the workbook made before the change and against
LINX's own tables (`linx_somatic_fusion.tsv.gz`,
`linx_somatic_breakend.tsv.gz` of `res/prism/db/data/`): `genes`,
`events_hc` and `events_all` cell for cell equal, the events CSV byte
for byte equal (so `orange_sv_report.xlsx` was not rebuilt), the `rule`
rows and counts unchanged apart from the fusion sheet's description in
the texts of `same_gene_fusions` and `protein_coding` and the new row
`fusion_events`. `fusion_events` (2,044 x 21): its rows are
exactly the (tumor, name) pairs of `putative_fusions`, each gene and
band one of that sheet's values for the name; `phased`, `reported`,
transcripts, fused exons and break positions equal the `fusion.tsv`
and `breakend.tsv` rows; `join_type` equals the class recomputed from
those tables; `event_key` names one or two `events_all` events of the
row's tumor whose positions are the break positions (single breakends:
exactly the called side); `sv_type`, `tumor_fragments`,
`high_confidence` and `has_normal` equal those events' values. A
first run (job 18228628) failed the position check for the 7 single
breakends whose 5' side LINX placed by alignment; the check was
corrected and the glossary of `break_5p` now says so.

Checked on 2026-12-10 (report job 18420342, written to a staging
folder and copied to `res/prism/sv/` the same day; script
`verifyRecurrent.R` in
`/scratch/core001/bic/socci/fusionEvents/`, not part of the repo),
against the workbook of job 18229522: the old sheets follow
`recurrent_gene` in the same order and are cell for cell equal; the
events CSV is byte for byte equal; the `rule` rows and counts are
unchanged apart from the text of `protein_coding` and the new row
`recurrent_gene`; the glossary has the five new columns, and only
`gene` (its sheets) and `pass_events_flagged` changed.
`recurrent_gene` (468 x 6) was recomputed with separate code from the
`fusion_events` sheet (each tumor once per gene, in-frame rows taken
as `join_type` coding_in_frame and `phased` INFRAME) and from
`ensembl_gene_data.csv` for the bands: same genes, counts, tumor lists,
bands and order; `tumors_all` equals `tumors_all_fusion` for the 465
genes on both sheets. (A first comparison against a copy of the
delivered workbook failed for `start_af` and `end_af`: that copy had
been saved in Excel, which rewrote the numbers, for example
7.1999999999999995E-2 for 0.072; its values were equal to the job's
workbook.)

Checked on 2026-12-30 (report of `postOA.sh` job 2794927, the first with
four flags; script in the session scratch folder, not part of the repo),
against the last report with five flags (test job 2773442 of the same
day, same SV events): `recurrent_gene` is cell for cell equal;
`fusion_events` is equal apart from `high_confidence`; `genes` has the
same 3,252 genes with the same values apart from the `_hc_` counts and
`hc_events` (the sort order depends on the counts); `events_all` is
equal apart from the two removed columns (`normal_split_reads`,
`flag_own_normal`), `flag_other_patients`, `n_flags` and
`high_confidence`. Every event that was high confidence before still is;
142 more are (8,839 instead of 8,697), 75 of them with a protein-coding
gene (`events_hc` 6,286 instead of 6,211).

Checked on 2027-01-01 (the change from `fusion_events` to `hc_fusions`;
scripts outside the repo), on the cohort of one tumor and on the cohort
of 15 groups (job 3318511). The report of the commit before the change
was written from the same SV table and compared. The rule was computed a
second time with separate code from LINX's stacked tables
(`linx_somatic_fusion.tsv.gz`, `_breakend`, `_svs`), not from the SV
table:

- `hc_fusions` has exactly the fusions of the second computation, and
  every cell but `high_confidence` equals the `fusion_events` row;
- `hc_fusions` and `not_hc_fusions` of every event equal the second
  computation, and the counts per reason in the `rule` sheet too;
- `events_all` (13,303 and 22,229 rows), `events_hc` and the events CSV:
  every old column unchanged;
- `recurrent_gene` (499 rows) and `tumors_hc_fusion` and `hc_events` of
  `genes` (3,395 rows) equal the second computation; the genes on both
  sheets and every other column are unchanged;
- `orangeSvReport.R` runs on the new CSV in both cohorts.

A cohort without fusions, a cohort with only same-gene fusions, and six
tables with one altered input (each stopped with its cause) were also
tested.

## 10. Issues we had making it

1. **The SV table was taken for the deliverable.** It had 458 columns
   (401 since 2026-12-30) and nothing said which ones answer which
   question. This report and this document state the purpose: the table
   is the evidence store, the report the answer.
2. **No "closest gene".** The first request was the nearest gene to
   each breakend. LINX does not provide it (5.4). Decision: use LINX
   only, no new annotation; `start_gene`/`end_gene` are LINX's
   per-breakend genes and the disrupted-gene columns show which of
   them are actually broken.
3. **`geneStart`/`geneEnd` did not match the LINX README.** The README
   says "overlapping"; the code adds genes up to 10 kb upstream (5.3).
   An earlier note in this project said not to use these columns
   because they differed from the genes the break falls inside; with
   the rule known, they are used, next to the disrupted-gene columns.
4. **Single breakends have an end gene but no end position.** LINX
   takes it from the alignments of the inserted sequence (5.3).
5. **Each fusion appeared twice on one event in the SV table.**
   `svCohort.R` attaches a fusion to the SV of its 5' breakend and to
   the SV of its 3' breakend, with `linx_fusion_side`, so that both
   SVs of a chained fusion carry it and step 4 can rebuild LINX's
   fusion table. For a one-SV fusion that lists it twice on the same
   row. LINX's `fusion.tsv` has one row per fusion. The report lists
   each fusion once per event (exact: 5.5). The SV table is unchanged.
6. **Enhancer fusion names.** LINX names an enhancer 5' partner by its
   region (`@IGH`); `fusion_gene_5p` holds the gene at the breakend.
7. **List columns.** The Parquet file stores lists as arrays. The TSV
   joins each list with the separator of its source, given in the
   dictionary's `list_sep`: `|` for 110 columns, `;` for 5 LINX
   `svs.tsv` lists (including `linx_geneStart`/`linx_geneEnd`), `,` for
   2 VCF lists. `sv_flatten()` joins every list with `|`; the report
   joins with `;`.
8. **Row counts that did not match.** LINX `svs.tsv` (27,586 rows over
   the cohort) has PASS and INFERRED events only; the SV table (28,782)
   adds the PON records; the report has PASS only (20,190).
9. **LINX IDs restart in every sample.** `svId`, `clusterId` and
   breakend `id` are unique within a sample only; join on `sample_id`
   too. `event_key` is unique over the cohort.
10. **`driver.catalog.tsv` has no SV or cluster ID.** It is a gene list
    (PURPLE's reported drivers plus LINX disruptions), not an event
    table, so the report does not use it.
11. **LINX's artifact rules were undocumented here, and the README
    differs from the code.** They are now taken from the code (6.4).
12. **Two statements in `LINX_tables.md` were wrong** ("an SV with both
    ends outside genes has no row" in `breakend`; rows "for all
    transcripts LINX matched"). Corrected from the code (5.1, 5.2). The
    same wording was in the table descriptions of `scripts/postOA.R`,
    which go into `manifest.tsv`; corrected there too (in
    `manifest.tsv` from the build of 2026-12-05 on).
13. **LINX calls fusions of a gene with itself.** 102 LINX fusions in 12
    tumors join two breakends of the same gene (names like `GENE_GENE`),
    made by 72 DEL, 31 DUP and 4 INV events, none reported. They join
    two parts of one transcript, not two genes (section 3); the user,
    who treats them as cryptic splice products, decided to
    leave them out of the fusion sheet, named `fusions_real` (renamed
    `putative_fusions` on 2026-12-07), and of the gene fusion counts,
    and to keep them on the events sheets (section 3).
14. **The fusion sheet's name and content were unclear.** The sheet
    reduced LINX's fusions to one row per name with tumor counts and
    did not show LINX's frame. A collaborator asked (2026-12-07)
    whether the rows are protein-coding chimeras or juxtapositions.
    They are LINX's predicted fusions, with no frame requirement
    (5.6). The user renamed the sheet `putative_fusions`; its columns
    were unchanged. On 2026-12-09 the user replaced it with
    `fusion_events`, one row per fusion per tumor with `phased`,
    `join_type`, the transcripts and exons joined, the break positions
    and the SV events (section 7), and on 2027-01-01 with `hc_fusions`.
15. **The genes sheet was too long to read** (8,224 genes on the first
    run of the cohort, most in one tumor). It now lists genes with 2 or
    more tumors in at least one count (4,050 in the current run), and
    since 2026-12-05 only protein-coding genes (3,252).

## 11. Results of this run

SV table and report of `postOA.sh` job 2794927, 2026-12-30 (second
pipeline run of the cohort), 14 groups (8 with a matched normal, 6
tumor-only). A date or job in a line below is that of the change it
describes; the current workbook has the same counts.

- 20,190 PASS events; 8,839 high confidence (8,697 in the reports with
  five flags, before 2026-12-30).
- 11,802 events with a `start_gene`, 10,233 with an `end_gene`, 10,581
  with a disrupted gene at either end, 2,190 in a LINX fusion (2,085 in
  a fusion of two different genes), 13 in a fusion LINX reports.
- Same-gene fusions (left out of `fusion_events` and the gene fusion
  counts): 102 fusions on 107 events in 12 tumors.
- Protein-coding selection (2026-12-05): `genes` 3,252 rows (4,050
  before; 598 of the 798 left out are lncRNA), the fusion sheet 2,034
  names (2,046 before; 18 of the 29 enhancer fusions kept). `events_hc`
  has 6,286 of the 8,839 high-confidence events (6,211 of 8,697 with
  five flags).
- `fusion_events` (2026-12-09, report job 18229522): 2,044 rows, 2,044
  of the 2,056 fusions of two genes counted per tumor; by `join_type`
  616 coding_in_frame, 757 coding_exon_skipping, 72
  coding_out_of_frame, 449 promoter_swap, 132 after_5p_stop, 18
  enhancer; 13 reported; 84 made by two SVs.
- `recurrent_gene` (2026-12-10, report job 18420342): 468 of the 3,106
  partner genes in 2 or more tumors; 78 in 2 or more tumors with a
  coding_in_frame fusion (5 in 3: CDK14, GALNT17, SGCZ, ZDHHC11,
  ZDHHC11B); 3 not protein-coding (IGHA1, IGHA2, TSNAX-DISC1).

Results of the 15 groups (test job 3318511, 2027-01-01; not comparable
with the numbers above, which are from another run): 22,229 PASS events,
10,741 high confidence, 7,711 in `events_hc`; 2,456 LINX fusions, 431 on
`hc_fusions` in 13 tumors, 6 reported by LINX; 446 events with a fusion
on `hc_fusions`; `recurrent_gene` 499 genes, 35 of them in 2 or more
tumors by `tumors_hc` (1 in 3); `genes` 3,395 genes, 35 with 2 or more
tumors in `tumors_hc_fusion`.

## 12. Open points

- The 212 PASS BND and SGL events of the first run that pass LINX's
  copy-number and distance tests but are not LOW_VAF and not LINE (6.4)
  were not traced; the test was not repeated on the current run.
- The flag rule is the user's choice of 2026-11-23; changing it means
  editing `flag_*` in `svReport.R` and the `rule` sheet text together
  (the glossary points to the rule sheet).
- The review of 2026-11-25 (6.7) left four rule questions undecided:
  whether a two-breakend event with one breakend at another group's
  germline record is flagged, or instead an event with a breakend
  clipped in the patient's own normal (6.7, the direct test; it needs a
  read count Prism no longer makes and cannot apply to tumor-only
  groups); whether BND and SGL events at a population INS site are
  flagged; whether ESVEE's `normal_VF` is read; and whether the
  translocations of groups fitted at low purity need a test on raw
  support. Since the BAM recount was removed, "no support in the
  patient's normal" rests on ESVEE's own germline test alone, which in
  matched groups calls an event germline when the normal allele fraction
  is at least 0.1 times the tumor's and the normal has at least 0.01
  times the tumor's fragments (`CallerApplication.isGermline`, ESVEE
  2.0.1). High-confidence events can have fragments in the normal
  (`normal_VF`, 6.7), so the `rule` sheet no longer says that such an
  event has no support in the normal; it names the test. Tumor-only
  groups have no normal, so the test does not apply to them.
- A nearest-gene column is not provided (decision 2026-11-23).

## 13. The ORANGE SV report (`scripts/orangeSvReport.R`)

ORANGE, the last step of oncoanalyser, writes for each sample a JSON
file (`orange/<sample>.orange.json`) and a PDF. Its `linx` section is
the pipeline's own short list of SVs. `orangeSvReport.R` collects those
records from every sample into `res/prism/sv/orange_sv_report.xlsx`,
with the ORANGE fields unchanged. It places each record on its SV
table event, so that the event's FILTER and its flags in the SV report
can be read beside it (user request, 2026-11-25).

### 13.1 What ORANGE lists

Checked in the ORANGE source at tag `orange-v5.0.1`:

| JSON list | Records | Code |
|---|---|---|
| `linx.fusions` | LINX `fusion.tsv` rows with `reported` true | `LinxDataLoader.loadFusions` |
| `linx.somaticBreakends` | LINX `breakend.tsv` rows with `reportedStatus` REPORTED | `LinxBreakendInterpreter.buildSomaticBreakends` |
| `linx.germlineBreakends` | LINX germline `breakend.tsv` rows with `reportedStatus` REPORTED; null when there is no germline LINX run (tumor-only groups) | `LinxBreakendInterpreter.buildGermlineBreakends` |

ORANGE tests no SV FILTER value. Its SVs are the ones LINX analyzed:
somatic FILTER PASS or INFERRED (PON records are not analyzed) and
germline PASS or PON (`ACTUAL_METHODS.md`, LINX). LINX sets REPORTED
only on a disruptive breakend in a driver gene panel gene with
disruption reporting on, and never marks a breakend of an inferred SV
disruptive (`ACTUAL_METHODS.md`). So a breakend of an INFERRED SV is
never listed. ORANGE's code would not exclude a reported fusion with an
inferred breakend; this run has none.

A fusion record holds no coordinates and no breakend IDs: genes,
transcripts, fused exons, type, phase, chain links, domains and a
junction copy number. For the enhancer types (ENHANCER_KNOWN_PAIR,
ENHANCER_PROMISCUOUS) `geneUp` is the 5' breakend's transcript ID,
which LINX sets to the IG or TCR region name (`LinxInterpreter`).

### 13.2 Running it

```
Rscript --vanilla Prism/scripts/orangeSvReport.R [OUT_DIR] [DB_DIR] [SV_DIR]
```

Run from the project folder after `svReport.R`. `OUT_DIR` (the
oncoanalyser output) defaults to `out`, `DB_DIR` to `res/prism/db`,
`SV_DIR` to `res/prism/sv`. It reads the ORANGE JSON of every sample in
`DB_DIR/samples.tsv`, the SV table (`sv_cohort_filtered.parquet`, 10
columns), the stacked LINX tables in `DB_DIR/data` and
`SV_DIR/prism_sv_events.csv`, and writes
`SV_DIR/orange_sv_report.xlsx`. It takes a few seconds. It needs the R
packages `tidyverse`, `fs`, `nanoparquet`, `jsonlite` and `openxlsx`.
The workbook has an explicit window size, Arial font, a frozen header
row on every sheet and filters on every sheet except `about` and `glossary`.
Column widths: `prism_methods.md` section 8.

### 13.3 The workbook

| Sheet | One row is | Rows (this run) |
|---|---|---|
| `fusions` | an ORANGE fusion | 13 |
| `somatic_breakends` | an ORANGE somatic breakend record (one per breakend and transcript) | 281 |
| `germline_breakends` | an ORANGE germline breakend record | 2 |
| `samples` | a sample, with its record counts | 14 |
| `about` | a record type or term, with its definition and counts | 6 |
| `glossary` | a column name, the sheets that have it, and what it holds | 94 |

In the data sheets the ORANGE fields come first, as ORANGE wrote them
(the glossary marks them "ORANGE:"). The columns after them are added
(marked "Added:"):

- `somatic_breakends`: `event_key`, `vcf_filter`, `breakend_side`
  (start or end of the event), `in_sv_report`, and from the SV report
  `high_confidence`, `n_flags` and the four `flag_*` columns
  (`flag_other_patients` is empty in a cohort of one group; 6.2).
- `fusions`: the LINX `fivePrimeCoords` and `threePrimeCoords`, then for
  each end the event (`event_key_5p`, `_3p`), its FILTER, whether it is
  in the SV report, `high_confidence` and the flags set (`flags_5p`,
  `_3p`, names without the `flag_` prefix).
- `germline_breakends`: the SV's coordinates, FILTER, quality and
  fragment counts from LINX germline `disruption.tsv`. Germline SVs are
  not in the SV table or the SV report.

### 13.4 How records are linked

- A somatic breakend is placed on the SV table event with the same
  sample and LINX `svId` (`linx_svId`); `breakend_side` is the end of
  the event with the same chromosome, position and orientation.
- A fusion is matched to its LINX `fusion.tsv` row (reported true) on
  sample, the 5' and 3' transcripts, fused exons, reported type, phase
  and chain links. The 5' and 3' breakend IDs of that row give the two
  SVs and so the two events (one event if one SV makes the fusion).
- A germline breakend is matched to the LINX germline `disruption.tsv`
  row with the same sample, `svId` and gene.

### 13.5 Checks

The run stops, naming the problem, if:

- a sample's JSON is missing, or its `sampleId` differs from
  `samples.tsv`;
- `germlineBreakends` is null for a group with a normal, or present for
  a tumor-only group;
- the somatic or germline breakend records are not exactly the
  `breakend.tsv` rows with `reportedStatus` REPORTED (same sample, id,
  svId, gene and transcript, none missing on either side);
- the fusions do not match the reported `fusion.tsv` rows one to one,
  or `geneUp`/`geneDown` differ from the LINX breakend genes (by the
  rule in 13.1);
- an ORANGE `rnaSupport` value is neither null nor an object;
- a reported `fusion.tsv` row has a 5' or 3' breakend ID that is not
  in `breakend.tsv`;
- a LINX `svId` is not unique within a sample in the SV table;
- a record's SV is not in the SV table, or its position is at neither
  end of its event (germline: of its LINX germline SV);
- a germline breakend has no LINX germline `disruption.tsv` row with
  the same sample, `svId` and gene;
- `prism_sv_events.csv` does not hold exactly the PASS events of the
  SV table (rerun `svReport.R`);
- a column has no glossary entry, or an entry matches no column.

A record list that is empty in every sample (no fusion, somatic
breakend or germline breakend in the cohort) gives a sheet with the
ORANGE 5.0.1 fields and no rows; every check still runs.

In a cohort without a matched normal there are no stacked germline LINX
tables (`postOA.R` writes none), so the script reads none. Sheet
`germline_breakends` has its columns and no rows, and the
`germline_breakends` count of every sample is empty, as is `records` of
the `about` row `germline_breakends`. With at least one matched group a
missing germline table stops the run.

These checks also test, on every run, the reading of the ORANGE code
in 13.1.

### 13.6 Results of this run

SV table and reports of `postOA.sh` job 2794927, 2026-12-30 (the same
counts as on 2026-12-05 with five flags):

- 13 fusions on 13 PASS events, each made by one SV; reported type
  PROMISCUOUS_5 (7) or PROMISCUOUS_3 (6), all with likelihood LOW; 5
  events high confidence (flags on the other 8: LINX artifact 5,
  region 3).
- 281 somatic breakend records on 271 PASS events (218 BND, 21 INV, 13
  DUP, 12 DEL, 17 SGL records); 154 events high confidence. Every
  record is disruptive and on a canonical transcript; driver type
  DISRUPTION for 273, HOM_DEL_DISRUPTION for 8.
- 2 germline breakends, in 2 of the 8 groups with a normal (both DUP).
- No record is on an INFERRED or PON event.

On the first run of the cohort (2026-11-25; not redone on the current
run) the cohort report (`res/prism/cohort/prism_report.xlsx`,
`cohortReport.R`, which reads the LINX and PURPLE files, not ORANGE)
was compared with the SV report: every SV row of its
`disruptions`, `fusions`, `sv_same_breakpoint` and
`genes_of_interest_events` sheets, and every DISRUPTION entry of
`drivers`, is a PASS event of the SV report. Its `sv_total` (sheet
`samples`) counts every SV LINX analyzed, 20,457 in all, which includes
the 8,241 INFERRED events that the SV report leaves out. Those
sheets, `sv_total` and `prism_sv_same_breakpoint.xlsx` were removed
from the cohort report on 2026-12-12 (user decision of 2026-12-11);
this comparison is kept as history.
