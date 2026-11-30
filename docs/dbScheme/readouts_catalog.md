# Per-sample readouts of oncoanalyser 3.0.0 (wgts)

Catalog of what the pipeline writes for each sample under
`out/<group>/`. It was the starting point for the cohort aggregation
(`postOA.sh`) and for the field-level description in this folder.

Built 2026-11-20 from the files of a finished run. Shapes come from
one matched sample (tumor with normal) and one tumor-only sample.
Where the two differ, values are given as matched / tumor-only.

Row counts that depend on the sample are given as an order of
magnitude (tens, hundreds, thousands). Counts fixed by the tool are
given exactly.

Placeholders: `<T>` tumor ID, `<N>` normal ID, `<S>` either (one file
per BAM). LINX somatic files are under `linx/somatic_annotations/`.

"Report" says whether `scripts/cohortReport.R` reads the file, and
into which sheet (checked against the script on 2026-11-29).

## A. One value set per sample (sample-level summary)

Role: primary files first hold their values; secondary files hold only
copies of them, values derived from them, and look-ups. Field-level
detail, including which fields are copies, is in `group_a.md` and
`dbScheme.xlsx`.

| Readout | File | Role | Format | Rows per sample | Matched only | Report |
|---|---|---|---|---|---|---|
| Purity, ploidy, sex, WGD, MSI, TMB, TML, SV TMB, run mode | `purple/<T>.purple.purity.tsv` | primary | TSV | 1 row, 25 cols | no | yes (`samples`) |
| PURPLE QC: status, segments, sex by AMBER and COBALT, deleted genes, germline aberrations, AMBER depth, LOH %, TINC | `purple/<T>.purple.qc` | primary (purity, fit method, contamination are copies) | key-value TSV, no header | 13 lines | no | 4 keys (QCStatus, Contamination, TincLevel, LohPercent) |
| AMBER QC: status, contamination, consanguinity, UPD | `amber/<T>.amber.qc` | primary | key-value TSV, no header | 4 lines | no | no |
| QSEE QC verdict, one row per metric with status and threshold | `qsee/<T>.qsee.status.tsv.gz` | secondary (values from bam-tools, AMBER, PURPLE) | gzip TSV, long | 29 / 17 | no | WARN and FAIL rows only (`qc`) |
| BAM summary: reads, duplicates, coverage mean/median, % at depth | `bamtools/<S>/<S>.bam_metric.summary.tsv` | primary | TSV | 1 row, 29 cols, per BAM | no | no |
| Read flag counts | `bamtools/<S>/<S>.bam_metric.flag_counts.tsv` | primary (total, duplicates are copies) | samtools flagstat text, not a table | 16 lines | no | no |
| HR deficiency (CHORD) | `chord/<T>.chord.prediction.tsv` | primary | TSV | 1 row, 8 cols | yes | `hr_status`, `p_hrd` |
| Mutational signature allocation | `sigs/<T>.sig.allocation.tsv` | primary | TSV | one per signature | yes | yes (`signatures`) |
| Tissue of origin (CUPPA), full result | `cuppa/<T>.cuppa.vis_data.tsv` | primary | TSV, long | about a thousand (probabilities, feature contributions, signature quantiles, training metrics) | yes | no |
| Tissue of origin (CUPPA), top 3 per classifier | `cuppa/<T>.cuppa.pred_summ.tsv` | secondary (subset of vis_data) | TSV | 4 (one per classifier) | yes | no |
| Telomere length | `teal/<S>.teal.tellength.tsv` | primary (purity, ploidy, duplicates, depths are copies) | TSV | 1 per BAM | no | no |
| HLA alleles | `lilac/<T>.lilac.tsv` | primary | TSV | one per allele | no | yes (`hla`) |
| HLA typing QC | `lilac/<T>.lilac.qc.tsv` | primary | TSV | a few | no | no |
| Pharmacogenomic haplotypes (DPYD, UGT1A1) | `peach/<N>.peach.haplotypes.best.tsv` | primary | TSV | one per haplotype | yes | DPYD only |
| Pharmacogenomic QC | `peach/<N>.peach.qc.tsv` | primary | TSV | 2 (one per gene) | yes | no |
| Viruses detected: taxonomy, reads, coverage, integrations, QC | `virusbreakend/<T>.virusbreakend.vcf.summary.tsv` | primary | TSV | one per virus | no | no |
| Viruses with name, group, reporting decision | `virusinterpreter/<T>.virus.annotated.tsv` | secondary (copies VIRUSBreakend; adds look-ups and the reported flag) | TSV | one per virus | no | yes (`viruses`) |
| Immune receptor loci (CIDER) | `cider/<T>.cider.locus_stats.tsv` | primary | TSV | 6 (IGH, IGK, IGL, TRA/TRD, TRB, TRG) | no | no |
| Per-sample summary of all tools | `orange/<T>.orange.json` | secondary | JSON, nested | 1 file | no (matched-only sections empty) | no |

ORANGE copies the records the tools flag as reported and their summary
values, drops UGT1A1, and adds only derived values (immune escape
flags, arm gain/loss calls) and look-ups. It holds no BAM metrics,
TEAL, CIDER or sex call. See `orange.md`.

## B. Somatic event calls (many rows per sample)

| Readout | File | Format | Rows | Matched only | Report |
|---|---|---|---|---|---|
| SNV/indel, final, with copy number and driver flags | `purple/<T>.purple.somatic.vcf.gz` | bgzip VCF + tbi | thousands / tens of thousands | no | filtered (`somatic_variants`) |
| SV breakends with read support | `purple/<T>.purple.sv.vcf.gz` | bgzip VCF + tbi | thousands | no | support columns only |
| SVs with type and cluster | `<T>.linx.svs.tsv` | TSV | hundreds to thousands | no | yes (`samples` counts) |
| SV clusters | `<T>.linx.clusters.tsv` | TSV | hundreds to thousands | no | yes |
| SV chains | `<T>.linx.links.tsv` | TSV | tens to thousands | no | no |
| Breakend x transcript annotation | `<T>.linx.breakend.tsv` | TSV | thousands to tens of thousands | no | filtered (`disruptions`) |
| Fusions | `<T>.linx.fusion.tsv` | TSV | tens to hundreds | no | yes (`fusions`) |
| SV driver per cluster | `<T>.linx.drivers.tsv` | TSV | up to tens | no | no |
| Fusion neoepitope candidates | `<T>.linx.neoepitope.tsv` | TSV | tens to hundreds | no | no |
| Copy number segments | `purple/<T>.purple.cnv.somatic.tsv` | TSV | thousands | no | no |
| Fit segments | `purple/<T>.purple.segment.tsv` | TSV | thousands | no | no |
| Gene x transcript copy number | `purple/<T>.purple.cnv.gene.tsv` | TSV | about 39,000 (one per gene transcript) | no | filtered (`gene_cn`) |
| Arm copy number | `purple/<T>.purple.chromosome_arm.tsv` | TSV | about 40 (one per arm) | no | yes (`arm_cn`) |
| Driver catalog, PURPLE | `purple/<T>.purple.driver.catalog.somatic.tsv` | TSV | tens | no | no |
| Driver catalog, LINX | `<T>.linx.driver.catalog.tsv` | TSV | tens | no | yes (`drivers`) |
| Neoepitopes (point and SV) | `neo/scorer/<T>.neo.neoepitope.tsv` | TSV | hundreds | yes | no |
| Peptide x HLA scores | `neo/scorer/<T>.neo.peptide_scores.tsv` | TSV | tens of MB | yes | no |
| Immune receptor CDR3 sequences | `cider/<T>.cider.vdj.tsv.gz` | gzip TSV | tens to hundreds | no | no |
| Telomeric breakends | `teal/<T>.teal.breakend.tsv.gz` | gzip TSV | tens of thousands | yes | no |
| Virus integration breakends | `virusbreakend/<T>.virusbreakend.vcf` (the summary is in group A) | plain VCF | tens to hundreds | no | no |
| SNV 96-context counts | `sigs/<T>.sig.snv_counts.csv` | CSV | 96 | yes | no |
| SNV, indel and SV context counts | `chord/<T>.chord.mutation_contexts.tsv` | TSV | 1 row, 146 cols | yes | no |

## C. Germline calls (matched samples only)

| Readout | File | Format | Rows |
|---|---|---|---|
| SNV/indel | `purple/<T>.purple.germline.vcf.gz` | bgzip VCF | hundreds |
| Driver catalog, PURPLE | `purple/<T>.purple.driver.catalog.germline.tsv` | TSV | tens |
| Driver catalog, LINX | `linx/germline_annotations/<T>.linx.germline.driver.catalog.tsv` | TSV | a few |
| Gene amplifications and deletions | `purple/<T>.purple.germline_amp_del.tsv` | TSV | hundreds |
| SV breakends | `purple/<T>.purple.sv.germline.vcf.gz` | bgzip VCF | tens of thousands |
| SVs, breakends, disruptions, clusters, chains | `linx/germline_annotations/<T>.linx.germline.{svs,breakend,disruption,clusters,links}.tsv` | TSV | hundreds to tens of thousands |

PEACH (section A) is also germline.

## D. QC distributions (per BAM, for plots, not calls)

- `bamtools/<S>/`: `coverage`, `frag_length`, `exon_coverage`,
  `gene_coverage` (514 panel genes x depth bins), `partition_stats`.
- `alignments/<S>/`: `redux.duplicate_freq`, `redux.bqr`,
  `redux.jitter_params`, `redux.ms_table.tsv.gz`.
- `esvee/`: `prep.disc_stats` (1 row), `prep.fragment_length`.
- `cobalt/`: `gc.median`, `ratio.median`.

All TSV.

## E. Intermediate files (inputs to later pipeline steps)

Not for aggregation: `sage/somatic/*.sage.somatic.vcf.gz` (all
candidates, hundreds of MB), `sage/germline`, `pave/somatic`,
`pave/germline`, `sage.somatic.fit_variant.tsv`, all `esvee/` VCFs,
TSVs and prep BAMs, `amber/` BAF, PCF, contamination, SNP VCF and
homozygous regions, `cobalt/` ratios and PCF, `purple/` purity range,
clonality, histogram and `circos/`, `linx/*.vis_*.tsv`, `cuppa/`
feature tables, `cider/` alignments, layout and BAM, `teal/` telomere
BAMs, `neo/finder/`, `sage/visualiser/*.vis.vcf.gz`, and the BAMs in
`alignments/`.

Some of these are read by Prism's SV table (`scripts/svCohort.R`): the
ESVEE `breakend.tsv` and unfiltered VCF, and the BAMs
(`bamEvidence.sh`).

## F. Display files

`orange/<T>.orange.pdf`, `linx/<T>_linx.html` (tens to hundreds of
MB), `qsee/<T>.qsee.vis.report.pdf`, PNGs under `purple/plot/`,
`linx/` and `cuppa/`, `sage/visualiser/*.html.gz`.

## G. Multi-sample outputs

- `out/multiqc_report.html`, written by the pipeline (contents not
  checked).
- The QSEE cohort report, written by `qcCohort.sh` into
  `res/prism/qc/hmf/`.
- The cohort report, written by `cohortReport.sh` into
  `res/prism/cohort/`.
- The cohort tables and the SV table, written by `postOA.sh` into
  `res/prism/db/`.

## Facts that matter for aggregation

1. The sample is named in the file name, not in the rows. Only CHORD
   (`sample`), CUPPA (`sample_id`), TEAL (`sampleId`), QSEE
   (`SampleId`) and the signature counts (column header) carry it.
2. The file prefix differs by tool. Tumor files use the tumor ID,
   PEACH uses the normal ID, and BAM-level tools write one file per
   BAM. Tumor IDs need not follow one pattern (the sample number may
   be `_T01` or `_T02`; a cell line may have a name of another form).
3. VCF sample column order differs. `purple.somatic.vcf.gz` and
   `purple.sv.vcf.gz` list normal then tumor; `purple.germline`,
   `pave.germline` and `sage.germline` list tumor then normal.
   Tumor-only VCFs list the tumor only. Select by name, not position.
4. Formats: TSV in nearly all files, some gzipped. Exceptions:
   `sig.snv_counts.csv` (CSV), `purple.qc` and `amber.qc` (key-value
   without header), `flag_counts` (flagstat text), `orange.json`
   (JSON), `virusbreakend.vcf` (plain VCF, not bgzipped).
5. Column naming varies: camelCase (most tools), snake_case (CHORD,
   CUPPA), PascalCase (bamtools, ESVEE, NEO, LINX vis files).
6. Tumor-only samples have no signatures, CHORD, CUPPA, NEO, PEACH,
   germline files, TEAL breakends or normal BAM metrics. Their
   `purple.somatic.vcf.gz` has several times as many records as a
   matched sample's.
7. The two somatic driver catalogs differ (checked in all samples of
   one run). The PURPLE catalog holds every candidate: entries marked
   `REPORTED` plus entries marked `NOT_REPORTED` (mostly LOH and
   HET_DEL, some AMP, DEL and MUTATION). The LINX catalog holds the
   PURPLE `REPORTED` entries plus LINX `DISRUPTION` entries. The
   cohort report reads only the LINX catalog, so the `NOT_REPORTED`
   candidates do not appear in it.
