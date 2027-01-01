# Copy number reports

This document covers the copy number (CNV) results Prism makes after
oncoanalyser: the ORANGE CNV report, `scripts/orangeCnvReport.R`, which
collects ORANGE's copy number records of every sample and checks them
against the PURPLE files (section 3), and the Prism CNV report,
`scripts/prismCnvReport.R`, which applies PURPLE's copy number rules to
every gene, without the driver panel and reporting selection of PURPLE
and ORANGE (section 5). A list of copy number segments as events of
their own is not built yet (`SV_CNV_ISSUES.md` 1.4, 1.5).

Every statement about a Hartwig tool below was checked in its source
code at the tag the run used (PURPLE `purple-v4.4`, ORANGE
`orange-v5.0.1`, hmftools repository) and against this run's files.
Numbers are from the second pipeline run of the cohort (reports of
2026-12-05, run again on 2026-12-12 with the rule of 3.7; 14 samples,
8 with a matched normal), except where a
passage says it is from the first run (2026-11-25; 9 with a matched
normal); those were measured by hand and not redone.

Contents:

1. The copy number files
2. How PURPLE calls copy number drivers
3. The ORANGE CNV report (`scripts/orangeCnvReport.R`)
4. Traps in the PURPLE and ORANGE output
5. The Prism CNV report (`scripts/prismCnvReport.R`)

## 1. The copy number files

All in `out/<group>/`. "8" means the groups with a matched normal only.
The group counts are of the current run; the rows per sample were
measured on the first run of the cohort.

Primary files: genome-wide, nothing selected.

| File | Groups | Rows per sample | What it holds |
|---|---|---|---|
| `cobalt/<S>.cobalt.ratio.tsv.gz` | 14 | one per 1 kb window | tumor and normal read depth and GC-normalized ratio |
| `cobalt/<S>.cobalt.ratio.pcf` | 14 tumor + 8 normal | 847 to 5,941 | segmented COBALT ratios |
| `amber/<T>.amber.baf.tsv.gz` | 14 | 0.5 to 1.7 million | tumor and normal B-allele frequency at heterozygous SNP sites |
| `amber/<T>.amber.baf.pcf` | 14 | 47 to 11,311 | segmented B-allele frequency |
| `purple/<T>.purple.segment.tsv` | 14 | 4,053 to 9,057 | segments used in the purity fit, each with a germline status |
| `purple/<T>.purple.cnv.somatic.tsv` | 14 | 145 to 7,578 | the somatic copy number call: segments that tile every chromosome with no gap or overlap; total, minor and major allele copy number, BAF, what starts and ends each segment (an SV type, CENTROMERE, TELOMERE, EXCL, UNKNOWN or NONE), method |
| `purple/<T>.purple.cnv.gene.tsv` | 14 | 39,073 or 39,501 (428 chrY genes in the samples called male) | one row per gene (canonical transcript), plus a row for each other transcript the driver gene panel names (CDKN2A): minimum and maximum copy number, minor allele copy number, the segments at the minimum |
| `purple/<T>.purple.chromosome_arm.tsv` | 14 | 41 or 43 | mean, median, minimum and maximum copy number per arm |
| `purple/<T>.purple.purity.tsv`, `.purple.qc` | 14 | 1 | purity, ploidy, sex, QC status |
| `purple/<T>.purple.germline_amp_del.tsv` | 8 | 259 to 7,285 | germline amplifications and deletions, one row per gene and region, with a `filter` column (PASS or the reasons in 2.2) |

Selected records, made from the primary files:

| Source | Selection |
|---|---|
| `purple.driver.catalog.somatic.tsv`, types AMP, PARTIAL_AMP, DEL, HET_DEL, LOH | driver panel genes that pass PURPLE's rules (2.1); REPORTED or NOT_REPORTED |
| `cnv.gene.tsv` columns `driverType`, `reportedStatus` | the same rows, one type per gene (4.1) |
| `purple.driver.catalog.germline.tsv`, type GERMLINE_DELETION | the PASS `germline_amp_del.tsv` rows of panel genes (2.2) |
| LINX `linx.driver.catalog.tsv` | PURPLE's REPORTED rows, unchanged (`ACTUAL_METHODS.md`) |
| ORANGE JSON `purple.somaticGainsDels`, `germlineGainsDels`, `armCopyNumberAbberations` | section 3 |
| Prism CNV report `all_events` (`prismCnvReport.R`) | PURPLE's rules of 2.1 on every gene of `cnv.gene.tsv`, not only panel genes, with the QC rule as a column (section 5) |
| Prism CNV report `events_hc`, `genes` | of these, AMP above the threshold and DEL, of protein-coding genes, that the QC rule keeps (5.4) |

## 2. How PURPLE calls copy number drivers

PURPLE makes catalog rows only for the genes of the driver gene panel,
`DriverGenePanel.38.tsv` in Hartwig's reference data (514 genes in this
run; sheet `driver_gene_panel` of the ORANGE CNV report). oncoanalyser
3.0.0 replaces it with the file given in its `driver_gene_panel`
parameter (`workflows/wgts.nf`); the same file also goes to its SAGE,
PAVE, LINX, Isofox, bam-tools and QSEE steps, so replacing it means
rerunning those. Nothing in oncoanalyser 3.0.0 takes the sample's sex
as input: the samplesheet has no such field, and PURPLE uses the sex
AMBER and COBALT infer from the reads (4.5).

### 2.1 Somatic (`AmplificationDrivers`, `DeletionDrivers`)

For each `cnv.gene.tsv` row of a driver panel gene:

- **AMP**: minimum copy number above ploidy x the panel's
  `amplificationRatio` (3 for all 514 genes of the panel this run used,
  `DriverGenePanel.38.tsv`). On chrX the
  threshold is halved if AMBER calls the sample male (`purple.qc`
  `AmberGender`). **PARTIAL_AMP**: only the maximum is above it. A gene
  that misses the threshold but passes 0.85 x the threshold gets the
  same type with driver likelihood 0 (likelihood 1 otherwise). With QC
  status WARN_HIGH_COPY_NUMBER_NOISE an amplification also needs an SV
  at one end of the gene's minimum region.
- **DEL**: minimum copy number below 0.5 (likelihood 1). **HET_DEL**
  (autosomes): minimum / ploidy below the panel's
  `hetDeletionThreshold` (0.6 for all panel genes; likelihood
  0). **LOH**: minimum minor allele copy number below 0.5, if not DEL or
  HET_DEL (likelihood 0). With QC status WARN_DELETED_GENES or
  WARN_HIGH_COPY_NUMBER_NOISE a deletion or LOH needs SVs at both ends
  of the minimum region, or a region under 10 Mb with an SV at one end
  and a centromere or telomere at the other.
- **REPORTED** if the panel reports that type for the gene
  (`reportAmplification`, `reportDeletion`, `reportHetDeletion`,
  `reportLoh`), else NOT_REPORTED. Both are written to the catalog.

Amplifications are found first, then deletions and LOH, so a gene can
have two catalog rows (4.1).

### 2.2 Germline (`GermlineStatusCalcs`, `GermlineAmpDelFinder`)

Each copy number region gets a germline status from the normal's read
depth ratio. A region with status HOM_DELETION, HET_DELETION or
AMPLIFICATION (extended by 500 bases at an end without a germline SV)
that overlaps an exon gives one `germline_amp_del.tsv` row per gene.
`germlineCopyNumber` is 2 x the normal's ratio; `tumorCopyNumber` the
tumor's copy number; `tumorStatus` the germline status, except that a
HET_DELETION with tumor copy number below 0.5 becomes HOM_DELETION.

`filter`:

- LOW_DEPTH_NO_SVS: fewer than 2 depth windows and no SV at either end;
- INCONSISTENT_CN (deletions only): the tumor copy number exceeds the
  major allele copy number of the overlapping segment by more than
  max(0.5, 0.2 x that major allele copy number);
- COHORT_FREQ: the region's count in Hartwig's file
  `cohort_germline_amp_del_freq.38.csv` is 4 or more;
- otherwise PASS.

Only PASS rows of panel genes get a `reportedStatus` and a germline
catalog row. REPORTED: an amplification if the panel's
`reportGermlineAmplification` is TRUE; a deletion if
`reportGermlineDeletion` is ANY or VARIANT_NOT_LOST, or WILDTYPE_LOST
and the deletion is homozygous. Every such catalog row has type
GERMLINE_DELETION, also for amplifications (4.2).

## 3. The ORANGE CNV report (`scripts/orangeCnvReport.R`)

ORANGE's JSON (`orange/<sample>.orange.json`) holds the pipeline's own
short list of copy number events in its `purple` section.
`orangeCnvReport.R` collects those records of every sample into
`res/prism/cnv/orange_cnv_report.xlsx`, with the ORANGE fields
unchanged, and adds the PURPLE values each record was built from (user
request, 2026-11-25). It does for copy number what the ORANGE SV report
does for SVs (`SV_REPORT.md` section 13). Records are linked to
PURPLE's rows; its somatic records are the rows of the Prism CNV report
with `in_orange_report` TRUE (section 5). Records of genes in PAR1 and
PAR2 are left out (3.6), and so are the chrX and chrY records of tumors
without a matched normal (3.7).

### 3.1 What ORANGE lists

Checked in the ORANGE source at tag `orange-v5.0.1` (`PurpleDataLoader`,
`PurpleInterpreter`, `GermlineGainDeletionFactory`):

| JSON list | Records |
|---|---|
| `purple.somaticGainsDels` | somatic driver catalog rows of type AMP, PARTIAL_AMP, DEL, HET_DEL or LOH with `reportedStatus` other than NOT_REPORTED, that have a `cnv.gene.tsv` row of the same gene and transcript |
| `purple.germlineGainsDels` | germline driver catalog rows of type GERMLINE_DELETION or GERMLINE_AMP with `reportedStatus` REPORTED that have a REPORTED `germline_amp_del.tsv` row of the gene and a `cnv.gene.tsv` row; null without a germline PURPLE run (tumor-only groups) |
| `purple.armCopyNumberAbberations` | `chromosome_arm.tsv` arms whose mean copy number is above 1.25 (GAIN) or below 0.75 (LOSS) x the expected ploidy |

ORANGE's values:

- Somatic `minCopyNumber`, `maxCopyNumber`: the catalog values, negative
  values set to 0. `relativeCopyNumber`: `cnv.gene.tsv`
  `relativeMinCopyNumber`. `minMinorAlleleCopies`: `cnv.gene.tsv`
  `minMinorAlleleCopyNumber`. `armCopyNumber`: the mean copy number of
  the gene's arm (P if the gene's band starts with p). `geneRange`: FULL
  for AMP, PARTIAL otherwise (4.3). `exonStart`, `exonEnd`: always
  null.
- Germline: chromosome, band, statuses, exons and `geneRange` from the
  first REPORTED `germline_amp_del.tsv` row of the gene (file order);
  `minCopyNumber` the lowest tumor copy number of those rows;
  `germlineMinCopyNumber` the lowest germline copy number;
  `maxCopyNumber` the first row's tumor copy number, raised to the
  `cnv.gene.tsv` maximum if any row is partial and to the highest tumor
  copy number if there are several rows. `relativeCopyNumber`,
  `minMinorAlleleCopies` and `armCopyNumber` as for somatic records,
  from the gene's `cnv.gene.tsv` row and its arm's mean copy number.
- `driverInterpretation`: HIGH if the driver likelihood is 0.8 or more,
  MEDIUM if 0.2 or more, else LOW.
- Arms: expected ploidy is the sample ploidy, halved for chrX and chrY
  if `purity.tsv` `gender` is MALE; chrY is skipped if FEMALE.
  `copyNumber` is the median (4.4); `relativeCopyNumber` mean / expected
  ploidy; `driverInterpretation` HIGH beyond 1.4 or 0.6 x the expected
  ploidy, else LOW.

### 3.2 Running it

```
Rscript --vanilla Prism/scripts/orangeCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
```

Run from the project folder. `OUT_DIR` (the oncoanalyser output)
defaults to `out`, `DB_DIR` to `res/prism/db`, `CNV_DIR` to
`res/prism/cnv` (created if missing). It reads the ORANGE JSON of every
sample in `DB_DIR/samples.tsv`, the PURPLE files
`driver.catalog.somatic.tsv`, `cnv.gene.tsv`, `chromosome_arm.tsv`,
`purity.tsv` and `purple.qc` of every sample,
`driver.catalog.germline.tsv` and `germline_amp_del.tsv` of the
samples with a matched normal, and the driver gene panel PURPLE used.
It finds the panel from PURPLE's task scripts
(`OUT_DIR/logs/<group>/purple.<group>.command.sh`, argument
`-driver_gene_panel`, and `.command.run`, the link that staged the
file), so a panel replaced with oncoanalyser's `driver_gene_panel`
parameter is found too. It writes `CNV_DIR/orange_cnv_report.xlsx`.
Of the Prism outputs it needs only `samples.tsv` (from `postOA.sh`).
It takes a few seconds. It needs the R packages `tidyverse`, `fs`,
`jsonlite` and `openxlsx`. The workbook has an explicit window size,
Arial font, a frozen header row on every sheet and filters on the data
sheets. Column widths: `prism_methods.md` section 8.

### 3.3 The workbook

| Sheet | One row is | Rows (this run) |
|---|---|---|
| `somatic_gains_dels` | an ORANGE somatic gain or deletion (gene, transcript, type) | 77 |
| `germline_gains_dels` | an ORANGE germline gain or deletion (gene) | 36 |
| `driver_gene_panel` | a gene of the driver gene panel the run used (`DriverGenePanel.38.tsv`, as written, plus column `par_gene`, 3.6) | 514 |
| `arm_gains_losses` | an arm ORANGE calls GAIN or LOSS | 133 |
| `samples` | a sample: purity, ploidy, both sex calls, PURPLE QC status, record counts | 14 |
| `about` | a record type or rule, with its definition and count | 14 |
| `glossary` | a column name, the sheets that have it, and what it holds | 104 |

The panel sheet shows which genes PURPLE considers for its copy number
catalog and which event types it reports for each (`report*` columns,
section 2). Its `about` row gives the panel's source path.

In the data sheets the ORANGE fields come first, as ORANGE wrote them;
nested fields are named `prefix_field` (`driver_gene`,
`germlineAmpDelFields_germlineStatus`). The glossary marks them
"ORANGE:". The columns after them are added (marked "Added:"):

- `somatic_gains_dels`: the arm used for `armCopyNumber`; from the
  catalog row `biallelic` and `catalog_other_types` (other copy number
  rows of the same gene, such as an LOH next to an AMP); from the
  `cnv.gene.tsv` row the gene's coordinates, its minimum and maximum
  copy number as PURPLE wrote them (can be negative), the number of
  segments, the region at the minimum with what starts and ends it and
  its method and depth windows, and `cnv_gene_driverType` and
  `cnv_gene_reportedStatus`.
- `germline_gains_dels`: from the gene's REPORTED `germline_amp_del.tsv`
  rows the number of rows; of the first, the region, depth windows,
  detection method and cohort frequency; and the filter values of all
  of them.
- `arm_gains_losses`: the arm's mean (the value ORANGE tests), minimum
  and maximum copy number, and the expected ploidy.

### 3.4 Checks

A JSON list that is empty in every sample (a cohort with no somatic or
germline gain or deletion, or no arm gain or loss) gives a sheet with
no rows; every check still runs, on 0 records.

In a cohort without a matched normal there are no
`driver.catalog.germline.tsv` and `germline_amp_del.tsv` files, so the
script reads none. Sheet `germline_gains_dels` has its columns and no
rows. Nothing was counted, so the germline counts are empty, not 0: in
sheet `samples` for every sample, and `records` of the `about` row
`germline_gains_dels`; the `about` texts say that no group has a
matched normal. With at least one matched group a missing germline file
stops the run.

The run stops, naming the problem, if:

- a sample's JSON is missing, or its `sampleId` differs from
  `samples.tsv`;
- a PURPLE file is missing, or the panel file named by PURPLE's task
  scripts does not exist;
- `purity.tsv` does not have one row per sample, or has a gender other
  than MALE or FEMALE;
- `cnv.gene.tsv` repeats a gene and transcript in a sample;
- `germlineGainsDels` is null for a group with a normal, or present for
  a tumor-only group;
- a somatic record has `germlineAmpDelFields` set;
- a selected catalog row has no `cnv.gene.tsv` row or (germline) no
  REPORTED `germline_amp_del.tsv` row, so that ORANGE would drop it;
- the somatic or germline records are not exactly the selected catalog
  rows (sample, gene, transcript and type, none missing on either side);
- any ORANGE value differs from the value the rules in 3.1 give from
  the PURPLE files (each field is tested, numbers to 1e-6, except
  `tpm`, `tpmPercentile`, `tpmFoldChange` and `plotFilename`, which
  are copied unchecked; the `tpm` fields are empty in this run, which
  has no RNA data);
- the arm records are not exactly the arms the rule in 3.1 selects from
  `chromosome_arm.tsv`, `purity.tsv` ploidy and `gender`, or their
  values differ;
- a REPORTED `germline_amp_del.tsv` row has a filter other than PASS;
- PURPLE's task scripts are missing, or do not name one panel file (by
  `-driver_gene_panel` and a single staging link), the groups used
  different panels, the panel file is missing or lists a gene twice,
  or a gene of the two gain/deletion sheets is not in it;
- no gene of `cnv.gene.tsv` is in PAR1 or PAR2, or a PAR gene name is
  also used outside chrX and chrY (3.6);
- a germline record belongs to a sample without a normal, or a somatic
  record has a chromosome other than chr1 to chr22, chrX and chrY
  (3.7);
- a column has no glossary entry, or an entry matches no column
  (except the germline status counts `germline_AMPLIFICATION`,
  `germline_HET_DELETION` and `germline_HOM_DELETION`, which exist
  only for the statuses present in the run).

These checks test, on every run, the reading of the ORANGE code in 3.1.
They were tested on 2026-11-25 (again after the panel sheet was added)
by changing one value in a copy of the
JSON files (a somatic copy number, a germline status, an arm copy
number and interpretation, a removed somatic and a removed arm record, a
null germline list): the run stopped on each, and ran through on the
unchanged copy.

### 3.5 Results of this run

Second pipeline run of the cohort (14 samples, 8 with a matched
normal); report of 2026-12-12 (Prism 77ded0e), with the rule of 3.7:

- Left out as PAR genes (3.6): 6 somatic records, the CRLF2 records of
  6 samples (AMP in 5 samples PURPLE calls male, PARTIAL_AMP in 1
  sample it calls female); no germline record.
- Left out as chrX and chrY of tumors without a normal (3.7): 8 somatic
  records and 7 arm records, in 5 of the 6 such tumors.
- 77 somatic records kept, in 9 of the 14 samples: AMP 23, PARTIAL_AMP
  12, DEL 32, LOH 10, HET_DEL 0. 1 is on chrX; 2 are on a
  non-canonical transcript. 15 AMP or PARTIAL_AMP records and the 10
  LOH records have driver likelihood 0 (interpretation LOW). 28 of the
  32 DEL records have the whole gene below 0.5 copies but `geneRange`
  PARTIAL (4.3). 15 records have a negative minimum copy number in
  `cnv.gene.tsv`, shown as 0 by ORANGE. One kept record, a PARTIAL_AMP
  (likelihood 0), has an LOH row in the catalog; the CRLF2 AMP and
  PARTIAL_AMP records, which all have one (4.1), are left out.
- 36 germline records in 5 of the 8 samples with a normal, 23 genes.
  All 36 are germline amplifications (germline and tumor status
  AMPLIFICATION, germline copy number 2.60 to 3.08) typed
  GERMLINE_DELETION (4.2). Tumor copy number of the gene: -0.89 to
  5.35.
- 133 arm records in all 14 samples: 76 GAIN (47 HIGH), 57 LOSS (22
  HIGH); 16 on chrX or chrY. For 13 of them the reported median would
  not pass the threshold the mean passed (4.4).
- Not listed by ORANGE: 851 NOT_REPORTED copy number rows of the
  somatic catalog, and 21,748 `germline_amp_del.tsv` rows that are not
  REPORTED (6,632 of them not PASS).
- PURPLE's two sex calls agree in every sample (4.5). In the first run
  they differed in 1 sample, whose normal has since been left out.

### 3.6 Genes in PAR1 and PAR2 left out

User decision of 2026-12-05: copy number in the pseudoautosomal regions
cannot be called reliably with PURPLE 4.4 (4.6), so after the checks of
3.4 the report leaves out every somatic and germline gain/deletion
record of a gene with any base of any `cnv.gene.tsv` transcript in PAR1
or PAR2, in every sample. Regions (GRCh38): chrX and chrY 10,001 to
2,781,479 (PAR1); chrX 155,701,383 to 156,030,895 and chrY 56,887,903
to 57,217,415 (PAR2). In this pipeline's gene table that is 40 genes,
two of them on the driver panel (CRLF2, PPP2R3B).

- Sheet `driver_gene_panel` gets a column `par_gene` (TRUE for those
  genes).
- Sheet `about` has a row `par_genes` with the rule and the number of
  somatic and germline records left out; the rows `somatic_gains_dels`
  and `germline_gains_dels` give the same numbers. The records
  themselves are not listed (user decision).
- The `samples` sheet counts the records that remain;
  `somatic_catalog_cn_rows` still counts every copy number row of the
  catalog.
- Arm records are kept; the chrX p arm includes PAR1.
- The run stops if no gene of `cnv.gene.tsv` is in PAR1 or PAR2, or if
  a PAR gene name is also used on another chromosome (records are
  matched by gene name).

The Prism CNV report applies the same rule with the same regions
(`prismCnvReport.R`, `par_regions`; section 5.3). The cohort report
applied it too until 2026-12-12, when its copy number sheets
(`gene_cn`, `arm_cn`, `drivers`) were removed (user decision of
2026-12-11). The ORANGE PDF reports of the pipeline still show the
records.

### 3.7 chrX and chrY of tumors without a normal left out

User decision of 2026-12-11: for a tumor without a matched normal
(`has_normal` FALSE in `samples.tsv`), both CNV reports leave out every
copy number record on chrX or chrY. The user's reason: "I do not want
to convolve indeterminate sex assignment with real events." Both sex
calls of such a tumor come from the tumor alone (4.5), and the calls on
chrX and chrY depend on the sex: PURPLE's halved chrX amplification
threshold (2.1), the LOH and DEL calls on the single chrX and chrY copy
of a male (5.2, `male_sex_chromosome`) and ORANGE's expected ploidy of
the arms (3.1). A tumor with a matched normal keeps its chrX and chrY
records, except those of the PAR genes (3.6). The manifest's sex is
not used. The SV and SNV reports keep chrX and chrY of every tumor.

- ORANGE CNV report: after the checks of 3.4 and the PAR step, the
  somatic gain/deletion records and the arm records on chrX or chrY of
  these tumors are left out. There are no germline records to leave
  out: they exist only for groups with a normal (checked).
- Prism CNV report: after the catalog check of 5.5 and the PAR step,
  the `all_events` records (and so `events_hc` and `genes`) and the
  `arms` rows on chrX or chrY of these tumors are left out.
- The PAR step runs first, so a PAR gene record of such a tumor is
  counted under `par_genes` only.
- Sheet `about` of each report has a row `xy_without_normal` with the
  rule and the number of records left out; the rows of the sheets
  concerned say so. The records themselves are not listed. They stay
  in PURPLE's files and in the ORANGE JSON.
- The `samples` sheets count the records that remain.

This run: 6 of the 14 tumors have no normal, 3 of them cell lines.
Left out: ORANGE 8 somatic and 7 arm records; Prism 9,134 rows of
`all_events` (LOH 8,901, DEL 165, AMP 51, PARTIAL_AMP 17), 36 of
`events_hc` and 18 of `arms`. The rerun of 2026-12-12 was compared
with the output before the rule: every remaining row of the record
and arm sheets equals a row of the earlier output, cell for cell;
every row that is gone is a chrX or chrY row of one of the six tumors;
in `genes` 33 genes are gone and 2 others, on chrX or chrY, have lower
counts; in the `samples` sheets only rows of the six tumors changed.
The 77 ORANGE somatic records are still exactly the Prism rows with
`in_orange_report` TRUE, and the 133 ORANGE arm records exactly the
Prism arms with an `orange_call`.

## 4. Traps in the PURPLE and ORANGE output

### 4.1 `cnv.gene.tsv` holds one driver type per gene

PURPLE writes the type of each catalog row into the gene's
`cnv.gene.tsv` row, amplifications first, then deletions and LOH
(`PurpleApplication`). A gene with both an AMP and an LOH row shows LOH
in `cnv.gene.tsv`. The somatic catalog is the full list: it has 942
copy number rows in this run, `cnv.gene.tsv` 927 flagged rows.

### 4.2 Germline amplifications typed GERMLINE_DELETION

PURPLE 4.4 gives every germline catalog row it makes from
`germline_amp_del.tsv` the type GERMLINE_DELETION
(`GermlineAmpDelFinder`: `.driver(DriverType.GERMLINE_DELETION)`), also
for amplifications. GERMLINE_AMP exists in PURPLE's type list but is
not used. ORANGE copies the type. Read the event from
`germline_amp_del.tsv` `germlineStatus` (ORANGE
`germlineAmpDelFields.germlineStatus`), not from the driver type.

### 4.3 ORANGE `geneRange`

For somatic records ORANGE sets FULL for AMP and PARTIAL for every
other type, also for a deletion of the whole gene (`dbScheme/orange.md`, error
3). For germline records it comes from `isPartial` of the gene's first
`germline_amp_del.tsv` row.

### 4.4 ORANGE arm copy number

ORANGE selects an arm by its mean copy number but reports the median as
`copyNumber` (`dbScheme/orange.md`, error 5). The report adds `meanCopyNumber`.

### 4.5 Two sex calls

PURPLE's chrX amplification threshold uses AMBER's sex (`purple.qc`
`AmberGender`); ORANGE's arm calls use `purity.tsv` `gender`, which is
COBALT's sex for a group with a normal and AMBER's for a tumor-only
group (`PurpleApplication`). Both are on the `samples` sheet. Neither
comes from the manifest. For a tumor without a matched normal both
come from the tumor alone; both reports leave out its chrX and chrY
records (3.7).

### 4.6 Pseudoautosomal genes in male tumors

PURPLE 4.4 and COBALT 3.0 give all of chrX one germline copy in a male,
the pseudoautosomal regions included, and the halved chrX amplification
threshold (2.1) has no exception there. A male has two copies of a
pseudoautosomal gene. The effect on its copy number depends on the
case: too high without a matched normal (by 1/purity - 1 copies), too
low when the region is merged into the chrX segment next to it, about
right when an SV bounds the segment. The panel has two such genes,
CRLF2 and PPP2R3B, both in pseudoautosomal region 1. Since 2026-12-05
their records are left out of the reports (3.6).

On the first run of the cohort (2026-11-25; not redone on the current
run) all 5 CRLF2 AMP records were in male tumors. With two germline
copies and the unhalved ratio of 3, PURPLE would make none of them. Two of the tumors show no gain at the gene; three show a gain
below the threshold, and in two of those the stretch upstream of the
gene is higher than the gene and not resolved by depth. The same code is in purple-v4.5-beta.5 and on
master of 2026-11-18. Full account, with the per-tumor values:
`SV_CNV_ISSUES.md`, issue 1.2. Until 2026-12-05 the report listed the
records unchanged; they are now left out (3.6).

## 5. The Prism CNV report (`scripts/prismCnvReport.R`)

User decisions of 2026-12-05: a copy number report without the driver
selection of PURPLE and ORANGE, with genes in PAR1 and PAR2 left out
(3.6) and no germline copy number (germline reporting can need IRB
approval). Since 2026-12-11 the chrX and chrY records of tumors without
a matched normal are left out too (3.7). It reads PURPLE's primary files, not the ORANGE JSON. The
ORANGE CNV report (section 3) stays as the record of what the
pipeline's own reports show. Later the same day the user set its
layout: the tumor counts per gene first, then a main event table of
AMP and DEL in protein-coding genes, and the full event table at the
end (5.4).

### 5.1 What differs from ORANGE

| | ORANGE CNV report | Prism CNV report |
|---|---|---|
| Genes | the 514 of the driver gene panel | every row of `cnv.gene.tsv` (39,073 or 39,501 per tumor) in `all_events`; protein-coding genes in `events_hc` and `genes` |
| Event rules (2.1) | PURPLE's | PURPLE's, unchanged |
| PURPLE's QC rule (2.1) | applied | a column, `purple_qc_rule`, in `all_events`; applied in `events_hc` and `genes` |
| REPORTED (panel `report*` columns) | REPORTED rows only | every row; `in_orange_report` marks ORANGE's |
| Germline | REPORTED rows | none |
| Arms | GAIN and LOSS only | every arm, ORANGE's call as a column |
| PAR genes (3.6) | left out | left out |
| chrX and chrY of tumors without a normal (3.7) | left out | left out |

### 5.2 The rule

PURPLE 4.4's copy number driver rules (`AmplificationDrivers`,
`DeletionDrivers`, `PurpleCommon`, `SegmentSupport`; read at
`purple-v4.4`), applied to every `cnv.gene.tsv` row instead of only
those of panel genes. PURPLE tests every row of the same table (the
list it writes to `cnv.gene.tsv`, `PurpleApplication`), so for a panel
gene the result is PURPLE's own.

- **AMP**: minimum copy number above `amp_threshold`, the sample
  ploidy x 3 (the panel's `amplificationRatio`), halved on chrX if
  `purple.qc` `AmberGender` is MALE. **PARTIAL_AMP**: only the maximum
  is above it. If neither, the same test at 0.85 x the threshold gives
  the same type with `amp_candidate` TRUE (PURPLE's driver likelihood
  0).
- **DEL**: minimum copy number below 0.5. **HET_DEL** (chr1 to chr22,
  ploidy above 0): not DEL and minimum / ploidy below 0.6 (the panel's
  `hetDeletionThreshold`). **LOH**: neither, and minimum minor allele
  copy number below 0.5.
- The two sets are tested separately, so a gene can have one row of
  each (for example PARTIAL_AMP and DEL, or AMP and LOH), as in
  PURPLE's catalog (4.1).
- `amplificationRatio` and `hetDeletionThreshold` are per gene in the
  panel, 3 and 0.6 for all 514 genes. Genes outside the panel get these
  values; the run stops if they ever differ between panel genes.
- **`purple_qc_rule`**: PURPLE drops records by the tumor's QC status.
  With WARN_HIGH_COPY_NUMBER_NOISE an AMP or PARTIAL_AMP needs an SV at
  one end of the gene's minimum region; with WARN_DELETED_GENES or
  WARN_HIGH_COPY_NUMBER_NOISE a DEL, HET_DEL or LOH needs SVs at both
  ends, or a region under 10 Mb with an SV at one end and a centromere
  or telomere at the other. An SV end is a segment support of BND, INV,
  DEL, SGL, INS, INF, DUP or MULTIPLE (`SegmentSupport.isSV`; INF, an
  inferred breakend, counts). `all_events` keeps the record and the
  column says `not applied`, `met` or `not met`; `events_hc` and
  `genes` leave the `not met` records out.
- **`gene_biotype`**: the Ensembl biotype of the gene's canonical
  transcript (the transcript of its canonical `cnv.gene.tsv` row) in
  the Ensembl data cache PURPLE used (`ensembl_trans_exon_data.csv`,
  column `BioType`). 19,281 of the 39,500 genes are protein_coding.
  The others include lncRNA (with the LINC genes), miRNA, snRNA,
  pseudogenes and the immunoglobulin and T-cell receptor gene segments
  (`IG_*_gene`, `TR_*_gene`). Ensembl labels protein_coding 80 genes
  whose name joins two other gene names with a hyphen (readthrough
  genes, one transcript through two neighboring genes, for example
  NME1-NME2) and 5 genes with LINC names; they are kept (user
  decision). ATP6V1G2-DDX39B is a readthrough gene whose
  canonical transcript is nonsense_mediated_decay, so it is not
  protein_coding.
- **`male_sex_chromosome`**: TRUE for chrX and chrY rows of a tumor
  AMBER calls male. There the germline has one copy: PURPLE uses no
  allele frequencies, so the minor allele copy number is 0 and every
  gene that is not DEL gets LOH, and the loss of one copy is a DEL.
  The rows are kept as PURPLE's rules give them and marked. They are
  all from tumors with a matched normal: the chrX and chrY rows of the
  others are left out (3.7).
- **`in_purple_catalog`**: a panel gene's record that PURPLE's QC rule
  keeps, which the somatic driver catalog has; **`in_orange_report`**:
  of these, the REPORTED rows, which ORANGE lists.

### 5.3 Running it

```
Rscript --vanilla Prism/scripts/prismCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
```

Run from the project folder, as a job or on a compute node. `OUT_DIR`
defaults to `out`, `DB_DIR` to `res/prism/db`, `CNV_DIR` to
`res/prism/cnv`. It reads `DB_DIR/samples.tsv`; of every tumor the
PURPLE files `cnv.gene.tsv`, `driver.catalog.somatic.tsv` (for the
check only), `chromosome_arm.tsv`, `purity.tsv` and `purple.qc`; and
the driver gene panel and Ensembl data cache PURPLE used
(`-driver_gene_panel`, `-ensembl_data_dir`), found from PURPLE's task
scripts as in 3.2. It writes `CNV_DIR/prism_cnv_report.xlsx` and
`CNV_DIR/prism_cnv_gene_events.csv` (sheet `all_events`). It needs
the R packages `tidyverse`, `fs` and `openxlsx`. On this run: 21
seconds, 1.3 GB. After the check of 5.5 it leaves out the rows of the
40 genes with any base of any `cnv.gene.tsv` transcript in PAR1 or
PAR2, by the rule and regions of 3.6 (`par_regions`), and then the
chrX and chrY rows, genes and arms, of the tumors without a matched
normal (3.7).

### 5.4 The workbook

Layout and column widths are as in the ORANGE CNV report (3.2).

| Sheet | One row is | Rows (this run) |
|---|---|---|
| `genes` | a gene with at least one row in `events_hc`, by `total_count`, high to low | 2,345 |
| `events_hc` | an AMP or DEL row of a protein-coding gene that the QC rule keeps | 2,616 |
| `arms` | a chromosome arm of a tumor (`chromosome_arm.tsv`), except chrX and chrY of tumors without a normal (3.7) | 572 |
| `samples` | a tumor: purity, ploidy, both sex calls, QC status, row counts | 14 |
| `all_events` | a tumor, gene, transcript and event type: every record, except those of PAR genes (3.6) and chrX and chrY of tumors without a normal (3.7) | 97,429 |
| `about` | a rule or term, with its definition and count | 15 |
| `glossary` | a column, the sheets that have it, what it holds | 71 |

Row order: `all_events` (and `prism_cnv_gene_events.csv`) by tumor
(`sample_id`), chromosome (chr1 to chr22, chrX, chrY), gene start,
gene and transcript, and within a gene by event in the order AMP,
PARTIAL_AMP, DEL, HET_DEL, LOH; `events_hc` keeps that order. `arms`
by tumor, chromosome and arm. `genes` as in its row above.

User decisions of 2026-12-05 for the first two sheets:

- `events_hc` is the main event table: the rows of `all_events`
  of protein-coding genes (`gene_biotype` protein_coding) with event
  AMP above `amp_threshold` (`amp_candidate` FALSE) or DEL, and
  `purple_qc_rule` not `not met`. It has the columns of `all_events`
  without `gene_biotype`, `amp_candidate` and `chromosome`. PARTIAL_AMP, the
  amplification candidates, HET_DEL, LOH, genes that are not
  protein-coding and the records the QC rule drops are in `all_events`
  only.
- In `events_hc` and `genes`, `band` carries the chromosome
  (`1p36.33`, `Xp11.4`) and there is no `chromosome` column; in
  `all_events` `band` is as PURPLE writes it (`p36.33`), next to
  `chromosome`.
- `genes` has the columns `gene`, `band`, `gene_start`,
  `gene_end` (canonical transcript), `in_driver_panel`, `total_count`,
  `amp_count`, `del_count` and `with_normal`. `total_count` is the
  number of distinct tumors with an AMP or DEL row of the gene in
  `events_hc`; `amp_count` and `del_count` split it by type (no
  tumor has both for one gene; checked, so `total_count` = `amp_count`
  + `del_count`). `with_normal` is text `n/m`: n of the m tumors of
  `total_count` have a matched normal. A gene with two transcripts
  counts once per tumor. Ties in `total_count` are in genome order.
  There is no tumor-count cutoff. Counts of other types: filter
  `all_events`.

### 5.5 Checks

The run stops, naming the problem, if:

- a PURPLE file, the panel file or the Ensembl data folder is
  missing, or the groups used different ones;
- PURPLE's task scripts are missing, or do not name the panel or the
  Ensembl data folder by a single staging link;
- `purity.tsv` or `purple.qc` is not one row per tumor, gives a sex
  other than MALE, FEMALE or MALE_KLINEFELTER, or `purity.tsv` has no
  ploidy;
- `cnv.gene.tsv` repeats a gene and transcript in a tumor, has a
  chromosome other than chr1 to chr22, chrX and chrY, a number column
  that does not parse, a segment support PURPLE does not define, or an
  `isCanonical` value that is not true or false;
- the panel lists a gene twice, its `amplificationRatio` or
  `hetDeletionThreshold` differs between genes, or a `report*` flag is
  not TRUE or FALSE;
- the somatic driver catalog repeats a gene, transcript and type in a
  tumor;
- **for the panel genes, the records the rules keep (`purple_qc_rule`
  not `not met`) are not exactly the AMP, PARTIAL_AMP, DEL, HET_DEL and
  LOH rows of PURPLE's somatic driver catalog** (tumor, gene,
  transcript and type, none missing on either side), a record the QC
  rule drops is in the catalog, or a catalog row's driver likelihood,
  reportedStatus or copy numbers differ from what the rules give. This
  tests the reading of PURPLE's code on every run; this run: 942
  catalog rows, all equal;
- no gene is in PAR1 or PAR2, or a PAR gene name is used on another
  chromosome;
- the Ensembl data gives a transcript two biotypes, or lacks the
  canonical transcript of a `cnv.gene.tsv` gene, or a gene has no
  canonical row or two;
- a gene with a row has no canonical transcript position, a gene's
  canonical position differs between tumors, a cytoband is not of the
  form `p36.33`, a gene has both AMP and DEL in one tumor in
  `events_hc`, or a count of `genes` differs from a recount of
  `events_hc`;
- `chromosome_arm.tsv` has an unknown chromosome or no mean copy
  number;
- a tumor's `has_normal` is missing when the chrX and chrY rows of
  tumors without a normal are left out (3.7);
- `all_events` has more rows than an Excel sheet holds;
- a column has no glossary entry, an entry matches no column, or a
  column is described twice.

Tested on 2026-12-05 by running the script on 10 changed copies of its
inputs (links to the run's files with one file changed): a catalog row
given another type, a catalog row removed, a likelihood changed, a
reportedStatus changed, a panel gene in a tumor without QC rule given
minimum copy number 0.1, an unknown segment support, a QC status set to
PASS in the tumor with the most panel records the QC rule drops, AMBER
sex set to FEMALE in a male tumor with a chrX amplification, one
panel gene's `amplificationRatio` changed, and the canonical transcript
of TP53 removed from the Ensembl data. The run stopped on each, at the
check meant for it, and ran through on an unchanged copy.

Cross-checked against the ORANGE CNV report and the PURPLE files by a
separate script (not in Prism): the 85 rows with `in_orange_report`
TRUE are exactly the 85 somatic records of the ORANGE CNV report, with
the same minimum copy number, and `amp_candidate` is TRUE exactly where
ORANGE's likelihood is 0; the 140 arms with `orange_call` are exactly
ORANGE's 140 arm records, with the same interpretation; for 2,000
random `cnv.gene.tsv` rows per tumor, the types recomputed from the
files by separate code equal the report's (5,336 typed rows, none
missing, none extra); the workbook and the CSV hold the same rows; no
row is of a PAR gene. The same script found `gene_biotype` equal to
the biotype of each gene's canonical transcript by the Ensembl data's
own canonical flag and gene names (33,540 genes); `events_hc`
equal, row for row and value for value, to a rebuild from
`all_events` that tests the copy numbers instead of `amp_candidate`
(2,652 rows); and every count of `genes` equal to a recount by gene.
These numbers are from before the rule of 3.7; the rerun of 2026-12-12
was compared with that output (3.7): 77 rows with `in_orange_report`
TRUE, equal to ORANGE's 77 somatic records, and 133 arms with
`orange_call`, equal to ORANGE's 133 arm records.

### 5.6 Results of this run

Second pipeline run of the cohort (14 tumors, 8 with a matched normal,
8 called male by AMBER, 5 of them with a normal); report of 2026-12-12
(Prism 77ded0e), with the rule of 3.7:

- `events_hc`: 2,616 rows (AMP 1,046, DEL 1,570), 0 to 793 per
  tumor; `purple_qc_rule` `met` 2,097, `not applied` 519; 12
  `male_sex_chromosome` rows. 2,339 of the rows are from the 6 tumors
  without a matched normal, 1,886 of them from the 3 cell lines.
- `genes`: 2,345 genes. `total_count` 2 or more: 261 genes; 3 or more:
  7; the highest is 4. `amp_count` 1 or more: 913 genes (2 or more:
  130; highest 3); `del_count` 1 or more: 1,466 (2 or more: 98; highest
  4). 34 genes have an AMP in one tumor and a DEL in another.
- 97,429 rows in `all_events`, 2,465 to 12,496 per tumor: AMP 6,121
  (2,924 of them `amp_candidate`), PARTIAL_AMP 818 (507), DEL 6,200,
  HET_DEL 32,613, LOH 51,677. Left out: 658 rows of PAR genes (3.6),
  then 9,134 chrX and chrY rows of the tumors without a normal (3.7).
- `purple_qc_rule`: `not met` 37,384, in the 7 tumors with
  WARN_DELETED_GENES or WARN_HIGH_COPY_NUMBER_NOISE (4 of them with
  the latter); `met` 30,761; `not applied` 29,284.
- `male_sex_chromosome`: 11,453 rows (LOH 11,148, AMP 250, DEL 42,
  PARTIAL_AMP 13), all from the 5 male tumors with a normal.
- Panel genes: 1,310 rows; 828 in PURPLE's catalog (942 before the PAR
  genes and the chrX and chrY rows of tumors without a normal were
  left out); 77 in the ORANGE report.
- Without the `male_sex_chromosome` rows and the `not met` rows:
  52,266 rows (AMP 3,982, PARTIAL_AMP 443, DEL 3,597, HET_DEL 16,877,
  LOH 27,367).
- Genes in `all_events`: 33,540; 19,281 of the 39,500 genes of
  `cnv.gene.tsv` are protein_coding.
- `arms`: 572 arms, 133 with an ORANGE call; 18 chrX and chrY arms of
  the tumors without a normal left out.

### 5.7 Reading it

- One amplified or deleted stretch gives a row for every gene in it,
  so neighboring genes share their counts in `genes`, and a gene with
  a high count is not by itself a candidate gene (`SV_CNV_ISSUES.md`
  1.4, 1.5). In `all_events` HET_DEL and LOH are most of the rows; one
  lost arm gives a row for every gene on it.
- PURPLE does not make the `not met` records itself, by its QC rule;
  they are 38% of the rows of `all_events` and all in 7 tumors.
- In male tumors, chrX and chrY LOH is expected for every gene; filter
  `all_events` on `male_sex_chromosome`.
- 6 of the 14 tumors have no matched normal, 3 of them cell lines;
  their copy number fit has no normal to lean on (`SV_CNV_ISSUES.md`
  1.7). They give 89% of the rows of `events_hc`; `with_normal`
  shows how many of a gene's tumors have a normal. Their chrX and chrY
  rows are left out (3.7).
- `min_copy_number` is as PURPLE wrote it and can be negative.
- What the report still leaves open: `SV_CNV_ISSUES.md` section 1.
