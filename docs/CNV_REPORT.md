# Copy number reports

This document covers the copy number (CNV) results Prism makes after
oncoanalyser. For now that is the ORANGE CNV report,
`scripts/orangeCnvReport.R`, which collects ORANGE's copy number records
of every sample and checks them against the PURPLE files. A cohort CNV
event list and report (`prism_cnv_events`, `prism_cnv_report`) is
planned and will be described here.

Every statement about a Hartwig tool below was checked in its source
code at the tag the run used (PURPLE `purple-v4.4`, ORANGE
`orange-v5.0.1`, hmftools repository) and against this run's files.
Numbers are from the second pipeline run of the cohort (report of
2026-12-05; 14 samples, 8 with a matched normal), except where a
passage says it is from the first run (2026-11-25; 9 with a matched
normal); those were measured by hand and not redone.

Contents:

1. The copy number files
2. How PURPLE calls copy number drivers
3. The ORANGE CNV report (`scripts/orangeCnvReport.R`)
4. Traps in the PURPLE and ORANGE output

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
| `purple/<T>.purple.cnv.somatic.tsv` | 14 | 145 to 7,578 | the somatic copy number call: segments that tile every chromosome with no gap or overlap; total, minor and major allele copy number, BAF, what starts and ends each segment (an SV type, centromere, telomere or NONE), method |
| `purple/<T>.purple.cnv.gene.tsv` | 14 | 39,073 or 39,501 (428 chrY genes in the samples called male) | one row per gene: minimum and maximum copy number, minor allele copy number, the segments at the minimum |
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
| cohort report `gene_cn`, `arm_cn` (`cohortReport.R`) | Prism's own thresholds on `cnv.gene.tsv` and `chromosome_arm.tsv` |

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
does for SVs (`SV_REPORT.md` section 13). There is no Prism CNV event
table yet, so records are linked to PURPLE's rows, not to Prism events.
Records of genes in PAR1 and PAR2 are left out (3.6).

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
  for AMP, PARTIAL otherwise (4.3).
- Germline: chromosome, band, statuses, exons and `geneRange` from the
  first REPORTED `germline_amp_del.tsv` row of the gene (file order);
  `minCopyNumber` the lowest tumor copy number of those rows;
  `germlineMinCopyNumber` the lowest germline copy number;
  `maxCopyNumber` the first row's tumor copy number, raised to the
  `cnv.gene.tsv` maximum if any row is partial and to the highest tumor
  copy number if there are several rows.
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
sample in `DB_DIR/samples.tsv` and the PURPLE files
`driver.catalog.somatic.tsv`, `driver.catalog.germline.tsv`,
`cnv.gene.tsv`, `germline_amp_del.tsv`, `chromosome_arm.tsv`,
`purity.tsv` and `purple.qc` of every sample, and the driver gene panel
PURPLE used. It finds the panel from PURPLE's task scripts
(`OUT_DIR/logs/<group>/purple.<group>.command.sh`, argument
`-driver_gene_panel`, and `.command.run`, the link that staged the
file), so a panel replaced with oncoanalyser's `driver_gene_panel`
parameter is found too. It writes `CNV_DIR/orange_cnv_report.xlsx`. Of the Prism outputs it needs only
`samples.tsv` (from `postOA.sh`). It takes a few seconds. It needs the R packages `tidyverse`, `fs`,
`jsonlite` and `openxlsx`. The workbook has an explicit window size,
Arial font, a frozen header row on every sheet and filters on the data
sheets.

### 3.3 The workbook

| Sheet | One row is | Rows (this run) |
|---|---|---|
| `somatic_gains_dels` | an ORANGE somatic gain or deletion (gene, transcript, type) | 85 |
| `germline_gains_dels` | an ORANGE germline gain or deletion (gene) | 36 |
| `driver_gene_panel` | a gene of the driver gene panel the run used (`DriverGenePanel.38.tsv`, as written, plus column `par_gene`, 3.6) | 514 |
| `arm_gains_losses` | an arm ORANGE calls GAIN or LOSS | 140 |
| `samples` | a sample: purity, ploidy, both sex calls, PURPLE QC status, record counts | 14 |
| `about` | a record type or rule, with its definition and count | 13 |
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
  rows the number of rows and, of the first, the region, depth windows,
  detection method, cohort frequency and filter.
- `arm_gains_losses`: the arm's mean (the value ORANGE tests), minimum
  and maximum copy number, and the expected ploidy.

### 3.4 Checks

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
- one of the three JSON lists is empty in every sample (not handled);
- a somatic record has `germlineAmpDelFields` set;
- a selected catalog row has no `cnv.gene.tsv` row or (germline) no
  REPORTED `germline_amp_del.tsv` row, so that ORANGE would drop it;
- the somatic or germline records are not exactly the selected catalog
  rows (sample, gene, transcript and type, none missing on either side);
- any ORANGE value differs from the value the rules in 3.1 give from
  the PURPLE files (each field is tested; numbers to 1e-6);
- the arm records are not exactly the arms the rule in 3.1 selects from
  `chromosome_arm.tsv`, `purity.tsv` ploidy and `gender`, or their
  values differ;
- a REPORTED `germline_amp_del.tsv` row has a filter other than PASS;
- PURPLE's task scripts do not name one panel file, the groups used
  different panels, the panel lists a gene twice, or a gene of the two
  gain/deletion sheets is not in it;
- no gene of `cnv.gene.tsv` is in PAR1 or PAR2, or a PAR gene name is
  also used outside chrX and chrY (3.6);
- a column has no glossary entry, or an entry matches no column.

These checks test, on every run, the reading of the ORANGE code in 3.1.
They were tested on 2026-11-25 (again after the panel sheet was added)
by changing one value in a copy of the
JSON files (a somatic copy number, a germline status, an arm copy
number and interpretation, a removed somatic and a removed arm record, a
null germline list): the run stopped on each, and ran through on the
unchanged copy.

### 3.5 Results of this run

2026-12-05, second pipeline run of the cohort (14 samples, 8 with a
matched normal):

- Left out as PAR genes (3.6): 6 somatic records, the CRLF2 records of
  6 samples (AMP in 5 samples PURPLE calls male, PARTIAL_AMP in 1
  sample it calls female); no germline record.
- 85 somatic records kept, in 9 of the 14 samples: AMP 23, PARTIAL_AMP
  12, DEL 40, LOH 10, HET_DEL 0. 9 are on chrX; 2 are on a
  non-canonical transcript. 15 AMP or PARTIAL_AMP records and the 10
  LOH records have driver likelihood 0 (interpretation LOW). 29 of the
  40 DEL records have the whole gene below 0.5 copies but `geneRange`
  PARTIAL (4.3). 18 records have a negative minimum copy number in
  `cnv.gene.tsv`, shown as 0 by ORANGE. No kept AMP record has an LOH
  row in the catalog; the CRLF2 AMP records, which do (4.1), are left
  out.
- 36 germline records in 5 of the 8 samples with a normal, 23 genes.
  All 36 are germline amplifications (germline and tumor status
  AMPLIFICATION, germline copy number 2.60 to 3.08) typed
  GERMLINE_DELETION (4.2). Tumor copy number of the gene: -0.89 to
  5.35.
- 140 arm records in all 14 samples: 78 GAIN (49 HIGH), 62 LOSS (25
  HIGH); 23 on chrX or chrY. For 15 of them the reported median would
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
  genes); `svCnvReport.R` reads it to leave their copy number counts
  empty.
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

The cohort report applies the same rule with the same regions
(`cohortReport.R`, `PAR_REGIONS`). The ORANGE PDF reports of the
pipeline still show the records.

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
comes from the manifest.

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
