# Prism post-pipeline methods

This file records what Prism does after the oncoanalyser pipeline has
finished. Each post-pipeline step has its own section, added when the
step is built. The definitions are taken from the code at the time of
writing, not from READMEs or summaries, so that a client or the methods
section of a paper can rely on them. When the code changes, change the
section with it.

What the pipeline itself does (oncoanalyser 3.0.0 and the Hartwig
tools) is in `ACTUAL_METHODS.md`. This file starts where that one ends:
the input of every step here is the finished `out/` folder.

## Project rule

Post-pipeline steps do not infer biology. They preserve what the tools
wrote:

- no record is removed from the cohort tables and the SV table
  (`postOA.sh`);
- every value a tool wrote can be recovered from the output exactly
  (the SV table reshapes some fields for analysis, section 1.2; the
  check in section 1.4 rebuilds every source value from it);
- anything added is a documented extra column;
- a confidence tier, if one is ever added, is a column, never a filter;
- an error stops the run; nothing fails silently.

Reports select only by documented, dated user decisions, and each
report states what it selects. The SV report (section 2) has a
confidence column and user-decided selections in its summary sheets
only (section 2: the fusions of `hc_fusions`, same-gene LINX fusions left
out of the gene fusion counts, protein-coding genes, and genes in fewer
than 2 tumors left out of the gene sheets); its events sheet keeps every PASS event with every value it
shows. The Prism CNV report (section 5) likewise selects in its first
two sheets only (user decisions of 2026-12-05: AMP above the threshold
and DEL, of protein-coding genes, that PURPLE's QC rule keeps); its
`all_events` sheet keeps every record, except the copy number records
left out below. The Prism SNV report (section 7) keeps only PASS somatic variants with
a protein-changing canonical effect in protein-coding genes (user
decisions of 2026-12-07) and has no sheet of all records; the PURPLE
somatic VCF holds the rest.

**Exception: records known to be unreliable.** Sometimes a tool's
output is wrong for a whole class of records, and the error cannot be
undone after the pipeline. Kept in a report, such records read as
calls, and a reader cannot tell them from real events. PURPLE's PAR
copy number is the example: only after a long check was it found to
be likely false in many tumors. A report may then leave out the class,
under all of these conditions:

- the cause is checked in the tool's source at the tag the run used
  and in the run's files, or, for an input the run cannot verify,
  shown from the run's files;
- the user has made a dated decision;
- the class is defined by a fixed rule (a region, a sample property),
  not record by record;
- the rule is applied after every check against the tool's files;
- each report states the rule and the number of records left out;
- the records stay in the tool's files, and in the SV table where it
  holds them;
- the case is checked again after a tool upgrade.

Two cases, both copy number only:

1. PAR1 and PAR2 (user decision of 2026-12-05). PURPLE 4.4 gives all
   of chrX one germline copy in a male, the PAR included, where there
   are two (`SV_CNV_ISSUES.md` 1.2). The ORANGE CNV report (section 4)
   and the Prism CNV report (section 5) leave out the copy number
   records of genes in PAR1 and PAR2, in every tumor. A tool error.
2. chrX and chrY of tumors without a matched normal (user decision of
   2026-12-11). Both sex calls of such a tumor come from the tumor
   alone, and the chrX and chrY calls depend on the sex, so a wrong
   sex call cannot be told apart from a real event. Both CNV reports
   leave out these records (sections 4 and 5). An input the run cannot
   verify, not a tool error.

SV events and small variants are kept in every report (no PAR or
chrX/chrY rule). The Prism CNV report has no germline copy number
(user decision of 2026-12-05).

## Software

| Software | Version | Source of the version |
|---|---|---|
| nf-core/oncoanalyser | 3.0.0 (`v3.0.0-g7c74c87`), Nextflow 25.10.4 | `out/pipeline_info/nf_core_oncoanalyser_software_mqc_versions.yml` |
| ESVEE | 2.0.1 | same file |
| SAGE | 5.0.2 | same file |
| PAVE | 1.9 | same file |
| PURPLE | 4.4 | same file |
| LINX | 2.3.1 | same file; also `samples.tsv` column `linx_version` |
| ORANGE | 5.0.1 | same file |
| R | 4.5.1 | `Rscript` on the `PATH` of the job |
| Bioconductor | 3.22: GenomicRanges 1.62.1, IRanges 2.44.0, S4Vectors 0.48.1 | same |
| CRAN | tidyverse 2.0.0 (dplyr 1.2.1, readr 2.2.0, tidyr 1.3.2, stringr 1.6.0, purrr 1.2.2), fs 2.1.0, nanoparquet 0.5.2, openxlsx 4.2.9 (`svReport.R`, `orangeSvReport.R`, `orangeCnvReport.R`, `prismCnvReport.R`, `orangeSnvReport.R`, `prismSnvReport.R`), jsonlite 2.0.0 (`orangeSvReport.R`, `orangeCnvReport.R`, `orangeSnvReport.R`) | same |
| Python | 3.10.14, pyarrow 25.0.1 | `python3` on the `PATH` of the job |
| bcftools | 1.20 | `/admin/software/bcftools/bcftools-1.20/bin/bcftools` (`BCFTOOLS` in `popSvSites.sh` and `spotCheckSvCohort.R`); first line of the `popSvSites.sh` log |

The R and pyarrow versions were read on 2026-11-22, openxlsx on
2026-11-23, from the `Rscript` and `python3` on the `PATH` of the jobs.
`postOA.sh` does not log them.
To record them for a run, use the same environment as the job and run
(a few seconds):

```
Rscript --vanilla -e "cat(R.version.string, '\n'); for (p in c('BiocVersion', 'GenomicRanges', 'IRanges', 'S4Vectors', 'tidyverse', 'dplyr', 'readr', 'tidyr', 'stringr', 'purrr', 'fs', 'nanoparquet', 'openxlsx', 'jsonlite')) cat(p, as.character(packageVersion(p)), '\n')"
python3 -c "import sys, pyarrow; print(sys.version.split()[0], 'pyarrow', pyarrow.__version__)"
```

The Prism version of a run is the `PRISM=` line at the top of its log
(`git describe --always --dirty` of the Prism folder).

## 1. postOA.sh: cohort tables

```
./Prism/scripts/fetchTracks.sh [TRACK_DIR]           # once per cluster, login node
sbatch ./Prism/scripts/popSvSites.sh [TRACK_DIR]     # once per cluster, after fetchTracks.sh
sbatch ./Prism/postOA.sh [-t TRACK_DIR] [-m MANIFEST] [OUT_DIR]
```

Two inputs of step 2 are made once per cluster, before `postOA.sh`:

- `scripts/fetchTracks.sh` downloads the region tracks and the
  population SV call sets into `TRACK_DIR` (see Coordinates and region
  tracks, and Population SV call sets);
- `scripts/popSvSites.sh` reduces the population SV VCFs to one site
  table per source (see Population SV call sets).

Section 1.5 is a spot check of the computed columns, run by hand after
a build; `postOA.sh` does not run it.

`postOA.sh` is the whole post-processing of a run in one job. It runs
`qcCohort.sh` and `cohortReport.sh` (`-m MANIFEST`), then four table
steps, all writing to `res/prism/db/` in the folder that holds
`OUT_DIR`, then the reports (sections 2 to 7):

1. `scripts/postOA.R`: the stacked LINX tables (section 1.1);
2. `scripts/svCohort.R`: the SV event table as text, with its column
   dictionary (section 1.2);
3. `scripts/tsvToParquet.py`: the typed Parquet copy of that table
   (section 1.3);
4. `docs/scripts/checkSvCohort.R`: rebuilds every source value from the
   table and checks the Parquet copy (section 1.4).

A step runs only if the steps it needs succeeded: everything after
`qcCohort.sh` and `cohortReport.sh` needs step 1; steps 3, 4 and
`svReport.R` need step 2; step 4 also needs step 3; `orangeSvReport.R`
needs `svReport.R`. No step reads a BAM. A failed step (non-zero exit
status) does not stop the others. The log `postOA.<jobid>.out` ends with
one line per step (OK, FAILED or SKIPPED); the job exits 1 if any step
is not OK. After the status lines the last 10 lines of the output of
each failed step are printed again, so the errors are at the end of the
log. The log is moved to `OUT_DIR/logs/other/` only if every step is
OK; a failed job leaves it in the project folder. A rerun replaces
every file it writes.

`cohortReport.sh` stops, and writes no report, if a sample has no Virus
Interpreter file (user decision 2026-12-31); the pipeline writes that
file for every tumor, also when it finds no virus.
`res/prism/cohort/cohort_report.FIX.txt` names the groups and gives the
steps.

The status line of a step also gives the number of unexpected warning
lines in its output, if there are any, for example
`qcCohort         OK (2 unexpected warnings)`. Warnings change neither
the status of the step nor the exit code of the job. A line counts if
it holds the log level `WARN`, htslib's `[W::`, `Warning` or `warning:`
(R, Python, bash), or `There were N warnings`; lines are counted, so
one R message can give one line for several warnings or two lines for
one. Not counted: htslib's `The index file is older than the data file`
(user decision 2026-12-30; it stays in the log).

`qcCohort.sh` leaves the warnings for features known to be missing from
Hartwig's cohort percentiles file (QSEE 1.0, HMF resources
`38_v3.0.0--8`) out of its output and prints their number, counted per
sample, in one line per set. The full QSEE output is in
`OUT_DIR/logs/other/qsee_multisample.<set>.log`. The known features are:

| Feature type | Tumor | Normal |
|---|---|---|
| `MISSED_VARIANT_LIKELIHOOD` | AIP, GREM1, MAPK1, MBD4, RHBDF2, XRCC2 | AIP, CTNNA1, EGFR, GREM1, KRAS, MBD4, RHBDF2 |
| `GC_BIAS` | GC buckets 61 to 67 | GC buckets 61 to 67 |
| `DUPLICATE_FREQ` | any read count | any read count |

These features have no Hartwig reference range; the sample's own values
are in the QSEE data table. A warning for any other feature is printed
in full.

Before the first step, `postOA.sh` stops if `OUT_DIR` does not exist,
if `MANIFEST` is given and does not exist, if `TRACK_DIR/tracks.tsv`
does not exist, if `OUT_DIR/pipeline_info/` has no `params_*.json`, if
the Hartwig resource folder named there (`ref_data_hmf_data_path` of
the last file in name order) does not exist, if the Prism folder cannot
be found, if `Rscript` is not on the `PATH`, if the R package
`nanoparquet` is not installed, or if `python3` cannot import `pyarrow`.

### 1.1 Step 1, `scripts/postOA.R`: stacked LINX tables

**Groups.** One row of `samples.tsv` per folder of `OUT_DIR` that holds
`purple/*.purple.purity.tsv`, in order of the folder name:

| Column | Definition |
|---|---|
| `group_id` | the folder name |
| `sample_id` | the tumor: the purity file name without `.purple.purity.tsv` (the first file if there are several) |
| `normal_id` | the other sample folders in `bamtools/`, joined with `;`; empty if there is none |
| `run_mode` | `runMode` of the purity file: `TUMOR_GERMLINE` (matched normal) or `TUMOR` (tumor-only) |
| `linx_version` | the `version=` line of `linx/somatic_annotations/linx.version` |

The script warns (it does not stop) when `run_mode` and `normal_id`
disagree. The steps define a matched group differently: step 1 by
`run_mode` `TUMOR_GERMLINE` (which groups get germline tables), step 2
by a `normal_id` that is not empty. In the second run of the cohort
they agree for all 14 groups (8 matched, 6 tumor-only).

**Tables.** For each LINX table, the per-sample files of all groups are
stacked into `data/linx_<mode>_<table>.tsv.gz`:

- somatic, every group: `svs`, `clusters`, `links`, `breakend`,
  `fusion`, `drivers`, `driver_catalog`, from
  `linx/somatic_annotations/<sample_id>.linx.<table>.tsv`;
- germline, matched groups (`run_mode` `TUMOR_GERMLINE`): `svs`,
  `breakend`, `disruption`,
  `clusters`, `links`, `driver_catalog`, from
  `linx/germline_annotations/<sample_id>.linx.germline.<table>.tsv`.

The `driver_catalog` table is read from
`<sample_id>.linx.driver.catalog.tsv` (germline:
`<sample_id>.linx.germline.driver.catalog.tsv`); only its output name
uses `_`.

In a cohort without a matched group the germline tables have no input
file and are not written (user decision 2026-12-30). `manifest.tsv`
keeps their six rows, with 0 groups, `rows` empty (there is no table
to count, so not 0) and a description that starts with "Not written: no group has a matched normal.", and
`rows_per_sample.tsv` keeps their six columns, empty.

The output header is `group_id`, `sample_id` and the header of the
files. Each data line is `group_id`, `sample_id` and the line as LINX
wrote it: the lines are not parsed, so no value is changed, reformatted
or quoted. LINX's `neoepitope` and `vis_*` files are not stacked. What
one row of each table is, and how the tables link, is in
`LINX_tables.md` and `ACTUAL_METHODS.md` section 4.

**Stops.** No group with a purity file; any LINX file missing (all
missing files are listed); a file with no header line; a header that
differs from the first file of the table; a line with a different
number of tab-separated fields than its header.

**Other files.** `samples.tsv`; `rows_per_sample.tsv` (the rows each
group adds to each table; empty where the table does not apply);
`manifest.tsv` (one row per file: tool, mode, number of groups and
rows, source path, description).

### 1.2 Step 2, `scripts/svCohort.R`: the SV event table

The SV event table is the core analysis table of the project. Output:
`res/prism/db/sv_cohort_filtered.tsv.gz` (text) and its column
dictionary `sv_cohort_filtered.columns.tsv`. Step 3 writes the same
table as `sv_cohort_filtered.parquet`, typed; that is the file to
analyze (section 1.3).

**The name.** "filtered" refers to the input, not to anything Prism
does. The input is PURPLE's somatic SV file `purple.sv.vcf.gz`, which
holds the calls ESVEE kept after its own filtering (FILTER `PASS` and
`PON`), plus PURPLE's inferred breakends (`INFERRED`); see
`ACTUAL_METHODS.md` section 3. Prism removes nothing: every record of
that file is in the table, whatever its FILTER value.

#### Inputs

| Input | Path |
|---|---|
| groups | `res/prism/db/samples.tsv` (step 1) |
| events | `out/<group_id>/purple/<sample_id>.purple.sv.vcf.gz` |
| ESVEE breakend table | `out/<group_id>/esvee/<sample_id>.esvee.breakend.tsv` |
| LINX tables | `res/prism/db/data/linx_somatic_{svs,clusters,links,breakend,fusion,drivers}.tsv.gz` (step 1) |
| cross-sample sets | `purple.sv.vcf.gz`, `purple.sv.germline.vcf.gz`, `esvee/<sample_id>.esvee.unfiltered.vcf.gz` of every group |
| region tracks | `TRACK_DIR/tracks.tsv` and the files it lists |
| Hartwig regions | `<hmf>/dna/sv/sv_prep_blacklist.38.bed`, `<hmf>/common/unmap_regions.38.tsv` |
| driver gene panel | `<hmf>/common/DriverGenePanel.38.tsv` (the panel LINX reads; columns `gene`, `likelihoodType`) |
| population SV sites | `TRACK_DIR/<source>/sites.tsv.gz` for `gnomad_sv`, `kgp_sv`, `dbvar_nstd166`, `dbvar_nstd200` (`scripts/popSvSites.sh`; see Population SV call sets) |

Every file is read as text (`col_character`, no quote handling, no
value turned into NA), so values reach the table exactly as written.
The one exception is the VCF missing value `.`: in QUAL, FILTER, INFO
and FORMAT it is stored as an empty cell. The population sites are
Prism's own intermediate files: their numbers are read as numbers, `.`
as missing.

#### Events (rows)

1. Each record of `purple.sv.vcf.gz` is one breakend. Its orientation
   is derived from ALT: 1 if ALT starts with a base (`A`, `C`, `G`,
   `T`, `N` or another IUPAC code, either case), else -1. This is the
   convention of ESVEE and LINX; the ESVEE check below confirms it for
   every record except FILTER `INFERRED`. The script stops on an ALT that
   is not one of the breakend forms `N[chr:pos[`, `N]chr:pos]`,
   `]chr:pos]N`, `[chr:pos[N`, `N.` and `.N`, where N is one or more
   bases (on a symbolic allele, for example), and names the group, the
   record ID and the file. This holds for the cross-sample sets too.
2. Two records form one event when each one's INFO `MATEID` is the
   other's ID. A `MATEID` that is not reciprocal stops the script. A
   record whose `MATEID` names an ID that is not in the file gets no
   mate here, but its `MATEID` then fails rule 1 of Unpacking (it
   differs from the empty `end_id`), so the script stops.
3. The start of a two-breakend event is the record that comes first in
   the VCF; the other is the end.
4. A record without a mate (a single breakend, or a breakend PURPLE
   inferred from copy number, FILTER `INFERRED`) is a one-breakend
   event: it is the start, and every `end_*` column is empty, except
   `end_linx_bnd_*` and `end_gene_role` where LINX wrote end rows for
   it (see Joins).
5. The script stops unless 2 x (two-breakend events) + (one-breakend
   events) = the number of records, so every record is in exactly one
   row.

Events are listed group by group (order of `samples.tsv`), and within a
group in VCF order of their start record.

#### Layout

Column order:

1. the lead block (user decision, table below): the event, the genes
   LINX attaches to each breakend (genes containing it or starting up
   to 100 kb after it; `SV_REPORT.md` section 5) with their role and
   LINX's annotation, fusions, cluster drivers and category, copy
   number and support;
2. the other key columns (table further below);
3. event-level columns: fields with the same value on both breakends,
   stored once, without a `start_`/`end_` prefix (see Unpacking, rule
   5);
4. every `start_*` column, then every `end_*` column (the same set of
   columns for each breakend, except `end_info_PURPLE_AF`, whose start
   counterpart is in the lead block);
5. the per-event LINX columns (`linx_*`);
6. the `xs_pair_*` columns, then the per-event population SV columns.

A column appears once: the lead block and key columns are left out of
the groups after them.

Lead block, in this order (53 columns):

| # | Columns |
|---|---|
| 1-5 | `group_id`, `sample_id`, `event_key`, `run_mode`, `filter` |
| 6-7 | `linx_type` (empty for PON events, which LINX does not analyze), `info_SVTYPE` (every event; BND for INFERRED, which LINX types INF) |
| 8-14 | `start_chrom`, `start_pos`, `start_orient`, `end_chrom`, `end_pos`, `end_orient`, `length` |
| 15-18 | `start_info_CIPOS_lower`, `_upper`, `end_info_CIPOS_lower`, `_upper` |
| 19-28 | `start_linx_bnd_gene`, `start_gene_role`, `start_linx_bnd_` `canonical`, `regionType`, `codingType`, `disruptive`, `exonUp`, `exonDown`, `undisruptedCopyNumber`, `reportedStatus` |
| 29-38 | the same 10 for `end_` |
| 39-43 | `fusion_gene_5p`, `fusion_gene_3p`, `linx_fusion_phased`, `linx_fusion_reported`, `linx_fusion_reportedType` |
| 44-48 | `linx_cluster_driver_gene`, `linx_cluster_driver_eventType`, `linx_cluster_category`, `linx_cluster_resolvedType`, `linx_cluster_clusterCount` |
| 49-53 | `start_info_PURPLE_CN_CHANGE`, `end_info_PURPLE_CN_CHANGE`, `info_PURPLE_JCN`, `start_info_PURPLE_AF`, `tumor_VF` |

The other `start_linx_bnd_*`, `end_linx_bnd_*` and `linx_fusion_*`
list columns stay in their groups; their elements line up by position
with the lists in the lead block.

Within a breakend, the `info_*`, `tumor_*` and `normal_*` columns are
each in the order of the VCF header, whichever records or groups use a
key, and a split pair takes the place of its field. The `esvee_bnd_*`
columns are in the order of `breakend.tsv`. The order is the same for
every cohort (it must equal the reference copy, see Column dictionary),
but can change with a new column or tool version. Select columns by
name.

Key columns (`group_id`, `sample_id`, `run_mode`, `event_key` and
`length` are in the lead block; the rest follow it in this order:
`normal_id`, `n_breakends`, `in_linx`, `linx_start_is_vcf_start`,
`same_chrom`, `start_coords`, `end_coords`, `start_id`, `end_id`):

| Column | Definition |
|---|---|
| `group_id`, `sample_id`, `normal_id`, `run_mode` | from `samples.tsv` |
| `event_key` | `sample_id:start_id` |
| `n_breakends` | 2 for a two-breakend event, 1 otherwise |
| `in_linx` | TRUE if LINX `svs.tsv` has a row for the event (see Joins) |
| `linx_start_is_vcf_start` | `linx_coordsStart` = `start_coords`; empty if not in LINX |
| `same_chrom` | both breakends on one chromosome; empty for one-breakend events |
| `length` | \|end POS - start POS\| when `same_chrom` is TRUE; else empty |
| `start_coords`, `end_coords` | `chromosome:position:orientation` |
| `start_id`, `end_id` | VCF IDs of the start and end records |

Per breakend (`start_` or `end_` in front):

| Columns | Source |
|---|---|
| `chrom`, `pos`, `ref`, `alt` | the VCF fields |
| `orient` | derived from ALT (above) |
| `vcf_order` | record number in the VCF |
| `info_<KEY>` | one column per INFO key of the reference dictionary (unless the key is event-level or a dropped repeat; see Column dictionary); the value after `=`, or `true` for a flag; empty where the record has no such key |
| `tumor_<KEY>`, `normal_<KEY>` | one column per FORMAT key, for the tumor sample (column `sample_id`) and the normal (the other sample column, if any); empty where the record has no value for the key or the group has no normal |
| `esvee_bnd_<column>` | the columns of ESVEE's `breakend.tsv` that no VCF field repeats (see Joins and Unpacking) |
| `linx_bnd_<column>`, `linx_bnd_n` | LINX `breakend.tsv` rows at this breakend (every column but `svId`, including LINX's `coords`), one list element per row (see Joins and Lists) |
| `gene_role` | one element per element of `linx_bnd_gene`, same order: the gene's `likelihoodType` (ONCO or TSG) in the driver gene panel; empty element for a gene not on the panel (see Joins) |
| `region_*` | region tracks (see Region tracks) |
| `xs_*`, `own_germline_*` | the same breakend in other files (see Cross-sample columns) |
| `<source>_w100_n`, `<source>_w100_max_af` | sites of a population SV call set with a breakpoint within 100 bases (see Population SV call sets) |

Per event: `linx_<column>` (LINX `svs.tsv`), `linx_cluster_<column>`
(`clusters.tsv`), `linx_fusion_*`, `fusion_gene_5p`,
`fusion_gene_3p`, `linx_link_*`, `linx_cluster_driver_*` (lists),
`xs_pair_*`, and the population SV call set matches of the event,
`<source>_bp100_*` (by both breakpoints) and `<source>_ro50_*` (by
reciprocal overlap) (see Population SV call sets). `<source>` is
`gnomad_sv`, `kgp_sv`, `dbvar_nstd166` or `dbvar_nstd200`.
`gene_role` and `fusion_gene_*` do not carry the
`linx_bnd_` or `linx_fusion_` prefix, which is kept for columns of the
LINX files (`checkSvCohort.R` rebuilds the LINX rows from them).

In the TSV, logical columns Prism adds are written `TRUE` or `FALSE`;
values copied from a tool keep the tool's spelling (LINX writes
`true`/`false`). In the Parquet copy both are boolean.

#### Joins

- **VCF to ESVEE.** VCF ID = ESVEE `Id`. Only ESVEE rows whose `Id` is
  in the PURPLE file are used. For every record except FILTER
  `INFERRED`, the ESVEE row must exist and have the same chromosome,
  position and orientation as the VCF record; otherwise the script
  stops. Inferred breakends are PURPLE's and have no ESVEE row; their
  `esvee_bnd_*` cells are empty. Most ESVEE columns repeat a VCF field
  and are dropped after a check (Unpacking, rule 1).
- **Event to LINX `svs.tsv`.** `vcfIdStart` = `start_id`, within the
  same `group_id` and `sample_id`. For each match, `vcfIdEnd` must be
  `end_id` (empty for a one-breakend event) or equal `start_id`; LINX
  repeats the start ID in `vcfIdEnd` for some SVs whose two breakends
  share a position (`ACTUAL_METHODS.md` section 4). Every LINX `svs`
  row must match an event. LINX analyzes only FILTER `PASS` and
  `INFERRED`, so PON events have `in_linx` FALSE and empty LINX
  columns.
- **LINX start and end.** For some SVs whose two breakends share a
  position, LINX's start breakend is the VCF end
  (`linx_start_is_vcf_start` FALSE; LINX's `coordsStart`, `vcfIdStart`
  and other start columns are kept as LINX wrote them). If LINX's start
  differs from the VCF start for an SV whose breakends are at different
  positions, the script stops.
- **Clusters.** `linx_clusterId` = `clusters.clusterId`.
- **LINX `breakend.tsv`.** A breakend row (one per transcript) goes to
  the event with the same `svId`, and to one of its two ends by LINX's
  `isStart`. A row with `isStart` `true` goes to the start
  (`start_linx_bnd_*`) and a row with `false` to the end
  (`end_linx_bnd_*`), except when `linx_start_is_vcf_start` is FALSE,
  where the two are swapped. LINX's `coords` of each row is kept
  (`start_linx_bnd_coords`, `end_linx_bnd_coords`). Rows are not placed
  by coordinates, for two reasons. An SV can have both breakends at the
  same chromosome, position and orientation, so a match by coordinates
  would place its rows on both ends. And for some single breakends
  LINX writes `isStart` `false` rows at a second location that is not a
  VCF record (empty `vcfId`). Those rows fill `end_linx_bnd_*` of a
  one-breakend event whose `end_*` VCF columns are empty. The script
  stops if a breakend row's `svId` matches no LINX event, if `isStart`
  is not `true` or `false`, or if the placed rows do not number exactly
  the rows of the table. So each row is placed exactly once.
- **Fusions.** Each fusion's `fivePrimeBreakendId` and
  `threePrimeBreakendId` are looked up in `breakend.id` to get the
  SV(s). A fusion is listed on the SV of its 5' breakend with
  `linx_fusion_side` = `5p` and on the SV of its 3' breakend with `3p`.
  When both breakends are on one SV, that SV lists the fusion twice
  (`5p`, `3p`). A fusion breakend ID without a `breakend.tsv` row
  stops the script.
- **Fusion genes.** `fusion_gene_5p` and `fusion_gene_3p` are the
  `breakend.tsv` `gene` of `fivePrimeBreakendId` and
  `threePrimeBreakendId`, one element per fusion in the order of the
  `linx_fusion_*` lists. They are not split from `linx_fusion_name`,
  because the name does not always hold the breakend genes. The script
  checks every fusion: the name must be `<5' gene>_<3' gene>`, or, for
  an enhancer partner on the 5' side, `@<region>_<3' gene>`; anything
  else stops it. LINX names enhancer partners by region (`@IGH`,
  `@IGK`, `@TRB`, `@BCL11B`; any `@` name is accepted) while the
  breakend's gene is another: in this
  cohort 29 of 2,158 fusions, all `ENHANCER_PROMISCUOUS`, e.g.
  `@BCL11B_LRP12` with 5' breakend gene RPL3P4, `@BCL11B_FOXD2` with
  LINC02914.
- **Gene roles.** Each `breakend.tsv` row's `gene` is looked up in the
  driver gene panel (`DriverGenePanel.38.tsv`; 514 genes: 207 ONCO, 307
  TSG). The roles are collapsed from the same rows in the same order as
  `{side}_linx_bnd_*`, so `{side}_gene_role` has as many elements as
  `{side}_linx_bnd_n` (checked on every row, then checked again element
  by element against the panel). The script stops if the panel is
  missing, lists a gene twice, or has a `likelihoodType` other than
  ONCO or TSG. The roles are Hartwig's pan-cancer calls, mostly from
  solid tumors; a gene's role can differ in other tumor types. The role
  says nothing about the effect of this event.
- **Links.** A link is listed on its `lowerSvId` and, if different, on
  its `upperSvId`.
- **Cluster drivers.** `drivers.tsv` rows are listed on every event of
  their cluster (`clusterId` = `linx_clusterId`). Rows with
  `clusterId` -1 (no cluster) are on no event.

#### Unpacking

The tools write some fields as packed values: two numbers in one VCF
field, the same value on both records of an SV, the same value in the
VCF and in ESVEE's table. For analysis, a cell holds one value, except
where the source holds a list of any length. Five rules, applied in
this order, reshape the table. Each rule checks its assumption on every
row first and stops the run, naming the column and an example value, if
a row breaks it. Section 1.4 undoes every rule and compares the result
with the source files.

**Rule 1, repeated columns are dropped.** A column is dropped only after
every value it holds is shown to equal the kept column (an empty value
in the dropped column is allowed, for example ESVEE for an `INFERRED`
record). Per breakend; "other" means the other breakend of the event.

| Dropped | Equal to | Note |
|---|---|---|
| `esvee_bnd_AssemblyId` | `info_ASMID` | |
| `esvee_bnd_Type` | `info_SVTYPE` | |
| `esvee_bnd_Chromosome`, `_Position`, `_Orientation` | `chrom`, `pos`, `orient` | |
| `info_BEOR` | `orient` | |
| `esvee_bnd_MateId`, `info_MATEID` | the other breakend's `id` | |
| `esvee_bnd_MateChr`, `_MatePos`, `_MateOrient` | the other breakend's `chrom`, `pos`, `orient` | |
| `esvee_bnd_ConfidenceInterval` | `info_CIPOS` | |
| `esvee_bnd_InexactOffset` | `info_IHOMPOS` | |
| `esvee_bnd_Homology` | `info_HOMSEQ` | |
| `esvee_bnd_Qual` | `qual` | |
| `esvee_bnd_SplitFragments`, `_DiscFragments` | `info_SF`, `info_DF` | |
| `esvee_bnd_SequenceLength` | `info_ASMLEN` | |
| `esvee_bnd_SegmentIndex`, `_SequenceIndex` | `info_ASMSEG`, `info_BEAPOS` | |
| `esvee_bnd_AlignedBases`, `_MapQual`, `_Score`, `_AdjAlignedBases` | `info_SEGALEN`, `info_SEGMAPQ`, `info_SEGSCO`, `info_SEGRL` | |
| `esvee_bnd_FacingBreakendIds` | `info_ASMLNKS` | ESVEE separates with `;`, the VCF with `,` |
| `esvee_bnd_AltAlignments` | `info_INSALN` | |
| `esvee_bnd_UniqueFragPos` | `info_UFP` | |
| `esvee_bnd_ThreePrimeRange` | `info_TPR` | ESVEE separates with `;`, the VCF with `,` |
| `esvee_bnd_StrandBias` | `tumor_SB`, then `normal_SB`, joined with `;` | ESVEE writes SB rounded to two decimals (`%.2f` in ESVEE's `BreakendWriter`); equal within 0.005 |
| `vcf_normal_sample` | `normal_id` | the VCF's second sample column is the normal of `samples.tsv` |

ESVEE `AvgFragmentLength` is not a repeat of INFO `AVGLEN` (the values
differ) and is kept.

ESVEE `AssemblyInfo` is not a repeat of INFO `ASMINFO` either, and both
are kept. Each lists the junctions of the breakend's assembly alignment
(`chromosome:position:orientation`, joined with `_`), but ESVEE writes
the first 10 into the VCF (`VcfWriter.addBreakend`,
`assemblyAlignment.info(10)`) and all of them into `breakend.tsv`
(`BreakendWriter.writeBreakends`, `assemblyAlignment.info()`;
`AssemblyAlignment.info(int limit)`), at `esvee-v2.0.1`. In its place
the rule checks, per breakend and on every row, that `info_ASMINFO` is
the first 10 entries of `esvee_bnd_AssemblyInfo` (an empty ESVEE value
is allowed). Before this check (Prism v1.1.0 and earlier) the column
was dropped as equal to `info_ASMINFO`, which stopped the run on an
assembly alignment with more than 10 junctions.

**Rule 2, PURPLE's per-breakend pairs become one value per breakend.**
PURPLE writes `PURPLE_AF`, `PURPLE_CN` and `PURPLE_CN_CHANGE` as two
values: [start, end] on the start record and [end, start] on the end
record (`SomaticSvCache` at `purple-v4.4`). The rule checks that, for
every two-breakend event, both records hold exactly two values and the
second value of each is the first value of the other (or both are
empty); for a one-breakend event, that the start holds at most one
value. It then keeps each record's first value, its own:
`start_info_PURPLE_AF` is the start's value, `end_info_PURPLE_AF` the
end's.

**Rule 3, fixed pairs are split into two columns.** Fields that always
hold exactly two values (checked on every row) become two columns,
named `<field>_<part>`:

| Field | Parts | Meaning |
|---|---|---|
| `info_CIPOS` | `lower`, `upper` | confidence interval around POS: lower and upper offset |
| `info_IHOMPOS` | `lower`, `upper` | inexact homology: lower and upper offset |
| `info_TPR` | `five_prime_span`, `three_prime_span` | spread (max - min) of the 5' and of the 3' positions of the unpaired reads at the breakend, -1 if there are none (ESVEE `Breakend.readOrientationRange`); spans in bases, not positions |
| `tumor_AD`, `normal_AD` | `ref`, `alt` | reads supporting the reference and the alt allele |

**Rule 4, lists that always hold one value become scalars.** These
fields are lists by definition but hold one value in every row; the
rule checks that no value contains the separator and keeps the column
as one value. A row with more than one value stops the run.

| Field | Separator |
|---|---|
| `filter` | `;` |
| `info_ASMID`, `info_ASMSEG`, `info_BEAOR`, `info_BEAPOS`, `info_SEGID` | `,` |
| `region_encode_blacklist_reason` | `\|` |

**Rule 5, fields equal on both breakends are event-level.** For each
field below, the rule checks that every two-breakend event has the same
value on both records (or both empty) and that no one-breakend event has
an end value. The field then becomes one column without a prefix,
holding the start's value. A field that no record has gives an empty
column (see Column dictionary).

`qual`, `filter`; INFO `SVTYPE`, `PURPLE_JCN`, `SVID`, `ASMID`,
`ASMINFO`, `ASMLEN`, `AVGLEN`, `SF`, `DF`, `VF`, `MLR`, `INSALN`,
`INSRMP`, `INSRMRC`, `INSRMRT`, `PON_COUNT`, `TINC_RECOVERED`; FORMAT
`GT`, `SF`, `DF`, `VF` of the tumor and the normal; ESVEE
`PhaseGroupId`, `PhaseSetId`, `Length`, `RefSplitFragments`,
`RefDiscFragments`, `SegmentCount`, `IncompleteFragments`,
`AvgFragmentLength`, `NonPrimaryFragments`, `AssemblyInfo`. (No record
of the 2-group test has `TINC_RECOVERED`; its table, built before
2026-12-30, has no `info_TINC_RECOVERED` column.)

#### Lists

A list column holds 1 to N values in each non-empty cell. In the
Parquet copy it is an array; in the TSV the elements are joined with
the column's separator (`list_sep` in the dictionary):

| Columns | Separator | Elements |
|---|---|---|
| `start_linx_bnd_*`, `end_linx_bnd_*`, `start_gene_role`, `end_gene_role` | `\|` | one per LINX `breakend.tsv` row placed on the breakend |
| `linx_fusion_*`, `fusion_gene_5p`, `fusion_gene_3p`, `linx_link_*`, `linx_cluster_driver_*` | `\|` | one per fusion, link or driver row of the event |
| `region_rmsk_name`, `_class`, `_family` | `\|` | distinct labels of the repeats at the position |
| `*_group_list_w50` | `\|` | distinct group IDs, sorted |
| `<source>_bp100_ids`, `<source>_ro50_ids` | `\|` | IDs of the matching population sites, each once; a set, the order carries no meaning |
| `info_*` with VCF Number other than 0 or 1 (for example `ASMLNKS`) | `,` | as written in the VCF |
| `linx_clusterReason`, `linx_lineTypeStart`, `linx_lineTypeEnd`, `linx_geneStart`, `linx_geneEnd` | `;` | as LINX wrote them in `svs.tsv` |

Lists built from source rows (the first two rows of the table):

- The columns of one source table are aligned by position: element k
  of every `start_linx_bnd_*` cell of a row comes from the same LINX
  breakend row, and the same holds for `end_linx_bnd_*`,
  `linx_fusion_*`, `linx_link_*` and `linx_cluster_driver_*`.
- Order: `breakend.tsv`, `drivers.tsv`: file order. Fusions: first the
  fusions where the SV is the 5' side, then those where it is the 3'
  side, each in file order. Links: first the links where the SV is
  `lowerSvId`, then those where it is `upperSvId`, each in file order.
- `<prefix>n` (`start_linx_bnd_n`, `end_linx_bnd_n`, `linx_fusion_n`,
  `linx_link_n`, `linx_cluster_driver_n`, the dictionary's
  `list_count_column`) holds the number of source rows, so every list
  of the family has exactly n elements. A fusion listed twice on one SV
  counts twice.
- An empty element is an empty source cell (null in Parquet). In the
  TSV an empty cell cannot be told from a list of one empty element;
  the count column decides.
- The script stops if any value to be joined contains `|`.

The RepeatMasker labels are sets, not aligned lists: the distinct
labels are taken in file order, separately in each column, so element k
of `region_rmsk_name` need not belong to element k of
`region_rmsk_class`.

The population site ID lists and the RepeatMasker labels are not
checked for `|` (the check above is in the LINX list code only). None
of the four site tables contains a `|` (checked on 2026-11-23); the
RepeatMasker file was not checked.

**Empty cells.** In the TSV an empty cell is a missing value; in the
Parquet copy it is null. A cell is empty when: the column is an
`end_*` column of a one-breakend event (except `end_linx_bnd_*` and
`end_gene_role` where LINX wrote end rows, see Joins); the record has
no such INFO or FORMAT key, or the VCF has `.`; the group is
tumor-only (`normal_*`, `own_germline_*`); the record
is `INFERRED` (`esvee_bnd_*`); the event is not in LINX
(`linx_*`); there is no source row for a list; there is no interval or
group to list; or a population rule does not apply to the
event (`<source>_bp100_*` for one-breakend events, `<source>_ro50_*`
for events other than DEL, DUP and INV) or no matching site has an AF
(`*_max_af`). A count is 0, not empty, where the rule applies and
nothing matches.

#### Types

The dictionary gives each column one type: `string`, `integer`,
`double`, `boolean`, or `list<string|integer|double|boolean>`. The
type is set as follows, in this order:

1. Prism's own columns have a fixed type (for example `pos`, `orient`,
   `length`, `n_breakends`: integer; `qual`: double; `in_linx`,
   `same_chrom`: boolean; IDs and coordinates: string).
2. LINX `svs.tsv` fields that hold `;`-joined items (above):
   `list<string>`.
3. List families (`linx_bnd_*`, `linx_fusion_*`, `linx_link_*`,
   `linx_cluster_driver_*`, with `{start,end}_gene_role` counted by
   `{start,end}_linx_bnd_n` and `fusion_gene_5p`/`_3p` by
   `linx_fusion_n`): the count column is integer; the element
   type of each list is declared in `LIST_ELEMENT_TYPE` in
   `svCohort.R`.
4. VCF fields follow the header's `Number` and `Type`: `Number=0` is
   boolean; `Number=1`, a split part, `PURPLE_AF`/`CN`/`CN_CHANGE` and
   the rule 4 fields are one value; any other `Number` is a list on `,`.
   `Type` maps Integer to integer, Float to double, String and
   Character to string, Flag to boolean. One override: ESVEE declares
   `SEGID` Integer but writes `<assembly>_<segment>` (for example
   `32022_0`), so it is string. The script stops if a key's `Number` or
   `Type` differs between groups, or if a VCF column has no header
   definition.
5. Region columns: in-track flags boolean; `region_centromere_distance`
   integer; RepeatMasker labels `list<string>`;
   `region_encode_blacklist_reason` string. `xs_*`, `xs_pair_*` counts
   and `own_germline_*`: integer; group lists `list<string>`.
   Population columns: `_n` and `_n_pass` integer, `_max_af` double,
   `_ids` `list<string>`.
6. Any other column (ESVEE and LINX scalars): declared in `SOURCE_TYPE`
   in `svCohort.R`.

No type depends on the values of the cohort (user decision of
2026-12-31: a static list, made from the cohorts seen so far). The types
in `SOURCE_TYPE` and `LIST_ELEMENT_TYPE` are those of the reference copy
of the dictionary (see Column dictionary), which were the same in the
six cohorts built until then (84 groups); each was set from real values
in at least one of them. Before, these columns were typed from the
values of the cohort, so a column with no value became string and a
double column with only whole numbers became integer, and the run
stopped at the dictionary check. The six cohorts, built
again with the static list, give the same table and dictionary, byte for
byte.

An ESVEE or LINX column that is in neither list stops the run, and the
message names it. The values of the columns in the two lists are checked
against the declared type before the table is written: every non-empty
value (every element, for a list) must be `true`/`false`/`TRUE`/`FALSE`
for boolean, a whole number for integer and a number for double; any
value is allowed for string. Any other value stops the run; the message
gives the column, its type, the number of values that do not fit and an
example.

Step 3 converts every cell to its type and stops on any value that does
not fit, so a type in the dictionary is a checked statement about every
cell.

#### Coordinates and region tracks

VCF positions are 1-based. Every interval is turned into a 1-based
interval with both ends included before it is compared with a breakend
position:

| File | Format | Interval used |
|---|---|---|
| GIAB, ENCODE (`.bed.gz`) | BED: 0-based start, end excluded | [start + 1, end] |
| UCSC `rmsk.txt.gz` | `genoStart` 0-based, `genoEnd` excluded (columns 6 to 8) | [genoStart + 1, genoEnd] |
| UCSC `centromeres.txt.gz` | `chromStart` 0-based, `chromEnd` excluded (columns 2 to 4) | [chromStart + 1, chromEnd] |
| Hartwig `sv_prep_blacklist.38.bed` | header `Chromosome`, `PosStart`, `PosEnd`; `.bed`, so 0-based | [PosStart + 1, PosEnd] |
| Hartwig `unmap_regions.38.tsv` | header `Chromosome`, `PosStart`, `PosEnd`; not `.bed`, so 1-based | [PosStart, PosEnd] |

The Hartwig files are read the way Hartwig's own region loader reads
them (`ChrBaseRegion.loadChrBaseRegions` in hmf-common, tag
`esvee-v2.0.1`): it adds 1 to the start of any file whose name ends in
`.bed` or `.bed.gz`, header or not, and uses other files as written.

A breakend is in a track when its chromosome is the interval's and its
position lies in the interval. The point is a single base; no window
is added (some GIAB files already include flanks, named `slop` in the
file name).

| Column | Value |
|---|---|
| `region_<track>` (17 GIAB tracks, `encode_blacklist`) | TRUE or FALSE |
| `region_encode_blacklist_reason` | the ENCODE label (column 4) at the position; one label (rule 4) |
| `region_rmsk_name`, `_class`, `_family` | RepeatMasker `repName`, `repClass`, `repFamily` (columns 11 to 13) of the repeats at the position (lists) |
| `region_hmf_sv_prep_blacklist`, `region_hmf_unmap` | TRUE or FALSE (see below) |
| `region_centromere_distance` | see below |

`region_hmf_sv_prep_blacklist` records whether the breakend is in
Hartwig's `sv_prep_blacklist.38.bed`, not what any tool did with it. In
this run no task reads that file: it is in no `command.sh` under
`out/logs/`, the oncoanalyser 3.0.0 ESVEE module passes only
`-unmap_regions`, and ESVEE 2.0.1's `PrepConfig` has no blacklist
option. `region_hmf_unmap` is the file ESVEE was given.

`region_centromere_distance` is computed with
`IRanges::distanceToNearest` against the UCSC centromere model
intervals (109 rows: several per chromosome, 24 chromosomes). It is the
distance to the nearest model interval on the same chromosome, on
either side; arms are not distinguished. For an interval [s, e] and a
position p: 0 if s <= p <= e; p - e - 1 if p > e; s - p - 1 if p < s.
So a position directly next to an interval is also 0, and a position
in a gap between two model intervals of one centromere gets the
distance to the nearer one. The cell is empty when the chromosome has
no model interval (for example chrM or an unplaced contig).

The 20 region tracks, as downloaded by `scripts/fetchTracks.sh` on
2026-11-21 (`TRACK_DIR/tracks.tsv` holds the same list with full URLs,
and also the four population SV call sets, listed under Population SV
call sets). `md5 check` is the comparison with GIAB's published md5
list (`GRCh38-genome-stratifications-md5s.txt`); the other sources of
region tracks publish none, so their md5 identifies the file used.

GIAB = `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all`,
UCSC = `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database`.

| Track | Source, version | File | md5 | md5 check |
|---|---|---|---|---|
| `giab_alldifficult` | GIAB v3.6, union of all difficult regions | GIAB/Union/GRCh38_alldifficultregions.bed.gz | 55a6b84934fcea76eebf38fd94503f9b | ok |
| `giab_lowmap_segdup` | GIAB v3.6, union of low mappability and segmental duplications | GIAB/Union/GRCh38_alllowmapandsegdupregions.bed.gz | b1b8a7e364aa8bc6b470b3b549e126d6 | ok |
| `giab_lowmappability` | GIAB v3.6, low mappability | GIAB/Mappability/GRCh38_lowmappabilityall.bed.gz | 8a78766bb99abf1d25a5b307d49a0324 | ok |
| `giab_segdups` | GIAB v3.6, segmental duplications | GIAB/SegmentalDuplications/GRCh38_segdups.bed.gz | 72ec3f7db18ef9318c64b1df271703fe | ok |
| `giab_tandem_homopolymer` | GIAB v3.6, tandem repeats and homopolymers, 5 bp flanks | GIAB/LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz | 05a302a437da3f3514106d3eedd62696 | ok |
| `giab_satellites` | GIAB v3.6, satellites, 5 bp flanks | GIAB/LowComplexity/GRCh38_satellites_slop5.bed.gz | 63da9414e5edad77a2b29ae93a47ab20 | ok |
| `giab_gc_extreme` | GIAB v3.6, GC below 25% or above 65%, 50 bp flanks | GIAB/GCcontent/GRCh38_gclt25orgt65_slop50.bed.gz | cd5fad19a02695f3e402c94a1874cb1c | ok |
| `giab_gaps` | GIAB v3.6, reference gaps, 15 kb flanks | GIAB/OtherDifficult/GRCh38_gaps_slop15kb.bed.gz | 194125f93992e1167d1b534fd23171c6 | ok |
| `giab_other_difficult` | GIAB v3.6, union of other difficult regions | GIAB/OtherDifficult/GRCh38_allOtherDifficultregions.bed.gz | 2303d01c4e32914dc424c90ec1e595a5 | ok |
| `giab_false_dup_incorrect` | GIAB v3.6, false duplications, incorrect copy | GIAB/OtherDifficult/GRCh38_false_duplications_incorrect_copy.bed.gz | 24112e2c656aa4b610a8e7d0f9012979 | ok |
| `giab_false_dup_correct` | GIAB v3.6, false duplications, correct copy | GIAB/OtherDifficult/GRCh38_false_duplications_correct_copy.bed.gz | 89e87651a0239b892170d7aad942f5fd | ok |
| `giab_collapsed_dup` | GIAB v3.6, collapsed duplication false-positive regions | GIAB/OtherDifficult/GRCh38_collapsed_duplication_FP_regions.bed.gz | 483cd58b013ff0ffb136e0700e5ee1bb | ok |
| `giab_population_cnv_fp` | GIAB v3.6, population CNV false-positive regions | GIAB/OtherDifficult/GRCh38_population_CNV_FP_regions.bed.gz | d74487e99d9f8a7cd79e14fe2a1987d2 | ok |
| `giab_l1h` | GIAB v3.6, L1H elements over 500 bp | GIAB/OtherDifficult/GRCh38_L1H_gt500.bed.gz | a0de22565c7a53834e1e267f2620d59a | ok |
| `giab_vdj` | GIAB v3.6, VDJ regions | GIAB/OtherDifficult/GRCh38_VDJ.bed.gz | bfe48ba5586f624972b8c243d21d97a0 | ok |
| `giab_mhc` | GIAB v3.6, MHC | GIAB/OtherDifficult/GRCh38_MHC.bed.gz | 47675293278e690d7ffce11fd6dafc2d | ok |
| `giab_kir` | GIAB v3.6, KIR | GIAB/OtherDifficult/GRCh38_KIR.bed.gz | a88877e50dad3a7bb567549e611f04cf | ok |
| `encode_blacklist` | ENCODE blacklist v2 (Boyle-Lab, `master` branch) | https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz | 83fe6bf8187a64dee8079b80f75ba289 | none |
| `ucsc_rmsk` | UCSC hg38 RepeatMasker table (no version; date and md5) | UCSC/rmsk.txt.gz | b2e108b535550ba9e3cf83c77417380f | none |
| `ucsc_centromeres` | UCSC hg38 centromere model table (no version; date and md5) | UCSC/centromeres.txt.gz | 94cb08b0b00932436cf4d5704257e224 | none |

The two Hartwig files are not downloaded; they come from the run's own
resource folder (`hmf_pipeline_resources.38_v3.0.0--8` in this
project), found through `ref_data_hmf_data_path` in the run's
`params_*.json`.

#### Cross-sample columns

These columns say whether the same breakend, or the same pair of
breakends, is in the calls of other groups. They are counts; they do
not mark or remove anything.

**Sets.** Three sets of breakends, read from every group:

| Set | Records |
|---|---|
| `somatic` | `purple.sv.vcf.gz`, every record except FILTER `INFERRED` (so PASS and PON) |
| `germline` | `purple.sv.germline.vcf.gz`, every record, of matched groups only (`normal_id` not empty) |
| `unfiltered` | `esvee.unfiltered.vcf.gz`, every record, any FILTER |

**Points.** Every breakend of every event: the start, and the end of
two-breakend events. This includes PON and `INFERRED` breakends.

**Hit.** A set record is a hit for a point when it is on the same
chromosome, has the same orientation (derived from ALT in the same
way), and |set POS - point POS| <= 50. "Exact" means the difference is
0. Positions only are compared: no confidence interval, homology or
insert sequence is used.

Per breakend (`start_` or `end_` in front), for each set S:

| Column | Definition |
|---|---|
| `xs_<S>_groups_exact` | number of other groups with an exact hit in their S records |
| `xs_<S>_groups_w50` | number of other groups with a hit within 50 bases |
| `xs_<S>_group_list_w50` | those groups (`group_id`), sorted (a list); empty if none |
| `own_germline_exact`, `own_germline_w50` | number of records (not groups) in the group's own `purple.sv.germline.vcf.gz` with an exact hit, or a hit within 50 bases |

"Other groups" excludes the event's own group in every `xs_*` column.
A count is 0 where other groups were searched and none has a hit, and
empty where there was nothing to search (user decision 2026-12-30: "0
and NA are not the same things. Do not substitute one for the
other."). Which groups were searched is taken from `samples.tsv`, not
from the records, so a group whose file has no record was searched:

| Set | Groups that supply a file | Count empty for an event of group G when |
|---|---|---|
| `somatic`, `unfiltered` | every group | the cohort has no group but G |
| `germline` | the matched groups | no group but G has a matched normal |

The group lists are empty in both cases (0 and empty). `own_germline_*`
is empty for
tumor-only groups (no `normal_id` in `samples.tsv`) and 0 or more for
every matched group, including one whose germline file has no records.

Per two-breakend event, for each set S:

| Column | Definition |
|---|---|
| `xs_pair_<S>_groups_w50` | number of other groups that have two S records r1 and r2 with r1 a hit for the event's start, r2 a hit for the event's end (each within 50 bases, same orientation), and r1's `MATEID` = r2's ID |
| `xs_pair_<S>_group_list_w50` | those groups, sorted (a list); empty if none |

Both ends must match, and the two matching records must be one SV in
the other group. `xs_pair_*` is empty for one-breakend events. For
two-breakend events it is 0 if other groups were searched and none has
the pair, and empty by the rule of the table above if there was no
other group to search.

#### Population SV call sets

These columns say whether a breakend, or an event, matches a site of a
population SV call set. Four short-read WGS call sets are used; no
long-read set. The columns are counts and site IDs; they do not mark or
remove anything.

**Sources.** Downloaded by `fetchTracks.sh` on 2026-11-22 and listed
in `TRACK_DIR/tracks.tsv` with their full URLs. `md5 check` compares
the file with the md5 the source publishes, where it publishes one.

| Source | Call set | File | Records | md5 | md5 check |
|---|---|---|---|---|---|
| `gnomad_sv` | gnomAD-SV v4.1 sites | `gnomad.v4.1.sv.sites.vcf.gz` (Google Cloud bucket `gcp-public-data--gnomad`, `release/4.1/genome_sv/`) | 2,154,486 | 3ee614951c2f0c36659842876f7ce0ba | ok (the bucket's md5) |
| `kgp_sv` | 1000 Genomes high coverage, 3,202 samples (Byrska-Bishop 2022) | `1KGP_3202.gatksv_svtools_novelins.freeze_V3.wAF.vcf.gz` (EBI FTP, `20210124.SV_Illumina_Integration/`) | 173,366 | 44be92aae63a812c19c2d6c91b22b4b9 | ok (the release manifest) |
| `dbvar_nstd166` | gnomAD-SV v2.1, 14,891 genomes (Collins 2020), as dbVar study nstd166 | `nstd166.GRCh38.variant_call.vcf.gz` (NCBI dbVar FTP) | 308,858 | 160623af53411e9b7b65d0826c980465 | none (dbVar lists no md5) |
| `dbvar_nstd200` | CCDG, 17,795 genomes (Abel 2020), as dbVar study nstd200 | `nstd200.GRCh38.variant_call.vcf.gz` (NCBI dbVar FTP) | 299,040 | 1f58bce51299daa768d81cb1469f0fcd | none (dbVar lists no md5) |

**Site tables, `scripts/popSvSites.sh`.** A job, once per cluster, after
`fetchTracks.sh`. `bcftools query` writes one line per VCF record,
every record kept (any FILTER), to `TRACK_DIR/<source>/sites.tsv.gz`:
`id`, `chrom`, `pos`, `end`, `chr2`, `end2`, `svtype`, `svlen`,
`filter`, `af` (VCF ID, CHROM, POS, INFO `END`, `CHR2`, `END2`,
`SVTYPE`, `SVLEN`, FILTER, INFO `AF`); a missing value is `.`. The
dbVar files have no `END2` and no FILTER (`.` on every line). For a
dbVar record whose ALT is in breakend notation (`N[chr:pos[` and the
like), `end2` is the partner position in ALT, and `chr2` its
chromosome where `CHR2` is missing. dbVar names the primary chromosomes
`1`-`22`, `X`, `Y`, `MT`; they are written `chr1`-`chr22`, `chrX`,
`chrY`, `chrM`, as in the run's GRCh38. Other contigs are kept as
written and match no breakend. The job stops if a table's line count
differs from the VCF's record count: from the index, or, for the 1000
Genomes file, whose index has no count metadata, from its data lines.

Site types and FILTER values in the tables (counted on 2026-11-23):

| Source | SVTYPE (records) | FILTER |
|---|---|---|
| `gnomad_sv` | DEL 1,206,278; BND 356,035; INS 304,645; DUP 269,326; CPX 15,189; INV 2,193; CNV 721; CTX 99 | PASS 1,199,117; other 955,369 |
| `kgp_sv` | DEL 90,259; INS 49,693; DUP 28,242; CPX 3,568; INV 920; CNV 673; CTX 11 | PASS on every record |
| `dbvar_nstd166` | DEL 154,952; INS 101,543; DUP 42,026; CNV 9,637; INV 700 | none |
| `dbvar_nstd200` | DEL 202,063; BND 51,125; DUP 44,149; INV 1,703 | none |

**Breakpoints of a site.** The first breakpoint is `chrom`:`pos`. The
second, where the site has one, is on `chr2` (or `chrom` where `chr2`
is missing) at `end2` (or `end` where `end2` is missing). In the
gnomAD table, DEL, DUP, INV, CNV and CPX records and all but 289 INS
records have no `END2`, so their second breakpoint is `end`; the CTX
records and 254,903 BND records have `CHR2` and `END2`. Sites carry no
orientation here, and none is compared; nor are confidence intervals
or inserted sequences.

gnomAD writes 101,132 of its BND records with `CHR2` = CHROM and no
`END2`. Their second breakpoint is `end`, which equals `pos` in 98,515
of them, so those sites have one breakpoint position. Prism does not
compute a partner position from `SVLEN`. All 101,132 have FILTER
`UNRESOLVED` (alone or with other values), so they can add to `_n`, not
to `_n_pass` or `_max_af`.

**PASS and AF.** A site is PASS when its FILTER is `PASS` or missing
(`.`), so every dbVar site is PASS. AF is the site's INFO `AF`.

**Per breakend.** For each breakend (the start of every event, the end
of two-breakend events) and each source:

| Column | Definition |
|---|---|
| `<source>_w100_n` | number of sites with a breakpoint on the breakend's chromosome and \|site position - POS\| <= 100; any type, any FILTER; each site counted once |
| `<source>_w100_max_af` | highest AF among those sites that are PASS; empty if there is none, or none has an AF |

**Per event, by breakpoints: `<source>_bp100_*`.** Two-breakend events
only. A site matches when one of its breakpoints is within 100 bases of
the event's start (same chromosome) and its other breakpoint within 100
bases of the event's end, either way round, and its SVTYPE is allowed
for the event's `info_SVTYPE`:

| Event `info_SVTYPE` | Site SVTYPE allowed |
|---|---|
| DEL | DEL, CNV, BND |
| DUP | DUP, CNV, BND |
| INV | INV, BND |
| INS | INS |
| BND | BND, CTX |

**Per event, by reciprocal overlap: `<source>_ro50_*`.** DEL, DUP and
INV events (both breakends on one chromosome). The event's interval
runs from the lower to the higher of its two positions. A site's
interval runs from the lower to the higher of `pos` and `end`; only
sites with an `end`, with `chr2` missing or equal to `chrom`, and of
an allowed type are used: for a DEL event DEL and CNV, for a DUP DUP
and CNV, for an INV INV. A site matches when the two intervals overlap
by at least half the length of the longer one (lengths in bases, both
ends included).

Each event rule gives four columns:

| Column | Definition |
|---|---|
| `_n` | number of matching sites, any FILTER |
| `_n_pass` | number of matching sites that are PASS |
| `_ids` | their site IDs (VCF ID), each once (a list) |
| `_max_af` | highest AF among the matching PASS sites |

`_n` and `_n_pass` are 0 where the rule applies and no site matches,
and empty where it does not apply. A site of another type (for example
CPX) never matches an event; it can still count in `<source>_w100_n`.

`svCohort.R` stops if a site table is missing, if its columns are not
the ten above in that order, or if an AF is neither one number nor
`.`.

#### Column dictionary, TSV format and manifest

`sv_cohort_filtered.columns.tsv` has one row per column of the table,
in table order:

| Column | Content |
|---|---|
| `column` | column name |
| `description` | source and meaning; INFO and FORMAT descriptions from the VCF header (the first group's text for each key); notes for split parts, PURPLE's per-breakend values and event-level columns; the `xs_*` descriptions end with the definition of the sets |
| `non_empty` | number of non-empty cells |
| `type` | `string`, `integer`, `double`, `boolean` or `list<...>` (see Types) |
| `list_sep` | separator of the list in the TSV (`\|`, `,` or `;`); empty for scalars |
| `list_count_column` | the column with the number of elements of each list, where one exists |

The run stops if a column has no description.

A reference copy of the dictionary is kept in the repo,
`docs/sv_cohort_filtered.columns.csv` (CSV, for people to read),
without `non_empty`, which depends on the cohort. Everything else in
it is fixed by the code, the ESVEE and PURPLE versions (INFO and FORMAT
descriptions and types come from the VCF headers) and `tracks.tsv`.
The columns are those of the reference for every cohort (user decision
of 2026-12-30). A reference column that the data cannot fill is
written empty (`non_empty` 0): an `info_*`, `tumor_*` or `normal_*`
column whose INFO or FORMAT key is defined in the VCF header but used by
no record, and the `normal_*` columns of a cohort without a matched
normal. A reference column whose key the VCF header does not define
stops the run as `removed`. An INFO or FORMAT key
that a record uses and that has no reference column stops the run as
`added`, unless rule 1 drops it as a repeat. Before 2026-12-30 the
columns that are now written empty were absent, and a cohort in which
no record had `TINC_RECOVERED`, or no group had a normal, stopped as
`removed`.
`postOA.sh` passes the copy as `--dict-ref`. Before the table is
written, `svCohort.R` compares the new dictionary with it. Any added,
removed or reordered column, or any changed description, type,
`list_sep` or `list_count_column`, stops the run, and the run writes no
table. It then writes two files into the database folder:
`sv_cohort_filtered.columns.new.csv`, the new dictionary, and
`sv_cohort_filtered.columns.FIX.txt`, which the error message points
to. The FIX file lists every difference (for a new VCF key: its header
description and the number of records and groups that use it), names
the cause (VCF keys without a column, only a different order, or a
change of the columns by code, tool version or track list) and gives the
commands to accept the new dictionary: copy it over the reference,
commit it, rerun. For VCF keys without a column the script cannot tell a
key that this cohort is the first to use from one that a new version of
PURPLE or ESVEE writes, so the file asks to check the tool versions of
the run and the type and `list_sep` of the new rows first. So every
column change shows up as a reviewed commit. Its first line has the
date and the job. A later run does not remove either file; if it gets
past the comparison and one is there, it logs a NOTE that the file is
from an earlier run and can be removed. The comparison was tested on
the current build (no differences) and on one edit of each kind: a
changed description, type and `list_sep`, an added and a removed
column, and a reordering. Each edit was reported.

The TSV is written without quoting, with an empty cell for a missing
value, so every reader sees the values as they are. A value with a tab,
a newline or a double quote would need quoting; if one is found, the
run stops.

The table (TSV and Parquet) and the dictionary replace their rows in
`manifest.tsv`.

#### When the script stops

`svCohort.R` stops, and writes no table, when:

1. an argument is missing or unknown, or the `--dict-ref` file does
   not exist;
2. the PURPLE SV VCF has no column named `sample_id`, or more than two
   sample columns;
3. a VCF ID occurs twice in a group;
4. a record other than FILTER `INFERRED` has no ESVEE row with the same
   ID, chromosome, position and orientation;
5. `MATEID` links are not reciprocal;
6. the events do not account for every VCF record (2 x two-breakend +
   one-breakend events = records);
7. an INFO or FORMAT key has a different `Number` or `Type` in the VCF
   headers of two groups;
8. a LINX `vcfIdEnd` is neither the event's end ID nor its start ID;
9. a LINX `svs` row matches no event;
10. LINX's start is the VCF end for an SV whose breakends differ in
    position;
11. a LINX `breakend.tsv` row has an `svId` of no LINX event or an
    `isStart` other than `true`/`false`, or the rows placed on event
    ends do not number exactly the rows of `breakend.tsv`;
12. a value to be joined with `|` already contains `|`;
13. a row breaks the assumption of an unpacking rule (rules 1 to 5);
14. the number of columns changes when they are put in order;
15. a column has no description, a VCF column has no header
    definition, an ESVEE or LINX column has no declared type, or a
    value of such a column does not fit its declared type (see Types);
16. a value contains a tab, a newline or a double quote;
17. the column dictionary differs from its reference copy
    `docs/sv_cohort_filtered.columns.csv` (see above);
18. the driver gene panel is missing, lists a gene twice or has a
    `likelihoodType` other than ONCO or TSG, or a `gene_role` list does
    not line up with `linx_bnd_gene`;
19. a fusion breakend ID has no `breakend.tsv` row, or a fusion name is
    neither `<5' gene>_<3' gene>` nor `@<region>_<3' gene>`;
20. a population site table is missing, has other columns, or has an
    AF that is neither one number nor `.` (see Population SV call
    sets);
21. a record of a group's PURPLE somatic or germline SV VCF or ESVEE
    unfiltered VCF has an ALT that is not a breakend (see Events);
22. an input file is missing (the reader's error names it):
    `samples.tsv` or a stacked LINX table of step 1; a group's PURPLE
    somatic or germline SV VCF, ESVEE `breakend.tsv` or ESVEE
    unfiltered VCF; `tracks.tsv` or a track file of `TRACK_DIR`; or a
    Hartwig region file of `HMF_DIR`.

Not checked by the script: that `drivers.tsv` cluster IDs are in `clusters.tsv`
(`docs/scripts/checkLinx.R` checks it); that `MATEID` is reciprocal
in the cross-sample sets; that `sample_id` is unique over groups (which
`event_key` assumes); that a population site ID or a RepeatMasker
label contains no `|`.

The computed columns (region tracks, cross-sample counts, population
matches) are not recomputed by step 4, which rebuilds the
source values. Section 1.5 recomputes them for a random sample of
events by a second method.

### 1.3 Step 3, `scripts/tsvToParquet.py`: the typed Parquet copy

```
python3 Prism/scripts/tsvToParquet.py TABLE.tsv.gz DICTIONARY.tsv OUT.parquet
```

`postOA.sh` runs it on the table and dictionary of step 2 and writes
`sv_cohort_filtered.parquet` (pyarrow, zstd compression). It reads the
TSV with every column as string (no quote handling, an empty cell is
null) and converts each column to the type its dictionary row gives:

- `integer`: 32-bit integers, so R reads them as integer (R has no
  64-bit integer type); a value outside that range stops the run.
- `double`: 64-bit floating point (`NaN` and `Inf` are accepted).
- `boolean`: `true`/`TRUE` is true, `false`/`FALSE` is false.
- `list<T>`: split on `list_sep`, each element converted to T, an empty
  element null. Where the dictionary names a `list_count_column`, a row
  with a count above 0 always has a list (so a list of one empty element
  is kept), and every list must have exactly that many elements.

Every value is first matched against the pattern of its type; any value
that does not fit stops the run with the column and an example value.
The table and dictionary columns must be the same, in the same order.
After writing, it reads the file back and checks the number of rows,
the column names and, for every scalar column, the number of nulls. It
exits with status 1 on any error.

A `list<integer>` or `list<double>` column with no value in any row is
written without dictionary encoding (`dictionary_columns()`); every
other column has pyarrow's default, dictionary encoding. Reason: the R
package `nanoparquet` 0.5.2, which `checkSvCohort.R`, `svReport.R`,
`orangeSvReport.R` and `examples/readSvCohort.R` read the file with,
crashes with a segmentation fault on such a column if it is
dictionary-encoded. Examples are `linx_fusion_chainLength` in a cohort
without LINX fusions and `linx_link_length` in one without LINX links.
The encoding does not change a value or a type.

**Reading the table.** Use the Parquet file; it carries the types and
the lists. In R, start from `Prism/examples/readSvCohort.R`: source it
from the project folder (or set `SV_DB_DIR` first) and it loads the
table as `sv` and the dictionary as `sv_dict`, checks that they have
the same columns, and defines `sv_find()` (dictionary rows whose name
or description matches a pattern) and `sv_transcripts()`,
`sv_fusions()`, `sv_links()`, `sv_cluster_drivers()` (one row per
element of a list family, with the event's keys in front), and
`sv_flatten()` (one row per event, every list column joined into one
string with `|`; a missing element is an empty slot, so positions stay
aligned; an empty list is NA). Its comments
end with worked examples.

```r
source("Prism/examples/readSvCohort.R")
pass <- sv |> filter(filter == "PASS")
sv_transcripts(pass) |> filter(canonical, disruptive) |> distinct(group_id, gene)
```

Without the bootstrap, in R (nanoparquet; list columns become R lists):

```r
library(tidyverse)
sv <- nanoparquet::read_parquet("res/prism/db/sv_cohort_filtered.parquet")
dict <- read_tsv("res/prism/db/sv_cohort_filtered.columns.tsv", show_col_types = FALSE)

# Genes at the start breakend of PASS events in LINX, canonical transcripts:
# unnest the aligned lists of one family together.
sv |>
  filter(filter == "PASS", in_linx) |>
  select(event_key, start_linx_bnd_gene, start_linx_bnd_canonical) |>
  unnest(c(start_linx_bnd_gene, start_linx_bnd_canonical)) |>
  filter(start_linx_bnd_canonical)
```

`unnest()` drops rows whose list is empty; add `keep_empty = TRUE` to
keep them. In Python (pyarrow, with pandas or polars):

```python
import pyarrow.parquet as pq
sv = pq.read_table("res/prism/db/sv_cohort_filtered.parquet").to_pandas()
genes = sv[["event_key", "start_linx_bnd_gene", "start_linx_bnd_canonical"]].explode(
    ["start_linx_bnd_gene", "start_linx_bnd_canonical"])
```

The TSV holds the same values as text, for tools without Parquet
support. Read it with every column as character, no quote handling, and
an empty cell as missing (in R:
`read_tsv(f, col_types = cols(.default = "c"), quote = "", na = "")`),
then use the dictionary's `type` and `list_sep` to convert.

### 1.4 Step 4, `docs/scripts/checkSvCohort.R`: validation

```
Rscript --vanilla Prism/docs/scripts/checkSvCohort.R [OUT_DIR] [DB_DIR] [HMF_DIR]
```

`OUT_DIR` defaults to `out` and `DB_DIR` to `res/prism/db` next to
`OUT_DIR`. `HMF_DIR` (for the driver gene panel) defaults to the
Hartwig resource folder of the run, as in `postOA.sh`; `postOA.sh`
passes it.

`postOA.sh` runs it as its last step and fails if any check fails (exit
status 1). It can also be run on its own after a change to `svCohort.R`
or a pipeline upgrade. It undoes every unpacking rule: it joins split
pairs, rebuilds PURPLE's two-value fields from both breakends, copies
event-level values to both records, and rebuilds each dropped column
from the column it repeats. From that it rebuilds every VCF record and
every ESVEE row, and compares them with the source files (a VCF `.`
compares equal to empty).

Per group, each check must be TRUE:

| Check | What it compares |
|---|---|
| `records_once` | every record of `purple.sv.vcf.gz` is the start or the end of exactly one event, and no other ID is in the table |
| `fields_equal` | CHROM, POS, REF, ALT, QUAL, FILTER of each rebuilt record equal the VCF |
| `info_equal` | the rebuilt INFO key=value pairs equal the VCF INFO of each record (flags as `true`) |
| `format_equal` | the rebuilt FORMAT values of the tumor and the normal equal the VCF |
| `esvee_equal` | every column of every ESVEE `breakend.tsv` row of a record equals the rebuilt value (StrandBias: FORMAT SB of each sample, within 0.005); `INFERRED` records have no ESVEE row |
| `linx_ok` | the number of events in LINX equals the number of the group's LINX `svs.tsv` rows (a count; the values are compared by `linx_tables_equal`), and every event with `linx_start_is_vcf_start` FALSE has both breakends at one position |
| `linx_bnd_coords_ok` | every LINX breakend row, placed by `isStart`, has the coordinates of the end it is placed on (end rows of one-breakend events are counted, not compared: LINX writes them at a location that is not a VCF record) |

Over the whole table:

| Check | What it compares |
|---|---|
| `linx_tables_equal` | every LINX value in the table, as text, against the stacked LINX tables (`data/linx_somatic_*.tsv.gz`), each source row exactly once and nothing extra: the `linx_*` columns against `svs`; the `linx_cluster_*` columns, once per cluster, against `clusters`; the per-transcript rows rebuilt from the start and end lists against `breakend`; the fusions from their 5' side and from their 3' side, each on the SV of LINX's breakend ID, against `fusion`; the links from the lower and from the upper SV against `links`, each link listed on an SV that is its `lowerSvId` or `upperSvId` (`links_on_sv`); the drivers of each event's cluster against `drivers` (the same list on every event of a cluster; drivers with no SV cluster are counted, not in the table) |
| `gene_roles_equal` | every element of `start_gene_role` and `end_gene_role` equals the panel's `likelihoodType` of the gene in the same position of `linx_bnd_gene` (empty if not on the panel), and the list lengths equal `linx_bnd_n` |
| `fusion_genes_equal` | every element of `fusion_gene_5p` and `fusion_gene_3p` equals the `breakend.tsv` gene of the fusion's breakend ID in the same position, and every `linx_fusion_name` is `<5' gene>_<3' gene>` or `@<region>_<3' gene>` |
| `parquet_equal` | every cell of the Parquet file equals the TSV cell converted to the dictionary type, by a separate implementation in R (nanoparquet) of the conversion in `tsvToParquet.py`; lists compared element by element. Doubles are compared to 1 part in a million (`same_values()`): R's `as.numeric` does not always give the nearest double (`5.754e-03` lands one unit in the last place from the value pyarrow and Python give, checked with exact arithmetic). Conversion errors, which this check is for, are far larger; every other type must be identical |

It stops, before or during the checks, if no `params_*.json` gives the
default `HMF_DIR`, if the driver gene panel is missing or lists a gene
twice, or if a LINX list has a different number of elements than its
count column (`start_linx_bnd_n`, `end_linx_bnd_n`, `linx_fusion_n`,
`linx_link_n`, `linx_cluster_driver_n`).

It also prints the dictionary's type counts, the columns empty in every
row, the events by number of breakends, LINX, `linx_start_is_vcf_start`
and FILTER, and counts of the region and cross-sample columns.

**Results.**

The builds of 2026-11-22 and 2026-11-23 were made on the first
pipeline run of the cohort (9 groups with a matched normal, 5
tumor-only), which was later replaced by a second run from FASTQ (8
with a matched normal, 6 tumor-only). Their numbers are kept as the
record of how the code was tested. The current table is the build of
2026-12-30 (last item). The item "Test of the fixed column set" is a
test on several cohorts, not a build.

- 2-group test, 2026-11-22: two groups of this project (one with a
  matched normal, one tumor-only; a reduced track folder of 18 tracks
  and part of RepeatMasker), 2,025 VCF records, 1,109 events, 341
  columns. Every check passed, including `parquet_equal`. Column types:
  string 48, integer 122, double 19, boolean 47, `list<string>` 55,
  `list<integer>` 34, `list<double>` 4, `list<boolean>` 12. One column
  was empty in every row (`end_info_INFERRED`, as inferred breakends are
  always one-breakend events).
- Full cohort, 2026-11-22 (`postOA.sh` job 13234922, all 20 tracks;
  log `out/logs/other/postOA.13234922.out`): 14 groups (9 with a
  matched normal, 5 tumor-only), 32,965 VCF records, 21,890 events, 346
  columns. 61 duplicate columns were dropped and 36 columns are
  event-level. Every per-group check was TRUE in all 14 groups, and
  `parquet_equal` was TRUE. Column types: string 48, integer 122,
  double 19, boolean 52, `list<string>` 56, `list<integer>` 33,
  `list<double>` 4, `list<boolean>` 12. One column was empty in every
  row (`end_info_INFERRED`). `linx_tables_equal` was added afterwards
  and run on this table (job 13239483, log
  `out/logs/other/checkSvCohort.13239483.out`): every LINX table check
  TRUE; 23 LINX driver rows belong to no event's cluster and are not in
  the table. A deliberately changed gene name in a copy of the 2-group
  table made the check fail on that row. The cohort includes the two cases the
  2-group test lacks: SVs with both breakends at identical coordinates
  (4 INV; their LINX breakend rows are each placed once, on the end
  given by `isStart`) and 4 single-breakend events with 5 LINX end
  rows. 65 events had LINX's start at the VCF end, all with both
  breakends at one position, all in tumor-only groups. Events by number
  of breakends, LINX and FILTER:

  | Breakends | In LINX | FILTER | Events |
  |---|---|---|---|
  | 1 | no | PON | 503 |
  | 1 | yes | INFERRED | 8,241 |
  | 1 | yes | PASS | 2,071 |
  | 2 | no | PON | 930 |
  | 2 | yes | PASS | 10,145 |

- Full cohort with BAM evidence and population SV call sets,
  2026-11-23 (`postOA.sh` job 13303561, the code of commit 7786c4d;
  log `out/logs/other/postOA.13303561.out`): the same 21,890 events,
  454 columns. The 108 new columns: 60 BAM columns (30 per breakend),
  16 per-breakend population columns (8 per breakend) and 32 per-event
  population columns. 23 BAM files (14 tumors, 9 normals) of 32,965 rows each,
  758,195 rows. The dictionary equaled its reference copy. Every check
  was TRUE, including `linx_tables_equal` and `parquet_equal`. Column
  types: string 48, integer 186, double 55, boolean 52, `list<string>`
  64, `list<integer>` 33, `list<double>` 4, `list<boolean>` 12. One
  column was empty in every row (`end_info_INFERRED`). The BAM
  columns: `bam_tumor_split_n` is non-empty on the 11,075 two-breakend
  events, `bam_tumor_disc_n` on 7,821 of them (the other 3,254 have
  both breakends on one chromosome less than 1000 bases apart), and
  `start_bam_normal_*` on the 15,739 events of matched groups.
  Population matches (of 32,965 breakends, 11,075 two-breakend events
  and 4,685 DEL, DUP and INV events):

  | Source | Sites | Breakends with a site within 100 bases | Events matched by breakpoints | Events matched by reciprocal overlap |
  |---|---|---|---|---|
  | `gnomad_sv` | 2,154,486 | 15,392 | 1,307 | 1,347 |
  | `kgp_sv` | 173,366 | 3,283 | 478 | 559 |
  | `dbvar_nstd166` | 308,858 | 3,494 | 444 | 556 |
  | `dbvar_nstd200` | 299,040 | 2,912 | 492 | 635 |

- Full cohort with the lead block, gene roles and fusion genes,
  2026-11-23 (`postOA.sh` job 13347029, branch `feat/sv-columns`; log
  `out/logs/other/postOA.13347029.out`): the same 21,890 events, 458
  columns (454 + `start_gene_role`, `end_gene_role`, `fusion_gene_5p`,
  `fusion_gene_3p`), the first 53 in the order of the lead block. The
  first run (job 13346246) stopped at the dictionary check as intended
  and listed the 4 added columns; the new dictionary was reviewed (458
  columns; no description, type or list field of an existing column
  changed; existing columns only reordered) and copied over
  `docs/sv_cohort_filtered.columns.csv`. Every check was TRUE,
  including `gene_roles_equal`, `fusion_genes_equal`,
  `linx_tables_equal` and `parquet_equal`. Column types as in the
  previous build, with `list<string>` 68. The BAM, population, region
  and cross-sample counts equal those of job 13303561.
  - Gene role elements: start breakends ONCO 345, TSG 752, empty
    42,485; end breakends ONCO 198, TSG 449, empty 20,767.
  - Fusion elements: 2,342 (1,171 fusions, each listed once for the SV
    of its 5' breakend and once for the SV of its 3' breakend: 1,149
    fusions have both on one SV, which lists them twice; 22 chained
    fusions are on two SVs, once on each); names `<5' gene>_<3' gene>`
    2,318, enhancer-named 24 (the 12 fusions in Joins, each made by one
    SV and listed twice on it), other 0. 9 distinct reported fusions
    (group, name).

  These counts are the ones predicted from the previous table before
  the change (in a planning note that is not kept). The spot check (section
  1.5) was run on this table too (job 13361310), with every value
  equal.

- Rebuild from scratch, 2026-11-23, after `res/` was removed: `postOA.R`
  alone (job 13376213) to write `samples.tsv`, `bamEvidence.sh` (array
  job 13376222, 23 tasks, 23 BAMs, 758,195 rows), then `postOA.sh` (job
  13376226, log `out/logs/other/postOA.13376226.out`, Prism `180d01f`
  with no uncommitted changes). Result: 21,890 events x 458 columns,
  column dictionary equal to the reviewed copy, every check TRUE
  (`linx_tables_equal`, `gene_roles_equal`, `fusion_genes_equal`,
  `parquet_equal`, all per-group checks); one column empty in every row
  (`end_info_INFERRED`), as before.

- Build of the second run, 2026-12-05 (14 groups: 8 with a matched
  normal, 6 tumor-only), Prism branch `fix/postoa-01` (commit
  `3084de9` with the dictionary update below): `postOA.R` alone (job
  17121976) to write `samples.tsv`, `bamEvidence.sh` (array job
  17121991, 22 tasks, 22 BAMs (14 tumors, 8 normals) of 45,959 rows
  each, 1,011,098 rows), then `postOA.sh`. The first `postOA.sh` (job
  17123188) stopped at the dictionary check as intended: the
  descriptions of `linx_fusion_n`, `linx_fusion_side`, `linx_link_n` and
  `linx_cluster_driver_n` had changed, and no type, list separator or
  other row; the new dictionary was copied over
  `docs/sv_cohort_filtered.columns.csv`. The second (job 17123359, log
  `out/logs/other/postOA.17123359.out`): 45,959 VCF records, 28,782
  events x 458 columns; 61 duplicate columns dropped, 36 event-level
  columns; column types string 48, integer 186, double 55, boolean 52,
  `list<string>` 68, `list<integer>` 33, `list<double>` 4,
  `list<boolean>` 12; one column empty in every row
  (`end_info_INFERRED`). Every check was TRUE: all per-group checks in
  all 14 groups, `linx_tables_equal`, `gene_roles_equal`,
  `fusion_genes_equal` and `parquet_equal`. 21 LINX driver rows belong
  to no event's cluster and are not in the table. 94 two-breakend events
  have both breakends at identical coordinates: 8 INV (their LINX
  breakend rows each placed once, on the end given by `isStart`), 74 DUP
  whose LINX start is the VCF end (all PASS, all in tumor-only groups)
  and 12 PON events, which LINX does not analyze. 13 single-breakend
  events have 16 LINX end rows. Events by number of breakends, LINX and
  FILTER:

  | Breakends | In LINX | FILTER | Events |
  |---|---|---|---|
  | 1 | no | PON | 416 |
  | 1 | yes | INFERRED | 7,396 |
  | 1 | yes | PASS | 3,793 |
  | 2 | no | PON | 780 |
  | 2 | yes | PASS | 16,397 |

  BAM columns: `start_bam_tumor_split_n` is non-empty on the 17,177
  two-breakend events, `start_bam_tumor_disc_n` on 13,489 of them, and
  `start_bam_normal_*` on the 13,821 events of matched groups.
  `bam_other_tumors_n` is 13 on every breakend, `bam_other_normals_n` 7
  in a matched group and 8 in a tumor-only group. Gene role elements:
  start breakends ONCO 459, TSG 1,040, empty 56,789; end breakends ONCO
  306, TSG 728, empty 34,366. Fusion elements: 4,316 (2,158 fusions:
  2,069 on one SV, listed twice on it; 89 chained fusions on two SVs,
  once on each); names `<5' gene>_<3' gene>` 4,258, enhancer-named 58
  (29 fusions), other 0. 13 distinct reported fusions (group, name).
  Population matches (of 45,959 breakends, 17,177 two-breakend events
  and 5,543 DEL, DUP and INV events by VCF `SVTYPE`):

  | Source | Breakends with a site within 100 bases | Events matched by breakpoints | Events matched by reciprocal overlap |
  |---|---|---|---|
  | `gnomad_sv` | 22,454 | 1,391 | 1,565 |
  | `kgp_sv` | 4,220 | 507 | 596 |
  | `dbvar_nstd166` | 4,478 | 471 | 606 |
  | `dbvar_nstd200` | 3,704 | 521 | 701 |

  The spot check (section 1.5) was run on this table (job 17123652),
  with every value equal.

  The same day the table was rebuilt on a commit without uncommitted
  changes (`8f4ecdd`): `bamEvidence.sh` (array job 17133313), then
  `postOA.sh` (job 17133318, log `out/logs/other/postOA.17133318.out`).
  Its log has the same counts as job 17123359 and every check TRUE.
  The spot check was run again (job 17138519), with every value equal.
  This rebuild was the current table, the one the SV report (section 2)
  reads, until 2026-12-30.

  On 2026-12-12, after three description texts changed, `postOA.sh`
  was run again (job 18947840, commit `617fdb5`, region tracks
  downloaded again with the md5 sums above): every check TRUE, and
  `sv_cohort_filtered.tsv.gz`, its Parquet copy and every file in
  `data/` byte-identical to those of job 17133318; only the column
  dictionary and `manifest.tsv` differ, in those texts.

- Test of the fixed column set, 2026-12-30 (branch
  `fix/svcohort-columns-01`, code of commit `67b2719` against the same
  code with the change; steps 2 to 4 and the two SV reports, run
  outside `postOA.sh` with one set of BAM counts for both):
  - Two cohorts of one tumor/normal pair in which no record has
    `TINC_RECOVERED` (1,041 and 358 VCF records): before, `svCohort.R`
    stopped with `removed: info_TINC_RECOVERED` (jobs 2773406,
    2773403); after, every step succeeded and every check of
    `checkSvCohort.R` was TRUE (jobs 2773441, 2773440), with
    `info_TINC_RECOVERED` empty (`non_empty` 0, boolean).
  - The 14-group cohort of the build above (28,782 events) and a cohort
    of one tumor/normal pair (3,571 events): every step succeeded
    before and after, every check was TRUE, and the decompressed
    `sv_cohort_filtered.tsv.gz` and the column dictionary were
    byte-identical (jobs 2773410 and 2773442, 2773413 and 2773443).
  - One tumor-only sample (626 events): `postOA.R` stops when no group
    has a normal (it stacks the germline LINX tables of no files), and
    so does `svCohort.R` in the cross-sample step (its germline set
    has no columns). Both were fixed later that day (last item). With
    both lines changed in test copies, the dictionary check reported 22 columns as `removed`
    before the change (job 2774338); after it the dictionary equaled
    the reference, the `normal_*` columns were empty and every check
    was TRUE (job 2774340).
  - A tumor-only cohort of 66 groups (99,489 VCF records), with the same
    test copies: 24 differences before (job 2774339), 2 after (job
    2774341), `added: start_info_HOTSPOT` and `end_info_HOTSPOT`. 30
    records in 15 groups have the INFO flag `HOTSPOT`, which is not in
    the reference, so the run stops as intended.

- Build without the BAM recount, 2026-12-30 (branch
  `fix/remove-bam-recount-01`, commit `3eb10e6` with the removal as
  uncommitted changes, committed unchanged as `112628c` and `41e1f22`):
  `postOA.sh` with its 12 steps.
  - The 14-group cohort (job 2794927, log
    `out/logs/other/postOA.2794927.out`): every step OK, no unexpected
    warning line, 9 minutes 16 seconds; 28,782 events, 399 columns,
    every check of `checkSvCohort.R` TRUE. The numbers of the SV
    report (section 2) are from this table; the build below has the
    same values. Compared with the
    459-column table of the test above (job 2773442), every cell of
    every column other than `bam_*` is equal (job 2794940). The spot
    check (section 1.5) was run on it in the same job, with every value
    equal.
  - A cohort of one tumor/normal pair (job 2794932): every step OK, 2
    minutes 18 seconds; 70 of 207 PASS events are high confidence.

- Build with the changes for tumor-only cohorts, 2026-12-30 (branch
  `fix/tumor-only-cohort-01`, base `a04068f`, before the commit; the
  three dated entries below): `postOA.sh` on four cohorts. In each,
  all 12 steps OK, no unexpected warning line, every check of
  `checkSvCohort.R` TRUE, 401 columns. The table of the 14-group
  cohort is the current one.

  | Cohort | Job | Time | Events | PASS | High confidence |
  |---|---|---|---|---|---|
  | one group, tumor-only | 2815067 | 2 min 47 s | 626 | 626 | 209 |
  | one group with a normal | 2815069 | 2 min 54 s | 3,571 | 207 | 70 |
  | 14 groups, 8 with a normal | 2815072 | 9 min 41 s | 28,782 | 20,190 | 8,839 |
  | 66 groups, tumor-only | 2815076 | 17 min 43 s | 55,333 | 55,333 | 12,341 |

  - Compared with earlier 459-column builds without `bam_*` (399
    columns; jobs 2815068, 2815071, 2815073). 14 groups: every cell of
    the 399 columns equal. One group, with or without a normal: 384
    columns equal; the other 15 are the `xs_*` and `xs_pair_*` counts,
    0 before and empty now. The two `HOTSPOT` columns are empty in
    these three cohorts. The stacked LINX tables are the same. The
    66-group cohort has no earlier build.
  - The SV reports of the scripts before the change, made from the same
    tables: `high_confidence` is the same for every event. With several
    groups every data sheet is equal. With one group
    `flag_other_patients` is empty instead of FALSE and has no counts.
  - The ORANGE CNV report of the script before the change is the same
    on every sheet for the two cohorts with a normal (jobs 2815080,
    2815081).
  - Accepting a new column (job 2815066): with the list before
    `HOTSPOT` (399 columns) `svCohort.R` stopped on the 66-group cohort
    and wrote no table; the `sv_cohort_filtered.columns.new.csv` it
    wrote is byte for byte the reference copy with which job 2815076
    then ran through.
  - Not tested then, because no such cohort was at hand: several groups
    of which exactly one has a normal. Tested on 2026-12-31 (section
    1.5).

#### Changes after review

Found while writing this section and fixed in `svCohort.R` on
2026-11-22:

- The dictionary described `region_hmf_sv_prep_blacklist` as "regions
  ESVEE prep leaves out"; no task of this run reads that file (above).
  The description now says so.
- `sv_prep_blacklist.38.bed` was read as 1-based; it is now read as
  Hartwig's loader reads it, [PosStart + 1, PosEnd]. Only a breakend at
  exactly `PosStart` changes.
- The dictionary text for `region_centromere_distance` said "0:
  inside"; it now also says that 0 means the base next to an interval,
  and that the cell is empty with no model on the chromosome.
- `own_germline_*` was empty, not 0, for a matched group whose
  germline file has no records; matched groups are now taken from
  `normal_id` in `samples.tsv`.

#### Removal of the BAM recount (2026-12-30)

User decision of 2026-12-30. Until then `postOA.sh` ran
`scripts/bamEvidence.py` once per tumor and normal BAM between steps 1
and 2. It counted the depth and the clipped, split and discordant reads
at every breakend of the cohort. The counts filled 60 `bam_*` columns
of the SV event table and two parts of the SV report's flag rule:
`flag_own_normal` (split reads in the group's own normal) and the split
reads in other groups' BAMs in `flag_other_patients`. The script, the
columns, `flag_own_normal` and the BAM part of `flag_other_patients`
were removed. The table went from 459 to 399 columns; no other row of
the reference dictionary changed. The script and the definitions of its
measures are in the git history (commit `3eb10e6`).

Reasons, all measured on existing runs:

- **Run time.** The work grows with the square of the number of groups:
  every BAM is read at the breakends of every group. In the 14-group
  cohort (22 BAMs, 45,959 breakends) one BAM took 4 to 16 minutes
  (array job 17133313, 3 hours 44 minutes in total) and 3 to 14 minutes
  in a second run (job 2773409, 2 hours 58 minutes in total).
  The step was limited by the CPU, not the disk. `postOA.sh` ran the
  BAMs one after the other and could not finish in its 3 hours (job
  2773536: 9 of 22 BAMs after 1 hour 18 minutes). In a cohort of 66
  tumors one BAM took 9 to 25 minutes (job 2773600).
- **Events not seen.** For 7,968 of the 16,397 two-breakend PASS events
  of the 14-group cohort (49%) it found no split read in the event's
  own tumor, although ESVEE reports split fragments (`SF`) for every one
  of them. In three one-group cohorts the share was 67%, 38% and 13%. A
  count of 0 in another BAM is therefore not evidence that the event is
  absent there. The spot check (section 1.5) had shown that the script
  counts what its definition says, not that the definition finds the
  reads that support an event.
- **Small effect.** Without it, 8,839 instead of 8,697 of the 20,190
  PASS events of the 14-group cohort are high confidence (142 more,
  1.6%), and `flag_other_patients` is set on 3,356 instead of 3,664.
  Of the 142, 6 had split reads in the own normal and 139 in another
  group's BAM (3 in both). In the three one-group cohorts 17 of 207, 1
  of 197 and 0 of 99 PASS events become high confidence.

What remains as evidence from other samples: ESVEE's germline test and
its count in the normal (`normal_VF`), the SV panel of normals, and the
matches against other groups' calls (`xs_*`, `xs_pair_*`) and the
group's own germline calls (`own_germline_*`).

#### Cohorts without a matched normal: germline tables (2026-12-30)

User decision of 2026-12-30: such a cohort gets no germline LINX
files. Until then `postOA.R` stopped on it (`subscript out of
bounds`): it read the header of each germline table from the first
input file, and there was none, so no SV table and no report that
needs one could be made. Section 1.1 gives what is written instead.
`orangeSvReport.R`, the only script that reads the germline tables,
then uses tables with no rows. `orangeCnvReport.R` stopped on such a
cohort for the same reason (`object 'reportedStatus' not found`: its
tables of the germline PURPLE files had no columns) and does the same
now. In both reports the germline sheet has no rows, and the number of
germline records on sheet `about` is empty, not 0. With at least one
matched group nothing changed: every table is written, and a missing
file stops the run.

#### Empty and 0 in the cross-sample counts (2026-12-30)

User decision of 2026-12-30: a count is empty when there was nothing
to search and 0 only when a search found nothing (see Cross-sample
columns). Until then `svCohort.R` stopped on a cohort without a matched
normal (`object 'set_group' not found`: its germline set had no
columns), and wrote 0 in two cases where nothing had been searched. The
values that change:

| Cohort | Columns | Before | After |
|---|---|---|---|
| no matched normal | `xs_germline_*` and `xs_pair_germline_*` counts | stopped | empty |
| one group with a normal, others without | the same counts, of that group | 0 | empty |
| one group | every `xs_*` and `xs_pair_*` count | 0 | empty |
| two or more groups with a normal | none | | |

In the SV report `flag_other_patients` is therefore not defined in a
cohort of one group: it is empty, neither TRUE nor FALSE, is not
counted in `n_flags`, and high confidence rests on the other three
flags. No event changes its `high_confidence` value (`SV_REPORT.md`
section 6.2).

#### The `HOTSPOT` columns and the message for a column difference (2026-12-30)

User decisions of 2026-12-30:

- `start_info_HOTSPOT` and `end_info_HOTSPOT` (boolean) are in the
  reference dictionary: the INFO flag `HOTSPOT`, "Variant is a
  hotspot" in the VCF header. In the 66-group tumor-only cohort 30
  records in 15 groups have it; no record of the other cohorts does.
  The table has 401 columns (399 before) in every cohort; no other row
  of the reference changed but the descriptions of the 15 `xs_*`
  counts (above).
- The INFO key `AF`, also defined in the VCF header, has no column: no
  record was seen to have it, so its form (one value or a list) is not
  known. A record that has it stops the run.
- The columns of a new key are written into
  `sv_cohort_filtered.columns.new.csv` at their place in the VCF
  header order. Until then a key that the first group does not use was
  put after the other columns of the breakend. The next run, with the
  key in the reference, puts it at its header place, so it stopped with
  the columns "in a different order" on every cohort after the new list
  was accepted. `svCohort.R` now puts the INFO and FORMAT columns in
  header order again after the groups are stacked. The order of the
  other columns did not change.
- The error message for a column difference is short and points to
  `sv_cohort_filtered.columns.FIX.txt` (see Column dictionary). Before,
  the message listed the differences itself, without the cause; it was
  only in the middle of the job log; and R cuts a message at 1,000
  characters, which could remove the sentence with the remedy.

#### Unused FORMAT keys and ALT forms (2026-12-31)

- A FORMAT key that the reference has a column for and that no record of
  a cohort uses gives empty `tumor_*` and `normal_*` columns. Until then
  only INFO keys, and the `normal_*` columns of a group without a
  normal, were added empty, and such a cohort stopped as `removed`.
  Test: one group with `REFPAIR` taken out of every record. Before, the
  run stopped with 4 `removed` columns; after, it completes with those 4
  columns empty and every other column as before, and every check of
  `checkSvCohort.R` is TRUE (jobs 3026469 and 3028535).
- An ALT that is not a breakend stops the run (see Events). Until then
  every ALT that does not start with A, C, G, T or N got orientation -1.
  Test, same jobs: ALT `<DEL>` put into one record of a copy of the same
  group. Before the change:

  | Record with ALT `<DEL>` | True orientation | Before |
  |---|---|---|
  | PASS | 1 | stopped, `without a matching ESVEE breakend.tsv row` |
  | PASS | -1 | completed, no message |
  | INFERRED | 1 | stopped, `LINX start differs from the VCF start` |
  | INFERRED | -1 | completed, no message |
  | PURPLE germline or ESVEE unfiltered VCF | 1 | completed, no message |

  So the comparison with ESVEE and LINX found only a wrong orientation,
  not a wrong ALT, and only for the events, not for the cross-sample
  sets. After the change all six runs stop and name the group, the
  record ID and the file.
- Every ALT of the somatic, germline and unfiltered SV VCFs of the six
  cohorts built so far has one of the six forms (job 3026221). One pair
  of records has the IUPAC code `R` in its inserted sequence.
- The six cohorts give the same table, dictionary and manifest as
  before, byte for byte, and every check is TRUE (jobs 3028070 to
  3028075).

### 1.5 `docs/scripts/spotCheckSvCohort.R`: spot check of the computed columns

```
Rscript --vanilla Prism/docs/scripts/spotCheckSvCohort.R OUT_DIR DB_DIR TRACK_DIR HMF_DIR [N]
```

Run it by hand after a build, as a job (about 9 minutes for the
defaults); `postOA.sh` does not run it. It needs `bcftools`
(`BCFTOOLS`, default `/admin/software/bcftools/bcftools-1.20/bin/bcftools`).

Step 4 rebuilds the source values from the table; it does not
recompute the columns Prism computes. This script recomputes them for
a random sample of events by a second method, written separately from
`svCohort.R` (a plain filter per breakend instead of interval
overlaps; `bcftools` instead of the R reader), and compares the result
with the TSV. It samples N events (default 300, any FILTER, fixed seed
20261122) and takes their breakends (the start, and the end of
two-breakend events). It exits with status 1 if any value differs, and
prints the differences.

| Check | Columns | Second method |
|---|---|---|
| `region_bed` | the 17 GIAB tracks and the ENCODE blacklist (18) | the BED rows with start < POS <= end |
| `region_labels` | ENCODE blacklist reason; RepeatMasker name, class, family (4) | the set of labels of the intervals that contain POS |
| `region_hmf` | `region_hmf_sv_prep_blacklist`, `region_hmf_unmap` (2) | the two files, with 1 added to the start of the `.bed` file only |
| `centromere` | `region_centromere_distance` (1) | the bases strictly between POS and the nearest centromere model interval of the chromosome (0 inside or adjacent) |
| `xs_breakend` | `xs_<set>_groups_exact`, `_w50`, `_group_list_w50`, `own_germline_*` (11) | every record of the three sets, read with `bcftools query` |
| `xs_pair` | `xs_pair_<set>_*` (6) | every `MATEID`-linked pair of the sets |
| `pop_breakend` | `<source>_w100_n`, `_max_af` (8) | every site of the source table |
| `pop_event` | `<source>_bp100_*`, `<source>_ro50_*` (32) | every site of the source table |

What it does not cover: the population checks start from the same site
tables as `svCohort.R`, so they check the matching, not the reduction
to sites (`popSvSites.sh`, checked by its record counts). Lists are
compared as sets.

**Several groups, exactly one with a normal.** 2026-12-31, three groups
of the 14-group cohort, one with a normal and two without (3,224
events). `postOA.sh` job 3028077: all 12 steps OK, every check of
`checkSvCohort.R` TRUE. Spot check, job 3028078: 300 events, 534
breakends, 32,388 values in 82 columns, every value equal. Counted over
every event: the `xs_germline_*` and `xs_pair_germline_*` counts are
empty for every event of the group with the only normal (nothing to
search) and never empty for the other two groups; `own_germline_*` is
the reverse; the `somatic` and `unfiltered` counts are never empty
(`xs_pair_*` and `end_*`: two-breakend events).

**Result.** 2026-12-30, with the rule for empty cross-sample counts
(section 1.4), 300 events in each cohort, every value equal:

- 14 groups, job 2807577: 480 breakends, 27,960 values in 82 columns,
  the same number per check as in the table below. The table it read is
  identical to that of `postOA.sh` job 2815072.
- One group, tumor-only, job 2807103: 545 breakends, 33,290 values in
  82 columns, on the table of job 2805746, made before the two
  `HOTSPOT` columns were added.

Job 2794940, 2026-12-30, on the table of `postOA.sh` job 2794927 (14
groups): 300 events, 480 breakends. Every value was equal: 27,960
values in 82 columns.

| Check | Columns | Values | Equal |
|---|---|---|---|
| `region_bed` | 18 | 8,640 | 8,640 |
| `region_labels` | 4 | 1,920 | 1,920 |
| `region_hmf` | 2 | 960 | 960 |
| `centromere` | 1 | 480 | 480 |
| `xs_breakend` | 11 | 5,280 | 5,280 |
| `xs_pair` | 6 | 1,080 | 1,080 |
| `pop_breakend` | 8 | 3,840 | 3,840 |
| `pop_event` | 32 | 5,760 | 5,760 |

The earlier results below were made before the BAM recount was removed
(section 1.4), when the script also checked its columns (`bam_own`:
recounted with samtools; `bam_others`: recomputed from the per-BAM
files).

Job 17138519, 2026-12-05, on the table of the 2026-12-05 build of the
second run of the cohort (`postOA.sh` job 17133318; log
`out/logs/other/spotCheck.17138519.out`; the same result as job
17123652 on the first build of that day): 300 events, 480 breakends, 40
of them recounted with samtools. Every value was equal: 33,840 values
in 97 columns.

| Check | Columns | Values | Equal |
|---|---|---|---|
| `region_bed` | 18 | 8,640 | 8,640 |
| `region_labels` | 4 | 1,920 | 1,920 |
| `region_hmf` | 2 | 960 | 960 |
| `centromere` | 1 | 480 | 480 |
| `xs_breakend` | 11 | 5,280 | 5,280 |
| `xs_pair` | 6 | 1,080 | 1,080 |
| `bam_others` | 12 | 5,760 | 5,760 |
| `bam_own` | 3 | 120 | 120 |
| `pop_breakend` | 8 | 3,840 | 3,840 |
| `pop_event` | 32 | 5,760 | 5,760 |

This table was built with the track readers of `svCohort.R` changed to
read every value as written (no `NA`, quote or trimming of spaces).
Before the build both readers were run on every track file
`svCohort.R` reads (the 18 BED tracks, RepeatMasker and the centromere
models, every column used): the values were identical in all 20 files.

Earlier results, on the first run of the cohort: job 13317208,
2026-11-23, on the table of job 13303561 (log `spotCheck.13317208.out`
in the project folder): 300 events, 458 breakends, 40 of them
recounted with samtools. Every value was equal: 31,772 values in 97
columns.

Job 13361310, 2026-11-23, on the 458-column table of job 13347029
(log `spotCheck.13361310.out`): the same seed, 300 events and 458
breakends, and the same result, every value equal (31,772 values in 97
columns; per-check counts as below). The columns added in job 13347029
(gene roles, fusion genes) are checked by `checkSvCohort.R`, not here.

| Check | Columns | Values | Equal |
|---|---|---|---|
| `region_bed` | 18 | 8,244 | 8,244 |
| `region_labels` | 4 | 1,832 | 1,832 |
| `region_hmf` | 2 | 916 | 916 |
| `centromere` | 1 | 458 | 458 |
| `xs_breakend` | 11 | 5,038 | 5,038 |
| `xs_pair` | 6 | 948 | 948 |
| `bam_others` | 12 | 5,496 | 5,496 |
| `bam_own` | 3 | 120 | 120 |
| `pop_breakend` | 8 | 3,664 | 3,664 |
| `pop_event` | 32 | 5,056 | 5,056 |

Two earlier runs failed because of errors in the spot-check script, not
in the table. Job 13304919 stopped when a helper was given integers
(it now converts to text first). Job 13314940 reported 11 of 40
`bam_tumor_split_n` values as 0 where the table is empty: the script
read the empty `end_id` of one-breakend events as a mate ID. Now it
reads it as missing, and the table's value (empty without a mate) is
confirmed.

## 2. `scripts/svReport.R`: the SV report

The SV report is the workbook people read about the somatic SVs:
one row per PASS event with the genes and fusions LINX gives it, four
evidence flags, and a high-confidence set (events with no flag), plus
a `genes` sheet that counts tumors over high-confidence and over all
PASS events, an `hc_fusions` sheet with one row per tumor and fusion for
the LINX fusions that are plausible from the DNA and high confidence or
that LINX reports, and a `recurrent_gene` sheet that counts tumors per fusion
partner gene. It reads the SV table of section 1
(`res/prism/db/sv_cohort_filtered.parquet`), `samples.tsv` next to it
(the number of groups and normals), and the Ensembl data
cache and known fusion file LINX used (found from LINX's task scripts
in `OA_DIR/logs/<group>/`) for gene biotypes, bands and transcript
positions, and writes
`res/prism/sv/prism_sv_report.xlsx` and `prism_sv_events.csv`:

```
Rscript --vanilla Prism/scripts/svReport.R [DB_DIR] [OUT_DIR] [OA_DIR]
```

Its full description is a document of its own, `SV_REPORT.md`: why it
exists, every sheet and column, the four flags with their exact
definitions and the SV table columns behind them, the LINX rules behind
the gene and fusion columns (checked in the LINX code at `linx-v2.3.1`),
the checks, the issues met building it, and the results of this run.
Keep the two in step: a change to `svReport.R` changes `SV_REPORT.md`.

Two exceptions to the project rule, both user decisions of 2026-11-23
and both limited to summary sheets (`events_all` keeps every PASS event
and every LINX fusion of it):

- LINX fusions whose 5' and 3' breakends are in the same gene join two
  parts of one gene (intragenic rearrangements, which the user treats
  as cryptic splice products), not two genes. They are left out of the
  fusion sheet, now `hc_fusions`, and of the gene fusion counts
  (102 fusions on 107 events in this run, counted in the `rule` sheet).
- The `genes` sheet lists genes with 2 or more tumors in at least one
  count.

Three more, user decisions of 2026-12-05, also limited to the summary
sheets (`recurrent_gene`, added 2026-12-10, lists fusion partner
genes of any biotype): protein-coding genes only, a gene being protein-coding if the
Ensembl biotype of its canonical transcript in LINX's Ensembl data
cache is protein_coding. `genes` lists protein-coding genes only;
the fusion sheet lists fusions with at least one protein-coding partner
and gives the cytoband of each partner (`band_5p`, `band_3p`, written
`14q32.33`); `events_hc` lists the high-confidence events with a
protein-coding gene in a gene column.

User decision of 2026-12-09 (the sheet was replaced on 2027-01-01, see
below; its columns were kept): the fusion sheet is `fusion_events`, one
row per LINX fusion per tumor (a `fusion.tsv` row), with LINX's
`phased`, `join_type` (what the joined transcript would encode, from
LINX's `breakend.tsv` `codingType` of the two transcripts and
`phased`: `coding_in_frame`, `coding_exon_skipping`,
`coding_out_of_frame`, `promoter_swap`, `after_5p_stop`, `enhancer`,
`other`), the transcripts and fused exons, the break positions, and the
SV event(s) behind it with their `sv_type`, `tumor_fragments` and
`high_confidence`; for a fusion made by two SVs these are one value per
SV joined with `:` (event keys with `;`), 5' SV first. Definitions:
`SV_REPORT.md` sections 5.6 and 7.

User decision of 2026-12-10: the first sheet is `recurrent_gene`, one
row per fusion partner gene of `fusion_events` (any biotype) with the
number of tumors in which it is in a `coding_in_frame` fusion
(`tumors_coding_in_frame`) and in any fusion (`tumors_all`), each gene
counted once per tumor, and the tumors behind each count; genes with 2
or more tumors in at least one count (`SV_REPORT.md` section 7).

User decisions of 2027-01-01: the fusion sheet is `hc_fusions`, with the
columns of `fusion_events`. A LINX fusion is on it if

- (a) its two genes are different and (b) at least one is
  protein-coding, and
- either (r) LINX reports it (`fusion.tsv` `reported` TRUE),
- or (c) at least one of its SVs is a high-confidence event and (d) it
  passes the checks LINX makes before it reports a fusion. d is not
  applied to enhancer fusions, which have no fused transcript.

The checks of d are those of `FusionReportability.determineReportability`
(`linx-v2.3.1`) with the limits for a fusion that is not a known pair, for
every gene: in frame, no exon skipped, the 3' break at most 10,000 bases
in front of the 3' transcript, no single breakend, transcripts not
interrupted by another SV of the chain, at most 4 chain links, the 3'
transcript not nonsense-mediated decay, and not both breaks of a chain in
one intron of the 5' transcript. Differences from LINX:

- LINX's first condition, a gene on Hartwig's known fusion lists, is not
  used;
- LINX's wider limits for known pairs and high impact genes are not used
  (r keeps the fusions LINX reports);
- LINX's protein domain check is not made (user decision);
- LINX writes one fusion per SV or pair of SVs, chosen by a score that
  does not use the distance to the gene, so a fusion that would pass can
  be missing from `fusion.tsv`. LINX is not rerun with other lists (user
  decision).

This selects the rows of a summary sheet; nothing is removed from
`events_all`. Its column `fusions` has every LINX fusion of the event.
Two new columns divide them: `hc_fusions` (on the sheet) and
`not_hc_fusions` (not on it, each with every reason that applies).
`high_confidence` of a fusion is one value, TRUE if at least one of its
SVs is a high-confidence event (before, one value per SV).
`recurrent_gene` has the new columns `tumors_hc` and `samples_hc`, the
tumors with an `hc_fusions` row of the gene, and `tumors_hc_fusion` of
`genes` now counts the same. The run stops if its checks of d differ from
LINX's own `reportableReasons` where LINX used the same limits, or if a
fusion name of an event is not in exactly one of the two columns. Full
rule, reason codes and checks: `SV_REPORT.md` sections 7 and 9.

The high-confidence set follows the project rule: it is a column
(`high_confidence`, with `n_flags` and the four `flag_*` columns), and
the `events_all` sheet keeps every PASS event. The flag rule is the
user's decision of 2026-11-23, changed on 2026-12-30: `flag_own_normal`
and the BAM part of `flag_other_patients` were removed with the BAM
recount, and in a cohort of one group `flag_other_patients` is not
defined (empty) and the rule uses the other three flags (section 1.4).

**Result.** 2027-01-01, test job 3318511, the first report with
`hc_fusions`, on the SV table of a run with 15 groups (9 with a normal;
built 2026-12-31): 22,229 PASS events, 10,741 high confidence,
`events_hc` 7,711 events, `genes` 3,395 genes, `recurrent_gene` 499
genes (35 in 2 or more tumors by `tumors_hc`). Of 2,456 LINX fusions,
2,351 pass a and b. Of those, 2,324 are not enhancer fusions: 658 pass d
and 416 pass c and d. 12 of the 27 enhancer fusions pass c. 6 are
reported by LINX, 3 of them on the sheet by r alone. `hc_fusions` has 431
rows: 267 coding_in_frame, 137 promoter_swap, 14 after_5p_stop, 12
enhancer, 1 coding_exon_skipping; 23 are made by two SVs. In a cohort of
one tumor: 309 of 1,626 LINX fusions. Both checked with separate code
from LINX's own tables and against the report of the commit before the
change (`SV_REPORT.md` section 9).

**Result with four flags, before `hc_fusions`.** 2026-12-30, `postOA.sh`
job 2794927 (14 groups, another run), the first report with four flags:
20,190 PASS events, 8,839
high confidence (no flag). Flags set, and set alone: region 5,171 and
2,617, LINX ARTIFACT 5,101 and 3,634, other patients 3,356 and 1,639,
population 1,213 and 469 (`SV_REPORT.md` section 6.6). `events_hc` has
6,286 events, `genes` 3,252 genes, `fusion_events` 2,044 fusions and
`recurrent_gene` 468 genes. Compared with the last report with five
flags, only the columns that depend on the flags differ (`SV_REPORT.md`
section 9).

**Earlier results.** 2026-12-05, on the table of `postOA.sh` job
17133318 (second run of the cohort; report job 17133323, log
`out/logs/other/prismReports.17133323.out`; the same counts as job
17123653 on the first build of that day, and as the workbook of job
18420342 of 2026-12-10), with the five flags of that time: 20,190 PASS
events, 8,697 high confidence (no flag); flags set: region 5,171, LINX
ARTIFACT 5,101, other patients 3,664, population 1,213, own normal 28.
With the protein-coding selection (report job 17131458): `events_hc`
6,211 events, `genes` 3,252 genes, `fusions_real` 2,034 fusions; checked
against the workbook before the change, nothing else differs. On
2026-12-07 the fusion sheet was renamed `putative_fusions` (user
decision; report job 17556318): every sheet and the events CSV equal to
the workbook before, apart from the name and the glossary description of
`name` (`SV_REPORT.md` section 9). LINX fusions are predicted from the
DNA with no reading frame requirement (`LINX_FUSION_DEFS.md`). On
2026-12-09 the fusion sheet was replaced by `fusion_events` (user
decision; report job 18229522): 2,044 rows, the (tumor, name) pairs of
the sheet before; every value checked against LINX's `fusion.tsv` and
`breakend.tsv` and the `events_all` sheet, the other sheets and the
events CSV unchanged (`SV_REPORT.md` section 9). By `join_type`: 616
coding_in_frame, 757 coding_exon_skipping, 72 coding_out_of_frame, 449
promoter_swap, 132 after_5p_stop, 18 enhancer. On 2026-12-10
`recurrent_gene` was added (user decision; report job 18420342): 468
genes, 78 of them in 2 or more tumors with a coding_in_frame fusion;
recomputed with separate code, the other sheets and the events CSV
unchanged (`SV_REPORT.md` section 9).

**Review.** 2026-11-25, on the first run of the cohort (12,216 PASS
events; not redone on the current run): every sheet recomputed from the
TSV copy of the table with separate code and compared with the
workbook, no cell different. Checks added to `svReport.R` for a missing column, a missing
FILTER value, the LINX transcript lists and the fusion entries
(`SV_REPORT.md` section 9); the workbook is unchanged. The same review
measured what "no flag" does not cover (`SV_REPORT.md` section 6.7):
the BAM recount finds no split read in the event's own tumor for 4,940
of the 10,145 two-breakend PASS events; 1,051 high-confidence
two-breakend events share one breakend with another group's calls; and
1,395 of the 1,883 high-confidence translocations are in the four
groups PURPLE fits at purity 0.18 to 0.21.

## 3. `scripts/orangeSvReport.R`: the ORANGE SV report

ORANGE's JSON (`out/<group>/orange/<sample>.orange.json`) lists the
pipeline's own short list of SVs: LINX fusions with `reported` true,
and somatic and germline LINX breakend rows with `reportedStatus`
REPORTED (ORANGE 5.0.1 source, `LinxDataLoader`,
`LinxBreakendInterpreter`). ORANGE tests no SV FILTER value; its SVs
are the ones LINX analyzed (somatic PASS and INFERRED, germline PASS
and PON). This script collects those records of every sample, with the
ORANGE fields unchanged, places each on its SV table event (by sample
and LINX `svId`; fusions through their LINX `fusion.tsv` row) and adds
the event's FILTER and its SV report flags and `high_confidence`. It
writes `res/prism/sv/orange_sv_report.xlsx`:

```
Rscript --vanilla Prism/scripts/orangeSvReport.R [OUT_DIR] [DB_DIR] [SV_DIR]
```

Run it after `svReport.R`. It stops if the JSON records are not exactly
the LINX rows the ORANGE code selects, if a record cannot be placed on
its event, or if `prism_sv_events.csv` does not hold the PASS events of
the SV table. In a cohort without a matched normal it reads no germline
table (step 1 writes none), and sheet `germline_breakends` has no rows.
Full description: `SV_REPORT.md` section 13.

**Result.** 2026-12-05, on the table of `postOA.sh` job 17133318
(report job 17133323): 13 fusions on 13 PASS events (5 high
confidence), 281 somatic breakend records on 271 PASS events (154 high
confidence), 2 germline breakends; no record on an INFERRED or PON
event. The same counts on 2026-12-30 with four flags (`postOA.sh` job
2794927).

## 4. `scripts/orangeCnvReport.R`: the ORANGE CNV report

ORANGE's JSON lists the pipeline's own short list of copy number
events (ORANGE 5.0.1 source, `PurpleDataLoader`, `PurpleInterpreter`,
`GermlineGainDeletionFactory`):

- `purple.somaticGainsDels`: PURPLE somatic driver catalog rows of type
  AMP, PARTIAL_AMP, DEL, HET_DEL or LOH that are not NOT_REPORTED and
  have a `cnv.gene.tsv` row of the same gene and transcript;
- `purple.germlineGainsDels`: REPORTED germline catalog rows with their
  `germline_amp_del.tsv` rows and a `cnv.gene.tsv` row (groups with a
  normal only);
- `purple.armCopyNumberAbberations`: arms of `chromosome_arm.tsv` whose
  mean copy number is above 1.25 or below 0.75 x the expected ploidy.

This script collects those records of every sample, with the ORANGE
fields unchanged, and adds the PURPLE values each was built from (the
`cnv.gene.tsv` row of the gene, the `germline_amp_del.tsv` rows, the
arm's mean copy number), plus the driver gene panel PURPLE used (sheet
`driver_gene_panel`). Its somatic records are the rows of the Prism
CNV report (section 5) with `in_orange_report` TRUE. It writes
`res/prism/cnv/orange_cnv_report.xlsx`:

```
Rscript --vanilla Prism/scripts/orangeCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
```

It stops if the JSON records are not exactly the PURPLE rows the ORANGE
code selects, or if any ORANGE value except the expression fields
(`tpm`, `tpmPercentile`, `tpmFoldChange`) and `plotFilename` differs
from the value ORANGE's rule gives from the PURPLE files. In a cohort
without a matched normal it reads no germline file, sheet
`germline_gains_dels` has no rows and the germline counts are empty
(user decision of 2026-12-30, section 1.4). Full description, with
PURPLE's copy number driver rules (checked at `purple-v4.4`):
`CNV_REPORT.md`.

**Pseudoautosomal genes left out** (user decision of 2026-12-05). After
those checks, every somatic and germline gain/deletion record of a gene
with any base of any `cnv.gene.tsv` transcript in PAR1 or PAR2 is left
out, in every sample. Regions (GRCh38): chrX and chrY 10,001 to
2,781,479 (PAR1); chrX 155,701,383 to 156,030,895 and chrY 56,887,903
to 57,217,415 (PAR2). Reason: PURPLE 4.4 gives all of chrX one germline
copy in a male, these regions included, so their copy number cannot be
called reliably (`SV_CNV_ISSUES.md` 1.2). On the driver panel this
concerns CRLF2 and PPP2R3B; sheet `driver_gene_panel` marks them
(`par_gene`), and sheet `about` (`par_genes`) gives the rule and the
number of records left out. Arm records are kept. Details:
`CNV_REPORT.md` 3.6.

**chrX and chrY of tumors without a normal left out** (user decision
of 2026-12-11). After the PAR step, the somatic gain/deletion records
and the arm records on chrX or chrY of every tumor without a matched
normal are left out. Reason: both sex calls of such a tumor come from
the tumor alone, and the calls on chrX and chrY depend on the sex
(the halved chrX amplification threshold, LOH and DEL on a male's
single copy, the expected ploidy of the arms); the user does not want
an uncertain sex call mixed with real events. Tumors with a normal keep
these records, except those of PAR genes. Germline records exist only
for tumors with a normal. Sheet `about` (`xy_without_normal`) gives the
rule and the counts. Details: `CNV_REPORT.md` 3.7.

**Result.** Second run of the cohort, report of 2026-12-12: 77 somatic
records (AMP 23, PARTIAL_AMP 12, DEL 32, LOH 10) in 9 of 14 samples,
after 6 records of PAR genes (the CRLF2 AMP or PARTIAL_AMP records of
6 samples) and 8 chrX records of tumors without a normal were left out;
36 germline records in 5 of 8 samples with a normal, all germline
amplifications, which PURPLE 4.4 types GERMLINE_DELETION; 133 arm
records (76 GAIN, 57 LOSS), after 7 chrX and chrY records of tumors
without a normal were left out.

## 5. `scripts/prismCnvReport.R`: the Prism CNV report

The somatic copy number events of every gene in every tumor, by
PURPLE's own rules, without the driver selection of PURPLE and ORANGE
(user decisions of 2026-12-05). The script reads PURPLE's primary
files, not the ORANGE JSON.

```
Rscript --vanilla Prism/scripts/prismCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
```

It writes `res/prism/cnv/prism_cnv_report.xlsx` (sheets `genes`,
`events_hc`, `arms`, `samples`, `all_events`, `about`,
`glossary`) and `prism_cnv_gene_events.csv` (sheet `all_events`).

Definitions (PURPLE 4.4, `AmplificationDrivers`, `DeletionDrivers`,
read at `purple-v4.4`), for every row of `cnv.gene.tsv` (one per gene
and transcript) of every tumor:

- AMP: minimum copy number above ploidy x 3, the threshold halved on
  chrX if `purple.qc` `AmberGender` is MALE; PARTIAL_AMP: only the
  maximum above it; failing both, the same test at 0.85 x the
  threshold gives the type with `amp_candidate` TRUE.
- DEL: minimum copy number below 0.5; HET_DEL (chr1 to chr22): minimum
  / ploidy below 0.6; LOH: neither, and minimum minor allele copy
  number below 0.5. An amplification type and a deletion type can both
  be given to one gene.
- 3 and 0.6 are the panel's `amplificationRatio` and
  `hetDeletionThreshold`, the same for all 514 panel genes; they are
  used for every gene.

What PURPLE and ORANGE select, and what this report does instead:

- PURPLE applies the rules to the 514 driver panel genes only; here
  they are applied to every gene.
- PURPLE drops records without SV support in tumors with QC status
  WARN_DELETED_GENES or WARN_HIGH_COPY_NUMBER_NOISE; `all_events` keeps
  them and marks them (`purple_qc_rule`: `not applied`, `met`, `not
  met`); `events_hc` and `genes` leave them out.
- ORANGE lists only REPORTED rows (the panel reports that type for the
  gene); here every row is kept and ORANGE's are marked
  (`in_orange_report`).
- No germline copy number (germline reporting can need IRB approval).
- Rows of the 40 genes in PAR1 or PAR2 are left out (section 4).
- Then the chrX and chrY rows, genes and arms, of tumors without a
  matched normal are left out (section 4; user decision of
  2026-12-11). `male_sex_chromosome` rows are therefore all from
  tumors with a normal.

Added columns: `gene_biotype` (the Ensembl biotype of the gene's
canonical transcript, from the Ensembl data cache PURPLE used,
`ensembl_trans_exon_data.csv`), `male_sex_chromosome` (chrX and chrY
rows of a tumor AMBER calls male, where one germline copy makes every
gene that is not DEL an LOH), `in_driver_panel`, `in_purple_catalog`,
`in_orange_report`, `purple_qc_rule`, `amp_candidate`,
`amp_threshold`, `min_copy_number_over_ploidy`, `sample_ploidy`,
`has_normal`, `amber_gender`, `purple_gender`, `purple_qc_status`.

Sheets (user decisions of 2026-12-05):

- `events_hc`, the main event table: the rows of `all_events`
  of genes with `gene_biotype` protein_coding, with event AMP above
  the threshold (no `amp_candidate`) or DEL, that PURPLE's QC rule
  keeps. PARTIAL_AMP, candidates, HET_DEL, LOH, other genes and the
  records the QC rule drops are in `all_events` only. Ensembl's
  protein_coding includes some readthrough genes (named
  `GENE1-GENE2`) and a few genes with LINC names; they are kept.
  Immunoglobulin and T-cell receptor gene segments have their own
  biotypes and are not included.
- `genes`, first in the workbook: one row per gene of
  `events_hc`, sorted by `total_count`, high to low. `total_count`
  is the number of distinct tumors with AMP or DEL of the gene,
  `amp_count` and `del_count` the tumors with each (no tumor has both
  for one gene; checked), and `with_normal` is `n/m`: n of the m
  tumors have a matched normal. No tumor-count cutoff. In `genes` and
  `events_hc` the band carries the chromosome (`1p36.33`) and there is
  no `chromosome` column.
- `all_events`: every record of every gene and type, except those
  left out as above.
- `arms`: every `chromosome_arm.tsv` row with ORANGE's GAIN/LOSS call
  on the arm's mean, except chrX and chrY of tumors without a normal.

Check on every run: for the panel genes, the records the rules keep
must be exactly the copy number rows of PURPLE's somatic driver
catalog, with the same likelihood, reportedStatus and copy numbers, or
the run stops. On 2026-12-05 the script was run on 10 changed copies
of its inputs, each of which it rejected at the check meant for it,
and on an unchanged copy, which ran through; a separate script found
the `in_orange_report` rows equal to the ORANGE CNV report's 85
somatic records and the `orange_call` arms equal to its 140 arm
records, recomputed the types of 2,000 random rows per tumor with no
difference, found every `gene_biotype` equal to the Ensembl data's,
and rebuilt `events_hc` and the counts of `genes` with no
difference. After the chrX and chrY rule the rerun of 2026-12-12 was
compared with that output: every remaining row was unchanged, every
row gone was a chrX or chrY row of a tumor without a normal, and the
`in_orange_report` rows and `orange_call` arms still equal ORANGE's 77
somatic and 133 arm records. Full description: `CNV_REPORT.md`
section 5; what it leaves open: `SV_CNV_ISSUES.md` section 1.

No report combines SV and copy number by gene: the unified SV + CNV
report (`scripts/svCnvReport.R`) was removed on 2026-12-05; it is in
the git history before that date.

**Result.** Second run of the cohort, report of 2026-12-12: 942
catalog rows reproduced; 97,429 rows (AMP 6,121, 2,924 of them
`amp_candidate`; PARTIAL_AMP 818, 507; DEL 6,200; HET_DEL 32,613; LOH
51,677) after 658 rows of PAR genes and then 9,134 chrX and chrY rows
of the 6 tumors without a normal were left out; 37,384 rows `not met`,
in 7 tumors; 11,453 `male_sex_chromosome` rows; 572 arms, 133 with an
ORANGE call. `events_hc`: 2,616 rows (AMP 1,046, DEL 1,570), 2,339
of them from the 6 tumors without a matched normal; `genes`: 2,345
protein-coding genes, 261 with 2 or more tumors, at most 4.

## 6. `scripts/orangeSnvReport.R`: the ORANGE SNV report

The small variant records (SNVs, MNVs, indels) of every ORANGE JSON,
with the fields as ORANGE wrote them, checked against the PURPLE files
they are built from.

```
Rscript --vanilla Prism/scripts/orangeSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
```

It writes `res/prism/snv/orange_snv_report.xlsx` (sheets
`somatic_variants`, `mutation_drivers`, `driver_gene_panel`,
`samples`, `about`, `glossary`).

Definitions (ORANGE 5.0.1, `PurpleDataLoader`, `PurpleInterpreter`,
`PurpleVariantFactory`, read at `orange-v5.0.1`):

- `somaticVariants`: the records of PURPLE's somatic VCF with FILTER
  PASS and the INFO flag REPORTED, on chr1 to chr22, chrX, chrY, with
  a tumor read count above 0.
- `somaticDrivers`: the somatic driver catalog rows that are not
  NOT_REPORTED; the report lists the MUTATION rows.
- Every field of every record is recomputed from the VCF record, the
  catalog, `purity.tsv` and the SAGE plot file names
  (`SNV_REPORT.md` 2.1); the run stops on any difference
  or on a record that is not exactly one of these.
- No germline records (user decision of 2026-12-07: germline reporting
  needs IRB approval); ORANGE's `germlineVariants` and
  `germlineDrivers` are not read.

**Result.** 2026-12-07, second run of the cohort: 107 somatic variant
records and 101 MUTATION driver records (likelihood method DNDS 86,
BIALLELIC 9, HOTSPOT 6), every field equal to the recomputed value.

## 7. `scripts/prismSnvReport.R`: the Prism SNV report

The somatic variants that change a protein, in every tumor, without
the driver selection of PURPLE and ORANGE (user decisions of
2026-12-07). The script reads PURPLE's primary files, not the ORANGE
JSON.

```
Rscript --vanilla Prism/scripts/prismSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
```

It writes `res/prism/snv/prism_snv_report.xlsx` (sheets `genes`,
`events_hc`, `samples`, `about`, `glossary`) and
`prism_snv_events.csv` (sheet `events_hc`).

Definitions:

- Rows: PASS records of PURPLE's somatic VCF whose canonical coding
  effect (PAVE `IMPACT`) is MISSENSE (missense and inframe),
  NONSENSE_OR_FRAMESHIFT or SPLICE, in genes whose canonical transcript
  has Ensembl biotype protein_coding (the Ensembl data cache PAVE used,
  `ensembl_trans_exon_data.csv`).
- `driver`: PURPLE's REPORTED flag, which marks exactly the variants
  ORANGE lists. PURPLE 4.4's rule (`SomaticStream`,
  `SomaticVariantDrivers`, `ReportablePredicate`, read at
  `purple-v4.4`): a PASS variant of a panel gene that reports somatic
  variants, a hotspot or with a protein-changing canonical effect or a
  canonical splice region, and with a hotspot the panel reports or an
  effect of a type the panel reports for the gene; plus phased
  variants (`SNV_REPORT.md` section 1).
- `driver_likelihood`, `driver_likelihood_method`: from the somatic
  driver catalog MUTATION row of the gene's canonical transcript.
- `variant_class`: PURPLE's `DriverImpact` from the variant type and
  canonical coding effect.
- Tumors without a matched normal are kept; `somatic_likelihood` is
  PURPLE's `SOM_LH`. No germline variants and no values of the normal
  sample.
- `genes`: per gene of `events_hc`, the distinct tumors with a row
  (`total_count`), with a driver row, and with each variant class;
  the rows; `with_normal` as `n/m`. No tumor-count cutoff.
- `purity_adjusted_vaf`: PURPLE's `PURPLE_AF` as written, not capped.
  PURPLE 4.4 (`PurityAdjuster.purityAdjustedVAF`, called from
  `SomaticPurityEnrichment`) computes VAF x (p x CN + N x (1 - p)) /
  (p x max(CN, 0.001)), with VAF the tumor's observed allele
  frequency, p the purity, CN PURPLE's tumor copy number at the
  variant and N the chromosome's normal copy number (about 2 on
  autosomes): the fraction of the tumor's copies that carry the
  variant, expected between 0 and 1. It exceeds 1 when the reads show
  more of the variant than tumor cells alone explain (frequent at low
  purity, since the signal is divided by p) and reaches the tens to
  thousands where CN is near or below 0. PURPLE then sets
  `variant_copy_number` to max(0, value x CN). This run: 709 of 2,721
  rows above 1 (697 from tumors without a matched normal), 20 above
  10, 12 rows with CN at or below 0 (`SNV_REPORT.md` section 3.7).

Check on every run: the REPORTED flag of every PASS record of every
tumor, and every MUTATION row of the somatic driver catalog (rows,
reportedStatus, likelihood method, counts, biallelic, isCanonical,
category, fixed likelihoods), must equal what PURPLE 4.4's rules give
from the VCF and the panel, or the run stops. On 2026-12-07 both SNV
scripts were run on 10 changed copies of their inputs, each of which
they rejected at the check meant for it, and on an unchanged copy,
which ran through; the phased rule had no case in this run. A
separate script (bcftools, biotype by gene name, drivers from the
ORANGE JSON) rebuilt every row and value of `events_hc` and every
count of `genes` and `samples` with no difference.

**Result.** 2026-12-07, second run of the cohort: REPORTED reproduced
for every PASS record (6,776 to 162,851 per tumor) and 115 catalog
rows reproduced. `events_hc`: 2,721 rows (MISSENSE 2,382, NONSENSE
119, FRAMESHIFT 95, INFRAME 46, SPLICE 79), 2,247 of them from the 6
tumors without a matched normal; 107 with `driver` TRUE, all of
ORANGE's variants. 34 protein-changing variants of genes that are not
protein_coding left out. `genes`: 2,322 genes, 254 with 2 or more
tumors, at most 6.

## 8. `scripts/xlsxWidths.R`: column widths of the workbooks

The six report scripts above and `cohortReport.R` set the column widths
of their workbooks with one function, `column_widths(df, filter)`. It
changes only how a sheet looks, never a value. A width is the larger of

- the bold header, plus 3 units on a sheet with filter buttons, else
  plus 1.5;
- the widest value of all rows, plus 1.5;

and at most 60 units; a wider column is cut off on screen (the cell
still holds the whole value). One unit is the width of a digit in the
base font, Arial 10. Text is measured with the metrics of Helvetica,
which are those of Arial. A number is measured as a cell of format
General shows it: at most 11 characters with the decimal point
(`1.697168831`), or scientific notation. `openxlsx` adds 0.71 to every
width when it saves the file. A column of a type with no display rule
(a date, for example) stops the run.

Widths that are fixed instead: 100 for the wrapped text column of
`about`, `rule` and `glossary`, 12 for the six gene list columns of
`events_hc` and `events_all` in the SV report, and every column of
`manifest` and `glossary` in the cohort report (`TEXT_WIDTHS`).

User decision of 2027-01-01: these rules, after the user opened test
copies of the seven workbooks in Excel for Mac and confirmed the fit.
They replace `openxlsx`'s automatic widths and two rules based on
character counts, which cut off headers and values.
