# Changelog

Versions follow [Semantic Versioning](https://semver.org). Each run
writes the Prism version (`git describe`) on the `PRISM=` line of its
log.

## Unreleased

### Changed

- `prism_sv_report.xlsx`: the sheet `fusion_events` is replaced by
  `hc_fusions` (user decisions of 2027-01-01). It lists the LINX fusions
  of two genes, at least one protein-coding, that LINX reports, or that
  are high confidence and pass the checks LINX makes before it reports a
  fusion, without LINX's condition that a gene is on Hartwig's known
  fusion lists. Same columns. 431 of 2,351 fusions in a cohort of 15
  groups, 309 of 1,615 in a cohort of one tumor. Rule:
  `docs/SV_REPORT.md` section 7.
  - `high_confidence` on the fusion sheet is one value, TRUE if at least
    one of the fusion's SVs is high confidence. It was one value per SV.
  - `events_all`, `events_hc` and `prism_sv_events.csv` have two new
    columns after `reported_fusions`: `hc_fusions`, and `not_hc_fusions`
    with the reasons for each fusion that is not on the sheet. Code that
    reads the CSV by column position must be changed.
  - `recurrent_gene` has the new columns `tumors_hc` and `samples_hc` and
    is sorted by `tumors_hc` first.
  - `tumors_hc_fusion` of `genes` counts the tumors with an `hc_fusions`
    row of the gene. It counted the tumors with a high-confidence event
    in any fusion of the gene. `hc_events` follows it.
  - `svReport.R` stops if its checks differ from LINX's own reasons, where
    LINX used the same limits.

### Fixed

- Headers and values were cut off in the columns of all seven report
  workbooks. The widths now come from `column_widths()` in the new
  `scripts/xlsxWidths.R`, which measures the bold header, with room for
  the filter button, and every value of every row, up to 60 units
  (`docs/prism_methods.md` section 8). Only the widths change: all
  seven reports were rerun and every cell compared with the delivered
  workbooks, and the fit was confirmed in Excel for Mac (2027-01-01).
- `cohort_report.FIX.txt` printed a wrong Prism path if the path held a
  space.

### Known limits

- The `sbatch` commands printed in `cohort_report.FIX.txt` do not quote
  paths. Add the quotes if a path holds a space.
- Workbooks written before this fix keep their widths until
  `postOA.sh` is run again.
- A fusion LINX discarded in favor of another one of the same SV is not
  on `hc_fusions`, even if it would pass the rule; LINX does not write it
  (`docs/SV_REPORT.md` section 7).

## v1.2.1 (2027-01-01)

Fixes a stop at PURPLE on tumors with very many copy number segments.
The post-processing, the pipeline and the pinned versions are unchanged
from v1.2.0.

### Upgrade from v1.2.0

- `conf/iris.config` now needs the environment variable `PRISM_DIR`, the
  absolute path of the Prism folder. `runOncoanalyser.sh` sets it. Set
  it yourself only if you call `nextflow run` by hand with this config
  for a run that includes PURPLE.

### Fixed

- PURPLE failed on a tumor with more than 25,000 copy number segments,
  the limit of Circos, which draws its plot. The limit is now 100,000:
  `conf/iris.config` mounts `conf/circos_housekeeping.conf` into the
  PURPLE container. Tested with a full run on a tumor with 25,414
  segments (2027-01-01), before the fix was merged with v1.2.0.

### Known limits

- A tumor with more than 100,000 copy number segments is above the new
  limit too. Raise `max_points_per_track` in
  `conf/circos_housekeeping.conf`.
- The fix was tested before it was merged with v1.2.0. The merged
  version has not had a pipeline run.
- The known limits of v1.2.0 still apply.

## v1.2.0 (2026-12-31)

Runs the whole post-processing in one job, `postOA.sh`, on any cohort:
one group or many, with or without matched normals, with or without
fusions. Removes the BAM read counts and the columns and flag built on
them. Fixes the stops at VIRUSBREAKEND, the loss of running tasks after
a last failure, and SLURM's `TMPDIR` errors. The pipeline and the pinned
versions are unchanged from v1.1.0.

### Upgrade from v1.1.0

- Run `00.SETUP.sh` again: it now checks the image cache for the gridss
  image and builds it if it is missing.
- Run `postOA.sh` again on existing projects before comparing them with
  new ones: the SV table has other columns and the SV report counts more
  events as high confidence (see Removed).
- `postOA.sh` replaces the separate runs of `qcCohort.sh`,
  `cohortReport.sh`, `bamEvidence.sh` and the six report scripts. The
  Python package `pysam` is no longer needed.
- Code that reads the SV table or the SV report must not expect the
  `bam_*` columns, `flag_own_normal` or `normal_split_reads`, and must
  accept empty `xs_*` counts and an empty `flag_other_patients`.
- `res/prism/db/bam_evidence/` of earlier builds is not used. No script
  removes it.

### Added

- `runOncoanalyser.sh` warns about a second samplesheet in a project
  folder. The first run saves a copy as `oncoanalyser_input.run.csv`; a
  later run whose samplesheet differs from it in any way prints a
  warning and proceeds (user decision 2026-12-31). Its groups go to the
  same `out/`, as before. In a folder with `out/` from an earlier Prism
  version there is no copy to compare with: the script says so, saves
  the current samplesheet and runs.
- `scripts/buildSifImage.sh`: SLURM job that builds a Singularity image
  from a Docker image and puts it in the image cache. `00.SETUP.sh`
  submits it for the gridss image (see Fixed).
- `docs/OUTPUT.md`: every output file of the pipeline and of
  post-processing, what it holds and where it is described.
- `docs/scripts/testSamplesheetWarning.sh`: tests the samplesheet
  warning of `runOncoanalyser.sh` with a stub Nextflow.

### Changed

- `postOA.sh` runs the whole post-processing in one job of 12 steps:
  `qcCohort.sh`, `cohortReport.sh`, `postOA.R`, `svCohort.R`,
  `tsvToParquet.py`, `checkSvCohort.R` and the six reports. A step runs
  if the steps it needs succeeded; a failed step does not stop the
  others. The job ends with one status line per step, with the number of
  unexpected warning lines if there are any, then the last 10 lines of
  output of each failed step, and fails if any step failed or was
  skipped. Warnings change neither the status of a step nor the exit
  code. New option `-m MANIFEST` (for `cohortReport.sh`). It asks for
  `cpushort,cmobic_short`, 2 hours, 4 CPUs and 16 GB; the longest run so
  far (66 groups) took 22 minutes, and the most memory used was 6.3 GB.
- The SLURM logs of `postOA.sh`, `qcCohort.sh` and `cohortReport.sh` are
  moved to `out/logs/other/` only if the job succeeded. A failed job
  leaves its log in the project folder, where it shows the failure.
- `scripts/cohortReport.R` stops, and writes no report, if a sample has
  no Virus Interpreter file (user decision 2026-12-31). Before, such a
  sample was skipped without a message and got `ebv` FALSE, as if no
  virus had been found. `res/prism/cohort/cohort_report.FIX.txt` names
  the groups and the files and gives the commands to fix it.
- `scripts/makeOncoanalyserInput.R` accepts FASTQ folders whose name
  has no IGO id, such as hSieve output: the library ID is then the
  `sample_id`, and the flowcell is read from the first read name in
  the R1 file. It also accepts any three-digit FASTQ chunk number
  (`*_R1_NNN.fastq.gz`), not only `001`. Folders with an IGO id are
  read as before.
- SV table: 401 columns (458 in v1.1.0). 60 `bam_*` columns are gone
  (see Removed) and three are new:
  - `esvee_bnd_AssemblyInfo`, one value per event (see Fixed); the
    description of `info_ASMINFO` changed with it;
  - `start_info_HOTSPOT` and `end_info_HOTSPOT`, the INFO flag
    `HOTSPOT` of PURPLE's SV VCF, empty where no record has it. A cohort
    with the flag stopped `svCohort.R`.
- SV table: a count of other groups (`xs_*`, `xs_pair_*`) is empty when
  there was no other group to search, and 0 only when a search found
  nothing. In a cohort of one group every such count was 0 and is now
  empty; so are the germline counts of the only group with a normal.
- SV report: in a cohort of one group `flag_other_patients` is not
  defined. It is empty instead of FALSE, is not counted in `n_flags`,
  and has no counts on the `rule` sheet; high confidence rests on the
  other three flags. The `rule` sheet gives the number of groups and
  normals compared.
- `svCohort.R` explains a column difference: a short error message
  points to `res/prism/db/sv_cohort_filtered.columns.FIX.txt`, which
  says what differs and why and has the commands to fix it. For a VCF
  key without a column the file names both possible causes (a key first
  used by this cohort, a new tool version) and what to check before
  accepting it. A run that completes prints a NOTE if these files are
  left from an earlier run.
- `qcCohort.sh` prints the number of features known to be missing from
  Hartwig's cohort percentiles file in one line instead of one warning
  each. Any other missing feature is still printed, and
  `qsee_multisample.<set>.log` still holds the full QSEE output.
- `README.md` is cut to install and how-to. The detail on each step is
  in `docs/oncoanalyser_3.0.0_WGS_instructions.md` section 7 and
  `docs/prism_methods.md`.

### Fixed

Running the pipeline:

- Runs no longer stop at VIRUSBREAKEND when the image cache has no
  gridss image. It is the only oncoanalyser 3.0.0 image with no
  ready-made Singularity file to download, and Nextflow ran out of
  memory converting it in the 8 GB head job. `00.SETUP.sh` now checks
  the cache for the image and, if it is missing, submits the build job
  (32 GB) and waits for it. Rerun `00.SETUP.sh` if the image cache was
  emptied.
- `conf/iris.config`: a task that failed for the fourth time with an
  exit code other than 1 (a memory kill, for example) made Nextflow
  kill every running task, because `errorStrategy` returned `'retry'`
  with no retries left. It now returns `'finish'`: the running tasks
  complete and are cached for the resume. The number of attempts is
  unchanged (issue #1).
- `runOncoanalyser.sh`: task logs no longer get SLURM's `error: Unable
  to create TMPDIR [...]` and `error: Setting TMPDIR to /tmp`. The head
  job exported its own temp folder as `TMPDIR`, every task job inherited
  it, and the folder did not exist on the task's node. `TMPDIR` is now
  `/localscratch`; the head job's temp folder is unchanged and goes to
  Nextflow and Singularity through `NXF_TEMP`, `-Djava.io.tmpdir`,
  `SINGULARITY_TMPDIR` and `APPTAINER_TMPDIR`. The `TMPDIR=` line of the
  job log gives both. Tasks used their own folder before and still do.

Cohorts that stopped the post-processing:

- No group with a matched normal: `scripts/postOA.R`,
  `scripts/svCohort.R` and `scripts/orangeCnvReport.R` stopped. Such a
  cohort now gets no germline LINX tables (`manifest.tsv` says so), and
  its germline counts are empty.
- No LINX fusion, no LINX link or no SV in a gene. Four causes:
  - `scripts/svCohort.R` took the types of the ESVEE and LINX columns
    from the values of the cohort, so an empty column changed type and
    failed the reference check. The types are now a static list in the
    script; a column that is not in it, or a value that does not fit its
    type, stops the run with a message that names the column.
  - R crashed (segmentation fault) reading the Parquet file:
    `nanoparquet` 0.5.2 cannot read a dictionary-encoded list of numbers
    with no value in any row. `scripts/tsvToParquet.py` writes such
    columns without dictionary encoding.
  - `docs/scripts/checkSvCohort.R` stopped in the check of the fusion
    genes, and crashed (`Column ... is NULL`) when a LINX list column
    was empty in every row.
  - `scripts/svReport.R` stopped. `fusion_events` and `recurrent_gene`
    then have their header and no rows, and the fusion counts of `genes`
    are 0.
- An ORANGE list empty in every sample: `scripts/orangeCnvReport.R`
  crashed (`anti_join`) and `scripts/orangeSvReport.R` stopped. Such a
  list now gives a sheet with its columns and no rows, and every check
  runs.
- An SV whose assembly alignment has more than 10 junctions:
  `scripts/svCohort.R` stopped (`values differ from
  start_info_ASMINFO`). ESVEE writes INFO `ASMINFO` as the first 10
  junctions and `breakend.tsv` `AssemblyInfo` as all of them
  (`VcfWriter.addBreakend`, `BreakendWriter.writeBreakends` at
  `esvee-v2.0.1`). Both are kept, and every row is checked that
  `info_ASMINFO` is the first 10 entries of `esvee_bnd_AssemblyInfo`.
- Columns that depended on the cohort's data: the INFO and FORMAT
  columns are now in the order of the VCF header (they were in the order
  of the first record holding each key); `linx_link_chainIndex` is
  always `list<string>`; a FORMAT key that no record uses gives empty
  columns instead of a stop.
- A variant with more than one effect on a transcript:
  `scripts/orangeSnvReport.R` stopped when PAVE's order differs from
  ORANGE's (`canonicalImpact_effects`; for example PAVE
  `frameshift_variant&stop_gained`, ORANGE `STOP_GAINED;FRAMESHIFT`).
  ORANGE holds the effects as a set of its `PurpleVariantEffect` enum,
  so the JSON lists each effect once, in the enum's order. The expected
  value is now built the same way.

Other:

- `scripts/svCohort.R` stops on a record whose ALT is not a breakend (a
  symbolic allele such as `<DEL>`, for example) and names the group, the
  record ID and the file. Before, any ALT that does not start with a
  base got orientation -1, without a message in the cross-sample sets.
- `qcCohort.sh`: QSEE no longer prints `setlocale` and `Setting LC_*
  failed` warnings. The script runs the QSEE jar directly with
  `LC_ALL=C.UTF-8`; the image's `qsee` wrapper sets `en_US.UTF-8`,
  which the image does not have.
- `scripts/orangeCnvReport.R`: no `min()`/`max()` warnings when no
  germline gain or loss is REPORTED. The report is unchanged.
- `docs/scripts/checkSvCohort.R`: the last table of its log gives NA,
  not 0, for a count of other groups that is empty in every row.
- `docs/scripts/spotCheckSvCohort.R` takes the IUPAC codes as ALT bases,
  as `svCohort.R` does. No ALT of the cohorts built so far starts with
  one of the added codes.

### Removed

- The BAM read counts (user decision 2026-12-30): `bamEvidence.sh`,
  `scripts/bamEvidence.py`, option `--bam-dir` of `scripts/svCohort.R`,
  the 60 `bam_*` columns of the SV table and the BAM checks of
  `docs/scripts/spotCheckSvCohort.R`. No step of the post-processing
  reads a BAM. The counts took about 3 hours for a 14-group cohort and
  found no split read in the event's own tumor for 49% of its
  two-breakend PASS events (`docs/prism_methods.md` section 1.4).
- SV report: `flag_own_normal`, column `normal_split_reads` and the BAM
  part of `flag_other_patients`. Four flags remain. In the 14-group
  cohort 8,839 instead of 8,697 events are high confidence. The ORANGE
  SV report loses `flag_own_normal` too.

### Known limits

- A group that did not get as far as PURPLE is left out of every table
  and report of `postOA.sh` without an error, also in earlier versions.
  At most, `qcCohort.sh` prints a `Skipped` line in the job log. Compare the number of groups in `res/prism/db/samples.tsv` with the
  samplesheet.
- The samplesheet warning was tested with a stub Nextflow and the
  `TMPDIR` change with a small test workflow, neither yet with a full
  oncoanalyser run.
- `flag_population` is FALSE, not empty, for events with one breakend,
  which its test does not cover.
- Cluster-specific: paths, partitions and QOS are for IRIS and user
  `soccin` (README, "Cluster setup").
- The Prism CNV report counts copy number per gene; copy number
  segments are not yet events of their own, so one large event puts
  every gene it covers in sheet `genes` (`docs/SV_CNV_ISSUES.md` 1.4,
  1.5).
- No report combines SV, copy number and small variants per gene
  (`ISSUES.md` 1).
- `deliverLocal.sh` is to be redesigned around `res/prism/`.
- The resource settings of `conf/iris.config` are not yet checked
  against the trace of the second full run (`ISSUES.md` 2).

## v1.1.0 (2026-12-12)

Adds the Prism CNV report and the two SNV reports, replaces the SV
report's fusion sheet with one row per fusion per tumor, removes the
unified SV + CNV report, and removes the mutation, copy number and SV
sheets of the cohort report. The pipeline, its configs and the pinned
versions are unchanged from v1.0.0. Built and checked on the second
cohort run (14 groups, 22 samples).

### Added

- `scripts/orangeSnvReport.R`: the ORANGE SNV report
  `res/prism/snv/orange_snv_report.xlsx`. Every ORANGE somatic variant
  and MUTATION driver of every sample, ORANGE fields unchanged, with
  columns from the PURPLE somatic VCF and driver catalog; every field
  is recomputed by ORANGE 5.0.1's rules and the run stops on any
  difference. No germline records (user decision of 2026-12-07:
  germline reporting needs IRB approval). Described in
  `docs/SNV_REPORT.md` section 2.
- `scripts/prismSnvReport.R`: the Prism SNV report
  `res/prism/snv/prism_snv_report.xlsx` and `prism_snv_events.csv`
  (user decisions of 2026-12-07). Every PASS somatic variant with a
  protein-changing canonical effect in a protein-coding gene, with no
  driver gene panel filter; PURPLE's REPORTED flag is the column
  `driver`. Sheets `genes` (tumors per gene and variant class),
  `events_hc`, `samples`, `about`, `glossary`. Tumor-only tumors kept
  and annotated; no germline variants and no normal-sample values. It
  stops unless PURPLE's REPORTED flags and somatic driver catalog
  MUTATION rows are what PURPLE 4.4's rules give. Described in
  `docs/SNV_REPORT.md` section 3. The `about` sheet and glossary
  explain `purity_adjusted_vaf` (PURPLE's formula, why it exceeds 1)
  with the run's counts.
- `scripts/prismCnvReport.R`: the Prism CNV report
  `res/prism/cnv/prism_cnv_report.xlsx` and
  `prism_cnv_gene_events.csv` (user decisions of 2026-12-05). The
  somatic copy number events of every gene of PURPLE's `cnv.gene.tsv`
  in every tumor, by PURPLE 4.4's copy number driver rules applied to
  all genes instead of the driver gene panel only, with no REPORTED
  selection. Sheets: `genes` (tumors with AMP or DEL per gene:
  `total_count`, `amp_count`, `del_count`, and `with_normal` as n/m),
  `events_hc` (main table: AMP above the threshold and DEL of
  protein-coding genes, by the Ensembl biotype PURPLE's data gives,
  that PURPLE's QC rule keeps), `arms` (every arm, with ORANGE's call),
  `samples`, `all_events` (every record of every gene and type, with
  the QC rule as a column), `about`, `glossary`. It stops unless
  its records for the panel genes are exactly the copy number rows of
  PURPLE's somatic driver catalog. Genes in PAR1 and PAR2, and chrX
  and chrY of tumors without a normal, are left out;
  no germline copy number. Described in `docs/CNV_REPORT.md` section 5.

### Removed

- `scripts/svCnvReport.R`, the unified SV + CNV report
  (`res/prism/sv_cnv/`), and its description `docs/SV_CNV_REPORT.md`
  (user decision of 2026-12-05). Combining SV and copy number by gene is
  left to the cohort reports that will replace the current ones.
  `docs/SV_CNV_ISSUES.md` stays: section 1 now says what the Prism CNV
  report addresses, section 2 keeps the issues of the unified report.
- The mutation, copy number and SV content of the cohort report (user
  decision of 2026-12-11; the SV, CNV and SNV reports replace it):
  sheets `genes_of_interest_events`, `somatic_variants`,
  `disruptions`, `gene_cn`, `fusions`, `drivers` and `arm_cn` and
  their CSVs, the workbook `prism_sv_same_breakpoint.xlsx`,
  `genes_of_interest_default.txt`, the option `-g GENES` (R:
  `--genes`), the driver gene panel lookup (`--panel`), the `samples`
  columns `xy_reported`, `sv_total`, `sv_weak_support`,
  `sv_weak_support_pct` and `coding_variants`, and the `summary_full`
  metrics built from them. The report keeps the per-sample values as
  the tools wrote them (ploidy, whole genome duplication, LOH fraction,
  TMB, TML, MSI, `sv_tmb`; user decision of 2026-12-12) and the
  `viruses`, `qc`, `signatures` and `hla` sheets. Manifest columns are
  copied as written (`Sex` is no longer renamed `sex`).
- `.mailmap`.

### Changed

- `scripts/svReport.R` (user decision of 2026-12-10): new first sheet
  `recurrent_gene`. For each gene that is a 5' or 3' partner in
  `fusion_events` (any biotype), the tumors with a `coding_in_frame`
  fusion of it (`tumors_coding_in_frame`) and with any fusion of it
  (`tumors_all`), each gene counted once per tumor, with the tumors
  behind each count; genes with 2 or more tumors in at least one count.
  The script stops if `tumors_all` differs from `tumors_all_fusion` of
  `genes`. Glossary, `rule` sheet and `docs/SV_REPORT.md` sections 2,
  3, 7, 9 and 11 updated.
- `scripts/svReport.R` (user decisions of 2026-12-09): the fusion sheet
  `putative_fusions` (one row per fusion name with tumor counts) is
  replaced by `fusion_events`, one row per LINX fusion per tumor, with
  the same fusions. Columns: tumor, name, genes and bands, `join_type`
  (what the joined transcript would encode, from LINX's coding context
  of the two transcripts and `phased`), LINX's `phased`, the
  transcripts and exons joined, the break positions, `sv_type`,
  `tumor_fragments`, `high_confidence`, `reported`, `has_normal` and
  `event_key`; a fusion made by two SVs has one value per SV joined
  with `:` (event keys with `;`). New checks stop the script on a
  fusion whose SVs are not all PASS, a breakend ID not found, or an
  unexplained fused exon 0. Glossary, `rule` sheet and
  `docs/SV_REPORT.md` sections 3, 5.6, 7, 9 and 11 updated.
- `scripts/svReport.R` (user decision of 2026-12-07): the fusion sheet
  `fusions_real` is renamed `putative_fusions`; its rows and columns
  are unchanged. New `docs/LINX_FUSION_DEFS.md` says how LINX defines
  a fusion: predicted from the DNA, with no reading frame requirement
  by default. The glossary and `docs/SV_REPORT.md` section 5.6 point
  to it.
- `scripts/svReport.R` (user decisions of 2026-12-05): the summary
  sheets keep protein-coding genes only, by the Ensembl biotype of the
  canonical transcript in the Ensembl data cache LINX used. `genes`
  lists protein-coding genes; `fusions_real` lists fusions with at
  least one protein-coding partner and gains `band_5p` and `band_3p`
  (cytoband of each partner, `14q32.33`); `events_hc` lists the
  high-confidence events with a protein-coding gene. `events_all` and
  `prism_sv_events.csv` are unchanged. New optional argument `OA_DIR`
  (default `out`) to find LINX's Ensembl data and known fusion file
  from its task scripts.
- Copy number records of genes in the pseudoautosomal regions PAR1 and
  PAR2 are left out of the reports (user decision of 2026-12-05):
  PURPLE 4.4 gives all of chrX one germline copy in a male, PAR
  included, so their copy number cannot be called reliably
  (`docs/SV_CNV_ISSUES.md` 1.2). `orangeCnvReport.R` drops their
  somatic and germline gain/deletion records after its checks and adds
  column `par_gene` to sheet `driver_gene_panel`; `prismCnvReport.R`
  drops their records; `cohortReport.R` dropped their `gene_cn` rows
  and the copy number rows of `drivers` until those sheets were removed
  (see Removed). SV events and mutations of these
  genes are kept. Each workbook gives the rule and the number of rows
  left out.
- Both CNV reports leave out the chrX and chrY copy number records,
  genes and arms, of tumors without a matched normal (user decision of
  2026-12-11). Both sex calls of such a tumor come from the tumor
  alone, and the chrX and chrY calls depend on the sex, so they would
  mix an uncertain sex call with real events. Tumors with a normal
  keep these records, except the PAR genes. The SV and SNV reports
  keep chrX and chrY of every tumor. On the second cohort run this
  leaves out 9,134 rows of `all_events` (36 of `events_hc`) and 18
  arms of the Prism CNV report, and 8 somatic and 7 arm records of the
  ORANGE CNV report. Sheet `about`, row `xy_without_normal`;
  `docs/CNV_REPORT.md` 3.7.

### Fixed

- `svCohort.R`: dictionary descriptions of `linx_fusion_n`,
  `linx_fusion_side`, `linx_link_n` and `linx_cluster_driver_n` (they
  are counts and a Prism column, not LINX columns).
- `svCohort.R`: the BED region tracks and the RepeatMasker file are read
  like every other input: as text, no quote handling, no value turned
  into NA.
- `postOA.sh` usage text lists IRanges and S4Vectors.
- `svCohort.R` texts (dictionary and `manifest.tsv`; no value
  changes): `length` is the absolute difference of the two positions;
  the enhancer names LINX uses include `@TRB`, and any `@` name is
  accepted; the TSV description names all three list separators (`|`,
  VCF lists `,`, LINX `svs.tsv` lists `;`). The same in
  `docs/sv_cohort_filtered.columns.csv` and the `postOA.sh` comment.
- The chrX/chrY rule of the cohort report (in v1.0.0) left out chrX and
  chrY rows of every sample without both a manifest sex and a matched
  normal from seven tables: also mutations, SV breakends, disruptions,
  fusions and mutation driver rows, where the rule was meant for copy
  number only. In the report of 2026-12-05 it left out 67 somatic
  variants, 1,887 SV breakends, 624 disruptions and 106 fusions, plus
  the MUTATION driver rows of 5 samples, and it changed the
  same-breakpoint comparison. Fixed by the removal of those sheets (see
  Removed); the rule is gone.

### Docs

- `docs/sv_cohort_filtered.columns.csv` updated with the four corrected
  descriptions (reviewed: no other row differs).
- Results in `docs/prism_methods.md`, `SV_REPORT.md`, `CNV_REPORT.md`
  and `LINX_tables.md` are now from the build of
  2026-12-05 on the second pipeline run of the cohort (14 groups, 22
  samples). Measurements made by hand on the first run are kept and
  labeled as such; they were not redone.
- `TODO_PostOA.md` removed: its three items were done on branch
  `fix/postoa-01` (see Fixed).
- `SNV_REPORT.md` 3.4.1 and `ACTUAL_METHODS.md`: which tool writes
  `GND_FREQ`, `PON_COUNT`, `MAPPABILITY` and `KT`, checked in the
  source and the run's VCFs. With a matched normal, SAGE's TINC step
  writes the gnomAD and PON values and PAVE copies them; without one,
  PAVE looks them up.
- Release audit: each report's doc checked against its script. Check
  lists completed in `SV_REPORT.md` 9, `CNV_REPORT.md` 5.5 and
  `SNV_REPORT.md` 2.4 and 3.5; counts in `SNV_REPORT.md` 3.6 corrected;
  `SV_CNV_ISSUES.md` marks what belongs to the removed unified report;
  status text on the resource checks, the per-gene counts and the
  LINX gene-list question brought up to date. Glossary texts of
  `svReport.R` (`role`, `tumors_hc_fusion`, `join_type`,
  `pass_events_flagged`) and `prismSnvReport.R`
  (`purity_adjusted_vaf`) corrected; they show in the next run of each
  report.
- Project rule (`docs/prism_methods.md`, `CLAUDE.md`; user decision of
  2026-12-12): the cohort tables and the SV table keep every record;
  reports select only by dated user decisions; a report may leave out
  a class of records known to be unreliable (a tool error checked in
  the source, or an input the run cannot verify) under stated
  conditions. The PAR and chrX/chrY copy number rules are its two
  cases.
- Second review of the docs against the code (2026-12-12): the stops,
  checks and columns the docs left out are listed (`svCohort.R`,
  `checkSvCohort.R`, `bamEvidence.sh`, `qcCohort.sh`, both SNV and both
  CNV reports, `svReport.R`'s Ensembl join); the ORANGE CNV report is
  said to check every value except the expression fields and
  `plotFilename`; job IDs point to the current SV table (job 17133318,
  the rebuild of 2026-12-05 on a clean commit); first-run counts in
  `ACTUAL_METHODS.md` are labeled; README gives the package lists of
  step 1, the check scripts and `readSvCohort.R`, the site settings of
  every job script, and the full file tree; the temp root of
  `popSvSites.sh` is named; `CLAUDE.md` checks run `bash -n` once per
  file. The CRLF2 table of `SV_CNV_ISSUES.md` 1.2 gives ranges over
  three groups of tumors instead of one row per tumor (Prism is
  public).

### Known limits

- Cluster-specific: paths, partitions and QOS are for IRIS and user
  `soccin` (README, "Cluster setup").
- The Prism CNV report counts copy number per gene; copy number
  segments are not yet events of their own, so one large event puts
  every gene it covers in sheet `genes` (`docs/SV_CNV_ISSUES.md` 1.4,
  1.5).
- No report combines SV, copy number and small variants per gene
  (`ISSUES.md` 1).
- `deliverLocal.sh` is to be redesigned around `res/prism/`.
- The resource settings of `conf/iris.config` are not yet checked
  against the trace of the second full run (`ISSUES.md` 2).

## v1.0.0 (2026-11-29)

First release. Prism runs nf-core/oncoanalyser on IRIS and builds
cohort tables and reports from its output. Built and checked on one
cohort run (14 groups, 23 WGS samples).

### Pinned versions

- nf-core/oncoanalyser 3.0.0, mode `wgts`, genome `GRCh38_hmf`
- Nextflow 25.10.4 (`NXF_VER` in `conf/ENV.sh`), installed into `bin/`
  by `00.SETUP.sh`
- Hartwig tools as shipped with oncoanalyser 3.0.0; the docs cite
  LINX 2.3.1, PURPLE 4.4 and ORANGE 5.0.1, whose source was checked at
  those tags

### Pipeline

- `runOncoanalyser.sh`: run script, as a SLURM job or in the current
  shell; resume from a work folder; finds the Prism folder inside
  `sbatch`; no writes to a node's `/tmp`.
- `conf/`: environment (`ENV.sh`), IRIS SLURM and Singularity settings
  (`iris.config`: partition and QOS rules, resource limits, memory per
  attempt, retries), local reference paths, pipeline parameters.
- `scripts/makeOncoanalyserInput.R`: samplesheet from the IGO FASTQ
  layout, with the flowcell in the read group.

### After the pipeline

- `deliverLocal.sh`: hard links the ORANGE, QSEE, LINX, PURPLE and
  CUPPA reports into `results/`.
- `qcCohort.sh`: QSEE over all groups, into `res/prism/qc/hmf/`.
- `cohortReport.sh`: cohort report `res/prism/cohort/prism_report.xlsx`
  (per-sample results and events, genes of interest, same-breakpoint
  workbook).
- `postOA.sh`, with `bamEvidence.sh`, `scripts/fetchTracks.sh` and
  `scripts/popSvSites.sh`: stacked LINX tables and the SV event table
  `sv_cohort_filtered` (TSV and Parquet, with its column dictionary)
  in `res/prism/db/`. Every PURPLE somatic SV record is kept, with
  PURPLE, ESVEE and LINX fields, region tracks, calls in other groups,
  BAM read counts and population SV sites. Each build ends with a full
  check against the source files (`docs/scripts/checkSvCohort.R`).
- `scripts/svReport.R`: SV report `res/prism/sv/prism_sv_report.xlsx`
  (PASS events, LINX genes and fusions, five evidence flags,
  high-confidence set).
- `scripts/orangeSvReport.R`, `scripts/orangeCnvReport.R`: ORANGE SV
  and copy number records, linked to the SV table and checked against
  PURPLE, into `res/prism/sv/` and `res/prism/cnv/`.
- `scripts/svCnvReport.R`: unified SV and copy number report
  `res/prism/sv_cnv/prism_sv_cnv_report.xlsx` (by gene, by gene and
  tumor, by position).
- `examples/readSvCohort.R`: loads the SV event table in R.

### Docs

Methods records checked against code and run files
(`docs/ACTUAL_METHODS.md`, `docs/prism_methods.md`), one document per
report (`docs/SV_REPORT.md`, `docs/CNV_REPORT.md`,
`docs/SV_CNV_REPORT.md`), the per-sample data scheme
(`docs/dbScheme/`), and the rules for Nextflow wrappers on IRIS
(`docs/NF_SCRIPTING_INFO.md`).

### Known limits

- Cluster-specific: paths, partitions and QOS are for IRIS and user
  `soccin` (README, "Cluster setup").
- The copy number side of the reports uses ORANGE's records (driver
  panel genes only) until a Prism CNV report exists
  (`docs/SV_CNV_ISSUES.md`).
- `deliverLocal.sh` is to be redesigned around `res/prism/`.
- No per-gene count in `prism_report.xlsx`; small variants are not in
  the gene counts of the SV + CNV report (`ISSUES.md` 1).
- The resource settings of `conf/iris.config` have run only in a
  resume, not in a full run from FASTQ (`ISSUES.md` 2).
- Four columns of the SV table dictionary have wrong descriptions, and
  the region tracks are read with readr's default NA handling; fixes
  in `TODO_PostOA.md`.
