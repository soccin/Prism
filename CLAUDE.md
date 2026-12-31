# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Prism is a wrapper for running nf-core/oncoanalyser 3.0.0 (mode `wgts`,
genome `GRCh38_hmf`) on IRIS (SLURM, Singularity). It holds no pipeline
code. Nextflow fetches the pipeline; Prism supplies the run script,
the configs and the samplesheet builder.

Prism is cloned into a project folder and every command is run from
that project folder, not from inside `Prism/`. Outputs (`out/`,
`.nextflow/`, `.nextflow.log`, `oncoanalyser.<jobid>.out`) go to the
project folder. Nothing a run writes belongs in the repo.

Read `docs/NF_SCRIPTING_INFO.md` before changing the run script or any
config. It lists the rules these files follow and the mistakes that led
to each rule. It is also the starting point for the next pipeline
wrapper, which gets its own repo and a copy of that file.

## Commands

Run from the project folder (the parent of `Prism/`):

```
./Prism/00.SETUP.sh                                     # once per clone: install Nextflow in Prism/bin; build the gridss image into the cache if missing (submits scripts/buildSifImage.sh and waits)
Rscript Prism/scripts/makeOncoanalyserInput.R mapping.csv manifest.csv oncoanalyser_input.csv
sbatch ./Prism/runOncoanalyser.sh INPUT.csv [WORK_DIR]  # as a SLURM job
./Prism/runOncoanalyser.sh INPUT.csv [WORK_DIR]         # in the current shell
./Prism/deliverLocal.sh [OUT_DIR] [RESULTS_DIR]         # hard link reports into results/{PDF,HTML,PNG}
sbatch ./Prism/qcCohort.sh [OUT_DIR]                    # QSEE over all groups into res/prism/qc/hmf/
sbatch ./Prism/cohortReport.sh [-m MANIFEST] [OUT_DIR]  # cohort report into res/prism/cohort/: per-sample results, viruses, QC, signatures, HLA; no mutations, copy number or SVs
./Prism/scripts/fetchTracks.sh [TRACK_DIR]              # once per cluster: region tracks for postOA.sh (login node, downloads only)
sbatch ./Prism/scripts/popSvSites.sh [TRACK_DIR]        # once per cluster, after fetchTracks.sh: reduce the population SV VCFs to sites.tsv.gz
sbatch ./Prism/postOA.sh [-t TRACK_DIR] [-m MANIFEST] [OUT_DIR]  # the whole post-processing in one job (qcCohort.sh, cohortReport.sh, cohort tables into res/prism/db/, SV table checked, the six reports); ends with one status line per step; under 3 minutes for one group, about 10 minutes for 14
sbatch ./Prism/docs/scripts/countVcfFilters.sh OUT_DIR RESULT_DIR  # VCF record counts by FILTER along each calling chain (docs/ACTUAL_METHODS.md)
./Prism/docs/scripts/testSamplesheetWarning.sh PRISM_DIR TEST_ROOT  # test the samplesheet warning of runOncoanalyser.sh with a stub Nextflow, after a change to it; TEST_ROOT must not exist and lies outside the repo; about 12 seconds
Rscript --vanilla Prism/docs/scripts/checkLinx.R [OUT_DIR]  # recheck the LINX rows of docs/ACTUAL_METHODS.md
Rscript --vanilla Prism/docs/scripts/checkSvCohort.R [OUT_DIR] [DB_DIR] [HMF_DIR]  # rebuild the sources from sv_cohort_filtered and compare; recompute gene roles and fusion genes; check the Parquet copy (postOA.sh step 4)
Rscript --vanilla Prism/docs/scripts/spotCheckSvCohort.R OUT_DIR DB_DIR TRACK_DIR HMF_DIR  # recompute the derived columns of a random sample by a second method (as a job: about 9 minutes)
Rscript --vanilla Prism/scripts/svReport.R [DB_DIR] [OUT_DIR] [OA_DIR]  # SV report workbook (PASS events, LINX genes and fusions, four flags, high-confidence set; `genes` and `events_hc` protein-coding only, `fusion_events` fusions with at least one protein-coding partner, `recurrent_gene` any biotype, biotype and band from LINX's Ensembl data found via OA_DIR/logs) into res/prism/sv/; under a minute
Rscript --vanilla Prism/scripts/orangeSvReport.R [OUT_DIR] [DB_DIR] [SV_DIR]  # after svReport.R: ORANGE JSON SV records (fusions, somatic and germline breakends) of all samples, linked to SV table events and SV report flags, into res/prism/sv/orange_sv_report.xlsx; seconds
Rscript --vanilla Prism/scripts/orangeCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]  # ORANGE JSON copy number records (somatic and germline gains/deletions, arm gains/losses) of all samples, checked against and annotated from the PURPLE files, into res/prism/cnv/orange_cnv_report.xlsx; PAR genes and chrX/chrY of tumors without a normal left out; seconds
Rscript --vanilla Prism/scripts/prismCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]  # Prism CNV report: somatic copy number events of every gene of cnv.gene.tsv by PURPLE's driver rules applied to all genes, checked against PURPLE's catalog for the panel genes, PAR genes and chrX/chrY of tumors without a normal left out; gene counts and main table of AMP/DEL in protein-coding genes first, every record last; into res/prism/cnv/prism_cnv_report.xlsx and prism_cnv_gene_events.csv; as a job, under a minute
Rscript --vanilla Prism/scripts/orangeSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]  # ORANGE JSON somatic variant and MUTATION driver records of all samples, every field recomputed from the PURPLE somatic VCF, driver catalog and purity.tsv and the SAGE plot names, no germline, into res/prism/snv/orange_snv_report.xlsx; as a job
Rscript --vanilla Prism/scripts/prismSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]  # Prism SNV report: PASS somatic variants with a protein-changing canonical effect in protein-coding genes, PURPLE's REPORTED flag as column driver, REPORTED flags and catalog MUTATION rows checked against PURPLE's rules, no germline or normal values; into res/prism/snv/prism_snv_report.xlsx and prism_snv_events.csv; as a job, both SNV reports under a minute
Rscript Prism/docs/dbScheme/scripts/fetchOrangeDatamodel.R orange-v5.0.1 DATAMODEL_DIR  # ORANGE data model sources
Rscript Prism/docs/dbScheme/scripts/buildScheme.R --datamodel DATAMODEL_DIR --out-dir out  # rebuild docs/dbScheme tables
```

`docs/ACTUAL_METHODS.md` records what each step actually does, checked
against code, `out/logs/<group>/<task>.command.{sh,log}` and output
files; tool READMEs are not trusted. Keep its status labels
(CONFIRMED, README, VARIANCE, OPEN) and recheck after any upgrade.

`docs/dbScheme/` records, field by field, which output file first holds
each per-sample value (role primary) and which files only copy or
derive it (ORANGE, QSEE, CUPPA `pred_summ`, Virus Interpreter), as the
basis for the cohort aggregation (`postOA.sh`).
`curated/` is edited by hand; `tables/` and `dbScheme.xlsx` are
generated from it, the ORANGE data model and a finished `out/`. What
ORANGE computes is in its source code, not its data model; read
`orange/src/main/java/` again on an ORANGE upgrade. Prism is public:
the generated tables hold only all/some/none and counts, never sample
names or values.

`postOA.sh` is the whole post-processing in one job. It runs, in
order: `qcCohort.sh`, `cohortReport.sh`, the four table steps below,
then `svReport.R`, `orangeSvReport.R`, the two CNV reports and the two
SNV reports. A step runs only if the steps it needs succeeded
(everything after the two shell scripts needs step 1; steps 3, 4 and
`svReport.R` need step 2; step 4 also needs step 3; `orangeSvReport.R`
needs `svReport.R`). No step reads a BAM: the BAM recount was removed
(user decision 2026-12-30; `docs/prism_methods.md` section 1.4). A
failed step does not stop the others. The job ends with one status
line per step (OK, FAILED, SKIPPED) and exits 1 if any step is not OK.
After the status lines the last 10 lines of the output of each FAILED
step are printed again.
The line also gives the number of unexpected warning lines the step
printed, if any; warnings change neither the status nor the exit code.
What counts is defined once, in `WARNING_RE` and `EXPECTED_RE` of
`postOA.sh` (htslib's "index file is older than the data file" is not
counted, user decision 2026-12-30).
Its SLURM log is moved to `out/logs/other/` only if every step is OK;
a failed job leaves it in the project folder so the failure is seen
(user decision 2026-12-14; `qcCohort.sh` and `cohortReport.sh` do the
same). Nothing may fail silently.
`qcCohort.sh` and `cohortReport.sh` can still be submitted alone.

The four table steps all write to `res/prism/db/`. Rule for
all (user decision): do not infer biology; faithfully preserve what is
there. No record is removed and every value a tool wrote can be
recovered exactly; anything added is a documented extra column, and a
confidence tier may only be a column, never a filter. Errors never pass
silently: every assumption is checked on every row and a failed check
stops the run, naming the column. Reports select only by dated user
decisions, and may leave out a class of records known to be unreliable
(a tool error checked in the source, or an input the run cannot
verify) under the conditions in `docs/prism_methods.md` "Project
rule"; the two cases so far are the PAR and chrX/chrY copy number
rules below.

1. `scripts/postOA.R` stacks each per-sample table of every group into
   `data/<tool>_<mode>_<table>.tsv.gz` with `group_id` and `sample_id`
   in front. It copies lines as the tool wrote them (no parsing, no
   filtering, no reformatting) and stops on a missing file, a header
   that differs between samples, or a line with a different number of
   fields than its header. A cohort without a matched normal gets no
   germline tables; `manifest.tsv` keeps their rows with 0 groups and
   `rows` empty, and `orangeSvReport.R` uses empty tables (user
   decision 2026-12-30).
   Each table has a row in `linx_tables`
   (description, source path), from which `manifest.tsv` is written;
   change the description there when a table or its checked behavior
   changes.
2. `scripts/svCohort.R` writes `sv_cohort_filtered.tsv.gz`, the core
   analysis table: one row per event of PURPLE's somatic
   `purple.sv.vcf.gz` (all FILTER values), with every VCF INFO/FORMAT
   field, the ESVEE `breakend.tsv` columns (joined on VCF ID = ESVEE
   `Id`), the LINX tables of step 1 (joined on `vcfIdStart`;
   per-transcript, fusion, link and driver rows as lists), region
   tracks from `scripts/fetchTracks.sh`, the same breakends in other
   groups' PURPLE somatic, PURPLE germline and ESVEE unfiltered calls,
   and population SV sites (`scripts/popSvSites.sh`). A count of other
   groups (`xs_*`) is 0 only if a search found nothing, and empty if
   there was no other group to search (user decision 2026-12-30: never
   write 0 for NA or NA for 0). It adds
   `{start,end}_gene_role` (driver gene panel `likelihoodType` of each
   `linx_bnd_gene` element) and `fusion_gene_5p`/`_3p` (breakend gene of
   each fusion's 5'/3' breakend ID; LINX names enhancer partners `@IGH`
   etc., so the name is checked as `5p_3p` or `@region_3p`). These carry
   no `linx_bnd_`/`linx_fusion_` prefix: `checkSvCohort.R` rebuilds the
   LINX rows from the columns with those prefixes. The table starts with
   a lead block of key columns (`lead_cols`, user decision; see
   `docs/prism_methods.md` Layout). The column dictionary must equal
   `docs/sv_cohort_filtered.columns.csv` (`--dict-ref`), or the run
   stops before writing the table and writes
   `sv_cohort_filtered.columns.new.csv` to review and copy over it, and
   `sv_cohort_filtered.columns.FIX.txt` with the differences, the cause
   and the commands; the error message only points to it. The
   columns are those of the reference for every cohort: a reference
   column whose INFO or FORMAT key no record uses, or whose sample does
   not exist (`normal_*` without a matched normal), is written empty, and
   a used key outside the reference stops the run. An ALT that is not a
   breakend also stops it. The section "unpack,
   deduplicate, event-level columns" reshapes it for analysis (user
   decisions), each rule checked on every row: exact duplicate columns
   dropped (ESVEE columns repeating VCF fields, StrandBias = FORMAT SB
   to two decimals, MATEID, `vcf_normal_sample`);
   `PURPLE_AF`/`CN`/`CN_CHANGE` reduced to each breakend's own value;
   fixed pairs split (AD ref/alt, CIPOS and IHOMPOS lower/upper, TPR
   five/three prime span); lists that always hold one value kept as
   scalars (a row with more stops the run); fields equal on both
   breakends stored once as unprefixed event-level columns. Lists of 1
   to N values stay lists. VCF `.` is stored as empty; the TSV is
   written without quoting. It writes `sv_cohort_filtered.columns.tsv`
   (description, type, `list_sep`, `list_count_column`, non-empty count;
   types from `column_type()`) and adds the table, its Parquet copy and
   the dictionary to `manifest.tsv`. No type is taken from the values
   (user decision 2026-12-31): ESVEE and LINX columns have the type
   declared in `SOURCE_TYPE` (one value per cell) or
   `LIST_ELEMENT_TYPE` (elements of the LINX list families), VCF columns
   the type of the VCF header, the others a rule per source. A value of
   an ESVEE or LINX column that does not fit its declared type stops the
   run. GenomicRanges is called through its
   namespace; attaching it masks `fs::path` and dplyr verbs. A new
   column needs a branch in `describe()` and a type: an entry in
   `SOURCE_TYPE` or `LIST_ELEMENT_TYPE` for an ESVEE or LINX column
   (from the tool's source, not from one cohort's values), else a branch
   in `column_type()`; the run stops on a column without a description
   or a type.
3. `scripts/tsvToParquet.py` (python3, pyarrow) writes
   `sv_cohort_filtered.parquet`, typed by the dictionary: int32
   integers, lists as arrays, list lengths checked against the count
   column. Any value that does not fit its type stops it (exit 1). A
   list-of-number column with no value in any row (`linx_fusion_*` in a
   cohort without fusions, for example) is written without dictionary
   encoding, because `nanoparquet` 0.5.2 crashes on it otherwise
   (`dictionary_columns()`).
4. `docs/scripts/checkSvCohort.R` undoes every unpacking rule, rebuilds
   every VCF record and ESVEE row, compares them with the source files,
   recomputes the gene roles and fusion genes,
   and checks every Parquet cell against the TSV (`parquet_equal`, with
   nanoparquet). It exits 1 on any failure, which fails the job.

`postOA.sh` checks before it starts that the R package `nanoparquet` is
installed and that `python3` can import `pyarrow` (installed per user:
`python3 -m pip install --user pyarrow`).

Input of step 2 made once per cluster: `scripts/popSvSites.sh`
(bcftools query of the population SV VCFs into
`TRACK_DIR/<source>/sites.tsv.gz`).

`docs/prism_methods.md` is the methods record of `postOA.sh` and the
report scripts (`svReport.R` to `prismSnvReport.R`): exact definitions taken from the code, for the client and for
papers. When a post-pipeline script changes behavior, update its
section there, and rerun `docs/scripts/checkSvCohort.R` after a change
to `svCohort.R`. `checkSvCohort.R` does not recompute the computed
columns (region, `xs_*`, population); after a change to them,
also run `docs/scripts/spotCheckSvCohort.R` as a job and record the
result in `prism_methods.md` section 1.5.

`scripts/svReport.R` turns the SV table into the workbook people read
(`res/prism/sv/prism_sv_report.xlsx`): PASS events only, gene and
fusion columns from LINX only (no other annotation; user decision),
four evidence flags (`flag_other_patients` is empty, not defined, in a
cohort of one group), high confidence = no flag set (user decisions
2026-11-23 and 2026-12-30), gene and fusion sheets counted in tumors, a
`rule` sheet and a `glossary` sheet. Same-gene LINX fusions (`gene_5p` =
`gene_3p`) join two parts of one gene (the user treats them as cryptic
splice products; LINX calls no splicing), left out of the fusion sheet
(`fusion_events`; before 2026-12-09 a per-name sheet named
`putative_fusions`, `fusions_real` until 2026-12-07) and the gene fusion
counts, kept on the events sheets. `fusion_events` (user decision
2026-12-09) has one row per LINX fusion per tumor with `phased`,
`join_type` (from LINX's `codingType` of the two transcripts and
`phased`), transcripts, fused exons, break positions and the SV
event(s); a fusion of two SVs has one value per SV joined with `:`
(event keys with `;`), 5' SV first. First sheet `recurrent_gene` (user
decision 2026-12-10): per fusion partner gene of `fusion_events` (any
biotype), tumors with a `coding_in_frame` fusion and with any fusion,
each gene once per tumor, tumor lists, genes with 2 or more tumors in a
count; `tumors_all` must equal `genes` `tumors_all_fusion` (the script
stops otherwise). A LINX fusion is predicted from the DNA with no
reading frame requirement; the rules are in `docs/LINX_FUSION_DEFS.md`
(recheck after a LINX upgrade); `genes` keeps genes with 2 or more
tumors in at least one count (user decisions). User decisions of
2026-12-05: `genes` lists protein-coding genes only, the fusion sheet
fusions with at least one protein-coding partner (with `band_5p`,
`band_3p`), `events_hc` high-confidence events with a protein-coding
gene in a gene column; protein-coding is the Ensembl biotype of the
canonical transcript in the Ensembl data cache LINX used
(`-ensembl_data_dir` in
`OA_DIR/logs/<group>/linx_somatic.<group>.command.*`); a fusion partner
that LINX's known fusion file defines as a region (C19MC) is allowed and
has no band; any other gene name not in the Ensembl data stops the run.
`events_all` and `prism_sv_events.csv` keep every PASS event. It stops
if an SV table column it reads is missing, if a column has no glossary
entry or an entry matches no column (all its checks: `docs/SV_REPORT.md`
section 9; what "no flag" does and does not prove: section 6.7).
`docs/SV_REPORT.md` describes it in full, including the LINX rules
behind each gene column; change the two together, and rerun the report
after every `postOA.sh` build. The SV table is the evidence store behind
the report, not the deliverable.

`scripts/orangeSvReport.R` writes `res/prism/sv/orange_sv_report.xlsx`:
the SV records of every ORANGE JSON (`linx.fusions`,
`linx.somaticBreakends`, `linx.germlineBreakends`), ORANGE fields
unchanged, each placed on its SV table event (sample and LINX `svId`;
fusions through their reported `fusion.tsv` row) with the event's
FILTER and SV report flags added. ORANGE 5.0.1 lists reported LINX
fusions and REPORTED breakends and tests no FILTER value; the script
stops if the JSON is not exactly those LINX rows. Run it after
`svReport.R`; described in `docs/SV_REPORT.md` section 13.

`scripts/orangeCnvReport.R` writes `res/prism/cnv/orange_cnv_report.xlsx`:
the copy number records of every ORANGE JSON
(`purple.somaticGainsDels`, `purple.germlineGainsDels`,
`purple.armCopyNumberAbberations`), ORANGE fields unchanged, with the
PURPLE values each was built from (`cnv.gene.tsv` row,
`germline_amp_del.tsv` rows, arm mean copy number), and the driver
gene panel PURPLE used (path read from
`out/logs/<group>/purple.<group>.command.*`; replaceable with
oncoanalyser's `driver_gene_panel` parameter). It recomputes every
ORANGE value except the expression fields (`tpm`, `tpmPercentile`,
`tpmFoldChange`) and `plotFilename` from the PURPLE files by ORANGE
5.0.1's rules and stops on any difference. Without a matched normal in
the cohort it reads no germline files and leaves the germline counts
empty. Its somatic records are the rows of the Prism CNV
report with `in_orange_report` TRUE. Described in `docs/CNV_REPORT.md`, with
PURPLE's copy number driver rules (checked at `purple-v4.4`). PURPLE
4.4 types germline amplifications GERMLINE_DELETION in its germline
driver catalog; read `germlineStatus` instead.

Pseudoautosomal genes (user decision 2026-12-05, case 1 of the
unreliable-records exception in `docs/prism_methods.md` "Project
rule"): after its checks, `orangeCnvReport.R` leaves out the somatic
and germline gain/deletion records of every gene with any base of any
`cnv.gene.tsv` transcript in PAR1 or PAR2 (GRCh38), in every sample,
and marks those genes `par_gene` on sheet
`driver_gene_panel`; `prismCnvReport.R` leaves out their records.
SV events and mutations of these genes are kept. The cohort report
has no copy number rows since 2026-12-12 (it had `gene_cn` and
`drivers`, from which it left out these genes the same way).
Reason: PURPLE 4.4 gives all of chrX one germline copy in a male, PAR
included (`docs/SV_CNV_ISSUES.md` 1.2). The reports give the rule and
counts, not the dropped records.

chrX and chrY of tumors without a normal (user decision 2026-12-11,
case 2 of the same exception): after the PAR step,
`orangeCnvReport.R` and `prismCnvReport.R` leave out every copy
number record on chrX or chrY (gene and arm records, PAR genes counted
under the PAR rule) of a tumor with `has_normal` FALSE
(`samples.tsv`); tumors with a normal keep them, except the PAR genes.
Reason: both sex calls of such a tumor come from the tumor alone, and
the chrX and chrY calls depend on the sex (user: "I do not want to
convolve indeterminate sex assignment with real events"). The
manifest's sex is not used. SV and SNV reports keep chrX and chrY of
every tumor. Sheet `about` row
`xy_without_normal` gives the rule and counts (`docs/CNV_REPORT.md`
3.7).

`scripts/prismCnvReport.R` writes `res/prism/cnv/prism_cnv_report.xlsx`
(sheets `genes`, `events_hc`, `arms`, `samples`, `all_events`,
`about`, `glossary`) and `prism_cnv_gene_events.csv` (`all_events`;
user decisions of 2026-12-05): the somatic copy number events of every
`cnv.gene.tsv` row (gene and transcript) of every tumor, by PURPLE
4.4's copy number driver rules (`AmplificationDrivers`,
`DeletionDrivers`) applied to all genes, not only the driver gene
panel, and with no REPORTED selection; PAR genes and chrX and chrY of
tumors without a normal left out (above). In `all_events` PURPLE's QC
rule that drops records without SV support (WARN_DELETED_GENES,
WARN_HIGH_COPY_NUMBER_NOISE) is the column `purple_qc_rule`, not a
filter. `events_hc`, the main table, keeps the AMP rows above the
threshold (no `amp_candidate`) and the DEL rows, of protein-coding
genes, that the QC rule keeps; protein-coding is the Ensembl biotype
of the gene's canonical transcript in the Ensembl data cache PURPLE
used (`-ensembl_data_dir`, `ensembl_trans_exon_data.csv`), readthrough
genes Ensembl labels protein_coding included. Sheet `genes`, first:
per gene of `events_hc`, `total_count`, `amp_count`, `del_count`
(distinct tumors) and `with_normal` (`n/m`), sorted by `total_count`;
no tumor-count cutoff. For the panel genes the records the
rules keep must be exactly the copy number rows of PURPLE's somatic
driver catalog (type, likelihood, reportedStatus, copy numbers), or
the run stops; this tests the reading of PURPLE's code on every run.
The panel's `amplificationRatio` and `hetDeletionThreshold` are used
for all genes, so they must be the same for every panel gene. Sheet
`arms`: every `chromosome_arm.tsv` row with ORANGE's call, except
chrX and chrY of tumors without a normal. No germline copy number
(user: germline reporting can need IRB approval). There is no report
that combines SV and copy number by gene: the unified SV + CNV report
(`svCnvReport.R`) was removed on 2026-12-05 (in git history before
that date); combining is left to the cohort reports that will replace
the current ones. Described in `docs/CNV_REPORT.md` section 5; what
it still leaves open in `docs/SV_CNV_ISSUES.md` section 1. Update both
with any change to the script.

`scripts/orangeSnvReport.R` writes `res/prism/snv/orange_snv_report.xlsx`:
ORANGE's `purple.somaticVariants` (PASS records of the PURPLE somatic
VCF with the REPORTED flag) and the MUTATION records of
`purple.somaticDrivers`, ORANGE fields unchanged, with `catalog_*` and
`vcf_*` columns added. It recomputes every field by ORANGE 5.0.1's
rules and stops on any difference. `scripts/prismSnvReport.R` writes
`res/prism/snv/prism_snv_report.xlsx` (sheets `genes`, `events_hc`,
`samples`, `about`, `glossary`) and `prism_snv_events.csv` (user
decisions of 2026-12-07): every PASS somatic variant whose canonical
coding effect (PAVE `IMPACT`) is MISSENSE, NONSENSE_OR_FRAMESHIFT or
SPLICE, in genes whose canonical transcript has Ensembl biotype
protein_coding (the Ensembl data cache PAVE used); no driver gene
panel filter, `driver` = PURPLE's REPORTED flag (exactly ORANGE's
variants). It recomputes the REPORTED flag of every PASS record and
every catalog MUTATION row by PURPLE 4.4's rules (`SomaticStream`,
`SomaticVariantDriverFinder`, `OncoDrivers`, `TsgDrivers`,
`ReportablePredicate`) and stops on any difference. Tumor-only tumors
are kept and annotated. Neither SNV report holds germline variants
(user: germline reporting needs IRB approval); the Prism SNV report
holds no values of the normal sample, the ORANGE SNV report keeps
ORANGE's `genotypeStatus` (the normal's genotype) as written. Both read every somatic VCF: run them as a job. Described
in `docs/SNV_REPORT.md`; update it with any change to either script.

Any statement about what a Hartwig tool does goes into
`docs/ACTUAL_METHODS.md` (or `SV_REPORT.md`, `CNV_REPORT.md`,
`SNV_REPORT.md`, `LINX_FUSION_DEFS.md`) only
after it is checked in the tool's source at the tag the run used
(sparse clone of `hartwigmedical/hmftools` at e.g. `linx-v2.3.1`) and,
where possible, against the run's files; cite the class and method.
Where the README disagrees, record it in `ACTUAL_METHODS.md` section 5.
The LINX README is wrong about `svs.tsv` `geneStart`/`geneEnd`,
`breakend.tsv` rows and the artifact rules.

Post-pipeline layout (user decision): deliverables go under
`res/prism/` in the folder that holds `out/` (the project folder), with
the files people read (PDFs, sample lists) at the top of each folder
and machine tables in `data/`. Logs go to `out/logs/other/`, next to
the pipeline's own; nothing else is written into `out/`.
`deliverLocal.sh` is to be redesigned around `res/prism/`; do not
change it until then.

`WORK_DIR` is the Nextflow work folder of an earlier run; pass it to
resume that run. Resume from the same project folder and with the same
samplesheet; `runOncoanalyser.sh` prints a warning on a different one
and proceeds (step 3 of "How the pieces fit").

Checks after a change (there is no test suite):

```
bash -n Prism/runOncoanalyser.sh
bash -n Prism/00.SETUP.sh
bash -n Prism/scripts/buildSifImage.sh
bash -n Prism/deliverLocal.sh
bash -n Prism/qcCohort.sh
bash -n Prism/cohortReport.sh
bash -n Prism/postOA.sh
bash -n Prism/scripts/fetchTracks.sh
bash -n Prism/scripts/popSvSites.sh
bash -n Prism/docs/scripts/countVcfFilters.sh
bash -n Prism/docs/scripts/testSamplesheetWarning.sh
shellcheck -x Prism/runOncoanalyser.sh Prism/00.SETUP.sh Prism/deliverLocal.sh Prism/qcCohort.sh Prism/cohortReport.sh Prism/postOA.sh Prism/scripts/fetchTracks.sh Prism/scripts/popSvSites.sh Prism/scripts/buildSifImage.sh Prism/docs/scripts/countVcfFilters.sh Prism/docs/scripts/testSamplesheetWarning.sh
Rscript --vanilla -e "for (f in c('Prism/scripts/makeOncoanalyserInput.R', 'Prism/scripts/cohortReport.R', 'Prism/scripts/postOA.R', 'Prism/scripts/svCohort.R', 'Prism/docs/scripts/checkLinx.R', 'Prism/docs/scripts/checkSvCohort.R', 'Prism/docs/scripts/spotCheckSvCohort.R', 'Prism/scripts/svReport.R', 'Prism/scripts/orangeSvReport.R', 'Prism/scripts/orangeCnvReport.R', 'Prism/scripts/prismCnvReport.R', 'Prism/scripts/orangeSnvReport.R', 'Prism/scripts/prismSnvReport.R', 'Prism/examples/readSvCohort.R')) invisible(parse(f))"
Rscript --vanilla -e "for (f in Sys.glob('Prism/docs/dbScheme/scripts/*.R')) invisible(parse(f))"
python3 -c 'import ast,sys; ast.parse(open(sys.argv[1]).read())' Prism/scripts/tsvToParquet.py
Prism/bin/nextflow lint Prism/conf/iris.config
Prism/bin/nextflow -c Prism/conf/iris.config config -flat
```

`bash -n` checks only its first file (the others become the script's
arguments), hence one line per file. `-c` goes before `config`. In the
`config -flat` output,
`beforeScript` and `singularity.runOptions` must show `$SLURM_JOB_ID`
literally. `shellcheck` reports SC1091 for `source "$PDIR/conf/ENV.sh"`
(in `runOncoanalyser.sh` and `qcCohort.sh`); that is expected. `lint`
and `config` write `.nextflow.log` in the current folder, which
rotates a run's log there (`.nextflow.log` becomes `.nextflow.log.1`).
Add `-log <file>` before the command (for example
`Prism/bin/nextflow -log /localscratch/soccin/<task>/lint.log lint ...`)
to keep the run logs in place.

To check a resource request against partition and QOS limits without
submitting anything: `/usr/bin/sbatch --test-only -p <partitions>
--qos=<qos> -c <cpus> --mem=<MB>M -t <time> --wrap=true`.

Do not start a pipeline run or submit a job unless the user asks.

## How the pieces fit

`runOncoanalyser.sh` is the only entry point to the pipeline
(`deliverLocal.sh` and `qcCohort.sh` work on its finished output). It:

1. Finds the Prism folder (`PDIR`). `sbatch` runs a copy of the script
   from the SLURM spool folder, so `$0` is wrong inside a job. The
   script tries, in order, the folder of `$0`, `SBATCH_SCRIPT_DIR` (set
   by the user's `~/bin/sbatch` wrapper), and the `Command=` path from
   `scontrol show job`. A candidate is accepted only if it holds
   `conf/iris.config`. If that file is renamed, update `is_prism_dir`
   (copied in `qcCohort.sh`, `cohortReport.sh` and `postOA.sh`).
2. Sources `conf/ENV.sh`, which sets `NXF_VER`, `NXF_HOME`, a new
   timestamped `NXF_WORK`, the Singularity cache and `NXF_OPTS`.
3. Saves a read-only copy of the project folder's first samplesheet as
   `oncoanalyser_input.run.csv`, after all other checks, so a run they
   stop saves nothing. Every run compares its samplesheet with the
   copy, byte for byte, by content and not path. If they differ, or
   cannot be compared, the script prints a `WARNING:` on stderr, after
   the `PRISM=` to `TMPDIR=` lines, and the run proceeds (user decision
   2026-12-31, supersedes 2026-12-30, when a difference stopped the
   run). `out/` then holds the groups of both samplesheets, and the
   post-processing reads all of them. The script never replaces,
   renames or removes the copy, so every later run with another
   samplesheet prints the warning again. A folder with `out/` and no
   copy (runs before this check) gets a NOTE, the copy is saved, and
   the run proceeds. If the copy cannot be saved (of two runs started
   together only one can save), the script says so and gives the error.
4. Makes a temp folder with `mktemp` under
   `/localscratch/soccin/oncoanalyser` and points `NXF_TEMP`,
   `SINGULARITY_TMPDIR`, `APPTAINER_TMPDIR` and `-Djava.io.tmpdir` at it.
   `TMPDIR` is `/localscratch` itself (user decision 2026-12-31): every
   task job inherits it, and SLURM logs an error and sets `/tmp` for a
   `TMPDIR` that does not exist on the task's node. Do not export a
   folder under `/localscratch/soccin` as `TMPDIR` in a script that
   submits jobs.
5. Runs `$PDIR/bin/nextflow run nf-core/oncoanalyser -revision 3.0.0`
   with `conf/genome_GRCh38_hmf.config`, `conf/iris.config` and
   `conf/params.yaml`, always with `-resume`.

Each config file has one job:

- `conf/ENV.sh`: environment variables only. `00.SETUP.sh` also sources
  it, so `NXF_VER` is defined once.
- `conf/iris.config`: infrastructure only (executor, partition choice,
  resource limits, retries, Singularity, task temp folders). No
  pipeline parameters.
- `conf/genome_GRCh38_hmf.config`: local reference data paths.
- `conf/params.yaml`: `mode`, `genome`, `outdir`. No `input`; the
  samplesheet is always a command-line argument.

Values that must stay in agreement across files:

- The Singularity cache path is in `conf/ENV.sh` (three variables) and
  in `singularity.cacheDir` in `conf/iris.config`.
- The temp root `/localscratch/soccin/oncoanalyser` is in
  `runOncoanalyser.sh`, `00.SETUP.sh`, `qcCohort.sh`, `cohortReport.sh`,
  `postOA.sh`, and twice in `conf/iris.config`
  (`beforeScript` and `runOptions`). `scripts/popSvSites.sh` has its
  own root, `/localscratch/soccin/popSvSites/$SLURM_JOB_ID`, and
  `scripts/buildSifImage.sh` has `/localscratch/soccin/buildSifImage/$SLURM_JOB_ID`.
- `00.SETUP.sh` checks the cache for the gridss image of oncoanalyser
  3.0.0 (`docker://quay.io/nf-core/gridss:2.13.2--1`, from
  `modules/local/virusbreakend/main.nf`; cached as
  `quay.io-nf-core-gridss-2.13.2--1.img`, the name Nextflow looks for)
  and builds it with `scripts/buildSifImage.sh` if missing. It is the
  only 3.0.0 image without a SIF on depot.galaxyproject.org. On a
  pipeline upgrade, check the tag and look for other such images.
- The output folder `out` is `outdir` in `conf/params.yaml` and
  `OUT_DIR` in `runOncoanalyser.sh` (NOTE for a folder with `out/` and
  no saved samplesheet).
- The pipeline version 3.0.0 is in `-revision` in `runOncoanalyser.sh`
  and in the reference path in `conf/genome_GRCh38_hmf.config`.
- `qcCohort.sh` uses the QSEE image of oncoanalyser 3.0.0
  (`hmftools-qsee:1.0--hdfd78af_0`, from `modules/local/qsee/main.nf`)
  and the QSEE 1.0 input file list. Check both on a pipeline upgrade,
  and with them `QSEE_JAR` (the jar path in the image, which holds the
  version; the script does not use the image's `qsee` wrapper because
  it sets a locale the image lacks) and `QSEE_KNOWN_MISSING` (the
  features the HMF cohort percentiles file is known to lack; also
  review it when the HMF resources, now `38_v3.0.0--8`, change).
- The PAR1 and PAR2 coordinates (`par_regions` in
  `scripts/orangeCnvReport.R` and `scripts/prismCnvReport.R`)
  and the docs that state them (`docs/CNV_REPORT.md` 3.6,
  `docs/SV_CNV_ISSUES.md` 1.2, `docs/prism_methods.md` section 4,
  and the `par_genes` about texts in `scripts/orangeCnvReport.R`
  and `scripts/prismCnvReport.R`).
- In `conf/iris.config`, `clusterOptions` (QOS) depends on the `queue`
  rule: it drops `--qos=priority` when the queue includes `cpushort`.
  Change them together.
- `README.md` is the install and how-to only (user decisions of
  2026-12-12): a short overview, then install, run and
  post-processing with one command and at most a line or two per
  step, then requirements, one-time cluster setup and pointers to
  `docs/`. Every line fits an 80-column window, code blocks included,
  so no tables. What a step reads, writes, checks or leaves out goes
  in `docs/oncoanalyser_3.0.0_WGS_instructions.md` section 7 and
  `docs/prism_methods.md`, never in the README; the list of output
  files is `docs/OUTPUT.md`. When a script, config or path changes,
  update those, and the README only if a command, path or requirement
  in it changed. A citation of a README section in another file is no
  reason to keep the section: change the README and fix the citation.

`scripts/makeOncoanalyserInput.R` builds the samplesheet from
`mapping.csv` (sample to IGO FASTQ folder) and `manifest.csv` (sample
to subject, group and type). It reads lane, library ID and flowcell
from the IGO path layout
`<run>_<flowcell>/Project_*/Sample_*_IGO_*/*_LNNN_R1_NNN.fastq.gz` and
writes one row per FASTQ pair. If the `Sample_*` folder name has no IGO
id (hSieve output, for example), the library ID is the `sample_id` and
the flowcell is field 3 of the first read name in the R1 file. Two FASTQ
pairs with the same sample, library, flowcell and lane (two chunks of
one lane, for example) stop the script. The flowcell is in the `info` column
because lane numbers repeat across flowcells and oncoanalyser builds
read group IDs from sample, library, lane and flowcell.

## Rules specific to this repo

- Releases: a `rel/vX.Y.Z` branch from master, an entry in
  `CHANGELOG.md`, the version in README "Version", then a
  `vX.Y.Z` tag on master. Prism is public: no sample names, sample IDs
  or patient data in any tracked file.
- No write to a node's `/tmp`, by any script, job or config. The head
  process uses the `mktemp` folder above. Each task gets
  `/localscratch/soccin/oncoanalyser/$SLURM_JOB_ID` from `beforeScript`,
  mounted over the container's `/tmp` and at its own path. Do not set
  `process.scratch = true`; it creates its folder under `/tmp` before
  `beforeScript` runs.
- No automatic cleanup of temp or work folders. The user removes them.
- The head script must not depend on `SLURM_*` variables, because it is
  also run directly. Use `mktemp`, not `$SLURM_JOB_ID`, for its temp
  folder.
- Nothing under `~`. `NXF_HOME`, `NXF_WORK` and the image cache are
  under `/scratch/core001/bic/socci` (the folder is `socci`; the
  username is `soccin`).
- Call `bin/nextflow`, never a global `nextflow`. It is installed by
  `00.SETUP.sh` and is not tracked in git. The version is pinned
  because Nextflow 26.04 made strict syntax the default.
- Do not set `cpus` or `memory` in `executor {}`; since Nextflow 26.10
  they cap SLURM tasks.
- Keep every `#SBATCH` line in the top comment block of a run script.
  The `sbatch` wrapper inserts its exports before the first line that
  is not blank or a comment. The wrapper's temp copies match `.*.sh.*`
  and are ignored by git.
- Do not add `cd "$SLURM_SUBMIT_DIR"` and do not pass `--export=` with
  a value other than `ALL`.
- `errorStrategy` retries every failure once; after that it retries
  every exit code except 1, because the WiGiTS tools exit 1 on real
  failures. Java `OutOfMemoryError` also exits 1, hence the one retry
  (memory grows with `task.attempt`). The last failure must return
  `'finish'`, which lets the running tasks complete; a `'retry'` beyond
  `maxRetries` kills them. Check a new pipeline's exit codes before
  reusing this.
- Tasks on `cmobic_cpu` and `cmobic_short` run with QOS `priority`.
  `cpushort` allows only `normal`, and SLURM has
  `EnforcePartLimits=ALL`: a job listed for several partitions must be
  valid in each one. `resourceLimits` (52 CPUs, 975 GB) follows from the
  same rule; see `docs/NF_SCRIPTING_INFO.md` section 6.
- Before resuming a run, change only process directives (`cpus`,
  `memory`, `time`, `queue`, `clusterOptions`, `errorStrategy`); they
  are not part of the task hash. `ext.*` values that a module script
  uses are, so changing them reruns that process and everything after
  it. `-resume` restarts `task.attempt` at 1, so a task that needed a
  retry for memory needs a larger starting value.
- The pipeline name is spelled "oncoanalyser". All other text uses US
  spelling.
- The repo layout follows https://github.com/soccin/adagio: `00.SETUP.sh`,
  `bin/`, `conf/`, `scripts/`, `docs/`.
