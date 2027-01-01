# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Prism is a wrapper for nf-core/oncoanalyser 3.0.0 (mode `wgts`, genome
`GRCh38_hmf`) on IRIS (SLURM, Singularity), and the post-processing
that builds cohort tables and report workbooks from the finished
`out/`. It holds no pipeline code; Nextflow fetches the pipeline.

Prism is cloned into a project folder and every command is run from
that folder, not from inside `Prism/`. Everything a run writes (`out/`,
`res/prism/`, `.nextflow/`, logs) goes to the project folder, never
into the repo.

This file holds the rules and a map. The definitions are in `docs/`.

## Docs: read before a change, update with it

- Run script, `conf/`, `00.SETUP.sh`, any job script:
  `docs/NF_SCRIPTING_INFO.md` (each rule and the mistake behind it;
  also the starting point for the next wrapper repo) and
  `docs/oncoanalyser_3.0.0_WGS_instructions.md` (section 7: how each
  step is run).
- `postOA.sh`, the table scripts and every report script:
  `docs/prism_methods.md`, the methods record for the client and for
  papers (exact definitions, checks, dated user decisions).
- `svReport.R`, `orangeSvReport.R`: `docs/SV_REPORT.md`, and
  `docs/LINX_FUSION_DEFS.md` for LINX's fusion rules.
- `orangeCnvReport.R`, `prismCnvReport.R`: `docs/CNV_REPORT.md` and
  `docs/SV_CNV_ISSUES.md` section 1.
- `orangeSnvReport.R`, `prismSnvReport.R`: `docs/SNV_REPORT.md`.
- What the pipeline's tools do: `docs/ACTUAL_METHODS.md`. Keep its
  status labels (CONFIRMED, README, VARIANCE, OPEN).
- Output files: `docs/OUTPUT.md`.
- `docs/dbScheme/`: which output file first holds each per-sample
  value. `curated/` is edited by hand; `tables/` and `dbScheme.xlsx`
  are generated (`docs/dbScheme/README.md`).
- `README.md` is the install and how-to only: one command and at most
  a line or two per step, every line within 80 columns, no tables.
  What a step reads, writes, checks or leaves out goes in the docs
  above. Change the README only if a command, path or requirement in
  it changed.

## Commands

From the project folder (the parent of `Prism/`). The head of each
script gives its arguments and defaults.

```
./Prism/00.SETUP.sh                                     # once per clone: Nextflow into Prism/bin, gridss image if missing
Rscript Prism/scripts/makeOncoanalyserInput.R [mapping.csv] [manifest.csv] [output.csv]
sbatch ./Prism/runOncoanalyser.sh INPUT.csv [WORK_DIR]  # without sbatch: in the current shell
./Prism/deliverLocal.sh [OUT_DIR] [RESULTS_DIR]         # hard link reports into results/
sbatch ./Prism/postOA.sh [-t TRACK_DIR] [-m MANIFEST] [OUT_DIR]  # all post-processing in one job; about 10 minutes for 14 groups
sbatch ./Prism/qcCohort.sh [OUT_DIR]                    # part of postOA.sh; can run alone
sbatch ./Prism/cohortReport.sh [-m MANIFEST] [OUT_DIR]  # part of postOA.sh; can run alone
./Prism/scripts/fetchTracks.sh [TRACK_DIR]              # once per cluster; login node, downloads only
sbatch ./Prism/scripts/popSvSites.sh [TRACK_DIR]        # once per cluster, after fetchTracks.sh
```

`WORK_DIR` is the Nextflow work folder of an earlier run; pass it to
resume that run, from the same project folder with the same
samplesheet.

A report script can be run alone with `Rscript --vanilla
Prism/scripts/<name>.R`: `svReport.R [DB_DIR] [OUT_DIR] [OA_DIR]`, the
other five `[OUT_DIR] [DB_DIR] [<SV|CNV|SNV>_DIR]`. Run
`orangeSvReport.R` after `svReport.R`. Run `prismCnvReport.R` and the
two SNV reports as a job (the SNV reports read every somatic VCF).

Check and rebuild scripts:

```
Rscript --vanilla Prism/docs/scripts/checkSvCohort.R [OUT_DIR] [DB_DIR] [HMF_DIR]           # postOA.sh step 4
Rscript --vanilla Prism/docs/scripts/spotCheckSvCohort.R OUT_DIR DB_DIR TRACK_DIR HMF_DIR  # as a job, about 9 minutes
Rscript --vanilla Prism/docs/scripts/checkLinx.R [OUT_DIR]                                 # LINX rows of ACTUAL_METHODS.md
sbatch ./Prism/docs/scripts/countVcfFilters.sh OUT_DIR RESULT_DIR                          # FILTER counts for ACTUAL_METHODS.md
./Prism/docs/scripts/testSamplesheetWarning.sh PRISM_DIR TEST_ROOT                         # TEST_ROOT must not exist, outside the repo
Rscript Prism/docs/dbScheme/scripts/fetchOrangeDatamodel.R orange-v5.0.1 DATAMODEL_DIR
Rscript Prism/docs/dbScheme/scripts/buildScheme.R --datamodel DATAMODEL_DIR --out-dir out
```

Do not start a pipeline run or submit a job unless the user asks.

## Checks after a change

There is no test suite. From the project folder:

```
bash -n Prism/<script>.sh
shellcheck -x Prism/runOncoanalyser.sh Prism/00.SETUP.sh Prism/deliverLocal.sh Prism/qcCohort.sh Prism/cohortReport.sh Prism/postOA.sh Prism/scripts/fetchTracks.sh Prism/scripts/popSvSites.sh Prism/scripts/buildSifImage.sh Prism/docs/scripts/countVcfFilters.sh Prism/docs/scripts/testSamplesheetWarning.sh
Rscript --vanilla -e "for (f in Sys.glob(c('Prism/scripts/*.R', 'Prism/docs/scripts/*.R', 'Prism/docs/dbScheme/scripts/*.R', 'Prism/examples/*.R'))) invisible(parse(f))"
python3 -c 'import ast,sys; ast.parse(open(sys.argv[1]).read())' Prism/scripts/tsvToParquet.py
Prism/bin/nextflow -log /localscratch/soccin/<task>/lint.log lint Prism/conf/iris.config
PRISM_DIR=$PWD/Prism Prism/bin/nextflow -log /localscratch/soccin/<task>/config.log -c Prism/conf/iris.config config -flat
```

- `bash -n` checks only its first file: one call per script, for the
  same files as the `shellcheck` line.
- `shellcheck` reports SC1091 for `source "$PDIR/conf/ENV.sh"`; that
  is expected.
- `-c` goes before `config`. In the `config -flat` output,
  `beforeScript` and `singularity.runOptions` must show
  `$SLURM_JOB_ID` literally, and PURPLE's `containerOptions` an
  absolute path (`null/...` means `PRISM_DIR` is not set).
- Without `-log`, `lint` and `config` rotate the run's `.nextflow.log`
  in the current folder.
- After a change to `svCohort.R`, rerun `checkSvCohort.R`. It does not
  recompute the computed columns (region, `xs_*`, population): after a
  change to them, also run `spotCheckSvCohort.R` as a job and record
  the result in `docs/prism_methods.md` section 1.5.
- After a change to the samplesheet warning, run
  `testSamplesheetWarning.sh`.
- To check a resource request without submitting: `/usr/bin/sbatch
  --test-only -p <partitions> --qos=<qos> -c <cpus> --mem=<MB>M
  -t <time> --wrap=true`.

## The pipeline run

`runOncoanalyser.sh` is the only entry point to the pipeline. It:

1. Finds the Prism folder (`PDIR`). Under `sbatch` the script runs
   from the SLURM spool folder, so it tries the folder of `$0`, then
   `SBATCH_SCRIPT_DIR` (set by the user's `~/bin/sbatch` wrapper),
   then `Command=` of `scontrol show job`. A candidate must hold
   `conf/iris.config` (`is_prism_dir`, copied in `qcCohort.sh`,
   `cohortReport.sh` and `postOA.sh`; change all four together).
2. Sources `conf/ENV.sh` (`NXF_VER`, `NXF_HOME`, a new timestamped
   `NXF_WORK`, the Singularity cache) and exports `PRISM_DIR`, the
   absolute path of `PDIR`, for `conf/iris.config`.
3. Saves a read-only copy of the project folder's first samplesheet,
   `oncoanalyser_input.run.csv`, and never replaces it. A run with a
   different samplesheet prints a `WARNING:` and proceeds (user
   decision 2026-12-31); `out/` then holds the groups of both.
4. Makes a temp folder with `mktemp` under
   `/localscratch/soccin/oncoanalyser` for `NXF_TEMP`,
   `SINGULARITY_TMPDIR`, `APPTAINER_TMPDIR` and `-Djava.io.tmpdir`.
   `TMPDIR` is `/localscratch` itself: task jobs inherit it, and SLURM
   sets `/tmp` for a `TMPDIR` that does not exist on the task's node.
   Do not export a folder under `/localscratch/soccin` as `TMPDIR` in
   a script that submits jobs.
5. Runs `$PDIR/bin/nextflow run nf-core/oncoanalyser -revision 3.0.0`
   with the three files below, always with `-resume`.

Each config file has one job:

- `conf/ENV.sh`: environment variables only (also sourced by
  `00.SETUP.sh`).
- `conf/iris.config`: infrastructure only. No pipeline parameters.
- `conf/genome_GRCh38_hmf.config`: local reference data paths.
- `conf/params.yaml`: `mode`, `genome`, `outdir`. No `input`; the
  samplesheet is always a command-line argument.
- `conf/circos_housekeeping.conf`: raises Circos' limit of points per
  track; `conf/iris.config` mounts it into the PURPLE container.

## Post-processing

`postOA.sh` runs, in one job: `qcCohort.sh`, `cohortReport.sh`, four
table steps, then `svReport.R`, `orangeSvReport.R`, the two CNV
reports and the two SNV reports. No step reads a BAM.

- A step runs only if the steps it needs succeeded: everything after
  the two shell scripts needs step 1; steps 3, 4 and `svReport.R` need
  step 2; step 4 also needs step 3; `orangeSvReport.R` needs
  `svReport.R`. A failed step does not stop the others.
- The job ends with one status line per step (OK, FAILED, SKIPPED),
  with the count of unexpected warning lines (`WARNING_RE`,
  `EXPECTED_RE`), and exits 1 if any step is not OK.
- Its SLURM log is moved to `out/logs/other/` only if every step is
  OK; a failed job leaves it in the project folder (the same in
  `qcCohort.sh` and `cohortReport.sh`).

The table steps write to `res/prism/db/`:

1. `scripts/postOA.R` stacks each per-sample LINX table of every group
   into `data/`, lines copied as the tool wrote them. Each table has a
   row in `linx_tables`, from which `manifest.tsv` is written.
2. `scripts/svCohort.R` writes `sv_cohort_filtered.tsv.gz`, the core
   table: one row per event of PURPLE's somatic SV VCF (all FILTER
   values) with the VCF, ESVEE and LINX fields, region tracks, the
   same breakends in other groups (`xs_*`) and population SV sites.
   - Its column dictionary must equal
     `docs/sv_cohort_filtered.columns.csv`, for every cohort. On a
     difference the run stops before writing the table and writes
     `sv_cohort_filtered.columns.FIX.txt` with the cause and commands.
   - No type is taken from the values. A new column needs a branch in
     `describe()` and a type: an entry in `SOURCE_TYPE` or
     `LIST_ELEMENT_TYPE` for an ESVEE or LINX column (from the tool's
     source, not from one cohort's values), else a branch in
     `column_type()`.
   - Call GenomicRanges through its namespace; attaching it masks
     `fs::path` and dplyr verbs.
3. `scripts/tsvToParquet.py` writes the Parquet copy, typed by the
   dictionary.
4. `docs/scripts/checkSvCohort.R` rebuilds every VCF record and ESVEE
   and LINX row from the table, compares them with the source files,
   and checks every Parquet cell against the TSV.

The reports go to `res/prism/{sv,cnv,snv}/`, one Prism report and one
ORANGE report in each. An ORANGE report lists ORANGE's JSON records
unchanged, checks them against the tool's files by ORANGE 5.0.1's
rules and stops on any difference. The Prism CNV report applies PURPLE
4.4's copy number driver rules to every gene; the Prism SNV report
keeps PASS variants with a protein-changing canonical effect in
protein-coding genes. Both recompute PURPLE's driver catalog rows and
stop on any difference. The SV report (PASS events, LINX genes and
fusions, four evidence flags) reads the SV table, which is the
evidence store, not the deliverable.

## Project rules (user decisions)

The full text, with dates, is in `docs/prism_methods.md` "Project
rule".

- Do not infer biology; preserve what the tools wrote. The tables
  remove no record, and every value a tool wrote can be recovered
  exactly. Anything added is a documented extra column. A confidence
  tier is a column, never a filter.
- Nothing may fail silently. Every assumption is checked on every row,
  and a failed check stops the run and names the column.
- Never write 0 for NA or NA for 0: a count is 0 only if a search
  found nothing, and empty if there was nothing to search.
- Reports select only by dated user decisions; record each new one
  with its date in the report's doc.
- Two classes of copy number records are left out of both CNV reports
  as unreliable: genes in PAR1 or PAR2, in every sample (2026-12-05),
  and chrX and chrY of tumors without a normal (2026-12-11). SV and
  SNV reports keep them. A new case needs the conditions listed in
  "Project rule".
- The Prism CNV report has no germline copy number and neither SNV
  report has germline variants (germline reporting can need IRB
  approval).
- A statement about what a Hartwig tool does goes into a doc only
  after it is checked in the tool's source at the tag the run used
  (sparse clone of `hartwigmedical/hmftools` at e.g. `linx-v2.3.1`)
  and, where possible, against the run's files. Cite the class and
  method. Tool READMEs are not trusted; record a disagreement in
  `docs/ACTUAL_METHODS.md` section 5.
- Prism is public: no sample names, sample IDs or patient data in any
  tracked file or GitHub issue. Generated `docs/dbScheme` tables hold
  only all/some/none and counts.
- Deliverables go under `res/prism/` in the project folder: the files
  people read at the top of each folder, machine tables in `data/`.
  Logs go to `out/logs/other/`; nothing else is written into `out/`.
- `deliverLocal.sh` is to be redesigned around `res/prism/`; do not
  change it until then.

## Values that must agree across files

- Singularity cache path: `conf/ENV.sh` (three variables) and
  `singularity.cacheDir` in `conf/iris.config`.
- Temp root `/localscratch/soccin/oncoanalyser`: `runOncoanalyser.sh`,
  `00.SETUP.sh`, `qcCohort.sh`, `cohortReport.sh`, `postOA.sh`, and
  twice in `conf/iris.config` (`beforeScript`, `runOptions`).
  `scripts/popSvSites.sh` and `scripts/buildSifImage.sh` have their
  own roots under `/localscratch/soccin/`.
- Output folder `out`: `outdir` in `conf/params.yaml` and `OUT_DIR` in
  `runOncoanalyser.sh`.
- Pipeline version 3.0.0: `-revision` in `runOncoanalyser.sh` and the
  reference path in `conf/genome_GRCh38_hmf.config`.
- In `conf/iris.config`, `clusterOptions` drops `--qos=priority` when
  the `queue` rule includes `cpushort`. Change the two together.
- PAR1 and PAR2 coordinates: `par_regions` and the `par_genes` about
  texts in `scripts/orangeCnvReport.R` and `scripts/prismCnvReport.R`,
  `docs/CNV_REPORT.md` 3.6, `docs/SV_CNV_ISSUES.md` 1.2,
  `docs/prism_methods.md` section 4.

On a pipeline or tool upgrade, also check:

- the gridss image tag in `00.SETUP.sh` (the only 3.0.0 image without
  a SIF on depot.galaxyproject.org), and look for other such images;
- in `qcCohort.sh`, the QSEE image, `QSEE_JAR`, the input file list
  and `QSEE_KNOWN_MISSING` (the last also when the HMF resources
  change);
- the Circos paths in the PURPLE image (`/usr/local/etc/`), used in
  `conf/iris.config` and `conf/circos_housekeeping.conf`;
- every tool rule the reports recompute (ORANGE, PURPLE, LINX), in the
  tool's source, and `docs/ACTUAL_METHODS.md`.

## Infrastructure rules

The reasons are in `docs/NF_SCRIPTING_INFO.md`.

- No write to a node's `/tmp`, by any script, job or config. Each task
  gets `/localscratch/soccin/oncoanalyser/$SLURM_JOB_ID` from
  `beforeScript`, mounted over the container's `/tmp`. Do not set
  `process.scratch = true`.
- The head script must not depend on `SLURM_*` variables; it is also
  run directly. Use `mktemp`, not `$SLURM_JOB_ID`, for its temp folder.
- No automatic cleanup of temp or work folders. The user removes them.
- Nothing under `~`. `NXF_HOME`, `NXF_WORK` and the image cache are
  under `/scratch/core001/bic/socci` (the folder is `socci`; the
  username is `soccin`).
- Call `bin/nextflow`, never a global `nextflow`. The version is
  pinned; `00.SETUP.sh` installs it and git does not track it.
- Do not set `cpus` or `memory` in `executor {}`.
- Keep every `#SBATCH` line in the top comment block of a script. Do
  not add `cd "$SLURM_SUBMIT_DIR"`. Do not pass `--export=` with a
  value other than `ALL`.
- `errorStrategy` retries every failure once, then every exit code
  except 1 (the WiGiTS tools exit 1 on real failures). The last
  failure must return `'finish'`; a `'retry'` beyond `maxRetries`
  kills the running tasks.
- Tasks on `cmobic_cpu` and `cmobic_short` run with QOS `priority`;
  `cpushort` allows only `normal`. A job listed for several partitions
  must be valid in each one, hence `resourceLimits` (52 CPUs, 975 GB).
- Before resuming a run, change only process directives (`cpus`,
  `memory`, `time`, `queue`, `clusterOptions`, `errorStrategy`).
  `ext.*` values are part of the task hash. `-resume` restarts
  `task.attempt` at 1, so a task that needed a retry for memory needs
  a larger starting value.

## Repo conventions

- Releases: a `rel/vX.Y.Z` branch from master, an entry in
  `CHANGELOG.md`, the version in README "Version", then a `vX.Y.Z` tag
  on master.
- Open work is tracked in the GitHub issues of `soccin/Prism`, not in
  a file.
- The pipeline name is spelled "oncoanalyser". All other text uses US
  spelling.
- The layout follows https://github.com/soccin/adagio: `00.SETUP.sh`,
  `bin/`, `conf/`, `scripts/`, `docs/`.
