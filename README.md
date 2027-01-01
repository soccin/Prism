# Prism

Prism runs [nf-core/oncoanalyser](https://nf-co.re/oncoanalyser/3.0.0)
3.0.0 (mode `wgts`, genome `GRCh38_hmf`) on IRIS (SLURM, Singularity),
then builds cohort tables and reports from its output.

- **Pipeline:** a samplesheet builder for IGO FASTQ folders, a run
  script and the configs. Nextflow fetches the pipeline; Prism holds
  no pipeline code.
- **Post-processing:** QC over all groups, a cohort report, an SV
  event table, and SV, CNV and SNV report workbooks.

Clone Prism into a project folder and run every command from that
folder. Results go there, not into `Prism/`.

## Install

```
cd <project folder>
git clone https://github.com/soccin/Prism.git Prism
./Prism/00.SETUP.sh
```

`00.SETUP.sh` installs the pinned Nextflow version into `Prism/bin`.
If the gridss image (VIRUSBREAKEND) is not in the image cache, it
submits a job to build it and waits for it (10 to 30 minutes).
Run it once per clone, and again if the image cache was emptied. On a
new cluster, do the steps in Cluster setup first.

## Run

Commands are shown with their default folders. The head of each
script lists its options.

1. Write `mapping.csv` (sample to IGO FASTQ folder) and `manifest.csv`
   (sample to subject, group and type) in the project folder, from the
   templates in `Prism/examples/`. Then build the samplesheet,
   `oncoanalyser_input.csv`:

   ```
   Rscript Prism/scripts/makeOncoanalyserInput.R
   ```

2. Start the pipeline as a SLURM job:

   ```
   sbatch ./Prism/runOncoanalyser.sh oncoanalyser_input.csv
   ```

   Results go to `out/`. The job log is `oncoanalyser.<jobid>.out`.
   Start a new cohort in a new project folder: a run with a different
   samplesheet prints a warning and adds its groups to the same `out/`.

3. Hard link each group's reports (ORANGE PDF, QSEE, LINX HTML, PURPLE
   and CUPPA plots) into `results/`:

   ```
   ./Prism/deliverLocal.sh
   ```

## Post-processing

Run this once the pipeline has finished. It reads `out/` and writes
under `res/prism/`. The optional `MANIFEST` is a CSV with `sample_id`
and `sample_class`, for the cohort report.

```
sbatch ./Prism/postOA.sh [-m MANIFEST]
```

One job does all of it: QC, the cohort report, the cohort tables and
the six reports. It ends with one status line per step and fails if any
step failed. Its log is `out/logs/other/postOA.<jobid>.out`.

What it writes under `res/prism/`:

- `qc/hmf/`: QSEE QC tables and PDF reports over all groups
- `cohort/`: the cohort report, `prism_report.xlsx`
- `db/`: the SV event table, `sv_cohort_filtered.parquet`, and the
  LINX tables of all groups
- `sv/`, `cnv/`, `snv/`: the report workbooks, one Prism report and
  one ORANGE report in each

Every file and what it holds: `docs/OUTPUT.md`.

## Resume a run

Pass the work folder of the earlier run as the second argument. It is
on the `NXF_WORK=` line at the top of that run's job log.

```
sbatch ./Prism/runOncoanalyser.sh oncoanalyser_input.csv WORK_DIR
```

- Resume from the same project folder with the same samplesheet, and
  start no other `nextflow run` there before the resume.
- If a task failed for lack of memory, raise its starting memory in
  `conf/iris.config` first. On a resume, retries start again at
  attempt 1.
- Changes to `cpus`, `memory`, `time`, the partition, the QOS or
  `errorStrategy` keep finished tasks cached.

## Cleanup

Nothing is removed automatically: neither the run's work folder (the
`NXF_WORK=` path) nor the temp folders under `/localscratch/soccin/`
on the nodes. Remove the work folder once the results are checked.

## Requirements

- `Rscript` with `tidyverse`, `fs`, `glue`, `openxlsx`, `jsonlite`,
  `nanoparquet` and the Bioconductor packages `GenomicRanges`,
  `IRanges` and `S4Vectors`, for the samplesheet and post-processing
- `python3` with `pyarrow`, for the cohort tables:
  `python3 -m pip install --user pyarrow`
- bcftools, for Cluster setup

## Cluster setup

Needed once per cluster, not per project: the files go to shared
folders that every project reuses.

1. Stage the oncoanalyser reference data:
   `docs/oncoanalyser_3.0.0_WGS_instructions.md` section 4.

2. Download the region tracks and population SV call sets that the
   cohort tables use (login node; downloads only), then reduce the
   call sets to site tables (a job):

   ```
   ./Prism/scripts/fetchTracks.sh
   sbatch ./Prism/scripts/popSvSites.sh
   ```

Paths, partitions and QOS are set for IRIS and user `soccin`. For
another cluster or user, change:

- the three files in `conf/`: Nextflow folders, Singularity cache,
  partitions, QOS, resource limits, task temp folders, reference data
- the `#SBATCH` lines and the `/localscratch/soccin/` temp folder of
  each job script, and the same temp folder in `00.SETUP.sh`
- the default `TRACK_DIR` in `postOA.sh`, `scripts/fetchTracks.sh` and
  `scripts/popSvSites.sh`
- the bcftools path in `scripts/popSvSites.sh` and in two scripts of
  `docs/scripts/`

## Docs

- `docs/OUTPUT.md`: every output file and what it holds
- `docs/oncoanalyser_3.0.0_WGS_instructions.md`: how the pipeline and
  each step above is run, in full, and why the settings were chosen
- `docs/prism_methods.md`: exact definitions of what post-processing
  computes, and its checks
- `docs/SV_REPORT.md`, `docs/CNV_REPORT.md`, `docs/SNV_REPORT.md`: the
  report workbooks
- `docs/ACTUAL_METHODS.md`: what the pipeline does at each step,
  checked against the code and the run's logs and files
- `docs/LINX_tables.md`, `docs/LINX_FUSION_DEFS.md`: the LINX tables
  Prism stacks, and how LINX defines a fusion
- `docs/SV_CNV_ISSUES.md`: what the Prism CNV report leaves open
- `docs/OA_AlgoKey.md`: what each Hartwig tool name means
- `docs/dbScheme/`: which output file first holds each per-sample value
- `docs/NF_SCRIPTING_INFO.md`: rules for Nextflow run scripts and
  configs on IRIS
- `examples/readSvCohort.R`: loads the SV event table in R

## Version

1.2.0. A run logs the Prism version (`git describe`) on the `PRISM=`
line of its log. Changes and known limits of each release are in
`CHANGELOG.md`; open work is in the GitHub issues:
https://github.com/soccin/Prism/issues
