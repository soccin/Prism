# Prism outputs

What a run and the post-processing steps write, and where each file
is described. Everything goes to the project folder (the folder that
holds `Prism/`), nothing into `Prism/`. The paths below are the
defaults.

## Pipeline

From `runOncoanalyser.sh`:

- `out/`: the oncoanalyser results, one folder per group (`outdir` in
  `conf/params.yaml`)
- `oncoanalyser.<jobid>.out`: the head job log (sbatch only). Its
  first four lines:
  - `PRISM=`: the Prism folder and its git version (`git describe`)
  - `INPUT=`: the samplesheet, as an absolute path
  - `NXF_WORK=`: the work folder
  - `TMPDIR=`: `/localscratch` (the value task jobs inherit), then
    the head job temp folder
- `oncoanalyser_input.run.csv`: read-only copy of the samplesheet of
  the first run, never replaced. A later run whose samplesheet has
  other content prints a warning in its log and proceeds
  (`oncoanalyser_3.0.0_WGS_instructions.md` section 7)
- `.nextflow.log`, `.nextflow/`: Nextflow log and run history
- `/scratch/core001/bic/socci/Oncoanalyser/<YYYYMMDD_HHMMSS>`: the
  Nextflow work folder, a new one for each run

From `deliverLocal.sh`:

- `results/PDF/`, `results/HTML/`, `results/PNG/`: hard links to each
  group's ORANGE PDF, QSEE QC report (PDF and PNG), LINX HTML report,
  PURPLE circos plot and CUPPA plot

## Post-processing

Everything is under `res/prism/`. `postOA.sh` writes all of it in one
job; `qcCohort.sh` and `cohortReport.sh` can also be run alone. Its
SLURM log, `postOA.<jobid>.out`, ends with one status line per step.
It is moved to `out/logs/other/` if every step is OK; a failed job
leaves it in the project folder.

### `qc/hmf/`

From `qcCohort.sh`. `<set>` is `tumor_normal` or `tumor_only`: QSEE
runs the groups with a normal and those without separately.

- `multisample.qsee.vis.report.<set>.pdf`: one page per tumor
- `sample_ids.<set>.tsv`: the sample list given to QSEE
- `data/multisample.qsee.status.<set>.tsv.gz`: PASS, WARN or FAIL per
  sample and metric
- `data/multisample.qsee.vis.data.<set>.tsv.gz`: metric values per
  sample

Described in `oncoanalyser_3.0.0_WGS_instructions.md` section 7.

### `cohort/`

From `cohortReport.sh`.

- `prism_report.xlsx`: the genome-wide results of each sample (purity,
  ploidy, whole genome duplication, microsatellite status, mutational
  burden, HR status, viruses, DPYD status, quality checks), their
  counts over the cohort, and the virus, QC, signature and HLA tables.
  No mutations, copy number events or structural variants.
- `data/<table>.csv`: the same tables as CSV
- `cohort_report.FIX.txt`: only after a run that stopped because a
  sample has no Virus Interpreter file; it names the groups and says
  how to fix it. No script removes it

Described in `oncoanalyser_3.0.0_WGS_instructions.md` section 7.

### `db/`

From `postOA.sh`.

- `sv_cohort_filtered.parquet`: the SV event table. One row per
  somatic SV event: every record of PURPLE's `purple.sv.vcf.gz` (all
  FILTER values), with every field PURPLE, ESVEE and LINX wrote for
  it, region tracks, the same breakends in other groups and population
  SV sites.
- `sv_cohort_filtered.tsv.gz`: the same table as text
- `sv_cohort_filtered.columns.tsv`: its column dictionary
- `data/linx_somatic_<table>.tsv.gz`,
  `data/linx_germline_<table>.tsv.gz`: each per-sample LINX table of
  every group stacked into one, with `group_id` and `sample_id` in
  front. The germline tables hold the groups with a matched normal
  and are not written if no group has one
- `sv_cohort_filtered.columns.FIX.txt` and
  `sv_cohort_filtered.columns.new.csv`: only after a run that stopped
  because the table's columns differ from the column list; the first
  says what differs and how to fix it. No script removes them; a later
  run that completes prints a NOTE that they can be removed
- `bam_evidence/`: only from builds before the BAM read counts were
  removed (2026-12-30). No script uses it or removes it
- `manifest.tsv`: what each file holds, where it comes from, and its
  groups and rows
- `samples.tsv`: tumor, normal, run mode and LINX version per group
- `rows_per_sample.tsv`: the rows each group adds to each table

Described in `prism_methods.md` section 1. In R,
`Prism/examples/readSvCohort.R` loads the SV event table.

### `sv/`

- `prism_sv_report.xlsx` (`scripts/svReport.R`): the PASS somatic SV
  events with LINX's genes and fusions, four evidence flags and a
  high-confidence set. Sheets: `recurrent_gene`, `hc_fusions`, `genes`,
  `events_hc`, `events_all`, `rule`, `glossary`
- `prism_sv_events.csv`: its `events_all` sheet
- `orange_sv_report.xlsx` (`scripts/orangeSvReport.R`): every fusion
  and breakend ORANGE lists, each placed on its SV table event

Described in `SV_REPORT.md`; the ORANGE SV report in its section 13.

### `cnv/`

- `prism_cnv_report.xlsx` (`scripts/prismCnvReport.R`): the somatic
  copy number events of every gene, by PURPLE's driver rules applied
  to all genes
- `prism_cnv_gene_events.csv`: its `all_events` sheet
- `orange_cnv_report.xlsx` (`scripts/orangeCnvReport.R`): every gain,
  deletion and arm gain or loss ORANGE lists, with the PURPLE values
  each was built from

Both reports leave out the records of genes in PAR1 and PAR2, and the
chrX and chrY records of tumors without a matched normal. Sheet
`about` of each gives the rules and the counts.

Described in `CNV_REPORT.md`; the Prism CNV report in its section 5.

### `snv/`

- `prism_snv_report.xlsx` (`scripts/prismSnvReport.R`): the PASS
  somatic variants that change the protein, in protein-coding genes.
  PURPLE's driver flag is the column `driver`.
- `prism_snv_events.csv`: its `events_hc` sheet
- `orange_snv_report.xlsx` (`scripts/orangeSnvReport.R`): every
  somatic variant and MUTATION driver ORANGE lists, checked against
  the PURPLE files

No germline variants in either.

Described in `SNV_REPORT.md`.

## Logs

- `out/logs/<group>/`: the pipeline's task scripts and logs
- `out/logs/other/`: the post-processing logs: `postOA.<jobid>.out`
  (every step of `postOA.sh`) and `qsee_multisample.<set>.log`.
  `qcCohort.sh` and `cohortReport.sh` submitted alone write
  `qcCohort.<jobid>.out` and `cohortReport.<jobid>.out`. Each job
  moves its SLURM log there only when it succeeds; the log of a
  failed job stays in the project folder, where it shows the failure.
