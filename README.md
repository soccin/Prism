# Prism

Wrapper script to run nf-core/oncoanalyser

Runs [nf-core/oncoanalyser](https://nf-co.re/oncoanalyser/3.0.0) 3.0.0
(WGS/WTS mode, genome GRCh38_hmf) on IRIS (SLURM, Singularity).

## Version and status

Version 1.1.0. Changes per release are in `CHANGELOG.md`. A run logs
the Prism version (`git describe`) on its `PRISM=` line.

Stable in this release: the run script and configs, the samplesheet
builder, and the post-pipeline steps 4 to 12 below, each checked on a
full cohort run. Not yet:

- The paths, partitions and QOS are for IRIS and user `soccin` (see
  Site settings); another site needs its own `conf/` and paths.
- The Prism CNV report (step 10) is by gene; copy number segments
  are not yet events of their own (`docs/SV_CNV_ISSUES.md` 1.4,
  1.5). No report combines SV and copy number by gene; that is left
  to the cohort reports that will replace the current ones.
- `deliverLocal.sh` (step 3) is to be redesigned around `res/prism/`.
- The resource settings in `conf/iris.config` are not yet checked
  against the trace of the second full run (`ISSUES.md` 2).
- Open items are in `ISSUES.md`.

## Install

Clone Prism into the project folder, then install Nextflow into
`Prism/bin`:

```
cd <project folder>
git clone https://github.com/soccin/Prism.git Prism
./Prism/00.SETUP.sh
```

`00.SETUP.sh` installs the Nextflow version pinned by `NXF_VER` in
`conf/ENV.sh`. `bin/nextflow` is not tracked in git.

## Run

All commands are run from the project folder.

1. Write `mapping.csv` and `manifest.csv` (templates in `examples/`),
   then build the samplesheet:

   ```
   Rscript Prism/scripts/makeOncoanalyserInput.R mapping.csv manifest.csv oncoanalyser_input.csv
   ```

   It needs `Rscript` with `dplyr`, `purrr`, `readr`, `stringr`,
   `tidyr`, `fs` and `glue`.

2. Start the pipeline, as a SLURM job or in the current shell:

   ```
   sbatch ./Prism/runOncoanalyser.sh oncoanalyser_input.csv
   ./Prism/runOncoanalyser.sh oncoanalyser_input.csv
   ```

   `./Prism/runOncoanalyser.sh -h` prints the usage.

3. After the run, collect the reports for delivery:

   ```
   ./Prism/deliverLocal.sh [OUT_DIR] [RESULTS_DIR]
   ```

   It hard links each group's ORANGE PDF, QSEE QC report (PDF and
   PNG), LINX HTML report, PURPLE circos plot and CUPPA plot from
   `OUT_DIR` (default `out`) into `RESULTS_DIR/PDF`,
   `RESULTS_DIR/HTML` and `RESULTS_DIR/PNG` (default `results`). Both
   folders must be on the same file system. Rerun it to add new
   files; existing links are skipped.

4. Run QSEE (Hartwig's QC tool) once over all groups, as a SLURM job
   or on a compute node:

   ```
   sbatch ./Prism/qcCohort.sh [OUT_DIR]
   ```

   oncoanalyser runs QSEE once per group. This runs it over all
   groups and gives one QC status table, one metric table and one PDF
   (one page per tumor) for each set of groups (`tumor_normal`,
   `tumor_only`), in `res/prism/qc/hmf/` next to `OUT_DIR`: the PDFs
   and sample lists at the top, the tables in `data/`. Its logs go to
   `OUT_DIR/logs/other/`. The two sets are run separately because QSEE
   needs a normal for every tumor or for none. A group without exactly
   one PURPLE purity file is skipped with a message. It stops if a
   group has more than one normal, if there is no group, or if the
   QSEE image, the `params_*.json` of the run or a reference file is
   missing.

5. Write the cohort report, as a SLURM job or on a compute node:

   ```
   sbatch ./Prism/cohortReport.sh [-m MANIFEST] [OUT_DIR]
   ```

   It reads the result tables of every group and writes
   `res/prism/cohort/prism_report.xlsx`, with one CSV per table in
   `data/`. Sheets: `samples` (the genome-wide results of each sample:
   purity, ploidy, whole genome duplication, microsatellite status,
   mutational burden, HR status, viruses, DPYD status, quality
   checks), `cohort_summary` and `summary_full` (their counts over the
   cohort), `viruses`, `qc` (QSEE warnings and failures),
   `signatures` and `hla`; the last two are `manifest`, which says
   what each sheet holds, and `glossary`, which explains every
   column, once. It counts and lists; it applies no significance test
   and leaves no sample out. Mutations, copy number events and
   structural variants are not in it (user decision 2026-12-11): they
   are in the SV, CNV and SNV reports (steps 7 to 12).

   - `MANIFEST`: CSV with `sample_id` (tumor sample) and
     `sample_class` (for example `Tumor`, `CellLine`); other columns
     are copied to the `samples` sheet as written. Without it every
     sample has class `Tumor`.
   - It stops if no group has a PURPLE purity file, if the manifest
     has no `sample_id` or `sample_class` column, if a sample of the
     run is missing from the manifest or listed twice, or if a
     `sample_class` is empty. Manifest rows of samples that are not
     in the run are dropped without a message.

   It needs `Rscript` on the `PATH`, with the R packages `tidyverse`,
   `fs` and `openxlsx`. A rerun replaces the workbook and the CSVs it
   writes; it deletes no other file.

6. Build the cohort tables, as a SLURM job or on a compute node. Once
   per site, download the region tracks and population SV call sets
   (login node, downloads only) and reduce the call sets to site tables
   (a job). Once per run, count the reads at every SV breakend in every
   BAM (an array job, one task per BAM) before `postOA.sh`:

   ```
   ./Prism/scripts/fetchTracks.sh [TRACK_DIR]
   sbatch ./Prism/scripts/popSvSites.sh [TRACK_DIR]
   ./Prism/bamEvidence.sh [OUT_DIR]                    # prints the sbatch command
   sbatch --array=0-N ./Prism/bamEvidence.sh [OUT_DIR]
   sbatch ./Prism/postOA.sh [-t TRACK_DIR] [OUT_DIR]
   ```

   `fetchTracks.sh` writes GIAB v3.6 GRCh38 stratifications (mappability,
   segmental duplications, tandem repeats, satellites, GC extremes, gaps
   and other difficult regions), the ENCODE blacklist v2, UCSC
   RepeatMasker and centromeres, and four short-read population SV call
   sets (gnomAD-SV v4.1, 1000 Genomes high coverage, and gnomAD-SV v2.1
   and CCDG from dbVar) to `TRACK_DIR`, with `TRACK_DIR/tracks.tsv`
   (source URL, date, md5, md5 check where the source publishes one).
   `popSvSites.sh` (bcftools) writes `TRACK_DIR/<source>/sites.tsv.gz`
   from each call set. `bamEvidence.sh` (python3 with pysam) writes
   `res/prism/db/bam_evidence/<sample>.bam_evidence.tsv.gz` for each
   tumor and normal; it reads `res/prism/db/samples.tsv`, so on a new
   run start `postOA.sh` once first (it stops at step 2 without the
   BAM counts), or run its first step alone, as a job (`Rscript
   --vanilla Prism/scripts/postOA.R --out-dir out --res-dir
   res/prism/db`).

   `postOA.sh` writes to `res/prism/db/`:
   - `data/linx_*.tsv.gz`: each per-sample LINX table of every group
     stacked into one table, with `group_id` and `sample_id` in front.
     Lines are copied as LINX wrote them. Somatic `svs`, `clusters`,
     `links`, `breakend`, `fusion`, `drivers` and `driver_catalog` for
     every group; germline `svs`, `breakend`, `disruption`, `clusters`,
     `links` and `driver_catalog` for groups with a matched normal.
   - `sv_cohort_filtered.parquet`: the SV event table, the core
     analysis table and the evidence store behind the SV report (step
     7). One row per somatic SV event: every record of
     PURPLE's `purple.sv.vcf.gz` (all FILTER values; nothing left out),
     with every field PURPLE (VCF INFO and FORMAT of tumor and normal),
     ESVEE (`breakend.tsv`) and LINX (SV, cluster, breakends per
     transcript, fusions, links, cluster drivers) wrote for it, the
     driver gene panel role (ONCO, TSG) of each gene at a breakend and
     the gene at each fusion's 5' and 3' breakend, the region tracks at
     each breakend, whether the same breakend or pair is in other
     groups' calls, read counts at each breakend recounted in every BAM
     (`bamEvidence.sh`, run first), and matching sites in short-read
     population SV call sets (gnomAD-SV, 1000 Genomes, dbVar;
     `scripts/popSvSites.sh`). Key columns come first (event, genes,
     fusions, drivers, copy number, support). Unpacked for analysis: fixed pairs
     (AD, CIPOS, IHOMPOS, TPR) split into two columns, fields equal on
     both breakends stored once per event, columns that repeat another
     column dropped, each step checked on every row. Typed (integer,
     double, boolean, string); lists of any length are arrays. In R,
     `source("Prism/examples/readSvCohort.R")` loads it as `sv` with
     its dictionary `sv_dict` and helpers for the list columns
     (`sv_find()`, `sv_transcripts()`, `sv_fusions()`, `sv_links()`,
     `sv_cluster_drivers()`, and `sv_flatten()` to join every list
     with `|`, one row per event; it needs `tidyverse`, `fs` and
     `nanoparquet`); in Python, read it with pyarrow or polars.
   - `sv_cohort_filtered.tsv.gz`: the same table as text; lists joined
     with `|` (VCF lists with `,`, LINX `svs.tsv` lists with `;`).
   - `sv_cohort_filtered.columns.tsv`: for every column of that table,
     its description, type, list separator and count column, and its
     number of non-empty values.
   - `manifest.tsv` (what each file holds, where it comes from, its
     groups and rows), `samples.tsv` (tumor, normal, run mode and LINX
     version per group) and `rows_per_sample.tsv`.

   As its last step it rebuilds every PURPLE VCF record and ESVEE row
   from the table, recomputes the gene roles and fusion genes, and
   checks the Parquet file against the TSV
   (`docs/scripts/checkSvCohort.R`). It stops if a file is missing, if
   the files of a table do not match, if the SV events do not account
   for every PURPLE record and LINX row, if the BAM counts do not match
   the PURPLE records one to one, if an unpacking step finds a row that
   breaks its assumption, if the column dictionary differs from its
   reviewed copy `docs/sv_cohort_filtered.columns.csv`, if a value does
   not fit its column's type, or if a check fails. It needs `Rscript`
   with `tidyverse`, `fs`, `nanoparquet` and the Bioconductor packages
   `GenomicRanges`, `IRanges` and `S4Vectors`, and `python3` with
   `pyarrow`. A rerun replaces the files. The definitions of the columns
   (events, layout, joins, gene roles, fusion genes, unpacking rules,
   types, region tracks, cross-sample counts, BAM evidence, population
   matches) are in `docs/prism_methods.md`.

   After a build, `docs/scripts/spotCheckSvCohort.R` recomputes the
   region, cross-sample, BAM and population columns of a random sample
   of events by a second method (bcftools, samtools) and compares them
   with the table (run it as a job; about 10 minutes). It and
   `docs/scripts/checkLinx.R` need `Rscript` with `tidyverse` and
   `fs`; `docs/scripts/checkSvCohort.R` also needs `nanoparquet`.

7. Build the SV report from the SV event table (about a minute, little
   memory; run it after every `postOA.sh` build):

   ```
   Rscript --vanilla Prism/scripts/svReport.R [DB_DIR] [OUT_DIR] [OA_DIR]
   ```

   It reads `res/prism/db/sv_cohort_filtered.parquet`, and the Ensembl
   data and known fusion file LINX used (found from LINX's task
   scripts under `OA_DIR`, default `out`) for gene biotypes and bands.
   It writes
   `res/prism/sv/prism_sv_report.xlsx` and
   `res/prism/sv/prism_sv_events.csv`. The workbook has one row per
   PASS somatic SV event (`events_all`) with LINX's genes and fusions
   and five evidence flags (split reads in the group's own normal; the
   same event in other groups' calls or BAMs; a population SV site
   matching both breakpoints; a LINX ARTIFACT cluster; a low-mappability
   or blacklisted region). Events with no flag and a protein-coding
   gene are `events_hc`. The first sheet, `recurrent_gene`, counts for
   each fusion partner gene the tumors in which it is in an in-frame
   coding fusion and in any fusion (each gene once per tumor; genes in
   2 or more tumors), with the tumors behind each count. The
   `fusion_events` sheet has one row per LINX
   fusion per tumor (fusions of two different genes with at least one
   protein-coding partner; LINX fusions of a gene with itself are left
   out of it and of the gene fusion counts, and kept on the events
   sheets), with LINX's frame (`phased`), what the join would encode
   (`join_type`), the transcripts and exons joined, the break positions
   and the SV events behind it. The `genes` sheet (protein-coding genes
   with 2 or more tumors in at least one count) counts tumors over
   high-confidence and over all PASS events and lists the tumors
   (`samples`); `rule` defines the flags and what each removes;
   `glossary` describes every column. It needs
   `Rscript` with `tidyverse`, `fs`, `nanoparquet` and `openxlsx`.
   Details, including the LINX rules behind each gene column:
   `docs/SV_REPORT.md`.

8. Collect the SV records of the ORANGE JSON files (seconds; run it
   after `svReport.R`):

   ```
   Rscript --vanilla Prism/scripts/orangeSvReport.R [OUT_DIR] [DB_DIR] [SV_DIR]
   ```

   It writes `res/prism/sv/orange_sv_report.xlsx`: every ORANGE fusion,
   somatic breakend and germline breakend of every sample, with the
   ORANGE fields unchanged, each placed on its SV table event with the
   event's FILTER and its SV report flags and `high_confidence`. It
   also needs `jsonlite`. Details: `docs/SV_REPORT.md` section 13.

9. Collect the copy number records of the ORANGE JSON files (seconds;
   needs only `res/prism/db/samples.tsv` from step 6):

   ```
   Rscript --vanilla Prism/scripts/orangeCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
   ```

   It writes `res/prism/cnv/orange_cnv_report.xlsx`: every ORANGE
   somatic and germline gain or deletion and every arm gain or loss of
   every sample, with the ORANGE fields unchanged and the PURPLE values
   each was built from, and the driver gene panel the run used. It
   stops if any record or value, except the expression fields (`tpm`,
   `tpmPercentile`, `tpmFoldChange`) and `plotFilename`, differs from
   what ORANGE's rules give from the PURPLE files. After that check it
   leaves out:
   - the gain and deletion records of genes in PAR1 and PAR2 (CRLF2
     and PPP2R3B on the panel), in every sample, because PURPLE cannot
     call their copy number reliably (`docs/SV_CNV_ISSUES.md` 1.2);
   - the gain, deletion and arm records on chrX and chrY of every
     tumor without a matched normal (user decision of 2026-12-11):
     both sex calls of such a tumor come from the tumor alone, and the
     chrX and chrY calls depend on the sex, so they would mix an
     uncertain sex call with real events. Tumors with a normal keep
     them, except the PAR genes. SV and SNV reports keep chrX and chrY
     of every tumor.

   Sheet `about` gives each rule and the number of records left out.
   It needs `Rscript` with `tidyverse`, `fs`, `jsonlite` and
   `openxlsx`. Details: `docs/CNV_REPORT.md`.

10. Build the Prism CNV report (as a SLURM job or on a compute node;
    under a minute; needs only `res/prism/db/samples.tsv` from step
    6):

    ```
    Rscript --vanilla Prism/scripts/prismCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
    ```

    It writes `res/prism/cnv/prism_cnv_report.xlsx` and
    `prism_cnv_gene_events.csv`: the somatic copy number events
    (AMP, PARTIAL_AMP, DEL, HET_DEL, LOH) of every gene of PURPLE's
    gene table in every tumor, by PURPLE's own rules applied to all
    genes instead of only the driver gene panel, with no REPORTED
    selection. First come the tumors with AMP or DEL per gene
    (`genes`) and the main event table (`events_hc`): AMP above the
    threshold (no amplification candidates) and DEL, of
    protein-coding genes, that PURPLE's QC rule keeps. Then every
    chromosome arm with ORANGE's gain/loss call (`arms`), and at the end
    every record (`all_events`, also the CSV), where PURPLE's QC rule
    that drops records without SV support is a column, not a filter.
    It stops unless its records for the panel genes are exactly
    PURPLE's catalog rows. It leaves out the same records as step 9:
    genes in PAR1 and PAR2, and chrX and chrY (genes and arms) of
    tumors without a matched normal. No germline copy number. It needs `Rscript`
    with `tidyverse`, `fs` and `openxlsx`. Details:
    `docs/CNV_REPORT.md`; open points: `docs/SV_CNV_ISSUES.md`
    section 1.

11. Collect the small variant records of the ORANGE JSON files (as a
    SLURM job; it reads every somatic VCF; needs only
    `res/prism/db/samples.tsv` from step 6):

    ```
    Rscript --vanilla Prism/scripts/orangeSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
    ```

    It writes `res/prism/snv/orange_snv_report.xlsx`: every ORANGE
    somatic variant (SNV, MNV, indel) and MUTATION driver of every
    sample, with the ORANGE fields unchanged and columns from the
    PURPLE files, and the driver gene panel. It stops if any record or
    value differs from what ORANGE's rules give from the PURPLE files.
    No germline variants. It needs `Rscript` with `tidyverse`, `fs`,
    `jsonlite` and `openxlsx`. Details: `docs/SNV_REPORT.md`.

12. Build the Prism SNV report (as a SLURM job; both SNV reports take
    under a minute):

    ```
    Rscript --vanilla Prism/scripts/prismSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
    ```

    It writes `res/prism/snv/prism_snv_report.xlsx` and
    `prism_snv_events.csv`: every PASS somatic variant that changes the
    protein (missense, inframe, nonsense, frameshift, splice) in a
    protein-coding gene, in every tumor, with no driver gene panel
    filter; PURPLE's driver flag (REPORTED, the variants ORANGE lists)
    is the column `driver`. Sheets: tumors per gene (`genes`), the
    variants (`events_hc`), `samples`, `about`, `glossary`. Tumor-only tumors are kept and
    annotated. It stops unless PURPLE's REPORTED flags and somatic
    driver catalog rows are what PURPLE's rules give. No germline
    variants and no values of the normal sample. It needs `Rscript`
    with `tidyverse`, `fs` and `openxlsx`. Details:
    `docs/SNV_REPORT.md`.

Outputs go to the project folder, not to `Prism/`:

- `out/`: pipeline results (`outdir` in `conf/params.yaml`)
- `res/prism/`: deliverables made after the pipeline from `out/`
  (`res/prism/qc/hmf/` from `qcCohort.sh`, `res/prism/cohort/` from
  `cohortReport.sh`, `res/prism/db/` from `postOA.sh`,
  `res/prism/sv/` from `scripts/svReport.R` and
  `scripts/orangeSvReport.R`, `res/prism/cnv/` from
  `scripts/orangeCnvReport.R` and `scripts/prismCnvReport.R`,
  `res/prism/snv/` from `scripts/orangeSnvReport.R` and
  `scripts/prismSnvReport.R`); their
  logs go to
  `out/logs/other/`
- `oncoanalyser.<jobid>.out`: head job log (sbatch only)
- `.nextflow.log`, `.nextflow/`: Nextflow log and run history

The Nextflow work folder is a new
`/scratch/core001/bic/socci/Oncoanalyser/<YYYYMMDD_HHMMSS>` for each
run. The log starts with four lines:

- `PRISM=`: the Prism folder and its git version (`git describe`)
- `INPUT=`: the samplesheet, as an absolute path
- `NXF_WORK=`: the work folder
- `TMPDIR=`: the head job temp folder

## Resume

Pass the work folder of the earlier run as the second argument:

```
sbatch ./Prism/runOncoanalyser.sh oncoanalyser_input.csv /scratch/core001/bic/socci/Oncoanalyser/<YYYYMMDD_HHMMSS>
```

Resume from the same project folder as the first run, because Nextflow
keeps its run history in `.nextflow/` there. `-resume` continues the
last run in that history, so do not start another `nextflow run` from
the project folder in between.

If a task failed for lack of memory, raise its starting resources in
`conf/iris.config` before resuming: on resume, retries start again at
attempt 1. Change only resources (`cpus`, `memory`, `time`), the
partition or QOS settings, or `errorStrategy`. These do not change the
task hash, so finished tasks stay cached. Changing an `ext.*` setting
does, and reruns the process and everything after it.

In the first minutes of a resumed run, `.nextflow.log` should list the
finished tasks as `Cached process`; only unfinished tasks should be
`Submitted`.

## Layout

```
Prism/
  runOncoanalyser.sh    run script (sbatch or direct)
  deliverLocal.sh       hard links the reports from out/ into results/
  qcCohort.sh           QSEE over all groups, into res/prism/qc/hmf/
  cohortReport.sh       cohort report, into res/prism/cohort/
  postOA.sh             cohort tables (stacked LINX tables, SV event table), into res/prism/db/
  bamEvidence.sh        read counts at every SV breakend in every BAM (array job, before postOA.sh)
  00.SETUP.sh           one-time setup: installs Nextflow into bin/
  README.md             this file
  CHANGELOG.md          changes in each release
  ISSUES.md             open work on Prism
  CLAUDE.md             notes for Claude Code sessions in this repo
  .gitignore            ignores bin/nextflow, the sbatch wrapper's temp copies, macOS ._ files and local Claude settings
  bin/                  nextflow (installed by 00.SETUP.sh, not tracked)
  conf/
    ENV.sh                   Nextflow environment: version, home, work, caches
    iris.config              SLURM and Singularity settings for IRIS
    genome_GRCh38_hmf.config local reference data paths
    params.yaml              pipeline parameters (mode, genome, outdir)
  scripts/
    makeOncoanalyserInput.R  builds the samplesheet
    cohortReport.R           builds the cohort report (run by cohortReport.sh)
    postOA.R                 stacks the LINX tables (run by postOA.sh)
    svCohort.R               builds the SV event table (run by postOA.sh)
    tsvToParquet.py          writes its typed Parquet copy (run by postOA.sh)
    svReport.R               SV report workbook from the SV event table, into res/prism/sv/
    orangeSvReport.R         ORANGE JSON SV records linked to the SV report, into res/prism/sv/
    orangeCnvReport.R        ORANGE JSON copy number records checked against PURPLE, into res/prism/cnv/
    prismCnvReport.R         Prism CNV report: copy number events of every gene by PURPLE's rules, into res/prism/cnv/
    orangeSnvReport.R        ORANGE JSON small variant records checked against PURPLE, into res/prism/snv/
    prismSnvReport.R         Prism SNV report: protein-changing somatic variants, PURPLE's drivers as a column, into res/prism/snv/
    bamEvidence.py           counts the reads of one BAM at every breakend (run by bamEvidence.sh)
    fetchTracks.sh           downloads the region tracks and population SV call sets postOA.sh uses
    popSvSites.sh            reduces the population SV call sets to site tables (job)
  examples/             templates for mapping.csv and manifest.csv; readSvCohort.R (R bootstrap for the SV table)
  docs/                 pipeline instructions and notes (each file: see Docs below)
    oncoanalyser_3.0.0_WGS_instructions.md
    NF_SCRIPTING_INFO.md
    ACTUAL_METHODS.md
    prism_methods.md
    sv_cohort_filtered.columns.csv
    LINX_tables.md
    SV_REPORT.md
    LINX_FUSION_DEFS.md
    CNV_REPORT.md
    SNV_REPORT.md
    SV_CNV_ISSUES.md
    OA_AlgoKey.md
    scripts/            checks of the pipeline output and the SV table (checkLinx.R, checkSvCohort.R, spotCheckSvCohort.R, countVcfFilters.sh)
    dbScheme/           which file holds each per-sample value (scripts/ rebuilds its tables; see its README.md)
```

## How the run script finds the Prism folder

`sbatch` runs a copy of the script from the SLURM spool folder, so the
script cannot use its own path there. It tries these in order and uses
the first folder that holds `conf/iris.config`:

1. the folder of the script itself (direct run)
2. `SBATCH_SCRIPT_DIR` (set by the `~/bin/sbatch` wrapper)
3. the path of the submitted script, from `scontrol show job` (plain
   `sbatch`)

## Site settings

The paths are specific to IRIS and to user `soccin`:

- `conf/ENV.sh`: `NXF_HOME`, `NXF_WORK` and the Singularity cache under
  `/scratch/core001/bic/socci`
- `conf/iris.config`: partitions, QOS `priority` on the cmobic
  partitions, resource caps (52 CPUs, 975 GB), more memory or CPUs for
  PURPLE, ESVEE and SAGE somatic, retries, the Singularity cache, and
  temp folders under `/localscratch/soccin/oncoanalyser`
- `conf/genome_GRCh38_hmf.config`: reference data under
  `/scratch/core002/nds/nf-core/reference_data/3.0.0`
- `runOncoanalyser.sh`: partition `cmobic_cpu`, QOS `priority`, head
  job temp folder under `/localscratch/soccin/oncoanalyser`
- `qcCohort.sh`, `cohortReport.sh`, `postOA.sh`, `bamEvidence.sh`:
  partitions `cpushort,cmobic_short`, temp folder under
  `/localscratch/soccin/oncoanalyser`; `qcCohort.sh` also reads the
  QSEE image from the Singularity cache of `conf/ENV.sh`
- `scripts/popSvSites.sh`: partitions `cpushort,cmobic_short`, temp
  folder `/localscratch/soccin/popSvSites/$SLURM_JOB_ID`
- `postOA.sh`, `scripts/fetchTracks.sh` and `scripts/popSvSites.sh`:
  region tracks and population SV call sets under
  `/scratch/core001/bic/socci/reference/prism_tracks/GRCh38`
- `scripts/popSvSites.sh`, `docs/scripts/spotCheckSvCohort.R`
  (`BCFTOOLS`) and `docs/scripts/countVcfFilters.sh` (`PATH`):
  bcftools at `/admin/software/bcftools/bcftools-1.20/bin/bcftools`

No job writes to a node's `/tmp`. The temp folders on `/localscratch`
are not removed automatically.

## Docs

- `CHANGELOG.md`: what each release contains and its known limits
- `ISSUES.md`: open work on Prism, with the status of each item
- `docs/oncoanalyser_3.0.0_WGS_instructions.md`: how the pipeline is
  run in WGS mode and why the settings were chosen
- `docs/NF_SCRIPTING_INFO.md`: rules for writing Nextflow run scripts
  and configs on IRIS, and lessons from building Prism. Copy it into
  the next pipeline's wrapper repo.
- `docs/ACTUAL_METHODS.md`: what the pipeline actually does at each
  step, checked against the code and the run's own logs and files,
  where it differs from the tool READMEs, and how to check it again
  (`docs/scripts/countVcfFilters.sh`, `docs/scripts/checkLinx.R`)
- `docs/prism_methods.md`: what Prism does after the pipeline
  (`postOA.sh` and the SV, CNV and SNV report scripts): exact
  definitions of every derived column of the cohort tables and
  reports, the region tracks, the BAM
  recount, the population SV call sets, the checks, and how to recheck
  them (`docs/scripts/checkSvCohort.R`,
  `docs/scripts/spotCheckSvCohort.R`)
- `docs/sv_cohort_filtered.columns.csv`: the reviewed column dictionary
  of the SV event table (name, description, type, list fields); a build
  stops if its dictionary differs
- `docs/LINX_tables.md`: the seven LINX somatic SV tables Prism
  stacks, what one row of each is, which genes LINX attaches to a
  breakend, how the tables link, and R examples on the `res/prism/db`
  tables
- `docs/SV_REPORT.md`: the SV report (`scripts/svReport.R`): why it
  exists, every sheet and column, how high-confidence events are
  decided and from which evidence, the LINX rules behind the gene and
  fusion columns (checked in the LINX code), how the SV table is built,
  and the issues met building it; section 13: the ORANGE SV report
  (`scripts/orangeSvReport.R`) and what ORANGE lists (checked in the
  ORANGE code)
- `docs/LINX_FUSION_DEFS.md`: how LINX 2.3.1 defines a gene fusion
  (the rows of `fusion.tsv` and of the SV report's `fusion_events`
  sheet): predicted from the DNA, no reading frame required by
  default, checked in the LINX code
- `docs/CNV_REPORT.md`: the copy number files (primary and selected),
  how PURPLE calls copy number drivers (checked in the PURPLE code), the
  ORANGE CNV report (`scripts/orangeCnvReport.R`), the Prism CNV report
  (`scripts/prismCnvReport.R`) and the traps in the PURPLE and ORANGE
  copy number output
- `docs/SNV_REPORT.md`: how PURPLE selects driver variants (checked
  in the PURPLE code), the ORANGE SNV report
  (`scripts/orangeSnvReport.R`) and the Prism SNV report
  (`scripts/prismSnvReport.R`)
- `docs/SV_CNV_ISSUES.md`: the shortcomings of the ORANGE copy number
  data and what the Prism CNV report addresses of them or leaves open
  (section 1), and the issues of the unified SV + CNV report, removed
  on 2026-12-05 (section 2)
- `docs/OA_AlgoKey.md`: what each Hartwig tool name (PURPLE, AMBER,
  ...) means in plain words
- `docs/dbScheme/`: which output file first holds each per-sample
  value (primary) and which files only copy it (ORANGE, QSEE), field by
  field, as the basis for the cohort tables (`postOA.sh`).
  Covers the per-sample summary files and the ORANGE JSON so far; see
  its `README.md` for the files and how to rebuild them.
