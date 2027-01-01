# Running nf-core/oncoanalyser 3.0.0 on WGS data

Source: https://nf-co.re/oncoanalyser/3.0.0/docs/usage/ and
https://nf-co.re/oncoanalyser/3.0.0/docs/usage/compute_resources/
(reviewed 2026-11-12). Commands below are adapted to IRIS (SLURM,
Singularity). They are run from the project folder, with Prism cloned
into it as `Prism/`. File paths without a `Prism/` prefix are relative
to the Prism folder.

## 1. What the pipeline does in WGS mode

`--mode wgts` runs the Hartwig WiGiTS toolchain on whole genome DNA
(and optionally whole transcriptome RNA):

- Alignment (BWA-MEM2, only if you start from FASTQ)
- REDUX (duplicate marking, BQR, jitter/MS tables)
- AMBER, COBALT (BAF, read depth)
- SAGE (somatic + germline SNV/indel), PAVE (annotation)
- ESVEE (structural variants)
- PURPLE (purity, ploidy, copy number)
- LINX, CHORD, SIGS, LILAC (HLA), NEO, CIDER, CUPPA,
  VIRUSBREAKEND/VIRUSINTERPRETER, TEAL, PEACH, bam-tools, QSEE,
  ORANGE (summary report)

Supported sample setups: tumor/normal DNA, tumor-only DNA, with or
without tumor RNA, and tumor/normal/donor.

## 2. Prerequisites

### 2a. Nextflow version

- `nextflow.config` at tag 3.0.0 declares
  `nextflowVersion = '!>=25.10.4'`. The `!` makes this a hard
  minimum: older versions refuse to run the pipeline.
- No maximum version is declared.
- 3.0.0 was migrated to Nextflow strict syntax (release note
  "Migrate to strict syntax", PR #312), so the strict parser that
  became the default in Nextflow 26.04 does not break it.
- The pipeline's CI tests `NXF_VER` values `25.10.4` and
  `latest-everything`. The latest-version job uses
  `continue-on-error`, so a failure there does not fail CI.
  3.0.0 was released Sep 1, before Nextflow 26.10.0 (Oct 12), so
  "latest" at release time was 26.04.x.
- Nextflow 26.10 made no syntax changes. Its breaking changes that
  matter on SLURM: `executor.cpus` and `executor.memory` now also
  limit grid executor tasks, and tasks requesting more fail. Do not
  set those in `executor {}`. 26.10 is untested with oncoanalyser.

Recommendation: use **25.10.4**, the version the pipeline's CI
gates on. 26.04.x should also work. Avoid 26.10.x for now.

### 2b. Local Nextflow install in `Prism/bin/`

Install the pinned launcher once per clone, and always call
`Prism/bin/nextflow`:

```bash
./Prism/00.SETUP.sh
```

`00.SETUP.sh` sources `conf/ENV.sh` (which sets `NXF_VER=25.10.4`)
and runs `curl -s https://get.nextflow.io | bash` in `Prism/bin`.
The launcher installed with `NXF_VER` set keeps that version as its
default: `bin/nextflow` contains `NXF_VER=${NXF_VER:-'25.10.4'}`
(checked 2026-11-12). `bin/nextflow` is not tracked in git.

`00.SETUP.sh` then checks the image cache for
`quay.io-nf-core-gridss-2.13.2--1.img`, the image of VIRUSBREAKEND.
It is the only oncoanalyser 3.0.0 image that exists only in Docker
format (`nf-core/gridss:2.13.2--1`, no SIF on depot.galaxyproject.org),
so without a cached copy Nextflow builds it inside the 8 GB head job.
That build runs mksquashfs, which sizes its buffers from the node's RAM
(25%, about 250 GB on a 1 TB node), not from the job's memory; it was
killed (exit 137) and both runs of 2026-12-12 stopped at VIRUSBREAKEND
after 8 to 11 hours. The cluster's `mksquashfs-slurm` wrapper does not
help: `/etc/apptainer/apptainer.conf` names it with `mksquashfs path`,
a setting Apptainer removed in 1.1.0, so Apptainer 1.5.4 runs its
bundled mksquashfs. The image was in the cache until the scratch
folder was recreated on 2026-12-11.

If the image is missing, `00.SETUP.sh` submits
`scripts/buildSifImage.sh` (4 CPUs, 32 GB, `cmobic_short`, QOS
`priority`; the first successful build, job 19264689 on 2026-12-14,
took 7.7 minutes and peaked at 15.8 GB of the 16 GB it then asked for,
file cache included, hence 32 GB), which runs
`apptainer build --mksquashfs-args "-mem 4G"` into
`<image>.part.<jobid>`, up to 3 times, and renames it when
complete. Layers are cached in the job's `/localscratch` folder, so a
retry reuses them. The first build, on cpushort node isca049
(2026-12-13), failed after 1 second with `conveyor failed to get: error
writing layer: unexpected EOF`; the head jobs and earlier image builds
that downloaded from quay.io ran on cmobic nodes. `00.SETUP.sh`
submits without `TMPDIR` (its own temp folder exists only on the
interactive node) and polls `squeue` every 30 seconds, logs each
state change, and exits 1 if the image is not in the cache when the
job ends. The job log is
`buildSifImage.<jobid>.out` in the project folder. To build by hand:

```bash
sbatch ./Prism/scripts/buildSifImage.sh \
    docker://quay.io/nf-core/gridss:2.13.2--1 \
    /scratch/core001/bic/socci/singularity-cache/quay.io-nf-core-gridss-2.13.2--1.img
```

### 2c. Keep everything out of the home folder

Nextflow and Singularity write under `~` (and `work/` under the
launch directory) by default. These are set in `conf/ENV.sh`, which
`runOncoanalyser.sh` and `00.SETUP.sh` source. Source it yourself
before calling `Prism/bin/nextflow` by hand. For a run by hand that
includes PURPLE, also set `PRISM_DIR` to the absolute path of the Prism
folder (section 6); `conf/ENV.sh` does not set it.
Pipeline folders live under `/scratch/core001/bic/socci/Oncoanalyser/`;
the Singularity cache is the existing shared
`/scratch/core001/bic/socci/singularity-cache`.

```bash
export NXF_VER=25.10.4
export NXF_HOME=/scratch/core001/bic/socci/Oncoanalyser/nextflow_home
export NXF_WORK=/scratch/core001/bic/socci/Oncoanalyser/$(date +%Y%m%d_%H%M%S)
export NXF_SINGULARITY_CACHEDIR=/scratch/core001/bic/socci/singularity-cache
export SINGULARITY_CACHEDIR=/scratch/core001/bic/socci/singularity-cache
export APPTAINER_CACHEDIR=/scratch/core001/bic/socci/singularity-cache
export NXF_OPTS='-Xms1g -Xmx4g'
```

| Variable | Default | Holds |
|---|---|---|
| `NXF_HOME` | `~/.nextflow` | Nextflow runtime jars, pulled pipeline code (`assets/`), plugins (nf-schema) |
| `NXF_WORK` | `./work` in the launch directory | Task work directories (intermediate files; several TB per WGS pair) |
| `NXF_SINGULARITY_CACHEDIR` | none (`singularity.cacheDir`) | Pipeline container images |
| `SINGULARITY_CACHEDIR` / `APPTAINER_CACHEDIR` | `~/.singularity` / `~/.apptainer` | Singularity's own download cache |
| `NXF_OPTS` | none | Limits the Nextflow head process JVM memory |

`.nextflow/` and `.nextflow.log` are written to the launch directory:
launch from the project directory, never from `~`.

### 2d. Other requirements

- A container engine. On this cluster use `-profile singularity`
  (or `apptainer`). Docker is not an option on shared HPC.
- Disk: REDUX and alignment each request up to 750 GB scratch per
  task in Hartwig's settings; plan for several TB of `work/` space
  per tumor/normal pair. `NXF_WORK` puts it on shared storage
  (`/scratch/core001/bic/socci/Oncoanalyser/<YYYYMMDD_HHMMSS>`), not
  `/localscratch` or the project directory, because SLURM tasks run
  on other nodes.

## 3. Choose the genome

Use one of the bundled Hartwig genomes:

- `GRCh38_hmf` (recommended for new work)
- `GRCh37_hmf`

Important constraints if you start from BAM/CRAM:

- The BAMs **must be aligned to the bundled genome** (same FASTA,
  same contigs).
- Supplementary reads must be soft-clipped (BWA-MEM2 `-Y`) and mate
  CIGAR tags (MC) present. Otherwise run Picard FixMateInformation.
- For GRCh38: HLA class I ALT contigs break LILAC and variant
  calling. Remove or hard-mask them, or realign with Bamtools
  AltContigRemapper.

If existing BAMs were produced by a different pipeline/reference
(e.g. a b37 or GRCh38 build with ALTs), the safest route is to start
from FASTQ and let oncoanalyser align. Check the BAM header (`@SQ`
lines and `@PG` for `-Y`) before deciding.

## 4. Stage reference data once

Without staging, every run re-downloads reference data from
`https://data.oncoanalyser.com/r2/`. Stage it once to shared storage.

Reference type values for `--ref_data_types`:

| Value | Needed for |
|---|---|
| `wgs` | WGS from alignments: fasta, fai, dict, img, hmftools, gridss_index |
| `bwamem2_index` (alias `dna_alignment`) | DNA FASTQ input |
| `wts` | WTS from alignments: fasta, fai, dict, img, hmftools |
| `star_index` (alias `rna_alignment`) | RNA FASTQ input |
| `targeted`, `panel` | Targeted/panel analysis. The only built-in panel, TSO500, is GRCh37-only. |

Minimum sets: WGS from FASTQ needs `wgs,bwamem2_index`; WGS from BAM
needs `wgs`; RNA from BAM adds `wts`; RNA from FASTQ adds `star_index`.

This project stages the full GRCh38 suite for WGS and WTS from any
input type, so the choice of FASTQ vs BAM and DNA vs RNA can be made
later without another download:

```
--ref_data_types wgs,wts,bwamem2_index,star_index
```

`targeted`/`panel` are left out: there is no built-in GRCh38 panel.

Run this as an `sbatch` job (it downloads and unpacks large files),
after `source Prism/conf/ENV.sh`. For this project the outdir is
`/scratch/core002/nds/nf-core`:

```bash
Prism/bin/nextflow run nf-core/oncoanalyser \
  -revision 3.0.0 \
  -profile singularity \
  -c Prism/conf/iris.config \
  --mode prepare_reference \
  --ref_data_types wgs,wts,bwamem2_index,star_index \
  --genome GRCh38_hmf \
  --outdir /scratch/core002/nds/nf-core
```

Incremental staging: types can be added later by running
`prepare_reference` again into the same outdir with only the missing
types. This project first staged `wgs,bwamem2_index`. That already
includes everything `wts` needs (FASTA, indexes, and the
`hmf_pipeline_resources` bundle with its `rna/` Isofox files), so the
only missing piece for RNA is the STAR index:

```bash
Prism/bin/nextflow run nf-core/oncoanalyser \
  -revision 3.0.0 \
  -profile singularity \
  -c Prism/conf/iris.config \
  --mode prepare_reference \
  --ref_data_types star_index \
  --genome GRCh38_hmf \
  --outdir /scratch/core002/nds/nf-core
```

Staged layout (`/scratch/core002/nds/nf-core/reference_data/3.0.0/`):

```
GRCh38_masked_exclusions_alts_hlas.fasta (+ .fai, .dict, .img)
bwa-mem2_index-2.2.1/
gridss_index-2.13.2/
hmf_pipeline_resources.38_v3.0.0--8/   (common/ dna/ misc/ rna/)
star_index-gencode_38-2.7.3a/
```

The STAR tarball is 27.4 GB and the pipeline's download can be cut
off ("Read data length does not match expected size"). If all 3
retries fail, download it with a resumable tool (`curl -C -`) into
the folder above and `tar -xzf` it.

Output lands in `<outdir>/reference_data/3.0.0/`. Delete that run's
task folders under `NXF_WORK` afterwards. Alternative: download the
tarballs listed on the usage page manually and `tar -xzvf` them.

`conf/genome_GRCh38_hmf.config` points the pipeline at the staged
files (passes `nextflow lint`). It sets `params.genomes.GRCh38_hmf`
(`fasta`, `fai`, `dict`, `img`, `bwamem2_index`, `gridss_index`,
`star_index`) and `ref_data_hmf_data_path` to the paths above. Use it
with `--genome GRCh38_hmf`.

## 5. Build the samplesheet

CSV with header. Columns:

| Column | Meaning |
|---|---|
| `group_id` | One analysis unit; top-level output dir |
| `subject_id` | Same for all rows in a group |
| `sample_id` | Tumor ID prefixes most output files |
| `sample_type` | `tumor`, `normal`, `donor` |
| `sequence_type` | `dna`, `rna` |
| `filetype` | `fastq`, `bam`, `bai`, `cram`, `crai`, `redux_dir`, ... |
| `info` | `key:value;key:value` (FASTQ needs `library_id` and `lane`) |
| `filepath` | Absolute path; for FASTQ, `R1;R2` |

Optional `info` keys: `cancer_type` (used by NEO and the ORANGE
header), `read_group_overrides` (e.g. `ID=id-1|SM=sample-1|LB=lib-1`),
`flowcell` (part of the read group ID; Prism's samplesheet builder
always sets it, because lane numbers repeat across flowcells).

### 5a. FASTQ, tumor/normal (one row per lane per sample)

Only gzipped, non-interleaved paired-end FASTQ.

```csv
group_id,subject_id,sample_id,sample_type,sequence_type,filetype,info,filepath
P1,P1,P1-N,normal,dna,fastq,library_id:N1;lane:001,/abs/P1-N_L001_R1.fastq.gz;/abs/P1-N_L001_R2.fastq.gz
P1,P1,P1-N,normal,dna,fastq,library_id:N1;lane:002,/abs/P1-N_L002_R1.fastq.gz;/abs/P1-N_L002_R2.fastq.gz
P1,P1,P1-T,tumor,dna,fastq,library_id:T1;lane:001,/abs/P1-T_L001_R1.fastq.gz;/abs/P1-T_L001_R2.fastq.gz
P1,P1,P1-T,tumor,dna,fastq,library_id:T1;lane:002,/abs/P1-T_L002_R1.fastq.gz;/abs/P1-T_L002_R2.fastq.gz
```

(The docs show only a tumor-only FASTQ example; the normal rows above
follow the same format.)

### 5b. BAM, tumor/normal

```csv
group_id,subject_id,sample_id,sample_type,sequence_type,filetype,filepath
P1,P1,P1-N,normal,dna,bam,/abs/P1-N.dna.bam
P1,P1,P1-T,tumor,dna,bam,/abs/P1-T.dna.bam
```

`.bai` must sit next to the BAM as `<bam>.bai`; otherwise add a `bai`
row. Tumor-only: drop the normal row. Multiple patients: one
`group_id`/`subject_id` per patient in the same sheet.

### 5c. CRAM

Use `cram`/`crai`. CRAM must be version <= 3.0, with NM tags stored.
Small CRAMs (< ~10 GB) read >10x slower than BAM; converting to BAM
first is faster.

## 6. Cluster config (`conf/iris.config`)

The cluster settings live in `conf/iris.config`. `runOncoanalyser.sh`
passes it with `-c`. Per the docs, `-c` is for resources and
executor settings, not pipeline parameters (the reference config in
step 4 is the documented exception).

What it sets:

- `executor = 'slurm'`
- Partition chosen from the time each task requests (`task.time`),
  re-evaluated on each retry:

  | Requested time | Partition | Partition walltime limit |
  |---|---|---|
  | <= 2h | `cpushort,cmobic_short` | cpushort 2h |
  | > 2h and <= 3h | `cmobic_short` | 3h |
  | > 3h, or none | `cmobic_cpu` | 7 days |

- QOS `priority` (`--qos=priority` through `clusterOptions`) for
  tasks on `cmobic_cpu` and `cmobic_short`, none for tasks listed for
  `cpushort`, which allows only `normal`. `priority` puts the tasks
  ahead of `normal` jobs waiting for the cmobic partitions; it has no
  limits and does not change preemption.
- `resourceLimits = [ cpus: 52, memory: 975.GB, time: 7.d ]`: the most
  SLURM can allocate on any node of the three partitions (4 cores and
  20 GB per node are reserved, and `cpushort` sets
  `MaxCPUsPerNode=52` and `MaxMemPerNode=998557` MB). The time cap is
  the `cmobic_cpu` limit.
- `withName: 'PURPLE' { memory = { 96.GB * task.attempt } }`. PURPLE
  loads the whole somatic VCF into the Java heap, and the default
  36 GB failed with `OutOfMemoryError` on a tumor-only sample.
- PURPLE's `containerOptions` mounts `conf/circos_housekeeping.conf`
  into the container as `/usr/local/etc/etc/housekeeping.conf`. Circos,
  which draws PURPLE's plot, stops above 25,000 points per track, so
  PURPLE exited 1 on a tumor with more copy number segments than that.
  Circos reads `etc/etc/` before `etc/`; the mounted file includes the
  image's own `/usr/local/etc/housekeeping.conf` and raises
  `max_points_per_track` to 100,000. The path of the file comes from
  `PRISM_DIR`, which `runOncoanalyser.sh` exports. Without it the mount
  source is `null/conf/circos_housekeeping.conf`, which does not exist.
- ESVEE: 24 CPUs (not scaled by attempt) and `216.GB * task.attempt`
  (default 12 CPUs / 72 GB). See the notes below.
- SAGE somatic: `24 * task.attempt` CPUs and `144.GB * task.attempt`
  (default 12 CPUs / 72 GB), the pipeline's own attempt-2 size.
- Retry every failure once; after that, retry any exit code except 1,
  up to 3 retries in all. After the last failure no new tasks start,
  and the running tasks complete.
- `executor { queueSize = 200; submitRateLimit = '10 sec' }`. At 50,
  alignment used about half of `cmobic_cpu`, which fits about 91
  12-CPU tasks; 200 fills it, and the rest wait in SLURM with QOS
  `priority`. Run at 200 in the full rerun of 2026-11-29; its trace
  is not yet checked (issue #11).
- Singularity enabled, `autoMounts`, `cacheDir` on shared storage,
  `pullTimeout = '2h'`.
- No writes to the node's `/tmp`. Each task (one SLURM job) gets its
  own folder `/localscratch/soccin/oncoanalyser/<jobid>` on the node.
  `beforeScript` creates it and points `TMPDIR`, `SINGULARITY_TMPDIR`
  and `APPTAINER_TMPDIR` at it, replacing the head job's values that
  sbatch passes to every task. `singularity.runOptions` mounts the
  folder twice: over the container's `/tmp` (for tools that write to
  `/tmp` directly) and at its own path (so `TMPDIR` exists inside the
  container). There is no automatic cleanup; remove the folders by hand.
- Before a full run, check the `singularity exec` line in the first
  task's `.command.run` contains
  `-B /localscratch/soccin/oncoanalyser/$SLURM_JOB_ID:/tmp -B /localscratch/soccin/oncoanalyser/$SLURM_JOB_ID`
  and the `beforeScript` block sets `TMPDIR`.

`cacheDir` must match `NXF_SINGULARITY_CACHEDIR` in `conf/ENV.sh`
(section 2c).
Do not add `cpus` or `memory` to the `executor {}` block: since
Nextflow 26.10 those cap SLURM tasks too.

Notes:

- With oncoanalyser's default labels (`conf/base.config`) every task
  requests at least 4h (`process_single`/`process_low` 4h,
  `process_medium` 8h, `process_high` 16h, `process_long` 20h, all
  multiplied by `task.attempt`), so nothing goes to the short
  partitions until short tools get `withName:` time overrides. Set
  those from real runtimes in the trace report of a first run.
- Set `resourceLimits` cpus and memory to what SLURM can allocate on
  the smallest node across the partitions a task can be sent to, so
  every request fits on any of them. A job listed for several
  partitions must be valid in each one (`EnforcePartLimits=ALL`).
  Check a request with `/usr/bin/sbatch --test-only`, which submits
  nothing.
- WiGiTS tools exit with code 1 on any real failure, and a Java
  `OutOfMemoryError` also exits 1. So every failure is retried once,
  with memory doubled by `task.attempt`; after that only non-1 exit
  codes (SLURM OOM kill, node issues) are retried. A real tool failure
  therefore runs twice before the pipeline stops. Before this rule, a
  PURPLE and an ESVEE heap error each stopped a whole run. After a
  task's last failure, with any exit code, the tasks already running
  complete and are cached for the resume (`'finish'`).
- ESVEE memory depends on the number of chimeric reads, not the
  depth. In a run of 15 WGS groups (Nov 2026), on the default 72 GB,
  every group with more than about 300 M chimeric reads (`pctChimeras`
  x total reads, tumor plus normal) was killed at the prep BAM sort
  (exit 137) or ran out of Java heap (exit 1). One with 571 M chimeric
  reads was still killed with 144 GB and passed with 216 GB. Groups
  with few chimeric reads finished ESVEE in 10 to 75 min, so the larger
  request costs little for them. 24 CPUs ran ESVEE prep 1.4 to 2 times
  faster than 12; 36 was no faster than 24. A resume with the current
  settings (2026-11-18) ran the other large group (601 M chimeric
  reads, 918 M prep BAM records) on 24 CPUs / 216 GB: passed on
  attempt 1 in 3h56m, with no slowdown from a full heap. A group
  larger than these may still be killed at the sort on 216 GB; it is
  then retried on 432 GB.
- `MaxRSS` (sacct) equals the request for every task that reads and
  writes a lot of data, Java or not: also for alignment (bwa-mem2 and
  sambamba, trace `peak_rss` 24 to 29 GB of 72), AMBER, COBALT and
  BAMTOOLS. Do not size from it. The trace's `peak_rss` is usable,
  except for Java tools whose heap fills to the request (SAGE) and for
  ESVEE, where it is above the request.
- SAGE somatic used 97% of 12 CPUs for 1 to 5.3 h. The gain from
  24 CPUs is expected but not yet measured; the trace of the full
  rerun of 2026-11-29 has the data (issue #11).
- ESVEE asks for 32 CPUs / 96 GB in Hartwig's settings. That is less
  memory than the 144 GB on which the group above was still killed.
- The docs' retry example uses `check_max(...)`, an old nf-core
  helper. With `resourceLimits` write `memory = { 64.GB * task.attempt }`
  instead; do not copy the `check_max` line.
- Hartwig's per-process recommendations (from the compute resources
  page) can be added as `withName:` blocks if defaults are too small:
  REDUX 72 GB/16 CPU, SAGE 72 GB/16 CPU, ESVEE 96 GB/32 CPU,
  LILAC 64 GB/16 CPU, PURPLE 40 GB/8 CPU, alignment 72 GB/12 CPU.
  Use the selector from the pipeline's `conf/modules.config` (for
  example `'.*:ESVEE_CALLING:ESVEE'`), which matches the full process
  name `NFCORE_ONCOANALYSER:WGTS:ESVEE_CALLING:ESVEE`.
- Pre-pulling the Singularity images into `cacheDir` once avoids
  timeouts on the first run.

## 7. Run the analysis

The fixed run parameters are in `conf/params.yaml`. The samplesheet is
not in it; it is passed to the script as a required argument.

```yaml
mode: 'wgts'
genome: 'GRCh38_hmf'
outdir: './out'
```

The Nextflow head process runs from `runOncoanalyser.sh`, either as its
own SLURM job (long-lived, low resource) or in the current shell. Start
it from the project directory. Do not run a full run on isca006 and do
not use `srun`. `./Prism/runOncoanalyser.sh -h` prints the usage.

New run (new work folder):

```bash
sbatch ./Prism/runOncoanalyser.sh oncoanalyser_input.csv
```

Resume a previous run (reuse its work folder):

```bash
sbatch ./Prism/runOncoanalyser.sh oncoanalyser_input.csv /scratch/core001/bic/socci/Oncoanalyser/<YYYYMMDD_HHMMSS>
```

The script converts INPUT.csv to an absolute path and passes it as
`--input`.

The first run saves a read-only copy of its samplesheet as
`oncoanalyser_input.run.csv` in the project folder. Every later run
compares its samplesheet with that copy, byte for byte; the path does
not matter. If they differ in any way, or the copy cannot be read, the
script prints a warning that names both files, and the run proceeds
(user decision 2026-12-31, supersedes 2026-12-30, when the run
stopped). `out/` then holds the groups of both samplesheets, and every
post-processing step reads all of `out/`. If that is not wanted, stop
the run and run the new samplesheet in a new project folder. The saved
copy is never replaced, so every later run with another samplesheet
prints the warning again.

A project folder with `out/` and no saved copy was run before Prism
had this check. The script cannot tell which samplesheet that run used;
it prints a NOTE, saves the current one and runs.

On resume, retries start again at attempt 1. If a task failed for
lack of memory, raise its starting memory in `conf/iris.config`
first. Resource, partition, QOS and `errorStrategy` settings are not
part of the task hash, so changing them keeps finished tasks cached.
`ext.*` settings used by a module script are part of it: changing one
reruns that process and everything after it. In the first minutes,
`.nextflow.log` should show the finished tasks as `Cached process`.

What `runOncoanalyser.sh` does (read the script for details):

1. Checks the arguments and the samplesheet.
2. Finds the Prism folder. `sbatch` runs a copy of the script from the
   SLURM spool folder, so it tries the folder of the script,
   `SBATCH_SCRIPT_DIR` (set by the `~/bin/sbatch` wrapper), and the
   submitted path from `scontrol show job`, in that order.
3. Checks that `Prism/bin/nextflow` is installed.
4. Sources `conf/ENV.sh`, exports `PRISM_DIR` (the absolute path of the
   Prism folder, used in `conf/iris.config`) and, if given, sets
   `NXF_WORK` to `WORK_DIR`.
5. Saves the samplesheet as `oncoanalyser_input.run.csv` if the project
   folder has no saved copy yet.
6. Sets up the head job temp folder (below).
7. Prints `PRISM=` (Prism folder and git version), `INPUT=`,
   `NXF_WORK=` and `TMPDIR=`, then whether it saved the samplesheet,
   and the warning if the samplesheet differs from the saved copy
   (above).
8. Runs:

   ```bash
   "$PDIR/bin/nextflow" run nf-core/oncoanalyser \
       -revision 3.0.0 \
       -profile singularity \
       -config "$PDIR/conf/genome_GRCh38_hmf.config" \
       -c "$PDIR/conf/iris.config" \
       -params-file "$PDIR/conf/params.yaml" \
       --input "$INPUT" \
       -resume
   ```

`conf/ENV.sh` sets `NXF_WORK`, so no `-work-dir` is needed; `work/` goes
to `/scratch/core001/bic/socci/Oncoanalyser/<YYYYMMDD_HHMMSS>`, a new
folder each time `conf/ENV.sh` is sourced (e.g. `20261112_193000`).
`-resume` only reuses tasks from the same work folder, so to resume
pass that folder as the second argument. The samplesheet and folder in
use are printed in `oncoanalyser.<jobid>.out` as `INPUT=...` and
`NXF_WORK=...`; the folder is also shown as `workDir` in the run header
and in `.nextflow.log`. Results go to `./out` in the project directory.

The head job writes its temporary files (Nextflow JVM, Singularity image
pulls) to a new `/localscratch/soccin/oncoanalyser/head_XXXXXX` folder (made by
`mktemp`, so it works with `sbatch` or run directly) on its node, never
`/tmp`; the path is printed on the `TMPDIR=` line of the job log. `TMPDIR`
itself is `/localscratch`: every task job inherits it, and SLURM logs an
error for a `TMPDIR` that does not exist on the task's node. No automatic
cleanup.

`-t 7-00:00:00` is the `cmobic_cpu` walltime limit; the head job
must outlive the whole run. If a run needs longer, resubmit with the
work folder as the second argument so `-resume` reuses completed tasks;
resubmitting without it starts a new folder and reruns everything.

To collect the reports for delivery, run from the project directory:

```bash
./Prism/deliverLocal.sh [OUT_DIR] [RESULTS_DIR]
```

It hard links each group's ORANGE PDF (`orange/*.orange.pdf`), QSEE
QC report (`qsee/*.qsee.vis.report.pdf` and `.png`), LINX HTML report
(`linx/*_linx.html`), PURPLE circos plot (`purple/plot/*.circos.png`)
and CUPPA plot (`cuppa/*.cuppa.vis.png`, tumor/normal groups only)
from `OUT_DIR` (default `out`) into `RESULTS_DIR/PDF`,
`RESULTS_DIR/HTML` and `RESULTS_DIR/PNG` (default `results`). Hard
links take no extra space but need both folders on the same file
system. Rerunning skips links already in place and reports, without
replacing, a different file under an existing name.

Deliverables made after the pipeline go under `res/prism/` in the
folder that holds `OUT_DIR`; their logs go to `OUT_DIR/logs/other/`,
next to the pipeline's own. Once per cluster, download the region
tracks and population SV call sets and reduce the call sets to site
tables (`fetchTracks.sh` and `popSvSites.sh`, described below). Then
run the whole post-processing of a run in one job:

```bash
sbatch ./Prism/postOA.sh [-t TRACK_DIR] [-m MANIFEST] [OUT_DIR]
```

It runs, in order, every step described below: `qcCohort.sh`,
`cohortReport.sh` (with `-m MANIFEST`), `scripts/postOA.R`,
`svCohort.R`, `tsvToParquet.py`, `checkSvCohort.R`, `svReport.R`,
`orangeSvReport.R`, `orangeCnvReport.R`, `prismCnvReport.R`,
`orangeSnvReport.R` and `prismSnvReport.R`. A step runs only if the
steps it needs succeeded: everything after the two shell scripts needs
`postOA.R`; `tsvToParquet.py`, `checkSvCohort.R` and `svReport.R` need
`svCohort.R`; `checkSvCohort.R` also needs `tsvToParquet.py`;
`orangeSvReport.R` needs `svReport.R`. No step reads a BAM. A failed
step does not stop the others, so one job shows every problem. The log
`postOA.<jobid>.out` ends with one line per step (OK, FAILED with its
exit code, or SKIPPED with the step it needed), with the number of
unexpected warning lines the step printed, if any; the job exits 1 if
any step is not OK, and warnings do not change that (what counts:
`prism_methods.md` section 1). The log is moved to `OUT_DIR/logs/other/`
only if every step is OK (sbatch only; only a file with exactly that
name is moved); a failed job, or one stopped by a check before the first
step, leaves it in the project folder, where it shows the failure.
Before it starts, the job checks for `Rscript`, the R package
`nanoparquet`, and `python3` with `pyarrow`. It asks for 4 CPUs, 16 GB
and 2 hours (`cpushort,cmobic_short`); one tumor/normal group took 2
minutes 18 seconds (job 2794932), 14 groups took 9 minutes 16 seconds
(job 2794927), both on 2026-12-30, and 66 groups 21 minutes 53 seconds
with this request (job 3026471, 2026-12-31). The most memory a run has
used is 6.2 GB (66 groups, job 2839133). A rerun replaces the files it
writes.

Each step can also be run alone, as below. To run QSEE (Hartwig's QC
tool) once over all groups:

```bash
sbatch ./Prism/qcCohort.sh [OUT_DIR]
```

oncoanalyser runs QSEE once per group (`modules/local/qsee/main.nf`
passes one `-tumor` and `-reference`, never `-sample_id_file` or
`-merge_plots`). `qcCohort.sh` copies each sample's QSEE input files
from `OUT_DIR` to a temp folder under `/localscratch`, then runs the
QSEE 1.0 image from the pipeline's Singularity cache with
`-sample_id_file` and `-merge_plots`. It runs the QSEE jar directly with
`LC_ALL=C.UTF-8`, not the image's `qsee` wrapper, which sets a locale
the image does not have. Reference files come from
`ref_data_hmf_data_path` in the newest
`OUT_DIR/pipeline_info/params_*.json`. Output in `res/prism/qc/hmf/`:

- `multisample.qsee.vis.report.<set>.pdf`: one page per tumor and its
  normal, against the Hartwig cohort percentiles (the same plots as
  the per-group reports; QSEE 1.0 does not plot samples together)
- `sample_ids.<set>.tsv`: the sample list given to QSEE
- `data/multisample.qsee.status.<set>.tsv.gz`: PASS/WARN/FAIL per
  sample and metric
- `data/multisample.qsee.vis.data.<set>.tsv.gz`: metric values per
  sample

QSEE writes everything to one folder and its plot step reads the
metric table back from there, so the script points it at `data/` and
then moves the PDF up. Logs in `OUT_DIR/logs/other/`:
`qsee_multisample.<set>.log` (the full QSEE output), and
`qcCohort.<jobid>.out`, which the job moves there from the submit
folder at its end (sbatch only; only a file with exactly that name is
moved). QSEE warns for each feature that Hartwig's cohort percentiles
file does not have. The job's log gives only the number of the known
ones (listed in `prism_methods.md` section 1) and shows every other
warning in full.

`<set>` is `tumor_normal` or `tumor_only`. QSEE pairs tumors and
normals by position in the sample list and stops unless every tumor
has a normal or none does, so the two kinds of group run separately.
A set with only one sample gets QSEE's single-sample file names. A
group folder with `bamtools/` but not exactly one PURPLE purity file
is skipped with a message. The script stops if a group has more than
one normal in `bamtools/`, if no group is found, or if the QSEE image,
the `params_*.json` or a reference file (driver gene panel, QSEE
cohort percentiles) is missing, or if the QSEE jar is not in the
image. The job asks for 4 CPUs, 16 GB and 1
hour (`cpushort,cmobic_short`); one group took about 20 seconds in the
pipeline.

To write the cohort report:

```bash
sbatch ./Prism/cohortReport.sh [-m MANIFEST] [OUT_DIR]
```

`cohortReport.sh` runs `scripts/cohortReport.R` (`Rscript --vanilla`;
packages `tidyverse`, `fs`, `openxlsx`), which reads the PURPLE purity
and QC files and the Virus Interpreter, CHORD, SIGS, LILAC, PEACH and
QSEE tables of every group and writes
`res/prism/cohort/prism_report.xlsx` and one CSV per table in `data/`.
It applies no significance test and leaves no sample out. The sheets
are, in order: `samples`, `cohort_summary`, `viruses`, `qc`,
`signatures`, `hla`, `summary_full`, `manifest` and `glossary`.
Mutations, copy number events and structural variants are not in the
report (user decision 2026-12-11; until then it had sheets for them,
built by its own simplified rules): the SV, CNV and SNV reports below
hold them. The per-sample values that summarize such calls (ploidy,
whole genome duplication, LOH fraction, TMB, TML, MSI, PURPLE's SV
count `sv_tmb`, and LILAC's copy number and somatic variant counts
per HLA allele) are kept as the tools wrote them (user decision
2026-12-12).
`manifest` says what each sheet holds and `glossary` explains every
column once, with the sheets that have it. The texts of both are in
`scripts/cohortReport.R` (`manifest_text`, `glossary_text`); a column
without a glossary entry gives a warning in the log. Both are built on
every run from the sheets that are written. When a sheet or column is
added or changed, update its text there. Column widths are set from
the header and all rows, at most 60 units (`scripts/xlsxWidths.R`,
`prism_methods.md` section 8); `manifest` and `glossary` have fixed
widths (`TEXT_WIDTHS`). The main rules:

- `cohort_summary` gives each count as `n of N (pct%)`, for all
  samples and per class. `summary_full` has the same counts as
  numbers, the groups with and without a matched normal, and the
  median, minimum and maximum of the numeric measures.
- `MANIFEST` (CSV: `sample_id`, `sample_class`, any other columns)
  sets the class of each tumor sample; without it every sample is
  `Tumor`. Its other columns are copied to `samples` as written.
- The run stops if no group has a PURPLE purity file, if the manifest
  has no `sample_id` or `sample_class` column, if a sample of the run
  is missing from the manifest or listed twice, or if a `sample_class`
  is empty. Manifest rows of samples that are not in the run are
  dropped without a message.
- The run also stops, and writes no report, if a sample has no Virus
  Interpreter file (`virusinterpreter/<sample>.virus.annotated.tsv`).
  `res/prism/cohort/cohort_report.FIX.txt` then names the groups and
  gives the steps.
- `matched_normal` is PURPLE's `runMode` (`TUMOR_GERMLINE`).
- `qc` lists the QSEE measures with status WARN or FAIL.
- DPYD status is from PEACH, which needs the normal; samples without
  one show `not assessed`.

The log `cohortReport.<jobid>.out` is moved to `OUT_DIR/logs/other/`
at the end of the job. A rerun replaces the workbook and the CSVs it
writes and deletes no other file. The job asks for 2 CPUs, 16 GB and
1 hour; 14 groups took 3 seconds (job 18936157, 2026-12-12).

The cohort tables need, once per cluster, the region tracks and
population SV call sets (downloaded on the login node) and the site
tables made from the call sets:

```bash
./Prism/scripts/fetchTracks.sh [TRACK_DIR]
sbatch ./Prism/scripts/popSvSites.sh [TRACK_DIR]
```

`TRACK_DIR` defaults to
`/scratch/core001/bic/socci/reference/prism_tracks/GRCh38`.
`fetchTracks.sh` downloads GIAB genome stratifications v3.6 for GRCh38
(the unions of all difficult regions and of low mappability and
segmental duplications; low mappability; segmental duplications; tandem
repeats and homopolymers; satellites; GC below 25% or above 65%; gaps;
other difficult regions and each of its parts: false and collapsed
duplications, population CNV false-positive regions, L1H, VDJ, MHC,
KIR), the ENCODE blacklist v2, UCSC RepeatMasker and centromeres, and
four short-read population SV call sets: gnomAD-SV v4.1, the 1000
Genomes high-coverage SV set (3,202 samples), and gnomAD-SV v2.1 and
CCDG as dbVar studies nstd166 and nstd200. Each goes into its own
folder; `TRACK_DIR/tracks.tsv` lists the source URL, download date and
md5 of each, and the check against the md5 the source publishes (GIAB
list, gnomAD bucket, 1000 Genomes manifest). `popSvSites.sh` (bcftools
1.20) writes `TRACK_DIR/<source>/sites.tsv.gz`, one line per VCF record
with ID, positions, type, FILTER and AF.

`postOA.sh` builds the cohort tables in four steps:
`scripts/postOA.R` (stacked LINX tables), `scripts/svCohort.R` (the SV
event table as TSV), `scripts/tsvToParquet.py` (its typed Parquet
copy) and `docs/scripts/checkSvCohort.R` (rebuilds the sources from
the table, recomputes the gene roles and fusion genes, and checks the
Parquet copy). They need `Rscript --vanilla` with `tidyverse`, `fs`,
`nanoparquet`, `GenomicRanges`, `IRanges` and `S4Vectors`, and
`python3` with `pyarrow`. All steps follow one rule: do
not infer biology; faithfully preserve what is there. Every assumption
is checked on every row, and a failed check fails its step.

`scripts/postOA.R`: for each kind of table it stacks the files of all
groups into one `.tsv.gz` in `res/prism/db/data/`, with `group_id`
and `sample_id` in front. The lines are copied as the tool wrote them:
no row is left out and no value is changed or reformatted. So far it
covers the LINX tables:

- somatic, every group: `svs`, `clusters`, `links`, `breakend`,
  `fusion`, `drivers`, `driver_catalog`
  (`linx/somatic_annotations/<sample_id>.linx.<table>.tsv`)
- germline, groups with a matched normal: `svs`, `breakend`,
  `disruption`, `clusters`, `links`, `driver_catalog`
  (`linx/germline_annotations/<sample_id>.linx.germline.<table>.tsv`);
  not written if no group has a matched normal

LINX's `neoepitope` (input to NEO) and `vis_*` (input to the LINX
plots) files are not aggregated. Which SVs LINX reads from PURPLE, and
how its tables link to each other, is in `docs/ACTUAL_METHODS.md`
(section 4, LINX) and in the descriptions in `manifest.tsv`. The script
stops if a file is missing; it stops, and writes no further table, if
the files of a table have different headers or a line has a different
number of fields than its header. At the top of `res/prism/db/`:

- `manifest.tsv`: each file, its tool and mode, the number of groups
  and rows, the source path and what it holds
- `samples.tsv`: per group, `sample_id` (the tumor, named by the PURPLE
  purity file), `normal_id` (the other sample folder in `bamtools/`),
  `run_mode` (PURPLE) and the LINX version
- `rows_per_sample.tsv`: the rows each group adds to each table

`scripts/svCohort.R` writes `res/prism/db/sv_cohort_filtered.tsv.gz`,
the core analysis table, one row per somatic SV event; step 3 writes
the same table as `sv_cohort_filtered.parquet`, the file to analyze:

- Rows: every record of each group's PURPLE `purple.sv.vcf.gz` (FILTER
  PASS, PON and INFERRED; nothing is left out). The two breakends of an
  SV (linked by `MATEID`) form one row, with the first in the VCF as the
  start; a single or inferred breakend forms one row. The script stops
  unless the events account for every VCF record.
- Per event, without a prefix: the VCF, FORMAT and ESVEE fields that
  have the same value on both breakends of every SV (`qual`, `filter`,
  `info_SVTYPE`, `tumor_VF` and others; the list is in the script),
  stored once (checked).
- Per breakend (`start_*`, `end_*`): the other VCF fields, INFO keys
  (`info_*`) and FORMAT values of tumor and normal (`tumor_*`,
  `normal_*`); the columns of ESVEE's
  `esvee/<sample_id>.esvee.breakend.tsv` that no VCF field repeats
  (`esvee_bnd_*`, joined on VCF ID = ESVEE `Id`; inferred breakends
  have none); LINX's `breakend.tsv` rows for that end, one list element
  per transcript (`linx_bnd_*`); each region track
  (`region_*`: in the track or not, RepeatMasker name, class and family,
  ENCODE blacklist label, distance to the centromere model, Hartwig
  `sv_prep_blacklist` and `unmap_regions`); the number and list of
  other groups with a breakend at the same position, or within 50 bases,
  with the same orientation, in their PURPLE somatic, PURPLE germline
  and ESVEE unfiltered calls (`xs_*`; a count is 0 if a search found
  nothing and empty if there was no other group to search), and the
  number of such breakends in the group's own germline file
  (`own_germline_*`); the
  driver gene panel role (ONCO, TSG) of each LINX breakend gene
  (`gene_role`, a list aligned with `linx_bnd_gene`); and the number of
  population SV sites with a breakpoint within 100 bases, with their
  highest AF (`<source>_w100_*`).
- Per event: the LINX `svs.tsv` row (`linx_*`, joined on `vcfIdStart`),
  its cluster (`linx_cluster_*`), fusions, links and cluster drivers
  (lists), the gene at each fusion's 5' and 3' breakend
  (`fusion_gene_5p`, `fusion_gene_3p`), whether the same two-breakend
  event is in other groups (`xs_pair_*`), the population SV sites that
  match the event by both breakpoints within 100 bases
  (`<source>_bp100_*`) or, for DEL, DUP and INV, by 50% reciprocal
  overlap (`<source>_ro50_*`), and derived columns (`n_breakends`,
  `in_linx`, `same_chrom`, `length`, coordinates). For some SVs whose
  two breakends share a position, LINX's start is the VCF end
  (`linx_start_is_vcf_start` FALSE); LINX's columns are kept as LINX
  wrote them.
- Column order: a lead block of key columns first (the event, the
  genes at each breakend with their role and LINX annotation, fusions,
  cluster drivers and category, copy number and support), then the
  other key columns, then the rest by source.

- Unpacked for analysis, each step checked on every row: fixed pairs
  split into two columns (`AD` ref/alt, `CIPOS` and `IHOMPOS`
  lower/upper, `TPR` five/three prime span); PURPLE's `PURPLE_AF`,
  `PURPLE_CN` and `PURPLE_CN_CHANGE` reduced to each breakend's own
  value (PURPLE writes both breakends' values on each record); lists
  that always hold one value kept as one value; columns that repeat
  another column dropped (most ESVEE columns, `MATEID`). A VCF `.` is
  stored as empty.
- Lists of 1 to N values (LINX transcripts, fusions, links, drivers,
  RepeatMasker labels, group lists, VCF lists such as `ASMLNKS`, LINX
  `svs.tsv` lists such as `clusterReason`) are arrays in the Parquet
  file and joined with `|`, `,` or `;` in the TSV.

`res/prism/db/sv_cohort_filtered.columns.tsv` gives every column its
description (from the VCF header where it has one), type, list
separator and count column, and its number of non-empty values. It must
equal the reviewed copy `docs/sv_cohort_filtered.columns.csv` (without
the counts); otherwise the build stops before writing the table (see
"The run stopped at the column list" at the end of this section). The
columns are the same for every
cohort: a reference column whose INFO key no record uses, or the
`normal_*` columns when no group has a matched normal, are empty; a
key that a record uses but the reference lacks stops the build.
`scripts/tsvToParquet.py` converts every cell to that type (32-bit
integers, so R reads them as integer) and stops on any value that does
not fit. The last step, `docs/scripts/checkSvCohort.R`, undoes the
unpacking, rebuilds every PURPLE VCF record and ESVEE row, compares
them with the source files, recomputes the gene roles and fusion genes,
and checks every Parquet cell against the TSV; the step, and so the
job, fails if any check fails. It does not recompute the region,
cross-sample and population columns;
`docs/scripts/spotCheckSvCohort.R`, run by hand as
a job, recomputes them for a random sample of events. The table, its
Parquet copy and the dictionary are added to `manifest.tsv`. The exact
definitions (event pairing, layout, joins, gene roles, fusion genes,
unpacking rules and their sources, types, lists, coordinates, the 20
tracks, the cross-sample sets, the population call
sets and match rules, the checks, how to read the Parquet file in R and
Python) are in `docs/prism_methods.md`.

`postOA.sh` then builds the SV report, the workbook people read (about
a minute; alone, rerun it after every rebuild of the SV table):

```bash
Rscript --vanilla Prism/scripts/svReport.R [DB_DIR] [OUT_DIR] [OA_DIR]
```

It reads `res/prism/db/sv_cohort_filtered.parquet`, and the Ensembl
data and known fusion file LINX used (from LINX's task scripts under
`OA_DIR`, default `out`), and writes
`res/prism/sv/prism_sv_report.xlsx` (sheets `recurrent_gene`,
`hc_fusions`, `genes`, `events_hc`, `events_all`, `rule`,
`glossary`) and
`res/prism/sv/prism_sv_events.csv`. Rows are the PASS events; genes and
fusions come from LINX; four flags mark evidence that an event may not
be a real tumor event (the same event in another group's calls, a
population SV site matching both breakpoints, a LINX ARTIFACT cluster,
a low-mappability or blacklisted region), and events with no flag are
the high-confidence set. In a cohort of one group the first flag is not
defined (empty), and the other three decide. `recurrent_gene` counts, for each fusion
partner gene (any biotype), the tumors with an `hc_fusions` row, with an
in-frame coding fusion and with any fusion of it, each gene once per
tumor. The other
summary sheets keep protein-coding genes only (by the Ensembl biotype of
the canonical transcript): `genes` lists protein-coding genes,
`hc_fusions` the fusions of two genes, at least one protein-coding, that
LINX reports, or that are high confidence and pass LINX's checks apart
from its known fusion lists, one row per fusion per tumor (with the band of each partner, LINX's frame,
what the join would encode, the transcripts and exons joined, the break
positions and the SV events), `events_hc` high-confidence events with a
protein-coding gene. The events sheets give the reasons for each fusion
that is not on `hc_fusions`. LINX's gene columns are not the nearest gene: LINX
attaches genes containing a breakend or starting up to 100 kb after it,
and none on the 3' side. `docs/SV_REPORT.md` describes the report, the
flags and the LINX rules in full.

Then collect the SV records of the ORANGE JSON files (seconds):

```bash
Rscript --vanilla Prism/scripts/orangeSvReport.R [OUT_DIR] [DB_DIR] [SV_DIR]
```

It writes `res/prism/sv/orange_sv_report.xlsx` (sheets `fusions`,
`somatic_breakends`, `germline_breakends`, `samples`, `about`,
`glossary`): every fusion and breakend ORANGE lists (LINX reported
fusions and REPORTED breakends), with the ORANGE fields unchanged, each
placed on its SV table event with the event's FILTER and its SV report
flags. `docs/SV_REPORT.md` section 13 describes it.

Collect the copy number records of the ORANGE JSON files the same way
(seconds; needs only `res/prism/db/samples.tsv`):

```bash
Rscript --vanilla Prism/scripts/orangeCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
```

It writes `res/prism/cnv/orange_cnv_report.xlsx` (sheets
`somatic_gains_dels`, `germline_gains_dels`, `driver_gene_panel`,
`arm_gains_losses`, `samples`, `about`, `glossary`): every somatic and
germline gain or deletion and every arm gain or loss ORANGE lists, with
the ORANGE fields unchanged and the PURPLE values each was built from,
and the driver gene panel the run used. It stops if any
ORANGE value except the expression fields and `plotFilename` differs
from what ORANGE's rules give from the PURPLE files. After that check
it leaves out the gain/deletion records of genes in PAR1 and PAR2
(user decision of 2026-12-05; CRLF2 and PPP2R3B on the panel), whose
copy number PURPLE 4.4 cannot call reliably, and then the gain/deletion and arm records on chrX and chrY
of every tumor without a matched normal (user decision of 2026-12-11):
the sex of such a tumor is called from the tumor alone, and the chrX
and chrY calls depend on it. `docs/CNV_REPORT.md` describes it, with
PURPLE's copy number driver rules (the chrX and chrY rule: 3.7).

Then build the Prism CNV report (as a job or on a compute node; under
a minute; needs only `res/prism/db/samples.tsv`):

```bash
Rscript --vanilla Prism/scripts/prismCnvReport.R [OUT_DIR] [DB_DIR] [CNV_DIR]
```

It writes `res/prism/cnv/prism_cnv_report.xlsx` (sheets `genes`,
`events_hc`, `arms`, `samples`, `all_events`, `about`,
`glossary`) and `prism_cnv_gene_events.csv` (`all_events`): the
somatic AMP, PARTIAL_AMP, DEL, HET_DEL and LOH events of every gene of
PURPLE's gene table in every tumor, by PURPLE's own rules applied to
all genes instead of only the driver gene panel, with no REPORTED
selection. `genes` counts the tumors with AMP or DEL per gene, from
`events_hc`, the AMP rows above the threshold and the DEL rows, of
protein-coding genes, that PURPLE's QC rule keeps; `all_events` keeps every record, with that QC
rule as a column; `arms` has every chromosome arm with ORANGE's call.
It stops unless its
records for the panel genes are exactly PURPLE's catalog rows. Genes in
PAR1 and PAR2 are left out, and so are chrX and chrY (genes and arms)
of tumors without a matched normal; there is no germline copy number.
`docs/CNV_REPORT.md` section 5 describes it; `docs/SV_CNV_ISSUES.md`
section 1 lists what it leaves open.

Then the two small variant reports (as a job; they read every somatic
VCF; under a minute together):

```bash
Rscript --vanilla Prism/scripts/orangeSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
Rscript --vanilla Prism/scripts/prismSnvReport.R [OUT_DIR] [DB_DIR] [SNV_DIR]
```

The first writes `res/prism/snv/orange_snv_report.xlsx`: every ORANGE
somatic variant and MUTATION driver, fields unchanged, each recomputed
from the PURPLE files. The second writes
`res/prism/snv/prism_snv_report.xlsx` (sheets `genes`, `events_hc`,
`samples`, `about`, `glossary`) and `prism_snv_events.csv`: every PASS
somatic variant with a protein-changing canonical effect in a
protein-coding gene, with PURPLE's REPORTED flag as the column
`driver` instead of a filter. It stops unless PURPLE's REPORTED flags
and catalog MUTATION rows are what PURPLE's rules give. No germline
variants in either. `docs/SNV_REPORT.md` describes both.

**The run stopped at the column list.** The summary of `postOA.sh`
shows `svCohort FAILED`, and below it `the SV table's columns differ
from the column list`. No SV table was written. Usually a record of the
cohort uses a VCF key that has no column yet: this is the first cohort
to use it, or a new version of PURPLE or ESVEE writes it. The script
cannot tell which. Check the tool versions of the run
(`out/pipeline_info/*_versions.yml`) and the type and `list_sep` of the
new rows before you accept the new column. The file the message names,
`res/prism/db/sv_cohort_filtered.columns.FIX.txt`, says what differs,
the likely cause and what to check, and has these commands with the
paths filled in:

1. See what differs:
   `diff Prism/docs/sv_cohort_filtered.columns.csv res/prism/db/sv_cohort_filtered.columns.new.csv`
2. Accept it:
   `cp res/prism/db/sv_cohort_filtered.columns.new.csv Prism/docs/sv_cohort_filtered.columns.csv`
3. Commit it: `git -C Prism commit docs/sv_cohort_filtered.columns.csv`
4. Submit `postOA.sh` again with the same arguments.

Other cohorts whose VCF headers define the key then get the new column
too, empty. If the file names another cause (a change to
`scripts/svCohort.R`, a new tool version or new region tracks), accept
the change only if it is intended. The two files stay in
`res/prism/db/` until you remove them; a later run that completes prints
a NOTE that they are from an earlier run.

**The run stopped at a column type.** The message says `columns without
a declared type` (a tool wrote a column that Prism does not know) or
`values that do not fit the type of their column`, and names the
columns. No SV table was written. The type of every ESVEE and LINX
column is declared in `SOURCE_TYPE` and `LIST_ELEMENT_TYPE` in
`scripts/svCohort.R`; the message says which list to change. Do that
only if the tool now writes this (a new tool version, for example); set
the type from the tool's source. The next run then stops once at the
column list, as above.

## 8. Optional controls

- Skip tools: `--processes_exclude virusinterpreter,orange`
- Run only some tools:
  `--processes_manual alignment,redux,amber,cobalt,esvee,sage,pave,purple`
  You must list every upstream dependency yourself; the pipeline does
  not error if you omit one, it silently skips the downstream step.
- Restart from intermediate outputs: add `redux_dir`, `sage_dir`,
  `esvee_dir`, `purple_dir`, `amber_dir` rows to the samplesheet to
  skip completed steps without the old `work/` directory.
- UMIs (if your library prep used them): `--umi_type twist|kapa|msk|tso500`.
- Non-Illumina data: `--sequencing_platform sbx|ultima`.

## 9. Suggested order of work

1. Clone Prism into the project folder, run `./Prism/00.SETUP.sh`
   (section 2b), check the environment variables in `conf/ENV.sh`
   (section 2c), and check Singularity or Apptainer is available on
   the compute nodes.
2. Inspect the WGS inputs: FASTQ or BAM? If BAM, check reference
   contigs, `-Y`, MC tags, and HLA ALT contigs.
3. Decide GRCh37_hmf vs GRCh38_hmf.
4. Stage reference data (section 4) and check
   `conf/genome_GRCh38_hmf.config`.
5. Check `conf/iris.config` and `conf/params.yaml`, and build the
   samplesheet with `Prism/scripts/makeOncoanalyserInput.R` (see
   `README.md`).
6. Run one tumor/normal pair first; check the ORANGE report and
   PURPLE purity/ploidy before submitting the full cohort.
7. Delete the run's work folder under
   `/scratch/core001/bic/socci/Oncoanalyser/` once outputs are
   verified.

## 10. Open questions for this project

- Input format of the WGS data (FASTQ vs BAM/CRAM), and the reference
  used if BAM.
- Tumor/normal pairs or tumor-only?
- Is there RNA-seq to include (would switch to WGTS with RNA rows)?
- Target genome build for downstream comparison with other results.
- UMIs in the library prep?
