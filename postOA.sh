#!/bin/bash
#SBATCH -J postOA
#SBATCH -p cmobic_short
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 03:00:00
#SBATCH -o postOA.%j.out

# Prism: the whole post-processing of a finished oncoanalyser run, in one
# job. Steps, in order:
#   qcCohort         qcCohort.sh: QSEE over all groups (res/prism/qc/hmf)
#   cohortReport     cohortReport.sh: the cohort report (res/prism/cohort)
#   postOA           scripts/postOA.R stacks the per-sample LINX tables of
#                    every group into one table each, with the group and
#                    the sample in front, and writes samples.tsv. Lines
#                    are copied as LINX wrote them: no row is left out and
#                    no value is changed.
#   bamEvidence      scripts/bamEvidence.py, once per BAM of the run (each
#                    tumor and each normal, one after the other): read
#                    counts at every SV breakend of the cohort
#                    (res/prism/db/bam_evidence)
#   svCohort         scripts/svCohort.R: one table of the somatic SV events
#                    of all groups: every record of PURPLE's
#                    purple.sv.vcf.gz (all FILTER values), one row per
#                    event, with every field PURPLE, ESVEE and LINX wrote
#                    for it, key columns first, the driver gene panel role
#                    of each gene and the 5' and 3' gene of each fusion,
#                    region tracks (TRACK_DIR), the same breakends in other
#                    groups, the BAM read counts and the matching sites of
#                    the population SV call sets (TRACK_DIR, popSvSites.sh),
#                    unpacked for analysis (fixed pairs split, repeated
#                    columns dropped; each step checked). No row is left
#                    out and no value is interpreted.
#   tsvToParquet     scripts/tsvToParquet.py (python3 with pyarrow): the
#                    typed Parquet copy of that table
#   checkSvCohort    docs/scripts/checkSvCohort.R rebuilds every PURPLE VCF
#                    record and ESVEE row from the table, recomputes the
#                    gene roles and fusion genes, and checks the Parquet copy
#   svReport, orangeSvReport          res/prism/sv
#   orangeCnvReport, prismCnvReport   res/prism/cnv
#   orangeSnvReport, prismSnvReport   res/prism/snv
# A step runs only if the steps it needs succeeded: everything after
# qcCohort and cohortReport needs postOA; svCohort needs every BAM count;
# tsvToParquet, checkSvCohort and svReport need svCohort; orangeSvReport
# needs svReport. A failed step does not stop the others, so one job
# shows every problem. The job ends with one status line per step and
# exits 1 if any step failed or was skipped. The status line gives the
# number of unexpected warning lines the step printed, if there are any
# (WARNING_RE and EXPECTED_RE below). Warnings change neither the status of
# the step nor the exit code of the job.
# Run it from the project directory, as a job or on a compute node:
#   sbatch ./Prism/postOA.sh [-t TRACK_DIR] [-m MANIFEST] [OUT_DIR]
#   ./Prism/postOA.sh [-t TRACK_DIR] [-m MANIFEST] [OUT_DIR]
# OUT_DIR defaults to out. TRACK_DIR is the folder written by
# scripts/fetchTracks.sh (default below). MANIFEST is passed to
# cohortReport.sh. ROOT is the folder that holds OUT_DIR; the tables go to
# ROOT/res/prism/db:
#   manifest.tsv         what each file holds, where it comes from, and
#                        the number of groups and rows in it
#   samples.tsv          one row per group: group_id, sample_id (tumor),
#                        normal_id, run_mode, linx_version
#   rows_per_sample.tsv  the number of rows each group adds to each table
#   bam_evidence/<sample>.bam_evidence.tsv.gz
#                        read counts at every breakend of the cohort
#   sv_cohort_filtered.parquet
#                        one row per somatic SV event, typed; lists as
#                        arrays. Read with nanoparquet (R), pyarrow or
#                        polars (Python)
#   sv_cohort_filtered.tsv.gz
#                        the same table as text; lists joined with | (VCF
#                        lists with ",", LINX svs.tsv lists with ";")
#   sv_cohort_filtered.columns.tsv
#                        its column dictionary: description, type, list
#                        separator and count column, and the number of
#                        non-empty values of every column
#   data/linx_somatic_<table>.tsv.gz
#                        every group: svs, clusters, links, breakend,
#                        fusion, drivers, driver_catalog
#   data/linx_germline_<table>.tsv.gz
#                        groups with a matched normal: svs, breakend,
#                        disruption, clusters, links, driver_catalog
# Each data table has the columns group_id and sample_id, then the
# columns of the LINX file (see the LINX README). LINX's neoepitope and
# vis_* files are not aggregated. A step fails if a file is missing, if
# the files of a table have different headers, if a line has a different
# number of fields than its header, if the SV events do not account for
# every PURPLE record and LINX row, if a BAM's read groups do not all name
# its sample, if a tumor or normal has no BAM evidence file or its rows do
# not match the PURPLE records one to one, if a population SV table is
# missing, if the driver gene panel is missing or lists a gene twice or a
# role other than ONCO or TSG, if a LINX fusion breakend has no breakend
# row or a fusion name is neither <5' gene>_<3' gene> nor
# @<region>_<3' gene>, if an unpacking step finds a row that breaks its
# assumption, if the column dictionary differs from its reference copy
# docs/sv_cohort_filtered.columns.csv (svCohort then writes the new one as
# sv_cohort_filtered.columns.new.csv to review and copy over the
# reference), if a value does not fit its column's type, if a check of
# checkSvCohort fails, or if a report's own checks fail.
# The Hartwig resource folder (sv_prep_blacklist, unmap_regions,
# DriverGenePanel) is read from ref_data_hmf_data_path in the newest
# OUT_DIR/pipeline_info/params_*.json.
# Logs go to OUT_DIR/logs/other, with the pipeline's own:
#   postOA.<jobid>.out   this job's SLURM log, moved there at the end of
#                        the job only if every step is OK (sbatch only).
#                        A failed job leaves it in the submit folder, so
#                        the failure is seen.
# A rerun replaces these files.

set -u
set -o pipefail

usage() {
    cat <<EOF
Usage: sbatch ./Prism/postOA.sh [-t TRACK_DIR] [-m MANIFEST] [OUT_DIR]
       ./Prism/postOA.sh [-t TRACK_DIR] [-m MANIFEST] [OUT_DIR]

Run the whole post-processing of an oncoanalyser output folder: cohort
QC, cohort report, the cohort tables in ROOT/res/prism/db (stacked LINX
tables, BAM read counts, the somatic SV event table as Parquet and TSV,
checked against its sources) and the SV, CNV and SNV reports, where ROOT
is the folder that holds OUT_DIR. Needs Rscript (tidyverse, fs,
GenomicRanges, IRanges, S4Vectors, nanoparquet) and python3 with pyarrow
and pysam. Start it from the project directory; run it directly only on
a compute node.

  -t TRACK_DIR region tracks from scripts/fetchTracks.sh
               (default: $DEFAULT_TRACK_DIR)
  -m MANIFEST  CSV for cohortReport.sh (sample_id, sample_class)
  OUT_DIR      oncoanalyser output folder (default: out)
  -h           show this help
EOF
}

DEFAULT_TRACK_DIR=/scratch/core001/bic/socci/reference/prism_tracks/GRCh38
TRACK_DIR=$DEFAULT_TRACK_DIR
MANIFEST=""
while getopts ":t:m:h" opt; do
    case $opt in
        t) TRACK_DIR=$OPTARG ;;
        m) MANIFEST=$OPTARG ;;
        h) usage; exit 0 ;;
        *) usage >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

if [ $# -gt 1 ]; then
    usage >&2
    exit 1
fi

OUT_DIR=${1:-out}
OUT_DIR=${OUT_DIR%/}
if [ ! -d "$OUT_DIR" ]; then
    echo "OUT_DIR not found: $OUT_DIR" >&2
    exit 1
fi
ROOT=$(cd "$(dirname "$OUT_DIR")" && pwd)
OUT_DIR=$ROOT/$(basename "$OUT_DIR")
RES_DIR=$ROOT/res/prism/db
EVIDENCE_DIR=$RES_DIR/bam_evidence
LOG_DIR=$OUT_DIR/logs/other

if [ -n "$MANIFEST" ] && [ ! -f "$MANIFEST" ]; then
    echo "MANIFEST not found: $MANIFEST" >&2
    exit 1
fi

TRACK_DIR=${TRACK_DIR%/}
if [ ! -f "$TRACK_DIR/tracks.tsv" ]; then
    echo "No tracks.tsv in TRACK_DIR: $TRACK_DIR (run scripts/fetchTracks.sh)" >&2
    exit 1
fi

# The Hartwig resource folder of the run, from the newest params file.
shopt -s nullglob
PARAMS_FILES=("$OUT_DIR"/pipeline_info/params_*.json)
BAMS=("$OUT_DIR"/*/alignments/*/*.redux.bam)
shopt -u nullglob
if [ ${#PARAMS_FILES[@]} -eq 0 ]; then
    echo "No params_*.json in $OUT_DIR/pipeline_info" >&2
    exit 1
fi
PARAMS=${PARAMS_FILES[${#PARAMS_FILES[@]}-1]}
HMF_DIR=$(sed -n 's/^ *"ref_data_hmf_data_path": *"\([^"]*\)".*$/\1/p' "$PARAMS")
HMF_DIR=${HMF_DIR%/}
if [ ! -d "$HMF_DIR" ]; then
    echo "Hartwig resource folder not found: '$HMF_DIR' (from $PARAMS)" >&2
    exit 1
fi
if [ ${#BAMS[@]} -eq 0 ]; then
    echo "No BAMs under $OUT_DIR/*/alignments" >&2
    exit 1
fi

# Find the Prism folder (PDIR), as in runOncoanalyser.sh: sbatch runs a
# copy of this script from the SLURM spool folder, so $0 only works when
# the script is run directly. The first candidate that holds
# conf/iris.config is used:
#   1. the folder of $0 (direct run)
#   2. SBATCH_SCRIPT_DIR (set by the ~/bin/sbatch wrapper)
#   3. the folder of the submitted script, from scontrol (plain sbatch)
is_prism_dir() {
    [ -n "$1" ] && [ -f "$1/conf/iris.config" ]
}

PDIR=$(dirname "$(readlink -f "$0")")
if ! is_prism_dir "$PDIR"; then
    PDIR=${SBATCH_SCRIPT_DIR:-}
fi
if ! is_prism_dir "$PDIR" && [ -n "${SLURM_JOB_ID:-}" ]; then
    SUBMITTED=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null \
        | sed -n 's/^ *Command=\([^ ]*\).*/\1/p' || true)
    PDIR=""
    if [ -n "$SUBMITTED" ]; then
        PDIR=$(dirname "$(readlink -f "$SUBMITTED")")
    fi
fi
if ! is_prism_dir "$PDIR"; then
    echo "Cannot find the Prism folder (no conf/iris.config)." >&2
    echo "Set SBATCH_SCRIPT_DIR to the Prism folder and resubmit." >&2
    exit 1
fi

if ! command -v Rscript >/dev/null; then
    echo "Rscript not found on PATH" >&2
    exit 1
fi
if ! Rscript --vanilla -e 'quit(status = !requireNamespace("nanoparquet", quietly = TRUE))'; then
    echo "R package nanoparquet not installed (needed by checkSvCohort.R)" >&2
    exit 1
fi
if ! python3 -c 'import pyarrow' 2>/dev/null; then
    echo "python3 with pyarrow not found (python3 -m pip install --user pyarrow)" >&2
    exit 1
fi
if ! python3 -c 'import pysam' 2>/dev/null; then
    echo "python3 with pysam not found (python3 -m pip install --user pysam)" >&2
    exit 1
fi

# Never write to the node's /tmp. A new folder per run (mktemp), as in
# runOncoanalyser.sh. No automatic cleanup.
mkdir -p /localscratch/soccin/oncoanalyser
TMP_DIR=$(mktemp -d -p /localscratch/soccin/oncoanalyser postOA_XXXXXX)
export TMPDIR=$TMP_DIR

mkdir -p "$RES_DIR/data" "$EVIDENCE_DIR"

THREADS=${SLURM_CPUS_PER_TASK:-4}
PRISM_VERSION=$(git -C "$PDIR" describe --always --dirty 2>/dev/null || echo unknown)

echo "PRISM=$PDIR ($PRISM_VERSION)"
echo "OUT_DIR=$OUT_DIR"
echo "RES_DIR=$RES_DIR"
echo "LOG_DIR=$LOG_DIR"
echo "TMPDIR=$TMPDIR"
echo "TRACK_DIR=$TRACK_DIR"
echo "HMF_DIR=$HMF_DIR"
echo "MANIFEST=${MANIFEST:-none}"
echo "BAMS=${#BAMS[@]}"

# What counts as a warning line in a step's output (extended regular
# expressions, any match in the line):
#   [WARN ], [WARN], " WARN "     log level of the Hartwig tools
#   [W::                          htslib
#   Warning, warning:             R, Python and bash
#   There were N warnings         R and dplyr
# Lines are counted, not warnings: R prints one "Warning messages:" line for
# several warnings, and dplyr's summary is two lines ("Warning message:" and
# "There were N warnings in ...").
WARNING_RE='\[WARN ?\]| WARN |\[W::|Warning|warning:|There were [0-9]+ warnings'
# Warning lines that are expected and not counted (they stay in the log):
#   an index older than its data file: a non-issue (user decision
#   2026-12-30).
# The known missing QSEE cohort percentiles need no entry: qcCohort.sh
# prints their number in a line that WARNING_RE does not match.
EXPECTED_RE='^\[W::[^]]*\] The index file is older than the data file'

# Each step: its status is OK, FAILED (exit code) or SKIPPED (a step it
# needs did not succeed). WARNINGS holds the number of unexpected warning
# lines of a step that ran.
declare -A STATUS
declare -A WARNINGS
STEPS=()
ok() {
    [ "${STATUS[$1]:-}" = OK ]
}
# run_step NAME COMMAND [ARGS]
# Run a step. Its output (stdout and stderr) is printed and also saved to
# TMP_DIR/NAME.log, from which the warnings are counted. The status is that
# of the command, not of tee.
run_step() {
    local name=$1 log=$TMP_DIR/$1.log codes
    shift
    STEPS+=("$name")
    echo
    echo "==== $(date +%T) $name"
    "$@" 2>&1 | tee "$log"
    codes=("${PIPESTATUS[@]}")
    if [ "${codes[0]}" -eq 0 ]; then
        STATUS[$name]=OK
    else
        STATUS[$name]="FAILED (exit ${codes[0]})"
    fi
    if [ "${codes[1]}" -eq 0 ]; then
        WARNINGS[$name]=$(grep -aE "$WARNING_RE" "$log" | grep -avcE "$EXPECTED_RE")
    else
        WARNINGS[$name]="?"
        echo "$name: could not write $log; warnings not counted" >&2
    fi
    echo "==== $(date +%T) $name: $(status_text "$name")"
}
# status_text NAME: the status of a step, with its number of unexpected
# warning lines if that is not 0.
status_text() {
    local n=${WARNINGS[$1]:-0}
    case $n in
        0) echo "${STATUS[$1]}" ;;
        1) echo "${STATUS[$1]} (1 unexpected warning)" ;;
        *) echo "${STATUS[$1]} ($n unexpected warnings)" ;;
    esac
}
skip_step() {
    STEPS+=("$1")
    STATUS[$1]="SKIPPED (needs $2)"
    echo
    echo "==== $1: ${STATUS[$1]}"
}

# shellcheck disable=SC2329  # called through run_step
count_bams() {
    local bam sample rc=0
    for bam in "${BAMS[@]}"; do
        sample=$(basename "$bam" .redux.bam)
        echo "$(date +%T) $sample: $bam"
        python3 "$PDIR/scripts/bamEvidence.py" \
            --out-dir "$OUT_DIR" \
            --samples "$RES_DIR/samples.tsv" \
            --bam "$bam" \
            --sample-id "$sample" \
            --output "$EVIDENCE_DIR/$sample.bam_evidence.tsv.gz" \
            --threads "$THREADS" || rc=1
    done
    return "$rc"
}

if [ -n "$MANIFEST" ]; then
    MANIFEST_ARGS=(-m "$MANIFEST")
else
    MANIFEST_ARGS=()
fi

run_step qcCohort bash "$PDIR/qcCohort.sh" "$OUT_DIR"
run_step cohortReport bash "$PDIR/cohortReport.sh" "${MANIFEST_ARGS[@]}" "$OUT_DIR"

run_step postOA Rscript --vanilla "$PDIR/scripts/postOA.R" \
    --out-dir "$OUT_DIR" \
    --res-dir "$RES_DIR"

if ok postOA; then
    run_step bamEvidence count_bams
else
    skip_step bamEvidence postOA
fi

if ok bamEvidence; then
    run_step svCohort Rscript --vanilla "$PDIR/scripts/svCohort.R" \
        --out-dir "$OUT_DIR" \
        --db-dir "$RES_DIR" \
        --track-dir "$TRACK_DIR" \
        --hmf-dir "$HMF_DIR" \
        --bam-dir "$EVIDENCE_DIR" \
        --dict-ref "$PDIR/docs/sv_cohort_filtered.columns.csv"
else
    skip_step svCohort bamEvidence
fi

if ok svCohort; then
    run_step tsvToParquet python3 "$PDIR/scripts/tsvToParquet.py" \
        "$RES_DIR/sv_cohort_filtered.tsv.gz" \
        "$RES_DIR/sv_cohort_filtered.columns.tsv" \
        "$RES_DIR/sv_cohort_filtered.parquet"
else
    skip_step tsvToParquet svCohort
fi

if ok tsvToParquet; then
    run_step checkSvCohort Rscript --vanilla "$PDIR/docs/scripts/checkSvCohort.R" "$OUT_DIR" "$RES_DIR" "$HMF_DIR"
else
    skip_step checkSvCohort tsvToParquet
fi

if ok svCohort; then
    run_step svReport Rscript --vanilla "$PDIR/scripts/svReport.R" "$RES_DIR" "$ROOT/res/prism/sv" "$OUT_DIR"
else
    skip_step svReport svCohort
fi

if ok svReport; then
    run_step orangeSvReport Rscript --vanilla "$PDIR/scripts/orangeSvReport.R" "$OUT_DIR" "$RES_DIR" "$ROOT/res/prism/sv"
else
    skip_step orangeSvReport svReport
fi

for report in orangeCnvReport prismCnvReport; do
    if ok postOA; then
        run_step "$report" Rscript --vanilla "$PDIR/scripts/$report.R" "$OUT_DIR" "$RES_DIR" "$ROOT/res/prism/cnv"
    else
        skip_step "$report" postOA
    fi
done
for report in orangeSnvReport prismSnvReport; do
    if ok postOA; then
        run_step "$report" Rscript --vanilla "$PDIR/scripts/$report.R" "$OUT_DIR" "$RES_DIR" "$ROOT/res/prism/snv"
    else
        skip_step "$report" postOA
    fi
done

echo
echo "==== summary"
RC=0
for name in "${STEPS[@]}"; do
    printf '%-16s %s\n' "$name" "$(status_text "$name")"
    ok "$name" || RC=1
done
echo "Tables in $RES_DIR"
echo "Logs in $LOG_DIR"

# Move this job's SLURM log (#SBATCH -o, in the submit folder) to LOG_DIR
# only if every step is OK. A failed job, or one stopped by a check above,
# leaves its log in the submit folder, where it shows the failure. Only a
# file with exactly that name is moved, so a direct run inside an
# interactive allocation leaves that session's log alone. On the same file
# system mv is a rename and SLURM keeps writing to the moved file.
SLURM_LOG=postOA.${SLURM_JOB_ID:-none}.out
if [ $RC -eq 0 ] && [ -n "${SLURM_JOB_ID:-}" ] && [ -f "$SLURM_LOG" ]; then
    mkdir -p "$LOG_DIR"
    echo "SLURM log moved to $LOG_DIR/$SLURM_LOG"
    mv "$SLURM_LOG" "$LOG_DIR/"
elif [ $RC -ne 0 ]; then
    echo "FAILED: log left in the submit folder"
fi
exit $RC
