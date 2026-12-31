#!/bin/bash
#SBATCH -J cohortReport
#SBATCH -p cpushort,cmobic_short
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o cohortReport.%j.out

# Prism: cohort report from a finished oncoanalyser run. Reads the
# per-sample result tables of every group and writes one workbook with
# the genome-wide results of each sample (purity, ploidy, whole genome
# duplication, microsatellite status, mutational burden, HR status,
# viruses, DPYD status, quality checks), the virus, QC warning,
# mutational signature and HLA tables, and counts over the cohort.
# Mutations, copy number events and structural variants are not in it:
# they are in the SV, CNV and SNV reports (README, Post-processing).
# It counts and lists; it applies no significance test and leaves no
# sample out. It stops, and writes no report, if a sample has no Virus
# Interpreter file; ROOT/res/prism/cohort/cohort_report.FIX.txt then says
# which and how to fix it. Run it from the project directory, as a job or on a
# compute node:
#   sbatch ./Prism/cohortReport.sh [-m MANIFEST] [OUT_DIR]
#   ./Prism/cohortReport.sh [-m MANIFEST] [OUT_DIR]
# OUT_DIR defaults to out. ROOT is the folder that holds OUT_DIR; the
# report goes to ROOT/res/prism/cohort:
#   prism_report.xlsx   one sheet per table; sheet "manifest" says what
#                       each sheet holds, sheet "glossary" explains
#                       every column
#   data/<table>.csv    the same tables as CSV
# Logs go to OUT_DIR/logs/other, with the pipeline's own:
#   cohortReport.<jobid>.out   this job's SLURM log, moved there at the
#                              end of the job (sbatch only)
# MANIFEST is a CSV with the columns sample_id (tumor sample) and
# sample_class (for example Tumor, CellLine); other columns are copied
# to the samples sheet. Without it every sample has class Tumor.
# A rerun replaces the workbook and the CSV files it writes; it deletes
# no other file.

set -eu
set -o pipefail

usage() {
    cat <<EOF
Usage: sbatch ./Prism/cohortReport.sh [-m MANIFEST] [OUT_DIR]
       ./Prism/cohortReport.sh [-m MANIFEST] [OUT_DIR]

Write the cohort report of an oncoanalyser output folder to
ROOT/res/prism/cohort (prism_report.xlsx and data/*.csv), where ROOT is
the folder that holds OUT_DIR. Start it from the project directory; run
it directly only on a compute node.

  -m MANIFEST  CSV with sample_id and sample_class; other columns are
               copied to the samples sheet
  OUT_DIR      oncoanalyser output folder (default: out)
  -h           show this help
EOF
}

MANIFEST=""
while getopts ":m:h" opt; do
    case $opt in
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
RES_DIR=$ROOT/res/prism/cohort
LOG_DIR=$OUT_DIR/logs/other

R_ARGS=()
if [ -n "$MANIFEST" ]; then
    if [ ! -f "$MANIFEST" ]; then
        echo "MANIFEST not found: $MANIFEST" >&2
        exit 1
    fi
    R_ARGS+=(--manifest "$(readlink -f "$MANIFEST")")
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

# Never write to the node's /tmp. A new folder per run (mktemp), as in
# runOncoanalyser.sh. No automatic cleanup.
mkdir -p /localscratch/soccin/oncoanalyser
TMP_DIR=$(mktemp -d -p /localscratch/soccin/oncoanalyser cohortReport_XXXXXX)
export TMPDIR=$TMP_DIR

mkdir -p "$RES_DIR/data" "$LOG_DIR"

PRISM_VERSION=$(git -C "$PDIR" describe --always --dirty 2>/dev/null || echo unknown)

echo "PRISM=$PDIR ($PRISM_VERSION)"
echo "OUT_DIR=$OUT_DIR"
echo "RES_DIR=$RES_DIR"
echo "LOG_DIR=$LOG_DIR"
echo "MANIFEST=${MANIFEST:-none}"
echo "TMPDIR=$TMPDIR"

Rscript --vanilla "$PDIR/scripts/cohortReport.R" \
    --out-dir "$OUT_DIR" \
    --res-dir "$RES_DIR" \
    --version "$PRISM_VERSION" \
    ${R_ARGS[@]+"${R_ARGS[@]}"}

echo "Report in $RES_DIR"
echo "Logs in $LOG_DIR"

# Move this job's SLURM log (#SBATCH -o, in the submit folder) to
# LOG_DIR. Only a file with exactly that name is moved, so a direct run
# inside an interactive allocation leaves that session's log alone. On
# the same file system mv is a rename and SLURM keeps writing to the
# moved file, so nothing after this line is lost.
SLURM_LOG=cohortReport.${SLURM_JOB_ID:-none}.out
if [ -n "${SLURM_JOB_ID:-}" ] && [ -f "$SLURM_LOG" ]; then
    echo "SLURM log moved to $LOG_DIR/$SLURM_LOG"
    mv "$SLURM_LOG" "$LOG_DIR/"
fi
