#!/bin/bash
#SBATCH -J oncoanalyser
#SBATCH -p cmobic_cpu
#SBATCH --qos=priority
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 7-00:00:00
#SBATCH -o oncoanalyser.%j.out

# Prism: Nextflow head job for nf-core/oncoanalyser 3.0.0.
# Clone Prism into the project directory, run 00.SETUP.sh once, then
# from the project directory either submit it or run it directly:
#   sbatch ./Prism/runOncoanalyser.sh INPUT.csv [WORK_DIR]
#   ./Prism/runOncoanalyser.sh INPUT.csv [WORK_DIR]
# INPUT.csv: the oncoanalyser samplesheet (e.g. oncoanalyser_input.csv).
# Optional WORK_DIR: an existing
#   /scratch/core001/bic/socci/Oncoanalyser/<YYYYMMDD_HHMMSS>
# folder to -resume a previous run; otherwise conf/ENV.sh makes a new one.
# Outputs (./out, oncoanalyser.<jobid>.out, .nextflow.log) go to the
# directory the script is started from, not to the Prism folder.
# The first run in a project directory saves a copy of INPUT.csv as
# oncoanalyser_input.run.csv. A later run whose INPUT.csv differs from
# that copy prints a warning and proceeds; the copy is never replaced.

set -eu

usage() {
    cat <<EOF
Usage: sbatch ./Prism/runOncoanalyser.sh INPUT.csv [WORK_DIR]
       ./Prism/runOncoanalyser.sh INPUT.csv [WORK_DIR]

Run nf-core/oncoanalyser 3.0.0, as a SLURM head job (sbatch) or in
the current shell. Start it from the project directory.

  INPUT.csv  oncoanalyser samplesheet (e.g. oncoanalyser_input.csv)
  WORK_DIR   existing /scratch/core001/bic/socci/Oncoanalyser/<YYYYMMDD_HHMMSS>
             folder to -resume; omit to start a new run in a new folder
  -h         show this help

The first run in a project directory saves a copy of INPUT.csv as
oncoanalyser_input.run.csv. A later run whose INPUT.csv differs from
that copy prints a warning and proceeds; its groups go to the same out/.
Start a new cohort in a new project directory.
EOF
}

if [ "${1:-}" = "-h" ] || [ "${1:-}" = "--help" ]; then
    usage
    exit 0
fi

if [ $# -lt 1 ] || [ $# -gt 2 ]; then
    usage >&2
    exit 1
fi

INPUT=$(realpath "$1")
if [ ! -f "$INPUT" ]; then
    echo "INPUT.csv not found: $1" >&2
    exit 1
fi

# Find the Prism folder (PDIR). sbatch runs a copy of this script from
# the SLURM spool folder, so $0 only works when the script is run
# directly. Candidates, in order; the first one that holds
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

if [ ! -x "$PDIR/bin/nextflow" ]; then
    echo "Nextflow is not installed in $PDIR/bin." >&2
    echo "Run: $PDIR/00.SETUP.sh" >&2
    exit 1
fi

source "$PDIR/conf/ENV.sh"
# Used in conf/iris.config. Absolute, because tasks run in other folders.
PRISM_DIR=$(readlink -f "$PDIR")
export PRISM_DIR
if [ -n "${2:-}" ]; then
    if [ ! -d "$2" ]; then
        echo "WORK_DIR not found: $2" >&2
        exit 1
    fi
    export NXF_WORK=$2
fi

# Save the first samplesheet of the project directory. Later ones are
# compared with it (below). The saved copy is never replaced or removed.
# This comes after all other checks, so a run that they stop does not
# save a copy.
OUT_DIR=$PWD/out    # outdir in conf/params.yaml
SAVED_INPUT=$PWD/oncoanalyser_input.run.csv
SAVED_NOTE=""       # printed below, after the PRISM= to TMPDIR= lines

if [ ! -e "$SAVED_INPUT" ]; then
    if [ -e "$OUT_DIR" ]; then
        SAVED_NOTE="NOTE: $OUT_DIR exists, but there was no saved samplesheet.
  Cannot check that the earlier run used the same samplesheet.
"
    fi
    # Write under another name, then link: the saved copy is never
    # incomplete, and of two runs started together only one can save its
    # samplesheet (ln fails if the name exists); the other is compared
    # with it. Read-only, so that it is not edited by accident.
    SAVED_TMP=$SAVED_INPUT.tmp.$$
    cp "$INPUT" "$SAVED_TMP"
    chmod a-w "$SAVED_TMP"
    if LN_ERROR=$(ln "$SAVED_TMP" "$SAVED_INPUT" 2>&1); then
        SAVED_NOTE="${SAVED_NOTE}Saved the samplesheet as $SAVED_INPUT
  Later runs are compared with it."
    else
        SAVED_NOTE="${SAVED_NOTE}Did not save this samplesheet; another run may have saved its own first:
  $LN_ERROR"
    fi
    rm -f "$SAVED_TMP"
fi

# Never write to the node's /tmp: it is too small. Temp files go to
# node-local /localscratch.
# TMPDIR is /localscratch itself, not a folder under it: sbatch passes
# the head job's environment to every task, and SLURM logs an error and
# sets TMPDIR to /tmp if the folder does not exist on the task's node.
# /localscratch exists on every node. Each task then gets its own
# folder from beforeScript in conf/iris.config.
# The Nextflow JVM (NXF_TEMP, -Djava.io.tmpdir) and Singularity image
# pulls use a new folder per run (mktemp), so this works both via sbatch
# and when run directly (./runOncoanalyser.sh), where SLURM_JOB_ID is
# unset or belongs to the interactive session.
# No automatic cleanup; the folder is left for manual removal.
mkdir -p /localscratch/soccin/oncoanalyser
NXF_LOCAL_TMP=$(mktemp -d -p /localscratch/soccin/oncoanalyser head_XXXXXX)
export TMPDIR=/localscratch
export NXF_TEMP=$NXF_LOCAL_TMP
export SINGULARITY_TMPDIR=$NXF_LOCAL_TMP
export APPTAINER_TMPDIR=$NXF_LOCAL_TMP
export NXF_OPTS="$NXF_OPTS -Djava.io.tmpdir=$NXF_LOCAL_TMP"

PRISM_VERSION=$(git -C "$PDIR" describe --always --dirty 2>/dev/null || echo unknown)

echo "PRISM=$PDIR ($PRISM_VERSION)"
echo "INPUT=$INPUT"
echo "NXF_WORK=$NXF_WORK"
echo "TMPDIR=$TMPDIR (head job temp folder: $NXF_LOCAL_TMP)"
if [ -n "$SAVED_NOTE" ]; then
    echo "$SAVED_NOTE"
fi

# A samplesheet that differs from the saved copy gives a warning, not an
# error (user decision 2026-12-31). The content is compared, not the path.
CMP_STATUS=0
cmp -s "$INPUT" "$SAVED_INPUT" || CMP_STATUS=$?
if [ "$CMP_STATUS" -eq 1 ]; then
    cat >&2 <<EOF
WARNING: this samplesheet differs from the one saved in this project folder.
The run continues with the given samplesheet.
  given: $INPUT
  saved: $SAVED_INPUT
To see what differs:
  diff "$SAVED_INPUT" "$INPUT"
The groups of this samplesheet go to the same out/ as those of earlier
runs, and postOA.sh and the other post-processing scripts read every
group in out/. If you do not want that, stop this run and run the new
samplesheet in a new project folder.

EOF
elif [ "$CMP_STATUS" -gt 1 ]; then
    cat >&2 <<EOF
WARNING: cannot compare the samplesheet with the saved copy.
The run continues with the given samplesheet.
  given: $INPUT
  saved: $SAVED_INPUT
If the two differ, the groups of this samplesheet go to the same out/ as
those of earlier runs, and postOA.sh and the other post-processing
scripts read every group in out/.

EOF
fi

"$PDIR/bin/nextflow" run nf-core/oncoanalyser \
    -revision 3.0.0 \
    -profile singularity \
    -config "$PDIR/conf/genome_GRCh38_hmf.config" \
    -c "$PDIR/conf/iris.config" \
    -params-file "$PDIR/conf/params.yaml" \
    --input "$INPUT" \
    -resume
