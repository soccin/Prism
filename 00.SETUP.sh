#!/bin/bash
#
# Prism SETUP
#
# Run once after cloning, from the project folder:
#   ./Prism/00.SETUP.sh
# Run it again whenever the image cache may have been emptied.
#

set -eu

PDIR=$(dirname "$(readlink -f "$0")")
START_DIR=$PWD

log() {
    echo "[$(date '+%F %T')] $*"
}

#
# Install nextflow in Prism/bin
#
# conf/ENV.sh sets NXF_VER (the pinned version) and NXF_HOME, so the
# install does not write to the home folder.
#

source "$PDIR/conf/ENV.sh"

# Never write to the node's /tmp
mkdir -p /localscratch/soccin/oncoanalyser
SETUP_TMP=$(mktemp -d -p /localscratch/soccin/oncoanalyser setup_XXXXXX)
export TMPDIR=$SETUP_TMP
export NXF_OPTS="$NXF_OPTS -Djava.io.tmpdir=$SETUP_TMP"

mkdir -p "$PDIR/bin"
cd "$PDIR/bin"
curl -s https://get.nextflow.io | bash
cd "$START_DIR"

echo
log "Installed nextflow $NXF_VER in $PDIR/bin"

#
# Make sure the gridss image is in the image cache
#
# VIRUSBREAKEND uses nf-core/gridss, the only oncoanalyser 3.0.0 image
# that exists only in Docker format. If it is not in the cache,
# Nextflow builds it inside the 8 GB head job, which runs out of
# memory and stops the run hours in. Build it here, in its own job
# (scripts/buildSifImage.sh), and wait for it. The file name is the
# one Nextflow looks for in NXF_SINGULARITY_CACHEDIR.
#

GRIDSS_URI=docker://quay.io/nf-core/gridss:2.13.2--1
GRIDSS_IMG=$NXF_SINGULARITY_CACHEDIR/quay.io-nf-core-gridss-2.13.2--1.img

echo
log "Checking the image cache for the gridss image (used by VIRUSBREAKEND)"
log "  $GRIDSS_IMG"

if [ -s "$GRIDSS_IMG" ]; then
    log "Found. Nothing to build."
    log "Setup complete."
    exit 0
fi

log "Not found. Nextflow cannot download this image ready-made, and"
log "building it inside the pipeline head job runs out of memory."
log "Submitting a SLURM job to build it now."

# Without TMPDIR: this script's temp folder exists only on this node,
# and SLURM logs an error when the job's TMPDIR is missing on its node.
# The job sets its own.
JOB=$(env -u TMPDIR sbatch --parsable "$PDIR/scripts/buildSifImage.sh" \
    "$GRIDSS_URI" "$GRIDSS_IMG")
JOB=${JOB%%;*}
JOB_LOG=$START_DIR/buildSifImage.$JOB.out

log "Submitted build job $JOB"
log "  Job log: $JOB_LOG"
log "Waiting for it to finish (usually 10 to 30 minutes)."
log "Ctrl-C stops the waiting, not the job. If you stop it, run this"
log "script again after job $JOB ends to check the result."

LAST=""
while true; do
    STATE=$(squeue -h -j "$JOB" -o %T 2>/dev/null || true)
    if [ -z "$STATE" ]; then
        break
    fi
    if [ "$STATE" != "$LAST" ]; then
        log "Build job $JOB: $STATE"
        LAST=$STATE
    fi
    sleep 30
done

if [ -s "$GRIDSS_IMG" ]; then
    log "Build job $JOB finished. Image is in the cache:"
    log "  $GRIDSS_IMG"
    log "Setup complete."
else
    log "ERROR: build job $JOB ended but the image is not in the cache." >&2
    log "  Check the job log: $JOB_LOG" >&2
    log "  Do not start the pipeline until this is fixed." >&2
    exit 1
fi
