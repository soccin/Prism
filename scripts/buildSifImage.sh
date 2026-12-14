#!/bin/bash
#SBATCH -J buildSifImage
#SBATCH -p cmobic_short
#SBATCH --qos=priority
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o buildSifImage.%j.out

# Prism: build a Singularity image (SIF) from a Docker registry image
# and put it where Nextflow looks for it in the image cache.
#   sbatch ./Prism/scripts/buildSifImage.sh DOCKER_URI IMAGE_FILE
# 00.SETUP.sh submits it for the gridss image of VIRUSBREAKEND:
#   DOCKER_URI  docker://quay.io/nf-core/gridss:2.13.2--1
#   IMAGE_FILE  <cache>/quay.io-nf-core-gridss-2.13.2--1.img
#
# Why: every other oncoanalyser 3.0.0 image is a finished SIF file
# downloaded from depot.galaxyproject.org. nf-core/gridss exists only
# in Docker format, so without a cached copy Nextflow builds it inside
# the head job. That build runs mksquashfs, which sizes its buffers
# from the node's RAM (25%, about 250 GB on a 1 TB node), not from the
# job's memory. In the 8 GB head job it was killed (exit 137) and the
# run stopped about 11 hours in. Apptainer 1.5.4 ignores the cluster's
# mksquashfs-slurm wrapper ("mksquashfs path" was removed in Apptainer
# 1.1.0), so the buffer size is set here with -mem.
#
# The image is built to IMAGE_FILE.part.<jobid> and renamed when
# complete, so a failed build never leaves a file Nextflow would use.

set -eu

if [ $# -ne 2 ]; then
    echo "Usage: sbatch ./Prism/scripts/buildSifImage.sh DOCKER_URI IMAGE_FILE" >&2
    exit 1
fi

DOCKER_URI=$1
IMAGE_FILE=$2
JOB=${SLURM_JOB_ID:-local}

if [ -s "$IMAGE_FILE" ]; then
    echo "Image already present, nothing to do: $IMAGE_FILE"
    exit 0
fi

# Never write to the node's /tmp. The downloaded layers go to a cache
# in the same job folder, not the Apptainer cache under ~.
# Partition: cmobic_short, the node family where the head jobs and
# earlier image builds downloaded from quay.io without error. The first
# try on cpushort (isca049, 2026-12-13) failed after 1 second with
# "conveyor failed to get: error writing layer: unexpected EOF".
SCRATCH=/localscratch/soccin/buildSifImage/$JOB
mkdir -p "$SCRATCH/cache"
export TMPDIR=$SCRATCH
export SINGULARITY_TMPDIR=$SCRATCH
export APPTAINER_TMPDIR=$SCRATCH
export SINGULARITY_CACHEDIR=$SCRATCH/cache
export APPTAINER_CACHEDIR=$SCRATCH/cache

PART=$IMAGE_FILE.part.$JOB

echo "[$(date '+%F %T')] Building $DOCKER_URI"
echo "[$(date '+%F %T')] Node: $(hostname)"
echo "[$(date '+%F %T')] Output: $IMAGE_FILE"
echo "[$(date '+%F %T')] Temp: $SCRATCH"

# A layer download can break off (unexpected EOF). Try up to 3 times;
# layers already downloaded stay in the job cache and are reused.
TRIES=3
for TRY in $(seq 1 $TRIES); do
    echo "[$(date '+%F %T')] Attempt $TRY of $TRIES"
    if apptainer build --mksquashfs-args "-mem 4G" \
        "$PART" "$DOCKER_URI"; then
        break
    fi
    rm -f "$PART"
    if [ "$TRY" -eq "$TRIES" ]; then
        echo "[$(date '+%F %T')] ERROR: build failed $TRIES times" >&2
        exit 1
    fi
    sleep 60
done

mv "$PART" "$IMAGE_FILE"

echo "[$(date '+%F %T')] Done: $IMAGE_FILE"
