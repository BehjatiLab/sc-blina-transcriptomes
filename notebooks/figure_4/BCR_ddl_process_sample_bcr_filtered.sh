#!/bin/bash
#BSUB -J processSample[1-64]%25
#BSUB -n 1
#BSUB -M 50000
#BSUB -R "select[mem>50000] rusage[mem=50000]"
#BSUB -q normal

set -xeuo pipefail

# Path to sample‐ID list
SAMPLE_LIST=/bcr_sample_ids.txt
SCRIPT=ddl_process_sample_bcr_filtered.py
IMAGE=sc-dandelion_latest.sif
WORKDIR=/behjati

# Which sample ID to run
MAIN_ID=$(sed -n "${LSB_JOBINDEX}p" "$SAMPLE_LIST")
echo "Processing sample $MAIN_ID"

module load singularity

# cd into the directory containing both your script and data directory
cd BCR_analysis

singularity exec \
  -B "${WORKDIR}:${WORKDIR}" \
  -B "$(pwd):$(pwd)" \
  "$IMAGE" \
  python "$(pwd)/${SCRIPT}" "$MAIN_ID"
