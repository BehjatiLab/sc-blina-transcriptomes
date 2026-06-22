#!/bin/bash
#BSUB -J processSample[1-118]%25
#BSUB -n 1
#BSUB -M 50000
#BSUB -R "select[mem>50000] rusage[mem=50000]"
#BSUB -q normal

set -xeuo pipefail

# Path to sample‐ID list
SAMPLE_LIST=/tcr_sample_ids.txt
SCRIPT=ddl_process_sample_tcr.py
IMAGE=/sc-dandelion_latest.sif
WORKDIR=/behjati

# Which sample ID to run
MAIN_ID=$(sed -n "${LSB_JOBINDEX}p" "$SAMPLE_LIST")
echo "Processing sample $MAIN_ID"

module load cellgen/singularity

# cd into the directory containing both your script and data directory
cd /TCR_analysis

singularity exec \
  -B "${WORKDIR}:${WORKDIR}" \
  -B "$(pwd):$(pwd)" \
  "$IMAGE" \
  python "$(pwd)/${SCRIPT}" "$MAIN_ID"
