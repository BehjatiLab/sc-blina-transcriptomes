#!/bin/bash
#BSUB -n 1
#BSUB -M 25000
#BSUB -R 'select[mem>25000] rusage[mem=25000]'
#BSUB -q long

# # # --- Set up
VDJ_DIR=/vdj_data/TCR/preprocessing/
SING_DIR=/TCR_analysis

# # # --- Load modules
module load singularity

#change directory
cd $VDJ_DIR

singularity run --home /tmp -B $PWD ${SING_DIR}/sc-dandelion_latest.sif dandelion-preprocess --chain TR --filter_to_high_confidence

# # # --- Submission command
# # # bsub -G team274 < ./TCR_run_sigularity_filtered.sh