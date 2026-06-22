#!/bin/bash
#BSUB -n 1
#BSUB -M 25000
#BSUB -R 'select[mem>25000] rusage[mem=25000]'
#BSUB -q long

# # # --- Set up

VDJ_DIR=/vdj_data/BCR/preprocessing/
SING_DIR=/BCR_analysis

# # # --- Load modules
module load singularity

#change directory
cd $VDJ_DIR

singularity run -B $PWD ${SING_DIR}/sc-dandelion_latest.sif dandelion-preprocess --filter_to_high_confidence

# # # --- Submission command
# # # bsub -G team274 < ./BCR_run_sigularity_filtered.sh
