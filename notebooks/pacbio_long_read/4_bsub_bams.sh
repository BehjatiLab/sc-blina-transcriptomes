#!/bin/bash
# BSUB -o /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/output_logs/4_make_bams-%J 
# BSUB -e /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/error_logs/4_make_bams-%J 
# BSUB -n 1
# BSUB -M 30000
# BSUB -R 'select[mem>30000] rusage[mem=30000]'
# BSUB -q yesterday

source /software/cellgen/team274/miniconda3/etc/profile.d/conda.sh
conda activate pysam_env

python 4_make_isoform_bams.py

# # # --- Submission command 
# # # bsub -G team274 < ./4_bsub_bams.sh
