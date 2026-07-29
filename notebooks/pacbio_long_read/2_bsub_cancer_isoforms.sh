#!/bin/bash
# BSUB -o /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/output_logs/2_cancer_isoforms-%J 
# BSUB -e /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/error_logs/2_cancer_isoforms-%J 
# BSUB -n 1
# BSUB -M 50000
# BSUB -R 'select[mem>50000] rusage[mem=50000]'
# BSUB -q long

source /software/cellgen/team274/miniconda3/etc/profile.d/conda.sh
conda activate scPy_3.10

python 2_get_cancer_isoforms.py

# # # --- Submission command 
# # # bsub -G team274 < ./2_bsub_cancer_isoforms.sh
