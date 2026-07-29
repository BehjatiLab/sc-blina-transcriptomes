#!/bin/bash
# BSUB -o /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/output_logs/3_match_exons-%J 
# BSUB -e /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/error_logs/3_match_exons-%J 
# BSUB -n 1
# BSUB -M 50000
# BSUB -R 'select[mem>50000] rusage[mem=50000]'
# BSUB -q long

source /software/cellgen/team274/miniconda3/etc/profile.d/conda.sh
conda activate scPy_3.10

python 3_match_to_exons.py

# # # --- Submission command 
# # # bsub -G team274 < ./3_bsub_exons.sh
