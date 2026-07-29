#!/bin/bash
# BSUB -o /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/output_logs/1_make_bams-%J 
# BSUB -e /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/error_logs/1_make_bams-%J 
# BSUB -n 1
# BSUB -M 50000
# BSUB -R 'select[mem>50000] rusage[mem=50000]'
# BSUB -q yesterday

source /software/cellgen/team274/miniconda3/etc/profile.d/conda.sh
conda activate pysam_env

#"B-ALL" B cells
python 1_make_CD19_bams.py "CD19" "B cells"

# # # --- Submission command 
# # # bsub -G team274 < ./1_bsub_CD19_bams.sh
