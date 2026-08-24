#!/bin/bash
# BSUB -J CpG_regression
# BSUB -n 1
# BSUB -M 850000
# BSUB -R "select[mem>850000] rusage[mem=850000]"
# BSUB -o /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/output_logs/CpG_regression.%J.out
# BSUB -e /lustre/scratch125/cellgen/behjati/hw12/bsub_logs/error_logs/CpG_regression.%J.err
# BSUB -q hugemem

set -euo pipefail

# # # --- Setup
# module load python-3.10.13

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

source /software/cellgen/team274/miniconda3/etc/profile.d/conda.sh
conda activate meth_pipe_v2

# # # --- Inputs / outputs / parameters
SCRIPT="4_get_DM.py"

MIN_READS=10
MIN_FRACTION_SAMPLES=0.50

# # # --- Region-level (DMR) aggregation
# Leave REGIONS_BED empty to fall back to the original per-CpG test.
#REGIONS_BED="/lustre/scratch125/cellgen/behjati/project_folders/EMseq_files/GRCh38_annots/GRCh38_annots_clean.bed"
REGIONS_BED=""
#REGION_TYPES="RefSeq_TSS"
#MIN_CPGS_PER_REGION=5

# ######## --- Leuk ------------------------------------------------------
# DATA_DIR="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/em_seq/data/"
# METH_MATRIX="all_meth_count_matrix_filt.parquet"
# TOTAL_MATRIX="all_total_matrix_filt.parquet"
# OUT_PATH="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/em_seq/output/regression_testing.parquet"
# REF_FASTA_PATH="/lustre/scratch125/cellgen/behjati/project_folders/EMseq_files/bwa_ref/Homo_sapiens.GRCh38_full_analysis_set_plus_decoy_hla.fa"
# METADATA_PATH="/nfs/users/nfs_h/hw12/METHYL/0_make_sample_sheet/leuk_meta_all_samples.csv"

# SAMPLE_COLUMN="emseq_PD"
# OUTCOME_COLUMN="ukall_relapse"
# OUTCOME_LEVELS="0,1"

# Leave BATCH_COLUMN empty for outcome-only model.
# BATCH_COLUMN="genetic_category"
# BATCH_LEVELS="ETV6::RUNX1,HEH"

# FILTER_CONTAINS_COLUMN="sample_id"
# FILTER_CONTAINS="UKALLX"

# ######## ---- LEUK --- blina D0 -> DE genes ------------------------------------------------------
DATA_DIR="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/em_seq/data/"
METH_MATRIX="all_meth_count_matrix_filt.parquet"
TOTAL_MATRIX="all_total_matrix_filt.parquet"
REF_FASTA_PATH="/lustre/scratch125/cellgen/behjati/project_folders/EMseq_files/bwa_ref/Homo_sapiens.GRCh38_full_analysis_set_plus_decoy_hla.fa"
METADATA_PATH="/nfs/users/nfs_h/hw12/METHYL/2_signatures/supp_2_expanded_holly_edit_D0.csv"

# # -- output for regions or per-cpg?
OUT_PATH="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/em_seq/output/D0_blin_regression.parquet"
OUT_PATH="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/em_seq/output/D0_blin_promoter_DMR.parquet"

# SAMPLE_COLUMN="emseq_id"
OUTCOME_COLUMN="Blin response"
OUTCOME_LEVELS="Blin_responsive,Blin_bad"

# Leave BATCH_COLUMN empty for outcome-only model.
BATCH_COLUMN=""
BATCH_LEVELS=""

FILTER_CONTAINS_COLUMN="Timepoint"
FILTER_CONTAINS="D0"





cmd=(
     "$CONDA_PREFIX/bin/python" "$SCRIPT"
    --data-dir "$DATA_DIR"
    --meth-matrix "$METH_MATRIX"
    --total-matrix "$TOTAL_MATRIX"
    --out-path "$OUT_PATH"
    --ref-fasta-path "$REF_FASTA_PATH"
    --metadata-path "$METADATA_PATH"
    --sample-column "$SAMPLE_COLUMN"
    --outcome-column "$OUTCOME_COLUMN"
    --outcome-levels "$OUTCOME_LEVELS"
    --filter-contains-column "$FILTER_CONTAINS_COLUMN"
    --filter-contains "$FILTER_CONTAINS"
    --min-reads "$MIN_READS"
    --min-fraction-samples "$MIN_FRACTION_SAMPLES"
)

if [[ -n "$BATCH_COLUMN" ]]; then
    cmd+=(--batch-column "$BATCH_COLUMN")
fi

if [[ -n "$BATCH_LEVELS" ]]; then
    cmd+=(--batch-levels "$BATCH_LEVELS")
fi

if [[ -n "$REGIONS_BED" ]]; then
    cmd+=(
        --regions-bed "$REGIONS_BED"
        --region-types "$REGION_TYPES"
        --min-cpgs-per-region "$MIN_CPGS_PER_REGION"
    )
fi

"${cmd[@]}"

# # # --- Submission command
# # # bsub -G team274 < ./4_bsub_regression.sh
