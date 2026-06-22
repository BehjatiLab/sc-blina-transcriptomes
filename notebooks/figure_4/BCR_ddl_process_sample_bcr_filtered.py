# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
#
#   DANDELION
#   Processing steps including 
#    1) matching adata and annotations, 
#    2) transfering vdj to adata object
#    3) Filtering and cacluating clones and sizesand plotting the results
#    3) Saving objects and csv files 
#
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

#!/usr/bin/env python3

import os
import sys
import scanpy as sc
import pandas as pd
import dandelion as ddl

# Get MAIN_ID from command line
if len(sys.argv) != 3:
    print("Usage: python ddl_process_sample_bcr_filtered.py <MAIN_ID>")
    sys.exit(1)

main_id = sys.argv[1]
value = sys.argv[2]

# Path to save processed outputs
dandelion_path = "Per_patient_BCR/"
os.chdir(os.path.expanduser(dandelion_path))

skipped_ids = []

def load_and_add_annotation(data_id): 
    file_path = f"{data_id}.h5ad"
    annot_csv_path = f"/{data_id}_newAnnot2025.csv"

    if not os.path.exists(file_path):
        print(f"File not found: {file_path}")
        return None

    adata = sc.read_h5ad(file_path)
    print(f"Loaded: {file_path}")

    if os.path.exists(annot_csv_path):
        annot_df = pd.read_csv(annot_csv_path, index_col=0)
        if 'annot_2025' in annot_df.columns:
            adata.obs['annot_2025'] = annot_df.loc[adata.obs_names, 'annot_2025']
            print("Annotation added.")
        else:
            print("annot_2025 column not found in CSV.")
    else:
        print(f"Annotation CSV not found: {annot_csv_path}")

    return adata

print(f"\nProcessing: {main_id}")
adata = load_and_add_annotation(main_id)
if adata is None:
    skipped_ids.append(main_id)
    sys.exit(1)

try:
    adata.obs.index = adata.obs["CellID"].copy()
    adata.obs.index.name = None
    adata.obs_names = adata.obs_names.str.replace('::', '_', regex=False)
    adata.obs_names = adata.obs_names.str.replace('-1', '', regex=False)

    vdj_path = "vdj_preprocessed_sc_id.h5ddl"
    if not os.path.exists(vdj_path):
        print(f"VDJ file not found: {vdj_path}")
        skipped_ids.append(main_id)
        sys.exit(1)

    vdj = ddl.read_h5ddl(vdj_path)
    print(f"Loaded VDJ: {vdj_path}")
    
    vdj.simplify()
    
    # VDJ processing
    vdj, adata = ddl.pp.check_contigs(vdj, adata, productive_only=False)

    # UMAP plots
    sc.pl.umap(adata, color=["annot_2025", "SampleID", "chain_status"], wspace=0.4)
    sc.pl.umap(
        adata,
        color=["chain_status"],
        groups=["Extra pair", "Orphan VDJ", "Orphan VDJ-exception", "Orphan VJ", "Single pair"],
        save=f"{main_id}_chain_stat.pdf"
    )
    print(adata.obs["chain_status"].value_counts())
    
    # Clone analysis
    ddl.tl.find_clones(vdj, key='junction_aa')

    if not hasattr(vdj, "metadata") or "clone_id" not in vdj.metadata.columns:
        raise KeyError("'clone_id' column not found after running find_clones")

    ddl.tl.clone_size(vdj)
    for max_size in [2, 3, 4, 5]:
        ddl.tl.clone_size(vdj, max_size=max_size)

    ddl.tl.transfer(adata, vdj)

    # UMAP clone plots
    sc.pl.umap(adata, color="clone_id_size", save=f"{main_id}_clone_id_size.pdf")
    sc.pl.umap(adata, color="clone_id_size_max_3", save=f"{main_id}_clone_id_size_max_5.pdf")

    # Save outputs
    adata.write(os.path.join(dandelion_path, f"{main_id}_GEX_ddl_processed_filtered_{value}.h5ad"))

    exclude_cols = [
        'Barcode', 'Cellgen_ID', 'Main_ID', 'Tissue', 'Genetic_category', 'Timepoint', 'Blast_%',
        'Blin_outcome_category', 'WGS_CASM_PD', 'Diagnostic_group', 'Diagnosis', 'Outcome_simplified',
        'Induction_response', 'Received_blin?', 'Blin_bad_outcome', 'When_blin', 'Why_blin', 'Blin_outcome',
        'Blin_CAT', 'Relapse?', '2nd_rel', 'Death?', 'S_score', 'G2M_score', 'phase', 'Pooled',
        'Genetic_category_combined', 'leiden_0.1', 'leiden_0.2'
    ]
    adata.obs.drop(columns=[col for col in exclude_cols if col in adata.obs.columns]).to_csv(
        os.path.join(dandelion_path, f"{main_id}_GEX_ddl_processed_filtered_{value}.csv")
    )

    vdj.write(os.path.join(dandelion_path, f"{main_id}_vdj_ddl_processed_filtered_{value}.h5ddl"))

except (IndexError, KeyError, ValueError, AttributeError) as e:
    print(f"Skipping {main_id} due to processing error: {e}")
    skipped_ids.append(main_id)
    sys.exit(1)

print("\nProcessing complete.")