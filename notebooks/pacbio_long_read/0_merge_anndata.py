import os
import gzip
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix
import scanpy as sc
import anndata as ad
import tarfile


pacbio_dir="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/sample_info/"
mat_dir ="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/isoform_mat/"
adata_dir = "/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/isoform_adatas/"

## -- load metadata
sample_info = pd.read_csv(pacbio_dir+"leuk_pacbio_all_linkey.csv")
sample_info = sample_info[~sample_info["irods_name"].isna()]

file_names = sample_info["irods_name"].tolist()
sample_name_dict = dict(zip(sample_info["irods_name"].tolist(), sample_info["GOSHID"].tolist()))
cellgenID_dict = dict(zip(sample_info["irods_name"].tolist(), sample_info["sample_id"].tolist()))

## --- Extract per-sample h5ad
def extract_sample(FILE_x):
    
    ## -- Untar seurat info
    archive_path = mat_dir+FILE_x+".scisoseq.seurat_info.tar.gz"
    extract_dir=mat_dir+FILE_x+"/"
    
    ## -- Get dirs
    matrix_p   = extract_dir+"isoforms_seurat/matrix.mtx"
    barcodes_p = extract_dir+"isoforms_seurat/barcodes.tsv"
    features_p = extract_dir+"isoforms_seurat/genes.tsv"
    
    if not all(os.path.isfile(path) for path in (matrix_p, barcodes_p, features_p)):
        os.makedirs(extract_dir, exist_ok=True)
        
        with tarfile.open(archive_path, "r:gz") as tar:
            members = [m for m in tar.getmembers() if "isoforms_seurat/" in m.name]
            tar.extractall(path=extract_dir, members=members)
          
        print("Extracted: "+FILE_x)
    
    ## -- Load data
    X = mmread(str(matrix_p)).tocsr()
    if not isinstance(X, csr_matrix):
        X = csr_matrix(X) 

    # barcodes / cells
    obs_names = pd.read_csv(barcodes_p, sep="\t", header=None, compression="infer")[0].astype(str).tolist()

    # features (support 1-col or 2/3-col formats)
    feat = pd.read_csv(features_p, sep="\t", header=None, compression="infer")
    if feat.shape[1] == 1:
        feat.columns = ["feature_id"]
        feat["feature_name"] = feat["feature_id"]
        feat["feature_type"] = "isoform"
    elif feat.shape[1] >= 2:
        # 10x-style: id, name, [type]
        cols = ["feature_id", "feature_name", "feature_type"][:feat.shape[1]]
        feat = feat.iloc[:, :len(cols)]
        feat.columns = cols
        if "feature_type" not in feat.columns:
            feat["feature_type"] = "isoform"
    else:
        raise ValueError(f"Unexpected features file with shape {feat.shape}")
          
    if X.shape[1] != len(obs_names):
        raise ValueError(f"Barcode count mismatch: matrix has {X.shape[1]} cols, barcodes has {len(obs_names)}")
    if X.shape[0] != feat.shape[0]:
        raise ValueError(f"Feature count mismatch: matrix has {X.shape[0]} rows, features has {feat.shape[0]}")
    print("Loaded matrices... ")
    
    ## -- Make anndata
    adata_isoforms = ad.AnnData(X=X.T)
    adata_isoforms.obs_names = pd.Index(obs_names, name="cell")

    adata_isoforms.var = pd.DataFrame(index=feat["feature_id"].astype(str).values)
    adata_isoforms.var["feature_name"] = feat["feature_name"].astype(str).values
    adata_isoforms.var["feature_type"] = feat["feature_type"].astype(str).values
    adata_isoforms.var_names.name = "isoform_id"

    # Keep path to extracted content for reference (optional)
    adata_isoforms.uns["scisoseq_extracted_dir"] = str(extract_dir)
    adata_isoforms.uns["source_archive"] = str(archive_path)

    # Preview
    print(adata_isoforms)
    print("Top var rows:\n", adata_isoforms.var.head())
    print("Top obs rows:\n", adata_isoforms.obs.head())
    
    print("Saving anndata... ")
    
    ### --- Save
    adata_isoforms.write_h5ad("/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/isoform_adatas/"+FILE_x+".h5ad")
    
#for i in file_names:
#    extract_sample(i)    
    

    
##### ----- Load h5ad

def loadAnnData(file_x):
    
    adata_x = ad.read_h5ad(adata_dir+file_x+".h5ad")

    ## -- Make .obs
    adata_x.obs["SampleID"] = [sample_name_dict[file_x]]*adata_x.n_obs
    adata_x.obs["CellGenID"] = [cellgenID_dict[file_x]]*adata_x.n_obs
    adata_x.obs["Barcode"] = adata_x.obs_names
    adata_x.obs["CellID"] = str(cellgenID_dict[file_x])+"::"+adata_x.obs_names
    adata_x.obs_names = adata_x.obs["CellID"].tolist()
    
    ## -- quick qc
    gene_cell_counts = np.asarray((adata_x.X > 0).sum(axis=0)).ravel()
    cell_gene_counts = np.asarray((adata_x.X > 0).sum(axis=1)).ravel()

    adata_x.var["n_cells_expressed"] = gene_cell_counts
    adata_x.obs["n_genes_expressed"] = cell_gene_counts
    
    ## -- basic filtering
    adata_x = adata_x[:,adata_x.var["n_cells_expressed"]>1]
    
    return adata_x

adat_lst = [loadAnnData(i) for i in [i for i in file_names if i != "merged_adata.h5ad"]]


##### ----- Merge
adata = ad.concat(adat_lst,join="outer", label=None, merge="unique")

##### ----- Calc metrics
gene_cell_counts = np.asarray((adata.X > 0).sum(axis=0)).ravel()
adata.var["n_cells_expressed"] = gene_cell_counts
sc.pp.calculate_qc_metrics(adata, inplace=True)

##### ----- Save
adata.write_h5ad("/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/isoform_adatas/merged_adata_raw.h5ad")
