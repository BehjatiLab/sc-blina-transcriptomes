import pandas as pd
import numpy as np
import gzip
import io
from collections import defaultdict, Counter
import sys

import shutil
import tempfile
from pathlib import Path
from scipy.io import mmread
from scipy.sparse import csr_matrix
import scanpy as sc
import anndata as ad
import re


##### ----- Directories
min_cells=100
max_norm_cells=10
pacbio_dir="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/"


##### ----- Load metadata
sample_info = pd.read_csv(pacbio_dir+"/sample_info/leuk_pacbio_all_linkey.csv")
sample_info = sample_info[~sample_info["irods_name"].isna()]
sample_info = sample_info[~sample_info["numb_cells"].isin(["1", "56"])]
sample_info["GOSHID"] = sample_info["GOSHID"].str.replace("??", "", regex=False)

counts = sample_info.groupby("GOSHID").cumcount() + 1
dup_mask = sample_info["GOSHID"].duplicated(keep=False)
sample_info.loc[dup_mask, "GOSHID"] = (sample_info.loc[dup_mask, "GOSHID"]+ "_"+ counts[dup_mask].astype(str))

#to_drop = ["L110_Relapse2D0", "L047_RelapseD0", "L104_D0"]
#sample_info = sample_info[~sample_info["GOSHID"].isin(to_drop)]

file_names = sample_info["irods_name"].tolist()
sample_name_dict = dict(zip(sample_info["irods_name"].tolist(), sample_info["GOSHID"].tolist()))
cellgenID_dict = dict(zip(sample_info["irods_name"].tolist(), sample_info["sample_id"].tolist()))
gex_dict = dict(zip(sample_info["irods_name"].tolist(), sample_info["GEX_CellGenID"].tolist()))

##### ----- Load cell annotations
annot_df = pd.read_csv("/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/sc_metadata/annotations/annot_2025clean_allcells_18.9.25.csv", sep=",")
annot_dict = dict(zip(annot_df["CellID"].tolist(), annot_df["annot_2025clean"]))
annot_df["GEX_CellGenID"] = [i.split("::")[0] for i in annot_df["CellID"]]
annot_df["Barcode"] = [i.split("::")[1].replace("-1","") for i in annot_df["CellID"]]

##### ----- Cancer gene annots
blina_genes = pd.read_csv("/nfs/users/nfs_h/hw12/GOSH/long_read/blina_genes.txt", sep="\t", header=None)[0].tolist()

gene_annot_df = pd.read_csv("/nfs/users/nfs_h/hw12/GOSH/long_read/Summary_gene_roles.csv", sep=",")
gene_annot_df["cancer_gene"] = (
    gene_annot_df[
        ["COSMIC_census_present", "AH_leuk_present",
         "TT_wilms_present", "PT_whitelist_present"]
    ].eq(1).any(axis=1)
    .map({True: "yes", False: "no"})
)

cancer_genes = gene_annot_df[(gene_annot_df["cancer_gene"].isin(["yes"])) & (~gene_annot_df["Summary_roles_permissive"].isin(["fusion"]))]["Gene"].tolist()
cancer_genes = cancer_genes+["HLA-A", "CD19", "CD81"]

gene_lst = list(set(cancer_genes+blina_genes))

##### ----- Load full adata
adata = ad.read_h5ad("/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/isoform_adatas/merged_adata_raw.h5ad")
adata.obs["CellID"] = adata.obs["CellGenID"].astype(str)+"::"+adata.obs["Barcode"].astype(str)


##### ----- ITERATE OVER SAMPLES AND GET CANCER SPECIFIC ISOFORMS
def get_cancer_specific_isoforms(class_df_x, gene_x,  adata_B_sub_x, adata_notB_sub_x, min_cell_numbs_x=100, max_normal_thresh=2):
    
    ## -- Also report total B-ALL reads for this gene
    isoforms_y = [i+":"+gene_x for i in class_df_x["isoform"].tolist()]+class_df_x["associated_transcript"].tolist()
    isoforms_y = [i for i in isoforms_y if i != "novel"]
    adata_gene = adata_B_sub_x[:,adata_B_sub_x.var_names.isin(isoforms_y)]
    var_sums = np.asarray(adata_gene.X.sum(axis=0)).ravel()
    total_B_reads = var_sums.sum()
    
    ## -- Get isoforms for gene
    cell_numbs_x = [len(i.split(",")) for i in class_df_x["cell_barcodes"]]
    vec_x = [True if i>min_cell_numbs_x else False for i in cell_numbs_x]
    class_df_x = class_df_x.loc[vec_x,]
    PD_IDs_x = class_df_x["isoform"].tolist()
    isoforms_x = [i+":"+gene_x for i in PD_IDs_x]+class_df_x["associated_transcript"].tolist()
    isoforms_x = [i for i in isoforms_x if i != "novel"]
    
    ## -- get non-B-ALL reads
    adata_gene_not = adata_notB_sub_x[:,adata_notB_sub_x.var_names.isin(isoforms_x)]
    var_sums = np.asarray(adata_gene_not.X.sum(axis=0)).ravel()
    df_sum_y = pd.DataFrame({
        "var_name": adata_gene_not.var_names,
        "total_sum": var_sums
    })
    df_sum_y = df_sum_y[df_sum_y["total_sum"]>=max_normal_thresh]
    
    ## -- get B-ALL reads
    adata_gene = adata_B_sub_x[:,adata_B_sub_x.var_names.isin(isoforms_x)]
    var_sums = np.asarray(adata_gene.X.sum(axis=0)).ravel()
    df_sum = pd.DataFrame({
        "var_name": adata_gene.var_names,
        "total_sum": var_sums
    })
    df_sum = df_sum[df_sum["total_sum"]>0]
    
    return df_sum[~df_sum["var_name"].isin(df_sum_y["var_name"])], total_B_reads, PD_IDs_x


##### ----- Iterate over samples
per_gene_info = []
    
for file_x in sample_info["irods_name"].tolist():
    
    ## -- Get IDs
    sample_id_x=sample_name_dict[file_x]
    cellgenid_x = cellgenID_dict[file_x]
    gex_id = gex_dict[file_x]
    print("Getting isoforms for "+sample_id_x+"...")
    
    ## -- Annot pacbio cells
    annot_df_x = annot_df[annot_df["GEX_CellGenID"].isin([gex_id])]
    annot_df_x["Cell_ID_pacbio"] = cellgenid_x +"::"+annot_df_x["Barcode"]+"-1"

    adata_sub = adata[adata.obs["CellGenID"].isin([cellgenid_x])]
    annot_dict_x = dict(zip(annot_df_x["Cell_ID_pacbio"].tolist(), annot_df_x["annot_2025clean"]))
    adata_sub.obs["celltype"] = [annot_dict_x[i] if i in annot_dict_x.keys() else "NA" for i in adata_sub.obs["CellID"].tolist()]

    ## -- Get cancer & non-cancer cells
    adata_B_sub_x = adata_sub[adata_sub.obs["celltype"].isin(["B-ALL"])]
    adata_notB_sub_x = adata_sub[~adata_sub.obs["celltype"].isin(["B-ALL"])]
    print(str(adata_B_sub_x.shape[0])+" B-ALL cells...")

    ## -- Get cancer gene isoforms & exon numbers
    class_path_x= "/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/pigeon_classification/"+file_x+".pigeon_filtered.classification.txt" 
    class_df = pd.read_csv(class_path_x, sep="\t")

    ###### ----- Iterate over genes -> get isoforms

    for j in gene_lst:
        class_df_sub_x = class_df[(class_df["associated_gene"].isin([j]))]
        isoform_df, total_B_reads_x, pb_id_x = get_cancer_specific_isoforms(class_df_sub_x, j, adata_B_sub_x, adata_notB_sub_x, 
                                                                            min_cell_numbs_x=min_cells, max_normal_thresh=max_norm_cells)
        
        if not isoform_df.empty:

            gene_reads_x = isoform_df["total_sum"].sum()
            numb_common_isoforms_x = isoform_df.shape[0]
            isoform_lst_x = isoform_df["var_name"].tolist()
            x_tmp = class_df_sub_x[(class_df_sub_x["associated_transcript"].isin(isoform_lst_x))&(class_df_sub_x["isoform"].isin(pb_id_x))]
            y_tmp = class_df_sub_x[class_df_sub_x["isoform"].isin([i.split(":")[0] for i in isoform_lst_x])]

            per_gene_info.append({"Sample_ID":sample_id_x,
                                "Gene":j,
                                "Numb_common_isoforms":numb_common_isoforms_x, 
                                "Exons":", ".join([str(i) for i in x_tmp["exons"].tolist()+y_tmp["exons"].tolist()]), 
                                "B_reads_isoforms":gene_reads_x,
                                "Total_B_reads":total_B_reads_x,
                                "isoform_ids":", ".join(x_tmp["isoform"].tolist()+y_tmp["isoform"].tolist())})
            
            
            
pd.DataFrame(per_gene_info).to_csv(pacbio_dir+"output/cancer_isoforms.csv", index=False)
