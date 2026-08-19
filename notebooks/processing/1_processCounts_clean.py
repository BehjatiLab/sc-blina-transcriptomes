# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
#
#   LOAD SAMPLE & CALC QC METRICS
#
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #



##### ----- Load packages
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import sys
from os import listdir
from os.path import isfile, join

##### ----- Get directories
disease_str = str(sys.argv[1]) # i.e. "B-ALL;Infant_B-ALL"
matrix_dir = str(sys.argv[2]) # i.e. "/lustre/.../sc_raw_data/feature_matrices_all/"
qc_save_dir = str(sys.argv[3]) # i.e. /lustre/..../sc_pipeline_intermediates/1_qc_data_per_sample/
qc_thresh_path = str(sys.argv[4])# i.e./lustre/.../sc_pipeline_intermediates/2_qc_plot_per_sample/QC_thresholds_pp.csv
meta_data_path = str(sys.argv[5]) # i.e. /lustre/.../sample_metadata/GOS_scSamples_main.csv
data_save_dir = str(sys.argv[6]) # i.e. /lustre/.../sc_processed_data/

print(disease_str)

if len(disease_str.split(";")) >1:
    diseases = disease_str.split(";")
else:
    diseases = [disease_str]

save_str = "_".join(diseases)

# #### ----- LOAD METADATA

## -- Read metadata
meta_dat = pd.read_csv(meta_data_path)
meta_dat["Sample_ID"] = meta_dat["Main_ID"] + "_" + meta_dat["Timepoint"]

## -- For all samples with QC metrics
data_folders = listdir(matrix_dir)
data_folders.remove('.ipynb_checkpoints')

thresholds_df = pd.read_csv(qc_thresh_path, sep=",")

print("## -- Metadata loaded...")


## -- Get all IDs
def getCellGenID(sample_str_x):
    x_str = sample_str_x.split("_")
    return "_".join(x_str[3:(len(x_str)-1)])

cellgenID_lst = [getCellGenID(i) for i in data_folders]
cellGenID_dict = dict(zip(cellgenID_lst, data_folders))

def make_samp_dict(col_x):
    tmp_x = meta_dat[~((meta_dat["Single_Cell_ID_"+str(col_x)].isin(["-", "NA", "Pending"])) | meta_dat["Single_Cell_ID_"+str(col_x)].isna()) ]
    return dict(zip(tmp_x["Single_Cell_ID_"+str(col_x)].tolist(), tmp_x["Sample_ID"].tolist()))

dict_lst = [make_samp_dict(i) for i in range(1, 5)]
sampleID_dict = {k:v for list_item in dict_lst for (k,v) in list_item.items()}


## -- Get CellGenIDs to load
if disease_str == "ALL":
    cellgen_to_load = list(cellGenID_dict.keys())
else:
    cellgen_to_load = meta_dat[meta_dat["Diagnosis"].isin(diseases)][["Single_Cell_ID_1", "Single_Cell_ID_2", "Single_Cell_ID_3", "Single_Cell_ID_4"]].to_numpy().flatten()
    cellgen_to_load = [i for i in cellgen_to_load if (i not in ["-", "Pending"]) & (str(i) != "nan")]

folders_to_load = [cellGenID_dict[i] for i in cellgen_to_load if i in cellGenID_dict.keys()]

print("## -- IDs selected...")

# ### --- TEMPORARY FIX
# folders_to_load=[i for i in folders_to_load if i !="cellranger700_count_49582_ALeuk_RNA15077351_GRCh38-2020-A"]


# #### ----- LOAD DATA

def run_scrublet(adata_x):
    
    scrub = scr.Scrublet(adata_x.X.todense())
    
    try:
        doublet_scores, predicted_doublets = scrub.scrub_doublets()
        adata_x.obs["scrublet"] = ["doublet" if i == True else "singlet" for i in predicted_doublets]
        adata_x.obs["scrublet_score"] = doublet_scores
        return adata_x
    except:
        print("Scrublet failed")
        return adata_x
        
    return adata_x

def loadAnnData(i_folder):
    adata_x = sc.read_10x_mtx(matrix_dir+i_folder+"/filtered_feature_bc_matrix/") 
    cellgen_x = getCellGenID(i_folder)
    sample_x = sampleID_dict[cellgen_x]
    
    ## -- Fix .obs
    adata_x.obs["CellGenID"] = [cellgen_x]*adata_x.n_obs
    adata_x.obs["SampleID"] = [sample_x]*adata_x.n_obs
  #  adata_x.obs_names_make_unique()
    adata_x.obs["Barcode"] = adata_x.obs_names
    adata_x.obs["CellID"] = str(cellgen_x)+"::"+adata_x.obs_names
    adata_x.obs_names = adata_x.obs["CellID"].tolist()
    
    ##### ----- Add scrublet per patient
    #adata_x = run_scrublet(adata_x)
    
    ## -- Filter cells
    print(sample_x)
    qc_data_x = pd.read_csv(qc_save_dir+cellgen_x+".txt", sep="\t", header=0, index_col=False)
    
    gene_thresh = thresholds_df[thresholds_df["Cellgen_ID"]==cellgen_x].iloc[0][["genes_detected"]]
    mito_thresh = float(thresholds_df[thresholds_df["Cellgen_ID"]==cellgen_x].iloc[0][["mito_percent"]])
    to_discard = np.array(qc_data_x["pct_counts_mito"]>mito_thresh) | np.array(qc_data_x["n_genes_by_counts"]<float(gene_thresh))
    cells_to_keep = list(qc_data_x.loc[~to_discard]["CellID"])
    
    print("Before: "+str(adata_x.shape[0])+" cells")
    adata_x = adata_x[adata_x.obs_names.isin(cells_to_keep)]
    print("After: "+str(adata_x.shape[0])+" cells")
    
    return adata_x

## -- Drop missing IDs
folders_to_load = [i for i in folders_to_load if getCellGenID(i) in sampleID_dict.keys()]

## -- Remove duplicates (pooled samples that appear twice in metadata sheet)
folders_to_load = list(set(folders_to_load))

## -- Load all adatas
adat_lst = [loadAnnData(i) for i in folders_to_load]

print("## -- Data loaded...")


##### ----- CONCAT DATA
adata = ad.concat(adat_lst,join="outer", label=None)
print("## -- Data combined...")

# #### ----- FIX POOLED SAMPLES
pooling_info = pd.read_csv("/nfs/team274/project_folders/GOS_leuk/cell_info/all_pooled_cell_assignments.txt", sep="\t")

## -- Add "pooled" column
cellgen_dict = dict(zip(adata.obs["CellID"].tolist(),adata.obs["CellGenID"].tolist()))
sample_dict = dict(zip(adata.obs["CellID"].tolist(),adata.obs["SampleID"].tolist()))
adata.obs["Pooled"] = ["Y" if cellgen_dict[i] in list(set(pooling_info["CellGenID"].tolist()+ ["CG_SB_NB8791865", "CG_SB_NB8791868"] )) else "N" for i in adata.obs["CellID"].tolist()]

## -- Update sample ID
sample_dict.update(
            dict(zip(pooling_info["Cell_ID"].tolist(), pooling_info["Revised_assignment"].tolist())) #
)


adata.obs["SampleID"] = [sample_dict[i] for i in adata.obs["CellID"].tolist()]


## -- Drop unassigned pooled cells
drop_cells = [i for i in adata.obs["CellID"] if str(sample_dict[i]) in ["nan", "discarded","unk_male_R1", "unk_male_R2", "unk_male"]]
adata = adata[~adata.obs["CellID"].isin(drop_cells)]

## -- Drop samples that couldn't be demultiplexed
adata = adata[~adata.obs["CellGenID"].isin(["CG_SB_NB8791865", "CG_SB_NB8791868"])]


print("## -- Fixed pooled cells...")

# #### ----- ADD SAMPLE DATA

def append_col(col_str):
    meta_dat[col_str] = meta_dat[col_str].fillna('NotApplicable').astype(str)
    dict_x = dict(zip(meta_dat["Sample_ID"].tolist(), meta_dat[col_str].tolist()))
    adata.obs[col_str] = [dict_x[str(i).replace("_R2","").replace("_R1","").replace("_R3","").replace("?","")] \
                          if str(i).replace("_R2","").replace("_R1","").replace("_R3","").replace("?","") in dict_x.keys() \
                          else "NA" for i in adata.obs["SampleID"].tolist()]

cols_to_add = ["Tissue", "Blast_%", "Sequencing_run", "Gender", "Genetic_category", "Received_blin?", "Good_driver_bad_outcome", "Blin_sample_cat_comparisons", "Diagnosis", "Outcome_simplified","Induction_response", "Blin_bad_outcome", "Blin_patient_cat", "Induction_chemo", "Outcome_simplified", "Relapse?", "Death?", "Follow_up_days"]
for i in cols_to_add:
    append_col(i)

## -- add patient
adata.obs["PatientID"] = [str(i).split("_")[0] for i in adata.obs["SampleID"]]    

## -- Remove rogue T-ALL/AML samples??
if "B-ALL" in save_str:
    adata = adata[~adata.obs["SampleID"].isin(["L029_Wk14", "L086_Wk14"])]
    adata = adata[~adata.obs["Diagnosis"].isin(["Infant_AML"])]

    
# #### ----- FIX SAMPLE DATA FOR DISCARDED POOLED CELLS

## -- Get cell-to-ID information
discarded_pooled_cells = adata[(adata.obs["Pooled"].isin(["Y"])) & ( (adata.obs["SampleID"].isin(["nan","discarded"])) | adata.obs["SampleID"].isna() )].obs["CellID"].tolist()
cellgenIDs_for_discarded_cells = list(set(adata[adata.obs["CellID"].isin(discarded_pooled_cells)].obs["CellGenID"].tolist()))

xx = adata[adata.obs["CellID"].isin(discarded_pooled_cells)]
cell_to_cellgenID = dict(zip(xx.obs["CellID"], xx.obs["CellGenID"]))

## -- Merge labels for important metadata: sampleID, diagnosis, genetic category
def merge_IDs(dict_x, lst_x):
    
    assert len(lst_x) <= 2
    
    if len(lst_x) == 1:
        dict_x[i_cellgen] = lst_x[0]
    else:
        dict_x[i_cellgen] = lst_x[0] + " | " + lst_x[1]
        
    return dict_x

sample_dict_x = {}
diag_dict_x = {}
cat_dict_x = {}

for i_cellgen in cellgenIDs_for_discarded_cells:
    
    ## -- Get Sample IDs
    sample_lst_x = list(set(adata[adata.obs["CellGenID"].isin([i_cellgen])].obs["SampleID"]))
    sample_lst_x = [i for i in sample_lst_x if (str(i) not in ["nan", "discarded"])]
    sample_dict_x = merge_IDs(sample_dict_x, sample_lst_x)
    
    ## -- Get diagnosis
    d_lst_x = list(set(adata[adata.obs["CellGenID"].isin([i_cellgen])].obs["Diagnosis"]))
    d_lst_x = [i for i in d_lst_x if (str(i) not in ["nan", "NA"])]
    diag_dict_x = merge_IDs(diag_dict_x, d_lst_x)
    
    ## -- Genetic subtype
    cat_lst_x = list(set(adata[adata.obs["CellGenID"].isin([i_cellgen])].obs["Genetic_category"]))
    cat_lst_x = [i for i in cat_lst_x if (str(i) not in ["nan", "NA"])]
    cat_dict_x = merge_IDs(cat_dict_x, cat_lst_x)

## -- Update Sample_ID
sampleID_dict = dict(zip(adata.obs["CellID"], adata.obs["SampleID"]))
discarded_sampleIDs = dict(zip(discarded_pooled_cells, [sample_dict_x[cell_to_cellgenID[i]] for i in discarded_pooled_cells]))
sampleID_dict.update(discarded_sampleIDs)
adata.obs["SampleID_v2"] = [sampleID_dict[i] for i in adata.obs["CellID"]]

## -- Update Diagnosis
diagnosis_dict = dict(zip(adata.obs["CellID"], adata.obs["Diagnosis"]))
discarded_diag = dict(zip(discarded_pooled_cells, [diag_dict_x[cell_to_cellgenID[i]] for i in discarded_pooled_cells]))
diagnosis_dict.update(discarded_diag)
adata.obs["Diagnosis_v2"] = [diagnosis_dict[i] for i in adata.obs["CellID"]]

## -- Update Genetic category
genetic_dict = dict(zip(adata.obs["CellID"], adata.obs["Genetic_category"]))
discarded_genetic = dict(zip(discarded_pooled_cells, [cat_dict_x[cell_to_cellgenID[i]] for i in discarded_pooled_cells]))
genetic_dict.update(discarded_genetic)
adata.obs["Genetic_category_v2"] = [genetic_dict[i] for i in adata.obs["CellID"]]


#### ----- Save
adata.write_h5ad(str(data_save_dir)+"scanpyRawCounts_"+str(save_str)+"_ad.h5ad")
print("## -- Saved raw counts...")


##### ----- PROCESS COUNTS
sc.pp.filter_genes(adata, min_cells=10)
sc.pp.normalize_total(adata, target_sum=1e6)
sc.pp.log1p(adata)
print("## -- Data processed...")


##### ----- ADD CELL CYCLE SCORES
cell_cycle_genes_path = "/lustre/scratch127/recovered/scratch126/lustre/scratch126/casm/team274sb/hw12/data_load/_genesets/cell_cycle_genes.gmt"
cell_cycle_genes = {}
with open(cell_cycle_genes_path) as genesets:
    for line in genesets:
        entries = line.strip().split("\t")
        key = entries[0]
        cell_cycle_genes[key] = entries[2:]

sc.tl.score_genes_cell_cycle(adata, 
                             s_genes=[i for i in cell_cycle_genes["G1"] if i in adata.var_names], 
                             g2m_genes=[i for i in cell_cycle_genes["G2"] if i in adata.var_names])


### --- SAVE
adata.write_h5ad(str(data_save_dir)+"scanpyLogCounts_"+str(save_str)+"_ad.h5ad")

print("## -- Complete!")
