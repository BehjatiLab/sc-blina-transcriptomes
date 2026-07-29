import pandas as pd
import numpy as np
import os
from collections import defaultdict, Counter
import re
import pysam
import sys

gene_name = sys.argv[1] 
cell_type = sys.argv[2] 


## -- directories
pacbio_dir="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/"
in_bam_dir = "/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/bams/scisoseq/"
out_bam_dir = "/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/bams/CD19_bams/"

## -- load metadata

## -- load metadata
sample_info = pd.read_csv(pacbio_dir+"/sample_info/leuk_pacbio_all_linkey.csv")
sample_info = sample_info[~sample_info["irods_name"].isna()]
sample_info = sample_info[~sample_info["numb_cells"].isin(["1", "56"])]


sample_info["GOSHID"] = sample_info["GOSHID"].str.replace(" ", "", regex=False)
sample_info["GOSHID"] = sample_info["GOSHID"].str.replace("??", "", regex=False)
sample_info["GOSHID"] = sample_info["GOSHID"].str.replace("*", "", regex=False)
sample_info["GOSHID"].str.replace("#", "", regex=False)
sample_info["GOSHID"].str.replace("(Infant)", "_infant", regex=False)
counts = sample_info.groupby("GOSHID").cumcount() + 1
dup_mask = sample_info["GOSHID"].duplicated(keep=False)
sample_info.loc[dup_mask, "GOSHID"] = (sample_info.loc[dup_mask, "GOSHID"]+ "_"+ counts[dup_mask].astype(str))

#to_drop = ["L110_Relapse2D0", "L047_RelapseD0", "L104_D0"]
#sample_info = sample_info[~sample_info["GOSHID"].isin(to_drop)]

file_names = sample_info["irods_name"].tolist()
sample_name_dict = dict(zip(sample_info["irods_name"].tolist(), sample_info["GOSHID"].tolist()))
cellgenID_dict = dict(zip(sample_info["irods_name"].tolist(), sample_info["sample_id"].tolist()))
gex_dict = dict(zip(sample_info["irods_name"].tolist(), sample_info["GEX_CellGenID"].tolist()))

## -- load cell annotations
annot_df = pd.read_csv("/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/sc_metadata/annotations/annot_2025clean_allcells_18.9.25.csv", sep=",")
annot_df = annot_df[annot_df["annot_2025clean"].isin([cell_type])]
annot_df["GEX_CellGenID"] = [i.split("::")[0] for i in annot_df["CellID"]]
annot_df["Barcode"] = [i.split("::")[1].replace("-1","") for i in annot_df["CellID"]]
    
##### ----- FUNCTIONS
def get_molecule_ids(FILE_x):
    
    ## -- Load classification output
    class_path = pacbio_dir+"pigeon_classification/"+FILE_x+".pigeon_filtered.classification.txt"
    class_file = pd.read_csv(class_path, sep="\t")
    class_file = class_file[(class_file["associated_gene"].isin([gene_name]))]
    
    
    ## -- Load transcript mapping
    path = pacbio_dir+"collapse_group/"+FILE_x+".scisoseq.mapped_transcripts.collapse.group.txt"
    df = pd.read_csv(path, sep="\t", header=None, names=["isoform_id", "molecule_list"])
    df = df.assign(molecule=df["molecule_list"].str.split(",")).explode("molecule").drop(columns=["molecule_list"])

    ## -- Get all molecules/reads
    isoform_list = class_file["isoform"].tolist()
    molecule_lst_x = df[df["isoform_id"].isin(isoform_list)]["molecule"].tolist() 
    
    return molecule_lst_x
    
def subset_bam_by_read_names(in_bam, out_bam, read_names, cancer_cells_x,
                            chr_x="chr16", start_x=28929965,end_x=28941342):
    """
    Write a new BAM containing only reads whose query_name is in `read_names`.
    """
    bam_in = pysam.AlignmentFile(in_bam, "rb")
    bam_out = pysam.AlignmentFile(out_bam, "wb", template=bam_in)

    n_total = 0
    n_kept = 0

    for read in bam_in.fetch(chr_x, start_x, end_x):
        n_total += 1
        if read.query_name in read_names:
            if read.get_tag("CB") in cancer_cells_x:
                bam_out.write(read)
                n_kept += 1

    bam_in.close()
    bam_out.close()

    pysam.index(out_bam)

    print(f"Total reads scanned: {n_total}")
    print(f"Reads written: {n_kept}")
    print(f"Output BAM: {out_bam}")
    print(f"Index: {out_bam}.bai")
    
    
    
##### ---- Save bams for non-replicated samples

## just re-do l190 


for file_x in file_names:
    
    ## -- Get IDs
    sample_x = sample_name_dict[file_x]
    cellgen_x = cellgenID_dict[file_x]
    gex_id_x = gex_dict[file_x]
        
    in_bam = in_bam_dir+file_x+".scisoseq.mapped.bam"  
    if cell_type != "B-ALL":
        out_bam = out_bam_dir+sample_x+"_all_CD19_reads_normalCells.bam"
    else:
        out_bam = out_bam_dir+sample_x+"_all_CD19_reads.bam"
      
    ## -- Get reads
    molecule_lst_x = set(get_molecule_ids(file_x))

    ## -- Get cancer cells
    cells_x = annot_df[annot_df["GEX_CellGenID"].isin([gex_id_x])]["Barcode"].tolist()
    cells_x = set(cells_x)
    
    if len(cells_x) == 0:
        print(f"Skipping {sample_x}: no {cell_type} cells annotated.")
        continue

    ## -- Create subset bam
    subset_bam_by_read_names(
        in_bam=in_bam,
        out_bam=out_bam,
        read_names=molecule_lst_x, 
        cancer_cells_x = cells_x
    )