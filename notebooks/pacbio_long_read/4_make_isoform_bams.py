
import pandas as pd
import pysam
 
pacbio_dir = "/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/"
in_bam_dir = pacbio_dir + "bams/scisoseq/"
out_bam_dir = pacbio_dir + "bams/cance_gene_isoform_bams/"
cell_type = "B-ALL"  # matches how these isoforms were called as cancer-specific

## -- get annot
annot_df = pd.read_csv(
        "/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/sc_metadata/annotations/annot_2025clean_allcells_18.9.25.csv",
        sep=",",
    )
annot_df = annot_df[annot_df["annot_2025clean"].isin([cell_type])]
annot_df["GEX_CellGenID"] = [i.split("::")[0] for i in annot_df["CellID"]]
annot_df["Barcode"] = [i.split("::")[1].replace("-1", "") for i in annot_df["CellID"]]
 
def load_sample_info():
    sample_info = pd.read_csv(pacbio_dir + "/sample_info/leuk_pacbio_all_linkey.csv")
    sample_info = sample_info[~sample_info["irods_name"].isna()]
    sample_info = sample_info[~sample_info["numb_cells"].isin(["1", "56"])]
 
    sample_info["GOSHID"] = sample_info["GOSHID"].str.replace(" ", "", regex=False)
    sample_info["GOSHID"] = sample_info["GOSHID"].str.replace("??", "", regex=False)
    sample_info["GOSHID"] = sample_info["GOSHID"].str.replace("*", "", regex=False)
 
    counts = sample_info.groupby("GOSHID").cumcount() + 1
    dup_mask = sample_info["GOSHID"].duplicated(keep=False)
    sample_info.loc[dup_mask, "GOSHID"] = (
        sample_info.loc[dup_mask, "GOSHID"] + "_" + counts[dup_mask].astype(str)
    )
    return sample_info
 
def get_molecule_to_isoform_map(file_x, isoform_ids_of_interest):

    path = pacbio_dir + "collapse_group/" + file_x + ".scisoseq.mapped_transcripts.collapse.group.txt"
    df = pd.read_csv(path, sep="\t", header=None, names=["isoform_id", "molecule_list"])
    df = df[df["isoform_id"].isin(isoform_ids_of_interest)]
    df = df.assign(molecule=df["molecule_list"].str.split(",")).explode("molecule").drop(columns=["molecule_list"])
 
    return dict(zip(df["molecule"], df["isoform_id"]))
 
def subset_bam_by_molecule_to_isoform(in_bam, out_bam, molecule_to_isoform, cancer_cells_x):

    bam_in = pysam.AlignmentFile(in_bam, "rb")
    bam_out = pysam.AlignmentFile(out_bam, "wb", template=bam_in)
 
    n_total = 0
    n_kept = 0
 
    for read in bam_in.fetch(until_eof=True):
        n_total += 1
        isoform_id = molecule_to_isoform.get(read.query_name)
        if isoform_id is None:
            continue
        if not read.has_tag("CB") or read.get_tag("CB") not in cancer_cells_x:
            continue
 
        read.set_tag("ZI", isoform_id, value_type="Z")
        bam_out.write(read)
        n_kept += 1
 
    bam_in.close()
    bam_out.close()
 
    pysam.index(out_bam)
 
    print(f"Total reads scanned: {n_total}")
    print(f"Reads written: {n_kept}")
    print(f"Output BAM: {out_bam}")
    print(f"Index: {out_bam}.bai")
 
 
def extract_reads_for_sample(goshid):
 
    if goshid not in goshid_to_irods:
        print(f"[WARN] No irods_name mapping for {goshid} -- skipping.")
        return
 
    file_x = goshid_to_irods[goshid]
    gex_id_x = gex_dict[file_x]
 
    isoform_ids_of_interest = set(
        all_isoforms_checked[all_isoforms_checked["SampleID"] == goshid]["isoform"].tolist()
    )
    if not isoform_ids_of_interest:
        print(f"No cancer-gene isoforms listed for {goshid} -- skipping.")
        return
 
    ## -- cancer cell barcodes (same source/logic as 1a_make_CD19_bams.py)
 
    cells_x = set(annot_df[annot_df["GEX_CellGenID"].isin([gex_id_x])]["Barcode"].tolist())
    if len(cells_x) == 0:
        print(f"Skipping {goshid}: no {cell_type} cells annotated.")
        return
 
    molecule_to_isoform = get_molecule_to_isoform_map(file_x, isoform_ids_of_interest)
    print(f"{goshid}: {len(isoform_ids_of_interest)} isoforms -> {len(molecule_to_isoform)} candidate molecules")
 
    in_bam = in_bam_dir + file_x + ".scisoseq.mapped.bam"
    out_bam = out_bam_dir + goshid.replace("#","") + "_cancer_gene_isoforms.bam"
 
    subset_bam_by_molecule_to_isoform(
        in_bam=in_bam,
        out_bam=out_bam,
        molecule_to_isoform=molecule_to_isoform,
        cancer_cells_x=cells_x,
    )
 
 
if __name__ == "__main__":
    
    ## -- load sample info
    sample_info = load_sample_info()
    sample_name_dict = dict(zip(sample_info["irods_name"], sample_info["GOSHID"]))
    gex_dict = dict(zip(sample_info["irods_name"], sample_info["GEX_CellGenID"]))
    goshid_to_irods = dict(zip(sample_info["GOSHID"], sample_info["irods_name"]))
    
    goshid_to_irods["L092_RelapseD0 (Infant)"] = goshid_to_irods["L092_RelapseD0(Infant)"]
    goshid_to_irods["L098_RelapseD0 (Infant)"] = goshid_to_irods["L098_RelapseD0(Infant)"]
    goshid_to_irods["L108_Relapse4D0 *"] = goshid_to_irods["L108_Relapse4D0"]
    
    ## -- load isoforms
    all_isoforms_checked = pd.read_csv(pacbio_dir + "output/cancer_isoforms_with_exons.csv")
 
    ## -- iterate patients
    for goshid in sorted(set(all_isoforms_checked["SampleID"])):
        print("Extracting cancer gene isoform reads for: " + str(goshid))
        try:
            extract_reads_for_sample(goshid)
        except Exception as e:
            print(f"[ERROR] {goshid} failed: {e}")
            continue