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
pacbio_dir="/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/"
gff_dir = pacbio_dir + "gff/"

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
goshid_to_irods = dict(zip(sample_info["GOSHID"], sample_info["irods_name"]))



##### ----- FUNCTIONS

def pick_canonical(gtf_gene_df, force_tx=None, prefer_biotype=( "transcript_type","transcript_biotype", "gene_biotype", "gene_type")):
    """
    Choose a 'canonical' transcript for this gene.
    Heuristic: prefer protein_coding (if a biotype column exists), then the transcript
    with the largest total exon length. Tie-breaker: more exons, then lexicographically.
 
    NOTE: this only engages the biotype preference if one of `prefer_biotype`
    columns actually exists on gtf_gene_df -- make sure you've extracted e.g.
    "transcript_type" from the GTF attribute string upstream if you want this
    to do anything other than fall through to the length heuristic.
    """
    df = gtf_gene_df.copy()
 
    if force_tx is not None:
        sub = df[df["transcript_id"] == force_tx]
        if not sub.empty:
            return force_tx
        else:
            print(f"[WARN] Requested canonical transcript {force_tx} not found; falling back to heuristic.")
 
    bt_col = None
    for c in prefer_biotype:
        if c in df.columns:
            bt_col = c
            break
    if bt_col is not None and "protein_coding" in set(df[bt_col].astype(str)):
        df = df[df[bt_col].astype(str) == "protein_coding"]
 
    df = df.assign(exon_len=(df["end"].astype(int) - df["start"].astype(int)))
    spans = (df.groupby("transcript_id", as_index=False)
               .agg(total_exon_len=("exon_len", "sum"),
                    n_exons=("exon_len", "size")))
 
    chosen = (spans.sort_values(["total_exon_len", "n_exons", "transcript_id"],
                                ascending=[False, False, True])
                    ["transcript_id"].iloc[0])
    return chosen
 
def overlap_len(a0, a1, b0, b1, tol=0):
    a0e, a1e = a0 - tol, a1 + tol
    b0e, b1e = b0 - tol, b1 + tol
    left = max(a0e, b0e)
    right = min(a1e, b1e)
    return max(0, right - left)
 
def match_pb_to_canonical(pb_blocks, canon_df, tol, min_frac):
    """
    pb_blocks: list of (chrom, start, end, strand) in transcript order.
    canon_df : canonical exon table (DataFrame with exon_number/chrom/start/end/strand).
    Returns list of dict per PacBio exon with the best-matching canonical exon (or None).
    """
    out = []
    for (c, s, e, st) in pb_blocks:
        best = None
        best_score = -1.0
        pb_len = e - s
        for _, row in canon_df.iterrows():
            if (str(row["chrom"]) != str(c)) or (str(row["strand"]) != str(st)):
                continue
            ov = overlap_len(s, e, int(row["start"]), int(row["end"]), tol=tol)
            if ov <= 0:
                continue
            denom = max(1, min(pb_len, int(row["end"]) - int(row["start"])))
            frac = ov / denom
            if frac > best_score:
                best_score = frac
                best = int(row["exon_number"])
        if best is not None and best_score >= min_frac:
            out.append({"pb_exon": (c, s, e, st), "match_exon_number": best, "overlap_frac": best_score})
        else:
            out.append({"pb_exon": (c, s, e, st), "match_exon_number": None, "overlap_frac": best_score})
    return out
 
def build_canonical_exon_table(gene_name_x, gtf_by_gene, CANONICAL_TX=None):
    """
    Do the expensive, patient-independent work ONCE per gene:
    filter the GTF down to this gene, pick the canonical transcript,
    and build its ordered exon table.
 
    `gtf_by_gene` should be a dict {gene_name: sub-dataframe} built once
    via `dict(tuple(gtf.groupby("gene_name")))` -- this avoids re-scanning
    the full genome-wide GTF (potentially >1M rows) on every call, which
    is what `gtf_x[gtf_x["gene_name"] == gene_name_x]` was doing every
    single time inside the old check_gff.
 
    Returns a dict with everything check_gff_fast needs, cached per gene.
    """
    gtf_gene = gtf_by_gene[gene_name_x]
 
    canonical_tx = pick_canonical(gtf_gene, CANONICAL_TX)
 
    canon = gtf_gene[gtf_gene["transcript_id"] == canonical_tx].copy()
    if canon.empty:
        raise ValueError(f"No exons found for the chosen canonical transcript of {gene_name_x}.")
 
    strand_canon = canon["strand"].iloc[0]
 
    if strand_canon == "+":
        canon = canon.sort_values(["start", "end"])
    else:
        canon = canon.sort_values(["start", "end"], ascending=[False, False])
 
    if canon["exon_number"].notna().all():
        exon_numbers = canon["exon_number"].astype(int).tolist()
    else:
        exon_numbers = list(range(1, len(canon) + 1))
 
    canon_exons = pd.DataFrame({
        "exon_number": exon_numbers,
        "chrom": canon["seqname"].tolist(),
        "start": canon["start"].astype(int).tolist(),
        "end": canon["end"].astype(int).tolist(),
        "strand": canon["strand"].tolist(),
    })
 
    return {
        "gene_name": gene_name_x,
        "canonical_tx": canonical_tx,
        "strand_canon": strand_canon,
        "canon_exons": canon_exons,
        "all_canonical_exon_numbers": sorted(set(exon_numbers)),
        "total_canonical_exons": len(set(exon_numbers)),
    }
 
def build_canonical_cache(gene_lst, gtf_x):
    """Call this ONCE, before iterating over patients."""
    gtf_by_gene = dict(tuple(gtf_x.groupby("gene_name")))
    cache = {}
    for gene_name_x in gene_lst:
        if gene_name_x not in gtf_by_gene:
            print(f"[WARN] {gene_name_x} not found in GTF -- skipping.")
            continue
        cache[gene_name_x] = build_canonical_exon_table(gene_name_x, gtf_by_gene)
    return cache
 
def get_gff_mapping(gff_path_x):
 
    # Load (handles gz automatically)
    cols = ["chrom", "source", "feature", "start", "end", "score", "strand", "phase", "attr"]
    gff = pd.read_csv(gff_path_x, sep="\t", comment="#", header=None, names=cols, compression="infer")
    # Keep exons only
    exons = gff[gff["feature"] == "exon"].copy()
    # Parse attributes of the form: gene_id "PB.4"; transcript_id "PB.4.1";
    attr_pat = re.compile(r'(\w+)\s+"([^"]+)"')
 
    def parse_attr(s):
        return {k: v for k, v in attr_pat.findall(s)}
 
    attrs = exons["attr"].apply(parse_attr)
    exons["transcript_id"] = attrs.apply(lambda d: d.get("transcript_id"))
    exons["gene_id"] = attrs.apply(lambda d: d.get("gene_id"))
    # Ensure integer coordinates
    exons["start"] = exons["start"].astype(int)
    exons["end"] = exons["end"].astype(int)
 
    # Order exons in transcript (5'->3') order respecting strand
    def sort_tx_order(df):
        # df is one transcript's exon table
        if df.iloc[0]["strand"] == "+":
            return df.sort_values(["start", "end"])
        else:
            # negative strand: higher genomic coords come first in transcript order
            return df.sort_values(["start", "end"], ascending=[False, False])
 
    exons_tx_order = (
        exons
        .groupby("transcript_id", group_keys=False)
        .apply(sort_tx_order)
    )
 
    # Build mapping: PB.X.Y -> list of (chrom, start, end, strand)
    pb_to_exons = (
        exons_tx_order
        .groupby("transcript_id")
        .apply(lambda d: list(zip(d["chrom"], d["start"], d["end"], d["strand"])))
        .to_dict()
    )
 
    return pb_to_exons

def get_gff_mapping_new(gff_path_x):
    cols = ["chrom", "source", "feature", "start", "end", "score", "strand", "phase", "attr"]
 
    # usecols: skip parsing source/score/phase entirely, they're never used
    gff = pd.read_csv(
        gff_path_x, sep="\t", comment="#", header=None, names=cols,
        usecols=["chrom", "feature", "start", "end", "strand", "attr"],
        compression="infer",
    )
 
    exons = gff[gff["feature"] == "exon"].copy()
 
    # Vectorized extraction of just the two fields actually used, instead
    # of building a full dict of every attribute key per row (parse_attr's
    # regex.findall + dict comprehension per row is far more work than
    # needed when only transcript_id is used downstream).
    exons["transcript_id"] = exons["attr"].str.extract(r'transcript_id\s+"([^"]+)"')
 
    exons["start"] = exons["start"].astype(int)
    exons["end"] = exons["end"].astype(int)
 
    # Single vectorized sort key that encodes 5'->3' transcript order for
    # BOTH strands at once, instead of a per-group groupby().apply() sort:
    # for '+' strand, ascending (start, end) is already 5'->3';
    # for '-' strand, negate so ascending sort gives descending genomic order.
    is_minus = exons["strand"] == "-"
    exons["sort1"] = np.where(is_minus, -exons["start"], exons["start"])
    exons["sort2"] = np.where(is_minus, -exons["end"], exons["end"])
 
    # One global sort: primarily groups each transcript's rows together,
    # secondarily puts them in the right 5'->3' order within that group.
    exons_sorted = exons.sort_values(["transcript_id", "sort1", "sort2"])
 
    # groupby(...).agg(list) is a specialized, optimized groupby pathway --
    # much faster than groupby(...).apply(lambda d: list(zip(...))), which
    # forces a fresh sub-DataFrame construction per group.
    grouped = exons_sorted.groupby("transcript_id", sort=False)
    chrom_lists = grouped["chrom"].agg(list)
    start_lists = grouped["start"].agg(list)
    end_lists = grouped["end"].agg(list)
    strand_lists = grouped["strand"].agg(list)
 
    pb_to_exons = {
        tx: list(zip(chrom_lists[tx], start_lists[tx], end_lists[tx], strand_lists[tx]))
        for tx in chrom_lists.index
    }
 
    return pb_to_exons
    
def check_gff_fast(gene_isoform_lst, gff_mapping_x, gene_name_x, canonical_cache, MIN_FRAC=0.2, TOL=5):
    """
    Takes a precomputed canonical_cache
    (built once via build_canonical_cache) instead of re-filtering the
    GTF and re-picking the canonical transcript on every call. This is
    the only part of the pipeline that needs to run per (patient, gene).
    """
    info = canonical_cache[gene_name_x]
    canon_exons = info["canon_exons"]
    canonical_tx = info["canonical_tx"]
    strand_canon = info["strand_canon"]
    all_canonical_exon_numbers = info["all_canonical_exon_numbers"]
    total_canonical_exons = info["total_canonical_exons"]
 
    output_lst = []
    for iso_id in gene_isoform_lst:
        pb_blocks = gff_mapping_x[iso_id]
        matches = match_pb_to_canonical(pb_blocks, canon_exons, tol=TOL, min_frac=MIN_FRAC)
 
        matched_numbers = sorted(set(
            m["match_exon_number"] for m in matches if m["match_exon_number"] is not None
        ))
 
        if matched_numbers:
            min_called, max_called = matched_numbers[0], matched_numbers[-1]
            missing = sorted(set(all_canonical_exon_numbers) - set(matched_numbers))
            internal_skipped = [m for m in missing if min_called < m < max_called]
            missing_5prime = [m for m in missing if m < min_called]
            missing_3prime = [m for m in missing if m > max_called]
        else:
            missing, internal_skipped, missing_5prime, missing_3prime = [], [], [], []
 
        summary = {
            "gene_id": gene_name_x,
            "isoform": iso_id,
            "canonical_tx": canonical_tx,
            "strand": strand_canon,
            "exons_called": matched_numbers,
            "exons_string": ",".join(map(str, matched_numbers)) if matched_numbers else "(none)",
            "unmatched_pb_blocks": sum(1 for m in matches if m["match_exon_number"] is None),
            "total_canonical_exons": total_canonical_exons,
            "missing_exons": missing,
            "internal_skipped_exons": internal_skipped,
            "missing_5prime_exons": missing_5prime,
            "missing_3prime_exons": missing_3prime,
            "looks_like_truncation_only": (len(internal_skipped) == 0 and len(missing) > 0),
        }
        output_lst.append(summary)
 
    return pd.DataFrame(output_lst)
 




##### ----- Load isoforms
isoform_df = pd.read_csv(pacbio_dir+"output/cancer_isoforms.csv")


##### ----- Load GTF & get canonical exons

## -- Load GTF
gtf_path  = "/lustre/scratch125/cellgen/behjati/project_folders/GOS_leuk/pac_bio/gencode.v39.annotation.sorted.gtf.gz"
gtf_cols = ["seqname","source","feature","start","end","score","strand","frame","attribute"]
gtf = pd.read_csv(gtf_path, sep="\t", comment="#", header=None, names=gtf_cols, compression="infer",
                  dtype={"seqname":str, "feature":str, "start":int, "end":int, "strand":str})
gtf = gtf[gtf["feature"] == "exon"].copy()

def _parse_attr(s):
    d = {}
    for part in str(s).split(";"):
        part = part.strip()
        if not part or " " not in part:
            continue
        k, v = part.split(" ", 1)
        d[k] = v.strip().strip('"')
    return d

attr_df = gtf["attribute"].apply(_parse_attr).apply(pd.Series)
gtf["gene_name"]     = attr_df.get("gene_name", attr_df.get("gene_id"))
gtf["transcript_id"] = attr_df.get("transcript_id")
gtf["exon_number"]   = pd.to_numeric(attr_df.get("exon_number"), errors="coerce")

for col in ["gene_type", "transcript_type", "gene_biotype", "transcript_biotype"]:
    gtf[col] = attr_df[col] if col in attr_df.columns else None

## -- Get canonical exons
unique_genes = sorted(set(isoform_df["Gene"]))
canonical_cache = build_canonical_cache(unique_genes, gtf)



##### ----- Iterate over samples & match exons -> isoforms

## -- Convetr to dict
def load_isoform_dict(isoform_df):
    """{ Sample_ID: { Gene: [isoform_id, ...] } } built from isoform_df."""
    isoform_dict = defaultdict(dict)
    for _, row in isoform_df.iterrows():
        iso_ids = [i.strip() for i in str(row["isoform_ids"]).split(",") if i.strip()]
        isoform_dict[row["Sample_ID"]][row["Gene"]] = iso_ids
    return isoform_dict
 
isoform_dict = load_isoform_dict(isoform_df)


## -- iterate

big_output = []
 
for i_patient in sorted(set(isoform_df["Sample_ID"])):
 
    print("Checking isoforms for: " + str(i_patient))
 
    file_name_x = goshid_to_irods[i_patient]
    gff_path = gff_dir + file_name_x + ".pigeon_filtered.sorted.gff.gz"
 
    gff_mapping_1 = get_gff_mapping(gff_path)
 
    genes_for_patient = list(isoform_dict[i_patient].keys())
 
    out_lst = []
    for i_gene in genes_for_patient:
        if i_gene not in canonical_cache:
            continue  # already warned about in build_canonical_cache
 
        gene_isoform_ids = isoform_dict[i_patient][i_gene]
 
        out = check_gff_fast(gene_isoform_ids, gff_mapping_1, i_gene, canonical_cache,
                              MIN_FRAC=0.2, TOL=5)
        out_lst.append(out)
 
    all_isoform_for_patient = pd.concat(out_lst)
    all_isoform_for_patient["SampleID"] = i_patient
    big_output.append(all_isoform_for_patient)

    
all_isoforms_checked = pd.concat(big_output, ignore_index=True)


all_isoforms_checked.to_csv(pacbio_dir+"output/cancer_isoforms_with_exons.csv", index=False)

