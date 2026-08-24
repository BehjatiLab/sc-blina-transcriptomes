#!/usr/bin/env python3

import argparse
import os
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
import patsy
from pyfaidx import Fasta
from scipy.optimize import minimize
from scipy.special import gammaln, betaln, expit, digamma
from scipy.stats import chi2


# #### ----- Setup

def comma_list(x):
    if x is None or x == "":
        return None
    return [i.strip() for i in x.split(",") if i.strip()]

parser = argparse.ArgumentParser()
parser.add_argument("--data-dir", required=True)
parser.add_argument("--meth-matrix", required=True)
parser.add_argument("--total-matrix", required=True)
parser.add_argument("--out-path", required=True)
parser.add_argument("--ref-fasta-path", required=True)
parser.add_argument("--metadata-path", required=True)
parser.add_argument("--sample-column", default="emseq_PD")
parser.add_argument("--outcome-column", required=True)
parser.add_argument("--outcome-levels", default=None, help="Comma-separated order of outcome levels, e.g. 0,1")
parser.add_argument("--batch-column", default=None, help="Optional covariate/batch column, e.g. genetic_category")
parser.add_argument("--batch-levels", default=None, help="Optional comma-separated order/filter of batch levels")
parser.add_argument("--filter-column", action="append", default=[])
parser.add_argument("--filter-values", action="append", default=[])
parser.add_argument("--filter-contains-column", default=None)
parser.add_argument("--filter-contains", default=None)
parser.add_argument("--min-reads", type=int, default=10)
parser.add_argument("--min-fraction-samples", type=float, default=0.70)

## -- Region-level (DMR) aggregation options
parser.add_argument(
    "--regions-bed", default=None,
    help=(
        "Optional path to a BED file with columns chrom,start,end,name,annot_type "
        "(0-based, half-open). If supplied, dyad-level counts are aggregated into "
        "regions and DMRs are called at the region level instead of per-CpG."
    ),
)
parser.add_argument(
    "--region-types", default="RefSeq_TSS",
    help=(
        "Comma-separated list of annot_type values (bed column 5) to aggregate on, "
        "e.g. 'RefSeq_TSS' for promoters, or 'RefSeq_TSS,cCRE_PLS' to test both "
        "promoter definitions. Only used if --regions-bed is supplied."
    ),
)
parser.add_argument(
    "--min-cpgs-per-region", type=int, default=3,
    help="Minimum number of contributing CpG dyads required to test a region.",
)
args = parser.parse_args()

## ---- Paths ----
data_dir = args.data_dir
out_path = args.out_path
ref_fasta_path = args.ref_fasta_path
metadata_path = args.metadata_path
meth_matrix = args.meth_matrix
total_matrix = args.total_matrix
sample_column = args.sample_column
outcome_column = args.outcome_column
batch_column = args.batch_column if args.batch_column else None
outcome_levels = comma_list(args.outcome_levels)
batch_levels = comma_list(args.batch_levels)

regions_bed_path = args.regions_bed
region_types = comma_list(args.region_types)
min_cpgs_per_region = args.min_cpgs_per_region
run_region_mode = regions_bed_path is not None

sample_sheet = pd.read_csv(metadata_path)

if len(args.filter_column) != len(args.filter_values):
    raise ValueError("--filter-column and --filter-values must be supplied in pairs")

for col, vals in zip(args.filter_column, args.filter_values):
    sample_sheet = sample_sheet[sample_sheet[col].isin(comma_list(vals))]

if args.filter_contains_column and args.filter_contains:
    sample_sheet = sample_sheet[
        sample_sheet[args.filter_contains_column].astype(str).str.contains(args.filter_contains, na=False)
    ]

if outcome_levels is not None:
    sample_sheet = sample_sheet[sample_sheet[outcome_column].astype(str).isin(outcome_levels)]
    sample_sheet["outcome"] = pd.Categorical(sample_sheet[outcome_column].astype(str), categories=outcome_levels)
else:
    sample_sheet["outcome"] = pd.Categorical(sample_sheet[outcome_column].astype(str))

if batch_column is not None:
    if batch_levels is not None:
        sample_sheet = sample_sheet[sample_sheet[batch_column].astype(str).isin(batch_levels)]
        sample_sheet[batch_column] = pd.Categorical(sample_sheet[batch_column].astype(str), categories=batch_levels)
    else:
        sample_sheet[batch_column] = pd.Categorical(sample_sheet[batch_column].astype(str))

sample_subset = sample_sheet[sample_column].tolist()
sample_sheet = sample_sheet.set_index(sample_column).loc[sample_subset].reset_index()

##### ----- Load data
## -- check all samples here
schema = pl.scan_parquet(os.path.join(data_dir, meth_matrix)).collect_schema()
available = set(schema.names())
sample_subset = [s for s in sample_subset if s in available]
sample_sheet = sample_sheet.set_index(sample_column).loc[sample_subset].reset_index()
cols = ["cpg_id"] + sample_subset
samples = sample_subset

## -- Further filtering
min_reads = args.min_reads
min_fraction_samples = args.min_fraction_samples ## << -- should equal at least smallest subgroup
min_n_samples = int(np.ceil(min_fraction_samples * len(sample_subset)))

print("Min reads: "+str(min_reads))
print("Min n samples: "+str(min_n_samples))

## -- load data
meth_mat = (
    pl.scan_parquet(os.path.join(data_dir, meth_matrix))
    .select(cols)
    .collect(engine="streaming")
)

total_mat = (
    pl.scan_parquet(os.path.join(data_dir, total_matrix))
    .select(cols)
    .collect(engine="streaming")
)

assert meth_mat.columns[0] == "cpg_id"
assert total_mat.columns[0] == "cpg_id"
assert meth_mat["cpg_id"].to_list() == total_mat["cpg_id"].to_list()


print("## -- Data loaded...", flush=True)


## -- Design matrix
if batch_column is None:
    full_formula = "1 + C(outcome)"
    reduced_formula = "1"
else:
    full_formula = f"1 + C(outcome) + C({batch_column})"
    reduced_formula = f"1 + C({batch_column})"

X_full_df = patsy.dmatrix(full_formula, sample_sheet, return_type="dataframe")
X_reduced_df = patsy.dmatrix(reduced_formula, sample_sheet, return_type="dataframe")

X_full = np.asarray(X_full_df, dtype=float)
X_reduced = np.asarray(X_reduced_df, dtype=float)

full_coef_names = X_full_df.columns.to_list()
reduced_coef_names = X_reduced_df.columns.to_list()

outcome_coefs = [c for c in full_coef_names if c.startswith("C(outcome)")]
print("Testing:", outcome_coefs, flush=True)


##### ----- Dyad merging
ref = Fasta(ref_fasta_path, as_raw=False, sequence_always_upper=True)

def parse_cpg_id_df(df: pl.DataFrame) -> pl.DataFrame:
    return (
        df
        .select("cpg_id")
        .with_columns(pl.col("cpg_id").str.split(":").alias("parts"))
        .select([
            pl.col("cpg_id"),
            pl.col("parts").list.get(0).alias("chrom"),
            pl.col("parts").list.get(1).cast(pl.Int64).alias("pos"),
        ])
    )


def get_base(ref, chrom: str, pos_1b: int):
    try:
        seq = ref[chrom]
    except KeyError:
        return None

    if pos_1b < 1 or pos_1b > len(seq):
        return None

    return seq[pos_1b - 1].seq.upper()


def dyad_start_from_reference(ref, chrom: str, pos_1b: int):
    b_prev = get_base(ref, chrom, pos_1b - 1)
    b0 = get_base(ref, chrom, pos_1b)
    b_next = get_base(ref, chrom, pos_1b + 1)

    # Position is C in CG
    if b0 == "C" and b_next == "G":
        return pos_1b

    # Position is G in CG
    if b_prev == "C" and b0 == "G":
        return pos_1b - 1

    return None


def make_dyad_mapping(mat: pl.DataFrame, ref) -> pl.DataFrame:
    coord_df = parse_cpg_id_df(mat).to_pandas()

    coord_df["dyad_start"] = [
        dyad_start_from_reference(ref, chrom, int(pos))
        for chrom, pos in zip(coord_df["chrom"], coord_df["pos"])
    ]

    coord_df = coord_df.dropna(subset=["dyad_start"]).copy()
    coord_df["dyad_start"] = coord_df["dyad_start"].astype(np.int64)

    return pl.from_pandas(
        coord_df[["cpg_id", "chrom", "dyad_start"]]
    )


mapping = make_dyad_mapping(meth_mat, ref)

print(f"## -- Dyad mapping complete: {mapping.height} raw rows validated as CpG dyads...", flush=True)

# #### ----- Region assignment helpers (only used in region/DMR mode) -----

def load_regions_bed(path, keep_types):
    """
    Read a BED file (chrom, start, end, name, annot_type; 0-based half-open)
    and keep only rows whose annot_type is in keep_types.
    """
    regions = pd.read_csv(
        path, sep="\t", header=None,
        names=["chrom", "start", "end", "region_id", "annot_type"],
        dtype={"chrom": str, "start": np.int64, "end": np.int64,
               "region_id": str, "annot_type": str},
    )
    regions = regions[regions["annot_type"].isin(keep_types)].reset_index(drop=True)
    if regions["region_id"].duplicated().any():
        raise ValueError("region_id (bed column 4) must be unique across kept annot_types.")
    return regions


def build_region_lookup(regions_sub):
    """
    Per-chromosome sorted interval lookup for ONE annot_type at a time.
    Assumes intervals of a single annot_type do not overlap each other
    (true for RefSeq_TSS / cCRE_PLS / CpG_island / CpG_shore / cCRE_CTCF_only
    in this annotation set -- checked ahead of time). Falls back to a slower
    per-point linear scan for any chromosome where that assumption is violated.
    """
    lookup = {}
    for chrom, g in regions_sub.groupby("chrom"):
        g = g.sort_values("start")
        starts_1b = g["start"].to_numpy() + 1  # bed 0-based start -> 1-based inclusive start
        ends_1b = g["end"].to_numpy()          # bed half-open end == 1-based inclusive end
        ids = g["region_id"].to_numpy()

        sorted_ok = True
        if len(starts_1b) > 1 and np.any(starts_1b[1:] < ends_1b[:-1]):
            sorted_ok = False
            warnings.warn(
                f"Overlapping {g['annot_type'].iloc[0]} regions on {chrom}; "
                "using slower per-point lookup for this chromosome."
            )

        lookup[chrom] = {"starts": starts_1b, "ends": ends_1b, "ids": ids, "sorted_ok": sorted_ok}
    return lookup


def assign_regions(chrom_arr, pos_arr, lookup):
    """Map each (chrom, 1-based pos) to a containing region_id, or None."""
    out = np.full(len(chrom_arr), None, dtype=object)
    chrom_arr = np.asarray(chrom_arr)
    pos_arr = np.asarray(pos_arr)

    for chrom in np.unique(chrom_arr):
        if chrom not in lookup:
            continue
        mask = chrom_arr == chrom
        pts = pos_arr[mask]
        info = lookup[chrom]
        starts, ends, ids = info["starts"], info["ends"], info["ids"]

        if info["sorted_ok"]:
            idx = np.searchsorted(starts, pts, side="right") - 1
            valid = idx >= 0
            contained = np.zeros(len(pts), dtype=bool)
            contained[valid] = pts[valid] <= ends[idx[valid]]
            chrom_out = np.full(len(pts), None, dtype=object)
            chrom_out[contained] = ids[idx[contained]]
        else:
            chrom_out = np.full(len(pts), None, dtype=object)
            for i, p in enumerate(pts):
                hit = np.where((starts <= p) & (p <= ends))[0]
                if len(hit):
                    chrom_out[i] = ids[hit[0]]

        out[mask] = chrom_out

    return out


if run_region_mode:
    print(f"## -- Region mode: aggregating raw CpG rows onto {region_types} from {regions_bed_path}", flush=True)

    regions_df = load_regions_bed(regions_bed_path, region_types)
    print(f"Loaded {len(regions_df)} candidate regions ({', '.join(region_types)})", flush=True)

    ## -- Assign each *validated CpG dyad coordinate* to a region.
    ## We do this on the small set of unique (chrom, dyad_start) pairs from
    ## `mapping`, NOT on the raw per-strand rows and NOT via an intermediate
    ## genome-wide per-dyad table -- there's no need to materialise a full
    ## dyad-level count table just to immediately re-aggregate it into ~30k
    ## regions. Watson/Crick rows of the same physical CpG already share a
    ## dyad_start (via the reference-based mapping above), so joining region_id
    ## back onto `mapping` and then straight onto the raw matrices gives
    ## identical region-level sums to collapse-then-aggregate, in one fewer pass.
    dyad_coords = mapping.unique(subset=["chrom", "dyad_start"]).to_pandas()

    dyad_region_maps = []
    for rtype in region_types:
        regions_sub = regions_df[regions_df["annot_type"] == rtype]
        lookup = build_region_lookup(regions_sub)
        region_id_arr = assign_regions(dyad_coords["chrom"].to_numpy(), dyad_coords["dyad_start"].to_numpy(), lookup)

        matched = dyad_coords.loc[pd.notna(region_id_arr), ["chrom", "dyad_start"]].copy()
        matched["region_id"] = region_id_arr[pd.notna(region_id_arr)]
        dyad_region_maps.append(matched)

    dyad_region_map = pd.concat(dyad_region_maps, ignore_index=True).drop_duplicates()
    dyad_region_map["dyad_key"] = dyad_region_map["chrom"] + ":" + dyad_region_map["dyad_start"].astype(str)

    n_dyads_total = dyad_coords.shape[0]
    n_dyads_mapped = dyad_region_map[["chrom", "dyad_start"]].drop_duplicates().shape[0]
    print(f"CpG dyads mapped to a region: {n_dyads_mapped} / {n_dyads_total}", flush=True)

    ## -- Propagate region_id (+ dyad_key, for counting distinct CpGs) back
    ## onto the RAW per-strand mapping, so it can join directly onto meth_mat/total_mat.
    cpg_to_region = (
        mapping.to_pandas()
        .merge(dyad_region_map[["chrom", "dyad_start", "region_id", "dyad_key"]], on=["chrom", "dyad_start"], how="inner")
        [["cpg_id", "region_id", "dyad_key"]]
    )
    region_map_pl = pl.from_pandas(cpg_to_region)

    def aggregate_to_regions(mat: pl.DataFrame, count_cpgs: bool) -> pl.DataFrame:
        agg_exprs = [pl.col(s).sum().alias(s) for s in samples]
        if count_cpgs:
            agg_exprs.append(pl.col("dyad_key").n_unique().alias("n_cpgs"))
        return (
            mat
            .join(region_map_pl, on="cpg_id", how="inner")
            .group_by("region_id")
            .agg(agg_exprs)
        )

    meth_region = aggregate_to_regions(meth_mat, count_cpgs=True)
    total_region = aggregate_to_regions(total_mat, count_cpgs=False)

    ## -- Coverage filtering at the REGION level (pooled counts, not per-dyad)
    coverage_filter = (
        total_region
        .with_columns(
            pl.sum_horizontal([
                (pl.col(s) >= min_reads).cast(pl.Int8)
                for s in samples
            ]).alias("n_samples_cov")
        )
        .select(["region_id", "n_samples_cov"])
        .filter(pl.col("n_samples_cov") >= min_n_samples)
        .drop("n_samples_cov")
    )

    keep_ids = (
        meth_region
        .filter(pl.col("n_cpgs") >= min_cpgs_per_region)
        .join(coverage_filter, on="region_id", how="inner")
        .select("region_id")
    )

    meth_region_filt = meth_region.join(keep_ids, on="region_id", how="inner").sort("region_id")
    total_region_filt = total_region.join(keep_ids, on="region_id", how="inner").sort("region_id")

    assert meth_region_filt["region_id"].to_list() == total_region_filt["region_id"].to_list()

    print(f"Regions retained after filtering: {meth_region_filt.height}", flush=True)

    ## -- Diagnostic (not used in the test itself): how heterogeneous is
    ## methylation across the individual CpGs pooled into each region?
    ## Computed from each CpG dyad's own pooled rate across all samples
    ## (i.e. collapsing the sample axis, not the CpG axis). A large spread
    ## here means the "one shared rate per region" approximation is weaker
    ## for that region and results may be less reliable.
    row_sums = (
        meth_mat.select(["cpg_id"] + samples)
        .with_columns(pl.sum_horizontal(samples).alias("row_M"))
        .select(["cpg_id", "row_M"])
        .join(
            total_mat.select(["cpg_id"] + samples)
            .with_columns(pl.sum_horizontal(samples).alias("row_N"))
            .select(["cpg_id", "row_N"]),
            on="cpg_id", how="inner",
        )
    )

    dyad_pooled_beta = (
        row_sums
        .join(region_map_pl.select(["cpg_id", "region_id", "dyad_key"]), on="cpg_id", how="inner")
        .group_by(["region_id", "dyad_key"])
        .agg([pl.col("row_M").sum().alias("dyad_M"), pl.col("row_N").sum().alias("dyad_N")])
        .filter(pl.col("dyad_N") > 0)
        .with_columns((pl.col("dyad_M") / pl.col("dyad_N")).alias("dyad_beta"))
    )

    region_heterogeneity = (
        dyad_pooled_beta
        .group_by("region_id")
        .agg(pl.col("dyad_beta").std().alias("cpg_beta_sd_within_region"))
    )

    M = meth_region_filt.select(samples).to_numpy().astype(np.float64)
    N = total_region_filt.select(samples).to_numpy().astype(np.float64)

    meta = (
        meth_region_filt.select(["region_id", "n_cpgs"]).to_pandas()
        .merge(
            regions_df[["region_id", "chrom", "start", "end", "annot_type"]],
            on="region_id", how="left",
        )
        .merge(region_heterogeneity.to_pandas(), on="region_id", how="left")
    )

    unit_ids = meta["region_id"].to_numpy()
    unit_chroms = meta["chrom"].to_numpy()
    unit_starts = meta["start"].to_numpy()
    unit_ends = meta["end"].to_numpy()
    unit_annot_types = meta["annot_type"].to_numpy()
    unit_n_cpgs = meta["n_cpgs"].to_numpy()
    unit_cpg_beta_sd = meta["cpg_beta_sd_within_region"].to_numpy()

    print("## -- Regions filtered...", flush=True)

    del (meth_region, total_region, meth_region_filt, total_region_filt,
         row_sums, dyad_pooled_beta, mapping, meth_mat, total_mat)

else:
    ##### ----- Original per-dyad path (unchanged) -----

    def collapse_to_dyads(mat: pl.DataFrame, mapping: pl.DataFrame, samples: list[str]) -> pl.DataFrame:
        return (
            mat
            .join(mapping, on="cpg_id", how="inner")
            .group_by(["chrom", "dyad_start"])
            .agg([pl.col(s).sum().alias(s) for s in samples])
            .sort(["chrom", "dyad_start"])
            .with_columns(
                (
                    pl.col("chrom")
                    + pl.lit(":")
                    + pl.col("dyad_start").cast(pl.Utf8)
                ).alias("cpg_id")
            )
            .select(["cpg_id", "chrom", "dyad_start"] + samples)
        )

    meth_dyad = collapse_to_dyads(meth_mat, mapping, samples)
    total_dyad = collapse_to_dyads(total_mat, mapping, samples)

    assert meth_dyad["cpg_id"].to_list() == total_dyad["cpg_id"].to_list()

    print(f"Dyad-level methylated rows: {meth_dyad.height}",  flush=True)
    print(f"Dyad-level total rows:      {total_dyad.height}", flush=True)
    print("## -- Dyads merged...", flush=True)

    coverage_filter = (
        total_dyad
        .with_columns(
            pl.sum_horizontal([
                (pl.col(s) >= min_reads).cast(pl.Int8)
                for s in samples
            ]).alias("n_samples_cov")
        )
        .select(["cpg_id", "n_samples_cov"])
        .filter(pl.col("n_samples_cov") >= min_n_samples)
        .drop("n_samples_cov")
    )

    meth_dyad_filt = meth_dyad.join(coverage_filter, on="cpg_id", how="inner")
    total_dyad_filt = total_dyad.join(coverage_filter, on="cpg_id", how="inner")

    assert meth_dyad_filt["cpg_id"].to_list() == total_dyad_filt["cpg_id"].to_list()

    print(f"Dyads retained after filtering: {meth_dyad_filt.height}")

    M = meth_dyad_filt.select(samples).to_numpy().astype(np.float64)
    N = total_dyad_filt.select(samples).to_numpy().astype(np.float64)

    unit_ids = meth_dyad_filt["cpg_id"].to_numpy()
    unit_chroms = meth_dyad_filt["chrom"].to_numpy()
    unit_starts = meth_dyad_filt["dyad_start"].to_numpy()
    unit_ends = meth_dyad_filt["dyad_start"].to_numpy()
    unit_annot_types = np.full(M.shape[0], None, dtype=object)
    unit_n_cpgs = np.full(M.shape[0], np.nan)
    unit_cpg_beta_sd = np.full(M.shape[0], np.nan)

    print("## -- CpGs filtered...", flush=True)

    del meth_dyad_filt, meth_dyad, total_dyad, total_dyad_filt, mapping, meth_mat, total_mat

# #### ----- Estimate dispersions

def estimate_raw_rho(M, N, min_cov=8):
    """
    Estimate raw overdispersion (rho) per row of M/N.
    Generic over the unit being tested: works identically whether each row
    is a single CpG dyad or an aggregated region (promoter, etc.) -- it only
    ever looks at per-sample methylation fractions across columns.
    """

    valid = N >= min_cov
    n_covered = valid.sum(axis=1)

    Mv = np.where(valid, M, 0.0)
    Nv = np.where(valid, N, 0.0)

    sum_M = Mv.sum(axis=1)
    sum_N = Nv.sum(axis=1)

    mean_beta = np.full(M.shape[0], np.nan)
    mean_cov = np.full(M.shape[0], np.nan)
    rho_raw = np.full(M.shape[0], np.nan)

    usable = (n_covered >= 3) & (sum_N > 0)

    p_hat = np.zeros(M.shape[0], dtype=float)
    p_hat[usable] = sum_M[usable] / sum_N[usable]
    p_hat = np.clip(p_hat, 1e-6, 1 - 1e-6)

    mean_beta[usable] = p_hat[usable]
    mean_cov[usable] = sum_N[usable] / n_covered[usable]

    # x = methylated / total only for valid observations
    x = np.full_like(M, np.nan, dtype=float)
    np.divide(M, N, out=x, where=valid & (N > 0))

    # sample variance across valid samples, ddof=1
    x_mean = np.nanmean(x, axis=1)
    ss = np.nansum((x - x_mean[:, None]) ** 2, axis=1)
    var_x = ss / np.maximum(n_covered - 1, 1)

    nbar = mean_cov

    rho = (
        ((var_x * nbar) / (p_hat * (1 - p_hat)) - 1.0)
        / np.maximum(nbar - 1.0, 1.0)
    )

    rho_raw[usable] = np.clip(rho[usable], 1e-8, 0.95)

    return rho_raw, mean_beta, mean_cov, n_covered

rho_raw, mean_beta, mean_cov, n_covered = estimate_raw_rho(M, N, min_cov=min_reads)

print("## -- Dispersions estimated..", flush=True)

# #### ----- Empirical bayes shrinkage 

def shrink_rho_empirical_bayes(
    rho_raw,
    mean_beta,
    n_covered,
    n_bins=40,
    prior_strength=10.0,
):
    """
    Empirical-Bayes-style shrinkage of raw rho estimates.

    1. Bin CpGs by mean methylation.
    2. Estimate trended logit(rho) per bin.
    3. Interpolate trend for each CpG.
    4. Shrink raw logit(rho) toward trend.

    prior_strength controls how strongly raw rho is pulled to trend.
    Larger = stronger shrinkage.
    """
    valid = (
        np.isfinite(rho_raw)
        & np.isfinite(mean_beta)
        & (rho_raw > 0)
        & (rho_raw < 1)
    )

    rho_out = np.full_like(rho_raw, np.nan, dtype=float)
    trend_out = np.full_like(rho_raw, np.nan, dtype=float)

    if valid.sum() < 100:
        global_rho = np.nanmedian(rho_raw)
        rho_out[:] = global_rho
        trend_out[:] = global_rho
        return rho_out, trend_out

    x = mean_beta[valid]
    y = np.log(rho_raw[valid] / (1 - rho_raw[valid]))

    # Bin by mean methylation
    bins = pd.qcut(x, q=min(n_bins, valid.sum()), duplicates="drop")

    trend_df = (
        pd.DataFrame({"mean_beta": x, "logit_rho": y, "bin": bins})
        .groupby("bin", observed=True)
        .agg(
            bin_mean_beta=("mean_beta", "median"),
            bin_logit_rho=("logit_rho", "median"),
        )
        .sort_values("bin_mean_beta")
    )

    trend_x = trend_df["bin_mean_beta"].to_numpy()
    trend_y = trend_df["bin_logit_rho"].to_numpy()

    # Interpolate trend to all CpGs
    global_logit_rho = np.nanmedian(y)

    trend_valid = np.interp(
        mean_beta[valid],
        trend_x,
        trend_y,
        left=trend_y[0],
        right=trend_y[-1],
    )

    raw_valid = y

    # More covered samples = trust raw estimate slightly more
    raw_weight = np.maximum(n_covered[valid] - 2, 1).astype(float)

    shrunk_logit = (
        raw_weight * raw_valid
        + prior_strength * trend_valid
    ) / (
        raw_weight
        + prior_strength
    )

    rho_shrunk_valid = 1 / (1 + np.exp(-shrunk_logit))
    rho_trend_valid = 1 / (1 + np.exp(-trend_valid))

    rho_out[valid] = np.clip(rho_shrunk_valid, 1e-8, 0.95)
    trend_out[valid] = np.clip(rho_trend_valid, 1e-8, 0.95)

    # Fill invalid rho values with global trend
    global_rho = 1 / (1 + np.exp(-global_logit_rho))

    rho_out[~valid] = global_rho
    trend_out[~valid] = global_rho

    return rho_out, trend_out


def estimate_prior_strength_for_rho(
    rho_raw,
    rho_trend,
    n_covered,
    min_prior_strength=1.0,
    max_prior_strength=100.0,
):
    """
    Estimate EB prior strength for dispersion shrinkage.

    Intuition:
      - If raw rho values are tightly clustered around the trend,
        use stronger shrinkage.
      - If raw rho values are highly variable around the trend,
        use weaker shrinkage.

    Returns a scalar prior_strength usable in:

        shrunk = (raw_weight * raw + prior_strength * trend)
                 / (raw_weight + prior_strength)

    This is an empirical, edgeR-like approximation, not a full posterior.
    """

    valid = (
        np.isfinite(rho_raw)
        & np.isfinite(rho_trend)
        & (rho_raw > 0)
        & (rho_raw < 1)
        & (rho_trend > 0)
        & (rho_trend < 1)
        & np.isfinite(n_covered)
        & (n_covered > 2)
    )

    if valid.sum() < 100:
        return min_prior_strength

    logit_raw = np.log(rho_raw[valid] / (1.0 - rho_raw[valid]))
    logit_trend = np.log(rho_trend[valid] / (1.0 - rho_trend[valid]))

    residual = logit_raw - logit_trend

    # Robust residual variance around the trend
    mad = np.median(np.abs(residual - np.median(residual)))
    residual_sd = 1.4826 * mad
    residual_var = residual_sd ** 2

    # Approximate sampling variance of raw logit-rho estimates.
    # More covered samples -> more stable raw rho.
    # This is deliberately conservative.
    sampling_var = np.median(1.0 / np.maximum(n_covered[valid] - 2, 1))

    # Between-CpG excess variance around the trend.
    excess_var = max(residual_var - sampling_var, 1e-8)

    # Prior strength: if excess variance is small, shrink strongly.
    prior_strength = sampling_var / excess_var

    prior_strength = float(
        np.clip(
            prior_strength,
            min_prior_strength,
            max_prior_strength
        )
    )

    return prior_strength




## -- Get starting point
_, rho_trend_initial = shrink_rho_empirical_bayes(
    rho_raw=rho_raw,
    mean_beta=mean_beta,
    n_covered=n_covered,
    n_bins= min(40, max(10, M.shape[0] // 5000)),
    prior_strength=10, 
)

## -- Estimating appropriate weight
prior_strength_hat = estimate_prior_strength_for_rho(
    rho_raw=rho_raw,
    rho_trend=rho_trend_initial,
    n_covered=n_covered,
)

print("Estimated prior strength:", prior_strength_hat)

## -- Get dispersion estimates
rho_shrunk, rho_trend = shrink_rho_empirical_bayes(
    rho_raw=rho_raw,
    mean_beta=mean_beta,
    n_covered=n_covered,
    n_bins=min(40, max(10, M.shape[0] // 5000)),
    prior_strength=prior_strength_hat,
)

print("## -- Dispersion shrinkage complete..", flush=True)




# #### ----- Fit regression functions

def bb_loglik_and_grad_beta(beta, k, n, X, rho):

    eta = X @ beta
    mu = expit(eta)

    rho = np.clip(rho, 1e-8, 0.95)
    s = (1.0 - rho) / rho

    mu = np.clip(mu, 1e-8, 1 - 1e-8)

    a = mu * s
    b = (1.0 - mu) * s

    ll_vec = (
        gammaln(n + 1)
        - gammaln(k + 1)
        - gammaln(n - k + 1)
        + betaln(k + a, n - k + b)
        - betaln(a, b)
    )

    ll = np.sum(ll_vec)

    # derivatives wrt alpha and beta of Beta distribution
    dlda = (
        digamma(k + a)
        - digamma(n + s)
        - digamma(a)
        + digamma(s)
    )

    dldb = (
        digamma(n - k + b)
        - digamma(n + s)
        - digamma(b)
        + digamma(s)
    )

    # a = mu*s, b = (1-mu)*s
    # d ll / d eta
    dmu_deta = mu * (1.0 - mu)
    dldeta = s * (dlda - dldb) * dmu_deta

    grad = X.T @ dldeta

    return ll, grad


def neg_loglik_and_grad(beta, k, n, X, rho):
    ll, grad = bb_loglik_and_grad_beta(beta, k, n, X, rho)
    return -ll, -grad


def fit_bb_regression_mle_fast(k, n, X, rho, beta0=None, min_cov=1, maxiter=80):
    valid = np.isfinite(k) & np.isfinite(n) & (n >= min_cov)

    k = k[valid].astype(float)
    n = n[valid].astype(float)
    X = X[valid, :]

    if len(k) <= X.shape[1]:
        return None

    if beta0 is None:
        p0 = np.clip(k.sum() / n.sum(), 1e-5, 1 - 1e-5)
        beta0 = np.zeros(X.shape[1])
        beta0[0] = np.log(p0 / (1.0 - p0))

    opt = minimize(
        fun=lambda b: neg_loglik_and_grad(b, k, n, X, rho),
        x0=beta0,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": maxiter, "ftol": 1e-6, "gtol": 1e-4},
    )

    try:
        hess_inv = opt.hess_inv.todense()
        se = np.sqrt(np.diag(hess_inv))
    except Exception:
        se = np.full(len(opt.x), np.nan)

    return {
        "beta_hat": opt.x,
        "se": se,
        "loglik": -opt.fun,
        "success": opt.success,
        "message": str(opt.message),
    }


##### ----- Hypothesis testing
def fit_lrt_one_cpg_fast(k, n, X_full, X_reduced, rho):
    fit_reduced = fit_bb_regression_mle_fast(
        k=k,
        n=n,
        X=X_reduced,
        rho=rho,
    )

    if fit_reduced is None:
        return None

    beta0_full = np.zeros(X_full.shape[1])

    for r_idx, f_idx in reduced_to_full:
        beta0_full[f_idx] = fit_reduced["beta_hat"][r_idx]

    fit_full = fit_bb_regression_mle_fast(
        k=k,
        n=n,
        X=X_full,
        rho=rho,
        beta0=beta0_full,
    )

    if fit_full is None:
        return None

    lrt = 2.0 * (fit_full["loglik"] - fit_reduced["loglik"])
    lrt = max(lrt, 0.0)

    df = X_full.shape[1] - X_reduced.shape[1]
    p_lrt = chi2.sf(lrt, df=df)

    return fit_full, fit_reduced, lrt, df, p_lrt

## -- FDR correction
def benjamini_hochberg(pvals):
    pvals = np.asarray(pvals, dtype=float)
    qvals = np.full_like(pvals, np.nan)

    valid = np.isfinite(pvals)
    p = pvals[valid]

    order = np.argsort(p)
    ranked = p[order]

    m = len(ranked)
    q = ranked * m / (np.arange(m) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)

    out = np.empty_like(q)
    out[order] = q

    qvals[valid] = out

    return qvals

full_lookup = {name: i for i, name in enumerate(full_coef_names)}

reduced_to_full = [
    (i, full_lookup[name])
    for i, name in enumerate(reduced_coef_names)
    if name in full_lookup
]




# ### ----- Iterate over CpGs: parallelised within one farm job

from joblib import Parallel, delayed
import multiprocessing
import time

def safe_coef_name(name):
    return (
        name.replace("C(", "")
            .replace(")", "")
            .replace("[T.", "_")
            .replace("]", "")
            .replace(":", "_")
            .replace(" ", "_")
    )

coef_names_safe = [safe_coef_name(x) for x in full_coef_names]

# identify tested outcome coefficients
outcome_coefs = [c for c in full_coef_names if c.startswith("C(outcome)")]
outcome_idx = full_coef_names.index(outcome_coefs[0]) if len(outcome_coefs) == 1 else None

print("Testing outcome coefficients:", outcome_coefs, flush=True)

full_lookup = {name: i for i, name in enumerate(full_coef_names)}

reduced_to_full = [
    (i, full_lookup[name])
    for i, name in enumerate(reduced_coef_names)
    if name in full_lookup
]

def predict_delta(beta_hat):
    if outcome_idx is None:
        return np.nan, np.nan, np.nan

    X_ref = X_full.copy()
    X_alt = X_full.copy()

    X_ref[:, outcome_idx] = 0
    X_alt[:, outcome_idx] = 1

    pred_ref = expit(X_ref @ beta_hat).mean()
    pred_alt = expit(X_alt @ beta_hat).mean()

    return pred_ref, pred_alt, pred_alt - pred_ref


def fit_one_cpg(i):
    out = fit_lrt_one_cpg_fast(
        k=M[i, :],
        n=N[i, :],
        X_full=X_full,
        X_reduced=X_reduced,
        rho=rho_shrunk[i],
    )

    coef_values = np.full(len(full_coef_names), np.nan)

    if out is None:
        return (
            i,
            np.nan,
            np.nan,
            np.nan,
            False,
            False,
            np.nan,
            np.nan,
            np.nan,
            coef_values,
        )

    fit_full, fit_reduced, lrt_i, df_i, p_i = out

    coef_values[:] = fit_full["beta_hat"]

    pred_ref, pred_alt, delta_alt_minus_ref = predict_delta(
        fit_full["beta_hat"]
    )

    return (
        i,
        lrt_i,
        df_i,
        p_i,
        fit_full["success"],
        fit_reduced["success"],
        pred_ref,
        pred_alt,
        delta_alt_minus_ref,
        coef_values,
    )


n_cpgs = M.shape[0]
n_coef = len(full_coef_names)

N_JOBS = int(os.environ.get("LSB_DJOB_NUMPROC", multiprocessing.cpu_count()))
print(f"Using {N_JOBS} workers")

t0 = time.time()

results = Parallel(
    n_jobs=N_JOBS,
    backend="loky",
    batch_size=100,
    verbose=10,
)(
    delayed(fit_one_cpg)(i)
    for i in range(n_cpgs)
)

print(f"Parallel fitting finished in {(time.time() - t0) / 3600:.2f} hours")


# unpack results
lrt = np.full(n_cpgs, np.nan)
df_arr = np.full(n_cpgs, np.nan)
p_lrt = np.full(n_cpgs, np.nan)

success_full = np.zeros(n_cpgs, dtype=bool)
success_reduced = np.zeros(n_cpgs, dtype=bool)

pred_ref = np.full(n_cpgs, np.nan)
pred_alt = np.full(n_cpgs, np.nan)
delta_beta_alt_minus_ref = np.full(n_cpgs, np.nan)

coef_mat = np.full((n_cpgs, n_coef), np.nan)

for (
    i,
    lrt_i,
    df_i,
    p_i,
    sf,
    sr,
    pg,
    pb,
    delta,
    coef_values,
) in results:
    lrt[i] = lrt_i
    df_arr[i] = df_i
    p_lrt[i] = p_i
    success_full[i] = sf
    success_reduced[i] = sr
    pred_ref[i] = pg
    pred_alt[i] = pb
    delta_beta_alt_minus_ref[i] = delta
    coef_mat[i, :] = coef_values


### --- Save output
if run_region_mode:
    res_dict = {
        "region_id": unit_ids,
        "chrom": unit_chroms,
        "start": unit_starts.astype(int),
        "end": unit_ends.astype(int),
        "annot_type": unit_annot_types,
        "n_cpgs": unit_n_cpgs.astype(int),
        "cpg_beta_sd_within_region": unit_cpg_beta_sd,
    }
else:
    res_dict = {
        "cpg_id": unit_ids,
        "chrom": unit_chroms,
        "dyad_start": unit_starts.astype(int),
    }

res_dict.update({
    "mean_beta": mean_beta,
    "mean_cov": mean_cov,
    "n_covered": n_covered.astype(int),
    "rho_raw": rho_raw,
    "rho_trend": rho_trend,
    "rho_shrunk": rho_shrunk,
    "lrt": lrt,
    "df": df_arr,
    "p_lrt": p_lrt,
    "success_full": success_full,
    "success_reduced": success_reduced,
    "pred_beta_ref": pred_ref,
    "pred_beta_alt": pred_alt,
    "delta_beta_alt_minus_ref": delta_beta_alt_minus_ref,
})

for j, name in enumerate(coef_names_safe):
    res_dict[f"coef_{name}"] = coef_mat[:, j]

res = pd.DataFrame(res_dict)

res["q_lrt"] = benjamini_hochberg(res["p_lrt"].values)

res = res.sort_values(
    ["q_lrt", "p_lrt"],
    ascending=[True, True]
).reset_index(drop=True)

pl.from_pandas(res).write_parquet(out_path)

print("## -- Done!")
