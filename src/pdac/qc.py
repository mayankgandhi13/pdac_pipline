"""Quality control for single-cell RNA-seq count matrices.

Cells are removed when they fail fixed floors (too few counts or genes) or are
outliers relative to their own sample, measured in median absolute deviations
(MADs). Doublets are flagged with Scrublet on the cells that pass.
"""

from __future__ import annotations

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.stats import median_abs_deviation


@dataclass
class QCConfig:
    min_counts: int = 500
    min_genes: int = 200
    max_pct_mt: float = 20.0  # hard ceiling on mitochondrial reads (%)
    nmads: float = 5.0  # outlier width for counts, genes, top-gene share
    mt_nmads: float = 3.0  # outlier width for mitochondrial %
    mt_floor: float = 8.0  # a MAD outlier on mito % must also exceed this (%)
    min_cells_per_gene: int = 3
    run_doublets: bool = True
    expected_doublet_rate: float = 0.06
    seed: int = 0


def is_outlier(values: np.ndarray, nmads: float, side: str = "both") -> np.ndarray:
    """Flag values more than ``nmads`` MADs from the median."""
    values = np.asarray(values, dtype=float)
    med = np.median(values)
    mad = median_abs_deviation(values)
    if mad == 0:
        return np.zeros(values.shape, dtype=bool)
    low = values < med - nmads * mad
    high = values > med + nmads * mad
    return {"both": low | high, "low": low, "high": high}[side]


def check_raw_counts(adata: ad.AnnData) -> None:
    """Raise if ``adata.X`` does not look like non-negative integer counts."""
    x = adata.X[: min(adata.n_obs, 500)]
    vals = x.data if sparse.issparse(x) else np.asarray(x).ravel()
    if vals.size and (vals.min() < 0 or not np.allclose(vals, np.round(vals))):
        raise ValueError("expected raw integer counts in .X")


def add_qc_metrics(adata: ad.AnnData) -> None:
    """Add per-cell QC metrics (counts, genes, % mito/ribo/hemoglobin) in place."""
    names = adata.var_names.str.upper()
    adata.var["mt"] = names.str.startswith("MT-")
    adata.var["ribo"] = names.str.startswith(("RPS", "RPL"))
    adata.var["hb"] = names.str.match(r"^HB[AB]\d?$|^HB[DEGMQZ]\d?$")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt", "ribo", "hb"], percent_top=[20], log1p=True, inplace=True
    )


def flag_cells(adata: ad.AnnData, cfg: QCConfig) -> pd.DataFrame:
    """Return one boolean column per failure reason (True = fails)."""
    obs = adata.obs
    flags = pd.DataFrame(index=obs.index)
    flags["low_counts"] = obs["total_counts"] < cfg.min_counts
    flags["low_genes"] = obs["n_genes_by_counts"] < cfg.min_genes
    flags["outlier_counts"] = is_outlier(obs["log1p_total_counts"], cfg.nmads)
    flags["outlier_genes"] = is_outlier(obs["log1p_n_genes_by_counts"], cfg.nmads)
    flags["outlier_top20"] = is_outlier(obs["pct_counts_in_top_20_genes"], cfg.nmads)
    # Above max_pct_mt a cell is always removed. Below it, a high-mito MAD
    # outlier is removed only if it also looks damaged:
    #  - above mt_floor, because in low-mito samples the MAD cutoff can fall to a
    #    few percent and catch healthy cells;
    #  - fewer genes than the sample median, because damaged cells lose RNA. Some
    #    samples hold a healthy high-mito population with more genes than average.
    mt = obs["pct_counts_mt"]
    low_complexity = obs["n_genes_by_counts"] < obs["n_genes_by_counts"].median()
    flags["high_mt"] = (mt > cfg.max_pct_mt) | (
        is_outlier(mt, cfg.mt_nmads, side="high") & (mt > cfg.mt_floor) & low_complexity
    )
    return flags


def qc_sample(adata: ad.AnnData, sample: str, cfg: QCConfig) -> tuple[ad.AnnData, dict]:
    """QC one sample. Returns the filtered cells and a summary row."""
    check_raw_counts(adata)
    adata = adata.copy()
    adata.obs_names_make_unique()
    adata.var_names_make_unique()
    adata.obs["sample"] = sample
    add_qc_metrics(adata)

    flags = flag_cells(adata, cfg)
    fail = flags.any(axis=1)
    adata.obs["qc_pass"] = ~fail.to_numpy()

    summary = {
        "sample": sample,
        "cells_in": adata.n_obs,
        **{f"fail_{k}": int(v) for k, v in flags.sum().items()},
        "median_counts_in": float(adata.obs["total_counts"].median()),
        "median_genes_in": float(adata.obs["n_genes_by_counts"].median()),
        "median_pct_mt_in": float(adata.obs["pct_counts_mt"].median()),
    }

    kept = adata[~fail.to_numpy()].copy()
    kept.obs["doublet_score"] = np.nan
    kept.obs["predicted_doublet"] = False
    if cfg.run_doublets and kept.n_obs >= 100:
        sc.pp.scrublet(
            kept, expected_doublet_rate=cfg.expected_doublet_rate, random_state=cfg.seed
        )
    summary["fail_doublet"] = int(kept.obs["predicted_doublet"].sum())
    kept = kept[~kept.obs["predicted_doublet"].to_numpy()].copy()

    summary.update(
        cells_out=kept.n_obs,
        pct_kept=round(100 * kept.n_obs / max(adata.n_obs, 1), 1),
        median_counts_out=float(kept.obs["total_counts"].median()),
        median_genes_out=float(kept.obs["n_genes_by_counts"].median()),
        median_pct_mt_out=float(kept.obs["pct_counts_mt"].median()),
    )
    return kept, summary


def embed_and_cluster(adata: ad.AnnData, n_hvg: int = 2000, resolution: float = 0.5,
                      seed: int = 0) -> ad.AnnData:
    """Normalise, log-transform, and compute PCA, UMAP and Leiden clusters.

    Raw counts are kept in ``layers['counts']``.
    """
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    batch = "sample" if adata.obs["sample"].nunique() > 1 else None
    sc.pp.highly_variable_genes(
        adata, n_top_genes=n_hvg, flavor="seurat_v3", layer="counts", batch_key=batch
    )
    sc.pp.pca(adata, n_comps=30, mask_var="highly_variable", random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=15, random_state=seed)
    sc.tl.umap(adata, random_state=seed)
    sc.tl.leiden(adata, resolution=resolution, flavor="igraph", n_iterations=2,
                 random_state=seed)
    return adata
