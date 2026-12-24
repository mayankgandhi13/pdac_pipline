"""Spatial analysis of single-cell-resolution spatial transcriptomics (CosMx).

Steps: load exported counts and cell positions, QC, cluster, annotate clusters
by marker scores, then measure how tumour cells are positioned relative to
stroma and immune cells (neighbourhood enrichment, niches, nearest distances).
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io, sparse
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans

from pdac.qc import is_outlier

# Marker genes per cell type. Only genes on the assay's panel are used; for the
# 1,000-gene CosMx panel see the README for what is missing.
CELL_TYPE_MARKERS: dict[str, list[str]] = {
    "Tumor epithelium": ["KRT19", "KRT8", "KRT18", "KRT7", "EPCAM", "CEACAM6", "AGR2",
                         "S100P", "KRT17", "MMP7", "LCN2"],
    "CAF": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FAP", "PDGFRB", "ACTA2"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "PLVAP", "ENG"],
    # LYZ is left out on purpose: classical PDAC tumour cells express it highly,
    # and with it LYZ-high tumour clusters were mislabelled as myeloid.
    "Myeloid": ["CD68", "CD163", "C1QA", "C1QB", "CD14", "FCGR3A"],
    "T/NK": ["CD3E", "CD3D", "CD2", "CD8A", "NKG7", "GZMA"],
    "B/plasma": ["MS4A1", "CD79A", "CD19", "JCHAIN", "MZB1", "IGHG1"],
    # Acinar and islet genes only; SPINK1 and REG1A are also expressed by PDAC.
    "Normal pancreas": ["PRSS2", "CPB1", "INS", "GCG", "SST"],
}

# Moffitt et al. 2015 PDAC subtype genes that are on the CosMx 1,000-gene panel.
TUMOR_SUBTYPE_MARKERS: dict[str, list[str]] = {
    "classical": ["CEACAM6", "AGR2", "KRT20", "S100P", "LCN2"],
    "basal": ["S100A2", "LY6D", "KRT15", "AREG", "KRT17", "KRT5", "KRT14", "SLC2A1"],
}

TUMOR = "Tumor epithelium"
UNASSIGNED = "Unassigned"


def load_cosmx(export_dir: Path, fov_sections: Path, slide: str) -> ad.AnnData:
    """Load files written by scripts/export_cosmx.R into an AnnData.

    Positions go in ``obsm['spatial']`` in micrometres; each cell gets its tissue
    section from ``fov_sections`` (cells in unmapped FOVs are dropped).
    """
    export_dir = Path(export_dir)
    with gzip.open(export_dir / "counts.mtx.gz") as fh:
        counts = io.mmread(fh)
    genes = (export_dir / "genes.txt").read_text().splitlines()  # names can hold spaces
    obs = pd.read_csv(export_dir / "cells.csv.gz", index_col="cell_id")
    adata = ad.AnnData(
        X=sparse.csr_matrix(counts.T, dtype=np.float32),
        obs=obs,
        var=pd.DataFrame(index=pd.Index(genes, name="gene")),
    )
    fovs = pd.read_csv(fov_sections, sep="\t")
    fovs = fovs[fovs["slide"] == slide]
    adata.obs["section"] = adata.obs["fov"].map(dict(zip(fovs["fov"], fovs["section"])))
    adata = adata[adata.obs["section"].notna()].copy()
    adata.obs["section"] = adata.obs["section"].astype("category")
    adata.obsm["spatial"] = adata.obs[["x_slide_mm", "y_slide_mm"]].to_numpy() * 1000.0
    return adata


@dataclass
class SpatialQCConfig:
    min_counts: int = 20
    min_genes: int = 10
    max_neg_fraction: float = 0.05  # negative-probe counts / all counts
    area_nmads: float = 5.0
    use_instrument_flags: bool = True


def qc_cells(adata: ad.AnnData, cfg: SpatialQCConfig) -> tuple[ad.AnnData, pd.DataFrame]:
    """Drop low-quality cells. Returns kept cells and a per-section summary."""
    obs = adata.obs
    total = obs["nCount_RNA"] + obs["nCount_negprobes"]
    flags = pd.DataFrame(index=obs.index)
    flags["low_counts"] = obs["nCount_RNA"] < cfg.min_counts
    flags["low_genes"] = obs["nFeature_RNA"] < cfg.min_genes
    flags["high_negprobe"] = (obs["nCount_negprobes"] / total.clip(lower=1)) > cfg.max_neg_fraction
    flags["area_outlier"] = is_outlier(np.log1p(obs["Area"]), cfg.area_nmads)
    if cfg.use_instrument_flags:
        cols = [c for c in obs.columns if c.startswith("qcFlags")]
        flags["instrument_flag"] = (obs[cols].astype(str) != "Pass").any(axis=1)
    fail = flags.any(axis=1)
    summary = flags.groupby(obs["section"], observed=True).sum()
    summary.insert(0, "cells_in", obs.groupby("section", observed=True).size())
    summary["cells_out"] = (~fail).groupby(obs["section"], observed=True).sum()
    summary["pct_kept"] = (100 * summary["cells_out"] / summary["cells_in"]).round(1)
    return adata[~fail.to_numpy()].copy(), summary


def preprocess(adata: ad.AnnData, resolution: float = 1.0, seed: int = 0) -> ad.AnnData:
    """Normalise, log-transform, PCA on all panel genes, neighbours, Leiden."""
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=30, random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=15, random_state=seed)
    sc.tl.leiden(adata, resolution=resolution, flavor="igraph", n_iterations=2,
                 random_state=seed)
    return adata


def panel_markers(adata: ad.AnnData, markers: dict[str, list[str]],
                  min_genes: int = 2) -> dict[str, list[str]]:
    """Restrict marker lists to genes present; drop sets with too few genes."""
    present = set(adata.var_names)
    out = {k: [g for g in v if g in present] for k, v in markers.items()}
    return {k: v for k, v in out.items() if len(v) >= min_genes}


def score_cell_types(adata: ad.AnnData, markers: dict[str, list[str]],
                     seed: int = 0) -> pd.DataFrame:
    """Score every cell for every marker set; returns z-scored scores (cells x types)."""
    scores = {}
    for name, genes in markers.items():
        sc.tl.score_genes(adata, genes, score_name="_tmp", random_state=seed)
        scores[name] = adata.obs.pop("_tmp").to_numpy()
    df = pd.DataFrame(scores, index=adata.obs_names)
    return (df - df.mean()) / df.std(ddof=0)


def annotate_clusters(cluster: pd.Series, zscores: pd.DataFrame,
                      min_score: float = 0.25,
                      min_margin: float = 0.1) -> tuple[pd.Series, pd.DataFrame]:
    """Label each cluster with the cell type whose mean z-score is highest.

    A cluster is "Unassigned" when its best mean z-score is below ``min_score``,
    or when the top two cell types are within ``min_margin`` of each other
    (mixed signal, e.g. tumour and fibroblast transcripts in one segmented cell).
    Returns per-cell labels and the cluster x cell-type mean score table.
    """
    table = zscores.groupby(cluster.to_numpy(), observed=True).mean()
    top2 = np.sort(table.to_numpy(), axis=1)[:, -2:]
    clear = (top2[:, 1] >= min_score) & (top2[:, 1] - top2[:, 0] >= min_margin)
    best = table.idxmax(axis=1).where(clear, UNASSIGNED)
    labels = cluster.astype(str).map(best.rename(index=str))
    return labels, table


def neighbor_composition(coords: np.ndarray, labels: np.ndarray, groups: np.ndarray,
                         categories: list[str], k: int = 20) -> np.ndarray:
    """Fraction of each category among each cell's k nearest neighbours.

    Neighbours are found only within the same group (tissue section); the cell
    itself is excluded.
    """
    out = np.zeros((len(labels), len(categories)), dtype=np.float32)
    code = pd.Categorical(labels, categories=categories).codes
    for g in pd.unique(groups):
        idx = np.flatnonzero(groups == g)
        kk = min(k, len(idx) - 1)
        if kk < 1:
            continue
        _, nn = cKDTree(coords[idx]).query(coords[idx], k=kk + 1)
        neigh = code[idx][nn[:, 1:]]
        for j in range(len(categories)):
            out[idx, j] = (neigh == j).mean(axis=1)
    return out


def call_niches(composition: np.ndarray, n_niches: int = 6, seed: int = 0) -> np.ndarray:
    """Cluster neighbourhood compositions into niches (k-means)."""
    km = KMeans(n_clusters=n_niches, n_init=10, random_state=seed)
    return km.fit_predict(composition)


def nearest_distance(src: np.ndarray, dst: np.ndarray) -> np.ndarray:
    """Distance from each point in ``src`` to its nearest point in ``dst``."""
    if len(dst) == 0:
        return np.full(len(src), np.nan)
    return cKDTree(dst).query(src, k=1)[0]


def tumor_distances(adata: ad.AnnData, targets: list[str],
                    label_key: str = "cell_type") -> pd.DataFrame:
    """For each tumour cell, distance (µm) to the nearest cell of each target type,
    computed within its own section."""
    coords = adata.obsm["spatial"]
    labels = adata.obs[label_key].to_numpy()
    sections = adata.obs["section"].to_numpy()
    tumor = np.flatnonzero(labels == TUMOR)
    out = pd.DataFrame(index=adata.obs_names[tumor], columns=targets, dtype=float)
    for s in pd.unique(sections):
        t_idx = tumor[sections[tumor] == s]
        for tgt in targets:
            d_idx = np.flatnonzero((sections == s) & (labels == tgt))
            out.loc[adata.obs_names[t_idx], tgt] = nearest_distance(coords[t_idx],
                                                                    coords[d_idx])
    out.insert(0, "section", sections[tumor])
    return out
