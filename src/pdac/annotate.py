"""Cell-type annotation shared by the scRNA-seq and spatial pipelines.

Cells are scored for marker-gene sets, scores are z-scored across cells, and
each cluster takes the cell type with the highest mean z-score, unless the
signal is weak or two types score almost equally (then "Unassigned").
Also: Harmony integration across samples and a simple mixing metric.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.neighbors import NearestNeighbors

UNASSIGNED = "Unassigned"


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


def detected_marker_sets(adata: ad.AnnData, markers: dict[str, list[str]],
                         cluster: pd.Series, min_frac: float = 0.2,
                         layer: str | None = "counts") -> dict[str, list[str]]:
    """Keep only marker sets that are really expressed somewhere.

    A set is kept when, in at least one cluster, its median marker gene is
    detected (count > 0) in at least ``min_frac`` of cells. This stops a cell
    type that is absent from the data from winning a cluster on noise: z-scoring
    turns a near-zero score into values of the same size as a real one.
    """
    codes = pd.Categorical(cluster.to_numpy())
    onehot = sparse.csr_matrix((np.ones(len(codes)), (codes.codes, np.arange(len(codes)))),
                               shape=(len(codes.categories), len(codes)))
    sizes = np.asarray(onehot.sum(axis=1)).ravel()[:, None]
    out = {}
    for name, genes in markers.items():
        x = adata[:, genes].layers[layer] if layer else adata[:, genes].X
        x = sparse.csr_matrix(x)
        frac = np.asarray((onehot @ (x > 0).astype(np.float32)).todense()) / sizes
        if np.median(frac, axis=1).max() >= min_frac:
            out[name] = genes
    return out


def annotate_clusters(cluster: pd.Series, zscores: pd.DataFrame,
                      min_score: float = 0.25, min_margin: float = 0.1,
                      max_runner_up: float | None = None) -> tuple[pd.Series, pd.DataFrame]:
    """Label each cluster with the cell type whose mean z-score is highest.

    A cluster is "Unassigned" when its best mean z-score is below ``min_score``,
    when the top two cell types are within ``min_margin`` of each other, or
    (if ``max_runner_up`` is set) when the second-best type also reaches
    ``max_runner_up``: both signals present, e.g. tumour and fibroblast
    transcripts in one cell or droplet.
    Returns per-cell labels and the cluster x cell-type mean score table.
    """
    table = zscores.groupby(cluster.to_numpy(), observed=True).mean()
    top2 = np.sort(table.to_numpy(), axis=1)[:, -2:]
    clear = (top2[:, 1] >= min_score) & (top2[:, 1] - top2[:, 0] >= min_margin)
    if max_runner_up is not None:
        clear &= top2[:, 0] < max_runner_up
    best = table.idxmax(axis=1).where(clear, UNASSIGNED)
    labels = cluster.astype(str).map(best.rename(index=str))
    return labels, table


def run_harmony(adata: ad.AnnData, key: str, basis: str = "X_pca",
                out: str = "X_pca_harmony", seed: int = 0, **kwargs) -> None:
    """Harmony-correct ``obsm[basis]`` for the batch column ``obs[key]``.

    Only the embedding is corrected; expression values are left untouched.
    """
    import harmonypy

    ho = harmonypy.run_harmony(np.asarray(adata.obsm[basis], dtype=np.float64),
                               adata.obs[[key]], [key], random_state=seed,
                               verbose=False, **kwargs)
    z = np.asarray(ho.Z_corr)
    # harmonypy has returned both (dims x cells) and (cells x dims) across versions.
    adata.obsm[out] = (z.T if z.shape[0] != adata.n_obs else z).astype(np.float32)


def same_batch_fraction(embedding: np.ndarray, batch: np.ndarray,
                        k: int = 30) -> np.ndarray:
    """For each cell, the fraction of its k nearest neighbours (in ``embedding``,
    excluding itself) that come from the same batch."""
    k = min(k, len(batch) - 1)
    _, nn = NearestNeighbors(n_neighbors=k + 1).fit(embedding).kneighbors(embedding)
    batch = np.asarray(batch)
    return (batch[nn[:, 1:]] == batch[:, None]).mean(axis=1)


def mixing_table(adata: ad.AnnData, types: list[str], type_key: str = "cell_type",
                 batch_key: str = "sample", batch_name: str = "samples",
                 reps: tuple[tuple[str, str], ...] = (("before_harmony", "X_pca"),
                                                      ("after_harmony", "X_pca_harmony")),
                 k: int = 30, max_cells: int | None = None, seed: int = 0) -> pd.DataFrame:
    """Per cell type, the mean same-batch neighbour share in each embedding.

    ``expected_if_fully_mixed`` is the share expected if neighbours were drawn at
    random given the batch sizes (sum of squared batch proportions). Comparing the
    before/after columns against it shows how far integration moved each cell type
    towards full mixing. With ``max_cells`` the neighbour search is run on a uniform
    random subsample of that many cells per type (the mean is only an estimate, and
    the exact nearest-neighbour search scales poorly past ~10^5 cells).
    """
    rng = np.random.default_rng(seed)
    rows = []
    for t in types:
        idx = np.flatnonzero((adata.obs[type_key] == t).to_numpy())
        n = len(idx)
        if max_cells is not None and n > max_cells:
            idx = np.sort(rng.choice(idx, max_cells, replace=False))
        batch = adata.obs[batch_key].to_numpy()[idx]
        share = pd.Series(batch).value_counts(normalize=True)
        row = {"cell_type": t, "cells": int(n), batch_name: int((share > 0).sum()),
               "expected_if_fully_mixed": float((share ** 2).sum())}
        for name, rep in reps:
            row[name] = float(same_batch_fraction(adata.obsm[rep][idx], batch, k=k).mean())
        rows.append(row)
    return pd.DataFrame(rows)


def call_states(a: pd.Series, b: pd.Series, names: tuple[str, str],
                margin: float = 0.5) -> pd.Series:
    """Two-way state call from two scores, each z-scored within the cells given.

    ``names[1]`` when z(b) - z(a) > margin, ``names[0]`` when < -margin, else
    "mixed". Returns the calls; the difference is left to the caller.
    """
    d = state_difference(a, b)
    out = pd.Series("mixed", index=a.index, dtype=object)
    out[d > margin] = names[1]
    out[d < -margin] = names[0]
    return out


def state_difference(a: pd.Series, b: pd.Series) -> pd.Series:
    """z(b) - z(a), each z-scored within the cells given."""
    z = lambda s: (s - s.mean()) / s.std(ddof=0)  # noqa: E731
    return z(b) - z(a)
