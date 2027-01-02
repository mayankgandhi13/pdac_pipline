"""Integrate the QC'd scRNA-seq samples with Harmony and annotate cell types.

Reads data/processed/scrna_qc.h5ad (from run_scrna_qc.py), corrects the PCA
embedding for sample with Harmony, re-clusters, labels each cluster by marker
scores, then scores cell states within each lineage (classical vs basal-like
for epithelial cells, myCAF vs iCAF for fibroblasts). Harmony corrects only the
embedding: marker scores and states use the uncorrected expression.

    python pipelines/run_scrna_annotate.py

Outputs (default results/scrna_annotate/):
    umap_harmony.png          UMAP after Harmony: cell type and cluster, cycling, day
    umap_harmony_by_sample.png  each sample highlighted in its own panel
    cluster_scores.png        mean marker-score z per cluster, with the label given
    marker_dotplot.png        lineage and state marker genes per cell type
    composition_by_sample.png cell-type share per sample
    mixing.png                same-sample neighbour share before vs after Harmony
    epithelial_states.png     classical / mixed / basal-like share per sample
    caf_states.png            myCAF / mixed / iCAF share per sample
    cluster_annotation.csv    cluster scores, label and cell count
    composition_by_sample.csv cells per sample and cell type
    states_by_sample.csv      state counts per sample within each lineage
    mixing.csv                mixing metric per lineage
and data/processed/scrna_annotated.h5ad.
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)  # scanpy API renames

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pdac import plotting as P  # noqa: E402  (also sets the shared figure style)
from pdac.annotate import (  # noqa: E402
    UNASSIGNED, annotate_clusters, call_states, detected_marker_sets, panel_markers, run_harmony,
    same_batch_fraction, score_cell_types, state_difference,
)
from pdac.plotting import GREY, SLOTS  # noqa: E402
from run_scrna_qc import sample_day, umap_by_sample  # noqa: E402

EPI = "Epithelial"
FIB = "Fibroblast/CAF"

# Lineage markers, whole-transcriptome. Sets whose genes are not detected are
# dropped by panel_markers; a lineage that is absent simply never wins.
LINEAGE_MARKERS: dict[str, list[str]] = {
    EPI: ["EPCAM", "KRT19", "KRT8", "KRT18", "CDH1", "KRT7", "SOX9"],
    FIB: ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FAP", "THY1"],
    "Endothelial": ["PECAM1", "CDH5", "VWF", "KDR", "CLDN5", "EMCN"],
    "Myeloid": ["CD14", "CD68", "CSF1R", "C1QA", "AIF1", "FCGR3A"],
    "T/NK": ["CD3E", "CD3D", "CD2", "NKG7", "GZMA"],
}

# Moffitt et al. 2015 classical and basal-like genes.
EPI_STATES: dict[str, list[str]] = {
    "classical": ["TFF1", "LGALS4", "CEACAM6", "GATA6", "CLDN18", "AGR2", "S100P", "VSIG2",
                  "TSPAN8", "REG4", "ANXA10", "CTSE"],
    "basal-like": ["KRT17", "S100A2", "KRT5", "KRT6A", "LY6D", "SPRR1B", "KRT15", "FAM83A",
                   "SLC2A1", "AREG", "VGLL1"],
}
# Elyada et al. 2019 human myCAF and iCAF genes.
CAF_STATES: dict[str, list[str]] = {
    "myCAF": ["ACTA2", "TAGLN", "MYL9", "TPM2", "MMP11", "POSTN", "HOPX", "COL10A1"],
    "iCAF": ["PDGFRA", "CXCL12", "CFD", "DPT", "LMNA", "AGTR1", "HAS1", "IL6", "CXCL1",
             "CCL2"],
}
CYCLING = ["MKI67", "TOP2A", "CENPF", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "CDK1"]

TYPE_COLORS = {EPI: SLOTS[0], FIB: SLOTS[1], UNASSIGNED: GREY}
STATE_COLORS = {"classical": SLOTS[0], "basal-like": SLOTS[7], "myCAF": SLOTS[1],
                "iCAF": SLOTS[6], "mixed": GREY}


def score_states(adata: ad.AnnData, lineage: str, markers: dict[str, list[str]]) -> None:
    """Per-cell state call within one lineage (uncorrected expression)."""
    cells = adata.obs_names[adata.obs["cell_type"] == lineage]
    sub = adata[cells].copy()
    markers = panel_markers(sub, markers)
    a, b = list(markers)
    raw = {}
    for name, genes in markers.items():
        sc.tl.score_genes(sub, genes, score_name="_s", random_state=0)
        raw[name] = sub.obs.pop("_s")
    adata.obs.loc[cells, f"{b}_minus_{a}"] = state_difference(raw[a], raw[b]).to_numpy()
    adata.obs.loc[cells, "state"] = call_states(raw[a], raw[b], (a, b)).to_numpy()


def mixing_table(adata: ad.AnnData, lineages: list[str], k: int = 30) -> pd.DataFrame:
    rows = []
    for lin in lineages:
        m = (adata.obs["cell_type"] == lin).to_numpy()
        batch = adata.obs["sample"].to_numpy()[m]
        share = pd.Series(batch).value_counts(normalize=True)
        row = {"cell_type": lin, "cells": int(m.sum()), "samples": int((share > 0).sum()),
               "expected_if_fully_mixed": float((share ** 2).sum())}
        for name, rep in [("before_harmony", "X_pca"), ("after_harmony", "X_pca_harmony")]:
            row[name] = float(same_batch_fraction(adata.obsm[rep][m], batch, k=k).mean())
        rows.append(row)
    return pd.DataFrame(rows)


def mixing_plot(mix: pd.DataFrame, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.5, 0.9 + 0.8 * len(mix)))
    y = np.arange(len(mix))
    for col, color, label in [("expected_if_fully_mixed", GREY, "expected if fully mixed"),
                              ("before_harmony", SLOTS[1], "before Harmony"),
                              ("after_harmony", SLOTS[0], "after Harmony")]:
        ax.scatter(mix[col], y, s=60, color=color, label=label, zorder=3)
        for yy, v in zip(y, mix[col]):
            ax.annotate(f"{100 * v:.0f}%", (v, yy), textcoords="offset points",
                        xytext=(0, 8), ha="center", fontsize=7)
    for yy, (_, r) in zip(y, mix.iterrows()):
        ax.plot([r.after_harmony, r.before_harmony], [yy, yy], color=P.BACKGROUND, lw=3,
                zorder=1)
    ax.set_yticks(y, [f"{r.cell_type}\n({r.cells:,} cells, {r.samples} samples)"
                      for _, r in mix.iterrows()])
    ax.set_xlim(0, 1.05)
    ax.set_ylim(-0.6, len(mix) - 0.4)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{100 * x:.0f}%"))
    ax.set_xlabel("share of each cell's 30 nearest neighbours from its own sample")
    ax.invert_yaxis()
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8, frameon=False)
    ax.set_title("Sample mixing within each cell type (lower = better mixed)")
    P.save(fig, path)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", type=Path, default=ROOT / "data/processed/scrna_qc.h5ad")
    ap.add_argument("--out", type=Path, default=ROOT / "results/scrna_annotate")
    ap.add_argument("--resolution", type=float, default=0.5)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input)
    samples = list(adata.obs["sample"].cat.categories)
    print(f"{adata.n_obs:,} cells x {adata.n_vars:,} genes, {len(samples)} samples")

    # 1. Harmony on the existing PCA (computed on batch-aware HVGs), then re-cluster.
    run_harmony(adata, "sample", seed=args.seed)
    sc.pp.neighbors(adata, n_neighbors=15, use_rep="X_pca_harmony", random_state=args.seed)
    sc.tl.leiden(adata, resolution=args.resolution, flavor="igraph", n_iterations=2,
                 key_added="cluster", random_state=args.seed)
    sc.tl.umap(adata, random_state=args.seed)

    # 2. Cluster labels from lineage marker scores.
    markers = panel_markers(adata, LINEAGE_MARKERS)
    markers = detected_marker_sets(adata, markers, adata.obs["cluster"])
    print("lineage marker sets detected:", {k: len(v) for k, v in markers.items()})
    z = score_cell_types(adata, markers, seed=args.seed)
    # Clusters scoring for two lineages at once (likely doublets) stay unassigned.
    labels, table = annotate_clusters(adata.obs["cluster"], z, max_runner_up=0.25)
    table = table.reindex(adata.obs["cluster"].cat.categories)  # numeric cluster order
    adata.obs["cell_type"] = pd.Categorical(labels.to_numpy())
    sc.tl.score_genes(adata, panel_markers(adata, {"c": CYCLING})["c"],
                      score_name="cycling", random_state=args.seed)
    counts = adata.obs["cluster"].value_counts()
    ann = table.copy()
    ann["cycling"] = adata.obs.groupby("cluster", observed=True)["cycling"].mean()
    ann["label"] = labels.groupby(adata.obs["cluster"].to_numpy(), observed=True).first()
    ann["cells"] = counts.reindex(ann.index).to_numpy()
    ann.index.name = "cluster"
    ann.round(3).to_csv(args.out / "cluster_annotation.csv")
    print(ann.round(2).to_string())

    heat = table.copy()
    heat.index = [f"{c}: {ann.loc[c, 'label']} ({ann.loc[c, 'cells']:,})" for c in heat.index]
    P.heatmap(heat, args.out / "cluster_scores.png",
              "Marker score per Harmony cluster (row = cluster: label, cells)",
              "mean z-score", diverging=True, clip=2.0)

    # 3. Cell states within each lineage (uncorrected expression).
    adata.obs["state"] = pd.Series(np.nan, index=adata.obs_names, dtype=object)
    score_states(adata, EPI, EPI_STATES)
    score_states(adata, FIB, CAF_STATES)

    # 4. Figures.
    types = [t for t in [EPI, FIB, UNASSIGNED] if t in set(adata.obs["cell_type"])]
    adata.obs["cell_type"] = adata.obs["cell_type"].cat.reorder_categories(
        types + [t for t in adata.obs["cell_type"].cat.categories if t not in types])
    adata.uns["cell_type_colors"] = [TYPE_COLORS.get(t, GREY)
                                     for t in adata.obs["cell_type"].cat.categories]
    # Culture day (from run_scrna_qc.py) in day order, one colour per day.
    days = sorted({sample_day(s) for s in samples}, key=lambda d: int(d[1:]))
    adata.obs["day"] = pd.Categorical(adata.obs["sample"].astype(str).map(sample_day),
                                      categories=days)
    adata.uns["day_colors"] = SLOTS[: len(days)]
    fig, axes = plt.subplots(1, 3, figsize=(20, 5.4), gridspec_kw={"wspace": 0.45})
    sc.pl.umap(adata, color="cell_type", ax=axes[0], show=False, frameon=False,
               title="Cell type (numbers = Harmony clusters)")
    # Too many clusters to colour apart, so number them on the cell-type panel.
    xy = pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names)
    for c, (x, y) in xy.groupby(adata.obs["cluster"].to_numpy()).median().iterrows():
        axes[0].text(x, y, c, fontsize=9, fontweight="bold", ha="center", va="center",
                     path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])
    sc.pl.umap(adata, color="cycling", ax=axes[1], show=False, frameon=False, cmap="Blues",
               vmin=0, vmax="p99", title="Cycling score (MKI67, TOP2A, ...)")
    sc.pl.umap(adata, color="day", ax=axes[2], show=False, frameon=False,
               title="Culture day")
    fig.suptitle("After Harmony integration across samples", y=1.0)
    fig.savefig(args.out / "umap_harmony.png", dpi=120, bbox_inches="tight")
    plt.close(fig)
    umap_by_sample(adata, samples, args.out / "umap_harmony_by_sample.png")

    dot_genes = {EPI: ["EPCAM", "KRT19", "KRT8"], FIB: ["COL1A1", "DCN", "PDGFRB"],
                 "classical": ["TFF1", "LGALS4"], "basal-like": ["KRT17", "S100A2"],
                 "myCAF": ["TAGLN", "ACTA2"], "iCAF": ["PDGFRA", "CFD"],
                 "cycling": ["MKI67", "TOP2A"]}
    sc.pl.dotplot(adata, dot_genes, groupby="cell_type", standard_scale="var", show=False,
                  cmap="Blues")
    fig = plt.gcf()
    fig.savefig(args.out / "marker_dotplot.png", dpi=120, bbox_inches="tight")
    plt.close(fig)

    comp = pd.crosstab(adata.obs["sample"], adata.obs["cell_type"]).reindex(samples)
    comp.to_csv(args.out / "composition_by_sample.csv")
    P.stacked_bars(comp.div(comp.sum(axis=1), axis=0), TYPE_COLORS,
                   args.out / "composition_by_sample.png",
                   "Cell-type share per sample", "share of cells")

    st_rows = []
    for lin, names, fname, title in [
            (EPI, ["classical", "mixed", "basal-like"], "epithelial_states.png",
             "Epithelial cells: classical vs basal-like (Moffitt genes)"),
            (FIB, ["myCAF", "mixed", "iCAF"], "caf_states.png",
             "Fibroblasts: myCAF vs iCAF (Elyada genes)")]:
        obs = adata.obs[adata.obs["cell_type"] == lin]
        tab = pd.crosstab(obs["sample"].astype(str), obs["state"]).reindex(
            columns=names, fill_value=0)
        tab = tab.reindex([s for s in samples if s in tab.index and tab.loc[s].sum() >= 50])
        st_rows.append(tab.assign(cell_type=lin))
        P.stacked_bars(tab.div(tab.sum(axis=1), axis=0), STATE_COLORS, args.out / fname,
                       f"{title}\n(samples with at least 50 cells of this type)",
                       "share of cells")
    pd.concat(st_rows).to_csv(args.out / "states_by_sample.csv")

    lineages = [t for t in [EPI, FIB] if t in types]
    mix = mixing_table(adata, lineages)
    mix.round(3).to_csv(args.out / "mixing.csv", index=False)
    print(mix.round(3).to_string())
    mixing_plot(mix, args.out / "mixing.png")

    out_h5 = ROOT / "data/processed/scrna_annotated.h5ad"
    adata.obs["state"] = adata.obs["state"].astype("category")
    adata.write_h5ad(out_h5, compression="gzip")
    print(f"wrote {out_h5}")


if __name__ == "__main__":
    main()
