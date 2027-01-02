"""Integrate the CosMx spatial sections with Harmony and annotate cell types.

The per-slide spatial pipeline (run_spatial.py) clusters and labels each slide on
its own, so a "Myeloid" cluster on slide 1 is not guaranteed to be defined the
same way as on slide 2. This pipeline pools both slides' QC'd cells, corrects the
PCA embedding for tissue section with Harmony, re-clusters, and labels cell types
once across all sections, so the labels and their proportions are comparable
slide-to-slide. Harmony corrects only the embedding; marker scores and tumour
states use the uncorrected, log-normalised expression.

    python pipelines/run_spatial_annotate.py
    python pipelines/run_spatial_annotate.py --inputs data/processed/cosmx_s1.h5ad

Inputs are the processed objects written by run_spatial.py (they carry raw counts,
spatial coordinates and a section label). Outputs (default results/spatial_annotate/):
    umap_harmony.png           UMAP after Harmony: cell type, slide, section
    cluster_scores.png         mean marker-score z per cluster, with the label given
    marker_dotplot.png         lineage marker genes per cell type
    composition_by_section.png cell-type share per section
    map_cell_types.png         cell types in tissue space, per section
    mixing.png                 same-section neighbour share before vs after Harmony
    tumor_states.png           classical vs basal-like share per section
    panck_by_cell_type.png     PanCK protein by label (epithelial check)
    cluster_annotation.csv, composition_by_section.csv, tumor_states.csv, mixing.csv
and data/processed/cosmx_integrated.h5ad.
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

warnings.filterwarnings("ignore", category=FutureWarning)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pdac import plotting as P  # noqa: E402  (also sets the shared figure style)
from pdac.annotate import (  # noqa: E402
    UNASSIGNED, annotate_clusters, call_states, mixing_table,
    panel_markers, run_harmony, score_cell_types,
)
from pdac.plotting import GREY, SLOTS  # noqa: E402
from pdac.spatial import CELL_TYPE_MARKERS, TUMOR, TUMOR_SUBTYPE_MARKERS  # noqa: E402

CELL_TYPES = list(CELL_TYPE_MARKERS) + [UNASSIGNED]
TYPE_COLORS = dict(zip(CELL_TYPE_MARKERS, SLOTS)) | {UNASSIGNED: GREY}
# Tumour, stroma and immune rolled up for the tissue-space map (<= 3 colours + grey).
BROAD = {TUMOR: "Tumor", "CAF": "Stroma", "Endothelial": "Stroma", "Myeloid": "Immune",
         "T/NK": "Immune", "B/plasma": "Immune", "Normal pancreas": "Other",
         UNASSIGNED: "Other"}
BROAD_COLORS = {"Tumor": SLOTS[0], "Stroma": SLOTS[1], "Immune": SLOTS[2], "Other": GREY}
STATE_COLORS = {"classical": SLOTS[0], "basal-like": SLOTS[7], "mixed": GREY}
MIX_SUBSAMPLE = 20000  # cap per cell type for the exact-NN mixing metric


def load_and_concat(paths: list[Path]) -> ad.AnnData:
    parts = []
    for p in paths:
        a = ad.read_h5ad(p)
        a.X = a.layers["counts"].copy()  # start from raw counts; drop per-slide norm/PCA
        a.obs["slide"] = a.obs["section"].astype(str).str.extract(r"^(S\d+)")[0].to_numpy()
        keep = ["fov", "Area", "section", "slide", "nCount_RNA", "nFeature_RNA", "Mean.PanCK"]
        a.obs = a.obs[[c for c in keep if c in a.obs.columns]].copy()
        a = ad.AnnData(X=a.X, obs=a.obs, var=pd.DataFrame(index=a.var_names),
                       obsm={"spatial": a.obsm["spatial"]})
        parts.append(a)
    adata = ad.concat(parts, join="inner", index_unique="-")
    adata.obs["section"] = pd.Categorical(adata.obs["section"])
    adata.obs["slide"] = pd.Categorical(adata.obs["slide"])
    adata.layers["counts"] = adata.X.copy()
    return adata


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--inputs", type=Path, nargs="+",
                    default=[ROOT / "data/processed/cosmx_s1.h5ad",
                             ROOT / "data/processed/cosmx_s2.h5ad"])
    ap.add_argument("--out", type=Path, default=ROOT / "results/spatial_annotate")
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    inputs = [p for p in args.inputs if p.exists()]
    if not inputs:
        sys.exit("no input .h5ad found; run run_spatial.py first (and --slide s2)")
    adata = load_and_concat(inputs)
    sections = list(adata.obs["section"].cat.categories)
    slides = list(adata.obs["slide"].cat.categories)
    print(f"{adata.n_obs:,} cells x {adata.n_vars} genes, sections {sections}")
    print(adata.obs.groupby("section", observed=True).size().to_string())

    # 1. Normalise from counts, PCA on all panel genes, Harmony across section.
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=30, random_state=args.seed)
    run_harmony(adata, "section", seed=args.seed)
    sc.pp.neighbors(adata, n_neighbors=15, use_rep="X_pca_harmony", random_state=args.seed)
    sc.tl.leiden(adata, resolution=args.resolution, flavor="igraph", n_iterations=2,
                 key_added="cluster", random_state=args.seed)
    sc.tl.umap(adata, random_state=args.seed)

    # 2. Cluster labels from marker scores. Unlike the tumoroid scRNA data (pure
    # cultures with whole lineages absent), this is real tumour tissue where every
    # panel cell type is expected, so all marker sets are kept and annotate_clusters'
    # score/margin thresholds handle weak or mixed clusters, as in run_spatial.py.
    markers = panel_markers(adata, CELL_TYPE_MARKERS)
    print("cell-type marker sets used:", {k: len(v) for k, v in markers.items()})
    z = score_cell_types(adata, markers, seed=args.seed)
    labels, table = annotate_clusters(adata.obs["cluster"], z)
    present = [t for t in CELL_TYPES if t in set(labels)]
    adata.obs["cell_type"] = pd.Categorical(labels.to_numpy(), categories=present)
    adata.obs["broad_type"] = adata.obs["cell_type"].map(BROAD).astype(str)

    table = table.reindex(adata.obs["cluster"].cat.categories)
    counts = adata.obs["cluster"].value_counts()
    ann = table.copy()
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

    # 3. Tumour cell state: classical vs basal-like (uncorrected expression).
    sub = panel_markers(adata, TUMOR_SUBTYPE_MARKERS)
    adata.obs["tumor_state"] = pd.Series(pd.NA, index=adata.obs_names, dtype=object)
    if TUMOR in present and len(sub) == 2:
        cells = adata.obs_names[adata.obs["cell_type"] == TUMOR]
        tum = adata[cells].copy()
        raw = {}
        for name, genes in sub.items():
            sc.tl.score_genes(tum, genes, score_name="_s", random_state=args.seed)
            raw[name] = tum.obs.pop("_s")
        adata.obs.loc[cells, "tumor_state"] = call_states(
            raw["classical"], raw["basal"], ("classical", "basal-like")).to_numpy()

    # 4. Figures.
    adata.uns["cell_type_colors"] = [TYPE_COLORS.get(t, GREY) for t in present]
    fig, axes = plt.subplots(1, 3, figsize=(20, 5.6), gridspec_kw={"wspace": 0.5})
    sc.pl.umap(adata, color="cell_type", ax=axes[0], show=False, frameon=False,
               title="Cell type (numbers = clusters)")
    xy = pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names)
    for c, (x, y) in xy.groupby(adata.obs["cluster"].to_numpy()).median().iterrows():
        axes[0].text(x, y, c, fontsize=8, fontweight="bold", ha="center", va="center",
                     path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])
    for ax, key, colors in [(axes[1], "slide", SLOTS), (axes[2], "section", SLOTS)]:
        adata.uns[f"{key}_colors"] = colors[: adata.obs[key].nunique()]
        sc.pl.umap(adata, color=key, ax=ax, show=False, frameon=False, title=key.capitalize())
    fig.suptitle("After Harmony integration across tissue sections", y=1.0)
    fig.savefig(args.out / "umap_harmony.png", dpi=120, bbox_inches="tight")
    plt.close(fig)

    dot = {t: genes[:3] for t, genes in markers.items()}
    sc.pl.dotplot(adata, dot, groupby="cell_type", standard_scale="var", show=False,
                  cmap="Blues")
    plt.gcf().savefig(args.out / "marker_dotplot.png", dpi=120, bbox_inches="tight")
    plt.close("all")

    comp = pd.crosstab(adata.obs["section"], adata.obs["cell_type"]).reindex(sections)[present]
    comp.to_csv(args.out / "composition_by_section.csv")
    P.stacked_bars(comp.div(comp.sum(axis=1), axis=0), TYPE_COLORS,
                   args.out / "composition_by_section.png",
                   "Cell-type share per section (one integrated annotation)",
                   "share of cells")

    coords = adata.obsm["spatial"]
    sec = adata.obs["section"].astype(str).to_numpy()
    P.category_map(coords, sec, adata.obs["broad_type"].to_numpy(), BROAD_COLORS,
                   args.out / "map_cell_types.png",
                   "Tumor, stroma and immune compartments in tissue space")

    if (adata.obs["Mean.PanCK"].notna()).any():
        P.box_by_group(adata.obs["Mean.PanCK"], adata.obs["cell_type"], present,
                       args.out / "panck_by_cell_type.png",
                       "PanCK stain intensity by cell type (protein check on RNA labels)",
                       "mean PanCK intensity per cell", log=True)

    if adata.obs["tumor_state"].notna().any():
        ts = pd.crosstab(adata.obs["section"].astype(str), adata.obs["tumor_state"]).reindex(
            columns=["classical", "mixed", "basal-like"], fill_value=0).reindex(sections)
        ts.to_csv(args.out / "tumor_states.csv")
        P.stacked_bars(ts.div(ts.sum(axis=1), axis=0), STATE_COLORS,
                       args.out / "tumor_states.png",
                       "Tumor-cell state per section: classical vs basal-like (Moffitt genes)",
                       "share of tumor cells")

    # 5. Integration check: same-section neighbour share before vs after Harmony.
    lineages = [t for t in present if t != UNASSIGNED]
    mix = mixing_table(adata, lineages, batch_key="section", batch_name="sections",
                       max_cells=MIX_SUBSAMPLE, seed=args.seed)
    mix.round(3).to_csv(args.out / "mixing.csv", index=False)
    print(mix.round(3).to_string())
    P.mixing_lollipop(mix, args.out / "mixing.png", count_col="sections", batch_noun="sections")

    for col in ["tumor_state", "broad_type"]:
        adata.obs[col] = adata.obs[col].astype(str)
    out_h5 = ROOT / "data/processed/cosmx_integrated.h5ad"
    adata.write_h5ad(out_h5, compression="gzip")
    print(f"wrote {out_h5}")


if __name__ == "__main__":
    main()
