"""Spatial analysis of PDAC cancer cells in CosMx single-cell spatial data.

    python pipelines/run_spatial.py               # slide 1 (sections S1-upper, S1-lower)
    python pipelines/run_spatial.py --slide s2    # slide 2 (sections S2-upper, S2-lower)

Steps
  1. Export the Seurat .rds to plain files (R), unless already exported.
  2. Cell QC (counts, genes, negative-probe fraction, cell area, instrument flags).
  3. Normalise, cluster, label clusters by marker-gene scores.
  4. Spatial: neighbourhood enrichment, cellular niches, tumour-to-immune/stroma
     distances, classical vs basal-like tumour cell neighbourhoods, Moran's I.

Outputs go to results/spatial/<slide>/ (figures + tables); the annotated AnnData goes to
data/processed/cosmx_<slide>.h5ad.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq

warnings.filterwarnings("ignore", category=FutureWarning)

ROOT = Path(__file__).resolve().parents[1]
SLIDE_RDS = {
    "s1": ROOT / "data/raw/cosmx/sbu_cosmx_filtered.rds",
    "s2": ROOT / "data/raw/cosmx/sbu_2_cosmx_filtered.RDS",
}
sys.path.insert(0, str(ROOT / "src"))
from pdac import plotting as P  # noqa: E402
from pdac.spatial import (  # noqa: E402
    CELL_TYPE_MARKERS, TUMOR, TUMOR_SUBTYPE_MARKERS, UNASSIGNED, SpatialQCConfig,
    annotate_clusters, call_niches, load_cosmx, neighbor_composition, panel_markers,
    preprocess, qc_cells, score_cell_types, tumor_distances,
)

CELL_TYPES = list(CELL_TYPE_MARKERS) + [UNASSIGNED]
TYPE_COLORS = dict(zip(CELL_TYPE_MARKERS, P.SLOTS)) | {UNASSIGNED: P.GREY}
BROAD = {TUMOR: "Tumor", "CAF": "Stroma", "Endothelial": "Stroma", "Myeloid": "Immune",
         "T/NK": "Immune", "B/plasma": "Immune"}
BROAD_COLORS = {"Tumor": P.SLOTS[0], "Stroma": P.SLOTS[1], "Immune": P.SLOTS[2],
                "Other": P.GREY}
NEAR_UM = 30.0  # "near" = within about three cell diameters


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--slide", default="s1", help="slide id as in fov_sections.tsv")
    ap.add_argument("--rds", type=Path, help="Seurat .rds (default: by --slide)")
    ap.add_argument("--fov-sections", type=Path, default=ROOT / "data/raw/cosmx/fov_sections.tsv")
    ap.add_argument("--out", type=Path, help="output folder (default: results/spatial/<slide>)")
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--n-niches", type=int, default=6)
    ap.add_argument("--k", type=int, default=20, help="neighbours for niche composition")
    ap.add_argument("--perms", type=int, default=200, help="permutations for enrichment")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    args.rds = args.rds or SLIDE_RDS.get(args.slide)
    if args.rds is None:
        sys.exit(f"no default .rds for slide {args.slide!r}; pass --rds")
    out = args.out or ROOT / "results/spatial" / args.slide
    out.mkdir(parents=True, exist_ok=True)

    # 1. export + load -----------------------------------------------------------
    export_dir = ROOT / f"data/interim/cosmx_{args.slide}"
    if not (export_dir / "counts.mtx.gz").exists():
        print(f"exporting {args.rds.name} with R ...")
        subprocess.run(["Rscript", str(ROOT / "scripts/export_cosmx.R"), str(args.rds),
                        str(export_dir)], check=True)
    adata = load_cosmx(export_dir, args.fov_sections, args.slide)
    print(f"loaded {adata.n_obs:,} cells x {adata.n_vars} genes, sections: "
          f"{', '.join(adata.obs['section'].cat.categories)}")

    # 2. QC ------------------------------------------------------------------------
    adata, qc = qc_cells(adata, SpatialQCConfig())
    qc.to_csv(out / "qc_summary.csv")
    print(qc.to_string())

    # 3. cluster + annotate ----------------------------------------------------------
    adata = preprocess(adata, resolution=args.resolution, seed=args.seed)
    markers = panel_markers(adata, CELL_TYPE_MARKERS)
    z = score_cell_types(adata, markers, seed=args.seed)
    labels, table = annotate_clusters(adata.obs["leiden"], z)
    adata.obs["cell_type"] = pd.Categorical(labels, categories=CELL_TYPES)
    adata.obs["broad_type"] = adata.obs["cell_type"].map(BROAD).astype(object).fillna("Other")
    adata.uns["markers_used"] = markers
    table.index = [f"cluster {c} -> {labels[adata.obs['leiden'] == c].iloc[0]}"
                   for c in table.index]
    table.to_csv(out / "cluster_annotation_scores.csv")
    P.heatmap(table, out / "cluster_annotation_scores.png",
              "Mean marker score per Leiden cluster", "mean z-score", clip=2.0)

    present = [t for t in CELL_TYPES if (adata.obs["cell_type"] == t).any()]
    P.box_by_group(adata.obs["Mean.PanCK"], adata.obs["cell_type"], present,
                   out / "panck_by_cell_type.png",
                   "PanCK stain intensity by cell type (protein check on RNA labels)",
                   "mean PanCK intensity per cell", log=True)

    counts = pd.crosstab(adata.obs["section"], adata.obs["cell_type"])[present]
    counts.to_csv(out / "cell_type_counts.csv")
    P.stacked_bars(counts.div(counts.sum(axis=1), axis=0), TYPE_COLORS,
                   out / "cell_type_composition.png", "Cell-type composition by section",
                   "share of cells")

    coords = adata.obsm["spatial"]
    sections = adata.obs["section"].astype(str).to_numpy()
    ctype = adata.obs["cell_type"].astype(str).to_numpy()
    P.category_map(coords, sections, adata.obs["broad_type"].to_numpy(), BROAD_COLORS,
                   out / "map_broad_types.png", "Tumor, stroma and immune compartments")
    P.highlight_grid(coords, sections, ctype, [t for t in present if t != UNASSIGNED],
                     out / "map_cell_types.png", "Where each cell type sits")

    # 4a. neighbourhood enrichment ---------------------------------------------------
    sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=10,
                            library_key="section", spatial_key="spatial")
    sq.gr.nhood_enrichment(adata, cluster_key="cell_type", n_perms=args.perms,
                           seed=args.seed, show_progress_bar=False)
    cats = list(adata.obs["cell_type"].cat.categories)
    nz = pd.DataFrame(adata.uns["cell_type_nhood_enrichment"]["zscore"], index=cats,
                      columns=cats).loc[present, present]
    nz.to_csv(out / "nhood_enrichment_zscore.csv")
    P.heatmap(nz, out / "nhood_enrichment.png",
              "Neighbourhood enrichment (both sections)\nred = neighbours more often than "
              "chance, blue = less", "z-score", clip=50, fmt="{:.0f}")

    # 4b. niches -----------------------------------------------------------------
    comp = neighbor_composition(coords, ctype, sections, present, k=args.k)
    niche = call_niches(comp, n_niches=args.n_niches, seed=args.seed)
    niche_comp = pd.DataFrame(comp, columns=present).groupby(niche).mean()
    names = {}
    for n, row in niche_comp.iterrows():
        top = row.sort_values(ascending=False)
        top = top[top >= 0.15].index[:2] if top.iloc[0] < 0.6 else top.index[:1]
        names[n] = f"N{n}: " + " + ".join(top)
    adata.obs["niche"] = pd.Categorical([names[n] for n in niche],
                                        categories=list(names.values()))
    niche_comp.index = list(names.values())
    niche_comp.to_csv(out / "niche_composition.csv")
    P.heatmap(niche_comp, out / "niche_composition.png",
              f"Niche composition (share of {args.k} nearest neighbours)", "share",
              diverging=False, fmt="{:.2f}")
    niche_frac = pd.crosstab(adata.obs["section"], adata.obs["niche"], normalize="index")
    niche_frac.to_csv(out / "niche_by_section.csv")
    P.highlight_grid(coords, sections, adata.obs["niche"].astype(str).to_numpy(),
                     list(names.values()), out / "map_niches.png", "Cellular niches")

    # 4c. tumour proximity ----------------------------------------------------------
    targets = [t for t in ["T/NK", "Myeloid", "CAF", "B/plasma"] if t in present]
    dist = tumor_distances(adata, targets)
    prox = dist.groupby("section").agg(
        **{f"median_um_to_{t}": (t, "median") for t in targets},
        **{f"pct_within_{NEAR_UM:.0f}um_of_{t}": (t, lambda s: 100 * (s <= NEAR_UM).mean())
           for t in targets},
        tumor_cells=(targets[0], "size"),
    ).round(1)
    prox.to_csv(out / "tumor_proximity.csv")
    long = dist.melt(id_vars="section", var_name="target", value_name="um")
    long["group"] = long["section"] + " | " + long["target"]
    P.box_by_group(long["um"], long["group"], sorted(long["group"].unique()),
                   out / "tumor_proximity.png",
                   "Distance from each tumor cell to the nearest cell of each type",
                   "distance (µm, log scale)", log=True)

    # 4d. classical vs basal-like tumour cells ------------------------------------
    sub_markers = panel_markers(adata, TUMOR_SUBTYPE_MARKERS)
    is_tumor = ctype == TUMOR
    tum = adata[is_tumor].copy()
    for name, genes in sub_markers.items():
        sc.tl.score_genes(tum, genes, score_name=name, random_state=args.seed)
    diff = (tum.obs["basal"] - tum.obs["basal"].mean()) / tum.obs["basal"].std() - (
        tum.obs["classical"] - tum.obs["classical"].mean()) / tum.obs["classical"].std()
    adata.obs["basal_minus_classical"] = np.nan
    adata.obs.loc[tum.obs_names, "basal_minus_classical"] = diff.to_numpy()
    # Within each section, top third = basal-leaning, bottom third = classical-leaning.
    tert = diff.groupby(tum.obs["section"], observed=True).transform(
        lambda s: pd.qcut(s, 3, labels=["classical-leaning", "mixed", "basal-leaning"]))
    adata.obs["tumor_state"] = pd.Series(pd.NA, index=adata.obs_names, dtype="object")
    adata.obs.loc[tum.obs_names, "tumor_state"] = tert.astype(str).to_numpy()
    P.value_map(coords, sections, adata.obs["basal_minus_classical"].to_numpy(), is_tumor,
                out / "map_tumor_subtype.png",
                "Tumor cell state (red = basal-like, blue = classical)",
                "basal minus classical score (z)")

    comp_df = pd.DataFrame(comp, columns=present, index=adata.obs_names)
    states = adata.obs["tumor_state"]
    keep = states.isin(["classical-leaning", "basal-leaning"]).to_numpy()
    neigh = comp_df[keep].groupby([adata.obs["section"][keep].astype(str),
                                   states[keep]]).mean()
    neigh = neigh[[c for c in ["CAF", "Myeloid", "T/NK", "B/plasma", TUMOR] if c in present]]
    neigh.to_csv(out / "tumor_state_neighbourhoods.csv")
    P.heatmap(neigh.set_axis([f"{s}, {t}" for s, t in neigh.index]), out / "tumor_state_neighbourhoods.png",
              f"Who surrounds classical- vs basal-leaning tumor cells\n"
              f"(share of {args.k} nearest neighbours)", "share", diverging=False,
              fmt="{:.2f}")

    # 4e. spatially patterned genes -------------------------------------------------
    sq.gr.spatial_autocorr(adata, mode="moran", n_perms=None, n_jobs=1,
                           show_progress_bar=False)
    moran = adata.uns["moranI"].sort_values("I", ascending=False)
    moran.head(30).to_csv(out / "moran_top_genes.csv")

    # summary ---------------------------------------------------------------------
    summary = {
        "slide": args.slide,
        "cells_after_qc": int(adata.n_obs),
        "cells_per_section": adata.obs["section"].value_counts().to_dict(),
        "cell_type_counts": {k: int(v) for k, v in
                             adata.obs["cell_type"].value_counts().items() if v},
        "markers_used": markers,
        "tumor_subtype_markers_used": sub_markers,
        "top_moran_genes": moran.head(10)["I"].round(3).to_dict(),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    print("\nTumor proximity:\n" + prox.to_string())
    print("\nTumor-state neighbourhoods:\n" + neigh.round(3).to_string())
    print("\nTop Moran's I genes:", ", ".join(moran.head(10).index))

    for col in ["tumor_state", "niche", "broad_type"]:
        adata.obs[col] = adata.obs[col].astype(str)
    adata.uns.pop("markers_used")
    path = ROOT / f"data/processed/cosmx_{args.slide}.h5ad"
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(path, compression="gzip")
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
