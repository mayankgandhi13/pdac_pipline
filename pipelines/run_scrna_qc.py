"""Single-cell RNA-seq QC pipeline.

Reads one or more raw-count .h5ad files, runs per-sample QC, merges the cells
that pass, then normalises, embeds and clusters them.

    python pipelines/run_scrna_qc.py                       # every file in data/raw/scrna
    python pipelines/run_scrna_qc.py a.h5ad b.h5ad --min-genes 300

Outputs (default results/scrna_qc/):
    qc_summary.csv          cells in/out and the reason for each removal, per sample
    qc_violin_before.png    QC metrics before filtering
    qc_violin_after.png     QC metrics after filtering
    qc_scatter.png          counts vs genes, coloured by % mitochondrial
    qc_cells_kept.png       share of cells kept vs removed, per sample
    doublet_scores.png      Scrublet doublet scores per sample
    umap.png                UMAP of kept cells by day (or sample), cluster, QC metrics
    umap_by_sample.png      UMAP with each sample highlighted in its own panel
    cluster_markers.csv     top marker genes per Leiden cluster
and data/processed/scrna_qc.h5ad with the filtered, clustered cells.
"""

from __future__ import annotations

import argparse
import gc
import re
import sys
import warnings
from dataclasses import asdict, fields
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
from scipy import sparse  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)  # scanpy API renames

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pdac import plotting as P  # noqa: E402  (also sets the shared figure style)
from pdac.plotting import SLOTS  # noqa: E402
from pdac.qc import QCConfig, add_qc_metrics, embed_and_cluster, qc_sample  # noqa: E402

METRICS = ["total_counts", "n_genes_by_counts", "pct_counts_mt", "pct_counts_ribo"]


MAX_SAMPLE_COLOURS = 3  # beyond this, colours cannot be told apart in a scatter


def set_sample_colors(adata: ad.AnnData, samples: list[str]) -> None:
    """Fixed colour per sample, in input order (colour follows the sample).

    With more samples than can be told apart by colour, all get one colour and
    samples are identified by axis labels or small multiples instead.
    """
    adata.obs["sample"] = pd.Categorical(adata.obs["sample"], categories=samples)
    if len(samples) <= MAX_SAMPLE_COLOURS:
        adata.uns["sample_colors"] = SLOTS[: len(samples)]
    else:
        adata.uns["sample_colors"] = [SLOTS[0]] * len(samples)


def sample_day(sample: str) -> str | None:
    """Culture day from a sample name ending in _d<N>, e.g. 'P7_P7_tumoroid_d14'."""
    m = re.search(r"_d(\d+)$", sample)
    return f"d{m.group(1)}" if m else None


def violin(adata: ad.AnnData, path: Path, title: str) -> None:
    """One row per QC metric, samples along x.

    Metrics that are zero for every cell are skipped (e.g. % ribosomal when the
    authors removed ribosomal genes before depositing the data).
    """
    n = adata.obs["sample"].nunique()
    metrics = [m for m in METRICS if adata.obs[m].max() > 0]
    fig, axes = plt.subplots(len(metrics), 1, figsize=(max(8, 0.55 * n + 2), 2.6 * len(metrics)),
                             squeeze=False)
    axes = axes[:, 0]
    for i, (ax, m) in enumerate(zip(axes, metrics)):
        sc.pl.violin(adata, m, groupby="sample", ax=ax, show=False, stripplot=False,
                     rotation=40 if n > 3 else 0)
        ax.set_ylabel(m)
        ax.set_xlabel("")
        if i < len(metrics) - 1:
            ax.set_xticklabels([])
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def umap_by_sample(adata: ad.AnnData, samples: list[str], path: Path, ncols: int = 6) -> None:
    """Small multiples: each sample highlighted over all cells in grey."""
    xy = adata.obsm["X_umap"]
    nrows = -(-len(samples) // ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(2.6 * ncols, 2.6 * nrows), squeeze=False)
    for ax in axes.ravel():
        ax.axis("off")
    for ax, name in zip(axes.ravel(), samples):
        hit = (adata.obs["sample"] == name).to_numpy()
        ax.scatter(xy[~hit, 0], xy[~hit, 1], s=0.3, c=P.BACKGROUND, lw=0, rasterized=True)
        ax.scatter(xy[hit, 0], xy[hit, 1], s=0.6, c=SLOTS[0], lw=0, rasterized=True)
        ax.set_title(f"{name}\n{hit.sum():,} cells", fontsize=8)
    fig.suptitle("Where each sample's cells fall on the UMAP")
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="*", type=Path,
                    help="raw-count .h5ad files (default: data/raw/scrna/*.h5ad)")
    ap.add_argument("--out", type=Path, default=ROOT / "results/scrna_qc")
    ap.add_argument("--h5ad-out", type=Path, default=ROOT / "data/processed/scrna_qc.h5ad")
    ap.add_argument("--resolution", type=float, default=0.5)
    for f in fields(QCConfig):
        flag = "--" + f.name.replace("_", "-")
        if f.type == "bool":
            ap.add_argument(flag, action=argparse.BooleanOptionalAction, default=f.default)
        else:
            ap.add_argument(flag, type=type(f.default), default=f.default)
    args = ap.parse_args()

    cfg = QCConfig(**{f.name: getattr(args, f.name) for f in fields(QCConfig)})
    inputs = args.inputs or sorted((ROOT / "data/raw/scrna").glob("*.h5ad"))
    if not inputs:
        sys.exit("no input .h5ad files; run scripts/download_data.py first")
    args.out.mkdir(parents=True, exist_ok=True)
    args.h5ad_out.parent.mkdir(parents=True, exist_ok=True)
    sc.settings.figdir = args.out

    print("QC settings:", asdict(cfg))
    # Only per-cell QC metrics are kept for the "before" plots, not the raw
    # matrices: with many samples those would not fit in memory.
    before_obs, kept_all, rows = [], [], []
    for path in inputs:
        sample = path.stem
        raw = ad.read_h5ad(path)
        raw.X = sparse.csr_matrix(raw.X, dtype=np.float32)
        kept, row = qc_sample(raw, sample, cfg)
        print(f"  {sample}: {row['cells_in']} -> {row['cells_out']} cells "
              f"({row['pct_kept']}% kept)", flush=True)
        raw.obs["sample"] = sample
        raw.var_names_make_unique()
        add_qc_metrics(raw)
        obs = raw.obs[["sample"] + [c for c in raw.obs.columns if c != "sample"]].copy()
        obs.index = sample + "-" + obs.index.astype(str)
        before_obs.append(obs)
        kept_all.append(kept)
        rows.append(row)
        del raw
        gc.collect()

    summary = pd.DataFrame(rows)
    summary.to_csv(args.out / "qc_summary.csv", index=False)
    kept = summary.set_index("sample")
    frac = pd.DataFrame({"kept": kept["cells_out"], "removed": kept["cells_in"] - kept["cells_out"]})
    frac.index = [f"{s} (n={n:,})" for s, n in zip(kept.index, kept["cells_in"])]
    P.stacked_bars(frac.div(frac.sum(axis=1), axis=0), {"kept": SLOTS[0], "removed": P.GREY},
                   args.out / "qc_cells_kept.png", "Cells kept after QC, per sample",
                   "share of cells")

    samples = [p.stem for p in inputs]
    before = ad.AnnData(obs=pd.concat(before_obs))
    set_sample_colors(before, samples)
    violin(before, args.out / "qc_violin_before.png", "Before QC")

    fig, ax = plt.subplots(figsize=(6, 5))
    sc.pl.scatter(before, x="total_counts", y="n_genes_by_counts", color="pct_counts_mt",
                  ax=ax, show=False, title="Counts vs genes (colour: % mito)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    fig.tight_layout()
    fig.savefig(args.out / "qc_scatter.png", dpi=120)
    plt.close(fig)

    adata = ad.concat(kept_all, join="inner", index_unique="-")
    del kept_all
    gc.collect()
    sc.pp.filter_genes(adata, min_cells=cfg.min_cells_per_gene)
    set_sample_colors(adata, samples)
    violin(adata, args.out / "qc_violin_after.png", "After QC")

    P.box_by_group(adata.obs["doublet_score"], adata.obs["sample"].astype(str), samples,
                   args.out / "doublet_scores.png",
                   "Scrublet doublet scores of kept cells", "doublet score")

    adata = embed_and_cluster(adata, resolution=args.resolution, seed=cfg.seed)
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    axes = axes.ravel()
    days = [sample_day(s) for s in samples]
    if len(samples) > MAX_SAMPLE_COLOURS and all(days) and len(set(days)) <= MAX_SAMPLE_COLOURS:
        # Too many samples to colour; colour by culture day and show samples separately.
        order = sorted(set(days), key=lambda d: int(d[1:]))
        adata.obs["day"] = pd.Categorical(adata.obs["sample"].astype(str).map(sample_day),
                                          categories=order)
        adata.uns["day_colors"] = SLOTS[: len(order)]
        sc.pl.umap(adata, color="day", ax=axes[0], show=False, frameon=False,
                   title="Culture day")
    else:
        sc.pl.umap(adata, color="sample", ax=axes[0], show=False, frameon=False)
    # 10+ clusters cannot be told apart by colour alone, so label them on the plot.
    sc.pl.umap(adata, color="leiden", ax=axes[1], show=False, frameon=False,
               legend_loc="on data", legend_fontoutline=2, title="Leiden cluster")
    for ax, key in zip(axes[2:], ["total_counts", "n_genes_by_counts", "pct_counts_mt",
                                  "doublet_score"]):
        sc.pl.umap(adata, color=key, ax=ax, show=False, frameon=False, cmap="Blues")
    fig.tight_layout()
    fig.savefig(args.out / "umap.png", dpi=120, bbox_inches="tight")
    plt.close(fig)
    umap_by_sample(adata, samples, args.out / "umap_by_sample.png")

    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers = markers[markers["pvals_adj"] < 0.05].groupby("group", observed=True).head(10)
    markers.to_csv(args.out / "cluster_markers.csv", index=False)

    adata.write_h5ad(args.h5ad_out, compression="gzip")
    print(f"\n{summary.to_string(index=False)}")
    print(f"\nkept {adata.n_obs} cells x {adata.n_vars} genes, "
          f"{adata.obs['leiden'].nunique()} clusters -> {args.h5ad_out}")


if __name__ == "__main__":
    main()
