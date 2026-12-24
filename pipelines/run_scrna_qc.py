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
    doublet_scores.png      Scrublet doublet-score histogram per sample
    umap.png                UMAP of kept cells by sample, cluster and QC metrics
    cluster_markers.csv     top marker genes per Leiden cluster
and data/processed/scrna_qc.h5ad with the filtered, clustered cells.
"""

from __future__ import annotations

import argparse
import sys
import warnings
from dataclasses import asdict, fields
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)  # scanpy API renames

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pdac.plotting import SLOTS  # noqa: E402  (also sets the shared figure style)
from pdac.qc import QCConfig, add_qc_metrics, embed_and_cluster, qc_sample  # noqa: E402

METRICS = ["total_counts", "n_genes_by_counts", "pct_counts_mt", "pct_counts_ribo"]


def set_sample_colors(adata: ad.AnnData, samples: list[str]) -> None:
    """Fixed colour per sample, in input order (colour follows the sample)."""
    adata.obs["sample"] = pd.Categorical(adata.obs["sample"], categories=samples)
    adata.uns["sample_colors"] = [SLOTS[i % len(SLOTS)] for i in range(len(samples))]


def violin(adata: ad.AnnData, path: Path, title: str) -> None:
    fig, axes = plt.subplots(1, len(METRICS), figsize=(4 * len(METRICS), 4))
    for ax, m in zip(axes, METRICS):
        sc.pl.violin(adata, m, groupby="sample", ax=ax, show=False, stripplot=False,
                     rotation=30)
        ax.set_title(m)
        ax.set_xlabel("")
    fig.suptitle(title)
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
    raw_all, kept_all, rows = [], [], []
    for path in inputs:
        sample = path.stem
        raw = ad.read_h5ad(path)
        kept, row = qc_sample(raw, sample, cfg)
        print(f"  {sample}: {row['cells_in']} -> {row['cells_out']} cells "
              f"({row['pct_kept']}% kept)")
        raw.obs["sample"] = sample
        raw.obs_names_make_unique()
        raw.var_names_make_unique()
        add_qc_metrics(raw)
        raw_all.append(raw)
        kept_all.append(kept)
        rows.append(row)

    summary = pd.DataFrame(rows)
    summary.to_csv(args.out / "qc_summary.csv", index=False)

    samples = [p.stem for p in inputs]
    before = ad.concat(raw_all, join="inner", index_unique="-")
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
    sc.pp.filter_genes(adata, min_cells=cfg.min_cells_per_gene)
    set_sample_colors(adata, samples)
    violin(adata, args.out / "qc_violin_after.png", "After QC")

    fig, ax = plt.subplots(figsize=(6, 4))
    for color, (name, grp) in zip(adata.uns["sample_colors"],
                                  adata.obs.groupby("sample", observed=True)):
        ax.hist(grp["doublet_score"].dropna(), bins=60, histtype="step", lw=2,
                color=color, label=name)
    ax.set_xlabel("Scrublet doublet score (kept cells)")
    ax.set_ylabel("cells")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(args.out / "doublet_scores.png", dpi=120)
    plt.close(fig)

    adata = embed_and_cluster(adata, resolution=args.resolution, seed=cfg.seed)
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    axes = axes.ravel()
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
