# pdac-singlecell-spatial

Single-cell QC and spatial analysis of pancreatic ductal adenocarcinoma (PDAC):
two small pipelines run on public PDAC data released by research labs in
December 2026.

**Main finding:** in all four patients' tumour sections, basal-like tumour cells
sit among more fibroblasts (CAFs) and fewer other tumour cells than classical
tumour cells; the gap is small in one section
([details](#across-all-four-sections)).

| Pipeline | Data | What it does |
|---|---|---|
| **A. Single-cell QC** (`pipelines/run_scrna_qc.py`) | PDAC tumoroid scRNA-seq, Xu, Okuda, Treutlein, Camp et al. ([Zenodo 24991053](https://doi.org/10.5281/zenodo.24991053), CC-BY-4.0) | Per-sample cell QC, doublet removal, merge, normalise, UMAP, clusters, marker genes |
| **B. Spatial analysis** (`pipelines/run_spatial.py`) | CosMx single-cell spatial transcriptomics of primary PDAC, Stony Brook University ([Zenodo 25063596](https://doi.org/10.5281/zenodo.25063596), CC-BY-4.0) | Cell QC, cell-type labels, tumour/stroma/immune maps, neighbourhood enrichment, niches, tumour-to-neighbour distances, classical vs basal-like tumour states |

## Architecture

![Architecture](docs/diagrams/architecture.png)

Diagram sources are in [`docs/diagrams/`](docs/diagrams/) (Mermaid).

```
scripts/download_data.py   fetch the datasets from Zenodo, verify MD5
scripts/export_cosmx.R     Seurat .rds -> counts.mtx + cells.csv (R, SeuratObject)
scripts/check_commits.sh   pre-push check on commit authorship
src/pdac/qc.py             scRNA QC: metrics, MAD outliers, Scrublet, embedding
src/pdac/spatial.py        spatial: loading, cell QC, annotation, niches, distances
src/pdac/plotting.py       shared colour palette and figure helpers
pipelines/                 the two command-line pipelines
tests/                     unit tests on small synthetic data
results/                   figures and tables from the runs below (committed)
data/                      raw, interim and processed data (not committed)
```

## Run it

```bash
git clone https://github.com/mayankgandhi13/pdac-singlecell-spatial.git
cd pdac-singlecell-spatial
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
# R is needed only to convert the CosMx Seurat file (Ubuntu):
sudo apt-get install -y r-base-core r-cran-matrix r-cran-seuratobject

.venv/bin/python scripts/download_data.py      # ~370 MB
.venv/bin/python pipelines/run_scrna_qc.py      # ~3 min
.venv/bin/python pipelines/run_spatial.py       # slide 1, ~1 min
.venv/bin/python -m pytest                      # 10 tests, no data needed

# optional: CosMx slide 2 (1.8 GB download)
.venv/bin/python scripts/download_data.py --only cosmx_s2
.venv/bin/python pipelines/run_spatial.py --slide s2   # ~2 min
```

Both pipelines take `--help`. QC thresholds are command-line flags, e.g.
`run_scrna_qc.py --min-genes 300 --max-pct-mt 15`.

---

## Pipeline A: single-cell QC

![scRNA QC process](docs/diagrams/process_scrna_qc.png)

**Run on** three samples from patient P7: tumoroids at day 7 and day 14, and
`no_P7_CAF_d0` (names as deposited).

| Sample | Cells in | Cells kept | Kept | Main removal reason | Median genes (kept) | Median % mito (kept) |
|---|---:|---:|---:|---|---:|---:|
| P7_P7_tumoroid_d14 | 9,346 | 9,070 | 97.0% | high mito (199) | 2,012 | 1.5 |
| P7_P7_tumoroid_d7 | 5,932 | 5,366 | 90.5% | gene-count outliers (282) | 3,619 | 8.4 |
| no_P7_CAF_d0 | 6,965 | 6,496 | 93.3% | high mito (367) | 3,905 | 5.3 |

Merged: 20,932 cells x 18,768 genes, 11 Leiden clusters. Full breakdown in
[`results/scrna_qc/qc_summary.csv`](results/scrna_qc/qc_summary.csv).

| Before QC | After QC |
|---|---|
| ![](results/scrna_qc/qc_violin_before.png) | ![](results/scrna_qc/qc_violin_after.png) |

![UMAP](results/scrna_qc/umap.png)

Notes:
- No cell failed the fixed floors (500 counts, 200 genes): the deposited files
  were already filtered by the authors. The sample-adaptive filters did the work.
- **Mito floor.** Day-14 cells have a median of 1.5% mitochondrial reads, so a
  plain 3-MAD rule cut at 4.8% and removed 11% of normal cells. A MAD outlier now
  also has to be above 8% (`--mt-floor`).
- **Doublets.** Scrublet called only 6 doublets in total. The score distribution
  has a single peak with no separate doublet population
  ([`doublet_scores.png`](results/scrna_qc/doublet_scores.png)), so the low call
  is plausible. Tighten with `--expected-doublet-rate` if needed.

## Pipeline B: spatial analysis of PDAC cancer cells

![Spatial process](docs/diagrams/process_spatial.png)

**Run on** both slides of the Stony Brook CosMx data (1,000-gene panel): four
tumour sections from four patients. Results per slide are in
[`results/spatial/s1/`](results/spatial/s1/) and
[`results/spatial/s2/`](results/spatial/s2/).

### Across all four sections

| Section | Cells kept (published) | Tumour cells | Median distance to CAF | Within 30 µm of a CAF | Median distance to myeloid | Within 30 µm of a myeloid cell |
|---|---:|---:|---:|---:|---:|---:|
| S1-upper | 47,688 (47,874) | 13,800 | 19.9 µm | 80% | 27.9 µm | 55% |
| S1-lower | 15,420 (15,486) | 8,768 | 32.8 µm | 45% | 45.2 µm | 26% |
| S2-upper | 110,893 (111,095) | 23,620 | 22.8 µm | 70% | 30.1 µm | 50% |
| S2-lower | 164,742 (165,161) | 38,949 | 25.7 µm | 61% | 44.8 µm | 26% |

Cell QC matches the authors' published counts to within 0.3% in every section.

**Basal-like tumour cells sit among more fibroblasts in every section.** Each
section's tumour cells are split into thirds by their basal-minus-classical score.
Share of the 20 nearest neighbours
([`s1`](results/spatial/s1/tumor_state_neighbourhoods.csv),
[`s2`](results/spatial/s2/tumor_state_neighbourhoods.csv)):

| Section | CAF share: basal-leaning | CAF share: classical-leaning | Tumour share: basal-leaning | Tumour share: classical-leaning |
|---|---:|---:|---:|---:|
| S1-upper | 0.20 | 0.17 | 0.56 | 0.63 |
| S1-lower | 0.07 | 0.07 | 0.83 | 0.85 |
| S2-upper | 0.22 | 0.16 | 0.50 | 0.59 |
| S2-lower | 0.22 | 0.14 | 0.45 | 0.62 |

The direction is the same in all four patients. The gap is clear in three sections
and very small in S1-lower, where tumour cells form dense tumour-only regions.

**Shared spatial structure.** In both slides tumour cells mostly neighbour other
tumour cells, and both slides have a tumour core niche, a tumour-CAF interface
niche, a CAF stroma niche and a myeloid-containing stromal niche.

### Slide 1 (S1-upper, S1-lower)

![Compartments, slide 1](results/spatial/s1/map_broad_types.png)
![Tumour state, slide 1](results/spatial/s1/map_tumor_subtype.png)

- **Tumour state:** S1-upper tumour cells lean basal-like and S1-lower lean
  classical.
- **QC:** in S1-lower two-thirds of cells carry the instrument's own fail flags,
  as in the published study.
- **T cells are not resolved:** see Limits.
- Figures: [enrichment](results/spatial/s1/nhood_enrichment.png),
  [niches](results/spatial/s1/map_niches.png),
  [cell-type maps](results/spatial/s1/map_cell_types.png),
  [PanCK check](results/spatial/s1/panck_by_cell_type.png).
- Top Moran's I genes: LYZ, SPINK1, PSCA, S100A6, INS, KRT19, OLFM4, S100P, GCG, CD24.

### Slide 2 (S2-upper, S2-lower)

![Compartments, slide 2](results/spatial/s2/map_broad_types.png)
![Tumour state, slide 2](results/spatial/s2/map_tumor_subtype.png)

- **Tumour state:** S2-lower has patches of basal-like tumour cells (top edge and
  lower right) next to classical regions, so the subtype varies within one tumour.
  S2-upper leans classical.
- **Lymphoid aggregates:** one niche is 52% B/plasma and 15% T/NK cells
  ([`niche_composition.csv`](results/spatial/s2/niche_composition.csv)). It covers
  9.5% of cells in S2-upper and 5.4% in S2-lower. This is the pattern of tertiary
  lymphoid structures, which RNA alone cannot confirm.
- **T/NK cells, tentative:** a T/NK cluster forms on this slide (22,681 cells).
  T-cell genes are 2–3x higher there than in other cells but still low (CD3E 0.13
  counts per cell), and its CD45 protein signal is the highest of the non-B cells.
  About 30% of tumour cells have a T/NK cell within 30 µm (median 39–41 µm).
- **Unassigned cells:** 36,704 cells in S2-lower (22%) and 14,165 in S2-upper (13%)
  have too little RNA to label (median 38–41 counts).
- Top Moran's I genes: KRT19, INS, S100A6, CEACAM6, COL1A1, LCN2, KRT8, S100P,
  IGKC, PSCA ([`moran_top_genes.csv`](results/spatial/s2/moran_top_genes.csv)).

#### Slide 2 figures

**Cell types.** Share of each cell type per section, then the marker score behind
each cluster's label, then a protein check: PanCK, measured separately from RNA,
is 6–15x higher in tumour-labelled cells than in any other type.

![Cell-type composition, slide 2](results/spatial/s2/cell_type_composition.png)

| Marker score per cluster | PanCK protein by RNA label |
|---|---|
| ![Cluster annotation scores, slide 2](results/spatial/s2/cluster_annotation_scores.png) | ![PanCK by cell type, slide 2](results/spatial/s2/panck_by_cell_type.png) |

Where each cell type sits (one row per type, highlighted over all other cells):

![Cell-type maps, slide 2](results/spatial/s2/map_cell_types.png)

**Neighbourhoods.** Tumour cells neighbour each other far more than chance
(z = 575) and avoid every other type. T/NK cells sit with B/plasma (z = 87) and
myeloid cells (z = 57), consistent with the lymphoid-aggregate niche.

| Neighbourhood enrichment | Niche composition |
|---|---|
| ![Neighbourhood enrichment, slide 2](results/spatial/s2/nhood_enrichment.png) | ![Niche composition, slide 2](results/spatial/s2/niche_composition.png) |

Where each niche sits. The B/plasma + T/NK niche (last row) forms compact
patches, most clearly in S2-upper:

![Niche maps, slide 2](results/spatial/s2/map_niches.png)

**Tumour surroundings.** Distance from each tumour cell to the nearest cell of each
type (log scale), and the neighbours of basal- vs classical-leaning tumour cells.

| Distance to nearest cell | Neighbours by tumour state |
|---|---|
| ![Tumour proximity, slide 2](results/spatial/s2/tumor_proximity.png) | ![Tumour-state neighbourhoods, slide 2](results/spatial/s2/tumor_state_neighbourhoods.png) |

### Limits of the spatial analysis

- **Tumour vs normal duct.** "Tumor epithelium" means ductal-type epithelium. RNA
  markers alone cannot separate malignant from normal ductal cells; that needs
  copy-number inference or histology.
- **T cells.** On slide 1, T-cell transcripts are near background (only 258 of
  63k cells have 3 or more CD3E/CD3D/CD2 counts), so no T/NK cluster forms and no
  tumour-to-T-cell distances are reported. On slide 2 the T/NK label is weak; see
  above.
- **Subtype genes.** Of the Moffitt classical genes, only 5 are on the panel
  (CEACAM6, AGR2, KRT20, S100P, LCN2), against 8 basal genes. Scores are z-scored
  within each slide, so compare sections within a slide, not across slides.
- **Four patients, no p-values.** Section differences are patient differences.
  Cells are not independent samples, so the cross-section consistency above is
  the evidence, not a significance test.
- **Mixed clusters.** A cluster is labelled only if its best cell-type score beats
  the runner-up by 0.1. On slide 2 this left one cluster (1,510 cells with both
  tumour keratin and high collagen RNA, likely merged signal at tumour-stroma
  borders) unassigned.
- **LYZ is excluded from the myeloid markers.** LYZ-high clusters on slide 1 are
  PanCK-high tumour cells (LYZ is a classical-PDAC gene). Including it mislabelled
  them as myeloid.

## Data credits

- Xu Q, Okuda R, Treutlein B, Camp JG, et al. *Single-Cell RNA Sequencing of PDAC
  Tumoroids.* Zenodo, 2026. doi:10.5281/zenodo.24991053
- Zavala A, Shroyer KR, Powers S, Delgado Coka L, et al. *Stony Brook CosMx
  spatial transcriptomics of primary pancreatic ductal adenocarcinoma.* Zenodo,
  2026. doi:10.5281/zenodo.25063596 (supports Wang W, Sarkar S, Zavala A, et al.,
  *Spatial Organization of Immune Cells and Tumor Identity in Pancreatic Cancer*,
  Cancer Research Communications, under review)

## License

The code in this repository is released under the [MIT License](LICENSE).

The datasets are not part of this repository and are not covered by that
license. They are published by their authors under CC-BY-4.0 (see Data credits);
cite them if you use the data or the results derived from it.
