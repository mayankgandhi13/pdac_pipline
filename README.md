# test-repo: PDAC single-cell QC and spatial analysis

Two small pipelines run on public pancreatic ductal adenocarcinoma (PDAC) data
released by research labs in December 2026:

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
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
# R is needed only to convert the CosMx Seurat file (Ubuntu):
sudo apt-get install -y r-base-core r-cran-matrix r-cran-seuratobject

.venv/bin/python scripts/download_data.py      # ~370 MB
.venv/bin/python pipelines/run_scrna_qc.py      # ~3 min
.venv/bin/python pipelines/run_spatial.py       # slide 1, ~1 min

# optional: CosMx slide 2 (1.8 GB download)
.venv/bin/python scripts/download_data.py --only cosmx_s2
.venv/bin/python pipelines/run_spatial.py --slide s2
.venv/bin/python -m pytest                      # 9 tests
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

**Run on** slide 1 of the Stony Brook CosMx data (1,000-gene panel): two tumour
sections from two patients, S1-upper and S1-lower. Slide 2 (1.8 GB) runs with
`--slide s2`.

**QC.** 63,108 of 95,878 cells kept (S1-upper 47,688; S1-lower 15,420). This
matches the authors' published QC (47,874 and 15,486). In S1-lower, two-thirds of
cells carry the instrument's own fail flags.

**Cell types.** Leiden clusters are labelled by marker-gene scores
([`cluster_annotation_scores.png`](results/spatial/s1/cluster_annotation_scores.png)).
PanCK protein staining, which is measured separately from RNA, is highest in the
tumour-labelled cells ([`panck_by_cell_type.png`](results/spatial/s1/panck_by_cell_type.png)).

![Compartments](results/spatial/s1/map_broad_types.png)
![Composition](results/spatial/s1/cell_type_composition.png)

**Neighbourhoods.** Tumour cells sit mostly next to other tumour cells (z = 336)
and are depleted next to every other cell type. CAFs, endothelium and immune cells
mix with each other.

![Neighbourhood enrichment](results/spatial/s1/nhood_enrichment.png)

**Niches** (k-means on each cell's 20 nearest neighbours): a tumour core (85%
tumour cells), a tumour-CAF interface (49% tumour, 24% CAF), a CAF stroma niche,
a myeloid-rich niche, and a niche with normal pancreas mixed with stroma
([`niche_composition.png`](results/spatial/s1/niche_composition.png),
[`map_niches.png`](results/spatial/s1/map_niches.png)).

**Tumour proximity** ([`tumor_proximity.csv`](results/spatial/s1/tumor_proximity.csv)):

| Section | Tumour cells | Median distance to CAF | Median distance to myeloid | Within 30 µm of a CAF | Within 30 µm of a myeloid cell |
|---|---:|---:|---:|---:|---:|
| S1-upper | 13,800 | 19.9 µm | 27.9 µm | 80% | 55% |
| S1-lower | 8,768 | 32.8 µm | 45.2 µm | 45% | 26% |

**Classical vs basal-like tumour states.** The two patients differ: S1-upper
tumour cells lean basal-like, S1-lower lean classical. Within each section,
basal-leaning tumour cells have somewhat more CAF and myeloid neighbours than
classical-leaning ones
([`tumor_state_neighbourhoods.csv`](results/spatial/s1/tumor_state_neighbourhoods.csv)).

![Tumour state](results/spatial/s1/map_tumor_subtype.png)

**Spatially patterned genes** (Moran's I): LYZ, SPINK1, PSCA, S100A6, INS,
KRT19, OLFM4, S100P, GCG, CD24
([`moran_top_genes.csv`](results/spatial/s1/moran_top_genes.csv)).

### Limits of the spatial analysis

- **Tumour vs normal duct.** "Tumor epithelium" means ductal-type epithelium. RNA
  markers alone cannot separate malignant from normal ductal cells; that needs
  copy-number inference or histology.
- **T cells are not resolved.** T-cell transcripts (CD3E/CD3D/CD2) are detected
  close to background in this slide: only 258 of 63k cells have 3 or more. No
  T/NK cluster forms, so tumour-to-T-cell distances are not reported.
- **Subtype genes.** Of the Moffitt classical genes, only 5 are on the panel
  (CEACAM6, AGR2, KRT20, S100P, LCN2), against 8 basal genes. Treat the subtype
  score as relative within a section, not as a patient-level call.
- **Two patients, one slide.** Differences between S1-upper and S1-lower are
  differences between two patients. Cells are not independent samples, so no
  p-values are given for spatial comparisons.
- **LYZ is excluded from the myeloid markers.** LYZ-high clusters here are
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
