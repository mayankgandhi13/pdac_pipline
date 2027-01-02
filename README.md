# pdac_pipline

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
| **A2. Integration + annotation** (`pipelines/run_scrna_annotate.py`) | output of Pipeline A | Harmony integration across samples, cell-type labels, classical vs basal-like and myCAF vs iCAF states, sample-mixing check |
| **B. Spatial analysis** (`pipelines/run_spatial.py`) | CosMx single-cell spatial transcriptomics of primary PDAC, Stony Brook University ([Zenodo 25063596](https://doi.org/10.5281/zenodo.25063596), CC-BY-4.0) | Cell QC, cell-type labels, tumour/stroma/immune maps, neighbourhood enrichment, niches, tumour-to-neighbour distances, classical vs basal-like tumour states |
| **B2. Integration + annotation** (`pipelines/run_spatial_annotate.py`) | output of Pipeline B (both slides) | Harmony integration across sections, one cell-type annotation for all four sections, tumour states, section-mixing check |

## Architecture

![Architecture](docs/diagrams/architecture.png)

Diagram sources are in [`docs/diagrams/`](docs/diagrams/) (Mermaid).

```
scripts/download_data.py   fetch the datasets from Zenodo, verify MD5
scripts/export_cosmx.R     Seurat .rds -> counts.mtx + cells.csv (R, SeuratObject)
scripts/check_commits.sh   pre-push check on commit authorship
src/pdac/qc.py             scRNA QC: metrics, MAD outliers, Scrublet, embedding
src/pdac/annotate.py       marker scores, cluster labels, Harmony, mixing, states
src/pdac/spatial.py        spatial: loading, cell QC, niches, distances
src/pdac/plotting.py       shared colour palette and figure helpers
pipelines/                 the four command-line pipelines
tests/                     unit tests on small synthetic data
results/                   figures and tables from the runs below (committed)
data/                      raw, interim and processed data (not committed)
```

## Run it

```bash
git clone https://github.com/mayankgandhi13/pdac_pipline.git
cd pdac_pipline
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
# R is needed only to convert the CosMx Seurat file (Ubuntu):
sudo apt-get install -y r-base-core r-cran-matrix r-cran-seuratobject

.venv/bin/python scripts/download_data.py      # ~810 MB
.venv/bin/python pipelines/run_scrna_qc.py        # 17 samples, ~9 min
.venv/bin/python pipelines/run_scrna_annotate.py  # Harmony + annotation, ~3 min
.venv/bin/python pipelines/run_spatial.py         # slide 1, ~1 min
.venv/bin/python -m pytest                        # 17 tests, no data needed

# optional: CosMx slide 2 (1.8 GB download)
.venv/bin/python scripts/download_data.py --only cosmx_s2
.venv/bin/python pipelines/run_spatial.py --slide s2   # ~2 min

# integrate both slides and annotate once (needs both slides above)
.venv/bin/python pipelines/run_spatial_annotate.py     # ~8 min
```

Both pipelines take `--help`. QC thresholds are command-line flags, e.g.
`run_scrna_qc.py --min-genes 300 --max-pct-mt 15`.

---

## Pipeline A: single-cell QC

![scRNA QC process](docs/diagrams/process_scrna_qc.png)

**Run on** all 17 samples in the tumoroid dataset. Sample names are as
deposited; the record does not describe them, so beyond the culture day at the
end of each name (d0, d7, d14) I have not inferred what each condition is.

| Sample | Cells in | Cells kept | Kept | Main removal reason | Median genes (kept) | Median % mito (kept) |
|---|---:|---:|---:|---|---:|---:|
| P1_P6_tumoroidEC_d14 | 2,602 | 2,467 | 94.8% | high mito (101) | 2,190 | 2.6 |
| P1_P6_tumoroidEC_d7 | 4,448 | 4,140 | 93.1% | high mito (195) | 2,030 | 3.3 |
| P1_P6_tumoroidNF_d14 | 1,914 | 1,743 | 91.1% | high mito (143) | 2,802 | 4.5 |
| P1_P6_tumoroidNF_d7 | 2,896 | 2,713 | 93.7% | high mito (110) | 3,017 | 2.4 |
| P1_no_cancer_d0 | 6,616 | 6,392 | 96.6% | high mito (191) | 2,560 | 6.3 |
| P1_no_cancer_d7 | 3,796 | 3,671 | 96.7% | high mito (67) | 984 | 5.4 |
| P2_P6_tumoroid_d14 | 3,453 | 3,171 | 91.8% | high mito (195) | 3,122 | 1.6 |
| P3_P6_tumoroid_d14 | 6,976 | 6,803 | 97.5% | high mito (113) | 2,709 | 5.1 |
| P4_P6_tumoroid_d14 | 4,698 | 4,450 | 94.7% | high mito (208) | 2,963 | 1.8 |
| P5_P6_tumoroid_d14 | 5,692 | 5,504 | 96.7% | high mito (102) | 2,795 | 3.4 |
| P7_P7_tumoroid_d14 | 9,346 | 9,123 | 97.6% | high mito (133) | 2,018 | 1.5 |
| P7_P7_tumoroid_d7 | 5,932 | 5,408 | 91.2% | gene-count outliers (282) | 3,626 | 8.4 |
| P7_no_cancer_d0 | 5,204 | 4,703 | 90.4% | top-20-gene outliers (301) | 3,530 | 4.5 |
| P7_no_cancer_d14 | 10,365 | 9,447 | 91.1% | high mito (896) | 2,945 | 13.4 |
| P7_no_cancer_d7 | 4,804 | 4,572 | 95.2% | high mito (125) | 3,247 | 8.3 |
| no_P6_CAF_d0 | 2,132 | 1,900 | 89.1% | gene-count outliers (189) | 4,426 | 3.7 |
| no_P7_CAF_d0 | 6,965 | 6,526 | 93.7% | high mito (338) | 3,909 | 5.3 |
| **Total** | **87,839** | **82,733** | **94.2%** | high mito (3,455) | | |

Merged: 82,733 cells x 23,530 genes, 19 Leiden clusters. Full breakdown in
[`results/scrna_qc/qc_summary.csv`](results/scrna_qc/qc_summary.csv).

![Cells kept per sample](results/scrna_qc/qc_cells_kept.png)

| Before QC | After QC |
|---|---|
| ![](results/scrna_qc/qc_violin_before.png) | ![](results/scrna_qc/qc_violin_after.png) |

![UMAP](results/scrna_qc/umap.png)

With 17 samples, colour cannot tell them apart, so the UMAP is coloured by culture
day and each sample is shown in its own panel:

![UMAP by sample](results/scrna_qc/umap_by_sample.png)

Notes:
- **Pre-filtered data.** No cell failed the fixed floors (500 counts, 200 genes):
  the authors had already filtered the files. The sample-adaptive filters did the
  work.
- **Mitochondrial rule.** Cells above 20% mitochondrial reads are always removed.
  Below that, a high-mito outlier (3 MADs above its sample's median) is removed
  only if it is also above 8% *and* has fewer genes than its sample's median,
  because damaged cells lose RNA. Without the gene condition, 562 cells in
  `P2_P6_tumoroid_d14` were removed although they had more genes and counts than
  the rest of the sample: a healthy high-mito population, not damage. In
  `P7_no_cancer_d14` the removed cells do look damaged (about 21% mito, fewer genes).
- **Samples to watch.** `P7_no_cancer_d14` keeps a median of 13.4% mitochondrial
  reads after QC, the highest of any sample. `P1_no_cancer_d7` has a median of 984
  genes per cell, about a third of the others. Both are kept, but treat them with
  care.
- **No ribosomal genes.** The authors removed cytoplasmic ribosomal genes
  (RPL/RPS) before depositing, so % ribosomal is 0 everywhere and is not plotted.
- **Doublets.** Scrublet called only 77 doublets in total. In every sample, 99% of
  kept cells have a doublet score of 0.34 or lower
  ([`doublet_scores.png`](results/scrna_qc/doublet_scores.png)), so there is no
  large high-scoring group, but a low call is not proof of few doublets. Tighten
  with `--expected-doublet-rate` if needed.
- **No batch correction.** Cells group mostly by sample, as expected for different
  donors and culture conditions. Clusters here are for QC, not cell types; they are
  integrated and annotated in [Pipeline A2](#pipeline-a2-integration-and-cell-type-annotation).

## Pipeline A2: integration and cell-type annotation

Pipeline A leaves the 82,733 QC'd cells grouped by sample. This pipeline corrects
the PCA embedding for sample with **Harmony**, re-clusters on the corrected
embedding, and labels each cluster by marker-gene scores. Harmony corrects only
the embedding; all marker scores and state calls use the uncorrected, log-normalised
expression.

![UMAP after Harmony](results/scrna_annotate/umap_harmony.png)

- **Integration works, and the biology survives it.** Before Harmony a cell shared
  84–85% of its 30 nearest neighbours with its own sample; after Harmony that drops
  to 49% (epithelial) and 53% (fibroblast), against about 10–11% if samples were
  mixed at random ([`mixing.png`](results/scrna_annotate/mixing.png)). The two main
  lineages still separate cleanly on the UMAP, so mixing came from merging samples,
  not from erasing cell identity.
- **Two lineages, by design.** These are tumoroid and CAF co-cultures, so the cells
  are epithelial (49,039) and fibroblast/CAF (33,099), plus 595 cells left
  **Unassigned** because they score for both lineages at once (they sit between the
  two arms of the UMAP and have the highest doublet scores, median 0.16 vs ≤0.10
  elsewhere — likely doublets). Endothelial, myeloid and lymphoid marker sets are
  dropped automatically: their genes are barely detected, so scoring would otherwise
  assign a cluster on noise ([`cluster_scores.png`](results/scrna_annotate/cluster_scores.png),
  [`marker_dotplot.png`](results/scrna_annotate/marker_dotplot.png)).
- **Labels match the sample names.** The six `no_cancer` samples are ~100%
  epithelial and the two `CAF_d0` samples ~100% fibroblast, without those names
  being used in the labelling
  ([`composition_by_sample.png`](results/scrna_annotate/composition_by_sample.png)).
  This is a sanity check, not a surprise, but it is the kind of check worth keeping.
- **Cell states within each lineage.** Epithelial cells are scored classical vs
  basal-like (Moffitt et al. 2015 genes) and fibroblasts myCAF vs iCAF (Elyada et
  al. 2019); a cell is "mixed" when the two scores are within 0.5 SD
  ([`epithelial_states.png`](results/scrna_annotate/epithelial_states.png),
  [`caf_states.png`](results/scrna_annotate/caf_states.png)). The split tracks the
  donor: P7 tumoroids are mostly basal-like (78–85%) while P1 `no_cancer` epithelium
  is mostly classical (81–89%). Read these as a relative lean, not a clinical
  subtype call: these are cultured cells, and "mixed" is common.
- **One cycling cluster.** Cluster 9 (epithelial) and, less strongly, cluster 11
  (fibroblast) carry the proliferation markers (MKI67, TOP2A); the cycling score is
  shown on the UMAP. They are left within their lineage rather than split off as a
  separate "type".
- **Caveat.** Harmony can over-correct genuine patient-specific tumour biology. The
  mixing numbers above show it did not collapse the lineages, but cross-sample
  epithelial substructure should be read with that in mind.

Outputs are in [`results/scrna_annotate/`](results/scrna_annotate/) and the
annotated object in `data/processed/scrna_annotated.h5ad`. The steps:

![scRNA annotation process](docs/diagrams/process_scrna_annotate.png)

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

## Pipeline B2: integrated cell-type annotation across sections

Pipeline B labels each slide on its own, so a cell type on slide 1 is not defined
from exactly the same clustering as on slide 2. This pipeline pools all four
sections (338,743 QC'd cells from both slides), corrects the PCA embedding for
tissue section with **Harmony**, and runs one clustering and one marker-based
annotation for the whole dataset, so the labels and their proportions are directly
comparable section to section. Harmony corrects only the embedding; marker scores
and tumour states use the uncorrected expression.

![UMAP after Harmony](results/spatial_annotate/umap_harmony.png)

- **Seven cell types, one definition.** Tumour epithelium (90,367), CAF (88,343),
  T/NK (36,636), myeloid (33,974), endothelial (18,350), normal pancreas (13,364)
  and B/plasma (11,156), from the panel's marker sets scored the same way across
  all sections
  ([`cluster_scores.png`](results/spatial_annotate/cluster_scores.png),
  [`marker_dotplot.png`](results/spatial_annotate/marker_dotplot.png),
  [`composition_by_section.png`](results/spatial_annotate/composition_by_section.png)).
  Pooling the sections recovers a clean **T/NK** cluster that is only tentative
  slide-by-slide, because the sparse T-cell transcripts add up across sections.
- **Integration mixes the shared cell types but keeps tumour patient-specific.**
  Before Harmony a cell shared 50–87% of its 30 nearest neighbours with its own
  section; after Harmony the stromal and immune types fall close to the
  random-mixing expectation (CAF 46% vs 39% expected, myeloid 40% vs 34%,
  endothelial 43% vs 38%, T/NK 49% vs 40%). Tumour epithelium drops the most in
  absolute terms (87%→51%) but stays well above its 33% expectation — it is the
  least shared compartment, as expected for four different tumours
  ([`mixing.png`](results/spatial_annotate/mixing.png)).
- **The labels agree with protein and with tissue architecture.** PanCK protein
  (measured, not used for labelling) is about 10x higher in tumour-epithelium cells
  than in stromal or immune cells, with normal pancreas in between
  ([`panck_by_cell_type.png`](results/spatial_annotate/panck_by_cell_type.png)), and
  the cells fall into coherent tumour, stroma and immune regions in tissue space
  ([`map_cell_types.png`](results/spatial_annotate/map_cell_types.png)).
- **Tumour state across sections.** Tumour cells scored classical vs basal-like
  (Moffitt genes) vary by section: S1-upper is mostly basal-like (67%) while
  S1-lower, S2-upper and S2-lower lean classical or mixed
  ([`tumor_states.png`](results/spatial_annotate/tumor_states.png)). As in Pipeline
  B, the subtype genes are scored relative to the other tumour cells in the data,
  so read these as a lean, not a clinical subtype call.
- **Caveats.** About 14% of cells (46,553) are left **Unassigned**: these are
  low-content cells (median 30–50 counts) that pass basic QC but are too sparse to
  type confidently. The **Normal pancreas** cluster is also low-count, so treat it
  as "islet/acinar-leaning, low confidence" rather than a firm call. And Harmony can
  over-correct genuine tumour biology; the mixing numbers show it did not collapse
  the lineages, but cross-section tumour comparisons should be read with that in
  mind.

Outputs are in [`results/spatial_annotate/`](results/spatial_annotate/) and the
integrated object in `data/processed/cosmx_integrated.h5ad`. The steps:

![spatial annotation process](docs/diagrams/process_spatial_annotate.png)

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
