# Export a CosMx Seurat object (.rds) to plain files Python can read.
#
# Usage: Rscript scripts/export_cosmx.R <input.rds> <out_dir>
#
# Writes to <out_dir>:
#   counts.mtx.gz   RNA counts, genes x cells (MatrixMarket)
#   genes.txt       one gene per line (rows of counts.mtx)
#   cells.csv.gz    per-cell metadata (rows = columns of counts.mtx)
#
# Only counts, metadata and cell centroids are exported. Transcript-level
# coordinates and cell boundaries are skipped to keep memory low.

suppressMessages({
  library(Matrix)
  library(SeuratObject)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: export_cosmx.R <input.rds> <out_dir>")
in_rds <- args[[1]]
out_dir <- args[[2]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(in_rds)
rna <- obj@assays[["RNA"]]
counts <- if ("layers" %in% slotNames(rna)) rna@layers[["counts"]] else rna@counts
genes <- rownames(obj@assays[["RNA"]])
cells <- colnames(obj)
stopifnot(nrow(counts) == length(genes), ncol(counts) == length(cells))

keep_cols <- c(
  "fov", "Area", "AspectRatio", "x_slide_mm", "y_slide_mm", "x_FOV_px", "y_FOV_px",
  "nCount_RNA", "nFeature_RNA", "nCount_negprobes", "nCount_falsecode",
  "Mean.PanCK", "Mean.CD68", "Mean.CD45", "Mean.Membrane", "Mean.DAPI",
  "qcFlagsRNACounts", "qcFlagsCellCounts", "qcFlagsCellPropNeg",
  "qcFlagsCellComplex", "qcFlagsCellArea", "qcFlagsFOV"
)
keep_cols <- intersect(keep_cols, colnames(obj@meta.data))
meta <- obj@meta.data[, keep_cols]
meta <- cbind(cell_id = cells, meta)
rm(obj); invisible(gc())

counts <- as(counts, "CsparseMatrix")
mtx_path <- file.path(out_dir, "counts.mtx")
writeMM(counts, mtx_path)
system2("gzip", c("-f", mtx_path))
writeLines(genes, file.path(out_dir, "genes.txt"))
gz <- gzfile(file.path(out_dir, "cells.csv.gz"), "w")
write.csv(meta, gz, row.names = FALSE)
close(gz)

cat(sprintf("Exported %d genes x %d cells to %s\n", length(genes), length(cells), out_dir))
