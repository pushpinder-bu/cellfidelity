#!/usr/bin/env Rscript
# Export a Seurat object to a plain, language-neutral directory.
#
#   Rscript scripts/seurat_export.R <object.rds> <outdir> [assay] [counts_layer]
#
# Writes: counts.mtx  barcodes.tsv  features.tsv  metadata.csv
#
# Deliberately NOT SeuratDisk/h5Seurat. That route breaks across Seurat major
# versions and fails in ways that look like data problems rather than tooling
# problems. Matrix Market plus two TSVs is boring and survives everything.
#
# RAW COUNTS ONLY. The scorer applies CP10K and log1p itself, so exporting
# normalised data silently double-transforms and changes every result without
# erroring anywhere.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: seurat_export.R <object.rds> <outdir> [assay] [layer]")
rds <- args[1]; outdir <- args[2]
assay <- if (length(args) >= 3) args[3] else "RNA"
layer <- if (length(args) >= 4) args[4] else "counts"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS(rds)
cat("object:", class(obj)[1], "| assays:", paste(Assays(obj), collapse = ", "), "\n")

# SCT and integrated assays hold *corrected* counts: integer-valued, large, and
# therefore invisible to the raw-count guard below. They are model residuals
# re-expressed as counts, with the batch structure this project measures already
# regressed out. Refuse them by name.
if (assay %in% c("SCT", "integrated", "INTEGRATED")) {
  stop(assay, " is a corrected assay, not raw counts. Its counts layer is ",
       "integer-valued and will pass every numeric check below while being ",
       "wrong -- the batch variation this project scores against has already ",
       "been removed. Export the RNA assay instead: ... RNA counts")
}

# Seurat v5 can leave RNA counts split one layer per sample. Join them, or
# LayerData returns only the first chunk and the export silently loses cells.
if (inherits(obj[[assay]], "Assay5")) {
  present <- SeuratObject::Layers(obj[[assay]])
  cat("layers in", assay, ":", paste(present, collapse = ", "), "\n")
  if (sum(grepl(paste0("^", layer), present)) > 1) {
    cat("joining split layers\n")
    obj[[assay]] <- SeuratObject::JoinLayers(obj[[assay]])
  }
}

# Seurat v5 renamed slot -> layer; try both so this works either way.
m <- tryCatch(
  SeuratObject::LayerData(obj, assay = assay, layer = layer),
  error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = layer)
)
m <- as(m, "CsparseMatrix")

frac_int <- mean(m@x == round(m@x))
cat(sprintf("matrix: %d genes x %d cells | max %.2f | integer fraction %.3f\n",
            nrow(m), ncol(m), max(m@x), frac_int))
if (frac_int < 0.999 || max(m@x) <= 50) {
  stop("this layer does not look like raw counts (non-integer values, or max <= 50). ",
       "Pass the counts layer explicitly, e.g. ... RNA counts")
}

Matrix::writeMM(m, file.path(outdir, "counts.mtx"))
writeLines(colnames(m), file.path(outdir, "barcodes.tsv"))
writeLines(rownames(m), file.path(outdir, "features.tsv"))
md <- obj@meta.data
md$cell_id <- rownames(md)
write.csv(md[colnames(m), , drop = FALSE], file.path(outdir, "metadata.csv"), row.names = FALSE)

cat("wrote", outdir, "\n")
cat("metadata columns:", paste(colnames(md), collapse = ", "), "\n")
cat("\nCheck which columns name the genotype, timepoint and line, then pass them\n")
cat("to analysis/04_isogenic_pair.py with --genotype-col / --timepoint-col / --line-col\n")
