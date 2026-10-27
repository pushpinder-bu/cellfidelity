#!/usr/bin/env Rscript
# Pseudobulk centroids from a Seurat object -- means only, never cells.
#
# A direction test needs population means, not single cells, so this exports
# genes x groups and nothing else. That keeps the intermediate small and keeps
# unpublished data inside its governance rule: what leaves R is an average.
#
# Deliberate choices
# ------------------
# * **RNA assay by default, never SCT.** SCT's counts slot holds *corrected*
#   counts: it passes a raw-count check while being wrong. Seurat v5 may store
#   RNA as split layers, so they are joined first.
# * **log1p(CP10K) recomputed from counts**, not the stored `data` slot, so both
#   objects in a comparison are normalised the same way whatever was done to
#   them before.
# * Several groupings in one pass, because loading a 7-20 GB object twice is
#   the expensive part. `--groups "celltype" "celltype+Sample_Name"` writes one
#   matrix per spec; `+` crosses columns.
#
#   Rscript scripts/export_centroids.R --rds X.rds \
#       --groups "celltype" "celltype+Sample_Name" --outdir out/

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})

args <- commandArgs(trailingOnly = TRUE)
getopt <- function(flag, default = NULL, many = FALSE) {
  i <- which(args == flag)
  if (!length(i)) return(default)
  j <- i + 1
  out <- character()
  while (j <= length(args) && !startsWith(args[[j]], "--")) {
    out <- c(out, args[[j]]); j <- j + 1
  }
  if (!length(out)) stop(flag, " needs a value")
  if (many) out else out[[1]]
}

rds     <- getopt("--rds")
assay   <- getopt("--assay", "RNA")
groups  <- getopt("--groups", many = TRUE)
outdir  <- getopt("--outdir")
minn    <- as.integer(getopt("--min-cells", "20"))
if (is.null(rds) || is.null(groups) || is.null(outdir))
  stop("usage: --rds X.rds --groups \"a\" \"a+b\" --outdir DIR [--assay RNA] [--min-cells 20]")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
cat("loading", rds, "...\n")
obj <- readRDS(rds)
cat("  ", ncol(obj), "cells\n")

if (!assay %in% names(obj@assays))
  stop("assay ", assay, " not present; have: ", paste(names(obj@assays), collapse = ", "))
DefaultAssay(obj) <- assay

# Seurat v5 keeps RNA as one layer per split; join before reading counts.
joined <- tryCatch({
  if (inherits(obj[[assay]], "Assay5")) {
    cat("  Assay5 detected; joining layers\n"); JoinLayers(obj[[assay]])
  } else obj[[assay]]
}, error = function(e) { cat("  JoinLayers failed:", conditionMessage(e), "\n"); obj[[assay]] })

C <- tryCatch(SeuratObject::LayerData(joined, layer = "counts"),
              error = function(e) GetAssayData(obj, assay = assay, slot = "counts"))
if (is.null(C) || !nrow(C)) stop("no counts in assay ", assay)
cat("  counts:", nrow(C), "genes x", ncol(C), "cells\n")

# log1p(CP10K) from raw counts -- not the stored `data` slot.
tot <- Matrix::colSums(C)
if (any(tot <= 0)) { keep <- tot > 0; C <- C[, keep, drop = FALSE]; tot <- tot[keep] }
L <- C
L@x <- log1p(L@x / rep.int(tot, diff(L@p)) * 1e4)

md <- obj@meta.data[colnames(C), , drop = FALSE]

for (spec in groups) {
  cols <- strsplit(spec, "+", fixed = TRUE)[[1]]
  miss <- setdiff(cols, colnames(md))
  if (length(miss)) { cat("  SKIP", spec, "-- no column", paste(miss, collapse = ", "), "\n"); next }
  key <- do.call(paste, c(lapply(cols, function(k) as.character(md[[k]])), sep = "|"))
  tb <- table(key)
  keep <- names(tb)[tb >= minn]
  cat("\n", spec, ":", length(tb), "groups,", length(keep), "with >=", minn, "cells\n")
  if (!length(keep)) next

  # mean of log1p(CP10K) per group -- a sparse indicator matrix does this in
  # one multiply rather than a loop over groups.
  f <- factor(key, levels = keep)
  ok <- !is.na(f)
  ind <- sparse.model.matrix(~ 0 + f[ok])
  colnames(ind) <- levels(f)
  n <- Matrix::colSums(ind)
  M <- as.matrix((L[, ok, drop = FALSE] %*% ind) %*% Diagonal(x = 1 / n))
  colnames(M) <- levels(f)

  slug <- gsub("[^A-Za-z0-9]+", "_", spec)
  fm <- file.path(outdir, paste0("centroids_", slug, ".csv.gz"))
  gz <- gzfile(fm, "w")
  write.csv(data.frame(gene = rownames(L), M, check.names = FALSE),
            gz, row.names = FALSE)
  close(gz)

  parts <- do.call(rbind, strsplit(levels(f), "|", fixed = TRUE))
  gi <- data.frame(group = levels(f), n_cells = as.integer(n),
                   stringsAsFactors = FALSE)
  for (k in seq_along(cols)) gi[[cols[[k]]]] <- parts[, k]
  write.csv(gi, file.path(outdir, paste0("groups_", slug, ".csv")), row.names = FALSE)
  cat("   wrote", fm, "\n")
}
cat("\ndone ->", outdir, "\n")
