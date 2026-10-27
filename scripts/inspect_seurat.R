#!/usr/bin/env Rscript
# What is actually in a Seurat .rds -- assays, slots, metadata columns, and the
# value counts for anything low-cardinality enough to be a grouping variable.
#
# Written because guessing a column name costs a round trip and a 7-20 GB load.
# Prints only names and counts, never expression values, so it is safe to run
# on unpublished data and paste the output.
#
#   Rscript scripts/inspect_seurat.R <file.rds> [max_levels]

suppressPackageStartupMessages({
  ok <- requireNamespace("Seurat", quietly = TRUE)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: inspect_seurat.R <file.rds> [max_levels]")
path <- args[[1]]
maxlev <- if (length(args) >= 2) as.integer(args[[2]]) else 40

cat("file   :", path, "\n")
cat("size   :", format(file.size(path) / 1e9, digits = 3), "GB\n")
cat("loading... (this can take several minutes)\n\n")
t0 <- Sys.time()
obj <- readRDS(path)
cat("loaded in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
    "min   class:", class(obj)[1], "\n\n")

if (inherits(obj, "Seurat")) {
  cat("=== assays ===\n")
  for (a in names(obj@assays)) {
    A <- obj@assays[[a]]
    sl <- tryCatch(slotNames(A), error = function(e) character())
    has <- sl[sl %in% c("counts", "data", "scale.data", "layers")]
    d <- tryCatch(dim(A), error = function(e) c(NA, NA))
    cat(sprintf("  %-12s %6s genes x %7s cells   slots: %s\n",
                a, d[1], d[2], paste(has, collapse = ", ")))
    for (s in c("counts", "data")) {
      dd <- tryCatch(dim(methods::slot(A, s)), error = function(e) NULL)
      if (!is.null(dd)) cat(sprintf("      %-10s %s x %s\n", s, dd[1], dd[2]))
    }
  }
  cat("\n  DefaultAssay:", tryCatch(Seurat::DefaultAssay(obj),
                                    error = function(e) "?"), "\n")
  md <- obj@meta.data
} else if (is.data.frame(obj)) {
  md <- obj
} else {
  cat("not a Seurat object; str():\n"); str(obj, max.level = 2); quit(status = 0)
}

cat("\n=== meta.data:", nrow(md), "cells x", ncol(md), "columns ===\n")
for (c in colnames(md)) {
  v <- md[[c]]
  n <- length(unique(v))
  cat(sprintf("\n  %-34s %-10s %5d unique\n", c, class(v)[1], n))
  if (n <= maxlev && !is.numeric(v)) {
    tb <- sort(table(as.character(v)), decreasing = TRUE)
    for (k in names(tb)) cat(sprintf("      %-44s %7d\n", k, tb[[k]]))
  } else if (is.numeric(v)) {
    cat(sprintf("      min %.3g  median %.3g  max %.3g\n",
                min(v, na.rm = TRUE), stats::median(v, na.rm = TRUE),
                max(v, na.rm = TRUE)))
  } else {
    cat("      (high cardinality; first 6: ",
        paste(utils::head(unique(as.character(v)), 6), collapse = ", "), ")\n")
  }
}

# A couple of marker genes, presence only -- confirms the gene naming convention
g <- c("SFTPC", "KRT17", "KRT5", "TP63", "SOX9", "AGER", "MKI67", "COL1A1")
if (inherits(obj, "Seurat")) {
  rn <- rownames(obj)
  cat("\n=== gene-name check (presence only) ===\n")
  cat("  found   :", paste(g[g %in% rn], collapse = ", "), "\n")
  cat("  missing :", paste(g[!g %in% rn], collapse = ", "), "\n")
  cat("  example rownames:", paste(utils::head(rn, 5), collapse = ", "), "\n")
}
