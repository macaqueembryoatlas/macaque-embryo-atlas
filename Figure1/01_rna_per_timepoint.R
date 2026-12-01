# =============================================================================
# Per-timepoint scRNA-seq processing.
#
# Each developmental time point is processed independently: normalisation,
# variable gene selection, scaling, PCA, optional Harmony correction within the
# time point, graph clustering and UMAP. One Seurat object is written per time
# point and used as input for the cross-timepoint integration.
#
# R >= 4.1 | Seurat >= 4.3 (v4 and v5) | ggplot2 | harmony (only if batch_var set)
# =============================================================================

# ---- Parameters -------------------------------------------------------------
timepoint_files <- c(
  D30 = "path/to/timepoint_30.rds",
  D40 = "path/to/timepoint_40.rds",
  D46 = "path/to/timepoint_46.rds",
  D70 = "path/to/timepoint_70.rds"
)

timepoint_col <- "Day"
batch_var     <- NA          # column used for within-timepoint Harmony; NA disables it

n_hvg       <- 2000
n_pcs       <- 30
dims        <- 1:20
cluster_res <- 0.7

seed    <- 123
out_dir <- "output/rna_per_timepoint"

# ---- Setup ------------------------------------------------------------------
library(Seurat)
library(ggplot2)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(seed)

if (!is.na(batch_var) && !requireNamespace("harmony", quietly = TRUE)) {
  stop("batch_var is set but the harmony package is not installed.")
}

message("Seurat ", packageVersion("Seurat"))

# ---- Step 1: process each time point ---------------------------------------
for (tp in names(timepoint_files)) {

  message("---- ", tp, " ----")
  obj <- readRDS(timepoint_files[[tp]])
  if (!inherits(obj, "Seurat")) stop(tp, ": input is not a Seurat object.")

  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst",
                              nfeatures = n_hvg, verbose = FALSE)

  # All genes are scaled as in the original run; use VariableFeatures(obj) for
  # large objects where a dense scale.data matrix does not fit in memory.
  obj <- ScaleData(obj, features = rownames(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj),
                npcs = n_pcs, verbose = FALSE)

  use_reduction <- "pca"
  if (!is.na(batch_var)) {
    if (!batch_var %in% colnames(obj@meta.data)) {
      stop("metadata column '", batch_var, "' not found.")
    }
    obj <- harmony::RunHarmony(obj, group.by.vars = batch_var,
                               reduction.save = "harmony", verbose = FALSE)
    use_reduction <- "harmony"
  }

  obj <- FindNeighbors(obj, reduction = use_reduction, dims = dims, verbose = FALSE)
  obj <- FindClusters(obj, resolution = cluster_res, verbose = FALSE)
  obj <- RunUMAP(obj, reduction = use_reduction, dims = dims, verbose = FALSE)

  print(dim(obj))
  if (timepoint_col %in% colnames(obj@meta.data)) {
    print(table(obj@meta.data[[timepoint_col]]))
  }
  print(table(obj$seurat_clusters))

  p <- DimPlot(obj, group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
    ggtitle(tp)
  ggsave(file.path(out_dir, paste0("umap_clusters_", tp, ".pdf")),
         p, width = 8, height = 7)

  saveRDS(obj, file.path(out_dir, paste0("rna_", tp, "_processed.rds")))
}

# ---- Step 2: summary -------------------------------------------------------
summary_table <- data.frame(
  timepoint = names(timepoint_files),
  input     = unname(timepoint_files),
  n_cells   = NA_integer_,
  n_clusters = NA_integer_,
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(summary_table))) {
  path <- file.path(out_dir, paste0("rna_", summary_table$timepoint[i], "_processed.rds"))
  if (!file.exists(path)) next
  obj <- readRDS(path)
  summary_table$n_cells[i]    <- ncol(obj)
  summary_table$n_clusters[i] <- length(unique(obj$seurat_clusters))
}

print(summary_table)

write.table(summary_table,
            file = file.path(out_dir, "summary_per_timepoint.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

capture.output(sessionInfo(), file = file.path(out_dir, "session_info.txt"))

message("written to ", normalizePath(out_dir))
