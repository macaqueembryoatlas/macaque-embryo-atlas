# =============================================================================
# Cross-timepoint integration of the scRNA-seq data.
#
# Time points are split into separate objects, each normalised and variable-gene
# selected independently, then aligned with CCA anchors (FindIntegrationAnchors +
# IntegrateData). PCA, UMAP and clustering are computed on the integrated matrix.
# The integrated object is the RNA reference for the RNA-ATAC co-embedding.
#
# R >= 4.1 | Seurat >= 4.3 (v4 and v5) | ggplot2
# =============================================================================

# ---- Parameters -------------------------------------------------------------
rna_file <- "path/to/rna_final.rds"   # object containing all time points

timepoint_col  <- "Day"
n_cells_sample <- 100000              # subsampling; NA keeps all cells
seed           <- 123

n_hvg <- 2000
dims  <- 1:20

n_pcs       <- 30
cluster_res <- 0.5

out_dir <- "output/rna_integration"
prefix  <- "rna_integrated"

# ---- Setup ------------------------------------------------------------------
library(Seurat)
library(ggplot2)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(seed)

message("Seurat ", packageVersion("Seurat"))

# ---- Step 1: load and subsample --------------------------------------------
rna <- readRDS(rna_file)
if (!inherits(rna, "Seurat")) stop("rna_file is not a Seurat object.")
if (!timepoint_col %in% colnames(rna@meta.data)) {
  stop("metadata column '", timepoint_col, "' not found; available: ",
       paste(colnames(rna@meta.data), collapse = ", "))
}

DefaultAssay(rna) <- "RNA"

# CCA anchoring scales with cell number; 100000 cells were subsampled in the
# original run (D30 14414 / D40 15147 / D46 20436 / D70 50003).
if (!is.na(n_cells_sample) && ncol(rna) > n_cells_sample) {
  set.seed(seed)
  rna <- subset(rna, cells = sample(colnames(rna), size = n_cells_sample,
                                    replace = FALSE))
  message("subsampled to ", ncol(rna), " cells")
}

print(dim(rna))
print(table(rna@meta.data[[timepoint_col]]))

# ---- Step 2: find anchors and integrate ------------------------------------
timepoint_list <- SplitObject(rna, split.by = timepoint_col)

timepoint_list <- lapply(timepoint_list, function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst",
                            nfeatures = n_hvg, verbose = FALSE)
  x
})

message("time points: ", length(timepoint_list))

anchors <- FindIntegrationAnchors(object.list = timepoint_list, dims = dims)

integrated <- IntegrateData(anchorset = anchors, dims = dims)
DefaultAssay(integrated) <- "integrated"

rm(anchors, timepoint_list)
invisible(gc())

# ---- Step 3: dimensionality reduction and clustering on the integrated matrix
integrated <- ScaleData(integrated, verbose = FALSE)
integrated <- RunPCA(integrated, npcs = n_pcs, verbose = FALSE)
integrated <- RunUMAP(integrated, reduction = "pca", dims = dims)
integrated <- FindNeighbors(integrated, reduction = "pca", dims = dims,
                            verbose = FALSE)
integrated <- FindClusters(integrated, resolution = cluster_res, verbose = FALSE)

print(integrated)
print(table(integrated$seurat_clusters))
print(table(integrated$seurat_clusters, integrated@meta.data[[timepoint_col]]))

# ---- Step 4: figures -------------------------------------------------------
p_timepoint <- DimPlot(integrated, group.by = timepoint_col) +
  ggtitle("Integrated embedding: timepoint")

p_cluster <- DimPlot(integrated, group.by = "seurat_clusters",
                     label = TRUE, repel = TRUE) +
  ggtitle("Integrated embedding: clusters")

p_split <- DimPlot(integrated, group.by = "seurat_clusters",
                   split.by = timepoint_col) +
  NoLegend() +
  ggtitle("Integrated embedding: clusters, split by timepoint")

p_timepoint
p_cluster
p_split

ggsave(file.path(out_dir, paste0(prefix, "_umap_timepoint.pdf")),
       p_timepoint, width = 7, height = 6)
ggsave(file.path(out_dir, paste0(prefix, "_umap_clusters.pdf")),
       p_cluster, width = 8, height = 7)
ggsave(file.path(out_dir, paste0(prefix, "_umap_clusters_split.pdf")),
       p_split, width = 13, height = 6)

# ---- Step 5: write outputs -------------------------------------------------
# Both assays are retained: RNA holds the original expression, integrated the
# batch-corrected matrix used as reference in the RNA-ATAC co-embedding.
saveRDS(integrated, file.path(out_dir, paste0(prefix, ".rds")))

write.table(integrated@meta.data,
            file = file.path(out_dir, paste0(prefix, "_metadata.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)

cluster_composition <- as.data.frame.matrix(
  table(integrated$seurat_clusters, integrated@meta.data[[timepoint_col]])
)
cluster_composition <- cbind(cluster = rownames(cluster_composition),
                             cluster_composition)
write.table(cluster_composition,
            file = file.path(out_dir, paste0(prefix, "_cluster_composition.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(c(
  paste0("rna_file: ", rna_file),
  paste0("timepoint_col: ", timepoint_col),
  paste0("n_cells_sample: ", n_cells_sample),
  paste0("seed: ", seed),
  paste0("n_hvg: ", n_hvg),
  paste0("dims: ", paste(range(dims), collapse = "-")),
  paste0("n_pcs: ", n_pcs),
  paste0("cluster_res: ", cluster_res),
  paste0("cells: ", ncol(integrated)),
  paste0("clusters: ", length(unique(integrated$seurat_clusters)))
), con = file.path(out_dir, "run_parameters.txt"))

capture.output(sessionInfo(), file = file.path(out_dir, "session_info.txt"))

message("written to ", normalizePath(out_dir))
