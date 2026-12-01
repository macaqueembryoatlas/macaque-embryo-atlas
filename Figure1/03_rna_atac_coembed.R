# =============================================================================
# RNA-ATAC co-embedding.
#
# The annotated scRNA-seq reference and the scATAC-seq query are reduced with
# Seurat and Signac, aligned with CCA anchors on gene features, and merged into
# one embedding:
#   1) ATAC: TF-IDF, LSI, UMAP, gene activity as the ATAC-side expression proxy;
#   2) CCA anchors on shared genes, transfer of RNA cell-type labels to ATAC;
#   3) imputation of the RNA expression matrix onto the ATAC cells;
#   4) merge, joint PCA / UMAP / graph clustering.
#
# The RNA side is the integrated object written by 02_rna_timepoint_integration.R.
#
# R >= 4.1 | Seurat >= 4.3 (v4 and v5) | Signac | ggplot2
# =============================================================================

# ---- Parameters -------------------------------------------------------------
rna_file       <- "path/to/rna_integrated.rds"  # output of step 02
peak_file      <- "path/to/peaks_matrix.rds"    # peak x cell sparse counts
activity_file  <- "path/to/gene_activity.rds"   # gene x cell gene activity
atac_meta_file <- NA                            # optional ATAC metadata, NA to skip

rna_assay    <- "integrated"   # assay used as the RNA reference
label_col    <- "celltype"     # RNA column holding the labels to transfer
modality_col <- "modality"     # new column tagging RNA / ATAC

lsi_dims      <- 2:30          # LSI 1 tracks depth and is excluded
anchor_k      <- 20
weight_dims   <- 2:30
pca_dims      <- 1:30
umap_min_dist <- 0.03
resolution    <- 1
seed          <- 0

out_dir <- "output"
prefix  <- "coembed"

# ---- Setup ------------------------------------------------------------------
library(Seurat)
library(Signac)
library(ggplot2)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(seed)

# Seurat v5 moved assay data from slots to layers and splits layers after merge.
get_data <- function(object, assay, layer = "data") {
  if (inherits(object[[assay]], "Assay5")) {
    LayerData(object, assay = assay, layer = layer)
  } else {
    GetAssayData(object, assay = assay, slot = layer)
  }
}
seurat_v5 <- function() utils::packageVersion("Seurat") >= "5.0.0"

message("Seurat ", packageVersion("Seurat"), " / Signac ", packageVersion("Signac"))

# ---- Step 1: RNA reference -------------------------------------------------
rna <- readRDS(rna_file)
stopifnot(inherits(rna, "Seurat"))

if (!rna_assay %in% names(rna@assays)) {
  stop("assay '", rna_assay, "' not found; available: ",
       paste(names(rna@assays), collapse = ", "))
}
if (!label_col %in% colnames(rna@meta.data)) {
  stop("metadata column '", label_col, "' not found; available: ",
       paste(colnames(rna@meta.data), collapse = ", "))
}

DefaultAssay(rna) <- rna_assay

rna[[modality_col]] <- "RNA"
rna[["rna_label"]]  <- rna[[label_col]]

features <- VariableFeatures(rna)
if (length(features) == 0) features <- rownames(rna[[rna_assay]])

dim(rna)
length(features)

# ---- Step 2: ATAC object and LSI -------------------------------------------
peaks <- readRDS(peak_file)
atac <- CreateSeuratObject(counts = peaks, assay = "ATAC")
rm(peaks)

atac <- RunTFIDF(atac)
atac <- FindTopFeatures(atac, min.cutoff = "q0")
atac <- RunSVD(atac)

atac <- RunUMAP(atac,
                reduction      = "lsi",
                dims           = lsi_dims,
                reduction.name = "umap.atac",
                reduction.key  = "atacUMAP_")

atac

# ---- Step 3: gene activity and metadata ------------------------------------
activity <- readRDS(activity_file)

common_cells <- intersect(colnames(atac), colnames(activity))
if (length(common_cells) == 0) stop("no shared cell names between peaks and activity")
if (length(common_cells) < ncol(atac)) {
  message("dropping ", ncol(atac) - length(common_cells),
          " ATAC cells without gene activity")
}
atac <- subset(atac, cells = common_cells)
activity <- activity[, common_cells, drop = FALSE]

# Gene activity serves as the ATAC-side expression proxy for anchoring.
atac[["ACTIVITY"]] <- CreateAssayObject(counts = activity)
rm(activity)
DefaultAssay(atac) <- "ACTIVITY"
atac <- NormalizeData(atac)
atac <- ScaleData(atac, features = rownames(atac))

if (!is.na(atac_meta_file) && file.exists(atac_meta_file)) {
  atac_meta <- readRDS(atac_meta_file)
  atac_meta <- atac_meta[intersect(rownames(atac_meta), colnames(atac)), , drop = FALSE]
  atac <- AddMetaData(atac, metadata = atac_meta)
}

atac[[modality_col]] <- "ATAC"

dim(atac)

# ---- Step 4: cross-modality anchors ---------------------------------------
anchors <- FindTransferAnchors(
  reference       = rna,
  query           = atac,
  features        = features,
  reference.assay = rna_assay,
  query.assay     = "ACTIVITY",
  reduction       = "cca",
  k.anchor        = anchor_k
)

ncol(anchors)

# ---- Step 5: label transfer ------------------------------------------------
predictions <- TransferData(
  anchorset        = anchors,
  refdata          = rna[[label_col]],
  weight.reduction = "lsi",
  dims             = weight_dims
)

atac <- AddMetaData(atac, metadata = predictions)

# Fraction of ATAC cells with prediction.score.max > 0.5.
mean(predictions$prediction.score.max > 0.5)

table(predictions$predicted.id)

# ---- Step 6: expression imputation -----------------------------------------
refdata <- get_data(rna, rna_assay, "data")[features, , drop = FALSE]

imputation <- TransferData(
  anchorset        = anchors,
  refdata          = refdata,
  weight.reduction = "lsi",
  dims             = weight_dims
)

# The imputed matrix is written into the assay name of the RNA reference, so
# after merging one assay holds real RNA values and imputed ATAC values.
atac[[rna_assay]] <- imputation

dim(atac[[rna_assay]])

# ---- Step 7: merge and joint embedding -------------------------------------
coembed <- merge(x = rna, y = atac)

if (seurat_v5()) coembed <- JoinLayers(coembed)

DefaultAssay(coembed) <- rna_assay

# do.scale = FALSE centres without rescaling, so imputed values are not stretched.
coembed <- ScaleData(coembed,
                     assay    = rna_assay,
                     features = features,
                     do.scale = FALSE)

coembed <- RunPCA(coembed,
                  assay    = rna_assay,
                  features = features,
                  verbose  = FALSE)

coembed <- RunUMAP(coembed,
                   reduction = "pca",
                   dims      = pca_dims,
                   min.dist  = umap_min_dist)

coembed <- FindNeighbors(coembed, reduction = "pca", dims = pca_dims)
coembed <- FindClusters(coembed, resolution = resolution)

# RNA cells keep their annotation, ATAC cells take the transferred label.
coembed[[label_col]] <- ifelse(coembed[[modality_col]] == "ATAC",
                               coembed[["predicted.id"]],
                               coembed[["rna_label"]])

table(coembed[[modality_col]])
table(coembed[[label_col]], coembed[[modality_col]])

# ---- Step 8: figures -------------------------------------------------------
p1 <- DimPlot(coembed, group.by = modality_col) +
  ggtitle("Joint embedding: modality")

p2 <- DimPlot(coembed, group.by = label_col, label = TRUE, repel = TRUE) +
  ggtitle("Joint embedding: cell type")

p3 <- DimPlot(coembed, group.by = label_col, split.by = modality_col) +
  NoLegend() +
  ggtitle("Joint embedding: cell type, split by modality")

p1
p2
p3

ggsave(file.path(out_dir, paste0(prefix, "_umap_modality.pdf")), p1, width = 7, height = 6)
ggsave(file.path(out_dir, paste0(prefix, "_umap_celltype.pdf")), p2, width = 8, height = 7)
ggsave(file.path(out_dir, paste0(prefix, "_umap_celltype_split.pdf")), p3, width = 13, height = 6)

# ---- Step 9: outputs -------------------------------------------------------
saveRDS(coembed, file.path(out_dir, paste0(prefix, ".rds")))

write.table(coembed@meta.data,
            file = file.path(out_dir, paste0(prefix, "_metadata.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)

write.table(predictions,
            file = file.path(out_dir, paste0(prefix, "_predictions.tsv")),
            sep = "\t", quote = FALSE, col.names = NA)

writeLines(c(
  paste0("rna_file: ", rna_file),
  paste0("peak_file: ", peak_file),
  paste0("activity_file: ", activity_file),
  paste0("rna_assay: ", rna_assay),
  paste0("label_col: ", label_col),
  paste0("lsi_dims: ", paste(range(lsi_dims), collapse = "-")),
  paste0("anchor_k: ", anchor_k),
  paste0("weight_dims: ", paste(range(weight_dims), collapse = "-")),
  paste0("pca_dims: ", paste(range(pca_dims), collapse = "-")),
  paste0("umap_min_dist: ", umap_min_dist),
  paste0("resolution: ", resolution),
  paste0("seed: ", seed),
  paste0("cells_RNA: ", sum(coembed[[modality_col]] == "RNA")),
  paste0("cells_ATAC: ", sum(coembed[[modality_col]] == "ATAC")),
  paste0("frac_prediction_score_gt_0.5: ",
         round(mean(predictions$prediction.score.max > 0.5), 3))
), con = file.path(out_dir, "run_parameters.txt"))

capture.output(sessionInfo(), file = file.path(out_dir, "session_info.txt"))

message("written to ", normalizePath(out_dir))
