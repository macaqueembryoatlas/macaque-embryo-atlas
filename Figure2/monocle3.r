library(monocle3)
library(Seurat)
library(dplyr)
library(Matrix)
library(ggplot2)

#-------------------------------------------------------------------------------
# Step 1: 从 Seurat 对象构建 Monocle3 CDS 对象
#-------------------------------------------------------------------------------
# 构建 cell_data_set (CDS) 对象
cell_metadata <- tel@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(data))
rownames(gene_annotation) <- rownames(data)

cds <- new_cell_data_set(data,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)

#-------------------------------------------------------------------------------
# Step 2: 预处理和降维
#-------------------------------------------------------------------------------

# 预处理
cds <- preprocess_cds(cds, num_dim = 50)
cds <- reduce_dimension(cds, preprocess_method = "PCA")

# 导入 Seurat 已计算好的 UMAP 坐标
# 保持与整合分析一致的可视化结果
cds.embed <- cds@int_colData$reducedDims$UMAP
int.embed <- Embeddings(tel, reduction = "umap")
int.embed <- int.embed[rownames(cds.embed), ]
cds@int_colData$reducedDims$UMAP <- int.embed

rm(cds.embed, int.embed)
gc()

#-------------------------------------------------------------------------------
# Step 3: 学习发育轨迹
#-------------------------------------------------------------------------------

cds <- cluster_cells(cds)
cds <- learn_graph(cds)
colData(cds)$seurat_clusters <- as.character(colData(cds)$seurat_clusters)

# 绘制初始聚类结果
p1 <- plot_cells(cds,
                 color_cells_by = "seurat_clusters",
                 label_cell_groups = FALSE,
                 label_leaves = TRUE,
                 label_branch_points = TRUE,
                 graph_label_size = 1.5)
ggsave("01_clusters_trajectory.pdf", p1, width = 10, height = 8)

#-------------------------------------------------------------------------------
# Step 4: 从 RG (放射状胶质) 开始排序细胞
#-------------------------------------------------------------------------------

# 选择根节点 - RG_1 作为发育起点
cell_ids <- which(cds$celltype_f == 'RG_1')
closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
root_pr_nodes <- igraph::V(principal_graph(cds)[["UMAP"]])$name[
  as.numeric(names(which.max(table(closest_vertex[cell_ids, ]))))
]

# 排序细胞计算伪时间
cds <- order_cells(cds, root_pr_nodes = root_pr_nodes)

# 绘制伪时间结果
p2 <- plot_cells(cds,
                 color_cells_by = "pseudotime",
                 label_cell_groups = FALSE,
                 label_leaves = FALSE,
                 label_branch_points = FALSE,
                 graph_label_size = 1.5,
                 show_trajectory_graph = FALSE)
ggsave("02_pseudotime_umap.pdf", p2, width = 10, height = 8)

