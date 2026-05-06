library(Mfuzz)
library(Seurat)
library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(Cairo)
#-------------------------------------------------------------------------------
# Step 1: 加载数据
#-------------------------------------------------------------------------------

seurat_obj <- readRDS('path/to/seurat_object.Rds')
Idents(seurat_obj) <- seurat_obj$stage
average <- AverageExpression(seurat_obj, assays = "RNA")
average1 <- average$RNA


#-------------------------------------------------------------------------------
# Step 2: 数据预处理 - 过滤掉不需要的基因
#-------------------------------------------------------------------------------

# 过滤线粒体基因、核糖体基因
# 根据实际情况调整过滤规则
mtgene <- c("ND2","ND1","ATP6","COX1","COX2","ATP8","COX3",
            "ND3","ND4L","ND4","ND5","ND6","CYTB")
rbgene <- rownames(average1)[grep("^RPS|^RPL", rownames(average1))]
# 如果使用 ENSEMBL ID，可以过滤掉（如果需要只保留基因名）
ensgene <- rownames(average1)[grep("^ENS", rownames(average1))]

# 执行过滤
average1_filtered <- average1[!(rownames(average1) %in% c(mtgene, rbgene, ensgene)), ]
cat("过滤后剩余基因:", nrow(average1_filtered), "\n")

# Mfuzz 需要ExpressionSet对象，避免零值
expr_mat <- data.matrix(average1_filtered)
expr_mat <- expr_mat + 0.000001  # 添加伪计数避免零

# 创建ExpressionSet对象
eset <- new("ExpressionSet", exprs = expr_mat)

# 过滤低变异基因，标准化
eset <- filter.std(eset, min.std = 0)
eset <- standardise(eset)

#-------------------------------------------------------------------------------
# Step 3: 参数估计与聚类
#-------------------------------------------------------------------------------

# 估计模糊参数 m
m <- mestimate(eset)
cat("估计的模糊参数 m =", m, "\n")

# 执行 Mfuzz 聚类
set.seed(123)
cl <- mfuzz(eset, c = n_clusters, m = m)

# 查看每个聚类的基因数目
print(table(names(which.max(cl$membership))))

#-------------------------------------------------------------------------------
# Step 4: 提取聚类结果 - 根据隶属度阈值过滤
#-------------------------------------------------------------------------------

membership <- as.data.frame(cl$membership)
membership$max <- apply(membership, 1, max)
membership_sub <- subset(membership, membership$max > min_membership)

# 分配每个基因到其隶属度最高的聚类
n_cols <- ncol(membership_sub)
for (j in 1:nrow(membership_sub)) {
  max_col <- which(membership_sub[j, 1:(n_cols-1)] == membershiphip_sub[j, n_cols])[1]
  membership_sub[j, n_cols] <- paste0("Cluster", colnames(membershiphip_sub)[max_col])
}
colnames(membership_sub)[n_cols] <- "Cluster"
membership_sub$Gene <- rownames(membership_sub)

cat("\n过滤后（隶属度 >", min_membership, "）基因数目分布:\n")
print(table(membership_sub$Cluster))

#-------------------------------------------------------------------------------
# Step 5: 保存聚类结果
#-------------------------------------------------------------------------------

# 保存完整结果
saveRDS(eset, file.path(OUTPUT_DIR, "mfuzz_eset.Rds"))
saveRDS(cl, file.path(OUTPUT_DIR, "mfuzz_clusters.Rds"))
write.csv(membership, file.path(OUTPUT_DIR, "mfuzz_membership_full.csv"), row.names = TRUE)
write.csv(membership_sub, file.path(OUTPUT_DIR, "mfuzz_membership_filtered.csv"), row.names = FALSE)

# 按聚类分别保存基因列表
clusters <- unique(membership_sub$Cluster)
for (i in clusters) {
  genes_i <- membership_sub$Gene[membership_sub$Cluster == i]
  out_file <- file.path(OUTPUT_DIR, paste0(i, "_genes.txt"))
  write.table(genes_i, out_file, sep = "\t", row.names = FALSE,
              col.names = FALSE, quote = FALSE)
}

cat("\n基因列表已按聚类保存到", OUTPUT_DIR, "\n")
#-------------------------------------------------------------------------------
# Step 6: GO 富集分析
#-------------------------------------------------------------------------------

run_go_enrichment <- TRUE

if (run_go_enrichment) {
  cat("\n开始 GO 富集分析...\n")

  if (species == "human") {
    org_db <- org.Hs.eg.db
    key_type <- "SYMBOL"
  } else if (species == "mouse") {
    org_db <- org.Mm.eg.db
    key_type <- "SYMBOL"
  }

  go_enrich_results <- list()

  for (i in clusters) {
    genes_i <- membership_sub$Gene[membership_sub$Cluster == i]
    cat("  处理", i, ":", length(genes_i), "基因\n")

    go <- enrichGO(
      gene = genes_i,
      OrgDb = org_db,
      keyType = key_type,
      ont = "BP",
      pAdjustMethod = "BH",
      qvalueCutoff = 0.05,
      readable = TRUE
    )

    go_enrich_results[[i]] <- go

    # 如果有显著富集结果，绘制点图
    if (!is.null(go) && nrow(go) > 0) {
      p <- dotplot(go, showCategory = 15) +
        scale_color_gradient(low = "blue", high = "red") +
        theme_minimal() +
        theme(
          panel.grid.minor = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, size = 1)
        )

      ggsave(file.path(OUTPUT_DIR, paste0(i, "_GO_dotplot.pdf")),
             p, width = 8, height = 10)
      ggsave(file.path(OUTPUT_DIR, paste0(i, "_GO_dotplot.png")),
             p, width = 8, height = 10, dpi = 300)

      # 保存表格
      write.csv(go@result, file.path(OUTPUT_DIR, paste0(i, "_GO_enrichment.csv")),
                row.names = FALSE)
    }
  }

  saveRDS(go_enrich_results, file.path(OUTPUT_DIR, "go_enrich_results.Rds"))
  cat("GO 富集分析完成\n")
}
