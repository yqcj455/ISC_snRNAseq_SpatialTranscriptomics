library(ggplot2)
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(grid)
library(circlize)
library(reshape2)  # 用于数据转换
library(patchwork)
library(gridExtra)
library(SeuratDisk)
library(Seurat)
library(patchwork)  # 用于拼图
library(readxl)
library(writexl)
library(data.table)
#LoadLoom路径不能有中文，不然报错
##直接h5ad转换成h5seurat 
##overwrite参数：覆盖源文件
path="G:/E-disk/E-disk3/SY_RL/RL_snRNA/Workdir_v5/2.Scanpy"
setwd(path)
#### epi ####
name=paste0(path,"/SY_RL_all_epi_")
Convert(paste0(name,"afterpathway.h5ad"), dest = "h5seurat", overwrite = T)
scRNA_harmony <- LoadH5Seurat(paste0(name,"afterpathway.h5seurat"),meta.data = F,misc=F)
# sc <- LoadH5Seurat(paste0(name,"afterumap.h5seurat"),meta.data = T,misc=F)这样会报错
#手动导入自己的meta文件（见adata.obs.to_csv(name+"adata_obs_infor.csv",index=True)）
meta=fread(paste0(name,"afterpathway_obs_infor.csv"),header = T,sep = ",")

# 将每一列添加到sc_new对象的元数据中
for (col in colnames(meta)) {
  scRNA_harmony@meta.data[[col]] <- meta[[col]]
}
scRNA_harmony=scRNA_harmony
#### Monocle3 ####
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library(monocle3)
library(SingleR)
library(SeuratDisk)
#LoadLoom路径不能有中文，不然报错
library(ggpubr)
library(ggplot2)
library(patchwork)  # 用于拼图
library(dplyr)
library(readxl)
library(data.table)
#LoadLoom路径不能有中文，不然报错
##直接h5ad转换成h5seurat 
##overwrite参数：覆盖源文件
name="G:/E-disk/E-disk3/SY_RL/RL_snRNA/Workdir_v5/9.Trace/Monocle3/SY_RL_all_epi_"
data <- GetAssayData(scRNA_harmony, assay = 'RNA', slot = 'counts')
cell_metadata <- scRNA_harmony@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(data))
rownames(gene_annotation) <- rownames(data)
cds <- new_cell_data_set(data,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)
#monocle3的这个preprocess_cds可以包括标准化，寻找高变基因，归一化，PCA降维
cds <- preprocess_cds(cds, num_dim = 50)
reducedDim(cds, "UMAP") <- Embeddings(scRNA_harmony, "umap")
#轨迹学习
cds = cluster_cells(cds, cluster_method = 'louvain')
plot_cells(cds)
#下面一步时间长，20000个细胞10分钟
#use_partition = TRUE 表示 在学习图结构时，使用预先计算的图的分区（graph partition）结果来辅助构建轨迹。
#换句话说，它会利用图的连通区域信息来帮助判断哪些细胞属于同一个子图，从而避免在不相关的细胞群之间建立连接。
mycds1 = learn_graph(cds, use_partition=T, verbose=T, learn_graph_control=list(
  minimal_branch_len=10, ##在图修剪过程中要保留的分支直径路径的最小长度。默认值是10。
  euclidean_distance_ratio= 1#生成树中两个末端节点的欧氏距离与生成树上允许连接的任何连接点之间的最大距离之比。默认值为1
)) 
celltype_colormap=c("#1F78B4",'#D62728',"#F58768","#674698",  "#5FBBA2","#F4CB4C")
p <- plot_cells(mycds1,
                color_cells_by = 'epi_Cluster',
                label_groups_by_cluster=FALSE,
                label_leaves=FALSE,
                label_branch_points=FALSE,
                label_cell_groups = FALSE,
                cell_size=0.8,
                trajectory_graph_color='#4E4740',
                trajectory_graph_segment_size = 1)

# 添加自定义颜色
p2= p + scale_color_manual(values = celltype_colormap[1:6])
ggsave(paste0(name,"epi_Cluster_monocle3.pdf"),p2,width = 7.2, height = 6)

mycds1_ordered <- order_cells(mycds1) #自定义起始点
colData(mycds1_ordered)$pseudotime <- pseudotime(mycds1_ordered)
scRNA_harmony$pseudotime <- pseudotime(mycds1_ordered)
p3=plot_cells(mycds1_ordered, label_cell_groups = F,
              color_cells_by ="pseudotime",
              label_branch_points = F,
              label_roots =F,
              label_leaves =F,
              graph_label_size = 0,
              cell_size=0.8,
              trajectory_graph_color='#4E4740',
              trajectory_graph_segment_size = 1)
ggsave(paste0(name,"pseudotime_monocle3_2.pdf"),p3,width = 7.2, height = 6)
save(mycds1_ordered,file=paste0(name,"mycds1_afterpse1.rda"))

# Genes=c()
# #这一步运行时间长
# pdf(paste0(name,"key_genes_monocle_trajectory_plot.pdf"),width = 12,height = 9)
# plot_genes_in_pseudotime(mycds1[Genes,],
#                          min_expr=0, ncol = 4)
# dev.off()
# pdf(paste0(name,"key_genes_monocle_trajectory_plot_celltype.pdf"),width = 12,height = 9)
# plot_genes_in_pseudotime(mycds1[Genes,],
#                          color_cells_by="epi_Cluster",
#                          min_expr=0, ncol = 4)+ scale_color_manual(values = celltype_colormap)
# dev.off()

mycds2=mycds1
mycds2_sub1 <- choose_graph_segments(mycds2, clear_cds = F, return_list = T)
colData(mycds2)$chosen<-"Unchosen"
colData(mycds2)$chosen[colnames(mycds2) %in% mycds2_sub1$cells]<-"Chosen"
p4<-plot_cells(mycds2,
               color_cells_by = "chosen",
               label_groups_by_cluster=FALSE,
               label_cell_groups = F,
               label_leaves=FALSE,
               label_branch_points=FALSE,
               group_label_size = 5,trajectory_graph_segment_size= 0.5)+scale_color_manual(values=c("purple","grey"))
ggsave(paste0(name,"path1_monocle3.pdf"),p4,width = 7.2, height = 6)

# mycds3=mycds1
# mycds2_sub2 <- choose_graph_segments(mycds3, clear_cds = F, return_list = T)
# colData(mycds3)$chosen<-"Unchosen"
# colData(mycds3)$chosen[colnames(mycds3) %in% mycds2_sub2$cells]<-"Chosen"
# p5<-plot_cells(mycds3,
#                color_cells_by = "chosen",
#                label_groups_by_cluster=FALSE,
#                label_cell_groups = F,
#                label_leaves=FALSE,
#                label_branch_points=FALSE,
#                group_label_size = 5,trajectory_graph_segment_size= 0.5)+scale_color_manual(values=c("purple","grey"))
# ggsave(paste0(name,"path2_monocle3.pdf"),p5,width = 7.2, height = 6)

save(mycds1,mycds1_ordered,mycds2_sub1,file=paste0(name,"mycds_all.rda"))

iCAF_score=c("IL6", "PDGFRA", "CFD", "PLA2G2A", "HAS1", "CXCL2", "CCL2", "CLU", "EMP1", "LMNA")
myCAF_score=c("TAGLN", "ACTA2", "MMP11", "PDGFRB", "HOPX", "POSTN")
feature <- list(iCAF_score=iCAF_score,
                myCAF_score=myCAF_score)
Genesets=c("iCAF_score","myCAF_score")

cds_subset1 <- subset(scRNA_harmony,cells=mycds2_sub1[["cells"]])
cds_subset1$path<-"Path 1"
cds_subset1$pseudotime <- (cds_subset1$pseudotime-min(cds_subset1$pseudotime))/(max(cds_subset1$pseudotime)-min(cds_subset1$pseudotime))

cds_subset2 <- subset(scRNA_harmony,cells=mycds2_sub2[["cells"]])
cds_subset2 <- AddModuleScore(cds_subset2,features = feature,name=Genesets)
cds_subset2$path<-"Path 2"
cds_subset2$pseudotime <- (cds_subset2$pseudotime-min(cds_subset2$pseudotime))/(max(cds_subset2$pseudotime)-min(cds_subset2$pseudotime))

cds_subset<-merge(cds_subset1,cds_subset2)
Data_path=as.data.frame(cds_subset@meta.data)
colnames(Data_path)[(ncol(Data_path)-2):(ncol(Data_path)-1)]=Genesets
#Data_path$pseudotime <- (cds_subset$pseudotime-min(cds_subset$pseudotime))/(max(cds_subset$pseudotime)-min(cds_subset$pseudotime))

for(i in (ncol(Data_path)-2):(ncol(Data_path)-1)){
  p <- ggplot(Data_path) +
    stat_smooth(aes_string(x = "pseudotime", y = colnames(Data_path)[i],color="path"),method = "lm", formula = y ~ poly(x, 3),se=TRUE)+
    theme_classic()
  ggsave(paste0(name,colnames(Data_path)[i],".pdf"), p, height=4, width=6, dpi=600)
}

# gene_fits <- fit_models(mycds1_ordered, model_formula_str = "~epi_Cluster")
# fit_coefs <- coefficient_table(gene_fits)
# epi_Cluster_terms <- fit_coefs %>% filter(term == "epi_Cluster")
# epi_Cluster_terms2= epi_Cluster_terms %>% filter (q_value < 0.05) %>%
#   select(gene_short_name, term, q_value, estimate)
genes <- graph_test(mycds1_ordered, neighbor_graph="principal_graph", cores=10)
top10 <- genes %>% top_n(n=10, morans_I) %>%
  pull(gene_short_name) %>% as.character()
save(genes,file="SY_RL_epi_epi_monocle3_genes.Rdata")
library(ComplexHeatmap)
library(RColorBrewer)
library(tidyverse)
library(circlize)
genes <- graph_test(mycds1_ordered, neighbor_graph="principal_graph", cores=10) #半小时左右
write.table(genes,file="SY_RL_Monocle3_genes.csv",sep = ',',quote = F)
###提取差异基因
deg1 <- read.csv('SY_RL_Monocle3_genes.csv' , header=T)
genes1 <- deg1 %>% filter(q_value < 0.01, morans_I > 0.15) %>%  # 显著 + 高相关性
  arrange(desc(morans_I)) %>% 
  pull(gene_short_name)

###对矩阵行列重新排序
matrix_ori1 <- exprs(mycds1_ordered)[match(genes1, rownames(rowData(mycds1_ordered))), order(pseudotime(mycds1_ordered))]
###样条平滑、标准化
matrix1 <- t(apply(matrix_ori1,1,function(x){smooth.spline(x, df=3)$y})) #时间太长，15分钟
matrix1 <- t(apply(matrix1,1,function(x){(x-mean(x))/sd(x)})) #半分钟

rownames(matrix1) <- rownames(matrix_ori1)
colnames(matrix1) <- colnames(matrix_ori1)
save(matrix1,file="SY_RL_Monocle3_Matrix.Rda")
###定义色板
cols <- c("#1F78B4",'#D62728',"#F58768","#674698",  "#5FBBA2","#F4CB4C")
custom_order <- c("MP1", "MP2", "MP3", "MP4", "MP5","MP6")
# 绘制重新排序后的维度图
celltype_colormap <- setNames(as.list(cols), custom_order)
table(scRNA_harmony$epi_Cluster)
scRNA_harmony$epi_Cluster <- factor(scRNA_harmony$epi_Cluster, levels = custom_order)
names(cols) <- levels(factor(scRNA_harmony$epi_Cluster))

###增加列注释信息
meta <- scRNA_harmony@meta.data %>% rownames_to_column(var = "CellID")
cell_anno <- data.frame(cell = colnames(matrix1)) %>%
  left_join(., meta, by=c("cell" = "CellID")) %>%
  column_to_rownames(var = "cell")
ha1 <- HeatmapAnnotation(CellTypes = cell_anno$epi_Cluster,
                         col = list(CellTypes = cols))


#### 单独做趋势####
# 1. 提取 Path 1 和 Path 2 各自的 CDS 对象
# ==========================================================
# Monocle 3 路径热图完整代码 (Path 1: Epi_c03 -> c02 -> c04)
#### Path1 ####
library(monocle3)
library(ComplexHeatmap)
library(RColorBrewer)
library(tidyverse)
library(circlize)
library(magrittr)

# 1. 严格筛选 Path 1 的细胞 (Epi_c03 -> Epi_c02 -> Epi_c04)
target_clusters <- c("Epi_01", "Epi_03", "Epi_04","Epi_05")
path1_cells_id <- colnames(mycds1_ordered)[colData(mycds1_ordered)$epi_Cluster %in% target_clusters]
cds_path1 <- mycds1_ordered[, path1_cells_id]

# 2. 差异基因检测 (Graph Test)
# 注意：Windows下 cores 建议设为 1，Linux/Mac 可设高
pr_res_path1 <- graph_test(cds_path1, neighbor_graph="principal_graph", cores=16)
save(pr_res_path1,file="RL_snRNA_epi_Path1_genes.Rda")
# 筛选显著基因
genes1 <- pr_res_path1 %>% 
  filter(q_value < 0.05, morans_I > 0.1) %>%  
  arrange(desc(morans_I)) %>% 
  pull(gene_short_name)
xenium_genes=read.csv("G:/E-disk/E-disk3/TJW_Meta2/Xenium_5000_features.tsv",sep="\t")[,1]
same=intersect(xenium_genes,genes1)
genes1=same #如果是直接导入已知的Celltype则为scRNA_harmony=sc_new
# 3. 提取原始表达矩阵并按伪时间排序
pt_order <- order(pseudotime(cds_path1))
matrix_ori1 <- as.matrix(exprs(cds_path1)[genes1, pt_order])

# 4. 构建 100-Bin 平滑矩阵 (解决性能与对齐问题)
get_smoothed_mat_fast <- function(mat, n_bins = 100) {
  n_cells <- ncol(mat)
  bins <- cut(1:n_cells, breaks = n_bins, labels = FALSE)
  # 计算 Bin 均值
  mat_bin <- t(apply(mat, 1, function(x) {
    tapply(x, bins, mean)
  }))
  # 样条平滑
  mat_smoothed <- t(apply(mat_bin, 1, function(x) {
    smooth.spline(x, df = 3)$y
  }))
  return(mat_smoothed)
}

message("正在计算平滑矩阵...")
matrix1 <- get_smoothed_mat_fast(matrix_ori1, n_bins = 100)

# 5. Z-score 标准化
matrix1 <- t(apply(matrix1, 1, function(x) { (x - mean(x)) / sd(x) }))
rownames(matrix1) <- genes1

# 6. 计算瀑布流排序 (Waterfall Order)
# 找到每个基因表达峰值所在的 Bin 位置
gene_peak_pos <- apply(matrix1, 1, which.max)
matrix1_waterfall <- matrix1[order(gene_peak_pos), ]

# 7. 准备注释信息 (Annotation)
# 对应 100 个 Bin 的 Cluster 标签

cluster_full <- colData(cds_path1)$epi_Cluster[pt_order]
ha_col = HeatmapAnnotation(
  Cluster = cluster_full[seq(1, length(cluster_full), length.out = 100)],
  col = list(Cluster = c("Epi_01"="#1F78B4", "Epi_03"="#F58768", "Epi_04"="#674698", "Epi_05"= "#5FBBA2")),
  show_legend = TRUE,
  annotation_name_side = "left"
)

# 准备右侧要显示的特定基因标签 (展示 Moran's I 前 30 个)
genes_to_show <- head(rownames(matrix1_waterfall), 30) 
row_anno = rowAnnotation(
  mark = anno_mark(at = match(genes_to_show, rownames(matrix1_waterfall)), 
                   labels = genes_to_show,
                   labels_gp = gpar(fontsize = 7, fontface = "italic"))
)

# 8. 最终绘图与保存
# 如果报错“无法打开文件”，请先执行 dev.off()
while (!is.null(dev.list())) dev.off() 

pdf("SY_RL_Waterfall_Final2.pdf", width = 6, height = 9)
ht <- Heatmap(
  matrix1_waterfall,
  name = "z-score",
  col = colorRamp2(seq(-2, 2, length = 11), rev(brewer.pal(11, "Spectral"))),
  
  # 列：伪时间顺序 (Start -> End)
  cluster_columns = FALSE, 
  top_annotation = ha_col,
  column_title = "Path 1: Epi_04 -> Epi_05 -> Epi_01 -> Epi_03",
  
  # 行：瀑布流逻辑
  cluster_rows = FALSE, 
  row_title = "Module %s",
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  
  # 标签与样式
  show_row_names = FALSE, 
  right_annotation = row_anno, # 关键基因编号显示在右侧
  show_column_names = FALSE,
  use_raster = TRUE,
  raster_quality = 5,
  border = TRUE
)
draw(ht, merge_legend = TRUE)
dev.off()
library(factoextra)
fviz_nbclust(matrix1_waterfall, kmeans, method = "wss") +
  geom_vline(xintercept = 4, linetype = 2) +
  labs(subtitle = "Elbow method")

km1 <- kmeans( matrix1_waterfall, 3)
pdf("SY_RL_Waterfall_Final_k3_v4.pdf", width = 6, height = 9)
p2 <- Heatmap(
  matrix1_waterfall,
  name = "z-score",
  col = colorRamp2(seq(from=-2,to=2,length=11),rev(brewer.pal(11, "Spectral"))),
  show_row_names = FALSE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 4),
  split = factor(km1$cluster, levels = c(4,1,3,2)),
  row_title_rot = 90,
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  top_annotation = ha_col,
  use_raster = TRUE,
  border = TRUE
)
print(p2)
dev.off()

library(data.table)

tfs <- fread("hs_hgnc_tfs.txt", header = FALSE)
tfs <- unique(tfs$V1)

###添加行注释
km_tfs <- rownames(matrix1_waterfall)[rownames(matrix1_waterfall) %in% tfs]
row_anno1 <- rowAnnotation(foo = anno_mark(at = match(km_tfs, rownames(matrix1_waterfall)),
                                           labels = rownames(matrix1_waterfall)[match(km_tfs, rownames(matrix1_waterfall))]),
                           gp=gpar(fontsize = 4))
pdf("SY_RL_Waterfall_Final_k3_v5.pdf", width = 8, height = 9)
p3 <- Heatmap(
  matrix1_waterfall,
  name = "z-score",
  col = colorRamp2(seq(from=-2,to=2,length=11),rev(brewer.pal(11, "Spectral"))),
  show_row_names = FALSE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 4),
  split = factor(km1$cluster, levels = c(4,1,3,2)),
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  top_annotation = ha_col,
  right_annotation = row_anno1,
  use_raster = TRUE,
  border = TRUE
)
print(p3)
dev.off()

#### Path2 ####
# 1. 严格筛选 Path 1 的细胞 (Epi_c03 -> Epi_c02 -> Epi_c04)
target_clusters <- c("Epi_01", "Epi_03", "Epi_05")
path2_cells_id <- colnames(mycds1_ordered)[colData(mycds1_ordered)$epi_Cluster %in% target_clusters]
cds_path2 <- mycds1_ordered[, path2_cells_id]

# 2. 差异基因检测 (Graph Test)
# 注意：Windows下 cores 建议设为 1，Linux/Mac 可设高
pr_res_path2 <- graph_test(cds_path2, neighbor_graph="principal_graph", cores=16)
save(pr_res_path2,file="SY_RL_Path2_genes.Rda")
# 筛选显著基因
genes2 <- pr_res_path2 %>% 
  filter(q_value < 0.05, morans_I > 0.1) %>%  
  arrange(desc(morans_I)) %>% 
  pull(gene_short_name)

# 3. 提取原始表达矩阵并按伪时间排序
pt_order <- order(pseudotime(cds_path2))
matrix_ori1 <- as.matrix(exprs(cds_path2)[genes2, pt_order])

# 4. 构建 100-Bin 平滑矩阵 (解决性能与对齐问题)
get_smoothed_mat_fast <- function(mat, n_bins = 100) {
  n_cells <- ncol(mat)
  bins <- cut(1:n_cells, breaks = n_bins, labels = FALSE)
  # 计算 Bin 均值
  mat_bin <- t(apply(mat, 1, function(x) {
    tapply(x, bins, mean)
  }))
  # 样条平滑
  mat_smoothed <- t(apply(mat_bin, 1, function(x) {
    smooth.spline(x, df = 3)$y
  }))
  return(mat_smoothed)
}

message("正在计算平滑矩阵...")
matrix2 <- get_smoothed_mat_fast(matrix_ori1, n_bins = 100)

# 5. Z-score 标准化
matrix2 <- t(apply(matrix2, 1, function(x) { (x - mean(x)) / sd(x) }))
rownames(matrix2) <- genes2

# 6. 计算瀑布流排序 (Waterfall Order)
# 找到每个基因表达峰值所在的 Bin 位置
gene_peak_pos <- apply(matrix2, 1, which.max)
matrix2_waterfall <- matrix2[order(gene_peak_pos), ]

# 7. 准备注释信息 (Annotation)
# 对应 100 个 Bin 的 Cluster 标签
cluster_full <- colData(cds_path2)$epi_Cluster[pt_order]
ha_col = HeatmapAnnotation(
  Cluster = cluster_full[seq(1, length(cluster_full), length.out = 100)],
  col = list(Cluster = c("Epi_01"="#1F78B4", "Epi_03"="#F58768", "Epi_05"= "#5FBBA2")),
  show_legend = TRUE,
  annotation_name_side = "left"
)

# 准备右侧要显示的特定基因标签 (展示 Moran's I 前 30 个)
genes_to_show <- head(rownames(matrix2_waterfall), 30) 
row_anno = rowAnnotation(
  mark = anno_mark(at = match(genes_to_show, rownames(matrix2_waterfall)), 
                   labels = genes_to_show,
                   labels_gp = gpar(fontsize = 7, fontface = "italic"))
)

# 8. 最终绘图与保存
# 如果报错“无法打开文件”，请先执行 dev.off()
while (!is.null(dev.list())) dev.off() 

pdf("SY_RL_Path2_Waterfall_Final.pdf", width = 6, height = 9)
ht <- Heatmap(
  matrix2_waterfall,
  name = "z-score",
  col = colorRamp2(seq(-2, 2, length = 11), rev(brewer.pal(11, "Spectral"))),
  
  # 列：伪时间顺序 (Start -> End)
  cluster_columns = FALSE, 
  top_annotation = ha_col,
  column_title = "Path 1: Epi_05 -> Epi_01 -> Epi_03",
  
  # 行：瀑布流逻辑
  cluster_rows = FALSE, 
  row_title = "Module %s",
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  
  # 标签与样式
  show_row_names = FALSE, 
  right_annotation = row_anno, # 关键基因编号显示在右侧
  show_column_names = FALSE,
  use_raster = TRUE,
  raster_quality = 5,
  border = TRUE
)
draw(ht, merge_legend = TRUE)
dev.off()
library(factoextra)
fviz_nbclust(matrix2_waterfall, kmeans, method = "wss") +
  geom_vline(xintercept = 4, linetype = 2) +
  labs(subtitle = "Elbow method")

km1 <- kmeans( matrix2_waterfall, 3)
pdf("SY_RL_Path2_Waterfall_Final_k3_v2.pdf", width = 6, height = 9)
p2 <- Heatmap(
  matrix2_waterfall,
  name = "z-score",
  col = colorRamp2(seq(from=-2,to=2,length=11),rev(brewer.pal(11, "Spectral"))),
  show_row_names = FALSE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 4),
  split = factor(km1$cluster, levels = c(2,3,1,4)),
  row_title_rot = 90,
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  top_annotation = ha_col,
  use_raster = TRUE,
  border = TRUE
)
print(p2)
dev.off()

library(data.table)

tfs <- fread("hs_hgnc_tfs.txt", header = FALSE)
tfs <- unique(tfs$V1)

###添加行注释
km_tfs <- rownames(matrix2_waterfall)[rownames(matrix2_waterfall) %in% tfs]
row_anno1 <- rowAnnotation(foo = anno_mark(at = match(km_tfs, rownames(matrix2_waterfall)),
                                           labels = rownames(matrix2_waterfall)[match(km_tfs, rownames(matrix2_waterfall))]),
                           gp=gpar(fontsize = 4))
pdf("SY_RL_Path2_Waterfall_Final_k3_TFs.pdf", width = 8, height = 9)
p3 <- Heatmap(
  matrix2_waterfall,
  name = "z-score",
  col = colorRamp2(seq(from=-2,to=2,length=11),rev(brewer.pal(11, "Spectral"))),
  show_row_names = FALSE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 4),
  split = factor(km1$cluster, levels = c(1,2,3,4)),
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,
  cluster_columns = FALSE,
  top_annotation = ha_col,
  right_annotation = row_anno1,
  use_raster = TRUE,
  border = TRUE
)
print(p3)
dev.off()