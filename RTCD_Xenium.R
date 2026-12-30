#### 单细胞参考 ####
# 引用单细胞参考数据目录
library(SeuratDisk)
library(Seurat)
#LoadLoom路径不能有中文，不然报错
##直接h5ad转换成h5seurat 
##overwrite参数：覆盖源文件
refdir <- "G:/E-disk/E-disk3/SY_RL/RL_snRNA/Workdir_v5/2.Scanpy"
name=paste0(refdir,"/SY_RL_all_")
Convert(paste0(name,"afternewtype_raw.h5ad"), dest = "h5seurat", overwrite = T)
sc_new <- LoadH5Seurat(paste0(name,"afternewtype_raw.h5seurat"),meta.data = F,misc=F)
# sc <- LoadH5Seurat(paste0(name,"afterumap.h5seurat"),meta.data = T,misc=F)这样会报错
#手动导入自己的meta文件（见adata.obs.to_csv(name+"adata_obs_infor.csv",index=True)）
meta=read.table(paste0(name,"afternewtype_raw_obs_infor.csv"),header = T,sep = ",")
# 将每一列添加到sc_new对象的元数据中
for (col in colnames(meta)) {
  sc_new@meta.data[[col]] <- meta[[col]]
}

sc_data=sc_new
# 加载参考数据（细胞类型相关信息）
counts <- GetAssayData(sc_data, assay = "RNA", slot = "counts") # 加载参考基因表达数据
subset_counts <- counts[1:6, 1:6]
print(subset_counts) #查看是否是count矩阵而不是data
# 加载细胞类型数据
cell_types <- meta$Newtype
table(meta$Newtype)
cell_types <- setNames(meta$Newtype,meta$X) # 设定细胞类型与对应 ID,前面是细胞类型
cell_types <- factor(cell_types,levels = c('B_cells','Plasma_cells','CD4_Teff', 'CD4_Treg', 'CD8_Teff', 'CD8_Tex','NK_cells',
                                           'DCs','Macro_CCL5','Macro_ROS1', 'Macro_STAB1','Neutrophils', 'Monocytes','Mast_cells', 
                                           'Fib_ADAMDEC1', 'Fib_PDGFRA', 'Fib_POSTN','SMCs','Endothelial_cells','Neural_cells',
                                           'Epi_01', 'Epi_02', 'Epi_03', 'Epi_04', 'Epi_05', 'Epi_06')) # 转换为因子类型
unique(cell_types) #查看是否都是细胞类型
# 加载 nUMI 数据
nUMI <- colSums(counts)
# 创建 Reference 对象
reference <- Reference(counts, cell_types, nUMI)
save(reference,file='SY_RL_RCTD_reference_Newtype_v3.rda')

cell_types <- meta$Maintype
cell_types <- setNames(meta$Maintype,meta$X) # 设定细胞类型与对应 ID,前面是细胞类型
cell_types <- factor(cell_types,c("B_cells","Plasma_cells","CD4_Tcells","CD8_Tcells","NK_cells",
                                  "Macrophages","Monocytes","Neutrophils","DCs","Mast_cells",
                                  "Fibroblasts","SMCs",'Endothelial_cells','Neural_cells',"Epithelial_cells")) # 转换为因子类型
unique(cell_types) #查看是否都是细胞类型
# 加载 nUMI 数据
nUMI <- colSums(counts)

library(data.table)
# 创建 Reference 对象
reference <- Reference(counts, cell_types, nUMI)
save(reference,file='SY_RL_RCTD_reference_Maintype_v3.rda')

#### 定义颜色 ####
# 1. 精准定义细胞类型顺序
cell_types <- c(
  'B_cells','Plasma_cells','CD4_Teff', 'CD4_Treg', 'CD8_Teff', 'CD8_Tex','NK_cells',
  'DCs','Macro_CCL5','Macro_ROS1', 'Macro_STAB1','Neutrophils', 'Monocytes','Mast_cells', 
  'Fib_ADAMDEC1', 'Fib_PDGFRA', 'Fib_POSTN','SMCs','Endothelial_cells','Neural_cells',
  'Epi_01', 'Epi_02', 'Epi_03', 'Epi_04', 'Epi_05', 'Epi_06'
)
# 2. 精准对应 31 种 Hex 颜色
hex_colors <- c(
  "#A6D176", "#B29BC9", "#E97270", "#AAC5CF",'#c49c94', "#7071A6", "#C5539F", "#D2E0AC", "#F59294", "#97C3D7","#9400CC",
  "#F2D3CA", "#ECA2B3", "#63AE79", "#AC4F91", "#FFFF00", "#008B00", "#5AC6E9", "#CA9EC1" , "#E7298A","#1F78B4",'#D62728',
  "#F58768","#674698",  "#5FBBA2","#F4CB4C")
names(hex_colors) <- cell_types
Maintypes=c("B_cells","Plasma_cells","CD4_Tcells","CD8_Tcells","NK_cells",
           "Macrophages","Monocytes","Neutrophils","DCs","Mast_cells",
           "Fibroblasts","SMCs","Endothelial_cells","Neural_cells","Epithelial_cells") # 转换为因子类型
hex_colors2=c('#1f77b4', '#ff7f0e', '#279e68', '#d62728', '#aa40fc', '#8c564b',
              '#e377c2', '#b5bd61', '#17becf', '#aec7e8', '#ffbb78', '#98df8a',
              '#ff9896', '#c5b0d5', '#c49c94')
names(hex_colors2) <- Maintypes
#### 读取空转数据 ####
#### SAR_LI_1_2516928D####
# install.packages("Seurat") # 如果尚未安装
library(Seurat)
# install.packages(c("arrow"))
library(arrow)
path <- "G:/E-disk/E-disk3/SY_RL/Xenium_RL/KYSY-17177_250033_result/SAR_LI_1_2516928D/1.Xenium"
options(future.globals.maxSize = 10*1024^3)# 设置内存限制为 10 GB，如果不够需要再调大
# Load the Xenium data
xenium.obj <-LoadXenium(path,fov ="fov")
# path <- "/你的路径/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs" # 替换为你的实际路径
# 移除计数为0的细胞
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)
VlnPlot(xenium.obj, features = c("nFeature_Xenium","nCount_Xenium"), ncol = 2, pt.size = 0)
# 
xenium.obj <- SCTransform(xenium.obj, assay ="Xenium", verbose = FALSE)
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj), verbose = FALSE)
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30, verbose = FALSE)
xenium.obj <- FindNeighbors(xenium.obj, reduction ="pca", dims = 1:30, verbose = FALSE)
xenium.obj <- FindClusters(xenium.obj, resolution = 0.3, verbose = FALSE)

DimPlot(xenium.obj)
#"polychrome" 是 Seurat单细胞/空间转录组分析生态中常用的一种 预定义颜色调色板名称
ImageDimPlot(xenium.obj, cols ="polychrome", size = 0.75)
# install.packages("devtools")
#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(spacexr)
library(Matrix)
library(doParallel)
library(ggplot2)
options(scipen = 999)
# 为RCTD准备数据
query.counts <- GetAssayData(xenium.obj, assay = "Xenium", layer = "counts")
coords <- GetTissueCoordinates(xenium.obj,which="centroids")
rownames(coords) <- coords$cell
coords$cell<- NULL# Seurat v5 GetTissueCoordinates 返回一个包含 cell 列的 data.frame
query <- SpatialRNA(coords, query.counts, colSums(query.counts))
save(query, file = ("SY_RL_LI_1_RCTD_query_objects.RData"))
#### SAR_LI_2_2523357I ####
library(Seurat)
# install.packages(c("arrow"))
library(arrow)
path <- "G:/E-disk/E-disk3/SY_RL/Xenium_RL/KYSY-17177_250033_result/SAR_LI_2_2523357I/1.Xenium"
options(future.globals.maxSize = 10*1024^3)# 设置内存限制为 10 GB，如果不够需要再调大
# Load the Xenium data
xenium.obj <-LoadXenium(path,fov ="fov")
# path <- "/你的路径/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs" # 替换为你的实际路径
# 移除计数为0的细胞
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)
VlnPlot(xenium.obj, features = c("nFeature_Xenium","nCount_Xenium"), ncol = 2, pt.size = 0)
xenium.obj <- SCTransform(xenium.obj, assay ="Xenium", verbose = FALSE)
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj), verbose = FALSE)
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30, verbose = FALSE)
xenium.obj <- FindNeighbors(xenium.obj, reduction ="pca", dims = 1:30, verbose = FALSE)
xenium.obj <- FindClusters(xenium.obj, resolution = 0.3, verbose = FALSE)

DimPlot(xenium.obj)
#"polychrome" 是 Seurat单细胞/空间转录组分析生态中常用的一种 预定义颜色调色板名称
ImageDimPlot(xenium.obj, cols ="polychrome", size = 0.75)
# install.packages("devtools")
#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(spacexr)
library(Matrix)
library(doParallel)
library(ggplot2)
options(scipen = 999)
# 为RCTD准备数据
query.counts <- GetAssayData(xenium.obj, assay = "Xenium", layer = "counts")
coords <- GetTissueCoordinates(xenium.obj,which="centroids")
rownames(coords) <- coords$cell
coords$cell<- NULL# Seurat v5 GetTissueCoordinates 返回一个包含 cell 列的 data.frame
query <- SpatialRNA(coords, query.counts, colSums(query.counts))
save(query, file = ("SY_RL_LI_2_RCTD_query_objects.RData"))

#### SAR_LI_3_J202507465 ####
# install.packages("Seurat") # 如果尚未安装
library(Seurat)
# install.packages(c("arrow"))
library(arrow)
path <- "G:/E-disk/E-disk3/SY_RL/Xenium_RL/KYSY-17177_250033_result/SAR_LI_3_J202507465/1.Xenium"
library(Seurat)
options(future.globals.maxSize = 10*1024^3)# 设置内存限制为 10 GB，如果不够需要再调大
# Load the Xenium data
xenium.obj <-LoadXenium(path,fov ="fov")
# path <- "/你的路径/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs" # 替换为你的实际路径
# 移除计数为0的细胞
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)
VlnPlot(xenium.obj, features = c("nFeature_Xenium","nCount_Xenium"), ncol = 2, pt.size = 0)
# ImageDimPlot(xenium.obj, fov ="fov", molecules = c("Gad1","Sst","Pvalb","Gfap"), nmols = 20000)
# ImageFeaturePlot(xenium.obj, features = c("Cux2","Rorb","Bcl11b","Foxp2"),
#                  max.cutoff = c(25, 35, 12, 10), size = 0.75, cols = c("white","red"))
# cropped.coords <- Crop(xenium.obj[["fov"]], x = c(1200, 2900), y = c(3750, 4550), coords ="plot")
# xenium.obj[["zoom"]] <- cropped.coords
# DefaultBoundary(xenium.obj[["zoom"]]) <-"segmentation"
# ImageDimPlot(xenium.obj, fov ="zoom", axes = TRUE, border.color ="white",
#              border.size = 0.1, cols ="polychrome", coord.fixed = FALSE,
#              molecules = c("Gad1","Sst","Npy2r","Pvalb","Nrn1"), nmols = 10000)
# 
xenium.obj <- SCTransform(xenium.obj, assay ="Xenium", verbose = FALSE)
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj), verbose = FALSE)
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30, verbose = FALSE)
xenium.obj <- FindNeighbors(xenium.obj, reduction ="pca", dims = 1:30, verbose = FALSE)
xenium.obj <- FindClusters(xenium.obj, resolution = 0.3, verbose = FALSE)

DimPlot(xenium.obj)
#"polychrome" 是 Seurat单细胞/空间转录组分析生态中常用的一种 预定义颜色调色板名称
ImageDimPlot(xenium.obj, cols ="polychrome", size = 0.75)
# install.packages("devtools")
#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(spacexr)
library(Matrix)
library(doParallel)
library(ggplot2)
options(scipen = 999)
# 为RCTD准备数据
query.counts <- GetAssayData(xenium.obj, assay = "Xenium", layer = "counts")
coords <- GetTissueCoordinates(xenium.obj,which="centroids")
rownames(coords) <- coords$cell
coords$cell<- NULL# Seurat v5 GetTissueCoordinates 返回一个包含 cell 列的 data.frame
query <- SpatialRNA(coords, query.counts, colSums(query.counts))
save(query, file = ("SY_RL_LI_3_RCTD_query_objects.RData"))

#### SAR_SI_1_22519006E ####
# install.packages("Seurat") # 如果尚未安装
library(Seurat)
# install.packages(c("arrow"))
library(arrow)
path <- "G:/E-disk/E-disk3/SY_RL/Xenium_RL/KYSY-17177_250033_result/SAR_SI_1_22519006E/1.Xenium"
library(Seurat)
options(future.globals.maxSize = 10*1024^3)# 设置内存限制为 10 GB，如果不够需要再调大
# Load the Xenium data
xenium.obj <-LoadXenium(path,fov ="fov")
# path <- "/你的路径/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs" # 替换为你的实际路径
# 移除计数为0的细胞
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)
VlnPlot(xenium.obj, features = c("nFeature_Xenium","nCount_Xenium"), ncol = 2, pt.size = 0)
xenium.obj <- SCTransform(xenium.obj, assay ="Xenium", verbose = FALSE)
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj), verbose = FALSE)
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30, verbose = FALSE)
xenium.obj <- FindNeighbors(xenium.obj, reduction ="pca", dims = 1:30, verbose = FALSE)
xenium.obj <- FindClusters(xenium.obj, resolution = 0.3, verbose = FALSE)

DimPlot(xenium.obj)
#"polychrome" 是 Seurat单细胞/空间转录组分析生态中常用的一种 预定义颜色调色板名称
ImageDimPlot(xenium.obj, cols ="polychrome", size = 0.75)
# install.packages("devtools")
#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(spacexr)
library(Matrix)
library(doParallel)
library(ggplot2)
options(scipen = 999)
# 为RCTD准备数据
query.counts <- GetAssayData(xenium.obj, assay = "Xenium", layer = "counts")
coords <- GetTissueCoordinates(xenium.obj,which="centroids")
rownames(coords) <- coords$cell
coords$cell<- NULL# Seurat v5 GetTissueCoordinates 返回一个包含 cell 列的 data.frame
query <- SpatialRNA(coords, query.counts, colSums(query.counts))
save(query, file = ("SY_RL_SI_1_RCTD_query_objects.RData"))

#### SAR_SI_2_J202509108 ####
# install.packages("Seurat") # 如果尚未安装
library(Seurat)
# install.packages(c("arrow"))
library(arrow)
path <- "G:/E-disk/E-disk3/SY_RL/Xenium_RL/KYSY-17177_250033_result/SAR_SI_2_J202509108/1.Xenium"
library(Seurat)
options(future.globals.maxSize = 10*1024^3)# 设置内存限制为 10 GB，如果不够需要再调大
# Load the Xenium data
xenium.obj <-LoadXenium(path,fov ="fov")
# path <- "/你的路径/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs" # 替换为你的实际路径
# 移除计数为0的细胞
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)
VlnPlot(xenium.obj, features = c("nFeature_Xenium","nCount_Xenium"), ncol = 2, pt.size = 0)

xenium.obj <- SCTransform(xenium.obj, assay ="Xenium", verbose = FALSE)
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj), verbose = FALSE)
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30, verbose = FALSE)
xenium.obj <- FindNeighbors(xenium.obj, reduction ="pca", dims = 1:30, verbose = FALSE)
xenium.obj <- FindClusters(xenium.obj, resolution = 0.3, verbose = FALSE)

DimPlot(xenium.obj)
#"polychrome" 是 Seurat单细胞/空间转录组分析生态中常用的一种 预定义颜色调色板名称
ImageDimPlot(xenium.obj, cols ="polychrome", size = 0.75)
# install.packages("devtools")
#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(spacexr)
library(Matrix)
library(doParallel)
library(ggplot2)
options(scipen = 999)
# 为RCTD准备数据
query.counts <- GetAssayData(xenium.obj, assay = "Xenium", layer = "counts")
coords <- GetTissueCoordinates(xenium.obj,which="centroids")
rownames(coords) <- coords$cell
coords$cell<- NULL# Seurat v5 GetTissueCoordinates 返回一个包含 cell 列的 data.frame
query <- SpatialRNA(coords, query.counts, colSums(query.counts))
save(query, file = ("SY_RL_SI_2_RCTD_query_objects.RData"))

#### SAR_SI_3_J202520079 ####
# install.packages("Seurat") # 如果尚未安装
library(Seurat)
# install.packages(c("arrow"))
library(arrow)
path <- "G:/E-disk/E-disk3/SY_RL/Xenium_RL/KYSY-17177_250033_result/SAR_SI_3_J202520079/1.Xenium"
library(Seurat)
options(future.globals.maxSize = 10*1024^3)# 设置内存限制为 10 GB，如果不够需要再调大
# Load the Xenium data
xenium.obj <-LoadXenium(path,fov ="fov")
# path <- "/你的路径/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs" # 替换为你的实际路径
# 移除计数为0的细胞
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)
VlnPlot(xenium.obj, features = c("nFeature_Xenium","nCount_Xenium"), ncol = 2, pt.size = 0)

xenium.obj <- SCTransform(xenium.obj, assay ="Xenium", verbose = FALSE)
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj), verbose = FALSE)
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30, verbose = FALSE)
xenium.obj <- FindNeighbors(xenium.obj, reduction ="pca", dims = 1:30, verbose = FALSE)
xenium.obj <- FindClusters(xenium.obj, resolution = 0.3, verbose = FALSE)

DimPlot(xenium.obj)
#"polychrome" 是 Seurat单细胞/空间转录组分析生态中常用的一种 预定义颜色调色板名称
ImageDimPlot(xenium.obj, cols ="polychrome", size = 0.75)
# install.packages("devtools")
#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(spacexr)
library(Matrix)
library(doParallel)
library(ggplot2)
options(scipen = 999)
# 为RCTD准备数据
query.counts <- GetAssayData(xenium.obj, assay = "Xenium", layer = "counts")
coords <- GetTissueCoordinates(xenium.obj,which="centroids")
rownames(coords) <- coords$cell
coords$cell<- NULL# Seurat v5 GetTissueCoordinates 返回一个包含 cell 列的 data.frame
query <- SpatialRNA(coords, query.counts, colSums(query.counts))
save(query, file = ("SY_RL_SI_3_RCTD_query_objects.RData"))


#### RCTD运行_SY_RL_LI_1 ####
library(spacexr)
library(Matrix)
library(doParallel)
library(ggplot2)
options(scipen = 999)
load("G:/E-disk/E-disk3/SY_RL/Xenium_RL/Workdir/2.RCTD/SY_RL_LI_1_RCTD_query_objects.RData")
load("SY_RL_RCTD_reference_Newtype_v3.rda")
Sys.time()
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color   = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_LI_1_Newtype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_LI_1_myRCTD_Newtype_doublet_v3.rda')
Sys.time()

load("SY_RL_RCTD_reference_Maintype_v3.rda")
Sys.time() #01:56
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df
annotations <- as.character(annotations.df$first_type)
Maintype=as.data.frame(cbind(cell_id=rownames(annotations.df),group = annotations))
write.table(Maintype,file = "SY_RL_LI_1_Maintype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_myRCTD_Maintype_doublet_v3.rda')
Sys.time()

#### RCTD运行_SY_RL_LI_2 ####
# 引用单细胞参考数据目录
library(SeuratDisk)
library(Seurat)
load("G:/E-disk/E-disk3/SY_RL/Xenium_RL/Workdir/2.RCTD/SY_RL_LI_2_RCTD_query_objects.RData")
load("SY_RL_RCTD_reference_Newtype_v3.rda")
# 'reference' 对象已按教程准备好
Sys.time()
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df

# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color   = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_LI_2_Newtype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_LI_2_myRCTD_Newtype_doublet_v3.rda')
Sys.time()

load('SY_RL_RCTD_reference_Maintype_v3.rda')
Sys.time() #01:56
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df
annotations <- as.character(annotations.df$first_type)
Maintype=as.data.frame(cbind(cell_id=rownames(annotations.df),group = annotations))
write.table(Maintype,file = "SY_RL_LI_2_Maintype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_LI_2_myRCTD_Maintype_doublet_v3.rda')
Sys.time()

#### RCTD运行_SY_RL_LI_2 ####
library(SeuratDisk)
library(Seurat)
load("G:/E-disk/E-disk3/SY_RL/Xenium_RL/Workdir/2.RCTD/SY_RL_LI_3_RCTD_query_objects.RData")
load('SY_RL_RCTD_reference_Newtype_v3.rda')
# 'reference' 对象已按教程准备好
Sys.time()
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df

# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color   = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_LI_3_Newtype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_LI_3_myRCTD_Newtype_doublet_v3.rda')
Sys.time()

load('SY_RL_RCTD_reference_Maintype_v3.rda')
Sys.time() #01:56
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df
annotations <- as.character(annotations.df$first_type)
Maintype=as.data.frame(cbind(cell_id=rownames(annotations.df),group = annotations))
write.table(Maintype,file = "SY_RL_LI_3_Maintype.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_LI_3_myRCTD_Maintype_doublet_v3.rda')
Sys.time()

#### RCTD运行_SY_RL_SI_1 ####
# 引用单细胞参考数据目录
library(SeuratDisk)
library(Seurat)
load("G:/E-disk/E-disk3/SY_RL/Xenium_RL/Workdir/2.RCTD/SY_RL_SI_1_RCTD_query_objects.RData")
load("SY_RL_RCTD_reference_Newtype_v3.rda")
Sys.time()
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df

# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color   = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_SI_1_Newtype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_SI_1_myRCTD_Newtype_doublet_v3.rda')
Sys.time()

load("SY_RL_RCTD_reference_Maintype_v3.rda")
Sys.time() #01:56
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df
annotations <- as.character(annotations.df$first_type)
Maintype=as.data.frame(cbind(cell_id=rownames(annotations.df),group = annotations))
write.table(Maintype,file = "SY_RL_SI_1_Maintype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_SI_1_myRCTD_Maintype_doublet_v3.rda')
Sys.time()

#### RCTD运行_SY_RL_SI_2 ####
# 引用单细胞参考数据目录
library(SeuratDisk)
library(Seurat)
load("G:/E-disk/E-disk3/SY_RL/Xenium_RL/Workdir/2.RCTD/SY_RL_SI_2_RCTD_query_objects.RData")
load('SY_RL_RCTD_reference_Newtype_v3.rda')
# 'reference' 对象已按教程准备好
Sys.time()
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df

# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color   = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_SI_2_Newtype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_SI_2_myRCTD_Newtype_doublet_v3.rda')
Sys.time()

load('SY_RL_RCTD_reference_Maintype_v3.rda')
Sys.time() #01:56
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df
annotations <- as.character(annotations.df$first_type)
Maintype=as.data.frame(cbind(cell_id=rownames(annotations.df),group = annotations))
write.table(Maintype,file = "SY_RL_SI_2_Maintype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_SI_2_myRCTD_Maintype_doublet_v3.rda')
Sys.time()

#### RCTD运行_SY_RL_SI_3 ####
# 引用单细胞参考数据目录
library(SeuratDisk)
library(Seurat)
load("G:/E-disk/E-disk3/SY_RL/Xenium_RL/Workdir/2.RCTD/SY_RL_SI_3_RCTD_query_objects.RData")
load('SY_RL_RCTD_reference_Newtype_v3.rda')
# 'reference' 对象已按教程准备好
Sys.time()
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df

# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color   = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_SI_3_Newtype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_SI_3_myRCTD_Newtype_doublet_v3.rda')
Sys.time()

load('SY_RL_RCTD_reference_Maintype_v3.rda')
Sys.time() #01:56
RCTD <- create.RCTD(query, reference, max_cores = 36)# 使用适当的核心数
RCTD <- run.RCTD(RCTD, doublet_mode ="doublet")
annotations.df <- RCTD@results$results_df
annotations <- as.character(annotations.df$first_type)
Maintype=as.data.frame(cbind(cell_id=rownames(annotations.df),group = annotations))
write.table(Maintype,file = "SY_RL_SI_3_Maintype_v3.csv",sep = ',',quote = F,row.names = F)
save(RCTD,file = 'SY_RL_SI_3_myRCTD_Maintype_doublet_v3.rda')
Sys.time()

#### 批量修改Newtype颜色 ####
cell_types <- c(
  'B_cells','Plasma_cells','CD4_Teff', 'CD4_Treg', 'CD8_Teff', 'CD8_Tex','NK_cells',
  'DCs','Macro_CCL5','Macro_ROS1', 'Macro_STAB1','Neutrophils', 'Monocytes','Mast_cells', 
  'Fib_ADAMDEC1', 'Fib_PDGFRA', 'Fib_POSTN','SMCs','Endothelial_cells','Neural_cells',
  'Epi_01', 'Epi_02', 'Epi_03', 'Epi_04', 'Epi_05', 'Epi_06'
)
# 2. 精准对应 31 种 Hex 颜色
hex_colors <- c(
  "#A6D176", "#B29BC9", "#E97270", "#AAC5CF",'#c49c94', "#7071A6", "#C5539F", "#D2E0AC", "#F59294", "#97C3D7","#9400CC",
  "#F2D3CA", "#ECA2B3", "#63AE79", "#AC4F91", "#FFFF00", "#008B00", "#5AC6E9", "#CA9EC1" , "#E7298A","#1F78B4",'#D62728',
  "#F58768","#674698",  "#5FBBA2","#F4CB4C")
names(hex_colors) <- cell_types
Maintypes=c("B_cells","Plasma_cells","CD4_Tcells","CD8_Tcells","NK_cells",
            "Macrophages","Monocytes","Neutrophils","DCs","Mast_cells",
            "Fibroblasts","SMCs","Endothelial_cells","Neural_cells","Epithelial_cells") # 转换为因子类型
hex_colors2=c('#1f77b4', '#ff7f0e', '#279e68', '#d62728', '#aa40fc', '#8c564b',
              '#e377c2', '#b5bd61', '#17becf', '#aec7e8', '#ffbb78', '#98df8a',
              '#ff9896', '#c5b0d5', '#c49c94')
names(hex_colors2) <- Maintypes
load("SY_RL_LI_1_myRCTD_Newtype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_LI_1_Newtype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_LI_2_myRCTD_Newtype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_LI_2_Newtype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_LI_3_myRCTD_Newtype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_LI_3_Newtype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_SI_1_myRCTD_Newtype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_SI_1_Newtype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_SI_2_myRCTD_Newtype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_SI_2_Newtype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_SI_3_myRCTD_Newtype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(annotations.df$first_type, levels = cell_types)
Newtype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Newtype,file = "SY_RL_SI_3_Newtype_v4.csv",sep = ',',quote = F,row.names = F)

#### 批量修改Maintype颜色 ####
load("SY_RL_LI_1_myRCTD_Maintype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(ifelse(is.na(annotations.df$first_type), as.character(annotations.df$second_type), as.character(annotations.df$first_type)), levels = Maintypes)
Maintype <- data.frame(cell_id = rownames(annotations.df),group = annotations.df$first_type,color = hex_colors2[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Maintype,file = "SY_RL_LI_1_Maintype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_LI_2_myRCTD_Maintype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(ifelse(is.na(annotations.df$first_type), as.character(annotations.df$second_type), as.character(annotations.df$first_type)), levels = Maintypes)
Maintype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors2[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Maintype,file = "SY_RL_LI_2_Maintype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_LI_3_myRCTD_Maintype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(ifelse(is.na(annotations.df$first_type), as.character(annotations.df$second_type), as.character(annotations.df$first_type)), levels = Maintypes)
Maintype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors2[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Maintype,file = "SY_RL_LI_3_Maintype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_SI_1_myRCTD_Maintype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(ifelse(is.na(annotations.df$first_type), as.character(annotations.df$second_type), as.character(annotations.df$first_type)), levels = Maintypes)
Maintype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors2[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Maintype,file = "SY_RL_SI_1_Maintype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_SI_2_myRCTD_Maintype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(ifelse(is.na(annotations.df$first_type), as.character(annotations.df$second_type), as.character(annotations.df$first_type)), levels = Maintypes)
Maintype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors2[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Maintype,file = "SY_RL_SI_2_Maintype_v4.csv",sep = ',',quote = F,row.names = F)

load("SY_RL_SI_3_myRCTD_Maintype_doublet_v3.rda")
annotations.df <- RCTD@results$results_df
# 这一步决定了图例 (Legend) 的显示顺序
annotations.df$first_type <- factor(ifelse(is.na(annotations.df$first_type), as.character(annotations.df$second_type), as.character(annotations.df$first_type)), levels = Maintypes)
Maintype <- data.frame(cell_id = rownames(annotations.df),group   = annotations.df$first_type,color = hex_colors2[as.character(annotations.df$first_type)],stringsAsFactors = FALSE)
write.table(Maintype,file = "SY_RL_SI_3_Maintype_v4.csv",sep = ',',quote = F,row.names = F)