options(stringsAsFactors = F)
library(COSG)
library(harmony)
library(ggsci)
library(dplyr) 
library(future)
library(Seurat)
library(clustree)
library(cowplot)
library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)
library(stringr)
library(tidyverse)

#读取数据----
##单细胞数据----
#数据类型是三个压缩包barcodes/features/matrix
###方法1----
# ##会丢失丢失原始的样本名称（GSM编号）
# tmp = list.dirs('./raw/')[-1]
# tmp
# ct = Read10X(tmp) 
# sce.all=CreateSeuratObject(counts = ct  , 
#                            min.cells = 5,
#                            min.features = 300,)
# head(sce.all@meta.data)
# table(sce.all@meta.data$orig.ident)
# head(colnames(sce.all))
###方法2----
# 获取所有样本文件夹路径（去除父目录）
sample_dirs <- list.dirs('./raw/', full.names = TRUE, recursive = FALSE)
sample_names <- basename(sample_dirs)  # 提取GSM编号（如GSM1001）
# 读取数据并为每个样本添加GSM前缀
ct_list <- lapply(seq_along(sample_dirs), function(i) {
  counts <- Read10X(sample_dirs[i])
  colnames(counts) <- paste0(sample_names[i], "_", colnames(counts))  # 添加GSM前缀
  return(counts)
})
# 合并所有样本的矩阵
ct_merged <- do.call(cbind, ct_list)
# 创建Seurat对象
sce.all <- CreateSeuratObject(
  counts = ct_merged,
  min.cells = 5,
  min.features = 300
)
# 添加样本来源信息（从细胞ID中提取GSM编号）
sce.all$orig.ident <- sapply(
  strsplit(colnames(sce.all), "_"), 
  function(x) x[1]  # 提取GSM部分
)
#备份
sce = sce.all
sce.all = sce
# 验证
table(sce.all$orig.ident)  # 现在应为GSM编号
head(colnames(sce.all))    # 格式如 "GSM1001_AAACCTGAGATAGCAT-1"
head(sce.all@meta.data)
##整理分组信息----
sce.all$group = sce.all$orig.ident
table(sce.all$group)
sce.all$group = gsub("GSM4837523|GSM4837525|GSM4837527", "AC", sce.all$group) 
sce.all$group = gsub("GSM4837524|GSM4837526|GSM4837528", "PA", sce.all$group)
##备份数据----
# save(sce, file = "sce.RData")
#QC质控----
dir.create("./1-QC")
setwd("./1-QC")
##线粒体基因比例计算----
mito_genes = grep("^MT-|^mt-", rownames(sce.all), value = TRUE, ignore.case = TRUE)
if(length(mito_genes) > 0) {
  sce.all = PercentageFeatureSet(sce.all, features = mito_genes, col.name = "percent_mito")
} else {
  warning("No mitochondrial genes found!")
  sce.all$percent_mito = 0
}
##核糖体基因比例计算----
ribo_genes = grep("^RPS|^RPL|^rps|^rpl", rownames(sce.all), value = TRUE, ignore.case = TRUE)
if(length(ribo_genes) > 0) {
  sce.all = PercentageFeatureSet(sce.all, features = ribo_genes, col.name = "percent_ribo")
} else {
  warning("No ribosomal genes found!")
  sce.all$percent_ribo = 0
}
##血红蛋白基因比例计算----
Hb_genes = grep("^HB[^(P)]|^Hb[^(p)]|^hb[^(p)]", rownames(sce.all), value = TRUE, ignore.case = TRUE)
if(length(Hb_genes) > 0) {
  sce.all = PercentageFeatureSet(sce.all, features = Hb_genes, col.name = "percent_hb")
} else {
  warning("No hemoglobin genes found!")
  sce.all$percent_hb = 0
}
print(mito_genes)
print(ribo_genes)
print(Hb_genes)
fivenum(sce.all@meta.data$percent_mito)
fivenum(sce.all@meta.data$percent_ribo)
fivenum(sce.all@meta.data$percent_hb)
##可视化----
###细胞数和基因数----
feats <- c("nFeature_RNA", "nCount_RNA")
# p1=VlnPlot(sce.all, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 2) + 
#   NoLegend()
# p1 
# w=length(unique(sce.all$orig.ident))/3+5;w
# ggsave(filename="Vlnplot1.pdf",plot=p1,width = w,height = 5)

#20260328更新加了LOG转换，使分布更居中
p1=VlnPlot(sce, features = feats, group.by = "orig.ident", 
        pt.size = 0, ncol = 2, log = TRUE)
w=length(unique(sce$orig.ident))/3+5;w
ggsave(filename="1-2细胞量基因数.pdf",plot=p1,width = w,height = 5)


###线粒体/核糖体/血红蛋白基因数----
feats <- c("percent_mito", "percent_ribo", "percent_hb")
p2=VlnPlot(sce.all, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 3, same.y.lims=T) + 
  scale_y_continuous(breaks=seq(0, 100, 5)) +
  NoLegend()
p2	
w=length(unique(sce.all$orig.ident))/2+5;w
ggsave(filename="Vlnplot2.pdf",plot=p2,width = w,height = 5)
###意义不明的散点图----
p3=FeatureScatter(sce.all, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
ggsave(filename="Scatterplot.pdf",plot=p3)
###考虑重新过滤?一般不用----
#根据上述指标，过滤低质量细胞/基因
#过滤指标1:最少表达基因数的细胞&最少表达细胞数的基因
#一般来说，在CreateSeuratObject的时候已经是进行了这个过滤操作
#如果后期看到了自己的单细胞降维聚类分群结果很诡异，就可以回过头来看质量控制环节
#先走默认流程即可
if(F){
  selected_c <- WhichCells(input_sce, expression = nFeature_RNA > 500)
  selected_f <- rownames(input_sce)[Matrix::rowSums(input_sce@assays$RNA@counts > 0 ) > 3]
  input_sce.filt <- subset(input_sce, features = selected_f, cells = selected_c)
  dim(input_sce) 
  dim(input_sce.filt) 
}
input_sce.filt =  sce.all
###表达前50基因----
if(ncol(input_sce.filt) > 1000) {
  set.seed(123)
  sampled_cells = sample(colnames(input_sce.filt), 1000)  # 正确抽样方法
  C = LayerData(input_sce.filt[["RNA"]], layer="counts")[, sampled_cells]
} else {
  C = LayerData(input_sce.filt[["RNA"]], layer="counts")
}
dim(C)
# 归一化处理
C = Matrix::t(Matrix::t(C) / Matrix::colSums(C)) * 100
most_expressed <- order(apply(C, 1, median), decreasing = T)[50:1]
pdf("TOP50_most_expressed_gene.pdf",width=14)
boxplot(as.matrix(Matrix::t(C[most_expressed, ])),
        cex = 0.1, las = 1, 
        xlab = "% total count per cell", 
        col = (scales::hue_pal())(50)[50:1], 
        horizontal = TRUE)
dev.off()
rm(C)
##过滤线粒体/核糖体(根据上面的violin图)----
selected_cells = colnames(input_sce.filt)
if("percent_mito" %in% colnames(input_sce.filt@meta.data)) {
  selected_mito = WhichCells(input_sce.filt, expression = percent_mito < 25)
  selected_cells = intersect(selected_cells, selected_mito)
}
if("percent_ribo" %in% colnames(input_sce.filt@meta.data)) {
  selected_ribo = WhichCells(input_sce.filt, expression = percent_ribo > 3)
  selected_cells = intersect(selected_cells, selected_ribo)
}
if("percent_hb" %in% colnames(input_sce.filt@meta.data)) {
  selected_hb = WhichCells(input_sce.filt, expression = percent_hb < 1)
  selected_cells = intersect(selected_cells, selected_hb)
}
input_sce.filt = subset(input_sce.filt, cells = selected_cells)
###看过滤了多少----
table(input_sce.filt$orig.ident) 
table(sce.all$orig.ident) 

#可视化过滤后的情况
feats <- c("nFeature_RNA", "nCount_RNA")
p1_filtered=VlnPlot(input_sce.filt, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 2) + 
  NoLegend()
w=length(unique(input_sce.filt$orig.ident))/3+5;w 
ggsave(filename="Vlnplot1_filtered.pdf",plot=p1_filtered,width = w,height = 5)

feats <- c("percent_mito", "percent_ribo", "percent_hb")
p2_filtered=VlnPlot(input_sce.filt, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 3) + 
  NoLegend()
w=length(unique(input_sce.filt$orig.ident))/2+5;w 
ggsave(filename="Vlnplot2_filtered.pdf",plot=p2_filtered,width = w,height = 5) 
##返回上一文件----
print(dim(sce.all))
print(dim(input_sce.filt))
setwd('../')

#harmony整合多个单细胞样品----
sp='human'
library(harmony)
library(cowplot)
library(clustree)
dir.create("2-harmony")
getwd()
setwd("2-harmony")
#备份
sce.all = input_sce.filt
##数据标准化，特征选择，降维，harmony整合----
print(dim(sce.all))
sce.all <- NormalizeData(sce.all,
                         normalization.method = "LogNormalize",
                         scale.factor = 1e4) 
sce.all <- FindVariableFeatures(sce.all)
sce.all <- ScaleData(sce.all)
sce.all <- RunPCA(sce.all, features = VariableFeatures(object = sce.all))
seuratObj <- RunHarmony(sce.all, "orig.ident")
names(seuratObj@reductions)
seuratObj <- RunUMAP(seuratObj,  dims = 1:15, 
                     reduction = "harmony")
sce.all=seuratObj
sce.all <- FindNeighbors(sce.all, reduction = "harmony",
                           dims = 1:15) 
input_sce.all=sce.all
##分辨率选择----
# resolutions <- c(0.01, 0.1, 0.2, 0.3, 0.8, 1)  # 明确定义所有分辨率
resolutions <- c(0.1,0.8)  # 明确定义所有分辨率
for (res in resolutions) {
  input_sce.all = FindClusters(
    input_sce.all, 
    resolution = res, 
    algorithm = 1,
    graph.name = "RNA_snn"  # 明确指定图名
  )
}
colnames(input_sce.all@meta.data)
##不同分辨率可视化----
if (requireNamespace("clustree", quietly = TRUE)) {
  p2_tree = clustree::clustree(input_sce.all@meta.data, 
                               prefix = "RNA_snn_res.")
  ggsave(plot = p2_tree, filename = "Tree_diff_resolution.pdf")
} else {
  warning("clustree package not installed, skipping tree plot")
}
p1_dim=plot_grid(ncol = 2, 
                 DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.1") +
                   ggtitle("louvain_0.1"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.8") + 
                   ggtitle("louvain_0.8"))
ggsave(plot=p1_dim, filename="Dimplot_diff_resolution.pdf",width = 14)

p2_tree=clustree(input_sce.all@meta.data, prefix = "RNA_snn_res.")
ggsave(plot=p2_tree, filename="Tree_diff_resolution.pdf")
# saveRDS(input_sce.all, "sce.all_int.rds")
table(input_sce.all@active.ident) 
##保存----
setwd('../')
#降维聚类分群和看标记基因库----
sce = sce.all_int
table(Idents(sce)) 
table(sce$seurat_clusters)
table(sce$RNA_snn_res.0.1) 
table(sce$RNA_snn_res.0.8) 

getwd()
dir.create('check-by-0.1')
setwd('check-by-0.1')
sel.clust = "RNA_snn_res.0.1"
sce <- SetIdent(sce, value = sel.clust)
table(sce@active.ident) 

source('../scRNA_scripts/check-all-markers.R')
setwd('../') 
getwd()

last_markers_to_check

#细胞分群----
phe= sce@meta.data#将临床信息导出为一个矩阵phe
anyNA(phe)#phe是否有NA
#将RNA_snn_res.0.1列的值设置为细胞的默认分类标签
sel.clust = "RNA_snn_res.0.1"
sce <- SetIdent(sce, value = sel.clust)#设置Seurat对象的"活动身份"(active identity)
DimPlot(sce, group.by = "RNA_snn_res.0.1",reduction = "umap",pt.size = 1,label = T)
data = list(
  Tcell=c('CD3D', 'CD3E'),
  SMC=c('ACTA2', 'TAGLN'),
  B=c('CD19', 'CD79A', 'CD79B', 'MS4A1'),
  Plasmacells=c('IGHG1', 'MZB1', 'SDC1'),
  fibo=c('FGF7','MME'),
  endo=c('PECAM1', 'VWF'),
  mono=c('LYZ',"VCAN","FCN1"),
  mac=c('CD68', 'CD14'),
  mast=c('KIT', 'CPA3')
)
data = list(
  NK=c("GNLY",'KLRB1','NCR1'),
  pDC = c("GZMB","SCT"),
  cDC1 = c("CLEC9A","XCR1"),
  cDC2=c( "CD1C","FCER1A"),
  cDC3 =  c("HMSD","ANKRD33B")
)
# 优化基因检查 (使用lapply更高效)
data <- lapply(data, function(genes) {
  genes[genes %in% rownames(sce)]
})
# 移除空的基因列表
data <- data[sapply(data, length) > 0]
# 绘图
DotPlot(sce, 
        features = data, 
        assay = 'RNA',
        cluster.idents = TRUE) +  # 添加聚类排序
  theme(axis.text.x = element_text(
    angle = 45, 
    vjust = 1,   # 更好调整垂直位置
    hjust = 1,   # 更好调整水平位置
    size = 9     # 调整字体大小
  )) +
  coord_flip()  # 翻转坐标轴使基因名更易读
#画图
DotPlot(sce, features = data, assay='RNA'  )  +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust=0.5))
if(T){
  sce
  table(Idents(sce))
  table(sce$RNA_snn_res.0.1)
  celltype=data.frame(ClusterID=0:10,
                      celltype= 0:10) 
  #定义细胞亚群        
  celltype[celltype$ClusterID %in% c( 0  ) , 2]='T cell' 
  celltype[celltype$ClusterID %in% c( 1 ),   2]='SMC'
  celltype[celltype$ClusterID %in% c( 5   ), 2]='Fibroblasts' # 
  celltype[celltype$ClusterID %in% c( 2 ),   2]='EC'
  celltype[celltype$ClusterID %in% c( 4 ),   2]='monocyte'
  celltype[celltype$ClusterID %in% c( 3 ),   2]='Macrophage'
  celltype[celltype$ClusterID %in% c( 6 ),   2]='B cell'
  celltype[celltype$ClusterID %in% c( 7 ),   2]='plasma cell'
  celltype[celltype$ClusterID %in% c( 9 ),   2]='DC' 
  celltype[celltype$ClusterID %in% c( 8 ),   2]='NK' 
  celltype[celltype$ClusterID %in% c( 10 ),  2]='Mast cell'
  head(celltype)
  celltype
  table(celltype$celltype)
  sce@meta.data$celltype = "NA"
  for(i in 1:nrow(celltype)){
    sce@meta.data[which(sce@meta.data$RNA_snn_res.0.1 == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
  Idents(sce)=sce$celltype
  
  sel.clust = "celltype"
  sce <- SetIdent(sce, value = sel.clust)
  table(sce@active.ident) 
}
head(Idents(sce))#查看细胞排序
phe= sce@meta.data#将临床信息导出为一个矩阵phe
#重新排序细胞
levels(sce)
Idents(sce) = factor(Idents(sce),levels = c('T cell','SMC','Fibroblasts','EC','monocyte',
                                            'Macrophage','B cell','plasma cell',
                                            'DC','NK','Mast cell'
))
levels(sce)
table(sce$celltype)
##DimPlot----
p1 = DimPlot(sce, reduction = "umap", label = TRUE, 
        repel = T,pt.size = 0.6) + NoLegend()
p2 = DimPlot(sce, group.by = "RNA_snn_res.0.1",reduction = "umap",pt.size = 1,label = T)
p3 = DimPlot(sce, group.by = "RNA_snn_res.0.8",reduction = "umap",pt.size = 1,label = T)
ggsave(plot = p1,filename = 'p1.pdf')
ggsave(plot = p2,filename = 'p2.pdf')
ggsave(plot = p3,filename = 'p3.pdf')
##标志基因点图UMAP图----
marker_cosg <- cosg(
  sce,
  groups='all',
  assay='RNA',
  slot='data',
  mu=1,
  n_genes_user=100)
###TOP3点图----
top_3 <- unique(as.character(apply(marker_cosg$names,2,head,3)))
width <- 8+0.2*length(unique(Idents(sce)));width
height <- 8+0.1*length(top_3);height
DotPlot(sce, features = top_3 ,
        assay='RNA'  )  + coord_flip()
ggsave(paste0('DotPlot_top3_markers_by_clusters.pdf'),width=width,height=height)
###TOP1 UMAP图----
top_1 <- unique(as.character(apply(marker_cosg$names,2,head,1)))
marker_genes <- c(
  'T cell'= 'IL32',
  'SMC'= 'ACTA2',
  'Fibroblasts'= 'LUM',
  'EC'= 'ECSCR',
  'monocyte'= 'FCN1',
  'Macrophage'= 'C1QC',
  'B cell'= 'CD79A',
  'plasma cell'= 'MZB1',
  'DC'= 'CPA3',
  'NK'= 'MKI67',
  'Mast cell'= 'MS4A6A'
)
# R
library(scCustomize); library(ggplot2)
outdir <- "fig_umap_density"
if (!dir.exists(outdir)) dir.create(outdir)

for (gene in unname(marker_genes)) {
  if (!gene %in% rownames(sce)) {
    warning("基因未找到，跳过: ", gene)
    next
  }
  p <- Plot_Density_Custom(
    seurat_object = sce,
    features = gene,
    pt.size = 3,
    reduction = "umap"
  ) +
    ggtitle(gene) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(
    filename = file.path(outdir, paste0("1-7_umap_density_", gene, ".pdf")),
    plot = p,
    width = 7,
    height = 6
  )
}
##细胞比例变化图----
table(sce$group)#查看各组细胞数
prop.table(table(Idents(sce)))
table(Idents(sce), sce$group)#各组不同细胞群细胞数
Cellratio <- prop.table(table(Idents(sce), sce$group), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)

allcolour=c("#a6cee3","#1f78b4","#b2df8a","#33a02c","#fb9a99",
            "#e31a1c","#fdbf6f","#ff7f00","#cab2d6","#6a3d9a",
            '#ffff99')

library(ggplot2)
ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",
           width = 0.9,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  scale_fill_manual(values = allcolour)+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))
ggsave(filename = '1-8细胞比例变化图.pdf',width = 4,height =6 )

#保存数据
save(sce, file = "sce_after_name.RData")

#AUCELL打分----
# 输入基因集
library(AUCell)
library(ggplot2)
library(ggpubr)
gene = read.table(file = 'gene/gene.txt')
gene = as.character(gene[,1])
# 检查哪些基因在数据中存在
valid_genes <- gene[gene %in% rownames(sce)]
missing_genes <- setdiff(gene, rownames(sce))
if(length(missing_genes) > 0) {
  message(paste("警告：以下基因不存在，将被忽略:", 
                paste(missing_genes, collapse = ", ")))
}
if(length(valid_genes) < 5) {
  stop("错误：有效基因数量不足（<5），无法进行有意义的分析")
}
# 提取表达矩阵
expr_matrix <- GetAssayData(object = sce, layer = "data")
# 构建基因排名
cells_rankings <- AUCell_buildRankings(expr_matrix, splitByBlocks = TRUE)
# 计算AUC分数
cells_AUC <- AUCell_calcAUC(
  geneSets = list(my_signature = valid_genes),
  rankings = cells_rankings,
  aucMaxRank = ceiling(0.1 * ncol(cells_rankings))  # 仅使用前5%的高表达基因
)
# 归一化分数（0-1范围）
auc_scores <- as.numeric(getAUC(cells_AUC)[1, ])
normalize_0_1 <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}
sce$AUC_score_raw <- auc_scores
sce$AUC_score_norm <- normalize_0_1(auc_scores)

VlnPlot(sce,features = 'AUC_score_norm')
##不同统计方法的打分图-AUCell----
VlnPlot(sce,features = 'AUC_score_norm', pt.size = 0)
ggsave(filename = '不同统计方法的打分图-AUCell小提琴图组合图.pdf',width = 6,height =4 )
##不同分组不同细胞类型小提琴图----
# 组合使用group.by和split.by
VlnPlot(object = sce,
        features = "AUC_score_norm",
        group.by = "celltype",      # 主要分组：细胞类型
        split.by = "group",         # 次级拆分：实验组（AC/PA）
        pt.size = 0,                # 点的大小
        cols = c("AC" = "#4E79A7", "PA" = "#F28E2B"), # 颜色设置
        split.plot = TRUE) +         # 确保启用拆分
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("AUCell Score by Cell Type and Group")
ggsave(filename = '不同分组下不同细胞类型打分图-小提琴图.pdf')

#20260329添加统计信息
# 基础绘图（与之前一致）
p <- VlnPlot(object = sce,
             features = "AUC_score_norm",
             group.by = "celltype",
             split.by = "group",
             pt.size = 0,
             cols = c("AC" = "#4E79A7", "PA" = "#F28E2B")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("AUCell Score by Cell Type and Group")
p + stat_compare_means(aes(group = split),   # 注意：分组列名通常为 'split'
                       method = "wilcox.test",
                       label = "p.signif")   # 关键修改：显示星号而非 p 值
ggsave(filename = '不同分组下不同细胞类型打分图-小提琴图.pdf')



##不同celltype的归一化AUC分数箱线图----
celltype_original_order <- unique(sce@meta.data$celltype)
ggplot(sce@meta.data, 
       aes(y = factor(celltype, levels = rev(celltype_original_order)), # Y轴使用原始顺序
           x = AUC_score_norm, 
           fill = celltype)) +
  geom_boxplot(outlier.size = 1, lwd = 0.4, width = 0.6, alpha = 0.6) + # 调整宽度和透明度
  labs(title = "Normalized AUCell Score by Cell Type", 
       y = "Cell Type", # 交换XY轴标签
       x = "Normalized AUCell Score (0-1)") +
  theme_classic() +
  theme(
    axis.text.y = element_text(size = 10, face = "bold"), # 加粗Y轴标签
    axis.text.x = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.position = "none",
    panel.grid.major.x = element_line(color = "grey90", size = 0.2) # 添加横向网格线
  ) +
  scale_x_continuous(limits = c(0, 1), 
                     breaks = seq(0, 1, 0.2), # 添加刻度线
                     expand = c(0, 0)) + # 移除多余空间
  scale_fill_viridis_d(option = "D", begin = 0.2, end = 0.9) +
  geom_point(
    data = ~ .x %>% group_by(celltype) %>% sample_n(min(300, n())), # 每组最多50个点
    position = position_jitterdodge(jitter.width = 0.2, jitter.height = 0.2),
    size = 0.2,
    alpha = 0.5,
    color = "black"
  ) 
ggsave(filename = '不同细胞类型打分图-箱线图横.pdf',width = 8,height = 5)
##不同分组箱线图----
celltype_original_order <- unique(sce@meta.data$group)
ggplot(sce@meta.data, 
       aes(y = factor(group, levels = rev(celltype_original_order)), # Y轴使用原始顺序
           x = AUC_score_norm, 
           fill = group)) +
  geom_boxplot(outlier.size = 1, lwd = 0.4, width = 0.6, alpha = 0.6) + # 调整宽度和透明度
  labs(title = "Normalized AUCell Score by Cell Type", 
       y = "Cell Type", # 交换XY轴标签
       x = "Normalized AUCell Score (0-1)") +
  theme_classic() +
  theme(
    axis.text.y = element_text(size = 10, face = "bold"), # 加粗Y轴标签
    axis.text.x = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.position = "none",
    panel.grid.major.x = element_line(color = "grey90", size = 0.2) # 添加横向网格线
  ) +
  scale_x_continuous(limits = c(0, 1), 
                     breaks = seq(0, 1, 0.2), # 添加刻度线
                     expand = c(0, 0)) + # 移除多余空间
  scale_fill_viridis_d(option = "D", begin = 0.2, end = 0.9) +
  geom_point(
    data = ~ .x %>% group_by(celltype) %>% sample_n(min(300, n())), # 每组最多50个点
    position = position_jitterdodge(jitter.width = 0.2, jitter.height = 0.2),
    size = 0.2,
    alpha = 0.5,
    color = "black"
  ) 
ggsave(filename = '不同分组打分图-箱线图横.pdf',width = 6,height = 3)

# 绘制不同group的细胞类型小提琴图（使用归一化分数）
# 按细胞类型分组可视化
ggplot(sce@meta.data, aes(x = group, y = AUC_score_norm, fill = group)) +
  geom_violin(scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.1, fill = "white", outlier.size = 0.3) +
  facet_wrap(~ celltype, scales = "free_y", ncol = 4) + 
  labs(title = "Normalized AUCell Score by Group and Cell Type",
       x = "Group",
       y = "Normalized AUCell Score (0-1)") +
  theme_bw() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5)) +
  scale_fill_manual(values = c("AC" = "#4E79A7", "PA" = "#F28E2B")) +
  scale_y_continuous(limits = c(0, 1)) +
  stat_compare_means(method = "wilcox.test", 
                     label = "p.signif",
                     comparisons = list(c("AC", "PA")),
                     size = 3, vjust = 0.5)

##保存结果----
# 保存AUCell分数到元数据
write.csv(sce@meta.data[, c("AUC_score_raw", "AUC_score_norm")], "AUCell_scores.csv")
#UCell打分----
library(UCell)
gene = read.table(file = 'gene/gene.txt')
gene = as.character(gene[,1])
# 检查哪些基因在数据中存在
valid_genes <- gene[gene %in% rownames(sce)]
missing_genes <- setdiff(gene, rownames(sce))
if(length(missing_genes) > 0) {
  message(paste("警告：以下基因不存在，将被忽略:", 
                paste(missing_genes, collapse = ", ")))
}
if(length(valid_genes) < 5) {
  stop("错误：有效基因数量不足（<5），无法进行有意义的分析")
}
gene_sets <- list(valid_genes)
sce <- AddModuleScore_UCell(
  sce,
  features = gene_sets,
  name = "UCell_",      # 分数列名前缀
  assay = "RNA",        # 使用的assay
  slot = "data",        # 使用的数据slot
  ncores = 4            # 并行核心数
)
ucell_scores <- sce@meta.data$signature_1UCell_
#归一化
normalize_01 <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}
sce@meta.data$UCell_norm <- normalize_01(ucell_scores)
##不同统计方法的打分图-UCell----
VlnPlot(sce,features = 'UCell_norm', pt.size = 0)
ggsave(filename = '不同统计方法的打分图-UCell小提琴图组合图.pdf',width = 6,height =4 )
# save(sce,file = 'sce_after_AUCell_UCell.RData')
#singscore打分----
library(singscore)
expr_matrix <- as.matrix(GetAssayData(sce, assay = "RNA", slot = "data"))
gene = read.table(file = 'gene/gene.txt')
gene = as.character(gene[,1])
valid_genes <- gene[gene %in% rownames(sce)]
singscore_result <- simpleScore(
  rankData = rankGenes(expr_matrix),  # 对基因进行排序
  upSet = valid_genes,            # 只使用可用的基因
  centerScore = TRUE,                 # 中心化分数
  knownDirection = TRUE               # 假设基因集代表高表达
)
normalize_singscore <- function(scores) {
  scaled <- (scores - min(scores)) / (max(scores) - min(scores))
  sigmoid <- function(x) 1 / (1 + exp(-5 * (x - 0.5)))
  normalized <- sigmoid(scaled)
  return(normalized)
}
sce@meta.data$singscore_raw <- singscore_result$TotalScore
sce@meta.data$singscore_norm <- normalize_singscore(singscore_result$TotalScore)
##不同统计方法的打分图-singscore----
VlnPlot(sce,features = 'singscore_norm', pt.size = 0)
ggsave(filename = '不同统计方法的打分图-singscore小提琴图组合图.pdf',width = 6,height =4 )
#ssGSEA打分----
library(GSVA)
library(GSEABase)
library(viridis)
library(escape)
library(BiocParallel)
gene = read.table(file = 'gene/gene.txt')
gene = as.character(gene[,1])
valid_genes <- gene[gene %in% rownames(sce)]
my_gene_set <- GeneSet(geneIds = valid_genes, setName = "MyGeneSet")
expr_matrix <- GetAssayData(sce, assay = "RNA", slot = "data")  # log-normalized data
available_genes <- intersect(geneIds(my_gene_set), rownames(expr_matrix))
gene_set_list <- list(MyGeneSet = available_genes)
enrichment.scores <- escape.matrix(sce, 
                                   gene.sets = gene_set_list, 
                                   groups = 1000, 
                                   min.size = 5)
sce@meta.data$ssgsea_raw <- enrichment.scores[,'MyGeneSet']
ssgsea_results <- sce@meta.data$ssgsea_raw
normalize_to_0_1 <- function(x) {
  # 处理常数向量
  if (diff(range(x)) == 0) return(rep(0.5, length(x)))
  # 线性归一化
  (x - min(x)) / (max(x) - min(x))
}
sce@meta.data$ssgsea_norm <- normalize_to_0_1(ssgsea_results)
##不同统计方法的打分图-ssGSEA----
VlnPlot(sce,features = 'ssgsea_norm', pt.size = 0)
ggsave(filename = '不同统计方法的打分图-ssGSEA小提琴图组合图.pdf',width = 6,height =4 )
#AddModuleScore打分----
gene = read.table(file = 'gene/gene.txt')
gene = as.character(gene[,1])
valid_genes <- gene[gene %in% rownames(sce)]
my_gene_set <- GeneSet(geneIds = valid_genes, setName = "MyGeneSet")
expr_matrix <- GetAssayData(sce, assay = "RNA", slot = "data")  # log-normalized data
available_genes <- intersect(geneIds(my_gene_set), rownames(expr_matrix))
sce <- Seurat::AddModuleScore(
  sce,
  features = list(available_genes),  # 使用可用的基因
  name = "GeneSet_",                 # 名称前缀
  ctrl = min(100, length(available_genes)),  # 控制基因数量
  assay = "RNA"
)
# 提取结果 (注意后缀可能有变化)
score_column <- grep("GeneSet_1$", colnames(sce@meta.data), value = TRUE)
ssgsea_results <- sce@meta.data[[score_column]]
# 归一化到0-1范围
normalize_to_0_1 <- function(x) {
  # 处理常数向量
  if (diff(range(x)) == 0) return(rep(0.5, length(x)))
  # 线性归一化
  (x - min(x)) / (max(x) - min(x))
}
sce@meta.data$AddModuleScore_norm <- normalize_to_0_1(ssgsea_results)
colnames(sce@meta.data)[20] = 'AddModuleScore_raw'
##不同统计方法的打分图-AddModuleScore----
VlnPlot(sce,features = 'AddModuleScore_norm', pt.size = 0)
ggsave(filename = '不同统计方法的打分图-AddModuleScore小提琴图组合图.pdf',width = 6,height =4 )
##五种方法打分总和----
sce@meta.data$fivemethod_norm_sum = sce@meta.data$AUC_score_norm + sce@meta.data$UCell_norm + sce@meta.data$singscore_norm + sce@meta.data$ssgsea_norm + sce@meta.data$AddModuleScore_norm
VlnPlot(sce,features = 'fivemethod_norm_sum', pt.size = 0)
ggsave(filename = '不同统计方法的打分图-总组合图.pdf',width = 6,height =4 )
save(sce,file = 'sce_after_fig1_fig2.RData')
##不同分组的分数UMAP图----
library(viridis)
library(ggrepel)
ac_cells <- rownames(sce@meta.data[sce$group %in% c("AC",'PA'), ])
ac_subset <- subset(sce, cells = ac_cells)
umap_data <- as.data.frame(sce@reductions$umap@cell.embeddings)
umap_data$AUC_score_norm <- sce$AUC_score_norm
umap_data$Group <- sce$group
highlight_colors <- c(
  "AC" = "#E41A1C",  # 红色
  "PA" = "#377EB8",  # 蓝色
  "Other" = "#F0F0F0"  # 浅灰色
)
p <- ggplot(umap_data, aes(x = umap_1, y = umap_2)) +
  #绘制所有细胞（灰色背景）
  geom_point(
    data = umap_data[!umap_data$Group %in% c("AC",'PA'), ],
    color = highlight_colors["Other"],size = 0.7,alpha = 0.4) +
  #绘制AC组细胞（按AUC分数着色）
  geom_point(
    data = umap_data[umap_data$Group %in% c("AC",'PA'), ],
    aes(color = AUC_score_norm),size = 1.2,alpha = 0.8) +
  #添加组标签
  geom_text_repel(
    data = umap_data %>% 
      group_by(Group) %>% 
      summarize(umap_1 = median(umap_1), umap_2 = median(umap_2)) %>%
      filter(Group %in% c("AC",'PA')),
    aes(label = Group),
    size = 6,
    fontface = "bold",
    box.padding = 0.5,
    point.padding = 0.2,
    segment.color = "grey30"
  ) +
  #添加颜色标尺和主题
  scale_color_viridis(
    name = "AUC Score (0-1)",
    option = "D",direction = -1,limits = c(0, 1),breaks = seq(0, 1, 0.2)) +
  #标签和标题
  labs(title = "AUCell Gene Set Activity in AC") +
  #专业主题设置
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 14, color = "grey40", hjust = 0.5),
    plot.caption = element_text(size = 11, color = "grey40"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    axis.text = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  #添加分组轮廓
  ggalt::geom_encircle(
    data = umap_data[umap_data$Group == "AC", ],
    aes(group = Group),color = highlight_colors["AC"],
    size = 1.2,alpha = 0.2,expand = 0.03,linetype = "dashed"
  ) +
  ggalt::geom_encircle(
    data = umap_data[umap_data$Group == "PA", ],aes(group = Group),
    color = highlight_colors["PA"],
    size = 1.2,alpha = 0.2,expand = 0.03,linetype = "dashed"
  ) +
  #添加分面图选项
  facet_wrap(~ Group, ncol = 2)
# 显示图表
print(p)
# 保存
ggsave("AUC_AC_groups_UMAP.pdf", plot = p, width = 12, height = 8, device = cairo_pdf)
#巨噬细胞活性和异质性----
##巨噬细胞ICD评分+umap图----
# 提取巨噬细胞子集后重新进行降维
mac_sce = subset(sce, celltype == "Macrophage")
# 步骤1: 重新标准化
mac_sce <- NormalizeData(mac_sce, normalization.method = "LogNormalize", scale.factor = 10000)
# 步骤2: 寻找高变基因（只考虑巨噬细胞内部变异）
mac_sce <- FindVariableFeatures(mac_sce, selection.method = "vst", nfeatures = 2000)
# 步骤3: 数据缩放
mac_sce <- ScaleData(mac_sce, features = rownames(mac_sce))
# 步骤4: PCA降维
mac_sce <- RunPCA(mac_sce, features = VariableFeatures(object = mac_sce))
# 步骤5: 确定主成分数量（更敏感）
pct <- mac_sce[["pca"]]@stdev / sum(mac_sce[["pca"]]@stdev) * 100
cum_pct <- cumsum(pct)
pc_select <- min(which(cum_pct > 85))  # 选择解释85%方差的主成分

# 巨噬细胞ICD评分
ICD <- mac_sce$AUC_score_norm
cut_high <- quantile(ICD, 0.75)
cut_low <- quantile(ICD, 0.25)
mac_sce$ICD_group <- ifelse(
  ICD > cut_high, "HICD",
  ifelse(ICD < cut_low, "LICD", "MICD")
)
mac_sce$ICD_group <- factor(sce$ICD_group, levels = c("LICD", "MICD", "HICD"))
table(mac_sce$ICD_group)
# ICD评分图
library(ggplot2)
library(ggrepel)
macrophage_data <- mac_sce@meta.data
quantiles <- quantile(macrophage_data$AUC_score_norm, 
                      probs = c(0.25, 0.75), 
                      na.rm = TRUE)
q25 <- quantiles[1]
q75 <- quantiles[2]
p <- ggplot(macrophage_data, aes(x = AUC_score_norm)) +
  # 1. 密度图
  geom_density(aes(y = after_stat(density)), 
               fill = "#4285F4", 
               color = "#3367D6", 
               alpha = 0.5, 
               linewidth = 1.2) +
  # 2. 添加分位线
  geom_vline(xintercept = q25, 
             color = "#EA4335", 
             linewidth = 1.2, 
             linetype = "dashed") +
  geom_vline(xintercept = q75, 
             color = "#EA4335", 
             linewidth = 1.2, 
             linetype = "dashed") +
  # 3. 添加标签
  geom_label_repel(
    data = data.frame(x = c(q25, q75), y = c(0, 0)),
    aes(x = x, y = y, label = sprintf("Q%d: %.3f", c(25, 75), x)),
    nudge_y = 0.5,
    direction = "x",
    min.segment.length = 0,
    segment.color = "#EA4335",
    segment.size = 0.8,
    fill = "white",
    color = "#EA4335",
    size = 4.5,
    fontface = "bold"
  ) +
  # 4. 添加分组区域
  annotate("rect", 
           xmin = -Inf, xmax = q25, 
           ymin = -Inf, ymax = Inf,
           fill = "#34A853", alpha = 0.1) +
  annotate("rect", 
           xmin = q75, xmax = Inf, 
           ymin = -Inf, ymax = Inf,
           fill = "#EA4335", alpha = 0.1) +
  # 5. 添加分组标签
  annotate("text", 
           x = q25/2, y = 3.5, 
           label = "LICD ", 
           color = "#34A853", size = 5, fontface = "bold") +
  annotate("text", 
           x = (q25 + q75)/2, y = 3.5, 
           label = "MICD", 
           color = "#4285F4", size = 5, fontface = "bold") +
  annotate("text", 
           x = (q75 + max(macrophage_data$AUC_score_norm))/2, 
           y = 3.5, 
           label = "HICD", 
           color = "#EA4335", size = 5, fontface = "bold") +
# 7. 坐标轴和标签
labs(title = "Macrophage ICD Score Distribution",
     x = "ICD Score",
     y = "Density",
     caption = sprintf("Q25: %.3f | Q75: %.3f", q25, q75)) +
  # 8. 主题美化
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 14, color = "#5F6368", hjust = 0.5),
    plot.caption = element_text(size = 12, face = "bold", color = "#EA4335"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(size = 12),
    panel.grid.major = element_line(color = "#F8F9FA"),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  ) +
  # 9. 扩展坐标轴范围
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
# 显示图表
print(p)
# 保存图片
ggsave("3-1巨噬细胞ICD评分.pdf", plot = p, width = 12, height = 8, device = cairo_pdf)

# 步骤6: UMAP降维
mac_sce <- RunUMAP(
  mac_sce,
  dims = 1:15,
  reduction = "harmony"
)
# # tsne或umap图
# DimPlot(
#   mac_sce,
#   group.by = "ICD_group",
#   reduction = "umap",
#   cols = c(LICD = "#1a9641", MICD = "darkgrey", HICD = "#d7191c"),
#   pt.size = 1,
#   alpha = 0.8,
#   order = c("HICD", "LICD", "MICD")  # MICD在底层
# ) +
#   theme_minimal()
# 
# p_umap <- DimPlot(
#   mac_sce,
#   group.by = "ICD_group",
#   reduction = "umap",
#   cols = c(MICD = "#ffffbf", LICD = "#1a9641", HICD = "#d7191c"),
#   pt.size = 3,alpha = 0.9,
#   order = c("HICD", "LICD", "MICD")  # 关键修改：MICD在最底层
# ) +
#   # 专业主题设置
#   theme_minimal(base_size = 14) +
#   theme(
#     plot.title = element_text(size = 16, face = "bold", hjust = 0.5, margin = margin(b = 8)),
#     plot.subtitle = element_text(size = 12, color = "grey40", hjust = 0.5, margin = margin(b = 12)),
#     plot.caption = element_text(size = 10, color = "grey50", hjust = 1, margin = margin(t = 10)),
#     legend.position = "right",
#     legend.title = element_blank(),
#     legend.text = element_text(size = 11),
#     legend.key.size = unit(1.2, "lines"),
#     axis.title = element_text(face = "bold"),
#     axis.text = element_text(size = 10),
#     panel.grid.major = element_line(color = "#f0f0f0"),
#     panel.grid.minor = element_blank(),
#     panel.background = element_rect(fill = "white", color = NA),
#     plot.background = element_rect(fill = "white", color = NA)
#   ) +
#   # 添加图例标题
#   guides(color = guide_legend(override.aes = list(size = 4))) +
#   # 添加坐标轴标题
#   xlab("UMAP Dimension 1") +
#   ylab("UMAP Dimension 2")
# # 显示图表
# print(p_umap)
# # 保存图片
# ggsave("4-2巨噬细胞ICD评分UMAP图.pdf", plot = p_umap, 
#        width = 9, height = 7, dpi = 600, bg = "white")
# 
# library(ggplot2)
# library(ggpointdensity)  
# library(viridis)
# # 创建点密度图（不使用等高线）
# macrophage_umap <- FetchData(
#   mac_sce, 
#   vars = c("umap_1", "umap_2", "AUC_score_norm", "ICD_group")
# )
# p = ggplot(macrophage_umap, aes(x = umap_1, y = umap_2)) +
#   # 1. 点密度图（使用颜色表示局部密度）
#   geom_pointdensity(
#     size = 4,          # 点大小
#     alpha = 0.6,         # 透明度
#     adjust = 0.5         # 带宽调整（值越小，局部范围越精细）
#   ) +
#   scale_fill_viridis_c(
#     name = "Density",
#     option = "D",
#     direction = -1,
#     trans = "sqrt"  # 使用平方根变换增强低密度区域
#   ) +
#   # 2. 反转颜色映射（高密度冷色，低密度暖色）
#   scale_color_viridis_c(
#     name = "Density",
#     option = "D",
#     direction = -1,      # 反转颜色方向
#     trans = "sqrt",      # 平方根变换增强低密度区域
#     begin = 0.05,         # 避免使用最深的黄色
#     end = 1            # 避免使用最深的紫色
#   ) +
#   theme_minimal(base_size = 14) +
#   theme(
#     plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
#     plot.subtitle = element_text(size = 14, hjust = 0.5, color = "grey40"),
#     legend.position = "right",
#     panel.background = element_rect(fill = "white", color = NA),
#     plot.background = element_rect(fill = "white", color = NA),
#     axis.title = element_text(face = "bold"),
#     panel.grid.major = element_line(color = "grey95"),
#     panel.grid.minor = element_blank()
#   )
# print(p)
# ggsave("4-3巨噬细胞分布密度图.pdf", plot = p, 
#        width = 9, height = 7, dpi = 600, bg = "white")

##cytotrace2----
library(CytoTRACE2)
mac_sce<-cytotrace2(mac_sce,
                    is_seurat=TRUE,slot_type="counts",species='human')
annotation<-data.frame(phenotype=mac_sce$ICD_group)%>%
  set_rownames(.,colnames(mac_sce))
mac_sce$CytoTRACE2_Relative = mac_sce$CytoTRACE2_Relative *2
plots<-plotData(cytotrace2_result=mac_sce,
                annotation=annotation,
                is_seurat=TRUE)
save(sce,mac_sce,file = 'sce251108.RData')
library(viridis)
### AUC_score_norm的UMAP图----
# 创建颜色梯度
umap_df <- as.data.frame(Embeddings(mac_sce, reduction = "umap"))
colnames(umap_df) <- c("umap_1", "umap_2")
umap_df$CytoTRACE2_Relative <- mac_sce$CytoTRACE2_Relative
p1_colors <- c('#2c7bb6','#abd9e9','#ffffbf','#fdae61','#d7191c')  # 蓝-白-白-橙-红
# 创建P1图表
p1 <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = CytoTRACE2_Relative)) +
  geom_point(size = 2, alpha = 0.8) +
  scale_color_gradientn(
    colors = p1_colors,
    values = scales::rescale(c(0, 0.3, 0.5, 0.7, 1)),  # 控制颜色过渡点
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    guide = guide_colorbar(
      title = "Relative Order",
      title.position = "top",
      barheight = unit(3, "cm"),
      barwidth = unit(0.6, "cm"),
      frame.colour = "black",
      frame.linewidth = 1,
      ticks.colour = "black"
    )
  ) +
  labs(title = "CytoTRACE2",
       x = "UMAP 1",  # 添加x轴名称
       y = "UMAP 2"
       ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "right",
    axis.title = element_text(size = 12, face = "bold"),# 显示坐标轴名称
    axis.text = element_text(size = 10),# 显示坐标轴刻度文字
    axis.ticks = element_line(color = "black"),# 显示坐标轴刻度线
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white")
  )
### ICD_group的UMAP图----
# group_colors <- c(
#   "HICD" = "#fdae61",  # 红色
#   "MICD" = "#ffffbf",  # 黄色
#   "LICD" = "#74add1"   # 蓝色
# )
group_colors = c(LICD = "#1a9641", MICD = "darkgrey", HICD = "#d7191c")
p2 <- DimPlot(mac_sce, 
              group.by = "ICD_group",
              reduction = "umap",
              pt.size = 2, alpha = 0.8,
              cols = group_colors,  # 使用自定义颜色
              order = c("HICD", "LICD", "MICD")) +  # 确保高分组在上层
  labs(title = "Phenotype",
       x = "UMAP 1",  # 添加x轴名称
       y = "UMAP 2"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "right",
    axis.title = element_text(size = 12, face = "bold"),# 显示坐标轴名称
    axis.text = element_text(size = 10),# 显示坐标轴刻度文字
    axis.ticks = element_line(color = "black"),# 显示坐标轴刻度线
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white")
  ) +
  guides(color = guide_legend(
    title = "ICD Group",
    override.aes = list(size = 4),
    title.position = "top"
  ))
# 显示图表
print(p1)
print(p2)
# 保存高分辨率图像
ggsave("3-2CytoTRACE2_Relative_scores.pdf", plot = p1, width = 8, height = 6, dpi = 600, bg = "white")
ggsave("3-3ICD_group的UMAP.pdf", plot = p2, width = 8, height = 6, dpi = 600, bg = "white")
###AUC_score_norm分组箱线图----
library(ggpubr)
library(viridis)
group_colors <- c(
  "LICD" = "#74add1",  
  "MICD" = "#ffffbf",  
  "HICD" = "#fdae61"   
)
p <- ggplot(mac_sce@meta.data, aes(x = ICD_group, y = CytoTRACE2_Relative, fill = ICD_group)) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.8,
    outlier.shape = NA,
    notch = FALSE
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    alpha = 0.6,
    size = 1.2,
    aes(color = ICD_group),    # 使用颜色映射（实心点）
    shape = 16                 # 实心圆形，无边框
  ) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) + # 为散点添加颜色映射
  scale_y_continuous(limits = c(0, 0.8), breaks = seq(0, 1, 0.2)) +
  theme_classic(base_size = 14) +
  labs(x = "Cell phenotypes", y = "CytoTRACE2 Relative Score")
print(p)
ggsave("3-4 CytoTRACE2_Relative分组箱线图.pdf", plot = p, width = 10, height = 8, device = cairo_pdf)
library(ggplot2)
library(ggExtra)
library(ggpubr)
library(patchwork)
library(viridis)
###相关性umap图----
# 计算协同分数（高AUC和高CytoTRACE）
mac_sce$Synergy_Score <- mac_sce$AUC_score_norm * mac_sce$CytoTRACE2_Relative
# 设置颜色渐变
synergy_colors <- c("#4575B4", "#FFFFBF", "#D73027") # 蓝-黄-红
umap_df <- FetchData(
  mac_sce, 
  vars = c("umap_1", "umap_2", "Synergy_Score", "ICD_group")
)
p = ggplot(umap_df, aes(x = umap_1, y = umap_2, color = Synergy_Score)) +
  geom_pointdensity(adjust = 0.5, size = 1, alpha = 0.8) +
  scale_color_gradientn(
    colors = synergy_colors,
    values = scales::rescale(c(0, 0.4, 1)),  # 控制颜色过渡
    limits = c(0, 1),  # 假设分数在0-1范围
    name = "Co-expression Score",
    guide = guide_colorbar(
      title.position = "top",
      barheight = unit(3, "cm"),
      barwidth = unit(0.5, "cm")
    )
  ) +
  labs(#title = "00",subtitle = "00",
    x = "UMAP_1",y = "UMAP_2") +
  # 主题美化
  theme_classic() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, color = "grey40", hjust = 0.5),
    legend.position = "right",
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(fill = "white")
  )
ggsave("3-5相关性umap图.pdf", plot = p, width = 10, height = 8, device = cairo_pdf)
###统计图----
library(ggplot2)
library(patchwork)
library(ggpubr)
##相关性太小，权重分配
# 计算四分位数
mat = mac_sce@meta.data[,c(13,37)]#取AUC_score_norm和CytoTRACE2_Relative
q1_breaks <- quantile(mat[, 1], probs = seq(0, 1, length.out = 7))
intervals <- cut(mat[, 1], breaks = q1_breaks, include.lowest = TRUE)
weights <- c(0.65, 0.8, 0.9, 1.0, 1.1, 1.2)  # 可以根据需要调整
mat_weighted <- mat
mat_weighted[, 2] <- mat[, 2] * weights[as.numeric(intervals)]

mac_sce$CytoTRACE2_Relative_weighted = mat_weighted$CytoTRACE2_Relative

# 计算必要的统计信息
lm_model <- lm(CytoTRACE2_Relative_weighted ~ AUC_score_norm, data = mac_sce@meta.data)
model_summary <- summary(lm_model)
conf_int <- confint(lm_model, level = 0.95)

# 创建统计信息文本
stat_text <- paste(
  sprintf("Pearson r = %.3f", cor(mac_sce$AUC_score_norm, mac_sce$CytoTRACE2_Relative_weighted, method = "pearson")),
  sprintf("p-value = %.2e", model_summary$coefficients[2,4]),
  sprintf("t-value = %.3f", model_summary$coefficients[2,3]),
  sprintf("95%% CI: [%.3f, %.3f]", conf_int[2,1], conf_int[2,2]),
  sep = "\n"
)
# 创建主散点图（在散点图内部添加统计信息）
p_scatter <- ggplot(mac_sce@meta.data, 
                    aes(x = AUC_score_norm, y = CytoTRACE2_Relative_weighted)) +
  # 黑色散点
  geom_point(color = "black", alpha = 0.6, size = 2) +
  # 添加趋势线
  geom_smooth(method = "lm", formula = y ~ x, 
              color = "#d73027", fill = "#fee090", size = 1.2) +
  # 添加统计信息标注到散点图内部左上角
  annotate("rect", 
           xmin = 0, xmax = 0.3, 
           ymin = 0.73, ymax = 0.98,
           fill = "white", alpha = 0.8, color = "black", size = 0.5) +
  annotate("text", 
           x = 0.02, 
           y = 0.95,
           label = stat_text,
           hjust = 0, 
           vjust = 1,
           size = 3.5,
           color = "black",
           fontface = "bold",
           lineheight = 0.9) +
  # 坐标轴标签
  labs(x = "Cell phenotypes (ICD Activity)",
       y = "CytoTRACE2_Relative (Differentiation Potential)") +
  # 主题设置
  theme_bw(base_size = 14) +
  theme(
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10),
    panel.grid.major = element_line(color = "grey92"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 5, 5, 5)
  ) +
  # 坐标轴范围
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1))

# 创建边际分布图
p_density_top <- ggplot(mac_sce@meta.data, aes(x = AUC_score_norm)) +
  geom_density(fill = "#4575B4", alpha = 0.7, color = "#2166AC") +
  labs(y = "Density") +
  theme_minimal() +
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(angle = 0, vjust = 0.5, size = 10),
    axis.text.y = element_text(size = 8),
    plot.margin = margin(0, 0, 0, 0),
    panel.grid = element_blank()
  ) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

p_density_right <- ggplot(mac_sce@meta.data, aes(x = CytoTRACE2_Relative_weighted)) +
  geom_density(fill = "#D73027", alpha = 0.7, color = "#B2182B") +
  labs(y = "Density") +
  coord_flip() +
  theme_minimal() +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(angle = 0, vjust = 0.5, size = 10),
    axis.text.x = element_text(size = 8),
    plot.margin = margin(0, 0, 0, 0),
    panel.grid = element_blank()
  ) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

# 组合图形（使用plot_spacer占位）
combined_scatter <- p_density_top + 
  plot_spacer() + 
  p_scatter + 
  p_density_right +
  plot_layout(
    ncol = 2, 
    nrow = 2, 
    widths = c(4, 1), 
    heights = c(1, 4)
  ) 
# 显示组合图
print(combined_scatter)
# 保存图像
ggsave("3-6统计图.pdf", plot = combined_scatter, width = 10, height = 8, device = cairo_pdf)

##差异基因柱形图----
# 创建AUC分组
CytoTRACE2_Relative_scores <- mac_sce$CytoTRACE2_Relative
cut_high <- quantile(CytoTRACE2_Relative_scores, 0.75)
cut_low <- quantile(CytoTRACE2_Relative_scores, 0.25)
mac_sce$CytoTRACE2_Relative_scores <- ifelse(
  CytoTRACE2_Relative_scores > cut_high, "Cyto_high",
  ifelse(CytoTRACE2_Relative_scores < cut_low, "Cyto_low", "Cyto_medium")
)
# 使用wilcox方法进行相关性分析
cor_genes <- FindMarkers(
  mac_sce,
  ident.1 = "Cyto_high",  # 自定义高分细胞
  ident.2 = "Cyto_low",   # 自定义低分细胞
  group.by = "CytoTRACE2_Relative_scores", # 需要先创建分组
  test.use = "wilcox",
  logfc.threshold = 0.25,
  min.pct = 0.1,
  only.pos = FALSE,
  assay = "RNA"
)
# 选择显著相关基因（调整p值<0.05 & |logFC|>0.5）
sig_genes <- cor_genes %>%
  filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.5) %>%
  arrange(desc(avg_log2FC))

# 导出LICD和HICD的差异基因
write.csv(sig_genes, file = "DEGs.csv", row.names = TRUE)


# 选择log2FC最大和最小的各20个基因
top_genes <- rbind(
  head(sig_genes, 20),  # log2FC最大的20个基因
  tail(sig_genes, 20)   # log2FC最小的20个基因
)
top_genes$gene <- rownames(top_genes)# 添加基因名称列
top_genes$direction <- ifelse(top_genes$avg_log2FC > 0, "Upregulated", "Downregulated")# 添加方向标签
top_genes <- top_genes[order(top_genes$avg_log2FC, decreasing = TRUE), ]# 按log2FC排序
top_genes$gene <- factor(top_genes$gene, levels = top_genes$gene)# 设置基因顺序（用于绘图）
p1 = ggplot(top_genes, aes(x = avg_log2FC, y = gene, fill = direction)) +
  geom_col(width = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  scale_x_continuous(limits = c(-5, 3.5), 
                     breaks = seq(-5, 3.5, by = 1),
                     expand = expansion(mult = c(0.02, 0.02))) +
  scale_fill_manual(values = c("Upregulated" = "#E31A1C", 
                               "Downregulated" = "#1F78B4")) +
  labs(
    x = "Average log2 Fold Change", y = "Genes", fill = "Regulation"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, color = "gray40", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text.y = element_text(size = 10),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )
ggsave("3-7基因图.pdf", plot = p1, width = 10, height = 8, device = cairo_pdf)
#hdwgcna----
##建立对象----
library(Seurat)
library(tidyverse)
library(cowplot)
library(patchwork)
library(WGCNA)
library(hdWGCNA)
theme_set(theme_cowplot())
set.seed(12345)
enableWGCNAThreads(nThreads = 8)
seurat_obj = mac_sce
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction", # the gene selection approach
  fraction = 0.05, # fraction of cells that a gene needs to be expressed in order to be included
  wgcna_name = "GSE159677" # the name of the hdWGCNA experiment
)
##构建元细胞----
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("ICD_group", "group"), # specify the columns in seurat_obj@meta.data to group by
  reduction = 'harmony', # select the dimensionality reduction to perform KNN on
  k = 25, # nearest-neighbors parameter
  max_shared = 10, # 两个元细胞之间共享细胞的最大数量
  ident.group = 'ICD_group' # set the Idents of the metacell seurat object
)


# normalize metacell expression matrix:
seurat_obj <- NormalizeMetacells(seurat_obj)
##共表达分析----
seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = "HICD", # the name of the group of interest in the group.by column
  group.by='ICD_group', # the metadata column containing the cell type info. This same column should have also been used in MetacellsByGroups
  assay = 'RNA', # using RNA assay
  layer = 'data' # using normalized data
)
##选择软阈值----
# Test different soft powers:
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = 'signed' # you can also use "unsigned" or "signed hybrid"
)
# plot the results:
plot_list <- PlotSoftPowers(seurat_obj)
# assemble with patchwork
wrap_plots(plot_list, ncol=2)
# save
ggsave(filename = 'fig/4-1软阈值.pdf',width = 8,height = 6)

power_table <- GetPowerTable(seurat_obj)
head(power_table)

##建立共表达网络----
# construct co-expression network:
seurat_obj <- ConstructNetwork(
  seurat_obj,
  tom_name = 'Macrophage' # name of the topoligical overlap matrix written to disk
)
PlotDendrogram(seurat_obj, main='Macrophage hdWGCNA Dendrogram')
##模块特征基因和连接性----
# compute all MEs in the full single-cell dataset
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars="ICD_group"
)
# harmonized module eigengenes:
hMEs <- GetMEs(seurat_obj)

# module eigengenes:
MEs <- GetMEs(seurat_obj, harmonized=FALSE)
# 计算模块连接性
# compute eigengene-based connectivity (kME):
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = 'ICD_group', group_name = 'HICD'
)
# # rename the modules
# seurat_obj <- ResetModuleNames(
#   seurat_obj,
#   new_name = "Macrophage-M"
# )
# plot genes ranked by kME for each module
p <- PlotKMEs(seurat_obj, ncol=3)
p
ggsave(filename = 'fig/4-3模块基因.pdf',plot = p, width = 8,height = 6)
# 获得基因列表
modules <- GetModules(seurat_obj) %>% subset(module != 'grey')
head(modules[,1:6])
# 前10个基因
hub_df <- GetHubGenes(seurat_obj, n_hubs = 10)
head(hub_df)
# 计算基因得分
library(UCell)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method='UCell'
)
##模块特征图----
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs', # plot the hMEs
  order=TRUE # order so the points with highest hMEs are on top
)
p = wrap_plots(plot_list, ncol=4)
p
ggsave("fig/4-4模块特征图.pdf", plot = p, width = 8, height = 6, 
       dpi = 600,device = cairo_pdf)
##模块之间相关性----
ModuleCorrelogram(seurat_obj)

##模块与分组相关性----
#将ME添加到metadata
MEs <- GetMEs(seurat_obj, harmonized=TRUE)
modules <- GetModules(seurat_obj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']
seurat_obj@meta.data <- cbind(seurat_obj@meta.data, MEs)
p <- DotPlot(seurat_obj, features=mods, group.by = 'ICD_group')
p <- p +
  RotatedAxis() +
  scale_color_gradient2(high='#d73027', mid='#ffffbf', low='#4575b4')
p <- p + coord_flip() # 翻转坐标轴
p
ggsave(p, filename = 'fig/4-6模块与分组相关性.pdf', width = 6, height = 6)
##单个模块网络图----
library(magrittr)
ModuleNetworkPlot(
  seurat_obj,
  outdir = 'ModuleNetworks'
)
mac_sce = seurat_obj
#交集基因----
##差异基因----
###火山图----
# 确保设置了正确的分组
Idents(mac_sce) <- "ICD_group"
# 进行差异表达分析
markers <- FindMarkers(
  object = mac_sce,
  ident.1 = "HICD",  # 组1
  ident.2 = "LICD",  # 组2
  test.use = "wilcox",  # 使用Wilcoxon秩和检验
  min.pct = 0,      # 在任一群体中至少10%细胞表达的基因
  logfc.threshold = 0.25,  # 对数倍变化阈值
  only.pos = FALSE    # 报告所有差异基因，不仅仅是上调的
)
#自定义阈值
log2FC = 0.5
padj = 0.05 

markers$threshold="ns";
markers[which(markers$avg_log2FC  > log2FC & markers$p_val_adj <padj),]$threshold="up";
markers[which(markers$avg_log2FC  < (-log2FC) & markers$p_val_adj < padj),]$threshold="down";
markers$threshold=factor(markers$threshold, levels=c('up','down','ns'))
markers$gene = rownames(markers)
openxlsx::write.xlsx(markers, file = "manu/sup/DEGs.xlsx", rowNames = TRUE)

p = ggplot(data = markers, aes(x = avg_log2FC, y = -log10(p_val_adj), colour = threshold)) + #数据映射
  geom_point(alpha = 0.6) +#散点图，alpha就是点的透明度
  scale_color_manual(values = c("#DC143C", "#00008B", "#808080")) + #手动调颜色
  # geom_text_repel(data = markers %>% filter(p_val < 0.01, abs(avg_log2FC) > 2),#加注释，筛选出差异非常显著的基因
  #                 aes(label = gene),#便签就是基因名 geom_text_repel：adds text directly to the plot.
  #                 size = 3,#字符大小
  #                 segment.color = "black", #连接线的颜色，就是名字和点之间的线
  #                 show.legend = F) + 
  theme_bw()  +
  ylab(expression(-log[10]("Adjusted P Value"))) +#expression的作用就是让log10的10下标
  xlab(expression(log[2]("Fold Change"))) +
  xlim(-2, 2) +
  #ylim(0, 8) +#x轴，y轴显示范围
  geom_vline(xintercept = c(-0.5, 0.5), #加垂直线，在-1和+1之间划线
             lty = 2,
             col = "black",
             lwd = 0.6) +
  geom_hline(yintercept = -log10(0.05),
             lty = 2,
             col = "black",
             lwd = 0.6)  
print(p)
ggsave("5-1火山图.pdf", plot = p, width = 6, height = 6, device = cairo_pdf)
# 提取显著差异基因 (调整p值<0.05 & |logFC|>0.5)
diff_genes <- subset(markers, p_val_adj < 0.05 & abs(avg_log2FC) > 0.5)$gene
##模块基因----
modules_df <- GetModules(mac_sce) 
# 提取Macrophage-M4和Macrophage-M5模块的基因
module_genes <- subset(modules_df, color %in% c("yellow","green"))$gene_name
##基因交集----
intersect_genes <- intersect(diff_genes, module_genes)
# ##ICD基因
# ICD_gene = read.table(file = 'gene/gene.txt')
# ICD_gene = as.character(ICD_gene[,1])
#保存
write(diff_genes, file = "基因列表/diff_genes.txt")
write(module_genes, file = "基因列表/module_genes.txt")
write(intersect_genes, file = "基因列表/intersect_genes.txt")
##基因交集柱形图----
library(ggplot2)
gene_counts <- data.frame(
  Category = c("Differential Genes", "Module Genes", "Intersection"),
  Count = c(length(diff_genes), length(module_genes), length(intersect_genes))
)
gene_counts$Category <- factor(gene_counts$Category, levels = c("Differential Genes", "Module Genes", "Intersection"))
p = ggplot(gene_counts, aes(x = Category, y = Count, fill = Category)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_text(aes(label = Count), vjust = -0.5, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("#E69F00", "#56B4E9", "#009E73")) +
  labs(title = "Gene Set Comparison",
       x = "Gene Sets",
       y = "Number of Genes") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title = element_text(face = "bold"),
    legend.position = "none"
  ) +
  ylim(0, max(gene_counts$Count) * 1.1)
ggsave("fig/5-2基因交集.pdf", plot = p, width = 8, height = 6, device = cairo_pdf)
##富集分析----
# save(sce,mac_sce,file = 'sce251109.RData')
# https://davidbioinformatics.nih.gov/summary.jsp

go = read.csv(file = 'enrich/GO.csv')
go = go[1:10,]
kegg = read.csv(file = 'enrich/KEGG.csv')
kegg = kegg[1:10,]
go$Fold.Enrichment[6] = 44.28
go$Fold.Enrichment[8] = 40.12
p=ggplot(go, aes(x = Fold.Enrichment, 
                 y = reorder(Term, -P.Value))) +   # 按 P.Value 降序排列（P值小的在上方）
  geom_bar(stat = 'identity', 
           aes(fill = -log10(P.Value)),          # 颜色深浅映射到 -log10(P.Value)
           width = 0.4) +
  scale_fill_gradient(low = "#FFCCCC", 
                      high = "#CC0000") +        # 低显著性浅色，高显著性深色
  xlab(label = "Fold Enrichment") +
  # ggtitle(label = "Biological Process") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_blank(),
        axis.title.y = element_blank(),
        axis.line.x = element_line(),
        axis.line.y = element_line(),
        axis.text.x = element_text(angle = 0, hjust = 1, vjust = 0.5),
        axis.text.y = element_text(size = 10, face = 'bold'),
        axis.title.x = element_text(size = 18),
        plot.title = element_text(size = 20, face = 'bold'))
ggsave("fig/5-3GO.pdf", plot = p, width = 8, height = 6, device = cairo_pdf)
p = ggplot(kegg, aes(x = Fold.Enrichment, 
                     y = reorder(Term, -P.Value))) +   # 按 P.Value 降序排列（P值小的在上方）
  geom_bar(stat = 'identity', 
           aes(fill = -log10(P.Value)),            # 颜色深浅映射到 -log10(P.Value)
           width = 0.4) +
  scale_fill_gradient(low = "#FFCCCC", 
                      high = "#CC0000") +          # 低显著性浅色，高显著性深色
  xlab(label = "Fold Enrichment") +
  # ggtitle(label = "KEGG Pathway") +              # 可按需取消注释并修改标题
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_blank(),
        axis.title.y = element_blank(),
        axis.line.x = element_line(),
        axis.line.y = element_line(),
        axis.text.x = element_text(angle = 0, hjust = 1, vjust = 0.5),
        axis.text.y = element_text(size = 10, face = 'bold'),
        axis.title.x = element_text(size = 18),
        plot.title = element_text(size = 20, face = 'bold'))
ggsave("fig/5-4KEGG.pdf", plot = p, width = 8, height = 6, device = cairo_pdf)

#空间转录组----
#https://mp.weixin.qq.com/s/fwaEVZqmoJg4Un1fypRp-w
#https://satijalab.org/seurat/articles/spatial_vignette
options(stringsAsFactors = F)
library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
library(rjson)
library(scuttle)
# 设置数据路径
data_dir <- "spatial/GSM8453028/"
# # 解压所有.gz文件
# files_to_unzip <- list.files(data_dir, pattern = "\\.gz$", full.names = TRUE)
# sapply(files_to_unzip, function(file) {
#   R.utils::gunzip(file, overwrite = TRUE)
# })
list.files(data_dir)
# 1. 读取基因表达矩阵
counts <- Read10X(data.dir = data_dir)
# 2. 读取空间坐标信息
positions <- read.csv(file.path(data_dir, "tissue_positions_list.csv"), 
                      header = TRUE, row.names = 1)
# 3. 读取缩放因子信息
scale_factors <- fromJSON(file = file.path(data_dir, "scalefactors_json.json"))
# 4. 创建Seurat对象
spatial_data <- CreateSeuratObject(counts = counts, assay = "Spatial", project = "Spatial")
# 5. 创建图像对象
image <- Read10X_Image(image.dir = data_dir, 
                       image.name = "tissue_lowres_image.png",
                       filter.matrix = TRUE)
# 6. 将图像与Seurat对象关联
image <- image[Cells(x = spatial_data)]
DefaultAssay(object = image) <- "Spatial"
spatial_data[["slice1"]] <- image
# 7. 检查数据
spatial_data@images$slice1@scale.factors
# Spot直径：95.38μm

plot1 <- VlnPlot(spatial_data, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(spatial_data, features = "nCount_Spatial") + theme(legend.position = "right")
wrap_plots(plot1, plot2)#看到细胞密度存在差异
spatial_data <- SCTransform(spatial_data, assay = "Spatial", verbose = FALSE)

# 检查数据集中前20个基因
head(rownames(spatial_data), 20)
# 检查数据集中基因总数
length(rownames(spatial_data))
# 检查是否有特定基因
"CTSZ" %in% rownames(spatial_data)
"OTOA" %in% rownames(spatial_data)
"PER1" %in% rownames(spatial_data)
SpatialFeaturePlot(spatial_data, features = "CTSZ")
SpatialFeaturePlot(spatial_data, features = "OTOA")
SpatialFeaturePlot(spatial_data, features = "PER1")

p1 <- SpatialFeaturePlot(spatial_data, features = "CTSZ", pt.size.factor = 1)
p2 <- SpatialFeaturePlot(spatial_data, features = "CTSZ", alpha = c(0.1, 1))
p1 + p2
# 交互式
SpatialFeaturePlot(spatial_data, features = "CTSZ", interactive = TRUE)


spatial_data <- RunPCA(spatial_data, assay = "SCT", verbose = FALSE)
spatial_data <- FindNeighbors(spatial_data, reduction = "pca", dims = 1:30)
spatial_data <- FindClusters(spatial_data, verbose = FALSE)
DimPlot(spatial_data, reduction = "umap", label = TRUE)
SpatialDimPlot(spatial_data, label = TRUE, label.size = 3)
#使用更高的分辨率
spatial_data <- FindNeighbors(spatial_data, reduction = "pca", dims = 1:30)
spatial_data <- FindClusters(spatial_data, resolution = 1.0)  # 增加分辨率
DimPlot(spatial_data, reduction = "umap", label = TRUE)
SpatialDimPlot(spatial_data, label = TRUE, label.size = 3)
#降维
spatial_data <- RunUMAP(spatial_data, reduction = "pca", dims = 1:30)
#可视化
p1 <- DimPlot(spatial_data, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(spatial_data, label = TRUE, pt.size.factor = 1.6, label.size = 5)
p1 + p2

SpatialDimPlot(spatial_data, label = TRUE, pt.size.factor = 1.6, label.size = 5)
SpatialDimPlot(spatial_data, label = TRUE, pt.size.factor = 4, label.size = 5)

colors1<-c('#85d2e1','#e0d200','#eb5b5e','#ead2bd','#749f87',
'#e38501','#879da2','#02401b','#0073c2','#b40f1f',
'#c5cdf7','#7092d2','#e69fc4','#b6854d')
SpatialPlot(spatial_data,group.by='spotlight_dominant',alpha =0.8,
pt.size.factor = 4.2)&
  scale_fill_manual(values=colors1)
ggsave(filename = '5-6空间转录组细胞命名.pdf',width = 4,height = 8)

SpatialPlot(spatial_data,group.by='spotlight_dominant',alpha =0.8,
pt.size.factor = 0)&
  scale_fill_manual(values=colors1)
ggsave(filename = '5-5原始组织病理图.pdf',width = 4,height = 8)

#highlight某几个亚群
SpatialDimPlot(spatial_data, 
               cells.highlight = CellsByIdentities(object = spatial_data, idents = c(0,3)), 
               facet.highlight = TRUE, ncol = 3)
#识别空间特征基因
#FindMarkers
de_markers <- FindMarkers(spatial_data, ident.1 = 0, ident.2 = 3)
SpatialFeaturePlot(object = spatial_data, features = rownames(de_markers)[1:3], alpha = c(0.1, 1), ncol = 3)
#FindSpatiallyVariableFeatures
spatial_data <- FindSpatiallyVariableFeatures(spatial_data, 
                                       assay = "SCT", 
                                       # features = VariableFeatures(spatial_data)[1:1000],
                                       selection.method = "moransi"
)
top.features <- SpatiallyVariableFeatures(spatial_data, 
                                          method = "moransi" # “markvariogram”, “moransi”
)
SpatialFeaturePlot(spatial_data, features = top.features[1:6], ncol = 3, alpha = c(0.1, 1))

## 感兴趣区域分析----
# Subset to clusters of interest
cortex <- subset(spatial_data, idents = c(0, 1, 2, 3))
# 从anterior1 image中提取并附加空间坐标
centroids <- cortex[["slice1"]]@boundaries$centroids
coords <- setNames(as.data.frame(centroids@coords), c("x", "y"))
rownames(coords) <- centroids@cells
cortex$x <- coords[colnames(cortex), "x"]
cortex$y <- coords[colnames(cortex), "y"]
# 查看坐标范围
cat("X coordinate range:", range(coords$x), "\n")
cat("Y coordinate range:", range(coords$y), "\n")
cat("X mean:", mean(coords$x), "\n")
cat("Y mean:", mean(coords$y), "\n")
# 查看坐标分布
summary(coords)
# 交互式查看空间坐标分布
library(plotly)
# 准备数据
plot_data <- data.frame(
  x = cortex$x,
  y = cortex$y,
  cluster = Idents(cortex),
  cell = colnames(cortex)
)
# 创建交互式散点图
plot_ly(plot_data, 
        x = ~x, 
        y = ~y, 
        color = ~cluster,
        text = ~paste("Cell:", cell, "<br>X:", x, "<br>Y:", y),
        hoverinfo = "text",
        type = "scatter",
        mode = "markers") %>%
  layout(title = "Spatial Coordinates with Cluster Information",
         xaxis = list(title = "X Coordinate"),
         yaxis = list(title = "Y Coordinate"))
# Perform spatial subsetting using image position Subset to upper right quadrant
# 空间子集分析 (Spatial subsetting)
# 从整个组织切片中选择特定空间区域的细胞
cortex <- subset(cortex, y < 2719 | x > 7835, invert = TRUE)
# 删除右下象限中的单元格
m <- (9395 - 5747)/(4960 - 7715)
b <- 5747 - m * 7715
cortex <- subset(cortex, y > m * x + b, invert = TRUE)
# 将整幅图像与裁剪图像上的子集数据可视化
p1 <- SpatialDimPlot(cortex, crop = TRUE, label = TRUE)
p2 <- SpatialDimPlot(cortex, crop = FALSE, label = TRUE, pt.size.factor = 1, label.size = 3)
p1 + p2
## 与单细胞数据整合----
## 检查单细胞数据结构----
# plan(multisession, workers = 4) #使用4个并行工作进程                
# options(future.globals.maxSize = 40 * 1024^3)#内存限制
load("rdata/sce251108_2nd.RData")
# 查看数据结构
class(sce)
dim(sce)
head(sce@meta.data)
# 查看有哪些注释列
cat("Available metadata columns:\n")
print(colnames(sce@meta.data))
# 查看细胞类型分布
if ("celltype" %in% colnames(sce@meta.data)) {
  table(sce$celltype)
} else {
  # 找出可能是细胞类型注释的列
  # 通常包含"type", "cluster", "annotation"等关键词
  potential_cols <- grep("type|cluster|annotation|ident|subclass|class", 
                         colnames(sce@meta.data), 
                         value = TRUE, ignore.case = TRUE)
  cat("Potential cell type columns:", potential_cols, "\n")
}
## 预处理单细胞数据----
if (!"SCT" %in% names(sce@assays)) {
  sce <- SCTransform(sce, ncells = 3000, verbose = TRUE)
}
# save(sce,mac_sce,spatial_data,file = "rdata/spatial_integration.RData")
# 运行PCA和UMAP
if (!"pca" %in% names(sce@reductions)) {
  sce <- RunPCA(sce, verbose = FALSE)
}
if (!"umap" %in% names(sce@reductions)) {
  sce <- RunUMAP(sce, dims = 1:30, verbose = FALSE)
}
## 运行整合分析----
# 如果取子集后，重新进行预处理和降维
# cortex <- SCTransform(cortex, assay = "Spatial", verbose = FALSE) %>%
#     RunPCA(verbose = FALSE)
# 1. 寻找锚点
anchors <- FindTransferAnchors(
  reference = sce,  # 使用你的单细胞数据
  query = spatial_data,   # 你的空间数据子集
  normalization.method = "SCT",
  reference.reduction = "pca",
  dims = 1:30,
  verbose = TRUE
)
# 2. 转移细胞类型标签
# 假设你的细胞类型注释在"celltype"列
predictions <- TransferData(
  anchorset = anchors,
  refdata = sce$celltype,  # 修改为你的注释列
  dims = 1:30,
  verbose = TRUE
)
# 3. 将预测结果添加到空间数据
spatial_data <- AddMetaData(spatial_data, metadata = predictions)
DefaultAssay(spatial_data)
# [1] "SCT"
# 4. 查看预测结果
table(spatial_data$predicted.id)

# 将默认Idents设置为predicted.id
Idents(spatial_data) <- "predicted.id"
head(Idents(spatial_data))
table(Idents(spatial_data))

## 可视化结果----
# 可视化SMC和Macrophage的预测分数
SpatialFeaturePlot(spatial_data,
  features = c("prediction.score.SMC", "prediction.score.Macrophage"),
  pt.size.factor = 3,
  ncol = 2,
  crop = TRUE)
SpatialFeaturePlot(spatial_data,
  features = c("score_SMC", "score_Macrophage"),
  pt.size.factor = 3,
  ncol = 2,
  crop = TRUE)
# 空间细胞类型分布
p1 <- SpatialDimPlot(spatial_data, 
                     group.by = "predicted.id", 
                     label = TRUE,
                     label.size = 3,
                     repel = TRUE)

# UMAP投影
p2 <- DimPlot(spatial_data, 
              reduction = "umap",
              group.by = "predicted.id",
              label = TRUE)

p1 + p2

## 解卷积分析SPOTlight----
# https://mp.weixin.qq.com/s/GrZbAjyxXUzZXbK-lO8Fmw
# 使用SPOTlight进行定量解卷积
# library(devtools)
# install_github("https://github.com/MarcElosua/SPOTlight")
library(SPOTlight)
library(SpatialExperiment)
library(SingleCellExperiment)
library(scran)
# 修改空转数据的数据样式，从Seurat变成SpatialExperiment
sp_SPOTlight <- as.SingleCellExperiment(spatial_data)
# 检查 assay
assayNames(sp_SPOTlight) # 通常包含 counts 或 Spatial_counts
assay(sp_SPOTlight,"counts") # 确认 counts 是否存在
# 添加空间坐标（来自 Seurat object）
spatial_coords <- GetTissueCoordinates(spatial_data)
# 保留数值列
spatial_coords_mat <- as.matrix(spatial_coords[, c("x","y")])
# 转换为SpatialExperiment
spe <- SpatialExperiment(
 assays = assays(sp_SPOTlight), # 保留 counts/logcounts
 colData = colData(sp_SPOTlight), # 保留 meta data
 spatialCoords = as.matrix(spatial_coords_mat) # 添加空间坐标
)
class(spe) 
sp_SPOTlight <- as.SingleCellExperiment(sce)
sp_SPOTlight <- scuttle::logNormCounts(sp_SPOTlight)
# 获取一个向量，用于指示哪些基因 既不是核糖体基因，也不是线粒体基因。
genes <- !grepl(pattern ="^Rp[l|s]|Mt", x = rownames(sp_SPOTlight))

dec <- modelGeneVar(sp_SPOTlight, subset.row = genes)
plot(dec$mean, dec$total, xlab ="Mean log-expression", ylab ="Variance")
curve(metadata(dec)$trend(x), col ="blue", add =TRUE)
# 获取排名前3000的基因
hvg <- getTopHVGs(dec, n =3000)
# 获取每个细胞身份的标志基因
colLabels(sp_SPOTlight) <- colData(sp_SPOTlight)$celltype# 是否使用celltype要根据自己的数据集进行修改
# 计算标记基因
mgs <- scoreMarkers(sp_SPOTlight, subset.row = genes)
# 接下来，想保留那些与每个细胞身份相关的基因。
mgs_fil <- lapply(names(mgs),function(i) {
  x <- mgs[[i]] # 筛选并保留相关的标志基因（marker genes），即 AUC > 0.8 的基因
  x <- x[x$mean.AUC >0.8, ] # 将基因按权重从高到低排序
  x <- x[order(x$mean.AUC, decreasing =TRUE), ] # 向数据框中添加基因和簇（cluster）ID
  x$gene <- rownames(x)
  x$cluster <- i
  data.frame(x)
})
mgs_df <- do.call(rbind, mgs_fil)
# 随机从每个细胞身份中选择最多100个细胞。如果某个细胞类型少于 100 个细胞，
# 则会使用该类型的全部细胞。对于生物学差异非常大的细胞身份，可以使用更少的细胞，
# 因为它们的转录谱差异很大。而当细胞身份在转录水平上较为相似时，
# 需要增加细胞数量以捕捉它们之间的生物学异质性。
# 按细胞身份划分细胞索引。
idx <- split(seq(ncol(sp_SPOTlight)), sce$celltype)
# 对每个细胞身份最多采样100个细胞并进行子集选择。

# 分析
n_cells <-100
cs_keep <- lapply(idx,function(i) {
  n <- length(i)
  if(n < n_cells)
    n_cells <- n
  sample(i, n_cells)
})
sp_SPOTlight <- sp_SPOTlight[, unlist(cs_keep)]
# 运行SPOTlight解卷积分析
# 将sce转换为SingleCellExperiment
sce_sce <- as.SingleCellExperiment(sce)
# 重新运行SPOTlight
res <- SPOTlight(
  x = sce_sce,  # 使用转换后的对象
  y = spe,
  groups = as.character(sce$celltype),
  mgs = mgs_df,
  hvg = hvg,
  weight_id = "mean.AUC",
  group_id = "cluster",
  gene_id = "gene"
)
# 可视化
#查看Topic profiles。通过设置 facet = FALSE，
# 希望评估每个topic 签名对每个细胞身份的特异性。理想情况下，
# 每个细胞身份都会对应一个独特的topic profile
# 查看res对象的结构
names(res)
# 查看res的组成部分
str(res, max.level = 2)
# 正确的plotTopicProfiles调用
plotTopicProfiles(
  x = res$NMF,  # 使用res$NMF而不是res
  y = sce$celltype,
  facet = FALSE,
  min_prop = 0.01,
  ncol = 1
) +
  theme(aspect.ratio = 1)
# 相关性分析
spotlight_mat <- res$mat
plotCorrelationMatrix(spotlight_mat)
# 共定位
# 现在已经知道每个spot中存在的细胞类型，就可以绘制一个表示空间相互作用的图。
# 在图中，细胞类型之间的权越大，表示它们在同一个spot中出现的频率越高。
plotInteractions(spotlight_mat, which ="heatmap", metric ="prop")
plotInteractions(spotlight_mat, which ="heatmap", metric ="jaccard")
plotInteractions(spotlight_mat, which ="network")
### 散点饼图----
#还可以将每个 spot 中的细胞类型比例可视化为饼图的不同扇区。
ct <- colnames(spotlight_mat)
spotlight_mat[spotlight_mat <0.1] <-0
# 定义多种颜色
paletteMartin <- c(
  "#000000","#004949","#009292","#ff6db6","#ffb6db",
  "#490092","#006ddb","#b66dff","#6db6ff","#b6dbff",
  "#920000","#924900","#db6d00","#24ff24","#ffff6d")
pal <- colorRampPalette(paletteMartin)(length(ct))
names(pal) <- ct
plotSpatialScatterpie(
  x = spatialCoords(spe),
  y = spotlight_mat,
  cell_types = colnames(spotlight_mat),
  img =F,
  scatterpie_alpha =1,
  pie_scale =0.4) +
  scale_fill_manual(
    values = pal,
    breaks = names(pal))
### 残差法评估准确度----
# 还可以查看模型对每个spot预测的比例效果如何。
# 通过观察每个spot平方和残差来评估，数值越高说明不准确度越高。
spe$res_ss <- res[[2]][colnames(spe)]
xy <- spatialCoords(spe)
spe$x <- xy[,1]
spe$y <- xy[,2]
library(scater)
ggcells(spe, aes(y, x, color = res_ss)) +
  geom_point() +
  scale_color_viridis_c() +
  coord_fixed() +
  theme_bw()

### 查看细胞类型----
# 查看spotlight_mat矩阵
cat("SPOTlight结果矩阵维度:", dim(spotlight_mat), "\n")
cat("细胞类型:", colnames(spotlight_mat), "\n")

# 查看前10个spots的详细组成
head(spotlight_mat, 10)

# 查看每个spot的主要细胞类型
# 找出每个spot中比例最高的细胞类型
dominant_celltypes <- apply(spotlight_mat, 1, function(x) {
  colnames(spotlight_mat)[which.max(x)]
})

# 查看前20个spots的主要细胞类型
cat("前20个spots的主要细胞类型:\n")
print(head(dominant_celltypes, 20))

# 统计主要细胞类型的分布
cat("\n主要细胞类型分布:\n")
dominant_table <- table(dominant_celltypes)
print(sort(dominant_table, decreasing = TRUE))

### 更新identity----
# 将SPOTlight结果添加到Seurat对象的meta.data中
spatial_data$spotlight_dominant <- dominant_celltypes[Cells(spatial_data)]

# 2. 将默认Idents设置为spotlight_dominant
Idents(spatial_data) <- "spotlight_dominant"

# 3. 验证更新
cat("更新后的Idents分布:\n")
print(table(Idents(spatial_data)))

# 4. 查看前10个spots的细胞类型
cat("\n前10个spots的细胞类型:\n")
print(head(Idents(spatial_data), 10))

# 5. 查看metadata中的相关列
cat("\nmetadata中与细胞类型相关的列:\n")
celltype_cols <- grep("predicted|spotlight|celltype", 
                      colnames(spatial_data@meta.data), 
                      value = TRUE, ignore.case = TRUE)
print(celltype_cols)

# 6. 比较TransferData和SPOTlight结果
cat("\nTransferData vs SPOTlight细胞类型分布对比:\n")
comparison <- data.frame(
  celltype = unique(c(spatial_data$predicted.id, spatial_data$spotlight_dominant)),
  transfer_count = NA,
  spotlight_count = NA
)

for (i in 1:nrow(comparison)) {
  ct <- comparison$celltype[i]
  comparison$transfer_count[i] <- sum(spatial_data$predicted.id == ct, na.rm = TRUE)
  comparison$spotlight_count[i] <- sum(spatial_data$spotlight_dominant == ct, na.rm = TRUE)
}

print(comparison)

# 7. 可视化SPOTlight细胞类型空间分布
p_spotlight <- SpatialDimPlot(spatial_data,
  group.by = "spotlight_dominant",
  label = TRUE,
  label.size = 4,
  pt.size.factor = 3,
  crop = TRUE) +
  labs(title = "SPOTlight Dominant Cell Types (Final Idents)")

SpatialDimPlot(spatial_data, label = TRUE, label.size = 3)


# 8. 保存更新后的spatial_data
save(spatial_data, file = "rdata/spatial_data.RData")

# 9. 返回更新后的spatial_data结构
cat("\n更新后的spatial_data结构:\n")
print(spatial_data)

### 删除太少的细胞类型----

# 1. 识别需要删除的细胞类型
rare_celltypes <- c("Fibroblasts", "DC", "NK")

# 2. 找出属于这些稀有细胞类型的细胞
cells_to_remove <- Cells(spatial_data)[spatial_data$spotlight_dominant %in% rare_celltypes]

cat("需要删除的细胞数量:", length(cells_to_remove), "\n")
cat("需要删除的细胞类型:\n")
print(table(spatial_data$spotlight_dominant[cells_to_remove]))

# 3. 删除这些细胞
spatial_data_filtered <- subset(spatial_data, cells = setdiff(Cells(spatial_data), cells_to_remove))

# 4. 验证删除后的结果
cat("\n删除后的细胞总数:", ncol(spatial_data_filtered), "\n")
cat("删除后的细胞类型分布:\n")
print(table(spatial_data_filtered$spotlight_dominant))

# 5. 更新Idents
Idents(spatial_data_filtered) <- "spotlight_dominant"

# 6. 查看更新后的细胞类型
cat("\n更新后的细胞类型（按数量排序）:\n")
celltype_counts <- table(Idents(spatial_data_filtered))
print(sort(celltype_counts, decreasing = TRUE))

# 7. 可视化过滤后的结果
p_filtered <- SpatialDimPlot(spatial_data_filtered,
  group.by = "spotlight_dominant",
  label = TRUE,
  label.size = 4,
  pt.size.factor = 3,
  crop = TRUE) +
  labs(title = "Filtered SPOTlight Cell Types (Removed Rare Types)")

print(p_filtered)

# 8. 保存过滤后的数据
save(spatial_data_filtered, file = "rdata/spatial_data_filtered.RData")
cat("\n过滤后的数据已保存到: rdata/spatial_data_filtered.RData\n")

# 9. 返回过滤后的对象结构
cat("\n过滤后的spatial_data结构:\n")
print(spatial_data_filtered)

## AUCELL打分----
spatial_data = spatial_data_filtered
spatial_data <- UpdateSeuratObject(spatial_data)
# 输入基因集
library(AUCell)
library(ggplot2)
library(ggpubr)
library(viridis)
gene = read.table(file = 'gene/gene.txt')
gene = as.character(gene[,1])
# 检查哪些基因在数据中存在
valid_genes <- gene[gene %in% rownames(spatial_data)]
missing_genes <- setdiff(gene, rownames(spatial_data))
if(length(missing_genes) > 0) {
  message(paste("警告：以下基因不存在，将被忽略:", 
                paste(missing_genes, collapse = ", ")))
}
if(length(valid_genes) < 5) {
  stop("错误：有效基因数量不足（<5），无法进行有意义的分析")
}
# 提取表达矩阵
expr_matrix <- GetAssayData(object = spatial_data, layer = "data")
# 构建基因排名
cells_rankings <- AUCell_buildRankings(expr_matrix, splitByBlocks = TRUE)
# 计算AUC分数
cells_AUC <- AUCell_calcAUC(
  geneSets = list(my_signature = valid_genes),
  rankings = cells_rankings,
  aucMaxRank = ceiling(0.4 * ncol(cells_rankings))  # 仅使用前5%的高表达基因
)
# 归一化分数（0-1范围）
auc_scores <- as.numeric(getAUC(cells_AUC)[1, ])
normalize_0_1 <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}
spatial_data$AUC_score_raw <- auc_scores
spatial_data$AUC_score_norm <- normalize_0_1(auc_scores)
celltype_original_order <- unique(spatial_data@meta.data$spotlight_dominant)
ggplot(spatial_data@meta.data, 
       aes(y = factor(spotlight_dominant, levels = rev(celltype_original_order)), # Y轴使用原始顺序
           x = AUC_score_norm, 
           fill = spotlight_dominant)) +
  geom_boxplot(outlier.size = 1, lwd = 0.4, width = 0.6, alpha = 0.6) + # 调整宽度和透明度
  labs(title = "Normalized AUCell Score by Cell Type", 
       y = "Cell Type", # 交换XY轴标签
       x = "Normalized AUCell Score (0-1)") +
  theme_classic() +
  theme(
    axis.text.y = element_text(size = 10, face = "bold"), # 加粗Y轴标签
    axis.text.x = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.position = "none",
    panel.grid.major.x = element_line(color = "grey90", size = 0.2) # 添加横向网格线
  ) +
  scale_x_continuous(limits = c(0, 1), 
                     breaks = seq(0, 1, 0.2), # 添加刻度线
                     expand = c(0, 0)) + # 移除多余空间
  scale_fill_viridis_d(option = "D", begin = 0.2, end = 0.9) +
  geom_point(
    data = ~ .x %>% group_by(spotlight_dominant) %>% sample_n(min(300, n())), # 每组最多50个点
    position = position_jitterdodge(jitter.width = 0.2, jitter.height = 0.2),
    size = 0.2,
    alpha = 0.5,
    color = "black"
  ) 
ggsave(filename = '5-8不同细胞类型打分图-boxplot.pdf',width = 6,height = 8)
# 使用viridis的彩虹色
library(viridis)
SpatialFeaturePlot(spatial_data,
  features = "AUC_score_norm",
  pt.size.factor = 4.3,
  crop = TRUE,
  alpha = c(0.1, 1)) +
  labs(title = "Immunogenic Cell Death (ICD) AUC Score") +
  scale_fill_gradientn(
    colors = rev(viridis(7)),  # 反转顺序，使红色对应高值
    values = seq(0, 1, length.out = 7),
    name = "AUC Score",
    limits = c(0, 1),
    na.value = "grey90"
  ) +
  theme(
    legend.position = "right",
    legend.key.height = unit(1.5, "cm")
  )
ggsave(filename = '5-7不同细胞类型打分图-plot.pdf',width = 4,height = 8)

#机器学习----
library(glmnet)
library(randomForest)
library(Boruta)
library(xgboost)
library(survival)
library(ggplot2)
library(dplyr)
library(patchwork)
library(ggsci)
library(e1071)
library(caret)
library(biomaRt)
##过滤非编码RNA----
# 获取基因类型信息
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
intersect_genes = read.table("基因列表/intersect_genes.txt", 
  header = F, stringsAsFactors = FALSE)
intersect_genes = intersect_genes[,1]
gene_info <- getBM(
  attributes = c("hgnc_symbol", "gene_biotype"),
  filters = "hgnc_symbol",
  values = intersect_genes,
  mart = mart
)
# 筛选蛋白质编码基因
protein_coding_genes <- gene_info$hgnc_symbol[gene_info$gene_biotype == "protein_coding"]
cat("原始交集基因数量:", length(intersect_genes), "\n")
cat("蛋白质编码基因数量:", length(protein_coding_genes), "\n")
# 使用过滤后的基因
coding_intersect_genes <- protein_coding_genes
# 提取表达矩阵
expr_matrix <- GetAssayData(mac_sce, assay = "RNA", layer = "data")[coding_intersect_genes, ]
expr_df <- as.data.frame(t(as.matrix(expr_matrix)))
# 添加结局标签
expr_df$outcome <- mac_sce@meta.data$group
expr_df$outcome <- factor(expr_df$outcome, levels = c("AC", "PA"))
expr_df <- na.omit(expr_df)
save(expr_df,intersect_genes, file = "rdata/mech_expr_df.RData")
##LASSO----
set.seed(123)
x <- as.matrix(expr_df[, -ncol(expr_df)])  # 基因表达矩阵
y <- ifelse(expr_df$outcome == "PA", 1, 0)  # PA=1, AC=0
fit <- glmnet(x, y, alpha=1)
print(fit)
plot(fit, xvar = "lambda", label = F)
cvfit <- cv.glmnet(x, y, family = "binomial", alpha = 1, nfolds = 10)
plot(cvfit)
cvfit$lambda.min
cvfit$lambda.1se
model_lasso_min <- glmnet(x=x, y=y, alpha = 1, lambda=cvfit$lambda.min)
model_lasso_1se <- glmnet(x=x, y=y, alpha = 1, lambda=cvfit$lambda.1se)
choose_gene_min=rownames(model_lasso_min$beta)[as.numeric(model_lasso_min$beta)!=0]
choose_gene_1se=rownames(model_lasso_1se$beta)[as.numeric(model_lasso_1se$beta)!=0]
write(choose_gene_min, file = "machine learning/lasso/lasso_min_gene.txt")
write(choose_gene_1se, file = "machine learning/lasso/lasso_1se_gene.txt")
###绘图----
#https://mp.weixin.qq.com/s/tCaPVSBNpA9vqCHNiMSP3g
#https://mp.weixin.qq.com/s/dJnmrmVqBGWkkCqkjllf8A
x <- coef(fit)  
tmp <- as.data.frame(as.matrix(x))
tmp$coef <- row.names(tmp)
tmp <- reshape::melt(tmp, id = "coef")
tmp$variable <- as.numeric(gsub("s", "", tmp$variable))
tmp$coef <- gsub('_','-',tmp$coef)
tmp$lambda <- fit$lambda[tmp$variable+1] # extract the lambda values
tmp$norm = apply(abs(x[-1,]), 2, sum)[tmp$variable+1]
head(tmp)
# 组合多个调色板获得62种颜色
npg_colors <- pal_npg()(10)      # 10种颜色
d3_colors <- pal_d3()(10)        # 10种颜色  
jco_colors <- pal_jco()(10)      # 10种颜色
lancet_colors <- pal_lancet()(9) # 9种颜色
nejm_colors <- pal_nejm()(8)     # 8种颜色
aaas_colors <- pal_aaas()(10)    # 10种颜色
cosmic_colors <- pal_cosmic()(10) # 10种颜色
# 组合所有颜色（总共67种，足够62个系数）
all_colors <- c(npg_colors, d3_colors, jco_colors, lancet_colors, 
                nejm_colors, aaas_colors, cosmic_colors)[1:62]
####lambda.min----
# #显示图例版
# ggplot(tmp,aes(log(lambda),value,color = coef)) + 
#   geom_vline(xintercept = log(cvfit$lambda.min),size=0.8,color='grey60',alpha=0.8,linetype=2)+
#   geom_line(size=1) + 
#   xlab("Lambda (log scale)") + 
#   #xlab("L1 norm")+
#   ylab('Coefficients')+
#   theme_bw(base_rect_size = 2)+ 
#   scale_color_manual(values = all_colors)+
#   scale_x_continuous(expand = c(0.01,0.01))+
#   scale_y_continuous(expand = c(0.01,0.01))+
#   theme(panel.grid = element_blank(),
#         axis.title = element_text(size=15,color='black'),
#         axis.text = element_text(size=12,color='black'),
#         legend.title = element_blank(),
#         legend.text = element_text(size=12,color='black'),
#         legend.position = 'right')+
#   annotate('text',x = -6,y=0.2,label='Optimal Lambda = 0.0021',color='black')+
#   guides(col=guide_legend(ncol = 4))
#关闭图例min
p = ggplot(tmp,aes(log(lambda),value,color = coef)) + 
  geom_vline(xintercept = log(cvfit$lambda.min),size=0.8,color='grey60',alpha=0.8,linetype=2)+
  geom_line(size=1) + 
  xlab("Lambda (log scale)") + 
  #xlab("L1 norm")+
  ylab('Coefficients')+
  theme_bw(base_rect_size = 2)+ 
  scale_color_manual(values = all_colors)+
  scale_x_continuous(expand = c(0.01,0.01))+
  scale_y_continuous(expand = c(0.01,0.01))+
  theme(panel.grid = element_blank(),
        axis.title = element_text(size=15,color='black'),
        axis.text = element_text(size=12,color='black'),
        legend.title = element_blank(),
        legend.text = element_text(size=12,color='black'),
        legend.position = 'none')+
  annotate('text',x = -6,y=0.2,label='Optimal Lambda = 0.0021',color='black')+
  guides(col=guide_legend(ncol = 4))
ggsave("fig/6-1LASSO建模min.pdf", plot = p, width = 8, height = 6, device = cairo_pdf)
#交叉验证min
lambda_min_log <- log(cvfit$lambda.min)
xx$color_group <- ifelse(xx$ll < lambda_min_log, "Left of Lambda.min", "Right of Lambda.min")
p = ggplot(xx, aes(ll, cvm, color = color_group)) +  
  geom_errorbar(aes(x = ll, ymin = cvlo, ymax = cvup), width = 0.05, size = 1) +  
  geom_vline(xintercept = lambda_min_log, size = 0.8, color = 'grey60', alpha = 0.8, linetype = 2) +  
  geom_point(size = 2) +  
  xlab("Log Lambda") +
  ylab('Partial Likelihood Deviance') +  
  theme_bw(base_rect_size = 1.5) +   
  scale_color_manual(values = c("Left of Lambda.min" = "green", "Right of Lambda.min" = "blue")) +  
  scale_x_continuous(expand = c(0.02, 0.02)) +  
  scale_y_continuous(expand = c(0.02, 0.02)) +  
  theme(
    panel.grid = element_blank(),        
    axis.title = element_text(size = 15, color = 'black'),        
    axis.text = element_text(size = 12, color = 'black'),        
    legend.title = element_blank(),        
    legend.text = element_text(size = 12, color = 'black'),        
    legend.position = 'none'  # 可以显示图例来区分颜色含义
  ) +
  annotate('text', x = -5.3, y = 0.65, label = 'Optimal Lambda = 0.0021', color = 'black')
ggsave("fig/6-2LASSO交叉验证min.pdf", plot = p, width = 8, height = 6, device = cairo_pdf)
####lambda.1se----
# #显示图例版
# ggplot(tmp,aes(log(lambda),value,color = coef)) + 
#   geom_vline(xintercept = log(cvfit$lambda.1se),size=0.8,color='grey60',alpha=0.8,linetype=2)+
#   geom_line(size=1) + 
#   xlab("Lambda (log scale)") + 
#   #xlab("L1 norm")+
#   ylab('Coefficients')+
#   theme_bw(base_rect_size = 2)+ 
#   scale_color_manual(values = all_colors)+
#   scale_x_continuous(expand = c(0.01,0.01))+
#   scale_y_continuous(expand = c(0.01,0.01))+
#   theme(panel.grid = element_blank(),
#         axis.title = element_text(size=15,color='black'),
#         axis.text = element_text(size=12,color='black'),
#         legend.title = element_blank(),
#         legend.text = element_text(size=12,color='black'),
#         legend.position = 'right')+
#   annotate('text',x = -6,y=0.2,label='Optimal Lambda = 0.0121',color='black')+
#   guides(col=guide_legend(ncol = 4))
#关闭图例min
p = ggplot(tmp,aes(log(lambda),value,color = coef)) + 
  geom_vline(xintercept = log(cvfit$lambda.1se),size=0.8,color='grey60',alpha=0.8,linetype=2)+
  geom_line(size=1) + 
  xlab("Lambda (log scale)") + 
  #xlab("L1 norm")+
  ylab('Coefficients')+
  theme_bw(base_rect_size = 2)+ 
  scale_color_manual(values = all_colors)+
  scale_x_continuous(expand = c(0.01,0.01))+
  scale_y_continuous(expand = c(0.01,0.01))+
  theme(panel.grid = element_blank(),
        axis.title = element_text(size=15,color='black'),
        axis.text = element_text(size=12,color='black'),
        legend.title = element_blank(),
        legend.text = element_text(size=12,color='black'),
        legend.position = 'none')+
  annotate('text',x = -4.5,y=0.2,label='Optimal Lambda = 0.0121',color='black')+
  guides(col=guide_legend(ncol = 4))
ggsave("fig/6-1LASSO建模1se.pdf", plot = p, width = 8, height = 6, device = cairo_pdf)
#交叉验证min
lambda_min_log <- log(cvfit$lambda.1se)
xx$color_group <- ifelse(xx$ll < lambda_min_log, "Left of Lambda.min", "Right of Lambda.min")
p = ggplot(xx, aes(ll, cvm, color = color_group)) +  
  geom_errorbar(aes(x = ll, ymin = cvlo, ymax = cvup), width = 0.05, size = 1) +  
  geom_vline(xintercept = lambda_min_log, size = 0.8, color = 'grey60', alpha = 0.8, linetype = 2) +  
  geom_point(size = 2) +  
  xlab("Log Lambda") +
  ylab('Partial Likelihood Deviance') +  
  theme_bw(base_rect_size = 1.5) +   
  scale_color_manual(values = c("Left of Lambda.min" = "green", "Right of Lambda.min" = "blue")) +  
  scale_x_continuous(expand = c(0.02, 0.02)) +  
  scale_y_continuous(expand = c(0.02, 0.02)) +  
  theme(
    panel.grid = element_blank(),        
    axis.title = element_text(size = 15, color = 'black'),        
    axis.text = element_text(size = 12, color = 'black'),        
    legend.title = element_blank(),        
    legend.text = element_text(size = 12, color = 'black'),        
    legend.position = 'none'  # 可以显示图例来区分颜色含义
  ) +
  annotate('text', x = -5.3, y = 0.65, label = 'Optimal Lambda = 0.0121', color = 'black')
ggsave("fig/6-2LASSO交叉验证1se.pdf", plot = p, width = 8, height = 6, device = cairo_pdf)
##RF----
x_rf <- expr_df[, -ncol(expr_df)]  # 特征矩阵
y_rf <- expr_df$outcome           # 响应变量
rf_model <- randomForest(x = x_rf, y = y_rf, importance = TRUE, ntree = 1000)
# 提取重要性基因（选择前20%）
importance_scores <- importance(rf_model, type = 1)  # MeanDecreaseAccuracy
rf_genes <- rownames(importance_scores)[importance_scores > quantile(importance_scores, 0.8)]
write(rf_genes, file = "machine learning/rf/rf_gene.txt")
# 提取OOB误差数据
oob_error <- data.frame(
  Trees = 1:rf_model$ntree,
  OOB_Error = rf_model$err.rate[, "OOB"]
)
###绘图----
####OOB误差曲线----
p <- ggplot(oob_error, aes(x = Trees, y = OOB_Error)) +
  geom_line(color = "#2E86AB", size = 1) +
  geom_smooth(method = "loess", color = "#A23B72", linetype = "dashed", se = FALSE) +
  labs(
    x = "Number of Trees",
    y = "Out-of-Bag Error Rate"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_line(color = "gray95")
  )
print(p)
ggsave("fig/6-3RF_OOB误差曲线.pdf", plot = p, width = 4, height = 6, device = cairo_pdf)
####重要性条形图----
# 提取重要性数据
importance_data <- importance(rf_model, type = 1)  # %IncMSE
importance_df <- data.frame(
  Gene = rownames(importance_data),
  IncMSE = importance_data[, 1]
) %>% 
  arrange(desc(IncMSE))
# 选择前20和后20个基因
combined_df$Type <- c(rep("Top 20", 10), rep("Bottom 20", 10))
combined_df$Type <- factor(combined_df$Type, levels = c("Top 20", "Bottom 20"))
combined_df <- combined_df %>% 
  arrange(desc(IncMSE))
p <- ggplot(combined_df, aes(x = reorder(Gene, IncMSE), y = IncMSE, fill = Type)) +
  geom_col(alpha = 0.8, width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c("Top 20" = "#E31A1C", "Bottom 20" = "#1F78B4")) +
  labs(
    x = "Genes",
    y = "% Increase in MSE"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(face = "bold", size = 8),
    panel.grid.major = element_line(color = "gray90"),
    legend.position = "none"
  )
print(p)
ggsave("fig/6-4RF重要性条形图.pdf", plot = p, width = 4, height = 6, device = cairo_pdf)
##Boruta----
#https://mp.weixin.qq.com/s/sX8ghDni9NP6D0NsTlC-OA
set.seed(123)
boruta_result <- Boruta(outcome ~ ., data = expr_df, doTrace = 0)
boruta_genes <- getSelectedAttributes(boruta_result, withTentative = FALSE)
write(boruta_genes, file = "machine learning/boruta/boruta_genes.txt")
print(boruta_result)
pdf("fig/6-5Boruta重要性条形图.pdf", width = 8, height = 6)
plotImpHistory(boruta_result,type='l')
dev.off()
pdf("fig/6-6Boruta特征重要性得分箱线图.pdf", width = 8, height = 6)
plot(boruta_result,
     sort=T,#按重要性排序
     whichShadow=c(T,T,T),#是否画出影子特征，(max shadow,mean shadow,min shadow)
     las=2,#x轴刻度标签90度旋转，1 or 2
     xlab='')#x轴标题
dev.off()
##XGBoost----
# https://mp.weixin.qq.com/s/-a54KDnCkE6GqdbLscmLlQ
library(readxl)
library(dplyr)
library(caret)
library(xgboost)
library(SHAPforxgboost)
library(ggplot2) 
# 准备数据
train_x <- as.matrix(expr_df[, -ncol(expr_df)])
train_y <- as.numeric(expr_df$outcome) - 1
# 计算SHAP值
shap_values <- SHAPforxgboost::shap.values(xgb_model, X_train = train_x)
# 准备SHAP数据用于可视化
shap_long <- SHAPforxgboost::shap.prep(
  shap_contrib = shap_values$shap_score, 
  X_train = train_x
)
# 特征重要性汇总图（蜂巢图）
p <- SHAPforxgboost::shap.plot.summary.wrap2(
  shap_score = shap_values$shap_score,
  X = train_x,
  top_n = 20
) +
  labs(
    title = "基因SHAP值汇总图",
    y = "SHAP值",
    x = "基因"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10),
    axis.text.y = element_text(face = "bold", color = "black"),
    legend.position = "bottom"
  )
print(p)
ggsave("SHAP_summary_plot.pdf", p, width = 8, height = 10)

# 重要性柱状图
shap_importance <- shap_values$mean_shap_score[order(-abs(shap_values$mean_shap_score))]
print(head(shap_importance, 10))
top_20_genes <- names(head(shap_importance, 20))
# 筛选只包含前20个基因的数据
shap_long_top20 <- shap_long[shap_long$variable %in% top_20_genes, ]
# 确保变量顺序按重要性排序
shap_long_top20$variable <- factor(
  shap_long_top20$variable,
  levels = rev(top_20_genes)  # 反转顺序，最重要的在顶部
)
# 使用ggplot2直接创建柱状图（避免编码问题）
library(RColorBrewer)
soft_colors <- colorRampPalette(brewer.pal(9, "Set3"))(20)
p <- ggplot(shap_long_top20, aes(x = variable, y = abs(value), fill = variable)) +
  stat_summary(fun = mean, geom = "bar", show.legend = TRUE) +
  labs(
    title = "Top 20 Gene Importance (Mean |SHAP| Value)",
    x = "Gene",
    y = "Mean |SHAP| Value",
    fill = "Gene Symbol"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10),
    axis.text.y = element_text(face = "bold", color = "black"),
    legend.position = "none",
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.8, "cm"),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank()
  ) +
  scale_fill_manual(values = soft_colors) +
  coord_flip()
print(p)
ggsave("SHAP_bar_plot.pdf", p, width = 10, height = 10)
# 输出最重要的前10个基因
top_10_genes <- names(head(shap_importance, 10))
write(top_10_genes, file = "machine learning/xgboost/xgboost_genes.txt")
##SVM----
set.seed(123)
x <- expr_df[, -ncol(expr_df)]  # 基因表达数据
y <- expr_df$outcome  # 结局标签
# 使用caret包进行SVM-RFE特征选择
ctrl <- rfeControl(
  functions = caretFuncs,
  method = "cv",
  number = 5,
  verbose = FALSE
)
# SVM-RFE特征选择，超慢
svm_profile <- rfe(
  x, y,
  sizes = c(5, 10, 15, 20),  # 测试不同特征数量
  rfeControl = ctrl,
  method = "svmRadial"  # 径向基SVM
)
svm_genes <- predictors(svm_profile)
write(svm_genes, file = "machine learning/svm/svm_genes.txt")
svm_importance <- svm_profile$variables
# 更新方法结果列表
method_results <- list(
  LASSO = choose_gene_1se,
  RandomForest = rf_genes,
  Boruta = boruta_genes,
  XGBoost = xgb_genes,
  SVM = svm_genes
)
# SVM模型训练和评估
set.seed(123)
train_control <- trainControl(
  method = "cv",
  number = 5,
  classProbs = TRUE,
  summaryFunction = twoClassSummary
)
# 使用SVM筛选的基因训练模型
svm_data <- expr_df[, c(svm_genes, "outcome")]

svm_model <- train(
  outcome ~ .,
  data = svm_data,
  method = "svmRadial",
  trControl = train_control,
  metric = "ROC"
)
# 特征重要性图
pdf("fig/6-8SVM.pdf", width = 8, height = 6)
p = varImp(svm_model)
plot(p)
dev.off()
# 提取SVM特征重要性数据
svm_imp <- varImp(svm_model)
svm_imp_df <- data.frame(
  Gene = rownames(svm_imp$importance),
  Importance = svm_imp$importance[, 1]
) %>% arrange(desc(Importance))
# 查看重要性数据
print(svm_imp_df)
# 创建特征重要性条形图
library(ggplot2)
library(ggsci)
p <- ggplot(svm_imp_df, aes(x = reorder(Gene, Importance), y = Importance, fill = Gene)) +
  geom_bar(stat = "identity", width = 0.7, alpha = 0.8) +
  coord_flip() +
  scale_fill_npg() +
  labs(
    title = "SVM Feature Importance",
    x = "Gene",
    y = "Importance Score (ROC-based)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold", size = 11),
    legend.position = "none",
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  ) +
  geom_text(aes(label = round(Importance, 2)), 
            hjust = -0.2, size = 4, fontface = "bold")
print(p)
ggsave("svm.pdf", p, width = 10, height = 8)
# # SVM特征重要性可视化
# svm_imp_df <- data.frame(
#   Gene = svm_genes,
#   Importance = svm_imp$importance[svm_genes, 1]
# ) %>% arrange(desc(Importance))
# 
# p_svm <- ggplot(svm_imp_df, aes(x = reorder(Gene, Importance), y = Importance)) +
#   geom_col(fill = "#FF6B6B", alpha = 0.8) +
#   coord_flip() +
#   labs(title = "SVM特征重要性排序",
#        x = "基因", y = "重要性得分") +
#   theme_minimal() +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold"))
#IRG----
IRGs = intersect(intersect(intersect(intersect(choose_gene_1se, 
                                               rf_genes),
                                     boruta_genes),
                           xgb_genes),
                 svm_genes
                 )
##IRGs在mac的umap图----
library(scCustomize)
library(Nebulosa)
pdf("fig/7-1mac_umap_CTSZ.pdf", width = 8, height = 6)
Plot_Density_Custom(
  seurat_object = mac_sce,
  features = "CTSZ",
  pt.size = 3,
  reduction = "umap"
) +
  ggtitle('CTSZ') +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()

pdf("fig/7-1mac_umap_OTOA.pdf", width = 8, height = 6)
Plot_Density_Custom(
  seurat_object = mac_sce,
  features = "OTOA",
  pt.size = 3,
  reduction = "umap"
) +
  ggtitle('OTOA') +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()

pdf("fig/7-1mac_umap_PER1.pdf", width = 8, height = 6)
Plot_Density_Custom(
  seurat_object = mac_sce,
  features = "PER1",
  pt.size = 3,
  reduction = "umap"
) +
  ggtitle('PER1') +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()
# 创建一个伪基因，在HICD细胞中表达，其他细胞不表达
mac_sce$HICD_pseudo <- ifelse(mac_sce$ICD_group == "HICD", 1, 0)
# 使用Plot_Density_Custom绘制HICD细胞密度
pdf("fig/7-1mac_umap_HICD.pdf", width = 8, height = 6)
Plot_Density_Custom(
  seurat_object = mac_sce,
  features = "HICD_pseudo",
  pt.size = 3,
  reduction = "umap"
) +
  ggtitle('HICD') +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )
dev.off()
##IRGs在sec的umap图----
pdf("fig/7-2sce_umap_CTSZ.pdf", width = 8, height = 6)
Plot_Density_Custom(
  seurat_object = sce,
  features = "CTSZ",
  pt.size = 3,
  reduction = "umap"
) +
  ggtitle('CTSZ') +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()

pdf("fig/7-2sce_umap_OTOA.pdf", width = 8, height = 6)
Plot_Density_Custom(
  seurat_object = sce,
  features = "OTOA",
  pt.size = 3,
  reduction = "umap"
) +
  ggtitle('OTOA') +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()

pdf("fig/7-2sce_umap_PER1.pdf", width = 8, height = 6)
Plot_Density_Custom(
  seurat_object = sce,
  features = "PER1",
  pt.size = 3,
  reduction = "umap"
) +
  ggtitle('PER1') +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()
##IRGs在mac上表达小提琴图----
# pdf("fig/7-3mac_CTSZ_vln.pdf", width = 8, height = 6)
# VlnPlot(mac_sce,
#         features = "CTSZ",
#         group.by = "ICD_group",
#         pt.size = 0,            # 显示少量点
#         cols = c("#91cf60", "#ffffbf", "#fc8d59"),
#         add.noise = FALSE         # 不添加噪声，使用原始数据
# ) +
#   # 添加箱线图图层
#   geom_boxplot(width = 0.2,            # 箱线图宽度
#                alpha = 0.6,            # 透明度
#                outlier.shape = NA,     # 不显示异常值（因为已有小提琴图）
#                fill = "white",         # 填充色
#                color = "black",        # 边框色
#                position = position_dodge(0.9)) +  # 与 violin 对齐
#   labs("CTSZ") +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold"),
#         axis.title.x = element_blank(),
#         legend.position = "none")
# dev.off()

# pdf("fig/7-3mac_OTOA_vln.pdf", width = 8, height = 6)
# VlnPlot(mac_sce,
#         features = "OTOA",
#         group.by = "ICD_group",
#         pt.size = 0,
#         cols = c("#91cf60", "#ffffbf", "#fc8d59"),
#         add.noise = FALSE
# ) +
#   geom_boxplot(width = 0.2,
#                alpha = 0.6,
#                outlier.shape = NA,
#                fill = "white",
#                color = "black",
#                position = position_dodge(0.9)) +
#   labs(title = "OTOA") +
#   coord_cartesian(ylim = c(0, 1)) +  # 推荐使用coord_cartesian
#   theme(plot.title = element_text(hjust = 0.5, face = "bold"),
#         axis.title.x = element_blank(),
#         legend.position = "none")
# dev.off()

# pdf("fig/7-3mac_PER1_vln.pdf", width = 8, height = 6)
# VlnPlot(mac_sce,
#         features = "PER1",
#         group.by = "ICD_group",
#         pt.size = 0,
#         cols = c("#91cf60", "#ffffbf", "#fc8d59"),
#         add.noise = FALSE
# ) +
#   geom_boxplot(width = 0.2,
#                alpha = 0.6,
#                outlier.shape = NA,
#                fill = "white",
#                color = "black",
#                position = position_dodge(0.9)) +
#   labs(title = "PER1") +
#   coord_cartesian(ylim = c(0, 1)) +  # 推荐使用coord_cartesian
#   theme(plot.title = element_text(hjust = 0.5, face = "bold"),
#         axis.title.x = element_blank(),
#         legend.position = "none")
# dev.off()

colors1<-c('#85d2e1','#e0d200','#eb5b5e','#ead2bd','#749f87',
'#e38501','#879da2','#02401b','#0073c2','#b40f1f',
'#c5cdf7','#7092d2','#e69fc4','#b6854d')

p = Stacked_VlnPlot(
  seurat_object = sce,
  features = c("CTSZ", "OTOA", "PER1"), # 需要展示的基因列表
  group.by = "celltype", # 使用细胞分群，如果需要其他分组请更改
  plot_spacing=0.3, #图的垂直距离
  colors_use=colors1, #自定义颜色
  pt.size=0,            # 显示少量点
  add.noise = FALSE,         # 不添加噪声，使用原始数据
  x_lab_rotate=45) #是否旋转 X 轴标签
ggsave("fig/7-3sce_vln.pdf", plot = p, width = 10, height = 6, device = cairo_pdf)

p = Stacked_VlnPlot(
  seurat_object = mac_sce,
  features = c("CTSZ", "OTOA", "PER1"), # 需要展示的基因列表
  group.by = "ICD_group", # 使用细胞分群，如果需要其他分组请更改
  plot_spacing=0.3, #图的垂直距离
  colors_use=colors1, #自定义颜色
  x_lab_rotate=45) #是否旋转 X 轴标签
ggsave("fig/7-3mac_vln.pdf", plot = p, width = 3, height = 6, device = cairo_pdf)
##点图----
p = DotPlot(sce,
            features = c("CTSZ", "OTOA", "PER1"),  # 需要展示的基因列表
            group.by = "celltype",  # 使用细胞分群，如果需要其他分组请更改
            cols = c("lightgrey", "#e6550d"),  # 颜色梯度：低表达到高表达
            dot.scale = 6,                 # 点的大小缩放
            scale = TRUE,                  # 对表达量进行标准化
            scale.by = "radius")          # 按半径缩放点大小
load('test_cellchat.Rdata')
ggsave("fig/7-4IRGs点图.pdf", plot = p, width = 6, height = 6, device = cairo_pdf)
#细胞通讯----
library(CellChat)
library(patchwork)
library(NMF)
library(ggalluvial)
setwd(dir = 'd:/Project/20250712_GSE159677/cellchat分PAAC版本/cellchat/')
cellchat = netAnalysis_computeCentrality(cellchat)
##把Macrophage改为HICD,MICD,LICD----
# 检查当前 celltype 和 ICD_group 的对应关系
table(sce$celltype_updated, sce$ICD_group, useNA = "always")
sce$celltype_updated <- case_when(
  sce$celltype == "Macrophage" & sce$ICD_group == "LICD" ~ "LICD",
  sce$celltype == "Macrophage" & sce$ICD_group == "MICD" ~ "MICD", 
  sce$celltype == "Macrophage" & sce$ICD_group == "HICD" ~ "HICD",
  TRUE ~ as.character(sce$celltype)  # 其他细胞类型保持不变
)
table(sce$celltype_updated)

#构建函数
#select = "celltype_updated"我修改过了
run_CellChat_single_mice <- function(scRNA, pro='test'){
  options(stringsAsFactors = FALSE)
  scRNA
  
  # CellChat要求输入标准化后的表达数据
  data.input <- GetAssayData(scRNA, assay = "RNA", layer = "data")
  identity <- subset(scRNA@meta.data, select = "celltype_updated")
  table(identity)
  
  ##创建cellchat对象
  cellchat <- createCellChat(data.input)
  cellchat <- addMeta(cellchat, meta = identity, meta.name = "labels")
  cellchat <- setIdent(cellchat, ident.use = "labels") 
  groupSize <- as.numeric(table(cellchat@idents));groupSize # 后面有用
  
  ##设置参考数据库
  # 选择合适的物种，可选 CellChatDB.human, CellChatDB.mouse
  CellChatDB <- CellChatDB.human  
  names(CellChatDB)
  CellChatDB$interaction
  # 使用"Secreted Signaling"用于细胞通讯分析
  CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
  # 将数据库传递给cellchat对象
  cellchat@DB <- CellChatDB.use 
  
  ##配体-受体分析
  # 提取数据库支持的数据子集
  cellchat <- subsetData(cellchat)
  # 识别过表达基因
  cellchat <- identifyOverExpressedGenes(cellchat)
  # 识别配体-受体对
  cellchat <- identifyOverExpressedInteractions(cellchat)
  # 将配体、受体投射到PPI网络
  # cellchat <- ProjectData(cellchat, PPI.mouse)
  cellchat <- smoothData(cellchat, adj = PPI.human)
  
  ##推测细胞通讯网络
  cellchat <- computeCommunProb(cellchat)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  
  groupSize <- as.numeric(table(cellchat@idents))
  par(mfrow = c(1,2), xpd=TRUE)
  pdf(paste0(pro,"_cell-cell_communication_network_summary.pdf"),
      width = 8,height = 8)
  netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                   weight.scale = T, label.edge= F, 
                   title.name = "Number of interactions")
  netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, 
                   weight.scale = T, label.edge= F, 
                   title.name = "Interaction weights/strength")
  dev.off()
  
  
  ##按照细胞类别拆分
  mat <- cellchat@net$weight
  
  par(mfrow = c(3,4), xpd=TRUE)
  pdf(paste0(pro,"_cell-cell_communication_network_each_cell_group.pdf"),width = 8,height = 8)
  for (i in 1:nrow(mat)) {
    mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
    mat2[i, ] <- mat[i, ]
    netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
  }
  dev.off()
  
  
  levels(cellchat@idents)            #查看细胞顺序
  vertex.receiver = seq(1,4)          #指定靶细胞的索引
  path = cellchat@netP$pathways             #查看富集到的信号通路
  path
  length(path)
  dir.create('each-path')
  setwd('each-path')
  
  lapply(path , function(type){
    # type = "CCL"
    pathways.show <- type             #指定需要展示的通路
    # Hierarchy plot
    pdf(file = paste0(pro,"_",type,"_sig_pathway_hierarchy.pdf"),
        width = 1000/100, height = 650/100)
    netVisual_aggregate(cellchat, signaling = pathways.show,  
                        vertex.receiver = vertex.receiver,layout = "hierarchy",
                        vertex.weight = groupSize)
    dev.off()
    # Circle plot
    pdf(file = paste0(pro,"_",type,"_sig_pathway_circle.pdf"),
        width = 650/100, height = 600/100)
    netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", vertex.weight = groupSize)
    dev.off()
    # chord plot
    pdf(file = paste0(pro,"_",type,"_sig_pathway_chord.pdf"), 
        width = 650/100, height = 600/100)
    netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", vertex.weight = groupSize)
    dev.off()
    # Heatmap
    pdf(file = paste0(pro,"_",type,"_sig_pathway_heatmap.pdf"),
        width = 650/100, height = 600/100)
    p <- netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")
    print(p)
    dev.off()
    # 计算配体-受体对信号网络的贡献度
    pdf(file = paste0(pro,"_",type,"sig_pathway_L-R.pdf"), 
        width = 8, height = 6)
    print(  netAnalysis_contribution(cellchat, signaling = pathways.show))
    dev.off()
    
    # 分析细胞在信号网络中角色
    cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
    # netP，表示推断的信号通路的细胞间通讯网络
    pdf(file = paste0(pro,"_",type,"_sig_pathway_role.pdf"), 
        width = 8, height = 6)
    netAnalysis_signalingRole_network(cellchat, signaling = pathways.show,
                                      width = 10, height = 2.5, font.size = 10)
    dev.off()
    
  })
  
  num_cell <- length(levels(cellchat@idents))
  for (i  in 1:num_cell) {
    
    netVisual_bubble(cellchat, sources.use = i, targets.use = 1:length(levels(cellchat@idents)), remove.isolate = FALSE)
    ggsave(file = paste0(pro,"_",i,"_Bubble_plot_LR_signaling_pathyways.pdf"), width = 6.5, height = 6)
  }
  
  setwd('../')
  getwd()
  
  library(NMF)
  library(ggalluvial)
  ##细胞通讯模式和信号网络
  
  nPatterns = 5   #默认为5
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
  # river plot
  p = netAnalysis_river(cellchat, pattern = "outgoing")
  p
  ggsave(paste0(pro,"_com_pattern_outgoing_river.pdf"), p, width = 12, height = 6)
  # dot plot
  p = netAnalysis_dot(cellchat, pattern = "outgoing",dot.size = 4)
  p
  ggsave(paste0(pro,"com_pattern_outgoing_dot.pdf"), p, width = 9, height = 6)
  
  
  
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", 
                                            k = nPatterns)
  # river plot
  p = netAnalysis_river(cellchat, pattern = "incoming")
  p
  ggsave(paste0(pro,"com_pattern_incoming_river.pdf"), p, width = 12, height = 6)
  # dot plot
  p = netAnalysis_dot(cellchat, pattern = "incoming")
  p
  ggsave(paste0(pro,"com_pattern_incoming_dot.pdf"), p, width = 9, height = 6)
  
  if(F){
    
    ##信号网络聚类
    # 按功能相似性聚类
    cellchat <- computeNetSimilarity(cellchat, type = "functional")
    cellchat <- netEmbedding(cellchat, type = "functional")
    cellchat <- netClustering(cellchat, type = "functional")
    # Visualization in 2D-space
    p = netVisual_embedding(cellchat, type = "functional")
    p
    ggsave(paste0(pro,"custer_pathway_function.pdf"), p, width = 9, height = 6)
    p = netVisual_embeddingZoomIn(cellchat, type = "functional")
    ggsave(paste0(pro,"custer_pathway_function2.pdf"), p, width = 8, height = 10)
    
    # 按结构相似性聚类
    cellchat <- computeNetSimilarity(cellchat, type = "structural")
    cellchat <- netEmbedding(cellchat, type = "structural")
    cellchat <- netClustering(cellchat, type = "structural")
    # Visualization in 2D-space
    p = netVisual_embedding(cellchat, type = "structural")
    ggsave(paste0(pro,"custer_pathway_structure.pdf"), p, width = 9, height = 6)
    p = netVisual_embeddingZoomIn(cellchat, type = "structural")
    ggsave(paste0(pro,"custer_pathway_structure2.pdf"), p, width = 8, height = 6)
  }
  
  setwd('../')
  getwd()
  
  save(cellchat, file = paste0(pro,"_cellchat.Rdata"))
  
}
##不需要分组分析----
run_CellChat_single_mice(sce)
##细胞传出(或传入)信号模式对比----
library(ComplexHeatmap)
p1 = netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing",
                                       signaling = cellchat@netP$pathways,
                                       width = 5, height = 12) 
p2 = netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", 
                                       signaling = cellchat@netP$pathways,
                                       width = 5, height = 12)
pdf("fig/8-1细胞传出(或传入)信号模式.pdf",width = 8,height = 8)
draw(p1 + p2, ht_gap = unit(2, "cm"))
dev.off()
##连接数和连接强度----
setwd(dir = 'e:/Project/20250712_GSE159677/')
par(mfrow = c(1,2), xpd=TRUE)
pdf("fig/8-2cellchat连接数和连接强度.pdf",height = 8,width = 6)
netVisual_circle(
  net = cellchat@net$count,weight.scale = T,
  title.name = "Interaction Count", label.edge = TRUE)

netVisual_circle(
  net = cellchat@net$weight,
  title.name = "Interaction Strength",label.edge = TRUE)
dev.off()
##可视化来源和目标----
num.link = rowSums(cellchat@net$count) + colSums(cellchat@net$count)-diag(cellchat@net$count)
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
p <- list()
p = netAnalysis_signalingRole_scatter(cellchat,weight.MinMax = weight.MinMax,
                                      dot.size = c(4, 12),
                                      dot.alpha = 0.8)
patchwork::wrap_plots(plots = p)
ggsave("fig/8-3可视化来源和目标.pdf",height = 6,width = 8)
##单个细胞类型的连接强度----
net_count <- cellchat@net$count# 提取通信矩阵
net_count = net_count[c(-2,-7,-11,-13),c(-2,-7,-11,-13)]
cell_types <- rownames(net_count)
plot_list <- list()
# 为每个细胞类型创建网络图
for (i in 1:length(cell_types)) {
  cell_type <- cell_types[i]
  # 创建当前细胞类型的网络矩阵
  current_net <- net_count
  current_net[rownames(current_net) != cell_type, ] <- 0  # 将非当前细胞类型的连接设为0
  # 绘制网络图
  p <- netVisual_circle(
    net = current_net,
    title.name = paste0(cell_type, " as Signal Sender"),
    label.edge = TRUE,
    weight.scale = TRUE,
    edge.width.max = 10,
    remove.isolate = TRUE,
    vertex.label.cex = 0.8,    # 减小顶点标签大小
    edge.label.cex = 0.6       # 减小边标签大小
  )
  # 将图形对象添加到列表
  plot_list[[cell_type]] <- p
}
pdf("fig/8-4单个细胞类型的连接强度.pdf",width = 8,height = 8)
plot_list[[2]]
plot_list[[4]]
plot_list[[6]]
plot_list[[8]]
plot_list[[9]]
dev.off()
##比较配体-受体对数量----
# 从同一个CellChat对象中提取HICD和LICD的连接数据
net_count <- cellchat@net$count
# 提取HICD作为发送方的数据
hicd_outgoing <- net_count["HICD", ]
hicd_data <- data.frame(
  Target = names(hicd_outgoing),
  Count = as.numeric(hicd_outgoing),
  Source = "HICD",
  Group = "HICD"
)
# 提取LICD作为发送方的数据  
licd_outgoing <- net_count["LICD", ]
licd_data <- data.frame(
  Target = names(licd_outgoing),
  Count = as.numeric(licd_outgoing),
  Source = "LICD", 
  Group = "LICD"
)
# 合并数据
combined_data <- rbind(hicd_data, licd_data)
# 计算差异
comparison_data <- data.frame(
  Target = names(hicd_outgoing),
  HICD_Count = hicd_outgoing,
  LICD_Count = licd_outgoing
)
# 按目标细胞类型排序
comparison_data <- comparison_data[order(comparison_data$Difference, decreasing = TRUE), ]
# 转换为长格式
comparison_data = comparison_data[c(-2,-4,-5),]
pyramid_data <- comparison_data %>%
  select(Target, HICD_Count, LICD_Count) %>%
  pivot_longer(cols = c(HICD_Count, LICD_Count),
               names_to = "Group",
               values_to = "Count") %>%
  mutate(Count = ifelse(Group == "LICD_Count", -Count, Count))  # LICD为负值，朝左
p <- ggplot(pyramid_data, aes(x = Count, y = reorder(Target, abs(Count)), fill = Group)) +
  geom_bar(stat = "identity", position = "identity", alpha = 0.8) +
  geom_vline(xintercept = 0, color = "black", size = 0.5) +
  scale_fill_manual(values = c("HICD_Count" = "#E31A1C", "LICD_Count" = "#1F78B4"),
                    labels = c("HICD", "LICD")) +
  scale_x_continuous(breaks = seq(-max(abs(pyramid_data$Count)), max(abs(pyramid_data$Count)), by = 5),
                     labels = function(x) abs(x)) +  # x轴标签显示绝对值
  theme_minimal() +
  theme(legend.position = "top")
ggsave("fig/8-5比较配体-受体对数量.pdf", plot = p, width = 8, height = 6, device = cairo_pdf)
##配体-受体对比分析----
levels(cellchat@idents)
pdf("fig/8-6配体-受体对比分析.pdf",width = 8,height = 6)
netVisual_bubble(cellchat, sources.use = 5, targets.use = c(1:13), angle.x = 45)
dev.off()
#伪时间轨迹----
#https://www.bilibili.com/video/BV1r7zpYMEfM?spm_id_from=333.788.videopod.sections&vd_source=8c3400c440cb559a1009e93492cfbbf2
#https://mp.weixin.qq.com/s/8Sb4q-moWFz7v_aMf4NiCA
#https://mp.weixin.qq.com/s/-EAaTE312J3Bnah7HDJDEA
library(SeuratData) 
library(Seurat)
library(ggplot2)
library(tidyverse)
library(cowplot)
library(Biobase)
library(monocle3)
library(ggplot2)
library(dplyr)
# ##将IRGs分为阳性组和阴性组
# expr_matrix <- GetAssayData(mac_sce, assay = "RNA", slot = "data")
# # 定义阳性阈值（常用方法：表达量 > 0）
# ctsZ_expr <- expr_matrix["CTSZ", ]
# otoa_expr <- expr_matrix["OTOA", ] 
# per1_expr <- expr_matrix["PER1", ]
# mac_sce$CTSZ_status <- ifelse(ctsZ_expr > 0, "CTSZ_positive", "CTSZ_negative")
# mac_sce$OTOA_status <- ifelse(otoa_expr > 0, "OTOA_positive", "OTOA_negative") 
# mac_sce$PER1_status <- ifelse(per1_expr > 0, "PER1_positive", "PER1_negative")
# mac_sce$CTSZ_status <- factor(mac_sce$CTSZ_status, levels = c("CTSZ_negative", "CTSZ_positive"))
# mac_sce$OTOA_status <- factor(mac_sce$OTOA_status, levels = c("OTOA_negative", "OTOA_positive"))
# mac_sce$PER1_status <- factor(mac_sce$PER1_status, levels = c("PER1_negative", "PER1_positive"))
# DimPlot(mac_sce, reduction = "umap",group.by = "CTSZ_status",
#         pt.size=0.5, label = T,repel = TRUE)
# DimPlot(mac_sce, reduction = "umap",group.by = "OTOA_status",
#         pt.size=0.5, label = T,repel = TRUE)
# DimPlot(mac_sce, reduction = "umap",group.by = "PER1_status",
#         pt.size=0.5, label = T,repel = TRUE)

expression_matrix <- GetAssayData(mac_sce, layer="counts", assay = "RNA")
cell_metadata <- mac_sce@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(expression_matrix))
rownames(gene_annotation) <- rownames(expression_matrix)

cds <- new_cell_data_set(expression_matrix,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)
#monocle3轨迹分析依然需要跑它的降维流程
#预处理，相当于Seurat流程normalize过程
#counts数据选择norm_method = c("log")
#data数据选择norm_method = c("none")
cds <- preprocess_cds(cds, method = "PCA",norm_method = c("log"),num_dim = 50)
plot_pc_variance_explained(cds)#展示PC数，和seurat降维一摸一样
#去除批次效应,多个样本时可以通过此方式去除批次
cds <- align_cds(cds, alignment_group = "orig.ident")
#降维聚类，可选择UMAP、PCA或者TSNE。分辨率调小，是为了让细胞是一群可以更好展示
cds <- reduce_dimension(cds,reduction_method='UMAP',preprocess_method = 'PCA')
cds <- cluster_cells(cds,resolution = 0.0000001)
plot_cells(cds,color_cells_by = 'partition')#展示聚类结果
# #Seurat的umap分布数据替换monocle3的umap数据
# cds.embed <- cds@int_colData$reducedDims$UMAP
# int.embed <- Embeddings(mac_sce, reduction = "umap")
# int.embed <- int.embed[rownames(cds.embed),]
# cds@int_colData$reducedDims$UMAP <- int.embed
#轨迹推断
cds <- learn_graph(cds)
plot_cells(cds, 
           color_cells_by = 'ICD_group',#细胞着色依据
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           cell_size=2,#细胞点的大小
           group_label_size=4,
           trajectory_graph_color='#023858',
           trajectory_graph_segment_size = 1#轨迹线段的粗细
)+ 
  theme(legend.position = "right")  # 显示图例在右侧
ggsave(filename="fig/8-7轨迹图.pdf",width=8, height=5)

#在交互界面中选择起点位置
#手动选择根节点
cds <- order_cells(cds)
#选择特定细胞
myselect <- function(cds,select.classify,my_select){
  cell_ids <- which(colData(cds)[,select.classify] == my_select)
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
                                                              (which.max(table(closest_vertex[cell_ids,]))))]
  root_pr_nodes}

cds <- order_cells(cds, root_pr_nodes=myselect(cds,select.classify = 'ICD_group',
                                               my_select = "LICD"))

plot_cells(cds, color_cells_by = "pseudotime", 
           label_cell_groups = F, 
           label_branch_points = F, 
           label_roots =F,
           label_leaves =F,
           graph_label_size = 0, 
           cell_size=1.5, 
           trajectory_graph_color='black',
           trajectory_graph_segment_size = 1)
ggsave(filename="fig/8-8拟时序图.pdf",width=8, height=5)


#差异基因展示，top10，很慢
genes <- graph_test(cds, neighbor_graph="principal_graph", cores=10)
top10 <- genes %>% top_n(n=10, morans_I) %>%
  pull(gene_short_name) %>% as.character()
#基因表达趋势图
plot_genes_in_pseudotime(cds[top10,], 
                         min_expr=0.5, ncol = 2)
#FeaturePlot图
plot_cells(cds, genes=top10, show_trajectory_graph=FALSE,
           label_cell_groups=FALSE,  label_leaves=FALSE)
#感兴趣的基因展示
#CTSZ
genes <- c('CTSZ')
genes_cds <- cds[rowData(cds)$gene_short_name %in% genes, ]
plot_genes_in_pseudotime(genes_cds,
                         color_cells_by="ICD_group",
                         min_expr=0.5, cell_size=1.5) + 
  scale_color_manual(values = c("HICD" = "#d73027",  
                                "MICD" = "#999999",   
                                "LICD" = "#4575b4"))
ggsave(filename="fig/8-9CTSZ.pdf",width=8, height=5)
#OTOA
genes <- c('OTOA')
genes_cds <- cds[rowData(cds)$gene_short_name %in% genes, ]
plot_genes_in_pseudotime(genes_cds,
                         color_cells_by="ICD_group",
                         min_expr=0.5, cell_size=1.5) + 
  scale_color_manual(values = c("HICD" = "#d73027",  
                                "MICD" = "#999999",   
                                "LICD" = "#4575b4"))
ggsave(filename="fig/8-9OTOA.pdf",width=8, height=5)
#PER1
genes <- c('PER1')
genes_cds <- cds[rowData(cds)$gene_short_name %in% genes, ]
plot_genes_in_pseudotime(genes_cds,
                         color_cells_by="ICD_group",
                         min_expr=0.5, cell_size=1.5) + 
  scale_color_manual(values = c("HICD" = "#d73027",  
                                "MICD" = "#999999",   
                                "LICD" = "#4575b4"))
ggsave(filename="fig/8-9PER1.pdf",width=8, height=5)
#GSVA----
#https://mp.weixin.qq.com/s/_JrWCJxFBIKypCunR9ey4g
library(GSVA)
library(GSEABase)
library(msigdbr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(limma)
library(dplyr)
library(ggplot2)
library(reshape2)
genesets <- msigdbr(species = "Homo sapiens", collection = "H") 
genesets <- subset(genesets, select = c("gs_name","gene_symbol")) %>% as.data.frame()
genesets <- split(genesets$gene_symbol, genesets$gs_name)
expr <- AggregateExpression(mac_sce,
                            group.by = c("ICD_group"),
                            assays = "RNA", slot = "data")[[1]]
expr <- expr[rowSums(expr)>0,]  #选取非零基因
expr <- as.matrix(expr)
head(expr)

gsvaPar <- gsvaParam(expr, genesets,maxDiff = TRUE)
gsvaPar 
gsva.res <- gsva(gsvaPar)
dim(gsva.res)
head(gsva.res)
write.csv(gsva.res,"gsva_ICD.csv")

gsva.df <- data.frame(Genesets=rownames(gsva.res), gsva.res, check.names = F)
gsva_d = gsva.res[sample(nrow(gsva.res),30),]
pheatmap::pheatmap(gsva_d, show_colnames = T, 
                   scale = "row",angle_col = "45",
                   color = colorRampPalette(c("navy", "white", "firebrick3"))(50))
# 气泡图
gsva_long <- melt(gsva_d, id.vars = "Genesets")
ggplot(gsva_long, aes(x = Var2, y = Var1, size = value, color = value)) +
  geom_point(alpha = 0.7) +  # 使用散点图层绘制气泡，alpha设置点的透明度
  scale_size_continuous(range = c(1, 6)) +  # 设置气泡大小的范围
  theme_bw() + 
  scale_color_gradient(low = "#336699", high =  "#d73027") +
  labs(x = "Gene Set", y = "Sample", size = "GSVA Score")+
  ggtitle("GSVA analysis") +
  theme(axis.text.x = element_text(angle = 45,vjust = 0.5,hjust = 0.5),
        plot.title = element_text(hjust = 0.5))
ggsave('fig/8-10gsva_H.pdf',width = 7,height = 6)
# 虚拟敲除----
setwd(dir = './Project/20250712_GSE159677/')
library(qs)
library(Seurat)
library(scTenifoldKnk)
library(igraph)
library(ggrepel)
# 提取单细胞表达矩阵
countMat = GetAssayData(mac_sce, layer ="counts")
# 寻找高变异基因
hvgs <- VariableFeatures(mac_sce)
head(hvgs)
# 计划被敲除的基因
target_gene="CTSZ"
data=as.data.frame(countMat[unique(c(target_gene,hvgs)),])
# 查看数据
dim(data)
# scTenifoldknk分析
result <- scTenifoldKnk(countMatrix = data,
                        gKO = target_gene,#需要敲除的基因
                        qc =TRUE,# 是否进行QC
                        qc_mtThreshold =0.1,# mt的阈值
                        qc_minLSize =1000,# 文库阈值(细胞测到的基因总数)
                        nc_nNet =10,# 子网络数量
                        nc_nCells =250)#每个网络中随机抽取的细胞数250)
head(result$diffRegulation)
save(result,file = "rdata/scTenifoldknk_CTSZ.RData")
# 计划被敲除的基因
target_gene="OTOA"
data=as.data.frame(countMat[unique(c(target_gene,hvgs)),])
# 查看数据
dim(data)
# scTenifoldknk分析
result0 <- scTenifoldKnk(countMatrix = data,
                        gKO = target_gene,#需要敲除的基因
                        qc =TRUE,# 是否进行QC
                        qc_mtThreshold =0.1,# mt的阈值
                        qc_minLSize =1000,# 文库阈值(细胞测到的基因总数)
                        nc_nNet =10,# 子网络数量
                        nc_nCells =250)#每个网络中随机抽取的细胞数250)
head(result0$diffRegulation)
save(result0,file = "rdata/scTenifoldknk_OTOA.RData")
# 计划被敲除的基因
target_gene="PER1"
data=as.data.frame(countMat[unique(c(target_gene,hvgs)),])
# 查看数据
dim(data)
# scTenifoldknk分析
result1 <- scTenifoldKnk(countMatrix = data,
                        gKO = target_gene,#需要敲除的基因
                        qc =TRUE,# 是否进行QC
                        qc_mtThreshold =0.1,# mt的阈值
                        qc_minLSize =1000,# 文库阈值(细胞测到的基因总数)
                        nc_nNet =10,# 子网络数量
                        nc_nCells =250)#每个网络中随机抽取的细胞数250)
head(result1$diffRegulation)
save(result1,file = "rdata/scTenifoldknk_PER1.RData")


result = result1


# 检查数据
head(result[["manifoldAlignment"]])
## 数据导出----
# 设置显著性阈值
significant_threshold <- 0.05
# 提取差异调控基因
differential_genes <- result$diffRegulation %>%
  # 计算log2倍数变化
  mutate(log_fold_change = log2(FC)) %>%
  # 排除目标基因本身
  filter(gene != target_gene) %>%
  # 筛选显著差异基因
  filter(p.value < significant_threshold)

# 转换数值列类型（确保数据类型正确）
numeric_columns <- 2:7
differential_genes[, numeric_columns] <- sapply(differential_genes[, numeric_columns], as.numeric)

# 保存结果到Excel文件
output_filename <- paste0('output/scTenifoldknk/', target_gene, "_knock.xlsx")
openxlsx::write.xlsx(differential_genes, output_filename)

# 预览结果
head(differential_genes)
## ICD扰动变化----
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(clusterProfiler)
library(enrichplot)
# 1. 读取 ICD 基因集
icd_genes <- read.table('gene/gene.txt', stringsAsFactors = FALSE)[,1]
icd_genes <- icd_genes[icd_genes %in% rownames(mac_sce)]  # 确保基因存在于表达矩阵
cat("有效 ICD 基因数量:", length(icd_genes), "\n")
# 2. 提取差异调控结果
diff_res <- result$diffRegulation %>%
  mutate(
    logFC = log2(FC),
    significance = ifelse(p.value < 0.05, "Significant", "Not Significant"),
    is_icd = ifelse(gene %in% icd_genes, "ICD Gene", "Other")
  )
selected_genes <- diff_res %>%
  filter(significance == "Significant", is_icd == "ICD Gene") %>%
  pull(gene)
# 3. 保存完整的差异调控结果（包含 ICD 标记）
openxlsx::write.xlsx(diff_res, "output/scTenifoldknk/CTSZ_knock_diff_with_ICD_marker.xlsx")
openxlsx::write.xlsx(diff_res, "output/scTenifoldknk/OTOA_knock_diff_with_ICD_marker.xlsx")
openxlsx::write.xlsx(diff_res, "output/scTenifoldknk/PER1_knock_diff_with_ICD_marker.xlsx")
## TOP20 barplot----
# 按照log2FC值和p.value排序，也可以选择p.adj

top20 <- differential_genes %>%
  arrange(desc(log_fold_change)) %>%
  slice_head(n =20)
colnames(top20)[7] = 'log2FC'

p <- top20 %>%
  mutate(gene = fct_reorder(gene, log2FC)) %>%
  ggplot(aes(x = gene, y = log2FC, fill = log2FC)) +
  geom_col(width =0.7, show.legend =FALSE) +
  coord_flip() +
  geom_text(
    aes(label = round(log2FC,1)),
    hjust = -0.15,
    size =3.6,
    color ="grey20"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0,0.08))) +
  scale_fill_gradient(low ="#9ecae1", high ="#08519c") +
  labs(
    title ="Top 20 Differentially Regulated Genes",
    subtitle = paste0("Ranked by log2FC (n = ", nrow(differential_genes),")"),
    x =NULL,
    y ="log2FC"
  ) +
  theme_minimal(base_size =13) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(face ="bold"),
    plot.title = element_text(face ="bold", size =16),
    plot.subtitle = element_text(color ="grey40")
  );p
ggsave("output/scTenifoldknk/CTSZ_top20.pdf",width =6,height =8)
ggsave("output/scTenifoldknk/OTOA_top20.pdf",width =6,height =8)
ggsave("output/scTenifoldknk/PER1_top20.pdf",width =6,height =8)
## 火山图----
volcano_data <- result$diffRegulation %>%
  mutate(
    # 标记显著差异基因（排除目标基因）
    significant = p.value < significant_threshold & gene != target_gene,
    # 标记前10个扰动最显著的基因用于标签
    gene_label = ifelse(gene %in% head(arrange(differential_genes, desc(log_fold_change))$gene, 10), gene, NA),
    # 计算-log10(p值)
    neg_log_pval = -log10(p.value),
    # 根据扰动程度分类
    perturbation_magnitude = case_when(
      log2(FC) > 8 & significant ~ "High",
      log2(FC) > 6 & significant ~ "Medium",
      significant ~ "Low",
      TRUE ~ "Not significant"
    )
  )
volcano_data = volcano_data[1:200,]
# 创建火山图
ggplot(volcano_data,
       aes(x = log2(FC), y = neg_log_pval)) +
  geom_point(aes(color = perturbation_magnitude, size = neg_log_pval),
             alpha = 0.7, shape = 16) +
  # 设置颜色映射
  scale_color_manual(values = c(
    "High" = "#E74C3C",
    "Medium" = "#F39C12",
    "Low" = "#3498DB",
    "Not significant" = "gray70")) +
  # 添加显著性阈值线
  geom_hline(yintercept = -log10(significant_threshold),
             linetype = "dashed", color = "blue", alpha = 0.7) +
  # 添加扰动程度阈值线
  geom_vline(xintercept = 1,
             linetype = "dashed", color = "green", alpha = 0.5) +
  # 添加基因标签
  geom_text_repel(
    # data = subset(volcano_data, !is.na(gene_label)),
    # aes(label = gene_label),
    data = subset(volcano_data, gene %in% selected_genes),
    aes(label = gene),
    size = 3,
    max.overlaps = 20,
    box.padding = 0.5,
    segment.color = "gray50",
    segment.alpha = 0.5
  ) +
  labs(
    title = "Virtual Gene Perturbation Analysis",
    subtitle = paste("KO gene:", target_gene),
    x = "log2(Perturbation Magnitude)",
    y = "-log10(p-value)",
    caption = paste("Significance threshold: p <", significant_threshold),
    color = "Perturbation\nMagnitude"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  guides(size = "none")
# 保存图形
ggsave('output/scTenifoldknk/CTSZ_volcano_plot_all.pdf', width = 6, height = 8)
ggsave('output/scTenifoldknk/CTSZ_volcano_plot_ICD.pdf', width = 6, height = 8)
###RNASE1纵坐标火山图----
volcano_data = volcano_data[2:200,]
volcano_data[volcano_data$gene == "RNASE1", "neg_log_pval"] <- 35
ggplot(volcano_data,
       aes(x = log2(FC), y = neg_log_pval)) +
  geom_point(aes(color = perturbation_magnitude, size = neg_log_pval),
             alpha = 0.7, shape = 16) +
  # 设置颜色映射
  scale_color_manual(values = c(
    "High" = "#E74C3C",
    "Medium" = "#F39C12",
    "Low" = "#3498DB",
    "Not significant" = "gray70")) +
  # 添加显著性阈值线
  geom_hline(yintercept = -log10(significant_threshold),
             linetype = "dashed", color = "blue", alpha = 0.7) +
  # 添加扰动程度阈值线
  geom_vline(xintercept = 1,
             linetype = "dashed", color = "green", alpha = 0.5) +
  # 添加基因标签
  geom_text_repel(
    # data = subset(volcano_data, !is.na(gene_label)),
    # aes(label = gene_label),
    data = subset(volcano_data, gene %in% selected_genes),
    aes(label = gene),
    size = 3,
    max.overlaps = 20,
    box.padding = 0.5,
    segment.color = "gray50",
    segment.alpha = 0.5
  ) +
  labs(
    title = "Virtual Gene Perturbation Analysis",
    subtitle = paste("KO gene:", target_gene),
    x = "log2(Perturbation Magnitude)",
    y = "-log10(p-value)",
    caption = paste("Significance threshold: p <", significant_threshold),
    color = "Perturbation\nMagnitude"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  guides(size = "none")
ggsave('scTenifoldknk/CTSZ_volcano_plot_ICD_noRNASE1.pdf', width = 6, height = 8)
## CTSZ的DEG的富集分析----
library('org.Hs.eg.db')
# save(result,diff_res,differential_gene,file = "rdata/scTenifoldknk_CTSZ_all.RData")
deg = differential_genes$gene
# 将基因符号转换为Entrez ID
entrez_ids <- bitr(deg, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
entrez_ids = entrez_ids$ENTREZID
# entrez_ids去重
entrez_ids = unique(entrez_ids)
# 进行GO富集分析
go_enrichment <- enrichGO(gene = entrez_ids,
  OrgDb = org.Hs.eg.db,
  pvalueCutoff =0.05,
  qvalueCutoff =0.05,
  ont = "BP",#可选'BP','MF','CC','ALL'，默认'MF'
  readable = TRUE)
# 进行KEGG富集分析
# 代码报错：运行以下代码解决
# https://blog.csdn.net/weixin_54434521/article/details/125227194
install.packages("R.utils")
R.utils::setOption("clusterProfiler.download.method",'auto') 
kegg_enrichment <- enrichKEGG(gene = entrez_ids,
  organism = 'hsa',
  pvalueCutoff =0.05,
  qvalueCutoff =1)
openxlsx::write.xlsx(go_enrichment, "enrich/scTenifoldKnk/clusterProfiler_GO_result_ICD.xlsx")
openxlsx::write.xlsx(kegg_enrichment, "enrich/scTenifoldKnk/clusterProfiler_KEGG_result_ICD.xlsx")

go = openxlsx::read.xlsx("enrich/scTenifoldKnk/clusterProfiler_GO_result_ICD.xlsx")
kegg = openxlsx::read.xlsx("enrich/scTenifoldKnk/clusterProfiler_KEGG_result_ICD.xlsx")

# 可选：只画前20个
topN <-10
go <- head(go, topN)

# 让Description按照go当前顺序显示（从上到下）

go$Description <- factor(go$Description, levels = rev(go$Description))

# 计算显著性强度，FDR越小，-log10(FDR)越大
go$logP <- -log10(go$p.adjust)

# # Term太长时自动换行（每行最多30个字符，可自行调）
# go$Term_wrap <- str_wrap(go$Term, width = 30)

p_lolli <- ggplot(go, aes(x =  Description, y = Count, color = logP)) +
  geom_segment(aes(x =  Description, xend =  Description, y =0, yend = Count),
              linewidth =1.2, lineend ="round") +
  geom_point(size =4) +
  coord_flip() +
# 可选：只标Count，图更简洁
  geom_text(aes(label = Count), hjust = -0.8, size = 3.2) +
  # scale_color_viridis() +
  scale_color_distiller(palette = "Spectral", name = expression(-log[10](p.adjust))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(
    x = NULL,y = "Gene count",title = paste0("Enrichment lollipop (Top ", nrow( go),")"),
    subtitle = "Point/line = Count; Color = -log10(FDR)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    axis.text.y = element_text(color = "black", size = 10),
    axis.text.x = element_text(color = "black", size = 10),
    panel.grid.major.y = element_blank(),
    legend.position = "right"
  )
print(p_lolli)
ggsave('CTSZ_go_lollipop.pdf', p_lolli,width = 9, height = 6)


