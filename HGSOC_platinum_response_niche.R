#######
library(Seurat)
library(SeuratObject)
library(scDblFinder)
library(SingleCellExperiment)
library(harmony)
######## 1. 设置文件夹路径###############
data_path <- "F:/HGSOC/Platinum_response"

# 2. 获取所有 rds 文件的完整路径
file_list <- list.files(path = data_path, pattern = "\\.rds$", full.names = TRUE)

# 3. 循环读取并直接赋值到全局环境
for (file_path in file_list) {
  # 提取文件名（去除路径和 .rds 后缀）作为变量名
  var_name <- tools::file_path_sans_ext(basename(file_path))
  
  # 打印进度，方便监控
  message("正在读取: ", var_name)
  
  # 执行读取并赋值
  assign(var_name, readRDS(file_path))
}

# 4. 查看当前环境中的变量
# ls()

# 2. 获取当前环境中所有以 "GSE" 开头的变量名
# 如果你的变量名规律不同，可以修改 pattern 参数
dataset_names <- ls(pattern = "^GSE")

# 3. 开始循环处理
for (name in dataset_names) {
  message(">>> 正在处理: ", name)
  
  # 从变量名获取对象
  obj <- get(name)
  
  # 计算线粒体基因比例
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  
  # 计算核糖体基因比例 (建议用 ^RP[SL] 更精准，但按你的要求用 ^RP 也可以)
  obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^RP")
  
  # 执行过滤
  obj <- subset(obj, subset = nCount_RNA > 500 & nCount_RNA < 25000 &
                  nFeature_RNA > 200 & nFeature_RNA < 5000 & 
                  percent.mt < 10 & percent.rb < 40)
  
  # 将处理后的对象覆盖回原变量名
  assign(name, obj)
  
  # 释放临时内存
  rm(obj)
  gc()
}

message("所有数据集质控过滤完成！")

#批量处理双胞##############
library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)
library(BiocParallel)

data_path <- "F:/HGSOC/Platinum_response"
file_list <- list.files(data_path, pattern = "\\.rds$", full.names = TRUE)
bp_param <- SerialParam() 

for (f_path in file_list) {
  f_name <- basename(f_path)
  message("\n[", Sys.time(), "] 正在处理文件: ", f_name)
  
  # A. 读取数据
  seu <- readRDS(f_path)
  
  # B. 检查样本细胞数
  # 确保 orig.ident 是字符型，方便匹配
  seu$orig.ident <- as.character(seu$orig.ident)
  cell_counts <- table(seu$orig.ident)
  
  # 找出细胞数 > 100 的样本
  keep_samples <- names(cell_counts[cell_counts > 100])
  
  if (length(keep_samples) == 0) {
    message("   ⚠️ 跳过文件: 所有样本细胞数均过少。")
    next
  }
  
  # 使用 %in% 进行过滤，这种方式比 idents = ... 更不容易报错
  if (length(keep_samples) < length(cell_counts)) {
    message("   ℹ️ 剔除过小样本，保留: ", length(keep_samples), " 个样本")
    seu <- subset(seu, subset = orig.ident %in% keep_samples)
  }
  
  # C. 格式转换
  sce <- as.SingleCellExperiment(seu)
  
  # D. 运行 scDblFinder (带错误捕获)
  message("   >>> 正在鉴定双细胞...")
  result <- tryCatch({
    scDblFinder(sce, samples = "orig.ident", BPPARAM = bp_param)
  }, error = function(e) {
    message("   ❌ scDblFinder 在此文件运行失败: ", e$message)
    return(NULL)
  })
  
  if (is.null(result)) {
    rm(seu, sce)
    gc()
    next
  }
  
  # E. 结果写回
  seu$scDblFinder.class <- result$scDblFinder.class
  seu$scDblFinder.score <- result$scDblFinder.score
  
  # 仅保留单细胞
  seu_clean <- subset(seu, subset = scDblFinder.class == "singlet")
  
  # F. 覆盖保存
  message("   >>> 正在覆盖保存至: ", f_path)
  saveRDS(seu_clean, file = f_path)
  
  # G. 清理内存
  rm(seu, sce, seu_clean, result)
  gc()
}

message("\n✅ 流程全部结束。")
#######合并文件##########
#1. 设置路径并获取文件列表
data_path <- "/home/taurus/OC_singlecell_dataset/datasets"
files <- list.files(data_path, pattern = "\\.rds$", full.names = TRUE)

# 2. 批量读取为列表
message(">>> 正在读取所有处理后的文件...")
seu_list <- lapply(files, readRDS)

# 3. 使用文件名（如 GSE ID 或 HGSOC_WXP）作为 Cell ID 前缀
# 防止不同样本间的细胞条形码（Barcode）重复
dataset_names <- tools::file_path_sans_ext(basename(files))
names(seu_list) <- dataset_names

# 4. 执行合并
message(">>> 正在合并 ", length(seu_list), " 个数据集...")
combined_seu <- merge(
  x = seu_list[[1]],
  y = seu_list[-1],
  add.cell.ids = dataset_names,
  project = "HGSOC_platinum_Project"
)

# 5. 保存合并后的大对象
message(">>> 正在保存合并后的对象 (约 200万+ 细胞)...")
saveRDS(combined_seu, file = file.path(data_path, "HGSOC_platinum.rds"))

# 清理列表释放内存
rm(seu_list)
gc()

OC<- NormalizeData(OC,normalization.method = "LogNormalize", scale.factor = 10000)
OC<- FindVariableFeatures(OC, selection.method = "vst",nfeatures = 2000)

OC<- ScaleData(OC,vars.to.regress = c("percent.mt", "nCount_RNA"),
               features = VariableFeatures(OC),
               verbose = TRUE)
OC<- RunPCA(OC, features = VariableFeatures(OC), npcs = 50)
ElbowPlot(OC,ndims = 50)
OC<- RunHarmony(OC, 
                group.by.vars = "datasets", 
                max_iter=30,
                dims.use = 1:50)
OC<- FindNeighbors(OC, reduction = "harmony", dims = 1:50)

########Normalize_scale##############
#HGSOC_platinum_nonEpi<- subset(HGSOC_platinum, celltype_v1=="Epithelial cells")
HGSOC_platinum_nonEpi<- subset(HGSOC_platinum,subset = celltype_v1 != "Epithelial cells")

seu_obj<- NormalizeData(seu_obj,
                        normalization.method = "LogNormalize",
                        scale.factor = 10000)
seu_obj<- FindVariableFeatures(seu_obj, 
                               selection.method = "vst",
                               nfeatures = 2000)
seu_obj<- ScaleData(seu_obj,vars.to.regress = c("percent.mt", "nCount_RNA"),
                    features = VariableFeatures(seu_obj),
                    verbose = TRUE)
seu_obj<- RunPCA(seu_obj,  
                 features = VariableFeatures(seu_obj),
                 npcs = 60)
ElbowPlot(seu_obj,ndims = 60)
seu_obj<- RunHarmony(seu_obj, 
                     group.by.vars = "Datasets", 
                     max_iter=20,
                     dims.use = 1:40)
seu_obj<- FindNeighbors(seu_obj,
                        dims = 1:40)
# library(future)
# plan("multisession", workers = 16)
#HGSOC_CD8<- FindClusters(HGSOC_CD8, resolution = 0.8,algorithm = 4)
#Small_Macro <- subset(Macro_SPP1_Clean, downsample = 5000)
DimPlot(seu_obj,group.by = "celltype_v1",label = F,cols = ljycolor,
        repel = F,alpha = 0.8,
        pt.size = 1.2,label.size = 3,shuffle = FALSE)
##############Covarnet#######################
library(CoVarNet)
library(openxlsx)
meta<-read.xlsx("platinum_response_covarnet.xlsx")
meta[1:5,1:3]
#Preparing annotation files
meta<- meta[meta$Cellsort %in% c("Total"), ]  
rt_sp <- names(table(meta$sampleID))[table(meta$sampleID) >= 10]
meta <- meta[meta$sampleID %in% rt_sp, ]
#Cell subset frequency matrix
mat_fq_raw<-freq_calculate(meta)
mat_fq_norm<-freq_normalize(mat_fq_raw,normalize="minmax")
dim(mat_fq_norm)
#Performing NMF decomposition on frequency matrix
res_30 <- nmf(mat_fq_norm,
              rank = 2:30, 
              nrun=100,
              method = "nsNMF", 
              seed = 123456, .options = "vp")
plot(res_30)
K=12
NMF_K12<-nmf(mat_fq_norm, K, method = "nsNMF", seed = 77, nrun = 50)
colnames(basis(NMF_K12))=c("CM01","CM02","CM03","CM04","CM05",'CM06','CM07','CM08','CM09','CM10','CM11','CM12')
rownames(coef(NMF_K12))=c("CM01","CM02","CM03","CM04","CM05",'CM06','CM07','CM08','CM09','CM10','CM11','CM12')
#Visualizing characteristics of CMs
pdf("HGSOC_platinum_nonEpi_covarnet_v2_k=12.pdf", width = 8, height = 8)
gr.weight_all(NMF_K12)
dev.off()
pdf("HGSOC_platinum_nonEpi_covarnet_v3_k=12.pdf", width = 12, height = 6)
gr.weight_top(NMF_K12,num=12)
dev.off()
#Visualizing the distribution of CMs across samples
h<-coef(NMF_K12)
max_cm <- apply(h, 2, function(x) rownames(h)[which.max(x)])
max_cm<-gsub("CM", "CMT",max_cm)
max_cm[1:15]
#Visualizing the distribution of CMs across samples
pdf("HGSOC_platinum_nonEpi_covarnet_v4_k=12.pdf", width = 12, height = 12)
gr.distribution(NMF_K12,meta=meta,group="sampleID") 
dev.off()
w <- basis(NMF_K12)
module_assign <- apply(w, 1, which.max)

module_df <- data.frame(
  subCluster = rownames(w),
  CM = colnames(w)[module_assign],
  stringsAsFactors = FALSE
)

write.csv(module_df, "HGSOC_platinum_nonEpi_CM_assignment_k12.csv", row.names = FALSE)
head(module_df)

# 稍微加宽一点，给图例留位置
#Specifically correlated subset pairs
cor_pair<-pair_correlation(mat_fq_raw,method="pearson")
# saveRDS(cor_pair,"./result/cor_pair.rds")
head(cor_pair)
#Interconnecting co-occurring nodes via specifically correlated edges to construct CM networks
top_n=12
network<-cm_network(NMF_K12,cor_pair,top_n,corr=0.02,fdr=1)
each<-network$each
gr.igraph_each(each,Layout=layout_in_circle) 

# 1. 提取 Basis Matrix (W矩阵)
# 行：subCluster / 细胞亚群
# 列：NMF模块
w_matrix <- basis(NMF_K12)
# 检查行名（应为你的亚群名称）
print(rownames(w_matrix))
# 检查列名（应为模块名称）
print(colnames(w_matrix))
# 2. 为每个亚群分配其主导模块（取最大权重）
subcluster_to_module <- apply(w_matrix, 1, which.max)
# 3. 打印每个模块权重最高的前3个亚群
for(i in 1:ncol(w_matrix)){
  top_cells <- names(sort(w_matrix[, i], decreasing = TRUE)[1:3])
  cat(paste0(colnames(w_matrix)[i], " 主要包含: ",
             paste(top_cells, collapse = ", "), "\n"))
}
# 4. 整理为数据框
mapping_df <- data.frame(
  subCluster = names(subcluster_to_module),
  NMF_Module = colnames(w_matrix)[subcluster_to_module],
  stringsAsFactors = FALSE
)
print(mapping_df)
write.csv(mapping_df, "HGSOC_platinum_nonEpi_subCluster_to_NMFmodule_k12.csv", row.names = FALSE)

# 假设你的 Seurat 对象中存放细胞类型的列名叫 "cell_type"
# 请根据实际情况修改，例如 seurat_obj$broad_type 或 seurat_obj$annotation
current_idents <- as.character(sc_obj$celltype_v3) 

# 创建一个映射向量
# 逻辑：根据细胞现在的类型，查找它对应的 Module
CM_platinum_k12  <- mapping_df$CoVarNet_Module[match(current_idents, mapping_df$CellType)]

# 将结果写入 Seurat 的 meta.data
sc_obj$CM_platinum_k12 <- CM_platinum_k12

# 检查是否成功
table(sc_obj$CM_platinum_k12)
#########################Cellratio#####################
library(Startrac)
library(ggplot2)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)
library(Seurat)
library(tidyverse)
library(readr)
library(qs)
library(BiocParallel)
register(MulticoreParam(workers = 8, progressbar = TRUE)) 
#HGSOC<- subset(OC,Histological_type=="HGSOC")
Ratio <-HGSOC_platinum_B05_plasma@meta.data %>% 
  dplyr::count(orig.ident) %>% 
  #dplyr::group_by(platinum_v2) %>% 
  dplyr::mutate(Freq = n/sum(n)*100)
Ratio$platinum_v2<- factor(Ratio$platinum_v2, 
                   levels = c("Sensitive","Resistant"))
ggplot(Ratio, aes(x = Freq,y =platinum_v2, fill = CoVarNet_Module_K12))+
  geom_col()+
  theme_classic()+
  scale_fill_manual(values = c("CM01"="#d2ebc8",
                               "CM02"="#7dbfa7",
                               "CM03"="#ee934e",
                               "CM04"="#9b5b33",
                               "CM05"="#b383b9",
                               "CM06"="#bbdd78",
                               "CM07"="#3C77af",
                               "CM08"="#aecde1",
                               "CM09"="#d1352b",
                               "CM10"="#f5cfe4",
                               "CM11"="#8fa4ae",
                               "CM12"="#f5d2ab"
                               
  ))+coord_flip()


DotPlot(HGSOC_platinum_nonEpi, features = markers, cols = "RdYlBu") + 
  coord_flip() +
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) + 
  # 因为已经 coord_flip 了，原本的 RotatedAxis() 可能会干扰新的 X 轴，建议在 theme 中手动控制
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", size = 1),
    panel.grid.major.x = element_line(color = "grey90"),
    panel.grid.major.y = element_line(color = "grey90"),
    axis.title = element_blank(),
    # 调整现在的 X 轴（细胞类型）文字
    axis.text.x = element_text(size = 10, color = "black", angle = 45, hjust = 1), 
    # 调整现在的 Y 轴（基因名）文字
    axis.text.y = element_text(size = 10, color = "black")
  )
library(tidyverse)
library(rstatix)
library(scales)
library(grid)

dat <- read.delim(
  "CM05_celltype_ratio(1).txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

dat$platinum <- factor(dat$platinum, levels = c("Sensitive", "Resistant"))


sample_total <- dat %>%
  count(orig.ident, platinum, name = "total_non_epi_cells")


prop_df <- dat %>%
  count(orig.ident, platinum, celltype, name = "celltype_cells") %>%
  left_join(sample_total, by = c("orig.ident", "platinum")) %>%
  mutate(proportion = celltype_cells / total_non_epi_cells)


all_samples <- dat %>% distinct(orig.ident, platinum)
all_celltypes <- dat %>% distinct(celltype)

prop_df_full <- all_samples %>%
  crossing(all_celltypes) %>%
  left_join(prop_df, by = c("orig.ident", "platinum", "celltype")) %>%
  left_join(sample_total, by = c("orig.ident", "platinum"), suffix = c("", ".y")) %>%
  mutate(
    celltype_cells = replace_na(celltype_cells, 0),
    total_non_epi_cells = coalesce(total_non_epi_cells, total_non_epi_cells.y),
    proportion = replace_na(proportion, 0)
  ) %>%
  select(orig.ident, platinum, celltype, celltype_cells, total_non_epi_cells, proportion)

  group_by(celltype) %>%
  wilcox_test(proportion ~ platinum) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  ungroup()

median_df <- prop_df_full %>%
  group_by(celltype, platinum) %>%
  summarise(med = median(proportion), .groups = "drop") %>%
  pivot_wider(names_from = platinum, values_from = med) %>%
  mutate(
    median_diff = Sensitive - Resistant,
    direction = case_when(
      median_diff > 0 ~ "Higher in Sensitive",
      median_diff < 0 ~ "Higher in Resistant",
      TRUE ~ "No difference"
    )
  )

stat_df <- stat_df %>%
  left_join(median_df, by = "celltype") %>%
  arrange(p.adj, desc(abs(median_diff)))

write.csv(stat_df, "all_non_epi_celltype_stats_CellNature_style.csv", row.names = FALSE)

celltype_order <- stat_df$celltype

plot_df_all <- prop_df_full %>%
  mutate(celltype = factor(celltype, levels = rev(celltype_order)))

stat_df_all <- stat_df %>%
  mutate(celltype = factor(celltype, levels = rev(celltype_order)))

stat_label_df <- plot_df_all %>%
  group_by(celltype) %>%
  summarise(
    x = 1.5,
    y = max(proportion, na.rm = TRUE) * 1.10,
    .groups = "drop"
  ) %>%
  left_join(
    stat_df_all %>% select(celltype, p, p.adj),
    by = "celltype"
  ) %>%
  mutate(
    p_label = case_when(
      p < 0.001 ~ "P < 0.001",
      p >= 0.001 & p < 0.9995 ~ paste0("P = ", formatC(p, format = "f", digits = 3)),
      TRUE ~ "P = 1.000"
    )
  )

fill_cols <- c(
  "Sensitive" = "#4C78A8",
  "Resistant" = "#D95F5F"
)

p_final <- ggplot(plot_df_all, aes(x = platinum, y = proportion, fill = platinum)) +
  geom_boxplot(
    width = 0.58,
    outlier.shape = NA,
    linewidth = 0.35,
    alpha = 0.92,
    color = "black"
  ) +
  geom_jitter(
    aes(color = platinum),
    width = 0.10,
    size = 1.35,
    alpha = 0.85,
    stroke = 0
  ) +
  stat_summary(
    fun = median,
    geom = "point",
    shape = 95,
    size = 5.5,
    color = "black"
  ) +
  geom_text(
    data = stat_label_df,
    aes(x = x, y = y, label = p_label),
    inherit.aes = FALSE,
    size = 2.55,
    fontface = "plain",
    color = "black"
  ) +
  facet_wrap(
    ~ celltype,
    scales = "free_y",
    ncol = 5
  ) +
  scale_fill_manual(values = fill_cols) +
  scale_color_manual(values = fill_cols) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0.02, 0.18))
  ) +
  labs(
    x = NULL,
    y = "Proportion in all non-epithelial cells",
    title = "Non-epithelial cell-type composition by platinum response"
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    plot.title = element_text(
      size = 13,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    axis.title.y = element_text(
      size = 11,
      face = "bold",
      margin = margin(r = 8)
    ),
    axis.text.x = element_text(
      size = 8.2,
      face = "bold",
      color = "black",
      angle = 25,
      hjust = 1
    ),
    axis.text.y = element_text(
      size = 7.8,
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.35,
      color = "black"
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      size = 8.2,
      face = "bold",
      color = "black",
      margin = margin(b = 2)
    ),
    panel.spacing = unit(0.95, "lines"),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.55, "cm"),
    plot.margin = margin(8, 10, 8, 10)
  ) +
  guides(
    fill = guide_legend(override.aes = list(alpha = 1, size = 3)),
    color = "none"
  )

p_final


n_celltypes <- n_distinct(plot_df_all$celltype)

## 根据celltype数量自动调整高度
plot_height <- max(10, ceiling(n_celltypes / 5) * 1.45)

ggsave(
  filename = "all_non_epi_celltypes_CellNature_style.pdf",
  plot = p_final,
  width = 16,
  height = plot_height,
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

##########Roe##############
data<- read.table("Roe.txt",header = T,sep = "\t")
Roe <- calTissueDist(data,
                     byPatient = F,
                     colname.cluster = "celltype",
                     #colname.patient = "tumor_type",
                     colname.tissue = "platinum",
                     method = "chisq", 
                     min.rowSum = 0) 


Roe <- na.omit(Roe)
my_palette<-colorRampPalette(c("#313695", "#4575B4", "#74ADD1", 
                               "#ABD9E9", "#FFFFBF", 
                               "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026"))(100)

# 设置以1为中心的对称断点
max_abs_deviation<-max(abs(Roe-1),na.rm =TRUE)
breaks<-seq(1-max_abs_deviation,1+max_abs_deviation,
            length.out =101)

# 定义Ro/e分级标准，生成与Roe同维度的标注矩阵（关键步骤）
# 根据Ro/e值替换为对应符号
anno_matrix<-ifelse(
  Roe>1,"+++",
  ifelse(Roe>0.8&Roe<=1,"++",
         ifelse(Roe>0.2&Roe<=0.8,"+",
                ifelse(Roe>0&Roe<=0.2,"+/−","−")))
)

# 显示加减号的热图：
desired_row_order <- c("B cells","NK/T cells",
                       "Myeloid cells","Mast cells",
                       "Endothelial cells","Stromal cells","Epithelial cells")
desired_row_order <- c("B cells","CD4+ Tcells","CD8+ Tcells","NK cells",
                       "DCs","pDCs","Monocytes","Macrophages","Mast cells",
                       "Endothelial cells","Fibroblasts","Pericytes","SMCs","Epithelial cells")
desired_col_order <- c("Treatment_naive", "Chemotherapy", "PARPi", "Chemo_PARPi") 
Roe_reordered <- Roe[desired_row_order, desired_col_order,drop = FALSE]
pheatmap(Roe,
         cluster_cols = FALSE,
         cluster_rows = FALSE,
         color =my_palette,
         breaks =breaks,legend_breaks =c(-4,-2,0,1,2,4,6),#c(fivenum(Roe),1)
         display_numbers =anno_matrix # 传递标注矩阵，显示符号而非数值 
)


#转成数据框
Roe <- as.data.frame(Roe)
Roe <- na.omit(Roe)
#这是一个长数据，不妨直接使用ggplot2绘制热图
colnames(Roe) <- c('celltype','group','value')
#根据原文，把数值上限定为2
Roe$value = as.numeric(as.character(Roe$value))
Roe$value <- pmin(pmax(Roe$value, 0), 3)
Roe$value[Roe$value ==0] = 0
#保留两位小数
Roe$value = round(Roe$value, 2)
#调整一下顺序
Roe$group <- as.character(Roe$group)
dput(unique(Roe$celltype))
Roe$group <- factor(Roe$group, levels= c("Sensitive", "Resistant"))
Roe$celltype <- factor(Roe$celltype, levels= c("Epithelial cells", "SMCs","Pericytes","Fibroblasts", "Endothelial cells",
                                               "Mast cells","Neutrophils","Macrophages","Monocytes","pDCs","DCs","ILCs",
                                               "NK cells","CD8+ Tcells","CD4+ Tcells","Plasma cells","B cells"))
Roe$celltype <- factor(Roe$celltype, levels= c("CM12","CM11","CM10","CM09","CM08"
  ,"CM07", "CM06", "CM05","CM04","CM03","CM02","CM01"))

Roe$celltype <- factor(Roe$celltype, levels= c("B_05_Plasma_IGHG1",
                                               "B_04_MKI67","B_03_TCL1A",
                                               "B_02_HSPA1A","B_01_MS4A1"))

Roe$celltype <- factor(Roe$celltype, levels= c(
  "S14_Pericytes_STMN1","CD4_T03_CXCL13","S_Fib_01_COLEC11","CD4_T02_ISG15",
  "B_03_TCL1A","B_02_HSPA1A","CD4_T01_TNFRSF9","B_04_MKI67",
  "NK_04_SELL", "CD8_T01_MKI67","S16_EC_FLT1","B_05_Plasma_IGHG1"))

cc = colorRampPalette((brewer.pal(n = 7,"OrRd")))  
#使用ggplot2绘图
ggplot(Roe, aes(group, celltype)) + 
  geom_tile(aes(fill = value, fill = value),size=0.5,color = 'black') +
  scale_fill_gradient2(low = "white", high = cc(100)[60]) +
  scale_y_discrete(position = "right") +
  geom_text(aes(label=value),col ="black",size = 3) +
  theme(axis.title = element_blank(), 
        axis.ticks = element_blank(),
        axis.text.x = element_text(size = 12,angle = 45, hjust = 1,color = 'black'), 
        axis.text.y = element_text(size = 12,color = 'black')) +
  labs(fill =paste0("Ro/e "))

# 1. 统计细胞数量（假设你的 metadata 已经去除了 "Unknown" 或者你不想让它们参与检验）
# 如果含有 Unknown，建议先过滤： metadata %>% filter(Cytotoxicity_group != "Unknown")
count_df <- metadata %>%
  group_by(Cytotoxicity_group, Metastasis_model) %>%
  summarise(Count = n(), .groups = "drop")

# 2. 转换为宽格式
wide_df <- count_df %>%
  pivot_wider(names_from = Cytotoxicity_group, values_from = Count, values_fill = 0)

# 3. 修复版的 logFC 和 Fisher 检验
wide_df <- wide_df %>%
  mutate(
    Total_High = sum(High),
    Total_Low = sum(Low),
    # 修复：分母改为 Low / Total_Low
    logFC = log2((High / Total_High + 1e-5) / (Low / Total_Low + 1e-5))
  ) %>%
  rowwise() %>%
  mutate(
    p_value = fisher.test(matrix(c(High, Total_High - High,
                                   Low, Total_Low - Low), nrow = 2))$p.value
  ) %>%
  ungroup() %>%
  mutate(adj_p = p.adjust(p_value, method = "BH"))

# 4. 修复版的可视化数据准备：处理 Inf
data <- wide_df %>%
  mutate(
    # 防止 p_value 为绝对的 0 导致 -log10 出现 Inf
    p_value = ifelse(p_value == 0, 1e-300, p_value),
    Neglog10P = -log10(p_value)
  )

# 查看修复后的数据结构
print(head(data))

# 5. 绘制点图 (类似火山图)
p <- ggplot(data, aes(x = logFC, y = Neglog10P, color = Metastasis_model, label = Metastasis_model)) +
  geom_point(size = 5, alpha = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", linewidth = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray", linewidth = 0.5) +
  # 调整了 text 的位置，防止和点重叠
  geom_text(size = 4, vjust = -1.5, check_overlap = TRUE, fontface = "bold") +
  scale_color_manual(values = c("Implant_Metastasis" = "#00A08A",
                                "Primary" = "#D51F26",
                                "Hema_Metastasis" = "#F98400",
                                "Lymph_Metastasis" = "#F2AD00")) +
  # 限制 Y 轴上限，防止极小的 p_value 把图表拉得太长（可选，根据出图效果决定）
  # scale_y_continuous(limits = c(0, 320)) + 
  labs(
    title = "HGSOC CD8 Cytotoxicity High vs Low across Metastasis Models",
    x = "log2 Fold Change (Enrichment of High vs Low)",
    y = "-log10(P-value)",
    color = "Metastasis Model"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "right",
    legend.text = element_text(size = 10)
  )

print(p)
###############cellchat################
library(CellChat)
library(patchwork)
library(Seurat)
library(SeuratData)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 50 * 1024^3) 
data.input <- GetAssayData(seu_obj, layer = 'data')
meta.data =seu_obj@meta.data
#1.2创Cellchat对象
cellchat <- createCellChat(object = data.input, 
                           meta = meta.data, 
                           group.by = "celltype_v3")

### 1.3 加载CellChat受配体数据库
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
# Show the structure of the database
dplyr::glimpse(CellChatDB$interaction)
# use a subset of CellChatDB for cell-cell communication analysis
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted Signaling
CellChatDB.use <- CellChatDB # simply use the default CellChatDB
cellchat@DB <- CellChatDB.use
### 1.5 对表达数据进行预处理，用于细胞间通讯分析
# subset the expression data of signaling genes for saving computation cost
cellchat<-subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 16) # do parallel
#识别过表达的基因
cellchat <- identifyOverExpressedGenes(cellchat)
#识别过表达的配体受体对
cellchat <- identifyOverExpressedInteractions(cellchat)
#Part2:细胞-细胞通讯网络的推断
##Step1.计算通讯概率，推断细胞通讯网络
cellchat <- computeCommunProb(cellchat,population.size = T)
# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
cellchat <- filterCommunication(cellchat, min.cells = 10)
##Step2.all the inferred cell-cell communications at the level of ligands/receptors(提取保存结果)
#df.net <- subsetCommunication(cellchat)
#write.csv(df.net, "HGSOC_Implant_FOLR2_CAF_downsample_3000_cellchat_result.csv")
#access the the inferred communications at the level of signaling pathways
#df.net1 <- subsetCommunication(cellchat,slot.name = "netP")
##Step3.计算cell-cell communication
#计算每个信号通路相关的所有配体-受体相互作用的通信结果
cellchat <- computeCommunProbPathway(cellchat)
#计算整合的细胞类型之间通信结果
cellchat<-aggregateNet(cellchat)
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F, title.name = "Interaction weights")

color.use <- c("#843C39", "#8C6D31", "#E6550D", "#3182BD", "#54990F","#E7BA52", "#31A354", "#E41A1C", "#6BAED6")
mat <- as.data.frame(cellchat@net$weight)
mat <- mat[celltype_order,]#行排序
mat <- mat[,celltype_order] %>% as.matrix()

par(mfrow = c(3,3), xpd=TRUE,mar = c(1, 1, 1, 1))
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, 
                   weight.scale = T, arrow.size=0.05,
                   arrow.width=1, edge.weight.max = max(mat), 
                   title.name = rownames(mat)[i],
                   color.use = cell_col)
}

netVisual_bubble(cellchat, sources.use = c(1), 
                 targets.use = c(2,3,4,5,6,7,8,9), 
                 remove.isolate = FALSE)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing",color.use = cell_col,
                                         width=8,height = 12)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming",color.use = cell_col,
                                         width=8,height = 12)
ht1 + ht2
gg1 <- netAnalysis_signalingRole_scatter(cellchat)#所有通路


################CytoTRACE#############
#CytoTRACE分析很简单，输入用单细胞count矩阵，数据就用之前我们用过的mouse_data
#mouse_data <- readRDS("hgsoc_.rds")
library(CytoTRACE)
exp1 <- as.matrix(mouse_data@assays$RNA$counts)
exp1 <- exp1[apply(exp1 > 0,1,sum) >= 5,]#筛选一下，表达量太低的也没什么意义，也是缩小数据
#分析很简单，CytoTRACE函数一句话,CytoTRACE函数可多线程
#如果你的数据比较大，那么分析很慢，建议开多线程
results <- CytoTRACE(exp1,ncores = 1)
#meta数据,用于可视化
phenot <- mouse_data$celltype_v4
phenot <- as.character(phenot)
names(phenot) <- rownames(mouse_data@meta.data)
emb <- mouse_data@reductions[["umap"]]@cell.embeddings
p1=plot_cell_trajectory(mouse_monocle,color_by='Pseudotime')
p2=plot_cell_trajectory(mouse_monocle,color_by='celltype_v4')
p1+p2

plotCytoTRACE(results, phenotype = phenot, emb = emb, outputDir = './')
plotCytoGenes(results, numOfGenes = 30, outputDir = './')#可视化基因
#本质和前面是一样的，只不过转移到monocle对象上了而已
#分析结果还是用上面的，应为一样，meta用monocle的
monocle_meta <- data.frame(t(mouse_monocle@reducedDimS), 
                           mouse_monocle$Pseudotime, 
                           mouse_monocle$State, 
                           mouse_monocle$celltype_v4)
colnames(monocle_meta) <- c("C1", "C2", "Pseudotime", "State", "celltype_v4")
phenot1 <- monocle_meta$celltype
phenot1 <- as.character(phenot1)
names(phenot1) <- rownames(monocle_meta)
emb_monocle <- monocle_meta[,1:2]
####作图，新建一个monocle文件夹
plotCytoTRACE(results, phenotype = phenot, emb = emb_monocle,colors = Macro_cols)

plot_cell_trajectory(sce_obj,
                     color_by = "celltype_v4",cell_size = 0.5)+scale_color_manual(values = Macro_cols)
##############monocle2##################
ounts_matrix <- LayerData(seu_obj, 
                          assay = "RNA", layer = "counts")
mouse_expr <- as.sparse(counts_matrix)
# #分组信息
mouse_idents<-seu_obj@meta.data
# #基因信息
mouse_features <-as.matrix(mouse_expr[,1])
mouse_features[,1] <-row.names(mouse_features)
colnames(mouse_features)[1] <-c("gene_short_name")
mouse_features<-data.frame(mouse_features)
# 
# 
# #创建monocle文件
mouse_idents <- new("AnnotatedDataFrame", data = mouse_idents)
mouse_features <- new("AnnotatedDataFrame", data = mouse_features)
mouse_monocle <- newCellDataSet(as.matrix(mouse_expr),
                                phenoData = mouse_idents, 
                                featureData = mouse_features, 
                                expressionFamily=negbinomial.size())

#Estimate size factors and dispersions
mouse_monocle <- estimateSizeFactors(mouse_monocle)
mouse_monocle <- estimateDispersions(mouse_monocle)
#质量控制
mouse_monocle <- detectGenes(mouse_monocle, min_expr = 0.1)#至少10%的表达，这一步完成之后，会出现num_cells_expressed这一列
print(head(fData(mouse_monocle)))
print(head(pData(mouse_monocle)))
expressed_genes <- row.names(subset(fData(mouse_monocle), num_cells_expressed >= 10))
pData(mouse_monocle)$Total_mRNAs <- Matrix::colSums(exprs(mouse_monocle))#将UMI加入cds
mouse_monocle <- mouse_monocle[,pData(mouse_monocle)$Total_mRNAs < 1e6]#阈值按照自己实际情况

#differentialGeneTest
cds_seu_obj <- mouse_monocle
diff_test_res <- differentialGeneTest(cds_seu_obj,
                                      fullModelFormulaStr = "~subtype")
#ordering_genes <- row.names (subset(diff_test_res, qval < 0.01))
ordering_genes <- row.names(diff_test_res)[order(diff_test_res$qval)][1:2000]
cds_DGT_seu_obj<- setOrderingFilter(cds_seu_obj, ordering_genes)
plot_ordering_genes(cds_DGT_seu_obj)

seu_obj_cds<- reduceDimension(cds_DGT_seu_obj,
                              max_components = 2,
                              reduction_method = 'DDRTree')

#HGSOC_singleron_CD4_cds<-HSGOC_platinum_Myeloid_DC_PR_cds_DGT

seu_obj_monocle2<-orderCells(seu_obj_cds)
#################marker heatmap############
library(ggplot2)
Idents(HGSOC_platinum) <-"celltype_v1"
cluster.order<- c("Epithelial cells","Endothelial cells",
                  "Stromal cells","Mast cells","Myeloid cells",
                  "NK/T cells", "B cells")
Idents(HGSOC_platinum) <- factor(Idents(HGSOC_platinum), levels= cluster.order)
gene <- c("MS4A1","CD79A","CD19","CD79B","FCER2",
          "CD3D","NKG7","XCL1","TRAC","CD8A",
          "CD68","CD163","C1QA","C1QB","C1QC",'PLP1','PTGDS','MBP',
          'KIT','TPSAB1','CPA3',"MS4A2",
          "LUM","COL6A3","COL6A2","C1S","POSTN",
          "CLEC14A","VWF","EMCN","CLDN5","PECAM1",
          "KRT8","KRT18","KRT19","EPCAM","MUC16")
DotPlot(HGSOC_platinum, features = gene,cols = c("RdYlBu")) + 
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) + 
  RotatedAxis() +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA),
    panel.grid.major.x = element_line(color = "grey80"),
    panel.grid.major.y = element_line(color = "grey80"),
    axis.title = element_blank())+coord_flip() 

##############cellratio test#############
data1<- read.table("CM_test.txt",header = TRUE,sep = "\t")
cellnum<-table(data1$Sample,data1$CoVarNet_Module_K12)
cellnum[1:4,1:4]

for (i in 1:nrow(cellnum)) {
  cellnum[i,] <- cellnum[i,]/sum(cellnum[i,])  
}
cellnum <- as.data.frame(cellnum)

library(reshape2)
colnames(cellnum) <- c('Sample','Celltype','Freq')

for(i in 1:nrow(cellnum)){
  cellnum$group[i] <- strsplit(as.character(cellnum$Sample[i]),'_')[[1]][1]
}
unique(cellnum$group)
library(ggplot2)
library(ggsci)
library(ggsignif)
library(ggpubr)
unique(cellnum$group)
myplot<- list()
group_colors <- c("Sensitive"="#1F77B4","Resistant"="#D52728")
for (i in 1:length(unique(cellnum$Celltype))) {
  myplot[[i]] <-ggplot(data=cellnum[cellnum$Celltype==unique(cellnum$Celltype)[i],],
                       aes(x=group,y=Freq,fill=group))+
    
    geom_boxplot()+
    geom_jitter(width = 0.2, alpha = 0.3)+
    theme_bw()+
    theme(
      # 统一调整字体大小
      text = element_text(size = 12),           # 所有文本基础大小
      axis.text = element_text(size = 10),      # 坐标轴刻度文本
      axis.text.x.bottom = element_text(angle = 20, hjust = 1, vjust = 1, size = 10),
      axis.title = element_text(size = 11),     # 坐标轴标题
      plot.title = element_text(size = 14),     # 主标题（如果添加）
      strip.text = element_text(size = 11),     # 分面标签
      legend.text = element_text(size = 10),    # 图例文本
      legend.title = element_text(size = 11),   # 图例标题
      panel.grid = element_blank()
    ) +
    theme(panel.grid = element_blank(),
          axis.text.x.bottom = element_text(angle = 30,hjust = 1,vjust = 1))+
    scale_fill_manual(values =group_colors)+facet_wrap(~Celltype)+
    
    geom_signif(comparisons = compaired,
                step_increase = 0.2,
                #map_signif_level = F,  # 第一次出现：设置为 FALSE（显示具体 P 值）
                test = 't.test',
                #map_signif_level = c("***" = 0.001, "**" = 0.01, "*" = 0.05, "ns" = 1) # 第二次出现：设置为自定义星号
    )
  
}

p.box <- Seurat::CombinePlots(myplot,ncol = 4,legend='right')
p.box
#############enrichment clusterProlifer###########
Idents(HGSOC_platinum_nonEpi)<-"CoVarNet_Module_K12"
all.markers <- FindAllMarkers(HGSOC_platinum_nonEpi, 
                              only.pos = T, 
                              min.pct = 0.25, 
                              logfc.threshold = 0.25)
library(Seurat)
library(clusterProfiler)
library(dplyr)
library(ggplot2)
library(msigdbr)
#富集分析,我们这里就以KEGG为例子
group <- data.frame(gene=all.markers$gene,group=all.markers$cluster)#分组情况
#gene转化为ID
Gene_ID <- bitr(all.markers$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
#构建文件并分析
data  <- merge(Gene_ID,group,by.x='SYMBOL',by.y='gene')
diff_BP <- compareCluster(ENTREZID ~ group,
                          data = data,
                          fun = "enrichGO",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.05,
                          OrgDb = "org.Hs.eg.db",  # 用引号括起来
                          ont = "BP")

data_KEGG <- compareCluster(ENTREZID~group,
                            data=data,
                            fun = "enrichKEGG",#函数选择什么定义什么分析
                            pAdjustMethod = "BH",
                            pvalueCutoff = 0.05,
                            qvalueCutoff = 0.05,
                            organism= "hsa")#物种
#将gene ID转化为gene symbol
data_KEGG= setReadable(data_KEGG,OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
#获取富集分析表格文件
data_KEGG<- data_KEGG@compareClusterResult

#############enrichement fgsea in CM###############
library(dplyr)
library(Seurat)
library(clusterProfiler)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(fgsea)
library(msigdbr)
library(circlize) # 用于颜色映射
library(tibble)
library(ComplexHeatmap)
library(msigdbr)
library(dplyr)
Idents(HGSOC_platinum_nonEpi) <- "CoVarNet_Module_K12"
all.markers <- FindAllMarkers(
  HGSOC_platinum_nonEpi,
  only.pos = FALSE,
  min.pct = 0,
  logfc.threshold = 0,
  return.thresh = 1
)
# 1. Hallmark
m_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol) %>% 
  distinct()
# 2. GO Biological Process
gobp_t2g <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>% 
  dplyr::select(gs_name, gene_symbol) %>% 
  distinct()
# 3. KEGG Medicus
kegg_t2g <- msigdbr(species = "Homo sapiens", category = "C2") %>% 
  dplyr::select(gs_name, gene_symbol) %>% 
  distinct()
# 转成 fgsea 所需格式
hallmark_list <- split(m_t2g$gene_symbol, m_t2g$gs_name)
gobp_list<- split(gobp_t2g$gene_symbol, gobp_t2g$gs_name)
kegg_list<- split(kegg_t2g$gene_symbol, kegg_t2g$gs_name)

run_fgsea_from_allmarkers <- function(all_markers_df, module_name, pathways_list,
                                      rank_col = "avg_log2FC",
                                      minSize = 10, maxSize = 500) {
  
  df <- all_markers_df %>%
    dplyr::filter(cluster == module_name) %>%
    dplyr::filter(!is.na(.data[[rank_col]])) %>%
    dplyr::distinct(gene, .keep_all = TRUE)
  
  ranks <- df[[rank_col]]
  names(ranks) <- df$gene
  ranks <- ranks[!is.na(names(ranks)) & names(ranks) != ""]
  ranks <- ranks[is.finite(ranks)]
  ranks <- sort(ranks, decreasing = TRUE)
  
  fgsea(
    pathways = pathways_list,
    stats = ranks,
    minSize = minSize,
    maxSize = maxSize,
    eps = 0
  ) %>%
    as.data.frame() %>%
    dplyr::mutate(module = module_name)
}
modules <- sort(unique(all.markers$cluster))

hallmark_res <- bind_rows(lapply(modules, function(m) {
  run_fgsea_from_allmarkers(all.markers, m, hallmark_list)
}))

gobp_res <- bind_rows(lapply(modules, function(m) {
  run_fgsea_from_allmarkers(all.markers, m, gobp_list)
}))

kegg_res <- bind_rows(lapply(modules, function(m) {
  run_fgsea_from_allmarkers(all.markers, m, kegg_list)
}))

write.xlsx(hallmark_res, file="Hallmark_fgsea_CoVarNet_K12.xlsx")
write.xlsx(gobp_res,file="gobp_fgsea_CoVarNet_K12.xlsx")
write.xlsx(kegg_res,"kegg_fgsea_CoVarNet_K12.xlsx")

###############enrichement fgsea in platinum response#######
library(Seurat)
library(dplyr)
library(tibble)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(ggplot2)
library(patchwork)
# Hallmark
hallmark_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, gene_symbol) %>%
  distinct()
# GO-BP
gobp_t2g <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>%
  dplyr::select(gs_name, gene_symbol) %>%
  distinct()
# KEGG
kegg_t2g <- msigdbr(species = "Homo sapiens", category = "C2") %>%
  dplyr::select(gs_name, gene_symbol) %>%
  distinct()

run_module_gsea <- function(seu, module_name, module_col = "CoVarNet_Module_K12",
                            response_col = "platinum_v2",
                            group1 = "Sensitive", group2 = "Resistant",
                            TERM2GENE,
                            assay = NULL,
                            slot = "data",
                            minGSSize = 10,
                            maxGSSize = 500,
                            pvalueCutoff = 1) {
  
  message("Running module: ", module_name)
  
  md <- seu@meta.data
  
  # 1. 先检查列是否存在
  if (!module_col %in% colnames(md)) {
    stop("module_col not found in meta.data: ", module_col)
  }
  if (!response_col %in% colnames(md)) {
    stop("response_col not found in meta.data: ", response_col)
  }
  
  # 2. 取该模块对应细胞
  cells_use <- rownames(md)[md[[module_col]] == module_name]
  
  if (length(cells_use) == 0) {
    stop("No cells found for module: ", module_name)
  }
  
  sub <- subset(seu, cells = cells_use)
  
  # 3. 设置分组
  Idents(sub) <- response_col
  
  tb <- table(Idents(sub))
  print(tb)
  
  if (!all(c(group1, group2) %in% names(tb))) {
    stop("Module ", module_name, " does not contain both groups.")
  }
  
  # 4. 差异分析：Resistant vs Sensitive
  deg <- FindMarkers(
    object = sub,
    ident.1 = group1,
    ident.2 = group2,
    logfc.threshold = 0,
    min.pct = 0,
    return.thresh = 1,
    only.pos = FALSE,
    assay = assay,
    slot = slot
  )
  
  deg <- deg %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::filter(!is.na(gene), !is.na(avg_log2FC)) %>%
    dplyr::distinct(gene, .keep_all = TRUE)
  
  # 5. 排序向量
  geneList <- deg$avg_log2FC
  names(geneList) <- deg$gene
  geneList <- geneList[!is.na(names(geneList)) & names(geneList) != ""]
  geneList <- geneList[is.finite(geneList)]
  geneList <- sort(geneList, decreasing = TRUE)
  
  if (length(geneList) < 50) {
    stop("Too few genes in geneList for module: ", module_name)
  }
  
  # 6. GSEA
  gsea_res <- clusterProfiler::GSEA(
    geneList = geneList,
    TERM2GENE = TERM2GENE,
    minGSSize = minGSSize,
    maxGSSize = maxGSSize,
    pvalueCutoff = pvalueCutoff,
    pAdjustMethod = "BH",
    verbose = FALSE,
    seed = TRUE
  )
  
  list(
    deg = deg,
    geneList = geneList,
    gsea = gsea_res
  )
}

names(hallmark_res_list) <- modules
modules <- sort(unique(HGSOC_platinum_nonEpi$CoVarNet_Module_K12))

hallmark_res_list <- lapply(modules, function(m) {
  run_module_gsea(
    seu = HGSOC_platinum_nonEpi,
    module_name = m,
    module_col = "CoVarNet_Module_K12",
    response_col = "platinum_v2",
    group1 = "Sensitive",
    group2 = "Resistant",
    TERM2GENE = hallmark_t2g,
    assay = DefaultAssay(HGSOC_platinum_nonEpi),
    slot = "data"
  )
})

names(hallmark_res_list) <- modules

hallmark_df <- dplyr::bind_rows(lapply(names(hallmark_res_list), function(m) {
  gobj <- hallmark_res_list[[m]]$gsea
  if (is.null(gobj)) return(NULL)
  df <- as.data.frame(gobj)
  if (nrow(df) == 0) return(NULL)
  df$module <- m
  df
}))

write.csv(hallmark_df,
          "Hallmark_GSEA_Sensitive_vs_Resistant_by_module.csv",
          row.names = FALSE)
hallmark_top5 <- hallmark_df %>%
  dplyr::filter(!is.na(pvalue), pvalue < 0.1) %>%
  dplyr::group_by(module) %>%
  dplyr::arrange(pvalue, .by_group = TRUE) %>%
  dplyr::slice_head(n = 5) %>%
  dplyr::ungroup()

library(ggplot2)

hallmark_top5$ID <- factor(hallmark_top5$ID, levels = rev(unique(hallmark_top5$ID)))

ggplot(hallmark_top5, aes(x = module, y = ID, fill = NES)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(p.adjust < 0.001, "***",
                               ifelse(p.adjust < 0.01, "**",
                                      ifelse(p.adjust < 0.05, "*", "")))),
            size = 4) +
  scale_fill_gradient2(low = "#1F77B4", mid = "white", high = "#D52728") +
  scale_y_discrete(position = "right")+
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(x = NULL, y = NULL, fill = "NES",
       title = "Hallmark GSEA: Resistant vs Sensitive within each module")


#######################test in platinum response
#############CM platinum test###################
packages <- c(
  "tidyverse",
  "ggpubr",
  "rstatix",
  "patchwork",
  "scales"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}
lapply(packages, library, character.only = TRUE)


# 2. Convert to long format
df_long <- df %>%
  pivot_longer(
    cols = starts_with("CM"),
    names_to = "Module",
    values_to = "Score"
  ) %>%
  mutate(
    Module = factor(Module, levels = module_levels)
  )


summary_df <- df_long %>%
  group_by(Module, Platinum) %>%
  summarise(
    n = n(),
    mean = mean(Score, na.rm = TRUE),
    sd = sd(Score, na.rm = TRUE),
    sem = sd / sqrt(n),
    median = median(Score, na.rm = TRUE),
    .groups = "drop"
  )

stat_df <- df_long %>%
  group_by(Module) %>%
  do({
    tmp <- .
    tt <- t.test(Score ~ Platinum, data = tmp)
    tibble(
      p = tt$p.value,
      statistic_t = unname(tt$statistic),
      conf_low = tt$conf.int[1],
      conf_high = tt$conf.int[2]
    )
  }) %>%
  ungroup()

wide_summary <- summary_df %>%
  select(Module, Platinum, mean, median) %>%
  pivot_wider(
    names_from = Platinum,
    values_from = c(mean, median)
  ) %>%
  mutate(
    mean_diff = mean_Resistant - mean_Sensitive,
    median_diff = median_Resistant - median_Sensitive,
    log2FC = log2(mean_Resistant / mean_Sensitive)
  )

stat_df <- stat_df %>%
  left_join(wide_summary, by = "Module") %>%
  mutate(
    p_adj = p.adjust(p, method = "BH"),
    p_label = ifelse(
      p < 0.001,
      paste0("P=", formatC(p, format = "e", digits = 2)),
      paste0("P=", sprintf("%.4f", p))
    ),
    fdr_label = ifelse(
      p_adj < 0.001,
      formatC(p_adj, format = "e", digits = 2),
      sprintf("%.4f", p_adj)
    ),
    Module = factor(Module, levels = module_levels)
  ) %>%
  arrange(Module)

write.csv(stat_df, "module_ttest_statistics_by_platinum.csv", row.names = FALSE)

y_pos <- df_long %>%
  group_by(Module) %>%
  summarise(
    y.position = max(Score, na.rm = TRUE) * 1.08,
    .groups = "drop"
  )

stat_plot <- stat_df %>%
  left_join(y_pos, by = "Module") %>%
  mutate(
    group1 = "Sensitive",
    group2 = "Resistant",
    label = p_label
  )

cols_fill <- c(
  "Sensitive"="#1F77B4",
  "Resistant"="#D52728"
)

cols_point <- c(
  "Sensitive"="#1F77B4",
  "Resistant"="#D52728"
)

p_box <- ggplot(df_long, aes(x = Platinum, y = Score, fill = Platinum)) +
  geom_boxplot(
    width = 0.60,
    outlier.shape = NA,
    alpha = 0.92,
    color = "black",
    linewidth = 0.35
  ) +
  geom_jitter(
    aes(color = Platinum),
    width = 0.14,
    size = 1.5,
    alpha = 0.70,
    stroke = 0
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 2.2,
    fill = "white",
    color = "black",
    stroke = 0.45
  ) +
  facet_wrap(~Module, ncol = 4, scales = "free_y") +
  stat_pvalue_manual(
    stat_plot,
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    bracket.size = 0.30,
    size = 3.0
  ) +
  scale_fill_manual(values = cols_fill) +
  scale_color_manual(values = cols_point) +
  labs(
    x = NULL,
    y = "Module score",
    title = "Differential module scores by platinum response"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
    axis.text.x = element_text(size = 10, face = "bold", color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.y = element_text(size = 12, face = "bold"),
    strip.background = element_blank(),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "none",
    panel.spacing = unit(0.9, "lines")
  )

print(p_box)

ggsave(
  filename = "Figure_boxplot_ttest_platinum_modules_Ponly.pdf",
  plot = p_box,
  width = 12,
  height = 9,
  units = "in"
)
bubble_df <- stat_df %>%
  mutate(
    Direction = ifelse(log2FC > 0, "Higher in Resistant", "Higher in Sensitive"),
    neglog10FDR = -log10(p_adj),
    Module = factor(Module, levels = module_levels)
  )

p_bubble <- ggplot(
  bubble_df,
  aes(x = log2FC, y = Module)
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    color = "grey50",
    linewidth = 0.4
  ) +
  geom_point(
    aes(size = neglog10FDR, fill = Direction),
    shape = 21,
    color = "black",
    stroke = 0.35
  ) +
  geom_text(
    aes(label = sprintf("P=%.3g", p)),
    nudge_x = 0.015,
    size = 3.2,
    hjust = 0
  ) +
  scale_y_discrete(limits = rev(module_levels)) +
  scale_fill_manual(
    values = c(
      "Higher in Resistant" = "#D52728",
      "Higher in Sensitive" = "#1F77B4"
    )
  ) +
  scale_size_continuous(range = c(3.5, 10)) +
  labs(
    x = "log2 fold change (Resistant / Sensitive)",
    y = NULL,
    title = "Module alterations associated with platinum response",
    size = expression(-log[10]("FDR"))
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
    axis.text.y = element_text(size = 11, face = "bold", color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10)
  )


print(p_bubble)

ggsave(
  filename = "Figure_bubble_ttest_platinum_modules.pdf",
  plot = p_bubble,
  width = 8,
  height = 6.2,
  units = "in"
)

heat_df <- stat_df %>%
  mutate(
    Module = factor(Module, levels = module_levels)
  ) %>%
  arrange(Module)

p_heat <- ggplot(heat_df, aes(x = "Platinum", y = Module, fill = log2FC)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(
    aes(label = paste0("log2FC=", sprintf("%.3f", log2FC), "\nFDR=", sprintf("%.3g", p_adj))),
    size = 3.1,
    lineheight = 0.95
  ) +
  scale_fill_gradient2(
    low = "#1F77B4",
    mid = "white",
    high = "#D52728",
    midpoint = 0
  ) +
  scale_y_discrete(limits = rev(module_levels)) +
  labs(
    x = NULL,
    y = NULL,
    title = "Summary of module differences by platinum response",
    fill = "log2FC"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(size = 11, face = "bold", color = "black"),
    axis.text.y = element_text(size = 11, face = "bold", color = "black"),
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5)
  )

print(p_heat)

ggsave(
  filename = "Figure_heatmap_ttest_platinum_modules_CM01_to_CM12.pdf",
  plot = p_heat,
  width = 5.5,
  height = 6.5,
  units = "in"
)
write.csv(df_long, "module_scores_long_format.csv", row.names = FALSE)

cat("Analysis completed successfully.\n")
cat("Output files generated:\n")
cat("1. module_ttest_statistics_by_platinum.csv\n")
cat("2. Figure_boxplot_ttest_platinum_modules_Ponly.pdf/png\n")
cat("3. Figure_bubble_ttest_platinum_modules.pdf/png\n")
cat("4. Figure_heatmap_ttest_platinum_modules_CM01_to_CM12.pdf/png\n")
cat("5. module_scores_long_format.csv\n")

##########CM05浸润高低样本中肿瘤细胞的功能情况#############
HGSOC_platinum_tumor_cell<- subset(HGSOC_platinum_tumor_cell,
                              subset = orig.ident != "S002_chemo-naive")
library(Seurat)
library(SeuratObject)
library(tidyverse)
library(harmony)
library(patchwork)
library(dplyr)
BRCA_group<-data.table::fread("CM05_group.csv",header=T)
metadata<-FetchData(HGSOC_platinum_tumor_cell,"orig.ident")
metadata$cellid<-row.names(metadata)
metadata<-left_join(x=metadata,y=BRCA_group,by="orig.ident")
row.names(metadata)<-metadata$cellid
#通过Addmetadata补入
HGSOC_platinum_tumor_cell<-AddMetaData(HGSOC_platinum_tumor_cell,
                                       metadata = metadata)

diff <- FindMarkers(HGSOC_platinum_tumor_cell, ident.1 = "High", ident.2 = "Low",
                    group.by = "CM05_group", logfc.threshold = 0.25,min.pct = 0.25)

diff$gene <- rownames(diff)
diff$group <- ""
diff$group <- ifelse(diff$avg_log2FC>0,"up",'down')
#富集分析,我们这里就以KEGG为例子
group <- data.frame(gene=diff$gene,group=diff$group)#分组情况
#gene转化为ID
Gene_ID <- bitr(diff$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
#构建文件并分析
data  <- merge(Gene_ID,group,by.x='SYMBOL',by.y='gene')
diff_BP <- compareCluster(ENTREZID ~ group,
                          data = data,
                          fun = "enrichGO",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.05,
                          OrgDb = "org.Hs.eg.db",  # 用引号括起来
                          ont = "BP")

diff_KEGG <- compareCluster(ENTREZID~group,
                            data=data,
                            fun = "enrichKEGG",#函数选择什么定义什么分析
                            pAdjustMethod = "BH",
                            pvalueCutoff = 0.05,
                            qvalueCutoff = 0.05,
                            organism= "hsa")#物种
#将gene ID转化为gene symbol
diff_KEGG = setReadable(diff_KEGG,OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
#获取富集分析表格文件
diff_KEGG <- diff_KEGG@compareClusterResult

diff_gsea <- FindMarkers(
  HGSOC_platinum_tumor_cell,
  ident.1 = "High",
  ident.2 = "Low",
  group.by = "CM05_group",
  logfc.threshold = 0,
  min.pct = 0,
  test.use = "wilcox"
)

library(tibble)
gene_rank <- diff_gsea %>%
  rownames_to_column("gene") %>%
  filter(!is.na(gene), gene != "") %>%
  filter(!is.na(avg_log2FC)) %>%
  filter(is.finite(avg_log2FC)) %>%
  distinct(gene, .keep_all = TRUE) %>%
  arrange(desc(avg_log2FC))

gene_list <- gene_rank$avg_log2FC
names(gene_list) <- gene_rank$gene
gene_list <- sort(gene_list, decreasing = TRUE)
library(msigdbr)
library(fgsea)
msig_hallmark <- msigdbr(species = "Homo sapiens", category = "H")
head(msig_hallmark)
hallmark_list <- msig_hallmark %>%
  split(x = .$gene_symbol, f = .$gs_name)

set.seed(123)
fgsea_res <- fgsea(
  pathways = hallmark_list,
  stats = gene_list,
  minSize = 10,
  maxSize = 500,
  nperm = 10000
)
fgsea_res <- fgsea_res %>%
  as.data.frame() %>%
  arrange(padj)
head(fgsea_res)
write.xlsx(fgsea_res,file = "HGSOC_platinum_tumor_cell_CM05_group_hallmark_fgsea.xlsx")








#########CM05浸润高低样本中耐药基因分析结果#############
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(patchwork)
genes_use <- c("ERCC5", "ABCF2", "ATP7A", "PIK3R2")

plot_df$CM05_group <- factor(plot_df$CM05_group, levels = c("High", "Low"))

# publication-like colors
group_cols <- c("High" = "#C44E52", "Low" = "#4C72B0")
plot_long <- plot_df %>%
  dplyr::select(sample, CM05_group, CM05_infiltration, all_of(genes_use)) %>%
  pivot_longer(
    cols = all_of(genes_use),
    names_to = "Gene",
    values_to = "Expression"
  )

plot_long$Gene <- factor(plot_long$Gene, levels = genes_use)

# statistics for group comparison
stat_box <- plot_long %>%
  group_by(Gene) %>%
  summarise(
    p_value = wilcox.test(Expression ~ CM05_group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    label = ifelse(
      p_value < 0.001,
      paste0("italic(P) == ", format(p_value, scientific = TRUE, digits = 2)),
      paste0("italic(P) == ", signif(p_value, 3))
    )
  )

y_pos <- plot_long %>%
  group_by(Gene) %>%
  summarise(
    y = quantile(Expression, 0.98, na.rm = TRUE) * 1.12 +
      max(Expression, na.rm = TRUE) * 0.02,
    .groups = "drop"
  )

stat_box <- left_join(stat_box, y_pos, by = "Gene")
p_box <- ggplot(plot_long, aes(x = CM05_group, y = Expression, fill = CM05_group)) +
  geom_boxplot(
    width = 0.58,
    outlier.shape = NA,
    linewidth = 0.55,
    alpha = 0.95
  ) +
  geom_jitter(
    aes(color = CM05_group),
    width = 0.10,
    size = 2.2,
    alpha = 0.9,
    stroke = 0
  ) +
  facet_wrap(~Gene, scales = "free_y", ncol = 2) +
  geom_text(
    data = stat_box,
    aes(x = 1.5, y = y, label = label),
    inherit.aes = FALSE,
    parse = TRUE,
    size = 4.5
  ) +
  scale_fill_manual(values = group_cols) +
  scale_color_manual(values = group_cols) +
  labs(
    x = NULL,
    y = "Average expression in tumor cells"
  ) +
  theme_bw(base_size = 15) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white", colour = "black", linewidth = 0.7),
    strip.text = element_text(face = "bold", size = 13),
    axis.title.y = element_text(face = "bold"),
    axis.text.x = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 11),
    axis.ticks = element_line(linewidth = 0.5),
    axis.line = element_line(linewidth = 0.5),
    legend.position = "none",
    panel.spacing = unit(1.0, "lines")
  )

p_box

ggsave(
  filename = "Fig_candidate_genes_boxplot.pdf",
  plot = p_box,
  width = 8.5,
  height = 7.2,
  device = cairo_pdf
)

ggsave(
  filename = "Fig_candidate_genes_boxplot.png",
  plot = p_box,
  width = 8.5,
  height = 7.2,
  dpi = 600
)
make_cor_plot <- function(df, gene, xvar = "CM05_infiltration") {
  ct <- cor.test(df[[xvar]], df[[gene]], method = "spearman")
  
  rho_lab <- sprintf("%.3f", unname(ct$estimate))
  p_lab <- if (ct$p.value < 0.001) {
    format(ct$p.value, scientific = TRUE, digits = 2)
  } else {
    signif(ct$p.value, 3)
  }
  
  ggplot(df, aes(x = .data[[xvar]], y = .data[[gene]])) +
    geom_point(
      size = 2.8,
      alpha = 0.9,
      color = "#2F2F2F"
    ) +
    geom_smooth(
      method = "lm",
      se = TRUE,
      linewidth = 0.8,
      color = "#B22222",
      fill = "grey75"
    ) +
    annotate(
      "text",
      x = Inf, y = Inf,
      label = paste0("Spearman rho = ", rho_lab, "\nP = ", p_lab),
      hjust = 1.05, vjust = 1.4,
      size = 4.2
    ) +
    labs(
      x = "CM05 infiltration",
      y = paste0(gene, " expression"),
      title = gene
    ) +
    theme_bw(base_size = 15) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(size = 11),
      axis.ticks = element_line(linewidth = 0.5),
      axis.line = element_line(linewidth = 0.5)
    )
}
p_ercc5  <- make_cor_plot(plot_df, "ERCC5")
p_abcf2  <- make_cor_plot(plot_df, "ABCF2")
p_atp7a  <- make_cor_plot(plot_df, "ATP7A")
p_pik3r2 <- make_cor_plot(plot_df, "PIK3R2")
# combine
p_cor <- (p_ercc5 | p_abcf2) / (p_atp7a | p_pik3r2)
p_cor

ggsave(
  filename = "Fig_candidate_genes_correlation.pdf",
  plot = p_cor,
  width = 10,
  height = 8.4,
  device = cairo_pdf
)

ggsave(
  filename = "Fig_candidate_genes_correlation.png",
  plot = p_cor,
  width = 10,
  height = 8.4,
  dpi = 600
)
write.csv(final_stat4, "Candidate_gene_statistics_ERCC5_ABCF2_ATP7A_PIK3R2.csv", row.names = FALSE)
##Focused hallmark analysis for platinum-related pathways#######
packages <- c(
  "readxl", "openxlsx",
  "dplyr", "tidyr", "stringr", "purrr", "forcats",
  "ggplot2", "ComplexHeatmap", "circlize", "RColorBrewer",
  "patchwork", "ggrepel", "metap"
)

installed <- rownames(installed.packages())
for (p in packages) {
  if (!p %in% installed) install.packages(p, dependencies = TRUE)
}
invisible(lapply(packages, library, character.only = TRUE))

input_file <- "HGSOC_platinum_tumor_cell_hallmark_B05_group.xlsx"

group_col <- "B05_plasma_IGHG1_group"
group_levels <- c("Low", "High")
sample_col <- "orig.ident"
cor_var <- "B05_plasma_IGHG1_infiltration"

target_pathways <- c(
  "APOPTOSIS",
  "DNA-REPAIR",
  "HYPOXIA",
  "EPITHELIAL-MESENCHYMAL-TRANSITION",
  "TGF-BETA-SIGNALING",
  "PI3K-AKT-MTOR-SIGNALING",
  "TNFA-SIGNALING-VIA-NFKB",
  "IL6-JAK-STAT3-SIGNALING",
  "INTERFERON-ALPHA-RESPONSE",
  "INTERFERON-GAMMA-RESPONSE",
  "GLYCOLYSIS",
  "OXIDATIVE-PHOSPHORYLATION",
  "WNT-BETA-CATENIN-SIGNALING",
  "REACTIVE-OXYGEN-SPECIES-PATHWAY"
  
)

outdir <- "Focused_Platinum_Pathway_Analysis_B05"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
figdir <- file.path(outdir, "figures")
tabdir <- file.path(outdir, "tables")
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)
dir.create(tabdir, showWarnings = FALSE, recursive = TRUE)

dat <- readxl::read_excel(input_file) %>% as.data.frame()

dat[[group_col]] <- as.character(dat[[group_col]])
dat[[sample_col]] <- as.character(dat[[sample_col]])

dat <- dat %>%
  filter(.data[[group_col]] %in% group_levels) %>%
  mutate(
    !!group_col := factor(.data[[group_col]], levels = group_levels)
  )

all_score_cols <- colnames(dat)[
  stringr::str_detect(colnames(dat), "^(AUCell|UCell|singscore|ssgsea|JASMINE)_HALLMARK-")
]

score_info <- data.frame(feature = all_score_cols) %>%
  mutate(
    method = stringr::str_extract(feature, "^[^_]+"),
    pathway = stringr::str_remove(feature, "^[^_]+_HALLMARK-")
  )

target_score_cols <- score_info %>%
  filter(pathway %in% target_pathways) %>%
  pull(feature)

if (length(target_score_cols) == 0) {
  stop("No target pathway score columns detected.")
}

message("Detected ", length(target_score_cols), " target pathway score columns.")

write.csv(score_info, file.path(tabdir, "00_detected_score_columns.csv"), row.names = FALSE)


long_df <- dat %>%
  dplyr::select(all_of(c(group_col, sample_col, cor_var, target_score_cols))) %>%
  tidyr::pivot_longer(
    cols = all_of(target_score_cols),
    names_to = "feature",
    values_to = "score"
  ) %>%
  mutate(
    method = stringr::str_extract(feature, "^[^_]+"),
    pathway = stringr::str_remove(feature, "^[^_]+_HALLMARK-"),
    method = factor(method, levels = c("AUCell", "UCell", "singscore", "ssgsea", "JASMINE")),
    pathway = factor(pathway, levels = target_pathways)
  ) %>%
  filter(!is.na(score))

write.csv(long_df, file.path(tabdir, "01_long_target_pathway_scores.csv"), row.names = FALSE)


sample_level_df <- long_df %>%
  group_by(.data[[sample_col]], .data[[group_col]], method, pathway) %>%
  summarise(
    score_median = median(score, na.rm = TRUE),
    score_mean = mean(score, na.rm = TRUE),
    cor_value = median(.data[[cor_var]], na.rm = TRUE),
    n_cells = dplyr::n(),
    .groups = "drop"
  )

write.csv(sample_level_df, file.path(tabdir, "02_sample_level_target_scores.csv"), row.names = FALSE)

safe_wilcox <- function(df, value_col, group_col, group_levels) {
  g1 <- group_levels[1]
  g2 <- group_levels[2]
  
  x1 <- df %>% filter(.data[[group_col]] == g1) %>% pull(.data[[value_col]])
  x2 <- df %>% filter(.data[[group_col]] == g2) %>% pull(.data[[value_col]])
  
  if (length(x1) == 0 || length(x2) == 0) {
    return(data.frame(
      p_value = NA_real_,
      group1_median = NA_real_,
      group2_median = NA_real_,
      effect_size = NA_real_,
      direction = NA_character_
    ))
  }
  
  pval <- tryCatch(
    wilcox.test(x2, x1, exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
  
  med1 <- median(x1, na.rm = TRUE)
  med2 <- median(x2, na.rm = TRUE)
  eff <- med2 - med1
  
  dir <- ifelse(eff > 0,
                paste0("Higher in ", g2),
                paste0("Higher in ", g1))
  
  data.frame(
    p_value = pval,
    group1_median = med1,
    group2_median = med2,
    effect_size = eff,
    direction = dir
  )
}

stat_res <- sample_level_df %>%
  group_by(method, pathway) %>%
  group_modify(~ safe_wilcox(.x, "score_median", group_col, group_levels)) %>%
  ungroup() %>%
  group_by(method) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    sig = ifelse(!is.na(p_adj) & p_adj < 0.05, "FDR<0.05", "NS")
  ) %>%
  ungroup()

write.csv(stat_res, file.path(tabdir, "03_target_pathway_group_comparison.csv"), row.names = FALSE)


consensus_res <- stat_res %>%
  group_by(pathway) %>%
  summarise(
    n_methods_tested = sum(!is.na(p_value)),
    n_sig = sum(p_adj < 0.05, na.rm = TRUE),
    n_up_group2 = sum(effect_size > 0, na.rm = TRUE),
    n_up_group1 = sum(effect_size < 0, na.rm = TRUE),
    dominant_direction = case_when(
      n_up_group2 > n_up_group1 ~ paste0("Higher in ", group_levels[2]),
      n_up_group1 > n_up_group2 ~ paste0("Higher in ", group_levels[1]),
      TRUE ~ "Mixed"
    ),
    n_same_direction = pmax(n_up_group2, n_up_group1),
    mean_effect = mean(effect_size, na.rm = TRUE),
    sd_effect = sd(effect_size, na.rm = TRUE),
    min_p = min(p_value, na.rm = TRUE),
    combined_p = tryCatch(metap::sumlog(p_value)$p, error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(
    combined_fdr = p.adjust(combined_p, method = "BH"),
    consensus_level = case_when(
      n_same_direction >= 4 & n_sig >= 3 & combined_fdr < 0.05 ~ "Strong",
      n_same_direction >= 3 & n_sig >= 2 & combined_fdr < 0.05 ~ "Moderate",
      TRUE ~ "Weak"
    )
  ) %>%
  arrange(combined_fdr, desc(abs(mean_effect)))

write.csv(consensus_res, file.path(tabdir, "04_target_pathway_consensus_results.csv"), row.names = FALSE)


cor_res <- sample_level_df %>%
  group_by(method, pathway) %>%
  summarise(
    n = sum(!is.na(score_median) & !is.na(cor_value)),
    rho = tryCatch(cor(score_median, cor_value, method = "spearman", use = "complete.obs"), error = function(e) NA_real_),
    p_value = tryCatch(cor.test(score_median, cor_value, method = "spearman")$p.value, error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  group_by(method) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH")
  ) %>%
  ungroup()

write.csv(cor_res, file.path(tabdir, "05_target_pathway_correlation_results.csv"), row.names = FALSE)


heat_df <- stat_res %>%
  dplyr::select(method, pathway, effect_size, p_adj)

heat_mat <- heat_df %>%
  dplyr::select(method, pathway, effect_size) %>%
  tidyr::pivot_wider(names_from = method, values_from = effect_size) %>%
  as.data.frame()

rownames(heat_mat) <- heat_mat$pathway
heat_mat$pathway <- NULL
heat_mat <- as.matrix(heat_mat)

sig_df <- heat_df %>%
  mutate(sig_label = ifelse(!is.na(p_adj) & p_adj < 0.05, "*", "")) %>%
  dplyr::select(method, pathway, sig_label)

sig_mat <- sig_df %>%
  tidyr::pivot_wider(names_from = method, values_from = sig_label) %>%
  as.data.frame()

rownames(sig_mat) <- sig_mat$pathway
sig_mat$pathway <- NULL
sig_mat <- as.matrix(sig_mat)

pathway_order <- consensus_res %>%
  arrange(combined_fdr, desc(abs(mean_effect))) %>%
  pull(pathway)

heat_mat <- heat_mat[pathway_order, , drop = FALSE]
sig_mat <- sig_mat[pathway_order, , drop = FALSE]

pdf(file.path(figdir, "Figure1_TargetPathway_EffectHeatmap.pdf"), width = 7, height = 6)

col_fun <- circlize::colorRamp2(
  c(min(heat_mat, na.rm = TRUE), 0, max(heat_mat, na.rm = TRUE)),
  c("#2C7BB6", "white", "#D7191C")
)

ht <- ComplexHeatmap::Heatmap(
  heat_mat,
  name = "Effect size\n(Group2 - Group1)",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  rect_gp = grid::gpar(col = "grey90", lwd = 0.5),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid::grid.text(sig_mat[i, j], x, y, gp = grid::gpar(fontsize = 10))
  }
)

draw(ht)
dev.off()

bubble_df <- consensus_res %>%
  mutate(pathway = forcats::fct_reorder(pathway, mean_effect))

p_bubble <- ggplot(bubble_df, aes(
  x = mean_effect,
  y = pathway,
  size = n_sig,
  color = -log10(combined_fdr)
)) +
  geom_point(alpha = 0.9) +
  scale_size_continuous(range = c(3, 10)) +
  scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(11, "RdYlBu"))) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major.y = element_line(color = "grey92"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = paste0("Mean effect size (", group_levels[2], " - ", group_levels[1], ")"),
    y = NULL,
    size = "Significant methods",
    color = "-log10 combined FDR",
    title = "Consensus results for target platinum-related pathways"
  )

ggsave(file.path(figdir, "Figure2_TargetPathway_BubblePlot.pdf"),
       p_bubble, width = 8, height = 5.5)

plot_box_df <- sample_level_df %>%
  mutate(pathway = factor(pathway, levels = target_pathways))

p_box <- ggplot(plot_box_df, aes(
  x = .data[[group_col]],
  y = score_median,
  fill = .data[[group_col]]
)) +
  geom_boxplot(width = 0.7, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.7) +
  facet_grid(pathway ~ method, scales = "free_y") +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey95", color = "grey80"),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "none"
  ) +
  labs(
    x = NULL,
    y = "Sample-level median pathway score",
    title = "Target pathway activities across methods"
  )

ggsave(file.path(figdir, "Figure3_TargetPathway_Boxplots.pdf"),
       p_box, width = 12, height = 12)

cor_heat_df <- cor_res %>%
  dplyr::select(method, pathway, rho)

cor_heat_mat <- cor_heat_df %>%
  tidyr::pivot_wider(names_from = method, values_from = rho) %>%
  as.data.frame()

rownames(cor_heat_mat) <- cor_heat_mat$pathway
cor_heat_mat$pathway <- NULL
cor_heat_mat <- as.matrix(cor_heat_mat)

cor_heat_mat <- cor_heat_mat[target_pathways[target_pathways %in% rownames(cor_heat_mat)], , drop = FALSE]

pdf(file.path(figdir, "Figure4_TargetPathway_CorrelationHeatmap.pdf"), width = 7, height = 6)

col_fun2 <- circlize::colorRamp2(c(-1, 0, 1), c("#2C7BB6", "white", "#D7191C"))

ht2 <- ComplexHeatmap::Heatmap(
  cor_heat_mat,
  name = "Spearman rho",
  col = col_fun2,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  rect_gp = grid::gpar(col = "grey90", lwd = 0.5)
)

draw(ht2)
dev.off()

scatter_df <- sample_level_df %>%
  mutate(pathway = factor(pathway, levels = target_pathways))

p_scatter <- ggplot(scatter_df, aes(x = cor_value, y = score_median, color = .data[[group_col]])) +
  geom_point(size = 1.8, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  facet_grid(pathway ~ method, scales = "free_y") +
  theme_bw(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey95", color = "grey80"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = cor_var,
    y = "Sample-level median pathway score",
    title = paste0("Correlation of target pathways with ", cor_var)
  )

ggsave(file.path(figdir, "Figure5_TargetPathway_Scatterplots.pdf"),
       p_scatter, width = 12, height = 12)
wb <- createWorkbook()

addWorksheet(wb, "group_comparison")
writeData(wb, "group_comparison", stat_res)

addWorksheet(wb, "consensus_results")
writeData(wb, "consensus_results", consensus_res)

addWorksheet(wb, "correlation_results")
writeData(wb, "correlation_results", cor_res)

addWorksheet(wb, "sample_level_scores")
writeData(wb, "sample_level_scores", sample_level_df)

saveWorkbook(wb, file.path(outdir, "Focused_Target_Pathway_Summary.xlsx"), overwrite = TRUE)

message("Focused target pathway analysis finished.")
########特征性通路比较，基于CM05_group##########
rm(list = ls())

packages <- c(
  "data.table", "dplyr", "tidyr", "ggplot2", "ggpubr",
  "purrr", "stringr", "forcats", "patchwork", "rstatix",
  "ComplexHeatmap", "circlize", "tibble"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(purrr)
library(stringr)
library(forcats)
library(patchwork)
library(rstatix)
library(ComplexHeatmap)
library(circlize)
library(tibble)

input_file <- "platinum_resistant_Ucell_AUcell_ssgsea_B05_group.txt"
df <- fread(input_file, data.table = FALSE)

au_cols <- grep("^AUCell_HALLMARK", colnames(df), value = TRUE)
uc_cols <- grep("^UCell_HALLMARK",  colnames(df), value = TRUE)
si_cols <- grep("^singscore_HALLMARK",colnames(df), value = TRUE)
ss_cols <- grep("^ssgsea_HALLMARK",  colnames(df), value = TRUE)

## 通路名清洗函数
clean_pathway_name <- function(x) {
  x %>%
    gsub("^AUCell_", "", .) %>%
    gsub("^UCell_", "", .) %>%
    gsub("^singscore_", "", .) %>%
    gsub("^ssgsea_", "", .) %>%
    gsub("^HALLMARK[-_]", "", .) %>%
    gsub("-", " ", .) %>%
    gsub("_", " ", .) %>%
    str_to_title()
}

df_long_au <- df %>%
  dplyr::select(orig.ident, CM05_group, CM05_infiltration, all_of(au_cols)) %>%
  pivot_longer(
    cols = all_of(au_cols),
    names_to = "Pathway_raw",
    values_to = "Score"
  ) %>%
  mutate(
    Method = "AUCell",
    Pathway = clean_pathway_name(Pathway_raw)
  )

df_long_uc <- df %>%
  dplyr::select(orig.ident, CM05_group, CM05_infiltration, all_of(uc_cols)) %>%
  pivot_longer(
    cols = all_of(uc_cols),
    names_to = "Pathway_raw",
    values_to = "Score"
  ) %>%
  mutate(
    Method = "UCell",
    Pathway = clean_pathway_name(Pathway_raw)
  )

df_long_si <- df %>%
  dplyr::select(orig.ident, CM05_group, CM05_infiltration, all_of(uc_cols)) %>%
  pivot_longer(
    cols = all_of(uc_cols),
    names_to = "Pathway_raw",
    values_to = "Score"
  ) %>%
  mutate(
    Method = "singscore",
    Pathway = clean_pathway_name(Pathway_raw)
  )


df_long_s <- df %>%
  dplyr::select(orig.ident, CM05_group, CM05_infiltration, all_of(uc_cols)) %>%
  pivot_longer(
    cols = all_of(uc_cols),
    names_to = "Pathway_raw",
    values_to = "Score"
  ) %>%
  mutate(
    Method = "ssgsea",
    Pathway = clean_pathway_name(Pathway_raw)
  )

df_long <- bind_rows(df_long_au, df_long_uc) %>%
  mutate(
    CM05_group = factor(CM05_group, levels = c("Low", "High")),
    Method = factor(Method, levels = c("AUCell", "UCell")),
    CM05_infiltration = as.numeric(CM05_infiltration),
    orig.ident = as.character(orig.ident)
  ) %>%
  filter(
    !is.na(orig.ident),
    !is.na(CM05_group),
    !is.na(CM05_infiltration),
    !is.na(Score)
  )

df_sample <- df_long %>%
  group_by(orig.ident, CM05_group, CM05_infiltration, Method, Pathway) %>%
  summarise(
    Score_median = median(Score, na.rm = TRUE),
    Score_mean   = mean(Score, na.rm = TRUE),
    n_cells      = n(),
    .groups = "drop"
  )

stat_group <- df_sample %>%
  group_by(Method, Pathway) %>%
  wilcox_test(Score_median ~ CM05_group) %>%
  ungroup() %>%
  mutate(p.adj = p.adjust(p, method = "BH")) %>%
  dplyr::select(Method, Pathway, p, p.adj)

group_summary <- df_sample %>%
  group_by(Method, Pathway, CM05_group) %>%
  summarise(
    median_score = median(Score_median, na.rm = TRUE),
    mean_score   = mean(Score_median, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = CM05_group,
    values_from = c(median_score, mean_score)
  ) %>%
  mutate(
    Diff_High_minus_Low = median_score_High - median_score_Low,
    Direction = ifelse(Diff_High_minus_Low > 0, "Higher in High", "Higher in Low")
  )

stat_group_final <- stat_group %>%
  left_join(group_summary, by = c("Method", "Pathway")) %>%
  arrange(Method, p.adj, p)

write.csv(stat_group_final,
          "CM05_group_pathway_difference_AUCell_UCell_sample_level.csv",
          row.names = FALSE)

print(stat_group_final)

cor_result <- df_sample %>%
  group_by(Method, Pathway) %>%
  summarise(
    cor_test = list(cor.test(CM05_infiltration, Score_median, method = "spearman", exact = FALSE)),
    .groups = "drop"
  ) %>%
  mutate(
    rho = map_dbl(cor_test, ~ unname(.x$estimate)),
    p = map_dbl(cor_test, ~ .x$p.value),
    p.adj = p.adjust(p, method = "BH")
  ) %>%
  dplyr::select(Method, Pathway, rho, p, p.adj) %>%
  arrange(Method, p.adj, p)

write.csv(cor_result,
          "CM05_infiltration_pathway_correlation_AUCell_UCell_sample_level.csv",
          row.names = FALSE)

print(cor_result)

theme_pub <- function(base_size = 13, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "black", colour = "black", linewidth = 0.4),
      strip.text = element_text(colour = "white", face = "bold"),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(face = "bold", colour = "black"),
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5, colour = "grey30"),
      legend.title = element_text(face = "bold"),
      axis.line = element_line(colour = "black", linewidth = 0.4),
      plot.margin = margin(8, 10, 8, 10)
    )
}

group_cols <- c("Low" = "#3C5488FF", "High" = "#B22222")
method_cols <- c("AUCell" = "#4DBBD5FF", "UCell" = "#E64B35FF")

p_group <- ggplot(df_sample, aes(x = CM05_group, y = Score_median, fill = CM05_group)) +
  geom_boxplot(
    width = 0.55, outlier.shape = NA, alpha = 0.9,
    linewidth = 0.4, colour = "black"
  ) +
  geom_jitter(
    aes(color = CM05_group),
    width = 0.10, size = 2.3, alpha = 0.85
  ) +
  stat_summary(
    fun = median,
    geom = "point",
    shape = 23, size = 2.6, fill = "white", colour = "black"
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 3.2
  ) +
  facet_grid(Method ~ Pathway, scales = "free_y") +
  scale_fill_manual(values = group_cols) +
  scale_color_manual(values = group_cols) +
  labs(
    title = "Differential pathway activity between CM05 groups",
    x = NULL,
    y = "Sample-level median pathway score"
  ) +
  theme_pub(base_size = 12) +
  theme(
    legend.position = "none",
    strip.text.x = element_text(size = 10, face = "bold"),
    strip.text.y = element_text(size = 11, face = "bold")
  )

ggsave("Figure1_CM05_group_pathway_difference_AUCell_UCell.pdf",
       p_group, width = 15.5, height = 6.8, dpi = 600, useDingbats = FALSE)
ggsave("Figure1_CM05_group_pathway_difference_AUCell_UCell.png",
       p_group, width = 15.5, height = 6.8, dpi = 600)

p_group

p_cor <- ggplot(df_sample, aes(x = CM05_infiltration, y = Score_median)) +
  geom_point(
    aes(fill = Method),
    shape = 21, colour = "black", stroke = 0.35,
    size = 2.8, alpha = 0.9
  ) +
  geom_smooth(
    method = "lm", se = TRUE,
    colour = "black", fill = "grey80", linewidth = 0.8
  ) +
  stat_cor(
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 3.1
  ) +
  facet_grid(Method ~ Pathway, scales = "free_y") +
  scale_fill_manual(values = method_cols) +
  labs(
    title = "Correlation between CM05 infiltration and pathway activity",
    x = "CM05 infiltration",
    y = "Sample-level median pathway score"
  ) +
  theme_pub(base_size = 12) +
  theme(
    legend.position = "none",
    strip.text.x = element_text(size = 10, face = "bold"),
    strip.text.y = element_text(size = 11, face = "bold")
  )

ggsave("Figure2_CM05_infiltration_pathway_correlation_AUCell_UCell.pdf",
       p_cor, width = 15.5, height = 6.8, dpi = 600, useDingbats = FALSE)
ggsave("Figure2_CM05_infiltration_pathway_correlation_AUCell_UCell.png",
       p_cor, width = 15.5, height = 6.8, dpi = 600)

p_cor

heat_diff <- stat_group_final %>%
  dplyr::select(Method, Pathway, Diff_High_minus_Low) %>%
  pivot_wider(names_from = Method, values_from = Diff_High_minus_Low) %>%
  column_to_rownames("Pathway") %>%
  as.matrix()

heat_cor <- cor_result %>%
  dplyr::select(Method, Pathway, rho) %>%
  pivot_wider(names_from = Method, values_from = rho) %>%
  column_to_rownames("Pathway") %>%
  as.matrix()

col_fun_diff <- colorRamp2(
  c(min(heat_diff, na.rm = TRUE), 0, max(heat_diff, na.rm = TRUE)),
  c("#3C5488FF", "white", "#B22222")
)

col_fun_cor <- colorRamp2(
  c(-1, 0, 1),
  c("#3C5488FF", "white", "#B22222")
)

ht1 <- Heatmap(
  heat_diff,
  name = "High-Low",
  col = col_fun_diff,
  rect_gp = gpar(col = "white", lwd = 1),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 10, fontface = "bold"),
  column_names_gp = gpar(fontsize = 10, fontface = "bold")
)

ht2 <- Heatmap(
  heat_cor,
  name = "rho",
  col = col_fun_cor,
  rect_gp = gpar(col = "white", lwd = 1),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 10, fontface = "bold"),
  column_names_gp = gpar(fontsize = 10, fontface = "bold")
)

pdf("Figure3_CM05_summary_heatmap_AUCell_UCell.pdf",
    width = 6.8, height = 5.2, useDingbats = FALSE)
draw(ht1 + ht2, heatmap_legend_side = "right")
dev.off()
final_summary <- stat_group_final %>%
  left_join(cor_result, by = c("Method", "Pathway")) %>%
  arrange(Pathway, Method)

write.csv(final_summary,
          "CM05_AUCell_UCell_integrated_summary.csv",
          row.names = FALSE)

print(final_summary)

#############liana比较##################
library(readxl)
library(dplyr)
library(tidyr)
library(forcats)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(tibble)
library(scales)
file_path <- "HGSOC_platinum_tumor_sensitive_resistant_liana.xlsx"
df <- read_excel(file_path)

df <- df %>%
  mutate(
    source = as.character(source),
    target = as.character(target),
    ligand.complex = as.character(`ligand.complex`),
    receptor.complex = as.character(`receptor.complex`),
    group = factor(group, levels = c("Sensitive", "Resistant")),
    aggregate_rank = as.numeric(aggregate_rank)
  )

df_tumor_target <- df %>%
  filter(
    grepl("^CM\\d+$", source),
    target %in% c("Tumor Epi cells", "Malignant_cell"),
    !is.na(aggregate_rank)
  ) %>%
  mutate(
    lr_pair = paste0(ligand.complex, "–", receptor.complex),
    consensus_score = -log10(aggregate_rank + 1e-12)
  )
table(df_tumor_target$group, df_tumor_target$source)
head(df_tumor_target)

module_sum <- df_tumor_target %>%
  group_by(group, source) %>%
  summarise(
    n_lr = n(),
    sum_score = sum(consensus_score, na.rm = TRUE),
    mean_score = mean(consensus_score, na.rm = TRUE),
    median_score = median(consensus_score, na.rm = TRUE),
    .groups = "drop"
  )

module_diff <- module_sum %>%
  select(group, source, n_lr, sum_score, mean_score) %>%
  pivot_wider(
    names_from = group,
    values_from = c(n_lr, sum_score, mean_score),
    values_fill = 0
  ) %>%
  mutate(
    delta_sum = sum_score_Sensitive - sum_score_Resistant,
    delta_mean = mean_score_Sensitive - mean_score_Resistant,
    log2FC_sum = log2((sum_score_Sensitive + 1e-6) / (sum_score_Resistant + 1e-6)),
    log2FC_mean = log2((mean_score_Sensitive + 1e-6) / (mean_score_Resistant + 1e-6))
  ) %>%
  arrange(desc(abs(delta_sum)))

module_diff







################CM05 spatial test##########
library(tidyverse)
library(rstatix)
library(ggpubr)
library(patchwork)
library(readr)
library(forcats)
df <- read.delim("CM_tumor_test.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Group order: Sensitive first, Resistant second
df$group <- factor(df$group, levels = c("Sensitive", "Resistant"))
df$sample_id <- factor(df$sample_id, levels = unique(df$sample_id))

group_cols <- c(
  "Sensitive" = "#1F77B4",
  "Resistant" = "#D52728"
)

df_long <- df %>%
  pivot_longer(
    cols = starts_with("rho_CM"),
    names_to = "metric",
    values_to = "rho"
  ) %>%
  mutate(
    module = metric %>%
      str_remove("^rho_") %>%
      str_remove("_Epithelial$")
  ) %>%
  mutate(
    module = factor(
      module,
      levels = paste0("CM", sprintf("%02d", 1:12))
    )
  )

stat_df <- df_long %>%
  group_by(module) %>%
  wilcox_test(rho ~ group, detailed = TRUE) %>%
  ungroup() %>%
  mutate(
    p.adj = p.adjust(p, method = "BH")
  )

summary_df <- df_long %>%
  group_by(module, group) %>%
  summarise(
    mean_rho = mean(rho, na.rm = TRUE),
    median_rho = median(rho, na.rm = TRUE),
    sd_rho = sd(rho, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = group,
    values_from = c(mean_rho, median_rho, sd_rho)
  ) %>%
  mutate(
    mean_diff_Sensitive_minus_Resistant =
      mean_rho_Sensitive - mean_rho_Resistant,
    median_diff_Sensitive_minus_Resistant =
      median_rho_Sensitive - median_rho_Resistant,
    direction = case_when(
      mean_diff_Sensitive_minus_Resistant > 0 ~ "Higher in Sensitive",
      mean_diff_Sensitive_minus_Resistant < 0 ~ "Higher in Resistant",
      TRUE ~ "No difference"
    )
  )

stat_final <- stat_df %>%
  left_join(summary_df, by = "module") %>%
  arrange(p, desc(abs(mean_diff_Sensitive_minus_Resistant)))

write.csv(stat_final, "CM_tumor_coupling_statistics.csv", row.names = FALSE)

print(stat_final)

theme_pub <- function(base_size = 13){
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(size = base_size + 1, colour = "black"),
      axis.text = element_text(size = base_size, colour = "black"),
      plot.title = element_text(size = base_size + 2, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = base_size, hjust = 0.5),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size + 1, face = "bold"),
      legend.position = "none",
      axis.line = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks = element_line(linewidth = 0.8, colour = "black"),
      axis.ticks.length = unit(0.16, "cm"),
      plot.margin = margin(8, 10, 8, 10)
    )
}

label_df <- df_long %>%
  group_by(module) %>%
  summarise(
    y.position = max(rho, na.rm = TRUE) + 0.12 * (max(rho, na.rm = TRUE) - min(rho, na.rm = TRUE) + 1e-6),
    .groups = "drop"
  ) %>%
  left_join(
    stat_final %>% select(module, p, p.adj),
    by = "module"
  ) %>%
  mutate(
    p.label = ifelse(
      p < 0.001,
      paste0("P = ", format(p, scientific = TRUE, digits = 2)),
      paste0("P = ", sprintf("%.3f", p))
    ),
    group1 = "Sensitive",
    group2 = "Resistant"
  )

p_box <- ggplot(df_long, aes(x = group, y = rho, fill = group, colour = group)) +
  geom_boxplot(
    width = 0.48,
    outlier.shape = NA,
    linewidth = 0.8,
    alpha = 0.18
  ) +
  geom_jitter(
    width = 0.08,
    size = 2.8,
    alpha = 0.95,
    shape = 21,
    stroke = 0.45
  ) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.48,
    linewidth = 0.55,
    colour = "black"
  ) +
  stat_pvalue_manual(
    label_df,
    label = "p.label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    bracket.size = 0.5,
    size = 3.5
  ) +
  facet_wrap(~module, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = group_cols) +
  scale_colour_manual(values = group_cols) +
  labs(
    x = NULL,
    y = "Spatial coupling with Epithelial (Spearman rho)",
    title = "Module-specific tumor coupling across platinum-sensitive and platinum-resistant samples"
  ) +
  theme_pub(base_size = 12)

p_box

ggsave("Figure_CM_tumor_coupling_faceted_boxplot_Pvalue.pdf", p_box, width = 12, height = 9, device = cairo_pdf)
ggsave("Figure_CM_tumor_coupling_faceted_boxplot_Pvalue.png", p_box, width = 12, height = 9, dpi = 600)

heat_df <- stat_final %>%
  mutate(
    module = fct_reorder(module, mean_diff_Sensitive_minus_Resistant),
    neglog10P = -log10(p + 1e-300)
  )

p_dot <- ggplot(
  heat_df,
  aes(
    x = mean_diff_Sensitive_minus_Resistant,
    y = module,
    size = neglog10P,
    fill = direction
  )
) +
  geom_point(shape = 21, colour = "black", stroke = 0.35) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.6, colour = "grey40") +
  scale_fill_manual(
    values = c(
      "Higher in Sensitive" = "#1F77B4",
      "Higher in Resistant" = "#D52728",
      "No difference" = "grey80"
    )
  ) +
  labs(
    x = "Mean rho difference (Sensitive - Resistant)",
    y = NULL,
    size = expression(-log[10](P)),
    title = "Global view of module–tumor coupling differences"
  ) +
  theme_pub(base_size = 13) +
  theme(legend.position = "right")

p_dot

ggsave("Figure_CM_tumor_coupling_summary_dotplot_Pvalue.pdf", p_dot, width = 8.2, height = 5.6, device = cairo_pdf)
ggsave("Figure_CM_tumor_coupling_summary_dotplot_Pvalue.png", p_dot, width = 8.2, height = 5.6, dpi = 600)

top_modules <- stat_final %>%
  slice_min(order_by = p, n = 4) %>%
  pull(module) %>%
  as.character()

df_top <- df_long %>%
  filter(module %in% top_modules) %>%
  mutate(module = factor(module, levels = top_modules))

label_top <- label_df %>%
  filter(module %in% top_modules) %>%
  mutate(module = factor(module, levels = top_modules))

p_top <- ggplot(df_top, aes(x = group, y = rho, fill = group, colour = group)) +
  geom_boxplot(
    width = 0.48,
    outlier.shape = NA,
    linewidth = 0.8,
    alpha = 0.18
  ) +
  geom_jitter(
    width = 0.08,
    size = 3.1,
    alpha = 0.95,
    shape = 21,
    stroke = 0.45
  ) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.48,
    linewidth = 0.55,
    colour = "black"
  ) +
  stat_pvalue_manual(
    label_top,
    label = "p.label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    bracket.size = 0.5,
    size = 3.8
  ) +
  facet_wrap(~module, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = group_cols) +
  scale_colour_manual(values = group_cols) +
  labs(
    x = NULL,
    y = "Spatial coupling with Epithelial (rho)",
    title = "Top-ranked module–tumor coupling differences"
  ) +
  theme_pub(base_size = 13)

p_top

ggsave("Figure_top_CM_tumor_coupling_Pvalue.pdf", p_top, width = 12, height = 4.5, device = cairo_pdf)
ggsave("Figure_top_CM_tumor_coupling_Pvalue.png", p_top, width = 12, height = 4.5, dpi = 600)

write.csv(df_long, "CM_tumor_coupling_long_format.csv", row.names = FALSE)



################Plasma cell enrichment between PR and PS#################
library(Seurat)
library(SeuratObject)
library(tidyverse)
library(harmony)
library(patchwork)
library(dplyr)
library(dplyr)
library(tibble)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(ggplot2)
library(patchwork)
HGSOC_platinum_tumor_cell_B05_plasma<- subset(HGSOC_platinum_tumor_cell_B05_plasma,
                                            celltype_v3=="Tumor Epi cells")

diff <- FindMarkers(HGSOC_platinum_tumor_cell_B05_plasma, 
                    ident.1 = "High",
                    ident.2 = "Low",
                    group.by = "B05_plasma_IGHG1_group", 
                    logfc.threshold = 0.25,min.pct = 0.25)

diff$gene <- rownames(diff)
diff$group <- ""
diff$group <- ifelse(diff$avg_log2FC>0,"up",'down')

#富集分析,我们这里就以KEGG为例子
group <- data.frame(gene=diff$gene,group=diff$group)#分组情况
#gene转化为ID
Gene_ID <- bitr(diff$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
#构建文件并分析
data  <- merge(Gene_ID,group,by.x='SYMBOL',by.y='gene')
diff_BP <- compareCluster(ENTREZID ~ group,
                          data = data,
                          fun = "enrichGO",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.05,
                          OrgDb = "org.Hs.eg.db",  # 用引号括起来
                          ont = "BP")

data_KEGG <- compareCluster(ENTREZID~group,
                            data=data,
                            fun = "enrichKEGG",#函数选择什么定义什么分析
                            pAdjustMethod = "BH",
                            pvalueCutoff = 0.05,
                            qvalueCutoff = 0.05,
                            organism= "hsa")#物种
#将gene ID转化为gene symbol
data_KEGG= setReadable(data_KEGG,OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
#获取富集分析表格文件
data_KEGG<- data_KEGG@compareClusterResult
###fgsea
library(Seurat)
library(dplyr)
library(tibble)
library(fgsea)
library(msigdbr)
library(ggplot2)
all.markers<- FindMarkers(HGSOC_platinum_tumor_cell_B05_plasma, 
                          ident.1 = "High",
                          ident.2 = "Low",
                          group.by = "B05_plasma_IGHG1_group", 
                          logfc.threshold = 0,min.pct = 0)
res <- all.markers %>%
  tibble::rownames_to_column("gene") %>%
  dplyr::select(gene, avg_log2FC, p_val, p_val_adj) %>%
  dplyr::filter(!is.na(avg_log2FC))
gene_list <- res$avg_log2FC
names(gene_list) <- res$gene
gene_list <- gene_list[is.finite(gene_list)]
gene_list <- tapply(gene_list, names(gene_list), mean)
gene_list <- sort(gene_list, decreasing = TRUE)

msig_hallmark <- msigdbr(species = "Homo sapiens", category = "H")

hallmark_list <- msig_hallmark %>%
  dplyr::select(gs_name, gene_symbol) %>%
  split(x = .$gene_symbol, f = .$gs_name)
# 4. fgsea
fgsea_res <- fgsea(
  pathways = hallmark_list,
  stats    = gene_list,
  minSize  = 10,
  maxSize  = 500
)
# 5. 整理结果
fgsea_res_df <- fgsea_res %>%
  as.data.frame() %>%
  arrange(padj)



