setwd(" ")
rm(list=ls())
library(Seurat)
library(dplyr)
library(DoubletFinder)
library(ggplot2)
library(cowplot)
library(stringr)
library(patchwork)
library(reticulate)
library(sceasy)
library(readr)
library(SeuratData)
library(SeuratWrappers)
# library(decontX)
# library(scRNAtoolVis)

path <- list.files("./raw_data")
file.path<- paste("./raw_data",path, sep = "/")
scobj.list <- list()
for (i in file.path) {
  scobj.list[[basename(i)]]<- Read10X(i)
  colnames(scobj.list[[basename(i)]]) <- paste(basename(i), colnames(scobj.list[[basename(i)]]), sep = '-')
  scobj.list[[basename(i)]]<- CreateSeuratObject(counts = scobj.list[[basename(i)]], 
                                                 min.cells = 5,
                                                 min.features = 300)
  scobj.list[[basename(i)]][["percent.mt"]] <- PercentageFeatureSet( scobj.list[[basename(i)]],pattern = "^mt-")
}

for (i in 1:length(scobj.list)) {
  scobj.list[[i]]$orig.ident <- basename(names(scobj.list)[i])  
}

# qc for each sample ------------------------------------------------------
result_list <- list()
for (i in basename(file.path)) {
  gene.freq <- do.call("cbind", tapply(scobj.list[[i]]@meta.data$nFeature_RNA,scobj.list[[i]]@meta.data$orig.ident,quantile,probs=seq(0,1,0.05)))
  rna.freq <- do.call("cbind", tapply(scobj.list[[i]]@meta.data$nCount_RNA,scobj.list[[i]]@meta.data$orig.ident,quantile,probs=seq(0,1,0.05)))
  mt.freq <- do.call("cbind", tapply(scobj.list[[i]]@meta.data$percent.mt,scobj.list[[i]]@meta.data$orig.ident,quantile,probs=seq(0,1,0.05)))
  freq.combine <- as.data.frame(cbind(gene.freq,rna.freq,mt.freq))
  colnames(freq.combine) <- c(paste(colnames(gene.freq),"Gene",sep = "_"),
                              paste(colnames(rna.freq),"RNA",sep = "_"),
                              paste(colnames(mt.freq),"Mt",sep = "_"))
  rm(gene.freq,rna.freq,mt.freq)
  print(i)
  result_list[[i]] <- freq.combine
}

scobj.list[["sham"]] <- subset(scobj.list[["sham"]],subset = nFeature_RNA >600 & nFeature_RNA < 2648 & nCount_RNA > 900 & nCount_RNA <7000 & percent.mt<15)
scobj.list[["ligation"]] <- subset(scobj.list[["ligation"]],subset = nFeature_RNA >600 & nFeature_RNA < 2648 & nCount_RNA > 900 & nCount_RNA <7000 & percent.mt<15)

#不去批次整合+去双细胞，看一下结果 ---------------------------------------------------------------------
#整合
sce.all <- merge(scobj.list[[1]],scobj.list[-1])
table(sce.all@meta.data$orig.ident)
sce.all <- sce.all %>% 
  NormalizeData(normalization.method = "LogNormalize",scale.factor = 10000) %>% 
  FindVariableFeatures(selection.method = "vst",nfeatures = 2000) %>%
  ScaleData(vars.to.regress = c("orig.ident")) %>%
  RunPCA(verbose = T,npcs = 50)
ElbowPlot(sce.all,ndims = 50)
dim.use <- 1:20
sce.all <- sce.all %>% 
  FindNeighbors( dims = dim.use) %>%
  FindClusters(resolution = 0.2) %>%
  RunTSNE(dims = dim.use,reduction="pca") %>%
  RunUMAP(dims = dim.use,reduction="pca")
clustree(sce.all)
sce.all@meta.data$seurat_cluster <- Idents(sce.all)
p1 <- DimPlot(sce.all,reduction="pca",split.by = "orig.ident") + ggtitle("PCA")
p2 <- DimPlot(sce.all,reduction="umap",split.by = "orig.ident") + ggtitle("UMAP")
p3 <- DimPlot(sce.all,reduction="tsne",split.by = "orig.ident") + ggtitle("TSNE")
p4 <- DimPlot(sce.all)
p1 + p2 + p3 +p4
p1 <- DimPlot(sce.all,split.by = "orig.ident",reduction = "umap")
p2 <- DimPlot(sce.all,split.by = "orig.ident",reduction = "tsne")

p1 + p2 
#doublefinder
sce_list <- SplitObject(sce.all, split.by = "orig.ident")
sce_list_df <- list() 
PCs.use <- 1:10  # 使用的主成分
pN.value <- 0.25 # 默认的 pN 值
est.DF.rate <- 0.075 # 预估的双细胞比例
sct <- FALSE # 是否使用 SCT 转换
annotation_column <- "seurat_clusters" # 注释列名称
for (i in seq_along(sce_list)) {
  sweep_res <- paramSweep(sce_list[[i]], PCs = PCs.use, sct = sct)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn <- find.pK(sweep_stats)
  bcmvn$pK <- as.numeric(as.character(bcmvn$pK))
  pk <- bcmvn$pK[which.max(bcmvn$BCmetric)]
  annotation <- as.factor(sce_list[[i]]@meta.data[[annotation_column]])
  homotypic.prop <- modelHomotypic(annotation)
  nExp_poi <- round(est.DF.rate * nrow(sce_list[[i]]@meta.data))
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
  df_obj <- doubletFinder(
    sce_list[[i]],
    PCs = PCs.use,
    pN = pN.value,
    pK = pk,
    nExp = nExp_poi.adj,
    reuse.pANN = NULL,
    sct = sct
  )
  sample_name <- names(sce_list)[i]
  sce_list_df[[sample_name]] <- df_obj
}
for (i in seq_along(sce_list_df)){
  pann <- grep(pattern="^pANN", x=names(sce_list_df[[i]]@meta.data), value=TRUE)
  message(sprintf("Using pANN = %s...", pann))
  classify <- grep(pattern="^DF.classifications", x=names(sce_list_df[[i]]@meta.data), value=TRUE)
  sce_list_df[[i]]$pANN <- sce_list_df[[i]][[pann]]
  sce_list_df[[i]]$DF.classify <- sce_list_df[[i]][[classify]]
  sce_list_df[[i]][[pann]] <- NULL
  sce_list_df[[i]][[classify]] <- NULL
}
duPlot <- list()
for (i in seq_along(sce_list_df)) {
  p = DimPlot(sce_list_df[[i]], group.by = "DF.classify")+ggtitle(unique(sce_list_df[[i]]$orig.ident))
  duPlot[[i]] <- p
  }
plot_grid(duPlot[[1]],duPlot[[2]],duPlot[[3]],
          duPlot[[4]],duPlot[[5]],duPlot[[6]],ncol = 3)
for (i in seq_along(sce_list_df)) {
  sce_list_df[[i]] <- subset(sce_list_df[[i]], subset = (DF.classify == "Singlet"))
}

saveRDS(sce_list_df,"sce_list_df.rds")
sce_list_df <- readRDS("sce_list_df.rds")

#去除RNA污染
ks_runDecontX <- function(seurat_obj, #seurat对象
                          idents,#细胞分组
                          seed=1){
  
  #Get count matrix 
  counts <- GetAssayData(object = seurat_obj, slot = "counts")
  Idents(seurat_obj) <- idents
  clusters <- Idents(seurat_obj)
  
  
  # Run DecontX on only expressed genes
  x <- counts[rowSums(counts)>0,]
  decon <- decontX(x, z=clusters, verbose=TRUE, seed=seed)
  
  # 将原始矩阵（未校正）重新保存在origCounts assay
  seurat_obj[["origCounts"]] <- CreateAssayObject(counts = counts)
  newCounts <- decon$decontXcounts#这就是校正后的矩阵
  
  # 将前面去除的基因和新的矫正矩阵结合，对矩阵取整数，储存在RNA assay
  newCounts <- rbind(newCounts, counts[rowSums(counts)==0,])[rownames(counts),]
  seurat_obj[["RNA"]]@counts <- as(round(newCounts), "sparseMatrix")
  
  # Estimated 'contamination proportion, 0 to 1'
  seurat_obj$estConp <- decon$contamination 
  
  return(seurat_obj)
}
#注意，运行这个函数之后，得到的seurat对象中
#assay[“origCounts”]是我们最初的矩阵，没有经过矫正
#assay[“RNA”]是decontX矫正过的矩阵
#最后，污染分数储存在metadata-  seurat_obj$estConp
sce_list_df_dtx <- list()
for (i in seq_along(sce_list_df)) {
  sce_list_df_dtx[[i]] <- ks_runDecontX(seurat_obj = sce_list_df[[i]],
                             idents = "seurat_cluster")
  sce_list_df_dtx[[i]] = sce_list_df_dtx[[i]][,adj_scRNA$estConp < 0.15]
  p1 = DimPlot(sce_list_df[[i]], label = T) + ggtitle(paste("Before",unique(sce_list_df[[i]]$orig.ident)))
  duPlot.1[[i]] <- p1
  p2 = DimPlot(sce_list_df_dtx[[i]], label = T) + ggtitle(paste("After",unique(sce_list_df[[i]]$orig.ident)))
  duPlot.2[[i]] <- p2
}
pdf("decontx.pdf")
plot_grid(duPlot.1[[1]],duPlot.1[[2]],duPlot.1[[3]],
          duPlot.1[[4]],duPlot.1[[5]],duPlot.1[[6]],
          duPlot.1[[7]],duPlot.1[[8]],duPlot.1[[9]],
          duPlot.1[[10]],duPlot.1[[11]],duPlot.1[[12]],
          duPlot.2[[1]],duPlot.2[[2]],duPlot.2[[3]],
          duPlot.2[[4]],duPlot.2[[5]],duPlot.2[[6]],
          duPlot.2[[7]],duPlot.2[[8]],duPlot.2[[9]],
          duPlot.2[[10]],duPlot.2[[11]],duPlot.2[[12]],ncol = 3)
dev.off()


#去双细胞后直接整合分析
sce <-  merge(sce_list_df[[1]],sce_list_df[-1])
sce <- sce %>% 
  NormalizeData(normalization.method = "LogNormalize") %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
  ScaleData(vars.to.regress = c("percent.mt"), verbose = TRUE) %>%
  RunPCA(verbose = TRUE, npcs = 50)
###Integrated with CCA
sce_cca <- IntegrateLayers(object = sce, 
                           method = CCAIntegration, 
                           orig.reduction = "pca", 
                           new.reduction = "integrated.cca",verbose = FALSE)
sce_cca[["RNA"]] <- JoinLayers(sce_cca[["RNA"]])
Seurat::ElbowPlot(sce_cca, ndims = 50)
sce_cca <- FindNeighbors(sce_cca, reduction = "integrated.cca", dims = 1:20)
sce_cca <- FindClusters(sce_cca, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
sce_cca$seurat_cluster <- sce_cca$RNA_snn_res.0.3
Idents(sce_cca) <- "seurat_cluster"
sce_cca <- RunUMAP(sce_cca, dims = 1:10, reduction = "integrated.cca")
###Integrated with harmony
sce_harm <- IntegrateLayers(object = sce, 
                            method = HarmonyIntegration, 
                            orig.reduction = "pca", 
                            new.reduction = "integrated.Harmony",
                            verbose = FALSE)
sce_harm[["RNA"]] <- JoinLayers(sce_harm[["RNA"]])
Seurat::ElbowPlot(sce_harm, ndims = 50)
sce_harm <- FindNeighbors(sce_harm, reduction = "integrated.Harmony", dims = 1:7)
sce_harm <- FindClusters(sce_harm, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
sce_harm$seurat_cluster <- sce_harm$RNA_snn_res.0.3
Idents(sce_harm) <- "seurat_cluster"
sce_harm <- RunUMAP(sce_harm, dims = 1:7, reduction = "integrated.Harmony")


############
p1 <- DimPlot(sce_cca, reduction = "umap", group.by = "orig.ident")+
  ggtitle("CCA")
p2 <- DimPlot(sce_harm, reduction = "umap", group.by = "orig.ident")+
  ggtitle("Harmony")
p3 <- DimPlot(sce_cca, reduction = "umap", label = T)+
  ggtitle("CCA")
p4 <- DimPlot(sce_harm, reduction = "umap", label = T)+
  ggtitle("Harmony")
p1+p2+p3+p4


####