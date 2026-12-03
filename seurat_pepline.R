#Project: 
#Orgnism: Mouse
#Tissue: Lung

library(Seurat)
library(dplyr)
library(ggplot2)
library(scales)
library(tidyr)
library(ggpubr)
library(DoubletFinder)
library(RColorBrewer)
library(cowplot)
#library(SingleR)
#library(celldex)
library(ggsci)
library(circlize)
library(harmony)
library(Hmisc)
library(clusterProfiler)
library(plyr)
library(qs)

setwd("/mnt/data/home/user/Project/XLL_mouse_lung/")

#######################Data Pretreatment##################

data.list <- c()
i = 1
list <- list.files()[!grepl(".html",list.files())]
for(patient in list){
    y <- patient
    print(y)
    raw <- Read10X(data.dir = patient)
    data <- CreateSeuratObject(raw,project=y,min.cells=10,min.features=200)
    data <- RenameCells(object=data,add.cell.id=y)
    data@meta.data$sample <- rep(y,ncol(data))
    data.list[[i]] <- data
    i = i+1
}
data <- merge(data.list[[1]],data.list[-1])

#######################Data Integration - Harmony##################

data <- NormalizeData(data)
data <- FindVariableFeatures(data)
data <- ScaleData(data)

data <- RunPCA(data, verbose = FALSE)
data@meta.data$sample <- as.factor(data@meta.data$sample)
data <- RunHarmony(data,group.by.vars="sample",plot_convergence = TRUE)
data <- RunUMAP(data,reduction = "harmony", dims = 1:20)
data <- FindNeighbors(data,reduction = "harmony", dims = 1:20)
data <- FindClusters(data, resolution = 0.5)

DimPlot(data,label = T,raster = F)

Idents(data) <- "RNA_snn_res.0.5"
markers1 <- c("PTPRC","CD3D","CD8A","CCR7","FOXP3","PDCD1","MKI67","GZMK","TRDC","KLRD1","GNLY","FCGR3A","NCAM1","MS4A1","CD79A","BANK1","MZB1","JCHAIN","CD68","LYZ","C1QA","CSF3R","CD11C","PTGDS","IL3RA","TPSB2","TPSAB1","CPA3","VWF","PECAM1","GNG11","COL1A1","LUM","TAGLN","MYL9","RGS5","SERPINB3","PIGR","TPPP3","KRT5")
markers1 <- markers1 %>% tolower() %>% capitalize()

pdf(file = "DotPlot_res0.5.pdf",width = 15,height = 6)
DotPlot(data, features = markers1, cols = c("white", "firebrick"), dot.scale = 6)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()
dev.off()

clu29.markers <- FindMarkers(data, ident.1 = 29, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
VlnPlot(data,features = "Cma1",pt.size = 0)


cluster_name <- plyr::mapvalues(x = data$RNA_snn_res.0.5, from = 0:29, to = c("clu0__T","clu1__B","clu2__Myeloid","clu3__Neutrophil","clu4__Myeloid","clu5__NK",
                                                                           "clu6__Myeloid","clu7__T","clu8__B","clu9__Myeloid","clu10__T",
                                                                           "Clu11__Cycling lymphcyte","Clu12__DC","Clu13__B","Clu14__Myeloid","Clu15__Myeloid",
                                                                           "Clu16__Myeloid","Clu17__Myeloid","Clu18__Neutrophil","Clu19__pDC","Clu20__Endothelial",
                                                                           "Clu21__Eosinophil","Clu22__Myeloid","Clu23__ILC","Clu24__Myeloid","Clu25__Fibroblast",
                                                                           "clu26__T","clu27__Mast","clu28__Myeloid","clu29__Cycling lymphcyte"))
data <- AddMetaData( object = data, metadata = cluster_name, col.name = "cluster_name")
cluster_name_slim <- unlist(lapply(strsplit(as.character(cluster_name), "__"),function(input){input[2]}))
data <- AddMetaData( object = data, metadata = cluster_name_slim, col.name = "cluster_name_slim")

DimPlot(data,group.by = "cluster_name_slim",label = T,raster = F)

saveRDS(data,file = "total.rds")

#######################DoubletFinder###############################

data.list <- SplitObject(data,split.by = "sample")
name <- names(data.list)

i=1
for(data in data.list){
  DefaultAssay(data) <- "RNA"
  data <- NormalizeData(data)
  data <- FindVariableFeatures(data, selection.method = "vst", nfeatures = 2000)
  data <- ScaleData(data)
  data <- RunPCA(data)
  data <- RunUMAP(data,dims = 1:30)
  
  sweep.res.list <- paramSweep_v3(data, PCs = 1:30, sct = F)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  mpK <- as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  
  annotations <- data@meta.data$cluster_name_slim
  homotypic.prop <- modelHomotypic(annotations)
  DoubletRate = ncol(data)*8*1e-6
  nExp_poi <- round(DoubletRate*length(data$cluster_name_slim))
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  
  data <- doubletFinder_v3(data, PCs = 1:10, pN = 0.25, pK = mpK, nExp = nExp_poi, reuse.pANN = FALSE, sct = T)
  data <- doubletFinder_v3(data, PCs = 1:10, pN = 0.25, pK = mpK, nExp = nExp_poi.adj, reuse.pANN = FALSE, sct = T)
  
  data@meta.data[,"DF_hi.lo"] <- data@meta.data[,ncol(data@meta.data)-2]
  data@meta.data$DF_hi.lo[which(data@meta.data$DF_hi.lo == "Doublet" & data@meta.data[,ncol(data@meta.data)-1] == "Singlet")] <- "Doublet-Low Confidience"
  data@meta.data$DF_hi.lo[which(data@meta.data$DF_hi.lo == "Doublet")] <- "Doublet-High Confidience"
  
  pdf(paste0(names(data.list)[i],".pdf"),width = 8,height = 6)
  p <- DimPlot(data, reduction = "umap", group.by ="DF_hi.lo",cols =c("black","red","gold"))
  print(p)
  dev.off()
  
  data <- subset(data,subset = DF_hi.lo!="Doublet-High Confidience")
  saveRDS(data,file = paste0(names(data.list)[i],".rds"))
  i = i+1
}

############Re-merge####################
name <- list.files() %>% gsub(".rds","",.)
i=1
integrate_list <- list()

for(x in name){
  integrate_list[i] <- readRDS(paste0(name[i],".rds"))
  i=i+1
}
names(integrate_list) <- name

data <- merge(integrate_list[[1]],y = integrate_list[-1])
data <- PercentageFeatureSet(data, pattern = "^mt-", col.name = "percent.mt")
data <- subset(data, subset = nFeature_RNA > 200 & nCount_RNA > 1000 & percent.mt < 15)

data <- NormalizeData(data)
data <- FindVariableFeatures(data)
data <- ScaleData(data)

data <- RunPCA(data, verbose = FALSE)
data@meta.data$sample <- as.factor(data@meta.data$sample)
data <- RunHarmony(data,group.by.vars="sample",plot_convergence = TRUE)
data <- RunUMAP(data,reduction = "harmony", dims = 1:20)
data <- FindNeighbors(data,reduction = "harmony", dims = 1:20)
data <- FindClusters(data, resolution = 0.8)

DimPlot(data,label = T,raster = F)

markers1 <- c("PTPRC","CD3D","CD8A","CCR7","FOXP3","PDCD1","MKI67","GZMK","TRDC","KLRD1","GNLY","FCGR3A","NCAM1","MS4A1","CD79A","BANK1","MZB1","JCHAIN","CD68","LYZ","C1QA","CSF3R","CD11C","PTGDS","IL3RA","TPSB2","TPSAB1","CPA3","VWF","PECAM1","GNG11","COL1A1","LUM","TAGLN","MYL9","RGS5","SERPINB3","PIGR","TPPP3","KRT5")
markers1 <- markers1 %>% tolower() %>% capitalize()

pdf(file = "DotPlot_res0.8.pdf",width = 15,height = 6)
DotPlot(data, features = markers1, cols = c("white", "firebrick"), dot.scale = 6)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()
dev.off()

total.markers <- FindAllMarkers(data, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total.markers,file = "total.markers.csv")
saveRDS(data,file = "total_remove.rds")

cluster_name <- plyr::mapvalues(x = data$RNA_snn_res.0.8, from = 0:36, to = c("clu0__CD4T","clu1__B","clu2__Neutrophil","clu3__Macrophage","clu4__Monocyte","clu5__NK",
                                                                              "clu6__Monocyte","clu7__Monocyte","clu8__CD4T","clu9__B","clu10__CD8T",
                                                                              "Clu11__Cycling lymphcyte","Clu12__DC","Clu13__Remove","Clu14__Cycling myeloid","Clu15__Monocyte",
                                                                              "Clu16__Macrophage","Clu17__Macrophage","Clu18__gdT","Clu19__pDC","Clu20__Eosinophil",
                                                                              "Clu21__Endothelial","Clu22__ILC","Clu23__Monocyte","Clu24__Fibroblast","Clu25__Cycling myeloid",
                                                                              "clu26__Remove","clu27__NK","clu28__Remove","clu29__Cycling lymphcyte","clu30__CD4T",
                                                                              "clu31__CD8T","clu32__Cycling lymphcyte","Clu33__Monocyte","Clu34__Mast","Clu35__Monocyte",
                                                                              "Clu36__Monocyte"))
data <- AddMetaData( object = data, metadata = cluster_name, col.name = "cluster_name")
cluster_name_slim <- unlist(lapply(strsplit(as.character(cluster_name), "__"),function(input){input[2]}))
data <- AddMetaData( object = data, metadata = cluster_name_slim, col.name = "cluster_name_slim")

data <- subset(data,subset = cluster_name_slim %in% setdiff(unique(data$cluster_name_slim),c("Remove","Endothelial","Fibroblast")))

data$cluster_name_slim <- factor(data$cluster_name_slim,
                                 levels = c("CD8T","CD4T","gdT","NK","B","ILC","Cycling lymphcyte","Monocyte","Macrophage","Neutrophil","Eosinophil","DC","pDC","Mast","Cycling myeloid"))

DimPlot(data,group.by = "cluster_name_slim",label = T,raster = F)

Idents(data) <- "cluster_name_slim"

############UMAP+Dotplot############
data$group <- "Ctrl"
data$group[data$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
data$group[data$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
data$group[data$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

#Remove Balbc sample
data <- subset(data,subset = group != "Ctrl")
data$group <- factor(data$group,levels = c("0dpi","4dpi","7dpi"))

total.markers <- FindAllMarkers(data, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total.markers,file="total.markers.anno.csv")

cell_type_cols <- pal_ucscgb("default", alpha = 0.8)(17)[c(1:3,5:7,9:17)]

p1 <- DimPlot(data, reduction = "umap",split.by = NULL,cols = cell_type_cols, label=T, pt.size=0.15, label.size=5,raster = F)+
  theme(axis.line = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.title = element_blank(),
        legend.text = element_blank(),
        legend.spacing.y = unit(0.295, 'cm'))+
  guides(color = guide_legend(override.aes = list(size = 5),byrow = T)) 

markers3 <- c("Ptprc","Cd3d","Cd8a","Cd4","Trdc","Ncr1","Prf1","Klrb1a","Cd79a","Bank1","Cd19","Gata3","Il1rl1","Rora","Mki67","Top2a","Pclaf","Cd14","Csf1r","Ifitm3","Ear1","Ear2","Lpl","S100a8","S100a9","Csf3r","Cd80","Cd274","Icam1","Clec9a","H2-Ab1","H2-DMb1","Klk1","Tcf4","Siglech","Cpa3","Cd200r3","Cyp11a1")
data$cluster_name_slim <- factor(data$cluster_name_slim,
                                  levels = rev(levels(data$cluster_name_slim)))
Idents(data) <- "cluster_name_slim"

p2 <- DotPlot(data, features = unique(markers3), cols = "RdYlBu", dot.scale = 6)  + 
  theme(axis.text.x = element_text(size=14),axis.text.y = element_text(size=16), axis.title=element_blank(),
        legend.title = element_text(size = 16),legend.text = element_text(size=16))+ 
  RotatedAxis()

pdf("Dimplot_dotplot.pdf",width = 20,height = 6)
ggdraw() + draw_plot(p1,x=0,y=0.14,width = 0.3,height = 0.86)+
  draw_plot(p2,x=0.3,y=0,width = 0.7,height = 1)
dev.off()

#Splited UMAP

pdf("Dimplot_time.pdf",width = 20,height = 6)
DimPlot(data, reduction = "umap",split.by = "group",cols = cell_type_cols, label=F, pt.size=0.15, label.size=5,raster = F)
dev.off()

#UMAP group by sample

data$sample <- as.character(data$sample)

pdf("Dimplot_sample.pdf",width = 20,height = 6)
DimPlot(data, reduction = "umap",group.by = "sample",split.by = "group",cols = cell_type_cols, label=F, pt.size=0.05, label.size=5,raster = F,ncol = 3)
dev.off()

############Identify RSV infected cells##############

info <- read.csv("V4_250_RSV_exp.csv",row.names = 1)

data_sub <- subset(data,subset = sample == "V4_250")

index <- strsplit(colnames(data_sub),split = "_") %>% lapply(.,FUN=function(x){x[3]}) %>% unlist()

intersect(index,row.names(info)) %>% length()

data_sub <- RenameCells(data_sub,new.names = index)

info$cell <- data_sub@meta.data[row.names(info),"cluster_name_slim"]


data_sub$RSV <- NA
data_sub$RSV[row.names(info)] <- info$counts

data_sub <- NormalizeData(data_sub) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA() %>% RunUMAP(.,dims = 1:20)

p <- DimPlot(data_sub,label = T)
ggsave("UMAP_V4_250.pdf",p,width = 8,height = 6)

FeaturePlot(data_sub,features = "RSV")

redu <- data_sub@reductions$umap@cell.embeddings %>% as.data.frame()
redu$RSV <- data_sub$RSV
redu$index <- "Negative"
redu$index[!is.na(redu$RSV)] <- "Postive"

redu1 <- filter(redu,index=="Postive")
redu2 <- filter(redu,index=="Negative")

p <- ggplot(redu,aes(x=umap_1,y=umap_2))+
  geom_point(data=redu2,aes(size=index),color="lightgrey")+
  geom_point(data=redu1,aes(color=RSV,size=index))+
  scale_color_gradientn(colors = brewer.pal(9,"Reds")[2:9])+
  scale_size_manual(values = c(0.3,2))+
  theme_classic()
ggsave("UMAP_RSV.pdf",p,width = 5,height = 4)

#################Cell proportion####################

cell.prop <- table(data$cluster_name_slim,data$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(data$cluster_name_slim))

cell.prop <- cell.prop[cell.prop$sample != "Balbc6_4",]
cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

p <- ggplot(cell.prop,aes(x=cell,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0),limits = c(0,40)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 12,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~group,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)")

ggsave("Cell_proportion_bar.pdf",p,width = 15,height = 6)


#################Cell proportion (stacked by sample)####################

cell.prop <- table(data$cluster_name_slim,data$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

cell.prop$cell_group <- paste(cell.prop$cell,cell.prop$group,sep = "_")

cell.prop = ddply(cell.prop, 'cell_group', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(data$cluster_name_slim))

p <- ggplot(cell.prop,aes(x=percent,y=cell,fill=sample))+
  geom_bar(stat = 'identity',width = 0.5,colour='black')+
  theme_classic()+
  theme(axis.text = element_text(size = 12,colour = "black"),
        axis.title.x = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"),
        legend.text = element_text(size = 14,colour = "black"),
        legend.title = element_text(size = 14,colour = "black"))+
  facet_wrap(~group,ncol = 3)+
  ylab("")+xlab("Cell proportion (%)")

ggsave("Cell_proportion_stack_sample.pdf",p,width = 15,height = 6)


#################T cells#######################
total <- readRDS("total_final.rds")

total_T <- subset(total,subset = cluster_name_slim %in% c("CD8T","CD4T","gdT"))

data.features <- row.names(total_T)
IG_genes = c(grep("^Igkv", data.features, v=T),grep("^Ighv",data.features,v=T),grep("^Iglv", data.features, v=T))
TR_genes = c(grep("^Trav", data.features, v=T),grep("^Trbv",data.features,v=T),grep("^Traj", data.features, v=T),grep("^Trbj", data.features, v=T))
RB_genes = c(grep("^Rp[0-9]", data.features, v=T),grep("^Rps", data.features, v=T),grep("^Rpl", data.features, v=T))
CC_genes = c(cc.genes$s.genes,cc.genes$g2m.genes) %>% tolower() %>% capitalize()
Remove = c(IG_genes,TR_genes,RB_genes,CC_genes,"Malat1")

total_T <- subset(total_T,features = setdiff(data.features,Remove))

total_T <- FindVariableFeatures(total_T)
total_T <- ScaleData(total_T)

total_T <- RunPCA(total_T, verbose = FALSE)
total_T@meta.data$sample <- as.character(total_T@meta.data$sample) %>% as.factor()
total_T <- RunHarmony(total_T,group.by.vars="sample",plot_convergence = TRUE)
total_T <- RunUMAP(total_T,reduction = "harmony", dims = 1:20)
total_T <- FindNeighbors(total_T,reduction = "harmony", dims = 1:20)
total_T <- FindClusters(total_T, resolution = 0.5)

DimPlot(total_T,label = T,raster = F)

Idents(total_T) <- "RNA_snn_res.0.5"

marker <- c("CD3D","CD8A","CD8B","CD4","FOXP3","IL2RA","CCR7","LEF1","SELL","TCF7","CD27","CD28","S1PR1","IL7R","PRF1","GZMA","CCL5","GPR183","KLRG1","CX3CR1","FCGR3A","FGFBP2","GZMH","TBX21","EOMES","S1PR5","GZMK","CXCR4","CXCR3","CD44","CD6","XCL1","XCL2","MYADM","CAPG","RORA","NR4A1","CD69","ITGAE","CD160","KIR2DL4","TMIGD2","KLRC1","IKZF2","ENTPD1","HAVCR2","CXCL13","PDCD1","LAYN","TOX","IFNG","GZMB","MKI67","STMN1","SLC4A10","KLRB1","ZBTB16","NCR3","RORC","RORA")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_T, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

total_T.markers <- FindAllMarkers(total_T, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_T.markers,file = "total_T.markers.csv")


cluster_name <- plyr::mapvalues(x = total_T$RNA_snn_res.0.5, from = 0:14, to = c("clu0__CD4Tn","clu1__CD8Tn","clu2__CD8Tcyto","clu3__Remove","clu4__CD4Tn","clu5__CD4Tem",
                                                                                 "clu6__CD4Treg","clu7__Remove","clu8__MAIT","clu9__NKT","clu10__Remove",
                                                                                 "Clu11__gdT","Clu12__Remove","Clu13__ISG+ T","Clu14__Remove"))
total_T <- AddMetaData( object = total_T, metadata = cluster_name, col.name = "cluster_name")
cluster_name_slim <- unlist(lapply(strsplit(as.character(cluster_name), "__"),function(input){input[2]}))
total_T <- AddMetaData( object = total_T, metadata = cluster_name_slim, col.name = "cluster_name_slim")

total_T <- subset(total_T,subset = cluster_name_slim != "Remove")
total_T$cluster_name_slim <- factor(total_T$cluster_name_slim,
                                    levels = c("CD4Tn","CD4Tem","CD4Treg","CD8Tn","CD8Tcyto","ISG+ T","NKT","MAIT","gdT"))
Idents(total_T) <- "cluster_name_slim"

DimPlot(total_T,label = T)

cell_type_cols <- brewer.pal(10, "Set3")[-9]

p1 <- DimPlot(total_T, reduction = "umap",cols = cell_type_cols,split.by = NULL, label=T, pt.size=0.2, label.size=5,raster = F)+
  theme(axis.line = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.title = element_blank(),
        legend.text = element_blank(),
        legend.spacing.y = unit(0.9, 'cm'))+
  guides(color = guide_legend(override.aes = list(size = 5),byrow = T)) 

markers3 <- c("CD3D","CD4","CD8A","CD8B1","CCR7","LEF1","SELL","TCF7","CD28","SLAMF6","FOXP3","IL2RA","CTLA4","GZMB","KLRC1","NKG7","ISG15","IFIT1","STAT1","IL2RB","Il12rb2","Litaf","ZBTB16","CXCR6","RORC","TRDC")
markers3 <- tolower(markers3) %>% capitalize()
total_T$cluster_name_slim <- factor(total_T$cluster_name_slim,
                                    levels = rev(levels(total_T$cluster_name_slim)))
Idents(total_T) <- "cluster_name_slim"

p2 <- DotPlot(total_T, features = unique(markers3), cols = "RdYlBu", dot.scale = 6)  + 
  theme(axis.text.x = element_text(size=14),axis.text.y = element_text(size=16), axis.title=element_blank(),
        legend.title = element_text(size = 16),legend.text = element_text(size=16))+ 
  RotatedAxis()

pdf("Dimplot_dotplot_T.pdf",width = 18,height = 6)
ggdraw() + draw_plot(p1,x=0,y=0.15,width = 0.3,height = 0.85)+
  draw_plot(p2,x=0.3,y=0,width = 0.7,height = 1)
dev.off()

#################Cell proportion (T cell)####################

cell.prop <- table(total_T$cluster_name_slim,total_T$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_T$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

p <- ggplot(cell.prop,aes(x=cell,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0),limits = c(0,60)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 12,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~group,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)")

ggsave("Cell_proportion_bar_Tcell.pdf",p,width = 15,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "Wilcox_test_for_T_proportion.csv")

#################Differential expressed genes (T cell)####################
total_T <- readRDS("total_T.rds")

cell_slim_condition <- factor(paste(total_T@meta.data$cluster_name_slim,total_T@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_T@meta.data$cluster_name_slim),3),rep(unique(total_T@meta.data$group),each=9),sep="_"))

total_T <- AddMetaData( object = total_T, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_T) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_T$cluster_name_slim)

data.features <- row.names(total_T)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_T <- subset(total_T,features = keep_genes)

i = 1
for(x in cluster1){
  print(x)
  diff_res <- diffExp(total_T,paste0(x,"_7dpi"),paste0(x,"_4dpi"))
  diff_res <- diff_res[diff_res$p_val_adj<0.05,]
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

#write.csv(res,file = "DEG_T_2.csv")

#enrichment analysis
library(org.Mm.eg.db)

res <- read.csv("DEG_T_4dpi vs 0dpi.csv",row.names = 1)
res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up
for(x in cluster1){
  gene_up <- res[res$cluster==x&res$avg_log2FC>0,"gene"]
  gene_down <- res[res$cluster==x&res$avg_log2FC<0,"gene"]
  
  trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
  GOBP <- enrichGO(gene = trans$ENTREZID,OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  if(!is.null(GOBP)){
    data_map <- GOBP@result
    data_map <- data_map[data_map$Count>3,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_up <- rbind(res_up,data_map)
  }
  
  trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 0.05, qvalueCutoff = 1)
  GOBP <- enrichGO(gene = trans$ENTREZID,OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  if(!is.null(GOBP)){
    data_map <- GOBP@result
    data_map <- data_map[data_map$Count>3,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_down <- rbind(res_down,data_map)
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up")

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down")

p3 <- ggarrange(p1,p2,ncol = 2,common.legend = T,legend = "right")
ggsave("KEGG_T_7dpi vs 4dpi.pdf",p3,width=12,height=12)

#################TNF/IFN related genes###################
total_T <- readRDS("total_T.rds")
markers1 <- c("Stat1","Isg15","Gzmb","Gzmk","Prf1","Ifng")

m_df_hallmark <- msigdbr(species = "Mus musculus", category = "H")
m_df_hallmark <- m_df_hallmark %>% split(x = .$gene_symbol, f = .$gs_name)

markers2 <- c(m_df_hallmark$HALLMARK_TNFA_SIGNALING_VIA_NFKB,m_df_hallmark$HALLMARK_INTERFERON_ALPHA_RESPONSE,m_df_hallmark$HALLMARK_INTERFERON_GAMMA_RESPONSE) %>% unique()

DEG_T_4_0 <- read.csv("DEG_T_4dpi vs 0dpi.csv",row.names = 1)
DEG_T_7_4 <- read.csv("DEG_T_7dpi vs 4dpi.csv",row.names = 1)
DEG_T_4_0 <- DEG_T_4_0[DEG_T_4_0$avg_log2FC>1|DEG_T_4_0$avg_log2FC<(-1),]
DEG_T_7_4 <- DEG_T_7_4[DEG_T_7_4$avg_log2FC>1|DEG_T_7_4$avg_log2FC<(-1),]

markers2 <- intersect(markers2, unique(c(DEG_T_4_0$gene,DEG_T_7_4$gene)))

cell_slim_condition <- factor(paste(total_T@meta.data$cluster_name_slim,total_T@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_T@meta.data$cluster_name_slim),each=3),rep(unique(total_T@meta.data$group),9),sep="_"))

total_T <- AddMetaData( object = total_T, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_T) <- "cell_slim_condition"

pdf("Dotplot_T_IFN_TNF.pdf",width = 12,height = 7)
DotPlot(total_T,features = markers2,cols = "RdYlBu")+
  RotatedAxis()+
  theme(axis.title = element_blank())
dev.off()

pdf("Vlnplot_T_IFN_TNF.pdf",width = 12,height = 8)
VlnPlot(total_T,features = markers1,group.by = "cluster_name_slim",cols = cell_type_cols,pt.size = 0)+
  RotatedAxis()+
  theme(axis.title = element_blank())
dev.off()

#################Monocle (T cell)##########################
total_T <- readRDS("total_T.rds")

total_CD8T <- subset(total_T,subset = cluster_name_slim %in% c("CD8Tn","CD8Tcyto","ISG+ T"))
total_CD4T <- subset(total_T,subset = cluster_name_slim %in% c("CD4Tn","CD4Tem","CD4Treg"))

DefaultAssay(total_CD8T) <- "RNA"
exp.matrix <- as.sparse(total_CD8T@assays$RNA@counts)
feature_ann <- data.frame(gene_id=rownames(exp.matrix),gene_short_name=rownames(exp.matrix))
rownames(feature_ann) <- rownames(total_CD8T)
fd <- new("AnnotatedDataFrame", data = feature_ann)
sample_ann <- total_CD8T@meta.data
rownames(sample_ann) <- colnames(exp.matrix)
pd <- new("AnnotatedDataFrame", data = sample_ann)

cds <- newCellDataSet(exp.matrix, phenoData =pd, featureData =fd, expressionFamily=negbinomial.size())
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)
cds <- detectGenes(cds, min_expr = 0.1)
expressed_genes <- row.names(subset(Biobase::fData(cds),  num_cells_expressed >= 10))
disp_table <- dispersionTable(cds)
ordering_genes <- as.character(subset(disp_table,mean_expression >= 0.3 & dispersion_empirical >= dispersion_fit)$gene_id)
cds <- setOrderingFilter(cds, ordering_genes)
cds <- reduceDimension(cds, max_components = 2, method = 'DDRTree')
cds <- orderCells(cds)

plot_cell_trajectory(cds, color_by = "cluster_name_slim",show_branch_points = F,cell_size = 1)



#################Neutrophils########################
total <- readRDS("total_final.rds")

total_Neu <- subset(total,subset = cluster_name_slim %in% c("Neutrophil"))

data.features <- row.names(total_Neu)
IG_genes = c(grep("^Igkv", data.features, v=T),grep("^Ighv",data.features,v=T),grep("^Iglv", data.features, v=T))
TR_genes = c(grep("^Trav", data.features, v=T),grep("^Trbv",data.features,v=T),grep("^Traj", data.features, v=T),grep("^Trbj", data.features, v=T))
RB_genes = c(grep("^Rp[0-9]", data.features, v=T),grep("^Rps", data.features, v=T),grep("^Rpl", data.features, v=T))
CC_genes = c(cc.genes$s.genes,cc.genes$g2m.genes) %>% tolower() %>% capitalize()
Remove = c(IG_genes,TR_genes,RB_genes,CC_genes,"Malat1")

total_Neu <- subset(total_Neu,features = setdiff(data.features,Remove))

total_Neu <- FindVariableFeatures(total_Neu)
total_Neu <- ScaleData(total_Neu)

total_Neu <- RunPCA(total_Neu, verbose = FALSE)
total_Neu@meta.data$sample <- as.character(total_Neu@meta.data$sample) %>% as.factor()
total_Neu <- RunHarmony(total_Neu,group.by.vars="sample",plot_convergence = TRUE)
total_Neu <- RunUMAP(total_Neu,reduction = "harmony", dims = 1:20)
total_Neu <- FindNeighbors(total_Neu,reduction = "harmony", dims = 1:20)
total_Neu <- FindClusters(total_Neu, resolution = 1)

DimPlot(total_Neu,label = T,raster = F,group.by = "RNA_snn_res.1")

Idents(total_Neu) <- "RNA_snn_res.0.5"

marker <- c("CD3D","CD8A","CD8B","CD4","FOXP3","IL2RA","CCR7","LEF1","SELL","TCF7","CD27","CD28","S1PR1","IL7R","PRF1","GZMA","CCL5","GPR183","KLRG1","CX3CR1","FCGR3A","FGFBP2","GZMH","TBX21","EOMES","S1PR5","GZMK","CXCR4","CXCR3","CD44","CD6","XCL1","XCL2","MYADM","CAPG","RORA","NR4A1","CD69","ITGAE","CD160","KIR2DL4","TMIGD2","KLRC1","IKZF2","ENTPD1","HAVCR2","CXCL13","PDCD1","LAYN","TOX","IFNG","GZMB","MKI67","STMN1","SLC4A10","KLRB1","ZBTB16","NCR3","RORC","RORA")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_Neu, features = unique(markers1), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

total_Neu.markers <- FindAllMarkers(total_Neu, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_Neu.markers,file = "total_Neu.markers.csv")

total_Neu <- subset(total_Neu,subset = RNA_snn_res.0.5 %in% setdiff(unique(total_Neu$RNA_snn_res.0.5),c(7)))
total_Neu <- subset(total_Neu,subset = RNA_snn_res.1 %in% setdiff(unique(total_Neu$RNA_snn_res.1),c(12,13,14)))

cluster_name <- plyr::mapvalues(x = total_Neu$RNA_snn_res.0.5, from = 0:8, to = c("clu0__Neu","clu1__Neu_Fpr1","clu2__Neu_Retnlg","clu3__Neu_Ccl4","clu4__Neu_Ifit1","clu5__Neu_act",
                                                                                   "clu6__Neu_Csta","clu7__Neu_Ccl4","clu8__Neu_Ell2"))
total_Neu <- AddMetaData( object = total_Neu, metadata = cluster_name, col.name = "cluster_name")
cluster_name_slim <- unlist(lapply(strsplit(as.character(cluster_name), "__"),function(input){input[2]}))
total_Neu <- AddMetaData( object = total_Neu, metadata = cluster_name_slim, col.name = "cluster_name_slim")

total_Neu$cluster_name_slim <- factor(total_Neu$cluster_name_slim,
                                      levels = c("Neu","Neu_act","Neu_Ccl4","Neu_Ifit1","Neu_Csta","Neu_Fpr1","Neu_Retnlg","Neu_Ell2"))
Idents(total_Neu) <- "cluster_name_slim"

DimPlot(total_Neu,label = T)

cell_type_cols <- brewer.pal(8, "Set3")

p1 <- DimPlot(total_Neu, reduction = "umap",cols = cell_type_cols,split.by = NULL, label=T, pt.size=0.2, label.size=5,raster = F)+
  theme(axis.line = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.title = element_blank(),
        legend.text = element_blank(),
        legend.spacing.y = unit(1.03, 'cm'))+
  guides(color = guide_legend(override.aes = list(size = 5),byrow = T)) 

markers3 <- c("S100a8","S100a9","Csf3r","mt-Atp8","mt-Nd4l","mt-Cytb","Ccl3","Ccl4","Tnf","Ifit1","Stat1","Isg15","Stfa2","Cstdc4","Cstdc5","Fpr1","Dgat2","Snai1","Retnlg","Adam8","Stx11","Ell2","Abtb2","Chst11")
total_Neu$cluster_name_slim <- factor(total_Neu$cluster_name_slim,
                                      levels = rev(levels(total_Neu$cluster_name_slim)))
Idents(total_Neu) <- "cluster_name_slim"

p2 <- DotPlot(total_Neu, features = unique(markers3), cols = "RdYlBu", dot.scale = 6)  + 
  theme(axis.text.x = element_text(size=14),axis.text.y = element_text(size=16), axis.title=element_blank(),
        legend.title = element_text(size = 16),legend.text = element_text(size=16))+ 
  RotatedAxis()

pdf("Dimplot_dotplot_Neu.pdf",width = 18,height = 6)
ggdraw() + draw_plot(p1,x=0,y=0.165,width = 0.3,height = 0.835)+
  draw_plot(p2,x=0.3,y=0,width = 0.7,height = 1)
dev.off()

#################Cell proportion (Neutrophil cell)####################

cell.prop <- table(total_Neu$cluster_name_slim,total_Neu$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_Neu$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

p <- ggplot(cell.prop,aes(x=cell,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0),limits = c(0,30)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 12,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~group,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)")

ggsave("Cell_proportion_bar_Neu.pdf",p,width = 15,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "Wilcox_test_for_Neutrophil_proportion.csv")

#################Differential expressed genes (Neutrophil cell)####################
total_Neu <- readRDS("total_Neu.rds")

cell_slim_condition <- factor(paste(total_Neu@meta.data$cluster_name_slim,total_Neu@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_Neu@meta.data$cluster_name_slim),3),rep(unique(total_Neu@meta.data$group),each=8),sep="_"))

total_Neu <- AddMetaData( object = total_Neu, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_Neu) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_Neu$cluster_name_slim)

data.features <- row.names(total_Neu)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_Neu <- subset(total_Neu,features = keep_genes)

i = 1
for(x in cluster1){
  print(x)
  diff_res <- diffExp(total_Neu,paste0(x,"_7dpi"),paste0(x,"_4dpi"))
  diff_res <- diff_res[diff_res$p_val_adj<0.05,]
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

write.csv(res,file = "DEG_Neu_7dpi vs 4dpi.csv")

#enrichment analysis
library(org.Mm.eg.db)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up
for(x in cluster1){
  gene_up <- res[res$cluster==x&res$avg_log2FC>0,"gene"]
  gene_down <- res[res$cluster==x&res$avg_log2FC<0,"gene"]
  
  trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_up <- rbind(res_up,data_map)
  }
  
  trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu',
                     pvalueCutoff = 0.05, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_down <- rbind(res_down,data_map)
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up")

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down")

p3 <- ggarrange(p1,p2,ncol = 2,common.legend = T,legend = "right")
ggsave("KEGG_Neu_7dpi vs 4dpi.pdf",p3,width=12,height=12)

#################NK cells########################
total <- readRDS("total_final.rds")

total_NK <- subset(total,subset = cluster_name_slim %in% c("NK"))

data.features <- row.names(total_NK)
IG_genes = c(grep("^Igkv", data.features, v=T),grep("^Ighv",data.features,v=T),grep("^Iglv", data.features, v=T))
TR_genes = c(grep("^Trav", data.features, v=T),grep("^Trbv",data.features,v=T),grep("^Traj", data.features, v=T),grep("^Trbj", data.features, v=T))
RB_genes = c(grep("^Rp[0-9]", data.features, v=T),grep("^Rps", data.features, v=T),grep("^Rpl", data.features, v=T))
CC_genes = c(cc.genes$s.genes,cc.genes$g2m.genes) %>% tolower() %>% capitalize()
Remove = c(IG_genes,TR_genes,RB_genes,CC_genes,"Malat1")

total_NK <- subset(total_NK,features = setdiff(data.features,Remove))

total_NK <- FindVariableFeatures(total_NK)
total_NK <- ScaleData(total_NK)

total_NK <- RunPCA(total_NK, verbose = FALSE)
total_NK@meta.data$sample <- as.character(total_NK@meta.data$sample) %>% as.factor()
total_NK <- RunHarmony(total_NK,group.by.vars="sample",plot_convergence = TRUE)
total_NK <- RunUMAP(total_NK,reduction = "harmony", dims = 1:20)
total_NK <- FindNeighbors(total_NK,reduction = "harmony", dims = 1:20)
total_NK <- FindClusters(total_NK, resolution = 0.5)

DimPlot(total_NK,label = T,raster = F,group.by = "RNA_snn_res.0.5")

Idents(total_NK) <- "RNA_snn_res.0.5"

marker <- c("CD3D","CD3E","CD3G","NCAM1","FCGR3",
            "NKG7","KLRD1","GNLY",
            "CCR7","IL7R","SELL","CSF2","CXCR3","IL2RB","KLRC1","IFNG", #CD56 bright
            "CX3CR1","CXCR1","ITGB2","KLRG1","PRF1", #CD56 dim
            "ICAM1","NCR2","NCR3","ITGA1","CD69","EOMES","TBX21", #trNK
            "NCR1","B3GAT1","KLRC2","LILRB1")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_NK, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

total_NK.markers <- FindAllMarkers(total_NK, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_NK.markers,file = "total_NK.markers.csv")

test.markers <- FindMarkers(total_NK,ident.1 = c(0,1,2,3,4), min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")


total_NK <- subset(total_NK,subset = RNA_snn_res.0.5 %in% setdiff(unique(total_NK$RNA_snn_res.0.5),c(3)))

cluster_name <- plyr::mapvalues(x = total_NK$RNA_snn_res.0.5, from = 0:7, to = c("clu0__NK_Ifng-","clu1__NK_Ifng+","clu2__NK_Ifng-","clu3__NK_Icam1","clu4__NK_Ifng+","clu5__Remove",
                                                                                 "clu6__NK_Il7r","clu7__NK_Tgfb1"))
total_NK <- AddMetaData( object = total_NK, metadata = cluster_name, col.name = "cluster_name")
cluster_name_slim <- unlist(lapply(strsplit(as.character(cluster_name), "__"),function(input){input[2]}))
total_NK <- AddMetaData( object = total_NK, metadata = cluster_name_slim, col.name = "cluster_name_slim")

total_NK <- subset(total_NK,subset = cluster_name_slim != "Remove")


DimPlot(total_NK,label = T)

cell_type_cols <- brewer.pal(6, "Set3")[-2]
total_NK$cluster_name_slim <- factor(total_NK$cluster_name_slim,
                                     levels = c('NK_Il7r',"NK_Ifng-","NK_Ifng+","NK_Icam1","NK_Tgfb1"))
Idents(total_NK) <- "cluster_name_slim"
p1 <- DimPlot(total_NK, reduction = "umap",cols = cell_type_cols,split.by = NULL, label=T, pt.size=0.2, label.size=5,raster = F)+
  theme(axis.line = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.title = element_blank(),
        legend.text = element_blank(),
        legend.spacing.y = unit(1.95, 'cm'))+
  guides(color = guide_legend(override.aes = list(size = 5),byrow = T)) 

markers3 <- c("Nkg7","Prf1","Klrb1a","Il7r","Cxcr6","Gpr183","Tinf2","Crem","Fosl2","Ifng","S1pr5","Hspa1b","Icam1","Nfkbid","Tnfrsf9","Tgfb1","Stat1","Ctla2a")
total_NK$cluster_name_slim <- factor(total_NK$cluster_name_slim,
                                     levels = rev(levels(total_NK$cluster_name_slim)))
Idents(total_NK) <- "cluster_name_slim"

p2 <- DotPlot(total_NK, features = unique(markers3), cols = "RdYlBu", dot.scale = 6)  + 
  theme(axis.text.x = element_text(size=14),axis.text.y = element_text(size=16), axis.title=element_blank(),
        legend.title = element_text(size = 16),legend.text = element_text(size=16))+ 
  RotatedAxis()

pdf("Dimplot_dotplot_NK.pdf",width = 18,height = 6)
ggdraw() + draw_plot(p1,x=0,y=0.22,width = 0.3,height = 0.78)+
  draw_plot(p2,x=0.3,y=0,width = 0.7,height = 1)
dev.off()

#################Cell proportion (NK cell)####################

cell.prop <- table(total_NK$cluster_name_slim,total_NK$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_NK$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

p <- ggplot(cell.prop,aes(x=cell,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0),limits = c(0,70)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 12,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~group,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)")

ggsave("Cell_proportion_bar_NK.pdf",p,width = 15,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "Wilcox_test_for_NK_proportion.csv")

#################Differential expressed genes (NK cell)####################
total_NK <- readRDS("total_NK.rds")

cell_slim_condition <- factor(paste(total_NK@meta.data$cluster_name_slim,total_NK@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_NK@meta.data$cluster_name_slim),3),rep(unique(total_NK@meta.data$group),each=5),sep="_"))

total_NK <- AddMetaData( object = total_NK, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_NK) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_NK$cluster_name_slim)

data.features <- row.names(total_NK)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_NK <- subset(total_NK,features = keep_genes)

i = 1
for(x in cluster1){
  print(x)
  diff_res <- diffExp(total_NK,paste0(x,"_4dpi"),paste0(x,"_0dpi"))
  diff_res <- diff_res[diff_res$p_val_adj<0.05,]
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

write.csv(res,file = "DEG_NK_4dpi vs 0dpi.csv")

#enrichment analysis
library(org.Mm.eg.db)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up
for(x in cluster1){
  gene_up <- res[res$cluster==x&res$avg_log2FC>0,"gene"]
  gene_down <- res[res$cluster==x&res$avg_log2FC<0,"gene"]
  
  trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_up <- rbind(res_up,data_map)
  }
  
  trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu',
                     pvalueCutoff = 0.05, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_down <- rbind(res_down,data_map)
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up")

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down")

p3 <- ggarrange(p1,p2,ncol = 2,common.legend = T,legend = "right")
ggsave("KEGG_NK_4dpi vs 0dpi.pdf",p3,width=12,height=12)

#################TNF/IFN related genes###################
total_NK <- readRDS("total_NK.rds")
markers1 <- c("Stat1","Isg15","Gzmb","Gzmk","Prf1","Ifng")

m_df_hallmark <- msigdbr(species = "Mus musculus", category = "H")
m_df_hallmark <- m_df_hallmark %>% split(x = .$gene_symbol, f = .$gs_name)

markers2 <- c(m_df_hallmark$HALLMARK_TNFA_SIGNALING_VIA_NFKB,m_df_hallmark$HALLMARK_INTERFERON_ALPHA_RESPONSE,m_df_hallmark$HALLMARK_INTERFERON_GAMMA_RESPONSE) %>% unique()

DEG_NK_4_0 <- read.csv("DEG_NK_4dpi vs 0dpi.csv",row.names = 1)
DEG_NK_7_4 <- read.csv("DEG_NK_7dpi vs 4dpi.csv",row.names = 1)
DEG_NK_4_0 <- DEG_NK_4_0[DEG_NK_4_0$avg_log2FC>1|DEG_NK_4_0$avg_log2FC<(-1),]
DEG_NK_7_4 <- DEG_NK_7_4[DEG_NK_7_4$avg_log2FC>1|DEG_NK_7_4$avg_log2FC<(-1),]

markers2 <- intersect(markers2, unique(c(DEG_NK_4_0$gene,DEG_NK_7_4$gene)))

cell_slim_condition <- factor(paste(total_NK@meta.data$cluster_name_slim,total_NK@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_NK@meta.data$cluster_name_slim),each=3),rep(unique(total_NK@meta.data$group),5),sep="_"))

total_NK <- AddMetaData( object = total_NK, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_NK) <- "cell_slim_condition"

pdf("Dotplot_NK_IFN_TNF.pdf",width = 8,height = 6)
DotPlot(total_NK,features = markers2,cols = "RdYlBu")+
  RotatedAxis()+
  theme(axis.title = element_blank())
dev.off()

pdf("Vlnplot_NK_IFN_TNF.pdf",width = 12,height = 8)
VlnPlot(total_NK,features = markers1,group.by = "cluster_name_slim",cols = cell_type_cols,pt.size = 0)+
  RotatedAxis()+
  theme(axis.title = element_blank())
dev.off()

#################Macrophages########################
total <- readRDS("total_final.rds")

total_Macro <- subset(total,subset = cluster_name_slim %in% c("Macrophage"))

data.features <- row.names(total_Macro)
IG_genes = c(grep("^Igkv", data.features, v=T),grep("^Ighv",data.features,v=T),grep("^Iglv", data.features, v=T))
TR_genes = c(grep("^Trav", data.features, v=T),grep("^Trbv",data.features,v=T),grep("^Traj", data.features, v=T),grep("^Trbj", data.features, v=T))
RB_genes = c(grep("^Rp[0-9]", data.features, v=T),grep("^Rps", data.features, v=T),grep("^Rpl", data.features, v=T))
CC_genes = c(cc.genes$s.genes,cc.genes$g2m.genes) %>% tolower() %>% capitalize()
Remove = c(IG_genes,TR_genes,RB_genes,CC_genes,"Malat1")

total_Macro <- subset(total_Macro,features = setdiff(data.features,Remove))

total_Macro <- FindVariableFeatures(total_Macro)
total_Macro <- ScaleData(total_Macro)

total_Macro <- RunPCA(total_Macro, verbose = FALSE)
total_Macro@meta.data$sample <- as.character(total_Macro@meta.data$sample) %>% as.factor()
total_Macro <- RunHarmony(total_Macro,group.by.vars="sample",plot_convergence = TRUE)
total_Macro <- RunUMAP(total_Macro,reduction = "harmony", dims = 1:20)
total_Macro <- FindNeighbors(total_Macro,reduction = "harmony", dims = 1:20)
total_Macro <- FindClusters(total_Macro, resolution = 0.5)

DimPlot(total_Macro,label = T,raster = F,group.by = "RNA_snn_res.0.5")

Idents(total_Macro) <- "RNA_snn_res.0.5"

marker <- c("CD68","LYZ","C1QA","APOE",
            "CD80","CD86","HLA-DRA","IL12A","IL12B","TNF","IL6","IL1B","CCR7","CXCL10","NOS2",
            "MRC1","CD163","SPP1","SIGLEC10","CD209","CLEC10A","IL10","TGFB1","TGFB2","IL4","IL13","ARG1","CHI3L1","RBP1","RETNLB")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_Macro, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

total_Macro.markers <- FindAllMarkers(total_Macro, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_Macro.markers,file = "total_Macro.markers.csv")

test.markers <- FindMarkers(total_Macro,ident.1 = c(0,1,2,3,4), min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")


total_Macro <- subset(total_Macro,subset = RNA_snn_res.0.5 %in% setdiff(unique(total_Macro$RNA_snn_res.0.5),c(5,7,10,11,12)))

cluster_name <- plyr::mapvalues(x = total_Macro$RNA_snn_res.0.5, from = 0:8, to = c("clu0__Macro_Tnf","clu1__Macro_Tnf","clu2__Macro_Tnf","clu3__Macro_Spp1","clu4__Macro_Spp1","clu5__Macro_Spp1",
                                                                                    "clu6__Macro_Slc8a1","clu7__Macro_Apoe","clu8__Macro_Clec1a"))
total_Macro <- AddMetaData( object = total_Macro, metadata = cluster_name, col.name = "cluster_name")
cluster_name_slim <- unlist(lapply(strsplit(as.character(cluster_name), "__"),function(input){input[2]}))
total_Macro <- AddMetaData( object = total_Macro, metadata = cluster_name_slim, col.name = "cluster_name_slim")

DimPlot(total_Macro,label = T)

cell_type_cols <- brewer.pal(6, "Set3")[-2]
total_Macro$cluster_name_slim <- factor(total_Macro$cluster_name_slim,
                                        levels = c('Macro_Tnf',"Macro_Spp1","Macro_Slc8a1","Macro_Apoe","Macro_Clec1a"))
Idents(total_Macro) <- "cluster_name_slim"
p1 <- DimPlot(total_Macro, reduction = "umap",cols = cell_type_cols,split.by = NULL, label=T, pt.size=0.2, label.size=5,raster = F)+
  theme(axis.line = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.title = element_blank(),
        legend.text = element_blank(),
        legend.spacing.y = unit(1.9, 'cm'))+
  guides(color = guide_legend(override.aes = list(size = 5),byrow = T)) 

markers3 <- c("Ear1","Ear2","Lpl","Tnf","Il1b","Cxcl1","Spp1","Txnip","Tsc22d3","Slc8a1","Slc7a11","Spred1","Apoe","Polr2a","Ifngr1","Clec1a","Lsmem1","Ifitm10")
total_Macro$cluster_name_slim <- factor(total_Macro$cluster_name_slim,
                                        levels = rev(levels(total_Macro$cluster_name_slim)))
Idents(total_Macro) <- "cluster_name_slim"

p2 <- DotPlot(total_Macro, features = unique(markers3), cols = "RdYlBu", dot.scale = 6)  + 
  theme(axis.text.x = element_text(size=14),axis.text.y = element_text(size=16), axis.title=element_blank(),
        legend.title = element_text(size = 16),legend.text = element_text(size=16))+ 
  RotatedAxis()

pdf("Dimplot_dotplot_Macro.pdf",width = 18,height = 6)
ggdraw() + draw_plot(p1,x=0,y=0.22,width = 0.3,height = 0.78)+
  draw_plot(p2,x=0.3,y=0,width = 0.7,height = 1)
dev.off()

#################Cell proportion (Macrophage)####################

cell.prop <- table(total_Macro$cluster_name_slim,total_Macro$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_Macro$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

p <- ggplot(cell.prop,aes(x=cell,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0),limits = c(0,70)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 12,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~group,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)")

ggsave("Cell_proportion_bar_Macro.pdf",p,width = 15,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "Wilcox_test_for_Macrophage_proportion.csv")

#################Differential expressed genes (Macrophage)####################
total_Macro <- readRDS("total_Macro.rds")

cell_slim_condition <- factor(paste(total_Macro@meta.data$cluster_name_slim,total_Macro@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_Macro@meta.data$cluster_name_slim),3),rep(unique(total_Macro@meta.data$group),each=5),sep="_"))

total_Macro <- AddMetaData( object = total_Macro, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_Macro) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_Macro$cluster_name_slim)

data.features <- row.names(total_Macro)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_Macro <- subset(total_Macro,features = keep_genes)

i = 1
for(x in cluster1){
  print(x)
  diff_res <- diffExp(total_Macro,paste0(x,"_7dpi"),paste0(x,"_4dpi"))
  diff_res <- diff_res[diff_res$p_val_adj<0.05,]
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

write.csv(res,file = "DEG_Macro_7dpi vs 4dpi.csv")

#enrichment analysis
library(org.Mm.eg.db)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up
for(x in cluster1){
  gene_up <- res[res$cluster==x&res$avg_log2FC>0,"gene"]
  gene_down <- res[res$cluster==x&res$avg_log2FC<0,"gene"]
  
  trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_up <- rbind(res_up,data_map)
  }
  
  trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu',
                     pvalueCutoff = 0.05, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_down <- rbind(res_down,data_map)
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up")

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down")

p3 <- ggarrange(p1,p2,ncol = 2,common.legend = T,legend = "right")
ggsave("KEGG_Macro_7dpi vs 4dpi.pdf",p3,width=12,height=12)

#################DC##########################
total <- readRDS("total_final.rds")

total_DC <- subset(total,subset = cluster_name_slim %in% c("DC","pDC"))

data.features <- row.names(total_DC)
IG_genes = c(grep("^Igkv", data.features, v=T),grep("^Ighv",data.features,v=T),grep("^Iglv", data.features, v=T))
TR_genes = c(grep("^Trav", data.features, v=T),grep("^Trbv",data.features,v=T),grep("^Traj", data.features, v=T),grep("^Trbj", data.features, v=T))
RB_genes = c(grep("^Rp[0-9]", data.features, v=T),grep("^Rps", data.features, v=T),grep("^Rpl", data.features, v=T))
CC_genes = c(cc.genes$s.genes,cc.genes$g2m.genes) %>% tolower() %>% capitalize()
Remove = c(IG_genes,TR_genes,RB_genes,CC_genes,"Malat1")

total_DC <- subset(total_DC,features = setdiff(data.features,Remove))

total_DC <- FindVariableFeatures(total_DC)
total_DC <- ScaleData(total_DC)

total_DC <- RunPCA(total_DC, verbose = FALSE)
total_DC@meta.data$sample <- as.character(total_DC@meta.data$sample) %>% as.factor()
total_DC <- RunHarmony(total_DC,group.by.vars="sample",plot_convergence = TRUE)
total_DC <- RunUMAP(total_DC,reduction = "harmony", dims = 1:20)
total_DC <- FindNeighbors(total_DC,reduction = "harmony", dims = 1:20)
total_DC <- FindClusters(total_DC, resolution = 0.5)

DimPlot(total_DC,label = T,raster = F,group.by = "RNA_snn_res.0.5")

Idents(total_DC) <- "RNA_snn_res.0.5"

marker <- c("Xcr1","Cadm1","Cd36","Itgae","Cd24a","Lilrb4","Itgax","H2-DMb1","Csf1r","Tnfsf12","Fscn1","Ccr7","Ccl22","Tnfrsf9","Sema7a","Stat4","Il12b")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_DC, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

total_DC.markers <- FindAllMarkers(total_DC, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_DC.markers,file = "total_DC.markers.csv")

clu9.markers <- FindMarkers(total_DC,ident.1 = 9,ident.2 = c(1,2), min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")

total_DC <- subset(total_DC,subset = RNA_snn_res.0.5 %in% setdiff(unique(total_DC$RNA_snn_res.0.5),c(3,5,6,7,9,13,14,15)))

cluster_name <- plyr::mapvalues(x = total_DC$RNA_snn_res.0.5, from = 0:11, to = c("clu0__cDC2","clu1__pDC","clu2__pDC","clu3__cDC1","clu4__cDC1","clu5__cDC2",
                                                                                  "clu6__cDC2","clu7__cDC2","clu8__cDC1","clu9__pDC","clu10__proliferDC",
                                                                                  "clu11__cDC1"))
total_DC <- AddMetaData( object = total_DC, metadata = cluster_name, col.name = "cluster_name")
cluster_name_slim <- unlist(lapply(strsplit(as.character(cluster_name), "__"),function(input){input[2]}))
total_DC <- AddMetaData( object = total_DC, metadata = cluster_name_slim, col.name = "cluster_name_slim")
Idents(total_DC) <- "cluster_name_slim"
DimPlot(total_DC,label = T)

cell_type_cols <- brewer.pal(5, "Set3")[-2]
total_DC$cluster_name_slim <- factor(total_DC$cluster_name_slim,
                                        levels = c('cDC1',"cDC2","proliferDC","pDC"))
Idents(total_DC) <- "cluster_name_slim"
p1 <- DimPlot(total_DC, reduction = "umap",cols = cell_type_cols,split.by = NULL, label=T, pt.size=0.2, label.size=5,raster = F)+
  theme(axis.line = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.title = element_blank(),
        legend.text = element_blank(),
        legend.spacing.y = unit(2.5, 'cm'))+
  guides(color = guide_legend(override.aes = list(size = 5),byrow = T)) 

markers3 <- c("Xcr1","Cd36","Itgae","Cd24a","Clec9a","Lilrb4a","H2-DMb1","Ifitm3","Csf1r","Tnfsf12","Stmn1","Pclaf","Mcm3","Mcm7","Ccna2","Klk1","Tcf4","Siglech","Ccr9","Mzb1")
total_DC$cluster_name_slim <- factor(total_DC$cluster_name_slim,
                                        levels = rev(levels(total_DC$cluster_name_slim)))
Idents(total_DC) <- "cluster_name_slim"

p2 <- DotPlot(total_DC, features = unique(markers3), cols = "RdYlBu", dot.scale = 6)  + 
  theme(axis.text.x = element_text(size=14),axis.text.y = element_text(size=16), axis.title=element_blank(),
        legend.title = element_text(size = 16),legend.text = element_text(size=16))+ 
  RotatedAxis()

pdf("Dimplot_dotplot_DC.pdf",width = 15,height = 6)
ggdraw() + draw_plot(p1,x=0,y=0.27,width = 0.3,height = 0.73)+
  draw_plot(p2,x=0.3,y=0,width = 0.7,height = 1)
dev.off()

#################Cell proportion (DC)####################

cell.prop <- table(total_DC$cluster_name_slim,total_DC$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_DC$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

cell_type_cols <- brewer.pal(5, "Set3")[-2]

p <- ggplot(cell.prop,aes(x=cell,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0),limits = c(0,70)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 12,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~group,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)")

ggsave("Cell_proportion_bar_DC.pdf",p,width = 15,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "Wilcox_test_for_DC_proportion.csv")

#################Differential expressed genes (DC)####################

cell_slim_condition <- factor(paste(total_DC@meta.data$cluster_name_slim,total_DC@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_DC@meta.data$cluster_name_slim),3),rep(unique(total_DC@meta.data$group),each=4),sep="_"))

total_DC <- AddMetaData( object = total_DC, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_DC) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_DC$cluster_name_slim)

data.features <- row.names(total_DC)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_DC <- subset(total_DC,features = keep_genes)

i = 1
for(x in cluster1){
  print(x)
  diff_res <- diffExp(total_DC,paste0(x,"_4dpi"),paste0(x,"_0dpi"))
  diff_res <- diff_res[diff_res$p_val_adj<0.05,]
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

#write.csv(res,file = "DEG_DC_4dpi vs 0dpi.csv")

#enrichment analysis
library(org.Mm.eg.db)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up
for(x in cluster1){
  gene_up <- res[res$cluster==x&res$avg_log2FC>0,"gene"]
  gene_down <- res[res$cluster==x&res$avg_log2FC<0,"gene"]
  
  trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_up <- rbind(res_up,data_map)
  }
  
  trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu',
                     pvalueCutoff = 0.05, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_down <- rbind(res_down,data_map)
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up")

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down")

p3 <- ggarrange(p1,p2,ncol = 2,common.legend = T,legend = "right")
ggsave("KEGG_DC_4dpi vs 0dpi.pdf",p3,width=12,height=12)

#################Antigen presenting genes##############
total_DC <- readRDS("total_DC.rds")

m_df_gobp <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")
m_df_gobp <- m_df_gobp %>% split(x = .$gene_symbol, f = .$gs_name)

markers1 <- m_df_gobp$GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION
markers1 <- markers1[grep("H2-",markers1)] %>% unique()

markers2 <- c("Irf8","Batf3","Id2","Nfil3","Irf4","Sirpa","Zeb2")


cell_slim_condition <- factor(paste(total_DC@meta.data$cluster_name_slim,total_DC@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_DC@meta.data$cluster_name_slim),each=3),rep(unique(total_DC@meta.data$group),4),sep="_"))

total_DC <- AddMetaData( object = total_DC, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_DC) <- "cell_slim_condition"

pdf("Dotplot_DC_activation.pdf",width = 6,height = 5)
DotPlot(total_DC,features = markers2,cols = "RdYlBu")+
  RotatedAxis()+
  theme(axis.title = element_blank())
dev.off()

pdf("Dotplot_DC_MHC.pdf",width = 8,height = 5)
DotPlot(total_DC,features = markers1,cols = "RdYlBu")+
  RotatedAxis()+
  theme(axis.title = element_blank())
dev.off()

###################SCENIC data preparetion#############
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(tidyr)

total_T <- readRDS("total_T.rds")
total_CD8T <- subset(total_T,subset = cluster_name_slim %in% c("CD8Tn","CD8Tcyto","ISG+ T"))

scenic_matrix <- t(as.matrix(total_CD8T@assays$RNA@counts))
write.csv(scenic_matrix,file = "scenic_count.csv")



###################CellChat########################
library(CellChat)

total_CD8T <- subset(total_T,subset = cluster_name_slim %in% c("CD8Tn","CD8Tcyto","ISG+ T"))

data_cellchat <- merge(total_CD8T,c(total_DC,total_Macro))

data.input <- as.matrix(data_cellchat@assays$RNA@data)
meta <- data_cellchat@meta.data

cell.use <- rownames(meta)[meta$group == "7dpi"]

data.input_2 <- data.input[, cell.use]
meta_2 = meta[cell.use, ]

cellchat <- createCellChat(object = data.input_2, meta = meta_2, group.by = "cluster_name_slim")
groupSize <- as.numeric(table(cellchat@idents))
CellChatDB <- CellChatDB.mouse
CellChatDB.use <- CellChatDB
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.mouse)
cellchat <- computeCommunProb(cellchat, raw.use = T,type = "truncatedMean",trim = 0.2,population.size = F)
cellchat <- filterCommunication(cellchat, min.cells = 10)
df.net <- subsetCommunication(cellchat)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

cellchat_7dpi <- cellchat


object.list <- list(dpi0 = cellchat_0dpi, dpi4 = cellchat_4dpi, dpi7 = cellchat_7dpi)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

p1 <- netVisual_bubble(cellchat,sources.use = c("cDC1","cDC2","proliferDC","pDC"),targets.use = c("CD8Tn","ISG+ T","CD8Tcyto"),comparison = c(1, 2),max.dataset = 2, thresh = 0.01, title.name = "Increased signaling in 4dpi",remove.isolate = T,color.text = c("#008000","#ff8000"))

p1 <- rankNet(cellchat,sources.use = c("cDC1","cDC2","proliferDC","pDC"),targets.use = c("CD8Tn","ISG+ T","CD8Tcyto"), mode = "comparison",measure = "weight", stacked = T, do.stat = TRUE,comparison = c(1,2),color.use = c("#008000","#ff8000"),title = "Outgoing pathway_Cancer_c1")


pathways.show <- c("MHC-I")

weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets

pdf("MHC-I_pathway_Macrophage.pdf",width = 12,height = 4)
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "chord", edge.weight.max = weight.max[1], edge.width.max = 15, signaling.name = paste(names(object.list)[i]," - ",pathways.show),sources.use = c("Macro_Apoe","Macro_Clec1a","Macro_Slc8a1","Macro_Spp1","Macro_Tnf"),targets.use = c("CD8Tn","ISG+ T","CD8Tcyto"))
}
dev.off()
#################Monocytes########################
total <- readRDS("total_final.rds")

total_Mono <- subset(total,subset = cluster_name_slim %in% c("Monocyte"))

data.features <- row.names(total_Mono)
IG_genes = c(grep("^Igkv", data.features, v=T),grep("^Ighv",data.features,v=T),grep("^Iglv", data.features, v=T))
TR_genes = c(grep("^Trav", data.features, v=T),grep("^Trbv",data.features,v=T),grep("^Traj", data.features, v=T),grep("^Trbj", data.features, v=T))
RB_genes = c(grep("^Rp[0-9]", data.features, v=T),grep("^Rps", data.features, v=T),grep("^Rpl", data.features, v=T))
CC_genes = c(cc.genes$s.genes,cc.genes$g2m.genes) %>% tolower() %>% capitalize()
Remove = c(IG_genes,TR_genes,RB_genes,CC_genes,"Malat1")

total_Mono <- subset(total_Mono,features = setdiff(data.features,Remove))

total_Mono <- FindVariableFeatures(total_Mono)
total_Mono <- ScaleData(total_Mono)

total_Mono <- RunPCA(total_Mono, verbose = FALSE)
total_Mono@meta.data$sample <- as.character(total_Mono@meta.data$sample) %>% as.factor()
total_Mono <- RunHarmony(total_Mono,group.by.vars="sample",plot_convergence = TRUE)
total_Mono <- RunUMAP(total_Mono,reduction = "harmony", dims = 1:20)
total_Mono <- FindNeighbors(total_Mono,reduction = "harmony", dims = 1:20)
total_Mono <- FindClusters(total_Mono, resolution = 0.5)

DimPlot(total_Mono,label = T,raster = F,group.by = "RNA_snn_res.0.5")

Idents(total_Mono) <- "RNA_snn_res.0.5"

marker <- c("Cd14","Ly6c1")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_Mono, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

#total_Mono <- subset(total_Mono,subset=RNA_snn_res.0.5 %in% c(0:3,5:7,9,10))

total_Mono.markers <- FindAllMarkers(total_Mono, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_Mono.markers,file = "total_Mono.markers.csv")

test.markers <- FindMarkers(total_Mono,ident.1 = 14, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")


total_Mono <- subset(total_Mono,subset = RNA_snn_res.0.5 %in% setdiff(unique(total_Mono$RNA_snn_res.0.5),c(8:10)))

cluster_name <- plyr::mapvalues(x = total_Mono$RNA_snn_res.0.5, from = 0:7, to = c("clu0__Mono_Fabp5","clu1__Mono_Cxcl3","clu2__Mono_Cd72","clu3__Mono_Sell","clu4__Mono_Ly6a","clu5__Mono_Cd300e",
                                                                                   "clu6__Mono_Fabp5","clu7__Mono_Cd72"))
total_Mono <- AddMetaData( object = total_Mono, metadata = cluster_name, col.name = "cluster_name")
cluster_name_slim <- unlist(lapply(strsplit(as.character(cluster_name), "__"),function(input){input[2]}))
total_Mono <- AddMetaData( object = total_Mono, metadata = cluster_name_slim, col.name = "cluster_name_slim")
Idents(total_Mono) <- "cluster_name_slim"
DimPlot(total_Mono,label = T)

cell_type_cols <- brewer.pal(7, "Set3")[-c(2)]
total_Mono$cluster_name_slim <- factor(total_Mono$cluster_name_slim,
                                       levels = c("Mono_Cxcl3","Mono_Fabp5","Mono_Ly6a","Mono_Cd72","Mono_Sell","Mono_Cd300e"))
Idents(total_Mono) <- "cluster_name_slim"

p1 <- DimPlot(total_Mono, reduction = "umap",cols = cell_type_cols,split.by = NULL, label=T, pt.size=0.2, label.size=5,raster = F)+
  theme(axis.line = element_blank(),axis.text = element_blank(),
        axis.ticks = element_blank(),axis.title = element_blank(),
        legend.text = element_blank(),
        legend.spacing.y = unit(1.55, 'cm'))+
  guides(color = guide_legend(override.aes = list(size = 5),byrow = T)) 

markers3 <- c("Cd14","Csf1r","Ifitm3","Cxcl3","Fpr1","Il18","Fabp5","Ccl7","Il6","Ly6a","Ms4a4c","Ccr5","Cd72","C1qb","C1qa","Sell","Thbs1","Ly6c2","Cd300e","Treml4","Cd300ld")
total_Mono$cluster_name_slim <- factor(total_Mono$cluster_name_slim,
                                       levels = rev(levels(total_Mono$cluster_name_slim)))
Idents(total_Mono) <- "cluster_name_slim"

p2 <- DotPlot(total_Mono, features = unique(markers3), cols = "RdYlBu", dot.scale = 6)  + 
  theme(axis.text.x = element_text(size=14),axis.text.y = element_text(size=16), axis.title=element_blank(),
        legend.title = element_text(size = 16),legend.text = element_text(size=16))+ 
  RotatedAxis()

pdf("Dimplot_dotplot_Mono.pdf",width = 18,height = 6)
ggdraw() + draw_plot(p1,x=0,y=0.22,width = 0.3,height = 0.78)+
  draw_plot(p2,x=0.3,y=0,width = 0.7,height = 1)
dev.off()

#################Cell proportion (Monocyte)####################

cell.prop <- table(total_Mono$cluster_name_slim,total_Mono$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_Mono$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

p <- ggplot(cell.prop,aes(x=cell,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0),limits = c(0,70)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 12,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~group,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)")

ggsave("Cell_proportion_bar_Mono.pdf",p,width = 15,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "Wilcox_test_for_Monocyte_proportion.csv")

#################Differential expressed genes (Monocyte)####################

cell_slim_condition <- factor(paste(total_Mono@meta.data$cluster_name_slim,total_Mono@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_Mono@meta.data$cluster_name_slim),3),rep(unique(total_Mono@meta.data$group),each=6),sep="_"))

total_Mono <- AddMetaData( object = total_Mono, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_Mono) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_Mono$cluster_name_slim)

data.features <- row.names(total_Mono)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_Mono <- subset(total_Mono,features = keep_genes)

i = 1
for(x in cluster1){
  print(x)
  diff_res <- diffExp(total_Mono,paste0(x,"_4dpi"),paste0(x,"_0dpi"))
  diff_res <- diff_res[diff_res$p_val_adj<0.05,]
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

write.csv(res,file = "DEG_Macro_4dpi vs 0dpi.csv")

#enrichment analysis
library(org.Mm.eg.db)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up
for(x in cluster1){
  gene_up <- res[res$cluster==x&res$avg_log2FC>0,"gene"]
  gene_down <- res[res$cluster==x&res$avg_log2FC<0,"gene"]
  
  trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_up <- rbind(res_up,data_map)
  }
  
  trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
  KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu',
                     pvalueCutoff = 0.05, qvalueCutoff = 1)
  if(!is.null(KEGG)){
    data_map <- KEGG@result
    data_map <- data_map[data_map$pvalue<0.05,c("Description","Count","pvalue")]
    data_map$cluster <- x
    if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
    res_down <- rbind(res_down,data_map)
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up")

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down")

p3 <- ggarrange(p1,p2,ncol = 2,common.legend = T,legend = "right")
ggsave("KEGG_Macro_4dpi vs 0dpi.pdf",p3,width=14,height=12)

saveRDS(total_Mono,file="total_Mono.rds")

#################CD8+ T cells###################

total_CD8T <- subset(total_T,subset = cluster_name_slim %in% c("CD8Tn","CD8Tcyto"))

total_CD8T <- FindVariableFeatures(total_CD8T)
total_CD8T <- ScaleData(total_CD8T)

total_CD8T <- RunPCA(total_CD8T, verbose = FALSE)
total_CD8T@meta.data$sample <- as.character(total_CD8T@meta.data$sample) %>% as.factor()
total_CD8T <- RunHarmony(total_CD8T,group.by.vars="sample",plot_convergence = TRUE)
total_CD8T <- RunUMAP(total_CD8T,reduction = "harmony", dims = 1:20)
total_CD8T <- FindNeighbors(total_CD8T,reduction = "harmony", dims = 1:20)
total_CD8T <- FindClusters(total_CD8T, resolution = 0.5)

DimPlot(total_CD8T,label = T,raster = F)

Idents(total_CD8T) <- "RNA_snn_res.0.5"

marker <- c("PTPRC","CD3D","CD8A","CD8B","CD4","CCR7","TRDV2","TRGV9","MKI67","STMN1","STAT4","RORA","NCAM1","FCGR3A","NKG7","MS4A1","CD79A","BANK1","MZB1","JCHAIN","IGHA1","CD68","LYZ","CD14","S100A8","S100A9")

marker <- c("CD3D","CD8A","CD8B","CD4","FOXP3","IL2RA","IL2RB","CCR7","LEF1","SELL","TCF7","CD27","CD28","S1PR1","IL7R","PRF1","GZMA","CCL5","GPR183","KLRG1","CX3CR1","FCGR3A","FGFBP2","GZMH","TBX21","EOMES","S1PR5","GZMK","CXCR4","CXCR3","CD44","CD6","XCL1","XCL2","MYADM","CAPG","RORA","NR4A1","CD69","ITGAE","ITGA1","ZFP683","CD160","KIR2DL4","TMIGD2","KLRC1","IKZF2","ENTPD1","HAVCR2","CXCL13","PDCD1","LAYN","TOX","IFNG","GZMB","MKI67","STMN1","SLC4A10","KLRB1","ZBTB16","NCR3","RORC","RORA")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_CD8T, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

qsave(total_CD8T,file = "total_CD8T.qs")

total_CD8T$cluster_name_slim <- ""
total_CD8T$cluster_name_slim[total_CD8T$RNA_snn_res.0.5 %in% c(0,1)] <- "CD8Tn_c1_Ccr7"
total_CD8T$cluster_name_slim[total_CD8T$RNA_snn_res.0.5==2] <- "CD8Tem_c2_Gzmk"
total_CD8T$cluster_name_slim[total_CD8T$RNA_snn_res.0.5==3] <- "CD8Tvm_c3_Isg15"
total_CD8T$cluster_name_slim[total_CD8T$RNA_snn_res.0.5==4] <- "CD8Teff_c4_Tbx21"
total_CD8T$cluster_name_slim[total_CD8T$RNA_snn_res.0.5==6] <- "CD8Trm_c5_Xcl1"
total_CD8T$cluster_name_slim[total_CD8T$RNA_snn_res.0.5 %in% c(5,7)] <- "Remove"

total_CD8T <- subset(total_CD8T,subset = cluster_name_slim != "Remove")
total_CD8T$cluster_name_slim <- factor(total_CD8T$cluster_name_slim,levels = c("CD8Tn_c1_Ccr7","CD8Tem_c2_Gzmk","CD8Tvm_c3_Isg15",
                                                                               "CD8Teff_c4_Tbx21","CD8Trm_c5_Xcl1"))
Idents(total_CD8T) <- "cluster_name_slim"

p <- DimPlot(total_CD8T,cols = brewer.pal(6,"Set2")[-2],pt.size = 1);p
ggsave("1.UMAP_CD8T.pdf",p,width = 8,height = 6)

VlnPlot(total_CD8T,features = c("Il12rb","Il18r1","Il15ra"))

total_CD8T.markers <- FindAllMarkers(total_CD8T, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_CD8T.markers,file = "total_CD8T.markers.csv")

top5 <- total_CD8T.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)

p <- DotPlot(total_CD8T,features = unique(top5$gene),cols = "RdYlBu")+
  coord_flip()+
  RotatedAxis()+
  theme(axis.title = element_blank());p

ggsave("2.Dotplot_CD8T.pdf",p,width = 5,height = 6)

#################Cell proportion (CD8T cell)####################

cell.prop <- table(total_CD8T$cluster_name_slim,total_CD8T$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_CD8T$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

cell_type_cols <- brewer.pal(6,"Set2")[-2]

p <- ggplot(cell.prop,aes(x=group,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 16,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.position = "none",
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~cell,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)");p

ggsave("3.Cell_proportion_bar_CD8Tcell.pdf",p,width = 7,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "3.Wilcox_test_for_CD8T_proportion.csv")

#################Differential expressed genes (CD8T cell)####################

cell_slim_condition <- factor(paste(total_CD8T@meta.data$cluster_name_slim,total_CD8T@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_CD8T@meta.data$cluster_name_slim),3),rep(unique(total_CD8T@meta.data$group),each=5),sep="_"))

total_CD8T <- AddMetaData( object = total_CD8T, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_CD8T) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_CD8T$cluster_name_slim)

data.features <- row.names(total_CD8T)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_CD8T <- subset(total_CD8T,features = keep_genes)

library(SingleCellExperiment)
library(scuttle)
library(Matrix.utils)
library(IOBR)
library(DESeq2)
library(sva)
library(UpSetR)

#pseudo-bulk

pseudoBulk <- function(total){
  count <- total@assays$RNA@counts %>% as.data.frame()
  pesudo_metadata <- total@meta.data
  pesudo_metadata$sample_id <- factor(total$sample)
  
  sce_bulk <- SingleCellExperiment(assay = list(counts = count),
                                   colData = pesudo_metadata)
  
  group <- colData(sce_bulk)[,c("sample_id")]
  pb <- aggregate.Matrix(t(counts(sce_bulk)), 
                         groupings = group, fun = "sum")
  
  pb_t <- t(pb) %>% as.matrix()
  
  return(pb_t)
}

for(x in levels(total_CD8T$cluster_name_slim)){
  
  data <- subset(total_CD8T,subset = cluster_name_slim == x)
  
  pb2 <- pseudoBulk(data)
  
  qsave(pb2,file = paste0("DEG_",x,".qs"))
}

meta <- total_CD8T@meta.data[,c("sample","group")] %>% distinct()
row.names(meta) <- meta$sample

group1 <- "0dpi"
group2 <- "7dpi"

label <- paste(group2,group1,sep = "_")

dir.create(label)

for(x in levels(total_CD8T$cluster_name_slim)){
  
  pb2 <- qread(paste0("DEG_",x,".qs"))
  
  meta_sub <- meta[colnames(pb2),]
  
  index1 <- meta_sub[meta_sub$group==group1,"sample"]
  index2 <- meta_sub[meta_sub$group==group2,"sample"]
  
  pb2_sub1 <- pb2[,index1]
  pb2_sub2 <- pb2[,index2]
  
  adjusted_counts <- cbind(pb2_sub1,pb2_sub2)
  meta_sub <- meta_sub[colnames(adjusted_counts),]

  dds <- DESeqDataSetFromMatrix(countData=adjusted_counts,colData=meta_sub,design=~group)
  dds <- DESeq(dds)
  
  DEG <- results(dds) %>% as.data.frame() %>% na.omit()
  
  write.csv(DEG,file = paste0(label,"/DEG_",x,".csv"),row.names = T,col.names = T)
  
}

#UpSetR

res_up <- list()
res_down <- list()

i=1
for(x in levels(total_CD8T$cluster_name_slim)){
  print(x)
  diff_res <- read.csv(paste0(label,"/DEG_",x,".csv"),row.names = 1,header = T)
  diff_res <- na.omit(diff_res)
  diff_gene <- diff_res[diff_res$padj<0.05,]
  diff_gene <- diff_gene[order(diff_gene$log2FoldChange,decreasing = T),]
  
  diff_gene$change[diff_gene$log2FoldChange>1] <- "Up"
  diff_gene$change[diff_gene$log2FoldChange<(-1)] <- "Down"
  
  diff_gene <- na.omit(diff_gene)
  
  res_up[[i]] <- row.names(diff_gene[diff_gene$change=="Up",])
  names(res_up)[i] <- x
  
  res_down[[i]] <- row.names(diff_gene[diff_gene$change=="Down",])
  names(res_down)[i] <- x
  
  i=i+1
}

up <- table(unlist(lapply(res_up, unique)))
up_remove <- names(up[up > 4])

down <- table(unlist(lapply(res_down, unique)))
down_remove <- names(down[down > 4])

res_up <- lapply(res_up,FUN = function(x){x = setdiff(x,up_remove)})
res_down <- lapply(res_down,FUN = function(x){x = setdiff(x,down_remove)})


pdf(paste0("4.Bar_DEGs_CD8T_",label,"_up.pdf"),width = 5,height = 4)
upset(fromList(res_up),order.by = "freq",main.bar.color = "firebrick",nsets = 12,nintersects = 10,
      sets.bar.color = "black",sets.x.label = "DEGs number",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(1.5, 1.3, 1.5, 1.3, 1.3, 1.5))
dev.off()

pdf(paste0("4.Bar_DEGs_CD8T_",label,"_down.pdf"),width = 5,height = 4)
upset(fromList(res_down),order.by = "freq",main.bar.color = "steelblue",nsets = 13,nintersects = 10,
      sets.bar.color = "black",sets.x.label = "DEGs number",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(1.5, 1.3, 1.5, 1.3, 1.3, 1.5))
dev.off()


#enrichment analysis
library(org.Mm.eg.db)

group1 <- "0dpi"
group2 <- "4dpi"

label <- paste(group2,group1,sep = "_")

i = 1
for(x in levels(total_CD8T$cluster_name_slim)){
  print(x)
  diff_res <- read.csv(paste0("CD8T/",label,"/DEG_",x,".csv"),row.names = 1,header = T)
  diff_res <- filter(diff_res,padj<0.05,abs(diff_res$log2FoldChange)>1)
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up

for(x in levels(total_CD8T$cluster_name_slim)){
  print(x)
  
  gene_up <- res[res$cluster==x&res$log2FoldChange>0,"gene"]
  gene_down <- res[res$cluster==x&res$log2FoldChange<0,"gene"]
  
  if(length(gene_up)>10){
    print("up")
    trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
    #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
    GOBP <- enrichGO(gene = trans$SYMBOL,keyType = 'SYMBOL',OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    if(!is.null(GOBP)){
      data_map <- GOBP@result
      write.csv(data_map,file = paste0("CD8T/",label,"/Enrich_Up_",x,".csv"),row.names = T,col.names = T)
      data_map <- data_map[data_map$Count>2,c("Description","Count","pvalue")]
      if(nrow(data_map)>0){
        data_map$cluster <- x
        if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
        res_up <- rbind(res_up,data_map)
      }
    }
  }
  
  if(length(gene_down)>10){
    print("down")
    trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
    #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 0.05, qvalueCutoff = 1)
    GOBP <- enrichGO(gene = trans$ENTREZID,OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    if(!is.null(GOBP)){
      data_map <- GOBP@result
      write.csv(data_map,file = paste0("CD8T/",label,"/Enrich_Down_",x,".csv"),row.names = T,col.names = T)
      data_map <- data_map[data_map$Count>2,c("Description","Count","pvalue")]
      if(nrow(data_map)>0){
        data_map$cluster <- x
        if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
        res_down <- rbind(res_down,data_map)
      }
    }
  }
}

res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$cluster <- factor(res_up$cluster,levels = levels(total_CD8T$cluster_name_slim))
res_up$cluster <- droplevels(res_up$cluster)

res_down$cluster <- factor(res_down$cluster,levels = levels(total_CD8T$cluster_name_slim))
res_down$cluster <- droplevels(res_down$cluster)

#res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
#res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

res_up$Description <- factor(res_up$Description,levels = unique(res_up$Description))
res_down$Description <- factor(res_down$Description,levels = unique(res_down$Description))

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up");p1

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down");p2

ggsave(paste0("5.GOBP_CD8T_",label,"_up.pdf"),p1,width=6,height=6)
ggsave(paste0("5.GOBP_CD8T_",label,"_down.pdf"),p2,width=5,height=6)

############################Markers expression###################################

#activation marker

p <- FeaturePlot(total_CD8T,features = c("Cd44","Cd69"),cols = c("lightgrey","firebrick"),order = T,split.by = "group",pt.size = 0.5)
ggsave("6.ActivationMarker_CD8T.pdf",p,width = 12,height = 6)


library("GSVA")
library("msigdbr")
library(stringr)

m_df_gobp <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")
m_df_gobp <- m_df_gobp %>% split(x = .$gene_symbol, f = .$gs_name)

list <- read.table("Costimulation.txt",header = F)

m_df_gobp_2 <- list(TCRsignaling = m_df_gobp$GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY,
                    Costimulation = list$V1)

total_CD8T <- AddModuleScore(total_CD8T,features = m_df_gobp_2,name = "Path")

total_CD8T$Path1 <- scale(total_CD8T$Path1)
total_CD8T$Path2 <- scale(total_CD8T$Path2)

p <- FeaturePlot(total_CD8T,features = c("Path1","Path2"),
                 cols = c("lightgrey","firebrick"),order = T,
                 split.by = "group",pt.size = 0.5,min.cutoff = -1);p
ggsave("6.TCRandCostimu_CD8T.pdf",p,width = 12,height = 6)

p <- FeaturePlot(total_CD8T,features = c("Il2ra","Il2rb","Ifnar1","Ifnar2",
                                         "Il12rb1","Il12rb2","Il21r","Il15ra",
                                         "Il18r1"),
                 cols = c("lightgrey","firebrick"),order = T,ncol = 3,
                 split.by = "group",pt.size = 0.5);p
ggsave("6.ActivationCytokine_CD8T.pdf",p,width = 12,height = 27)

p <- FeaturePlot(total_CD8T,features = c("Gzma","Gzmb","Gzmh","Gzmk",
                                         "Prf1","Fasl","Gnly","Tnf",
                                         "Ifng"),
                 cols = c("lightgrey","firebrick"),order = T,
                 split.by = "group",pt.size = 0.5);p
ggsave("7.Cytotoxic_CD8T.pdf",p,width = 10,height = 21)

#cytokine

cytokine <- c("IL1A","IL1B","IL1RN","IL18","IL2","IL4","IL7","IL9","IL13","IL15","IL3",
              "IL5","CSF2","IL6","IL11","CSF3","IL12A","IL12B","LIF","OSM","IL10","IL20","TXLNA",
              "IL16","IL17A","IL17B","IFNA1","IFNB1","IFNG","CD40LG","LTB","TNF","TNFSF9","TNFSF13",
              "CD70","TNFSF8","FASLG","TNFSF18","TNFSF14","TNFSF4","TNFSF13B","TNFSF10",
              "TNFSF12","TNFSF11","TGFB1","TGFB2","TGFB3","EPO","TPO","FLT3LG","KITLG",
              "CSF1","MST1")

cytokine <- tolower(cytokine) %>% capitalize()

exp <- FetchData(total_CD8T,vars = cytokine)
exp <- exp[,colnames(exp)[!str_detect(colnames(exp),pattern = "rna")]]
total_CD8T[["cytokine"]] <- CreateAssayObject(t(exp))

matrix <- AverageExpression(total_CD8T,assays = "cytokine",group.by = "cell_slim_condition") %>% as.data.frame()

anno_col <- data.frame(Group = rep(levels(total_CD8T$group),each=5),
                       Cell = rep(levels(total_CD8T$cluster_name_slim),3),
                       row.names = colnames(matrix))

anno_col$Cell <- factor(anno_col$Cell,levels = levels(total_CD8T$cluster_name_slim))
anno_col <- anno_col[order(anno_col$Cell),]

matrix <- matrix[,row.names(anno_col)]
matrix <- matrix[rowSums(matrix != 0) > 0, ]

index1 <- brewer.pal(6,"Set2")[-2]
names(index1) <- levels(total_CD8T$cluster_name_slim)

index2 <- brewer.pal(3,"Set1") %>% rev()
names(index2) <- c("0dpi","4dpi","7dpi")

anno_color <- list(Cell = index1,
                   Group = index2)

bk <- seq(-2,2,by=0.01)

pheatmap::pheatmap(matrix,scale = "row",
                   cluster_rows = T,
                   cluster_cols = F,
                   color = colorRampPalette(c("steelblue","white","chocolate1"))(length(bk)),
                   #legend_breaks=seq(-2,2,1),breaks=bk,
                   annotation_col = anno_col,
                   annotation_colors = anno_color,
                   #display_numbers = test,
                   #fontsize_number = 12,
                   show_colnames = F,
                   gaps_col = seq(3,15,3),
                   treeheight_row = 20,
                   width = 12,height = 12,
                   cellwidth = 16,cellheight = 12,
                   fontsize_row = 14,
                   filename = "10.IFN_heatmap_CD8T.pdf")

#cytokine receptor

library(CellChat)
lrdb <- CellChatDB.mouse$interaction

receptor <- lrdb[lrdb$ligand %in% cytokine, ]$receptor %>% unique()
receptor <- unlist(strsplit(receptor, "_")) %>% unique()
receptor <- tolower(receptor) %>% capitalize()
receptor[26] <- "Il11r1"
receptor[27] <- "Il11r2"
receptor <- unique(receptor)
receptor <- setdiff(receptor,"Cd4")

exp <- FetchData(total_CD8T,vars = receptor)
exp <- exp[,colnames(exp)[!str_detect(colnames(exp),pattern = "rna")]]
total_CD8T[["receptor"]] <- CreateAssayObject(t(exp))

matrix <- AverageExpression(total_CD8T,assays = "receptor",group.by = "cell_slim_condition") %>% as.data.frame()

#Interferon

m_df_gobp_2 <- m_df_gobp[str_detect(names(m_df_gobp),"INTERFERON")]

DefaultAssay(total_CD8T) <- "RNA"
total_CD8T <- AddModuleScore(total_CD8T,features = m_df_gobp_2)
index <- paste0("Cluster",1:29)
matrix <- total_CD8T@meta.data[,index] %>% t()
row.names(matrix) <- names(m_df_gobp_2) 

total_CD8T[["IFNpath"]] <- CreateAssayObject(matrix)
DefaultAssay(total_CD8T) <- "IFNpath"

matrix <- AverageExpression(total_CD8T,assays = "IFNpath",group.by = "cell_slim_condition") %>% as.data.frame()

row.names(matrix) <- gsub("GOBP-","",row.names(matrix)) %>% 
  gsub("-"," ",.) %>% tolower() %>% capitalize()

row.names(matrix) <- gsub("type iii","type III",row.names(matrix)) %>% gsub("type ii","type II",.) %>% gsub("type i","type I",.) %>% 
  gsub("Type iii","Type III",.) %>% gsub("Type ii","Type II",.) %>% gsub("Type i","Type I",.)

IFN_path <- data.frame(Pathway = names(m_df_gobp_2),
                       Gene = sapply(m_df_gobp_2, paste, collapse = ","))

write.csv(IFN_path,file = "10.IFN_Pathway.csv",row.names = F)

#################SCENIC (CD8T cell)###############
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(tidyr)
library(data.table)
library(stringr)

total_CD8T <- qread("total_CD8T.qs")

scenic_matrix <- t(as.matrix(total_CD8T@assays$RNA@counts))
scenic_matrix <- scenic_matrix[,!str_detect(colnames(scenic_matrix),"\\.")]
scenic_matrix <- as.data.frame(scenic_matrix)
fwrite(scenic_matrix,file = "./SCENIC/scenic_count.csv",row.names = T,col.names = T)

sce_SCENIC <- open_loom("./SCENIC/sce_SCENIC.loom")
exprMat <- get_dgem(sce_SCENIC)
exprMat_log <- log2(exprMat+1)
regulons_incidMat <- get_regulons(sce_SCENIC, column.attr.name="Regulons")
regulons <- regulonsToGeneLists(regulons_incidMat)
regulonAUC <- get_regulons_AUC(sce_SCENIC, column.attr.name='RegulonsAUC')
regulonAucThresholds <- get_regulon_thresholds(sce_SCENIC)

cellTypes <- data.frame(type=paste(total_CD8T@meta.data$cluster_name_slim,total_CD8T@meta.data$group,sep = "-"),
                        index=row.names(total_CD8T@meta.data),
                        group=total_CD8T@meta.data$group,
                        cluster=total_CD8T$cluster_name_slim,
                        row.names=row.names(total_CD8T@meta.data))

top <- function(x){
  name <- order(x,decreasing = T)
  name <- name[1:5]
  return(row.names(rss)[name])
}

AUC <- getAUC(regulonAUC)

AUC <- AUC[,colnames(total_CD8T)]

total_CD8T[["Regulon"]] <- CreateAssayObject(AUC)
DefaultAssay(total_CD8T) <- "Regulon"

#Differentially expressed regulons
cell_slim_condition <- factor(paste(total_CD8T@meta.data$cluster_name_slim,total_CD8T@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_CD8T@meta.data$cluster_name_slim),3),rep(unique(total_CD8T@meta.data$group),each=6),sep="_"))

total_CD8T <- AddMetaData( object = total_CD8T, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_CD8T) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_CD8T$cluster_name_slim)

i = 1

list <- list(c("4dpi","0dpi"),c("7dpi","0dpi"),c("7dpi","4dpi"))

for(y in 1:length(list)){
  for(x in cluster1){
    print(x)
    diff_res <- diffExp(total_CD8T,paste0(x,"_",list[[y]][1]),paste0(x,"_",list[[y]][2]))
    diff_res <- diff_res[diff_res$p_val_adj<0.05,]
    if(nrow(diff_res>0)){
      diff_res$cluster <- x
      diff_res$gene <- row.names(diff_res)
      diff_res$comapre <- paste0(list[[y]][1],"_",list[[y]][2])
      if(i==1){
        res <- diff_res
      }else{
        res <- rbind(res,diff_res)
      }
      i=i+1
    }
  }
}
res <- na.omit(res)

regulon <- unique(res$gene)

matrix <- AverageExpression(total_CD8T,assays = "Regulon",features = regulon,
                            group.by = "cell_slim_condition") %>% 
  as.data.frame()

anno_col <- data.frame(Group = rep(levels(total_CD8T$group),each=6),
                       Cell = rep(levels(total_CD8T$cluster_name_slim),3),
                       row.names = colnames(matrix))

anno_col$Cell <- factor(anno_col$Cell,levels = levels(total_CD8T$cluster_name_slim))
anno_col <- anno_col[order(anno_col$Cell),]

matrix <- matrix[,row.names(anno_col)]
matrix <- matrix[rowSums(matrix != 0) > 0, ]

index1 <- brewer.pal(6,"Set2")
names(index1) <- levels(total_CD8T$cluster_name_slim)

index2 <- brewer.pal(3,"Set1") %>% rev()
names(index2) <- c("0dpi","4dpi","7dpi")

anno_color <- list(Cell = index1,
                   Group = index2)

label <- matrix
label[,] <- ""

for(i in 1:nrow(res)){
  if(res[i,"comapre"]=="4dpi_0dpi"){
    name <- gsub("_",".",res[i,"cluster"]) %>% paste0("Regulon.",.) %>% paste0(.,".4dpi")
    gene <- res[i,"gene"]
    label[gene,name] <- "*"
  }
  if(res[i,"comapre"]=="7dpi_0dpi"){
    name <- gsub("_",".",res[i,"cluster"]) %>% paste0("Regulon.",.) %>% paste0(.,".7dpi")
    gene <- res[i,"gene"]
    label[gene,name] <- "*"
  }
  if(res[i,"comapre"]=="7dpi_4dpi"){
    name <- gsub("_",".",res[i,"cluster"]) %>% paste0("Regulon.",.) %>% paste0(.,".7dpi")
    gene <- res[i,"gene"]
    label[gene,name] <- paste0(label[gene,name]," #")
  }
}

bk <- seq(-2,2,by=0.01)

pheatmap::pheatmap(matrix,scale = "row",
                   cluster_rows = T,
                   cluster_cols = F,
                   color = colorRampPalette(c("steelblue","white","chocolate1"))(length(bk)),
                   #legend_breaks=seq(-2,2,1),breaks=bk,
                   annotation_col = anno_col,
                   annotation_colors = anno_color,
                   display_numbers = label,
                   fontsize_number = 8,
                   show_colnames = F,
                   gaps_col = seq(3,15,3),
                   treeheight_row = 20,
                   width = 12,
                   cellwidth = 16,cellheight = 12,
                   fontsize_row = 14,
                   filename = "1J.Regulon_heatmap_CD8T.pdf")

#################TCR############################
library(scRepertoire)

sample_name <- total_CD8T$sample %>% unique()

list <- list()
i = 1
for(x in sample_name){
  list[[i]] <- read.csv(paste0("./TCR/",x,"_filtered_contig_annotations.csv"))
  names(list)[i] <- x
  i = i+1
}

combined <- combineTCR(list,samples = names(list),removeNA = F,filterMulti = T)

total_CD8T <- combineExpression(combined, total_CD8T, 
                                cloneCall="strict", 
                                group.by = "sample",
                                proportion = F,
                                cloneSize=c(Single=1, Small=5, Medium=20, Large=100, Hyperexpanded=500))

total_CD8T <- qread("total_CD8T.qs")

colorblind_vector <- colorRampPalette(c("#FF4B20", "#FFB433", 
                                        "#C6FDEC", "#7AC5FF", "#0348A6"))
pdf("11.TCR_UMAP.pdf",width = 12,height = 4)
DimPlot(total_CD8T, group.by = "cloneSize",split.by = "group",pt.size = 0.5) +
  scale_color_manual(values = colorblind_vector(5)[-3], na.value="grey")
dev.off()

TCR_mat <- table(total_CD8T$CTaa,total_CD8T$group) %>% as.data.frame.matrix()
index <- TCR_mat[order(TCR_mat$CD8Tvm_c4_Isg15,decreasing = T),] %>% .[1:10,] %>% row.names()

total_CD8T_sub <- subset(total_CD8T,subset = cluster_name_slim == "CD8Tvm_c4_Isg15")
clonalCompare(total_CD8T_sub,
              group.by = "group",
              cloneCall="aa", 
              graph = "alluvial")

p <- clonalScatter(total_CD8T, 
              cloneCall ="aa", 
              x.axis = "0dpi", 
              y.axis = "7dpi",
              dot.size = "total",
              group.by = "group",
              graph = "proportion")+
  theme(axis.title = element_text(colour = "black",size = 16),
        axis.text = element_text(colour = "black",size = 14));p
ggsave("11.TCR_overlap_0dpi_7dpi.pdf",width = 5.5,height = 4)

total_CD8T$TRB <- strsplit(total_CD8T$CTaa,split = "_") %>% lapply(.,function(x){x[2]}) %>% unlist()

ref <- read.table("MusMusculus_TCR_public.tsv",header = T,sep = "\t")
ref <- filter(ref,Gene == "TRB")
ref <- ref$CDR3 %>% unique()

#exact match

query <- unique(total_CD8T$TRB)

index <- intersect(query,ref)

#1 mismatch
library(stringdist)

match_indices <- amatch(query, 
                        ref, 
                        method = "lv", 
                        maxDist = 1)

index2 <- query[!is.na(match_indices)]

total_CD8T$index <- "Other"
total_CD8T$index[total_CD8T$TRB %in% index2] <- "Self-Antigen"

total_CD8T$index <- factor(total_CD8T$index,levels = c("Self-Antigen","Other"))

Idents(total_CD8T) <- "index"

total_CD8T_1 <- subset(total_CD8T,subset = group == "0dpi")
total_CD8T_2 <- subset(total_CD8T,subset = group == "4dpi")
total_CD8T_3 <- subset(total_CD8T,subset = group == "7dpi")

p1 <- Cluster_Highlight_Plot(total_CD8T_1, cluster_name = "Self-Antigen", 
                            highlight_color = "red",
                            background_color = "lightgray")+
  theme(legend.position = "none");p1
p2 <- Cluster_Highlight_Plot(total_CD8T_2, cluster_name = "Self-Antigen", 
                             highlight_color = "red",
                             background_color = "lightgray")+
  theme(legend.position = "none");p2
p3 <- Cluster_Highlight_Plot(total_CD8T_3, cluster_name = "Self-Antigen", 
                             highlight_color = "red",
                             background_color = "lightgray")+
  theme(legend.position = "none");p3

pdf("11.TCR_Self-Antigen.pdf",width = 12,height = 4)
p1|p2|p3
dev.off()

#################CD4+ T cells###################

total_CD4T <- subset(total_T,subset = cluster_name_slim %in% c("CD4Tn","CD4Tem","CD4Treg"))

total_CD4T <- FindVariableFeatures(total_CD4T)
total_CD4T <- ScaleData(total_CD4T)

total_CD4T <- RunPCA(total_CD4T, verbose = FALSE)
total_CD4T@meta.data$sample <- as.character(total_CD4T@meta.data$sample) %>% as.factor()
total_CD4T <- RunHarmony(total_CD4T,group.by.vars="sample",plot_convergence = TRUE)
total_CD4T <- RunUMAP(total_CD4T,reduction = "harmony", dims = 1:20)
total_CD4T <- FindNeighbors(total_CD4T,reduction = "harmony", dims = 1:20)
total_CD4T <- FindClusters(total_CD4T, resolution = 1)

DimPlot(total_CD4T,label = T,raster = F,group.by = "cluster_name_slim")

Idents(total_CD4T) <- "RNA_snn_res.0.5"

marker <- c("PTPRC","CD3D","CD8A","CD8B","CD4","CCR7","TRDV2","TRGV9","MKI67","STMN1","STAT4","RORA","NCAM1","FCGR3A","NKG7","MS4A1","CD79A","BANK1","MZB1","JCHAIN","IGHA1","CD68","LYZ","CD14","S100A8","S100A9")

marker <- c("CD3D","CD8A","CD8B","CD4","TBX21","GATA3","IL4","IL5","IL13","RORC","IL17A","FOXP3","IL2RA","CTLA4","IL2RB","CCR7","LEF1","SELL","TCF7","CD27","CD28","SLAMF6","S1PR1","IL7R","PRF1","GZMA","CCL5","GPR183","KLRG1","CX3CR1","FCGR3A","FGFBP2","GZMH","TBX21","EOMES","S1PR5","GZMK","CXCR4","CXCR3","CD44","CD6","XCL1","XCL2","MYADM","CAPG","RORA","NR4A1","CD69","ITGAE","ITGA1","ITGB1","ZFP683","CD160","KIR2DL4","TMIGD2","KLRC1","IKZF2","ENTPD1","HAVCR2","CXCL13","PDCD1","LAYN","TOX","IFNG","GZMB","MKI67","STMN1","SLC4A10","KLRB1","ZBTB16","NCR3","RORC","RORA")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_CD4T, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

total_CD4T.markers <- FindAllMarkers(total_CD4T, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_CD4T.markers,file = "total_CD4T.markers.csv")


qsave(total_CD4T,file = "total_CD4T.qs")

total_CD4T$cluster_name_slim <- "CD4Treg_c5_Foxp3"
total_CD4T$cluster_name_slim[total_CD4T$RNA_snn_res.0.5 %in% c(0,2,4,5)] <- "CD4Tn_c1_Ccr7"
total_CD4T$cluster_name_slim[total_CD4T$RNA_snn_res.1 %in% c(4,10)] <- "CD4Tem_c2_Slamf6"
total_CD4T$cluster_name_slim[total_CD4T$RNA_snn_res.1 %in% c(6)] <- "CD4Th1_c3_Pdcd1"
total_CD4T$cluster_name_slim[total_CD4T$RNA_snn_res.1 %in% c(9)] <- "CD4Th17_c4_Ccr6"

total_CD4T$cluster_name_slim <- factor(total_CD4T$cluster_name_slim,levels = c("CD4Tn_c1_Ccr7","CD4Tem_c2_Slamf6",
                                                                               "CD4Th1_c3_Pdcd1","CD4Th17_c4_Ccr6",
                                                                               "CD4Treg_c5_Foxp3"))
Idents(total_CD4T) <- "cluster_name_slim"

p <- DimPlot(total_CD4T,cols = brewer.pal(6,"Set3")[-2],pt.size = 1);p

ggsave("2A.UMAP_CD4T.pdf",p,width = 8,height = 6)

total_CD4T.markers <- FindAllMarkers(total_CD4T, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_CD4T.markers,file = "total_CD4T.markers.csv")

top5 <- total_CD4T.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)

gene <- unique(top5$gene)
gene <- c("Ccr7",gene[-1])
gene <- gsub("Bhlhe40","Pdcd1",gene)
gene <- gsub("Lgals1","Cxcr6",gene)

p <- DotPlot(total_CD4T,features = unique(top5$gene),cols = "RdYlBu")+
  coord_flip()+
  RotatedAxis()+
  theme(axis.title = element_blank());p

ggsave("2B.Dotplot_CD4T.pdf",p,width = 5,height = 6)

#################Cell proportion (CD4T cell)####################

cell.prop <- table(total_CD4T$cluster_name_slim,total_CD4T$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_CD4T$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

cell_type_cols <- brewer.pal(6,"Set3")[-2]

p <- ggplot(cell.prop,aes(x=group,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  #scale_y_continuous(expand = c(0,0),limits = c(0,60)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 16,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.position = "none",
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~cell,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)");p

ggsave("2C.Cell_proportion_bar_CD4Tcell.pdf",p,width = 7,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "2C.Wilcox_test_for_CD4T_proportion.csv")

#################Differential expressed genes (CD4T cell)####################

cell_slim_condition <- factor(paste(total_CD4T@meta.data$cluster_name_slim,total_CD4T@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_CD4T@meta.data$cluster_name_slim),3),rep(unique(total_CD4T@meta.data$group),each=5),sep="_"))

total_CD4T <- AddMetaData( object = total_CD4T, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_CD4T) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_CD4T$cluster_name_slim)

data.features <- row.names(total_CD4T)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_CD4T <- subset(total_CD4T,features = keep_genes)

library(SingleCellExperiment)
library(scuttle)
library(Matrix.utils)
library(IOBR)
library(DESeq2)
library(sva)
library(UpSetR)

#pseudo-bulk

pseudoBulk <- function(total){
  count <- total@assays$RNA@counts %>% as.data.frame()
  pesudo_metadata <- total@meta.data
  pesudo_metadata$sample_id <- factor(total$sample)
  
  sce_bulk <- SingleCellExperiment(assay = list(counts = count),
                                   colData = pesudo_metadata)
  
  group <- colData(sce_bulk)[,c("sample_id")]
  pb <- aggregate.Matrix(t(counts(sce_bulk)), 
                         groupings = group, fun = "sum")
  
  pb_t <- t(pb) %>% as.matrix()
  
  return(pb_t)
}

for(x in levels(total_CD4T$cluster_name_slim)){
  
  data <- subset(total_CD4T,subset = cluster_name_slim == x)
  
  pb2 <- pseudoBulk(data)
  
  qsave(pb2,file = paste0("DEG_",x,".qs"))
}

meta <- total_CD4T@meta.data[,c("sample","group")] %>% distinct()
row.names(meta) <- meta$sample

group1 <- "4dpi"
group2 <- "7dpi"

label <- paste(group2,group1,sep = "_")

dir.create(label)

for(x in levels(total_CD4T$cluster_name_slim)){
  
  pb2 <- qread(paste0("DEG_",x,".qs"))
  
  meta_sub <- meta[colnames(pb2),]
  
  index1 <- meta_sub[meta_sub$group==group1,"sample"]
  index2 <- meta_sub[meta_sub$group==group2,"sample"]
  
  pb2_sub1 <- pb2[,index1]
  pb2_sub2 <- pb2[,index2]
  
  adjusted_counts <- cbind(pb2_sub1,pb2_sub2)
  meta_sub <- meta_sub[colnames(adjusted_counts),]
  
  dds <- DESeqDataSetFromMatrix(countData=adjusted_counts,colData=meta_sub,design=~group)
  dds <- DESeq(dds)
  
  DEG <- results(dds) %>% as.data.frame() %>% na.omit()
  
  write.csv(DEG,file = paste0(label,"/DEG_",x,".csv"),row.names = T,col.names = T)
  
}

#UpSetR

res_up <- list()
res_down <- list()

i=1
for(x in levels(total_CD4T$cluster_name_slim)){
  print(x)
  diff_res <- read.csv(paste0(label,"/DEG_",x,".csv"),row.names = 1,header = T)
  diff_res <- na.omit(diff_res)
  diff_gene <- diff_res[diff_res$padj<0.05,]
  diff_gene <- diff_gene[order(diff_gene$log2FoldChange,decreasing = T),]
  
  diff_gene$change[diff_gene$log2FoldChange>1] <- "Up"
  diff_gene$change[diff_gene$log2FoldChange<(-1)] <- "Down"
  
  diff_gene <- na.omit(diff_gene)
  
  res_up[[i]] <- row.names(diff_gene[diff_gene$change=="Up",])
  names(res_up)[i] <- x
  
  res_down[[i]] <- row.names(diff_gene[diff_gene$change=="Down",])
  names(res_down)[i] <- x
  
  i=i+1
}

up <- table(unlist(lapply(res_up, unique)))
up_remove <- names(up[up > 4])

down <- table(unlist(lapply(res_down, unique)))
down_remove <- names(down[down > 4])

res_up <- lapply(res_up,FUN = function(x){x = setdiff(x,up_remove)})
res_down <- lapply(res_down,FUN = function(x){x = setdiff(x,down_remove)})


pdf(paste0("2D.Bar_DEGs_CD4T_",label,"_up.pdf"),width = 5,height = 4)
upset(fromList(res_up),order.by = "freq",main.bar.color = "firebrick",nsets = 12,nintersects = 10,
      sets.bar.color = "black",sets.x.label = "DEGs number",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(1.5, 1.3, 1.5, 1.3, 1.3, 1.5))
dev.off()

pdf(paste0("2D.Bar_DEGs_CD4T_",label,"_down.pdf"),width = 5,height = 4)
upset(fromList(res_down),order.by = "freq",main.bar.color = "steelblue",nsets = 13,nintersects = 10,
      sets.bar.color = "black",sets.x.label = "DEGs number",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(1.5, 1.3, 1.5, 1.3, 1.3, 1.5))
dev.off()


#enrichment analysis
library(org.Mm.eg.db)

group1 <- "0dpi"
group2 <- "4dpi"

label <- paste(group2,group1,sep = "_")

i = 1
for(x in levels(total_CD4T$cluster_name_slim)){
  print(x)
  diff_res <- read.csv(paste0(label,"/DEG_",x,".csv"),row.names = 1,header = T)
  diff_res <- filter(diff_res,padj<0.05,abs(diff_res$log2FoldChange)>1)
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up

for(x in levels(total_CD4T$cluster_name_slim)){
  print(x)
  
  gene_up <- res[res$cluster==x&res$log2FoldChange>0,"gene"]
  gene_down <- res[res$cluster==x&res$log2FoldChange<0,"gene"]
  
  if(length(gene_up)>10){
    print("up")
    trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
    #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
    GOBP <- enrichGO(gene = trans$SYMBOL,keyType = 'SYMBOL',OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    if(!is.null(GOBP)){
      data_map <- GOBP@result
      write.csv(data_map,file = paste0(label,"/Enrich_Up_",x,".csv"),row.names = T,col.names = T)
      data_map <- data_map[data_map$Count>2,c("Description","Count","pvalue")]
      if(nrow(data_map)>0){
        data_map$cluster <- x
        if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
        res_up <- rbind(res_up,data_map)
      }
    }
  }
  
  if(length(gene_down)>10){
    print("down")
    trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
    #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 0.05, qvalueCutoff = 1)
    GOBP <- enrichGO(gene = trans$SYMBOL,keyType = 'SYMBOL',OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    if(!is.null(GOBP)){
      data_map <- GOBP@result
      write.csv(data_map,file = paste0(label,"/Enrich_Down_",x,".csv"),row.names = T,col.names = T)
      data_map <- data_map[data_map$Count>2,c("Description","Count","pvalue")]
      if(nrow(data_map)>0){
        data_map$cluster <- x
        if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
        res_down <- rbind(res_down,data_map)
      }
    }
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$cluster <- factor(res_up$cluster,levels = levels(total_CD4T$cluster_name_slim))
res_up$cluster <- droplevels(res_up$cluster)

res_down$cluster <- factor(res_down$cluster,levels = levels(total_CD4T$cluster_name_slim))
res_down$cluster <- droplevels(res_down$cluster)

#res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
#res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

res_up$Description <- factor(res_up$Description,levels = unique(res_up$Description))
res_down$Description <- factor(res_down$Description,levels = unique(res_down$Description))

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up");p1

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down");p2

ggsave(paste0("2E.GOBP_CD4T_",label,"_up.pdf"),p1,width=6,height=6)
ggsave(paste0("2E.GOBP_CD4T_",label,"_down.pdf"),p2,width=6,height=6)

############################Markers expression###################################

#activation marker

p <- FeaturePlot(total_CD4T,features = c("Cd44","Cd69"),cols = c("lightgrey","firebrick"),order = T,split.by = "group",pt.size = 0.5)
ggsave("2F.ActivationMarker_CD4T.pdf",p,width = 12,height = 6)

library("GSVA")
library("msigdbr")
library(stringr)

m_df_gobp <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")
m_df_gobp <- m_df_gobp %>% split(x = .$gene_symbol, f = .$gs_name)

list <- read.table("Costimulation.txt",header = F)

m_df_gobp_2 <- list(TCRsignaling = m_df_gobp$GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY,
                    Costimulation = list$V1)

total_CD4T <- AddModuleScore(total_CD4T,features = m_df_gobp_2,name = "Path")

total_CD4T$Path1 <- scale(total_CD4T$Path1)
total_CD4T$Path2 <- scale(total_CD4T$Path2)

p <- FeaturePlot(total_CD4T,features = c("Path1","Path2"),
                 cols = c("lightgrey","firebrick"),order = T,
                 split.by = "group",pt.size = 0.5,min.cutoff = -1);p
ggsave("2F.TCRandCostimu_CD4T.pdf",p,width = 12,height = 6)

p <- FeaturePlot(total_CD4T,features = c("Il2ra","Il2rb","Ifnar1","Ifnar2",
                                         "Il12rb1","Il12rb2","Il21r","Il15ra",
                                         "Il18r1"),
                 cols = c("lightgrey","firebrick"),order = T,ncol = 3,
                 split.by = "group",pt.size = 0.5);p
ggsave("2F.ActivationCytokine_CD4T.pdf",p,width = 12,height = 27)

#cytokine

cytokine <- c("IL1A","IL1B","IL1RN","IL18","IL2","IL4","IL7","IL9","IL13","IL15","IL3",
              "IL5","CSF2","IL6","IL11","CSF3","IL12A","IL12B","LIF","OSM","IL10","IL20","TXLNA",
              "IL16","IL17A","IL17B","IFNA1","IFNB1","IFNG","CD40LG","LTB","TNF","TNFSF9","TNFSF13",
              "CD70","TNFSF8","FASLG","TNFSF18","TNFSF14","TNFSF4","TNFSF13B","TNFSF10",
              "TNFSF12","TNFSF11","TGFB1","TGFB2","TGFB3","EPO","TPO","FLT3LG","KITLG",
              "CSF1","MST1")

cytokine <- tolower(cytokine) %>% capitalize()

exp <- FetchData(total_CD4T,vars = cytokine)
exp <- exp[,colnames(exp)[!str_detect(colnames(exp),pattern = "rna")]]
total_CD4T[["cytokine"]] <- CreateAssayObject(t(exp))

matrix <- AverageExpression(total_CD4T,assays = "cytokine",group.by = "cell_slim_condition") %>% as.data.frame()

anno_col <- data.frame(Group = rep(levels(total_CD4T$group),each=5),
                       Cell = rep(levels(total_CD4T$cluster_name_slim),3),
                       row.names = colnames(matrix))

anno_col$Cell <- factor(anno_col$Cell,levels = levels(total_CD4T$cluster_name_slim))
anno_col <- anno_col[order(anno_col$Cell),]

matrix <- matrix[,row.names(anno_col)]
matrix <- matrix[rowSums(matrix != 0) > 0, ]

index1 <- brewer.pal(6,"Set3")[-2]
names(index1) <- levels(total_CD4T$cluster_name_slim)

index2 <- brewer.pal(3,"Set1") %>% rev()
names(index2) <- c("0dpi","4dpi","7dpi")

anno_color <- list(Cell = index1,
                   Group = index2)

bk <- seq(-2,2,by=0.01)

pheatmap::pheatmap(matrix,scale = "row",
                   cluster_rows = T,
                   cluster_cols = F,
                   color = colorRampPalette(c("steelblue","white","chocolate1"))(length(bk)),
                   #legend_breaks=seq(-2,2,1),breaks=bk,
                   annotation_col = anno_col,
                   annotation_colors = anno_color,
                   #display_numbers = test,
                   #fontsize_number = 12,
                   show_colnames = F,
                   gaps_col = seq(3,15,3),
                   treeheight_row = 20,
                   width = 12,
                   cellwidth = 16,cellheight = 12,
                   fontsize_row = 14,
                   filename = "2G.Receptor_heatmap_CD4T.pdf")

#cytokine receptor

library(CellChat)
lrdb <- CellChatDB.mouse$interaction

receptor <- lrdb[lrdb$ligand %in% cytokine, ]$receptor %>% unique()
receptor <- unlist(strsplit(receptor, "_")) %>% unique()
receptor <- tolower(receptor) %>% capitalize()
receptor[26] <- "Il11r1"
receptor[27] <- "Il11r2"

exp <- FetchData(total_CD4T,vars = receptor)
exp <- exp[,colnames(exp)[!str_detect(colnames(exp),pattern = "rna")]]
total_CD4T[["receptor"]] <- CreateAssayObject(t(exp))

matrix <- AverageExpression(total_CD4T,assays = "receptor",group.by = "cell_slim_condition") %>% as.data.frame()


#################SCENIC (CD4T cell)###############
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(tidyr)
library(data.table)
library(stringr)

total_CD4T <- qread("total_CD4T.qs")

scenic_matrix <- t(as.matrix(total_CD4T@assays$RNA@counts))
scenic_matrix <- scenic_matrix[,!str_detect(colnames(scenic_matrix),"\\.")]
scenic_matrix <- as.data.frame(scenic_matrix)
fwrite(scenic_matrix,file = "./SCENIC/scenic_count_CD4T.csv",row.names = T,col.names = T)

sce_SCENIC <- open_loom("./SCENIC/CD4T/sce_SCENIC.loom")
exprMat <- get_dgem(sce_SCENIC)
exprMat_log <- log2(exprMat+1)
regulons_incidMat <- get_regulons(sce_SCENIC, column.attr.name="Regulons")
regulons <- regulonsToGeneLists(regulons_incidMat)
regulonAUC <- get_regulons_AUC(sce_SCENIC, column.attr.name='RegulonsAUC')
regulonAucThresholds <- get_regulon_thresholds(sce_SCENIC)

AUC <- getAUC(regulonAUC)

AUC <- AUC[,colnames(total_CD4T)]

total_CD4T[["Regulon"]] <- CreateAssayObject(AUC)
DefaultAssay(total_CD4T) <- "Regulon"

#Differentially expressed regulons
cell_slim_condition <- factor(paste(total_CD4T@meta.data$cluster_name_slim,total_CD4T@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_CD4T@meta.data$cluster_name_slim),3),rep(unique(total_CD4T@meta.data$group),each=5),sep="_"))

total_CD4T <- AddMetaData( object = total_CD4T, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_CD4T) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_CD4T$cluster_name_slim)

i = 1

list <- list(c("4dpi","0dpi"),c("7dpi","0dpi"),c("7dpi","4dpi"))

for(y in 1:length(list)){
  for(x in cluster1){
    print(x)
    diff_res <- diffExp(total_CD4T,paste0(x,"_",list[[y]][1]),paste0(x,"_",list[[y]][2]))
    diff_res <- diff_res[diff_res$p_val_adj<0.05,]
    if(nrow(diff_res>0)){
      diff_res$cluster <- x
      diff_res$gene <- row.names(diff_res)
      diff_res$comapre <- paste0(list[[y]][1],"_",list[[y]][2])
      if(i==1){
        res <- diff_res
      }else{
        res <- rbind(res,diff_res)
      }
      i=i+1
    }
  }
}
res <- na.omit(res)

regulon <- unique(res$gene)

matrix <- AverageExpression(total_CD4T,assays = "Regulon",features = regulon,
                            group.by = "cell_slim_condition") %>% 
  as.data.frame()

anno_col <- data.frame(Group = rep(levels(total_CD4T$group),each=5),
                       Cell = rep(levels(total_CD4T$cluster_name_slim),3),
                       row.names = colnames(matrix))

anno_col$Cell <- factor(anno_col$Cell,levels = levels(total_CD4T$cluster_name_slim))
anno_col <- anno_col[order(anno_col$Cell),]

matrix <- matrix[,row.names(anno_col)]
matrix <- matrix[rowSums(matrix != 0) > 0, ]

index1 <- brewer.pal(6,"Set3")[-2]
names(index1) <- levels(total_CD4T$cluster_name_slim)

index2 <- brewer.pal(3,"Set1") %>% rev()
names(index2) <- c("0dpi","4dpi","7dpi")

anno_color <- list(Cell = index1,
                   Group = index2)

label <- matrix
label[,] <- ""

for(i in 1:nrow(res)){
  if(res[i,"comapre"]=="4dpi_0dpi"){
    name <- gsub("_",".",res[i,"cluster"]) %>% paste0("Regulon.",.) %>% paste0(.,".4dpi")
    gene <- res[i,"gene"]
    label[gene,name] <- "*"
  }
  if(res[i,"comapre"]=="7dpi_0dpi"){
    name <- gsub("_",".",res[i,"cluster"]) %>% paste0("Regulon.",.) %>% paste0(.,".7dpi")
    gene <- res[i,"gene"]
    label[gene,name] <- "*"
  }
  if(res[i,"comapre"]=="7dpi_4dpi"){
    name <- gsub("_",".",res[i,"cluster"]) %>% paste0("Regulon.",.) %>% paste0(.,".7dpi")
    gene <- res[i,"gene"]
    label[gene,name] <- paste0(label[gene,name]," #")
  }
}

bk <- seq(-2,2,by=0.01)

pheatmap::pheatmap(matrix,scale = "row",
                   cluster_rows = T,
                   cluster_cols = F,
                   color = colorRampPalette(c("steelblue","white","chocolate1"))(length(bk)),
                   #legend_breaks=seq(-2,2,1),breaks=bk,
                   annotation_col = anno_col,
                   annotation_colors = anno_color,
                   display_numbers = label,
                   fontsize_number = 8,
                   show_colnames = F,
                   gaps_col = seq(3,15,3),
                   treeheight_row = 20,
                   width = 12,height = 6,
                   cellwidth = 16,cellheight = 12,
                   fontsize_row = 14,
                   filename = "2H.Regulon_heatmap_CD4T.pdf")


#################DCs###################

total_DC <- subset(total_T,subset = cluster_name_slim %in% c("DC","pDC"))

total_DC <- FindVariableFeatures(total_DC)
total_DC <- ScaleData(total_DC)

total_DC <- RunPCA(total_DC, verbose = FALSE)
total_DC@meta.data$sample <- as.character(total_DC@meta.data$sample) %>% as.factor()
total_DC <- RunHarmony(total_DC,group.by.vars="sample",plot_convergence = TRUE)
total_DC <- RunUMAP(total_DC,reduction = "harmony", dims = 1:20)
total_DC <- FindNeighbors(total_DC,reduction = "harmony", dims = 1:20)
total_DC <- FindClusters(total_DC, resolution = 1)

DimPlot(total_DC,label = T,raster = F,group.by = "cluster_name_slim")

Idents(total_DC) <- "RNA_snn_res.0.5"

marker <- c("PTPRC","CD3D","CD8A","CD8B","CD4","CCR7","TRDV2","TRGV9","MKI67","STMN1","STAT4","RORA","NCAM1","FCGR3A","NKG7","MS4A1","CD79A","BANK1","MZB1","JCHAIN","IGHA1","CD68","LYZ","CD14","S100A8","S100A9")

marker <- c("CD3D","CD8A","CD8B","CD4","TBX21","GATA3","IL4","IL5","IL13","RORC","IL17A","FOXP3","IL2RA","CTLA4","IL2RB","CCR7","LEF1","SELL","TCF7","CD27","CD28","SLAMF6","S1PR1","IL7R","PRF1","GZMA","CCL5","GPR183","KLRG1","CX3CR1","FCGR3A","FGFBP2","GZMH","TBX21","EOMES","S1PR5","GZMK","CXCR4","CXCR3","CD44","CD6","XCL1","XCL2","MYADM","CAPG","RORA","NR4A1","CD69","ITGAE","ITGA1","ITGB1","ZFP683","CD160","KIR2DL4","TMIGD2","KLRC1","IKZF2","ENTPD1","HAVCR2","CXCL13","PDCD1","LAYN","TOX","IFNG","GZMB","MKI67","STMN1","SLC4A10","KLRB1","ZBTB16","NCR3","RORC","RORA")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_DC, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

total_DC.markers <- FindAllMarkers(total_DC, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_DC.markers,file = "total_DC.markers.csv")

total_DC$cluster_name_slim <- "cDC1"
total_DC$cluster_name_slim[total_DC$RNA_snn_res.0.5 %in% c(0,5,7)] <- "cDC2"
total_DC$cluster_name_slim[total_DC$RNA_snn_res.0.5 %in% c(1,2)] <- "pDC"
total_DC$cluster_name_slim[total_DC$RNA_snn_res.0.5 %in% c(6)] <- "Mono-DC"
total_DC$cluster_name_slim[total_DC$RNA_snn_res.0.5 %in% c(8:11)] <- "Remove"

total_DC <- subset(total_DC,subset = cluster_name_slim != "Remove")

total_Mono_DC <- subset(total_DC,subset = cluster_name_slim == "Mono-DC")
qsave(total_Mono_DC,file = "total_Mono_DC.qs")

total_DC <- subset(total_DC,subset = cluster_name_slim != "Mono-DC")

DimPlot(total_DC,label = T,raster = F,group.by = "cluster_name_slim")

qsave(total_DC,file = "total_DC.qs")

total_DC$cluster_name_slim <- factor(total_DC$cluster_name_slim,
                                     levels = c("cDC1","cDC2","pDC"))

Idents(total_DC) <- "cluster_name_slim"
p <- DimPlot(total_DC,cols = brewer.pal(3,"Set1"),pt.size = 0.5);p

ggsave("3A.UMAP_DC.pdf",p,width = 6,height = 5)

total_DC.markers <- FindAllMarkers(total_DC, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_DC.markers,file = "total_DC.markers.csv")

top5 <- total_DC.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)

gene <- unique(top5$gene)

p <- DotPlot(total_DC,features = gene,cols = "RdYlBu")+
  coord_flip()+
  RotatedAxis()+
  theme(axis.title = element_blank());p


ggsave("3B.Dotplot_DC.pdf",p,width = 5,height = 5)

VlnPlot(total_DC,features = c("Clec4n","Itgam"),ncol = 2)

#################Cell proportion (DC cell)####################

cell.prop <- table(total_DC$cluster_name_slim,total_DC$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_DC$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

cell_type_cols <- brewer.pal(3,"Set1")

p <- ggplot(cell.prop,aes(x=group,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  #scale_y_continuous(expand = c(0,0),limits = c(0,60)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 16,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.position = "none",
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~cell,ncol = 3)+
  xlab("")+ylab("Cell proportion (%)");p

ggsave("3C.Cell_proportion_bar_DC.pdf",p,width = 7,height = 3)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "3C.Wilcox_test_for_DC_proportion.csv")

#################Differential expressed genes (DC cell)####################

cell_slim_condition <- factor(paste(total_DC@meta.data$cluster_name_slim,total_DC@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_DC@meta.data$cluster_name_slim),3),rep(unique(total_DC@meta.data$group),each=3),sep="_"))

total_DC <- AddMetaData( object = total_DC, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_DC) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_DC$cluster_name_slim)

data.features <- row.names(total_DC)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_DC <- subset(total_DC,features = keep_genes)

library(SingleCellExperiment)
library(scuttle)
library(Matrix.utils)
library(IOBR)
library(DESeq2)
library(sva)
library(UpSetR)

#pseudo-bulk

pseudoBulk <- function(total){
  count <- total@assays$RNA@counts %>% as.data.frame()
  pesudo_metadata <- total@meta.data
  pesudo_metadata$sample_id <- factor(total$sample)
  
  sce_bulk <- SingleCellExperiment(assay = list(counts = count),
                                   colData = pesudo_metadata)
  
  group <- colData(sce_bulk)[,c("sample_id")]
  pb <- aggregate.Matrix(t(counts(sce_bulk)), 
                         groupings = group, fun = "sum")
  
  pb_t <- t(pb) %>% as.matrix()
  
  return(pb_t)
}

for(x in levels(total_DC$cluster_name_slim)){
  
  data <- subset(total_DC,subset = cluster_name_slim == x)
  
  pb2 <- pseudoBulk(data)
  
  qsave(pb2,file = paste0("DEG_",x,".qs"))
}

meta <- total_DC@meta.data[,c("sample","group")] %>% distinct()
row.names(meta) <- meta$sample

group1 <- "4dpi"
group2 <- "7dpi"

label <- paste(group2,group1,sep = "_")

dir.create(label)

for(x in levels(total_DC$cluster_name_slim)){
  
  pb2 <- qread(paste0("DEG_",x,".qs"))
  
  meta_sub <- meta[colnames(pb2),]
  
  index1 <- meta_sub[meta_sub$group==group1,"sample"]
  index2 <- meta_sub[meta_sub$group==group2,"sample"]
  
  pb2_sub1 <- pb2[,index1]
  pb2_sub2 <- pb2[,index2]
  
  adjusted_counts <- cbind(pb2_sub1,pb2_sub2)
  meta_sub <- meta_sub[colnames(adjusted_counts),]
  
  dds <- DESeqDataSetFromMatrix(countData=adjusted_counts,colData=meta_sub,design=~group)
  dds <- DESeq(dds)
  
  DEG <- results(dds) %>% as.data.frame() %>% na.omit()
  
  write.csv(DEG,file = paste0(label,"/DEG_",x,".csv"),row.names = T,col.names = T)
  
}

#UpSetR

res_up <- list()
res_down <- list()

i=1
for(x in levels(total_DC$cluster_name_slim)){
  print(x)
  diff_res <- read.csv(paste0(label,"/DEG_",x,".csv"),row.names = 1,header = T)
  diff_res <- na.omit(diff_res)
  diff_gene <- diff_res[diff_res$pvalue<0.05&abs(diff_res$log2FoldChange)>1,]
  diff_gene <- diff_gene[order(diff_gene$log2FoldChange,decreasing = T),]
  
  diff_gene$change[diff_gene$log2FoldChange>1] <- "Up"
  diff_gene$change[diff_gene$log2FoldChange<(-1)] <- "Down"
  
  diff_gene <- na.omit(diff_gene)
  
  res_up[[i]] <- row.names(diff_gene[diff_gene$change=="Up",])
  names(res_up)[i] <- x
  
  res_down[[i]] <- row.names(diff_gene[diff_gene$change=="Down",])
  names(res_down)[i] <- x
  
  i=i+1
}

up <- table(unlist(lapply(res_up, unique)))
up_remove <- names(up[up > 4])

down <- table(unlist(lapply(res_down, unique)))
down_remove <- names(down[down > 4])

res_up <- lapply(res_up,FUN = function(x){x = setdiff(x,up_remove)})
res_down <- lapply(res_down,FUN = function(x){x = setdiff(x,down_remove)})


pdf(paste0("3D.Bar_DEGs_DC_",label,"_up.pdf"),width = 5,height = 4)
upset(fromList(res_up),order.by = "freq",main.bar.color = "firebrick",nsets = 12,nintersects = 10,
      sets.bar.color = "black",sets.x.label = "DEGs number",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(1.5, 1.3, 1.5, 1.3, 1.3, 1.5))
dev.off()

pdf(paste0("3D.Bar_DEGs_DC_",label,"_down.pdf"),width = 5,height = 4)
upset(fromList(res_down),order.by = "freq",main.bar.color = "steelblue",nsets = 13,nintersects = 10,
      sets.bar.color = "black",sets.x.label = "DEGs number",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(1.5, 1.3, 1.5, 1.3, 1.3, 1.5))
dev.off()


#enrichment analysis
library(org.Mm.eg.db)

i = 1
for(x in levels(total_DC$cluster_name_slim)){
  print(x)
  diff_res <- read.csv(paste0(label,"/DEG_",x,".csv"),row.names = 1,header = T)
  diff_res <- filter(diff_res,pvalue<0.05,abs(diff_res$log2FoldChange)>1)
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up

for(x in levels(total_DC$cluster_name_slim)){
  print(x)
  
  gene_up <- res[res$cluster==x&res$log2FoldChange>0,"gene"]
  gene_down <- res[res$cluster==x&res$log2FoldChange<0,"gene"]
  
  if(length(gene_up)>10){
    print("up")
    trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
    #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
    GOBP <- enrichGO(gene = trans$ENTREZID,OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    if(!is.null(GOBP)){
      data_map <- GOBP@result
      write.csv(data_map,file = paste0(label,"/Enrich_Up_",x,".csv"),row.names = T,col.names = T)
      data_map <- data_map[data_map$Count>2,c("Description","Count","pvalue")]
      if(nrow(data_map)>0){
        data_map$cluster <- x
        if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
        res_up <- rbind(res_up,data_map)
      }
    }
  }
  
  if(length(gene_down)>10){
    print("down")
    trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
    #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 0.05, qvalueCutoff = 1)
    GOBP <- enrichGO(gene = trans$ENTREZID,OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    if(!is.null(GOBP)){
      data_map <- GOBP@result
      write.csv(data_map,file = paste0(label,"/Enrich_Down_",x,".csv"),row.names = T,col.names = T)
      data_map <- data_map[data_map$Count>2,c("Description","Count","pvalue")]
      if(nrow(data_map)>0){
        data_map$cluster <- x
        if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
        res_down <- rbind(res_down,data_map)
      }
    }
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$cluster <- factor(res_up$cluster,levels = levels(total_DC$cluster_name_slim))
res_up$cluster <- droplevels(res_up$cluster)

res_down$cluster <- factor(res_down$cluster,levels = levels(total_DC$cluster_name_slim))
res_down$cluster <- droplevels(res_down$cluster)

#res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
#res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

res_up$Description <- factor(res_up$Description,levels = unique(res_up$Description))
res_down$Description <- factor(res_down$Description,levels = unique(res_down$Description))

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up");p1

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down");p2

ggsave(paste0("3D.GOBP_DC_",label,"_up.pdf"),p1,width=6,height=6)
ggsave(paste0("3D.GOBP_DC_",label,"_down.pdf"),p2,width=6,height=6)



############################Markers expression###################################

features <- row.names(total_DC)[str_detect(row.names(total_DC),"H2-")]

matrix <- AverageExpression(total_DC,assays = "RNA",features = features,
                            group.by = "cell_slim_condition") %>% 
  as.data.frame()

anno_col <- data.frame(Group = rep(levels(total_DC$group),each=3),
                       Cell = rep(levels(total_DC$cluster_name_slim),3),
                       row.names = colnames(matrix))

anno_col$Cell <- factor(anno_col$Cell,levels = levels(total_DC$cluster_name_slim))
anno_col <- anno_col[order(anno_col$Cell),]

matrix <- matrix[,row.names(anno_col)]
matrix <- matrix[rowSums(matrix != 0) > 0, ]

index1 <- brewer.pal(3,"Set1")
names(index1) <- levels(total_DC$cluster_name_slim)

index2 <- brewer.pal(3,"Set1") %>% alpha(.,0.5) %>% rev()
names(index2) <- c("0dpi","4dpi","7dpi")

anno_color <- list(Cell = index1,
                   Group = index2)

bk <- seq(-2,2,by=0.01)

pheatmap::pheatmap(matrix,scale = "row",
                   cluster_rows = T,
                   cluster_cols = F,
                   color = colorRampPalette(c("steelblue","white","chocolate1"))(length(bk)),
                   #legend_breaks=seq(-2,2,1),breaks=bk,
                   annotation_col = anno_col,
                   annotation_colors = anno_color,
                   #display_numbers = test,
                   #fontsize_number = 12,
                   show_colnames = F,
                   gaps_col = seq(3,9,3),
                   treeheight_row = 20,
                   width = 12,height = 8,
                   cellwidth = 16,cellheight = 12,
                   fontsize_row = 12,
                   filename = "3G.IFN_heatmap_DC.pdf")

#Cytokine

cytokine <- c("IL1A","IL1B","IL1RN","IL18","IL2","IL4","IL7","IL9","IL13","IL15","IL3",
              "IL5","CSF2","IL6","IL11","CSF3","IL12A","IL12B","LIF","OSM","IL10","IL20","TXLNA",
              "IL16","IL17A","IL17B","IFNA1","IFNB1","IFNG","CD40LG","LTB","TNF","TNFSF9","TNFSF13",
              "CD70","TNFSF8","FASLG","TNFSF18","TNFSF14","TNFSF4","TNFSF13B","TNFSF10",
              "TNFSF12","TNFSF11","TGFB1","TGFB2","TGFB3","EPO","TPO","FLT3LG","KITLG",
              "CSF1","MST1")

cytokine <- tolower(cytokine) %>% capitalize()

exp <- FetchData(total_DC,vars = cytokine)
exp <- exp[,colnames(exp)[!str_detect(colnames(exp),pattern = "rna")]]
total_DC[["cytokine"]] <- CreateAssayObject(t(exp))

matrix <- AverageExpression(total_DC,assays = "cytokine",group.by = "cell_slim_condition") %>% as.data.frame()

#chemokine

chemokine <- c("Ccl1","Ccl11","Ccl12","Ccl17","Ccl19","Ccl2","Ccl20","Ccl21a","Ccl21b","Ccl21d","Ccl21e","Ccl21f","Ccl22","Ccl24","Ccl25","Ccl26","Ccl27a","Ccl27al","Ccl27b","Ccl28","Ccl3","Ccl4","Ccl5","Ccl6","Ccl7","Ccl8","Ccl9","Cx3cl1","Cxcl1","Cxcl10","Cxcl11","Cxcl12","Cxcl13","Cxcl14","Cxcl15","Cxcl16","Cxcl17","Cxcl2","Cxcl3","Cxcl5","Cxcl9")

matrix <- AverageExpression(total_DC,assays = "RNA",features = chemokine,
                            group.by = "cell_slim_condition") %>% 
  as.data.frame()

#Interferon

m_df_gobp_2 <- m_df_gobp[str_detect(names(m_df_gobp),"INTERFERON")]

DefaultAssay(total_DC) <- "RNA"
total_DC <- AddModuleScore(total_DC,features = m_df_gobp_2)
index <- paste0("Cluster",1:27)
matrix <- total_DC@meta.data[,index] %>% t()
row.names(matrix) <- names(m_df_gobp_2) 

total_DC[["IFNpath"]] <- CreateAssayObject(matrix)
DefaultAssay(total_DC) <- "IFNpath"

matrix <- AverageExpression(total_DC,assays = "IFNpath",group.by = "cell_slim_condition") %>% as.data.frame()

row.names(matrix) <- gsub("GOBP-","",row.names(matrix)) %>% 
  gsub("-"," ",.) %>% tolower() %>% capitalize()

row.names(matrix) <- gsub(" iii "," III ",row.names(matrix)) %>% 
  gsub(" ii "," II ",.) %>% 
  gsub(" i "," I ",.)

#################Mono+Macro###################

mono_DC <- qread("total_Mono_DC.qs")
mono <- readRDS("total_Mono.rds")
macro <- readRDS("total_Macro.rds")

total_mono <- merge(mono,c(macro,mono_DC))

total_mono <- FindVariableFeatures(total_mono)
total_mono <- ScaleData(total_mono,vars.to.regress = "percent.mt")

total_mono <- RunPCA(total_mono, verbose = FALSE)
total_mono@meta.data$sample <- as.character(total_mono@meta.data$sample) %>% as.factor()
total_mono <- RunHarmony(total_mono,group.by.vars="sample",plot_convergence = TRUE)
total_mono <- RunUMAP(total_mono,reduction = "harmony", dims = 1:20)
total_mono <- FindNeighbors(total_mono,reduction = "harmony", dims = 1:20)
total_mono <- FindClusters(total_mono, resolution = 0.5)

DimPlot(total_mono,label = T,raster = F)

DimPlot(total_mono,label = T,raster = F,group.by = "cluster_name_slim")

Idents(total_mono) <- "RNA_snn_res.0.5"

marker <- c("PTPRC","CD3D","CD8A","CD8B","CD4","CCR7","TRDV2","TRGV9","MKI67","STMN1","STAT4","RORA","NCAM1","FCGR3A","NKG7","MS4A1","CD79A","BANK1","MZB1","JCHAIN","IGHA1","CD68","LYZ","CD14","FCGR3","S100A8","S100A9")

marker <- c("CD68","MARCO","CD169","SFTPC","F3","AGER","PLA2G7","Siglecf","Itgax",
            "CD163","MRC1","FOLR2","CX3CR1","CD36","LYVE1","STAB1","IGSF21","Itgam")
marker <- tolower(marker) %>% capitalize()

DotPlot(total_mono, features = unique(marker), cols = c("white", "firebrick"), dot.scale = 6,dot.min = 0.1)  + theme(axis.text=element_text(size=12), axis.title=element_text(size=12,face="bold")) + RotatedAxis()

total_mono.markers <- FindAllMarkers(total_mono, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_mono.markers,file = "total_mono.markers.csv")

total_mono$cluster_name_slim <- "Classic mono"
total_mono$cluster_name_slim[total_mono$RNA_snn_res.0.5 %in% c(8)] <- "Nonclassic mono"
total_mono$cluster_name_slim[total_mono$RNA_snn_res.0.5 %in% c(3)] <- "Int mono"
total_mono$cluster_name_slim[total_mono$RNA_snn_res.0.5 %in% c(14)] <- "Mono-DC"
total_mono$cluster_name_slim[total_mono$RNA_snn_res.0.5 %in% c(4,7)] <- "Mono-macro"
total_mono$cluster_name_slim[total_mono$RNA_snn_res.0.5 %in% c(0,6,13)] <- "Alveolar macro"
total_mono$cluster_name_slim[total_mono$RNA_snn_res.0.5 %in% c(10)] <- "Interstitial macro"
total_mono$cluster_name_slim[total_mono$RNA_snn_res.0.5 %in% c(9,11,12)] <- "Remove"

total_mono <- subset(total_mono,subset = cluster_name_slim != "Remove")

total_mono$cluster_name_slim <- factor(total_mono$cluster_name_slim,
                                       levels = c("Classic mono","Nonclassic mono","Int mono",
                                                  "Mono-DC","Mono-macro","Alveolar macro",
                                                  "Interstitial macro"))

Idents(total_mono) <- "cluster_name_slim"
p <- DimPlot(total_mono,cols = brewer.pal(8,"Set3")[-2],pt.size = 0.5);p

ggsave("4A.UMAP_Mono.pdf",p,width = 8,height = 6)

total_mono.markers <- FindAllMarkers(total_mono, min.pct = 0.5, min.diff.pct = 0.2, logfc.threshold =0.25, only.pos = TRUE, test.use = "wilcox")
write.csv(total_mono.markers,file = "total_mono.markers.csv")

MT_genes = grep("^mt-", total_mono.markers$gene, v=T)
HSP_gene = grep("^Hsp", total_mono.markers$gene, v=T)
Rik_gene = grep("Rik$", total_mono.markers$gene, v=T)
Remove_gene = c(MT_genes,HSP_gene,Rik_gene)
total_mono.markers <- filter(total_mono.markers, gene %in% setdiff(total_mono.markers$gene,Remove_gene))

top5 <- total_mono.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)

gene <- c("Cd14","Fcgr3",unique(top5$gene))

p <- DotPlot(total_mono,features = gene,cols = "RdYlBu")+
  coord_flip()+
  theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),
        axis.title = element_blank());p

ggsave("4B.Dotplot_Mono.pdf",p,width = 5,height = 8)

VlnPlot(total_mono,features = c("Cd14","Fcgr3"),ncol = 2)
VlnPlot(total_mono,features = c("nFeature_RNA","percent.mt"))

qsave(total_mono,file = "total_mono.qs")

#################Cell proportion (Monocyte+Macrophage)####################

cell.prop <- table(total_mono$cluster_name_slim,total_mono$sample) %>% as.data.frame.matrix()
cell.prop$cell <- row.names(cell.prop)
cell.prop <- pivot_longer(cell.prop,cols = setdiff(colnames(cell.prop),"cell"),names_to = "sample",values_to = "num")
cell.prop = ddply(cell.prop, 'sample', transform, percent=num/sum(num)*100)
cell.prop$cell <- factor(cell.prop$cell,levels = levels(total_mono$cluster_name_slim))

cell.prop$group[cell.prop$sample %in% c("C_228","C_229","C_232","C_235")] <- "0dpi"
cell.prop$group[cell.prop$sample %in% c("V4_246","V4_249","V4_250","V4_253","V4_254")] <- "4dpi"
cell.prop$group[cell.prop$sample %in% c("V7_255","V7_257","V7_258","V7_261","V7_265")] <- "7dpi"

cell_type_cols <- brewer.pal(8,"Set3")[-2]

p <- ggplot(cell.prop,aes(x=group,y=percent,fill=cell))+
  geom_bar(stat="summary",fun = mean, color = "black", position = position_dodge())+
  stat_summary(fun.data = 'mean_sd', geom = "errorbar", colour = "black",
               width = 0.25,position = position_dodge( .9))+
  geom_jitter(width = 0.15)+
  scale_fill_manual(values = cell_type_cols)+
  scale_y_continuous(expand = c(0,0),limits = c(0,60)) +
  theme_classic()+
  theme(axis.text.x = element_text(size = 16,colour = "black",angle = 45,hjust = 1),
        axis.text.y = element_text(size = 14,colour = "black"),
        axis.title = element_text(size = 16,colour = "black"),
        legend.position = "none",
        legend.title = element_blank(),
        legend.text = element_text(size = 14,colour = "black"),
        strip.text.x = element_text(size = 16,colour = "black"))+
  facet_wrap(~cell,ncol = 4)+
  xlab("")+ylab("Cell proportion (%)");p

ggsave("4C.Cell_proportion_bar_Mono_Macro.pdf",p,width = 8,height = 6)

res <- matrix(nrow = length(unique(cell.prop$cell)),ncol = 3) %>% as.data.frame(row.names = unique(cell.prop$cell))
colnames(res) <- c("P4dpi_0dpi","P7dpi_4dpi","P7dpi_0dpi")
for(x in unique(cell.prop$cell)){
  data1 <- cell.prop[cell.prop$cell==x&cell.prop$group=="0dpi","percent"]
  data2 <- cell.prop[cell.prop$cell==x&cell.prop$group=="4dpi","percent"]
  data3 <- cell.prop[cell.prop$cell==x&cell.prop$group=="7dpi","percent"]
  test1 <- wilcox.test(data1,data2,paired = F)
  test2 <- wilcox.test(data2,data3,paired = F)
  test3 <- wilcox.test(data1,data3,paired = F)
  res[x,"P4dpi_0dpi"] <- test1$p.value
  res[x,"P7dpi_4dpi"] <- test2$p.value
  res[x,"P7dpi_0dpi"] <- test3$p.value
}

write.csv(res,file = "4C.Wilcox_test_for_Mono_Macro_proportion.csv")

#################Differential expressed genes (Monocyte+Macrophage)####################

cell_slim_condition <- factor(paste(total_mono@meta.data$cluster_name_slim,total_mono@meta.data$group,sep="_"),
                              levels = paste(rep(levels(total_mono@meta.data$cluster_name_slim),3),rep(unique(total_mono@meta.data$group),each=7),sep="_"))

total_mono <- AddMetaData( object = total_mono, metadata = cell_slim_condition,col.name="cell_slim_condition")

Idents(total_mono) <- "cell_slim_condition"

diffExp <- function(total,ident1,ident2){
  Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, min.pct = 0.4, min.diff.pct = 0.01, logfc.threshold = 0.2, only.pos = F, test.use="wilcox")
  #Cell_diff <- FindMarkers(total, ident.1 = ident1, ident.2 = ident2, only.pos = F, test.use="DESeq2")
  return(Cell_diff)
}

cluster1 <- unique(total_mono$cluster_name_slim)

data.features <- row.names(total_mono)
MT_genes = c(grep("^mt-", data.features, v=T))
HSP_genes = c(grep("^Hsp", data.features, v=T))
MIR_genes = c(grep("^Mir", data.features, v=T))
keep_genes <- setdiff(data.features,c(MT_genes,HSP_genes,MIR_genes))
total_mono <- subset(total_mono,features = keep_genes)

library(SingleCellExperiment)
library(scuttle)
library(Matrix.utils)
library(IOBR)
library(DESeq2)
library(sva)
library(UpSetR)

#pseudo-bulk

pseudoBulk <- function(total){
  count <- total@assays$RNA@counts %>% as.data.frame()
  pesudo_metadata <- total@meta.data
  pesudo_metadata$sample_id <- factor(total$sample)
  
  sce_bulk <- SingleCellExperiment(assay = list(counts = count),
                                   colData = pesudo_metadata)
  
  group <- colData(sce_bulk)[,c("sample_id")]
  pb <- aggregate.Matrix(t(counts(sce_bulk)), 
                         groupings = group, fun = "sum")
  
  pb_t <- t(pb) %>% as.matrix()
  
  return(pb_t)
}

for(x in levels(total_mono$cluster_name_slim)){
  
  data <- subset(total_mono,subset = cluster_name_slim == x)
  
  pb2 <- pseudoBulk(data)
  
  qsave(pb2,file = paste0("DEG_",x,".qs"))
}

meta <- total_mono@meta.data[,c("sample","group")] %>% distinct()
row.names(meta) <- meta$sample

group1 <- "4dpi"
group2 <- "7dpi"

label <- paste(group2,group1,sep = "_")

dir.create(label)

for(x in levels(total_mono$cluster_name_slim)){
  
  pb2 <- qread(paste0("DEG_",x,".qs"))
  
  meta_sub <- meta[colnames(pb2),]
  
  index1 <- meta_sub[meta_sub$group==group1,"sample"]
  index2 <- meta_sub[meta_sub$group==group2,"sample"]
  
  pb2_sub1 <- pb2[,index1]
  pb2_sub2 <- pb2[,index2]
  
  adjusted_counts <- cbind(pb2_sub1,pb2_sub2)
  meta_sub <- meta_sub[colnames(adjusted_counts),]
  
  dds <- DESeqDataSetFromMatrix(countData=adjusted_counts,colData=meta_sub,design=~group)
  dds <- DESeq(dds)
  
  DEG <- results(dds) %>% as.data.frame() %>% na.omit()
  
  write.csv(DEG,file = paste0(label,"/DEG_",x,".csv"),row.names = T,col.names = T)
  
}

#UpSetR

res_up <- list()
res_down <- list()

i=1
for(x in levels(total_mono$cluster_name_slim)){
  print(x)
  diff_res <- read.csv(paste0(label,"/DEG_",x,".csv"),row.names = 1,header = T)
  diff_res <- na.omit(diff_res)
  diff_gene <- diff_res[diff_res$padj<0.05&abs(diff_res$log2FoldChange)>1,]
  diff_gene <- diff_gene[order(diff_gene$log2FoldChange,decreasing = T),]
  
  diff_gene$change[diff_gene$log2FoldChange>1] <- "Up"
  diff_gene$change[diff_gene$log2FoldChange<(-1)] <- "Down"
  
  diff_gene <- na.omit(diff_gene)
  
  res_up[[i]] <- row.names(diff_gene[diff_gene$change=="Up",])
  names(res_up)[i] <- x
  
  res_down[[i]] <- row.names(diff_gene[diff_gene$change=="Down",])
  names(res_down)[i] <- x
  
  i=i+1
}

up <- table(unlist(lapply(res_up, unique)))
up_remove <- names(up[up > 4])

down <- table(unlist(lapply(res_down, unique)))
down_remove <- names(down[down > 4])

res_up <- lapply(res_up,FUN = function(x){x = setdiff(x,up_remove)})
res_down <- lapply(res_down,FUN = function(x){x = setdiff(x,down_remove)})


pdf(paste0("4D.Bar_DEGs_Mono_",label,"_up.pdf"),width = 5,height = 4)
upset(fromList(res_up),order.by = "freq",main.bar.color = "firebrick",nsets = 12,nintersects = 12,
      sets.bar.color = "black",sets.x.label = "DEGs number",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(1.5, 1.3, 1.5, 1.3, 1.3, 1.5))
dev.off()

pdf(paste0("4D.Bar_DEGs_Mono_",label,"_down.pdf"),width = 5,height = 4)
upset(fromList(res_down),order.by = "freq",main.bar.color = "steelblue",nsets = 13,nintersects = 12,
      sets.bar.color = "black",sets.x.label = "DEGs number",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(1.5, 1.3, 1.5, 1.3, 1.3, 1.5))
dev.off()


#enrichment analysis
library(org.Mm.eg.db)

i = 1
for(x in levels(total_mono$cluster_name_slim)){
  print(x)
  diff_res <- read.csv(paste0(label,"/DEG_",x,".csv"),row.names = 1,header = T)
  diff_res <- filter(diff_res,padj<0.05,abs(diff_res$log2FoldChange)>1)
  if(nrow(diff_res>0)){
    diff_res$cluster <- x
    diff_res$gene <- row.names(diff_res)
    if(i==1){
      res <- diff_res
    }else{
      res <- rbind(res,diff_res)
    }
    i=i+1
  }
}
res <- na.omit(res)

res_up <- matrix(ncol = 4) %>% as.data.frame()
colnames(res_up) <- c("Description","Count","pvalue","cluster")
res_down <- res_up

for(x in levels(total_mono$cluster_name_slim)){
  print(x)
  
  gene_up <- res[res$cluster==x&res$log2FoldChange>0,"gene"]
  gene_down <- res[res$cluster==x&res$log2FoldChange<0,"gene"]
  
  if(length(gene_up)>10){
    print("up")
    trans <- bitr(gene_up, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
    #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 1, qvalueCutoff = 1)
    GOBP <- enrichGO(gene = trans$SYMBOL,keyType = "SYMBOL",OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    if(!is.null(GOBP)){
      data_map <- GOBP@result
      write.csv(data_map,file = paste0(label,"/Enrich_Up_",x,".csv"),row.names = T,col.names = T)
      data_map <- data_map[data_map$Count>2,c("Description","Count","pvalue")]
      if(nrow(data_map)>0){
        data_map$cluster <- x
        if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
        res_up <- rbind(res_up,data_map)
      }
    }
  }
  
  if(length(gene_down)>10){
    print("down")
    trans <- bitr(gene_down, fromType="SYMBOL",toType="ENTREZID", OrgDb="org.Mm.eg.db")
    #KEGG <- enrichKEGG(gene = trans$ENTREZID, organism = 'mmu', pvalueCutoff = 0.05, qvalueCutoff = 1)
    GOBP <- enrichGO(gene = trans$SYMBOL,keyType = "SYMBOL",OrgDb = "org.Mm.eg.db",ont = "BP",pvalueCutoff = 0.05, qvalueCutoff = 0.05)
    if(!is.null(GOBP)){
      data_map <- GOBP@result
      write.csv(data_map,file = paste0(label,"/Enrich_Down_",x,".csv"),row.names = T,col.names = T)
      data_map <- data_map[data_map$Count>2,c("Description","Count","pvalue")]
      if(nrow(data_map)>0){
        data_map$cluster <- x
        if(nrow(data_map)>10){data_map <- data_map[order(data_map$pvalue,decreasing = F),] %>% .[1:10,]}
        res_down <- rbind(res_down,data_map)
      }
    }
  }
}
res_up <- na.omit(res_up)
res_down <- na.omit(res_down)

res_up$cluster <- factor(res_up$cluster,levels = levels(total_mono$cluster_name_slim))
res_up$cluster <- droplevels(res_up$cluster)

res_down$cluster <- factor(res_down$cluster,levels = levels(total_mono$cluster_name_slim))
res_down$cluster <- droplevels(res_down$cluster)

#res_up$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_up$Description)
#res_down$Description <- gsub(" - Mus musculus \\(house mouse\\)","",res_down$Description)

res_up$Description <- factor(res_up$Description,levels = unique(res_up$Description))
res_down$Description <- factor(res_down$Description,levels = unique(res_down$Description))

p1 <- ggplot(res_up, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Up");p1

p2 <- ggplot(res_down, aes(cluster, Description)) +
  geom_point(aes(fill=pvalue, size=Count), shape=21)+
  theme_bw()+
  theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5),
        axis.text = element_text(color = 'black', size = 10))+
  scale_fill_gradient(low="purple",high="yellow")+
  labs(x=NULL,y=NULL)+
  ggtitle("Down");p2

ggsave(paste0("4D.GOBP_Mono_",label,"_up.pdf"),p1,width=12,height=7)
ggsave(paste0("4D.GOBP_Mono_",label,"_down.pdf"),p2,width=7,height=10)

#################Pseudotime (Macrophage+Monocyte)####################
library(monocle)

Idents(total_mono) <- "group"

mono_DC <- subset(total_mono,subset = cluster_name_slim == "Mono-DC")

data <- subset(total_mono,subset = cluster_name_slim %in% c("Classic mono","Nonclassic mono","Int mono",
                                                            "Mono-macro"))

set.seed(111)
data <- subset(data,downsample = 1000)
data <- merge(data,mono_DC)
data$cluster_name_slim <- factor(data$cluster_name_slim,
                                 levels = c("Classic mono","Nonclassic mono","Int mono",
                                            "Mono-DC","Mono-macro"))


DefaultAssay(data) <- "RNA"
exp.matrix <- as.sparse(data@assays$RNA@counts)
feature_ann <- data.frame(gene_id=rownames(exp.matrix),gene_short_name=rownames(exp.matrix))
rownames(feature_ann) <- rownames(data)
fd <- new("AnnotatedDataFrame", data = feature_ann)
sample_ann <- data@meta.data
rownames(sample_ann) <- colnames(exp.matrix)
pd <- new("AnnotatedDataFrame", data = sample_ann)

cds <- newCellDataSet(exp.matrix, phenoData =pd, featureData =fd, expressionFamily=negbinomial.size())
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)
cds <- detectGenes(cds, min_expr = 0.1)
expressed_genes <- row.names(subset(fData(cds),  num_cells_expressed >= 10))
disp_table <- dispersionTable(cds)
ordering_genes <- as.character(subset(disp_table,mean_expression >= 0.3 & dispersion_empirical >= dispersion_fit)$gene_id)
select_genes <- intersect(ordering_genes,VariableFeatures(total_mono))
cds <- setOrderingFilter(cds, VariableFeatures(total_mono))
cds <- reduceDimension(cds, max_components = 2, reduction_method = 'DDRTree')
cds <- orderCells(cds,reverse = F)

p <- plot_cell_trajectory(cds, color_by = "cluster_name_slim",show_branch_points = F,cell_size = 1,show_state_number = F)+
  scale_color_manual(values = brewer.pal(8,"Set3")[-2])+
  theme(legend.position = "right")+
  facet_grid(.~group);p
ggsave("4E.Pseudotime_group.pdf",p,width = 10,height = 4)

p <- plot_cell_trajectory(cds, color_by = "Pseudotime",show_branch_points = F,cell_size = 1)+
  scale_color_gradientn(colours = rev(brewer.pal(9,"RdYlBu")))+
  theme(legend.position = "right");p
ggsave("4E.Pseudotime_score.pdf",p,width = 5,height = 4)

qsave(cds,file = "cds_variable_mono.qs")

############################Markers expression###################################

total_mono$group <- factor(total_mono$group,levels = c("0dpi","4dpi","7dpi"))

features <- row.names(total_mono)[str_detect(row.names(total_mono),"H2-")]

features <- c("CD209","CLEC4A","FCER1G","FCGR2B","TLR2","TLR4","TLR9","MRC1","MSR1","CD36","NOD1","NOD2","SLC11A1","TREM2")

features <- c("CD80","CD86","CD40","ICAM1","CD58","ICOSL","CD274")

features <- c("LYZ1","LYZ2","CTSB","CTSD","CTSL","CTSS","CTSH","CTSF","CTSV","CTSE","PSMB8","PSMB9","PSMB10","PSME1","LGMN","ERAP1","ERAP2","TAP1","TAP2","TAPBP","CALR","PDIA3","CD74","LNPEP")

features <- tolower(features) %>% capitalize()

matrix <- AverageExpression(total_mono,assays = "RNA",features = features,
                            group.by = "cell_slim_condition") %>% 
  as.data.frame()

anno_col <- data.frame(Group = rep(levels(total_mono$group),each=7),
                       Cell = rep(levels(total_mono$cluster_name_slim),3),
                       row.names = colnames(matrix))

anno_col$Cell <- factor(anno_col$Cell,levels = levels(total_mono$cluster_name_slim))
anno_col <- anno_col[order(anno_col$Cell),]

matrix <- matrix[,row.names(anno_col)]
matrix <- matrix[rowSums(matrix != 0) > 0, ]

index1 <- brewer.pal(8,"Set3")[-2]
names(index1) <- levels(total_mono$cluster_name_slim)

index2 <- brewer.pal(3,"Set1") %>% rev()
names(index2) <- c("0dpi","4dpi","7dpi")

anno_color <- list(Cell = index1,
                   Group = index2)

bk <- seq(-2,2,by=0.01)

pheatmap::pheatmap(matrix,scale = "row",
                   cluster_rows = T,
                   cluster_cols = F,
                   color = colorRampPalette(c("steelblue","white","chocolate1"))(length(bk)),
                   #legend_breaks=seq(-2,2,1),breaks=bk,
                   annotation_col = anno_col,
                   annotation_colors = anno_color,
                   #display_numbers = test,
                   #fontsize_number = 12,
                   show_colnames = F,
                   gaps_col = seq(3,18,3),
                   treeheight_row = 20,
                   width = 13,height = 8,
                   cellwidth = 16,cellheight = 12,
                   fontsize_row = 12,
                   filename = "4H.IFN_heatmap_Mono.pdf")

#Cytokine

cytokine <- c("IL1A","IL1B","IL1RN","IL18","IL2","IL4","IL7","IL9","IL13","IL15","IL3",
              "IL5","CSF2","IL6","IL11","CSF3","IL12A","IL12B","LIF","OSM","IL10","IL20","TXLNA",
              "IL16","IL17A","IL17B","IFNA1","IFNB1","IFNG","CD40LG","LTB","TNF","TNFSF9","TNFSF13",
              "CD70","TNFSF8","FASLG","TNFSF18","TNFSF14","TNFSF4","TNFSF13B","TNFSF10",
              "TNFSF12","TNFSF11","TGFB1","TGFB2","TGFB3","EPO","TPO","FLT3LG","KITLG",
              "CSF1","MST1")

cytokine <- tolower(cytokine) %>% capitalize()

exp <- FetchData(total_mono,vars = cytokine)
exp <- exp[,colnames(exp)[!str_detect(colnames(exp),pattern = "rna")]]
total_mono[["cytokine"]] <- CreateAssayObject(t(exp))

matrix <- AverageExpression(total_mono,assays = "cytokine",group.by = "cell_slim_condition") %>% as.data.frame()

#chemokine

chemokine <- c("Ccl1","Ccl11","Ccl12","Ccl17","Ccl19","Ccl2","Ccl20","Ccl21a","Ccl21b","Ccl21d","Ccl21e","Ccl21f","Ccl22","Ccl24","Ccl25","Ccl26","Ccl27a","Ccl27al","Ccl27b","Ccl28","Ccl3","Ccl4","Ccl5","Ccl6","Ccl7","Ccl8","Ccl9","Cx3cl1","Cxcl1","Cxcl10","Cxcl11","Cxcl12","Cxcl13","Cxcl14","Cxcl15","Cxcl16","Cxcl17","Cxcl2","Cxcl3","Cxcl5","Cxcl9")

matrix <- AverageExpression(total_mono,assays = "RNA",features = chemokine,
                            group.by = "cell_slim_condition") %>% 
  as.data.frame()

#Interferon
library("GSVA")
library("msigdbr")
library(stringr)

m_df_gobp <- msigdbr(species = "Mus musculus", category = "C5", subcategory = "BP")
m_df_gobp <- m_df_gobp %>% split(x = .$gene_symbol, f = .$gs_name)

m_df_gobp_2 <- m_df_gobp[str_detect(names(m_df_gobp),"INTERFERON")]

DefaultAssay(total_mono) <- "RNA"
total_mono <- AddModuleScore(total_mono,features = m_df_gobp_2)
index <- paste0("Cluster",1:27)
matrix <- total_mono@meta.data[,index] %>% t()
row.names(matrix) <- names(m_df_gobp_2) 

total_mono[["IFNpath"]] <- CreateAssayObject(matrix)
DefaultAssay(total_mono) <- "IFNpath"

matrix <- AverageExpression(total_mono,assays = "IFNpath",group.by = "cell_slim_condition") %>% as.data.frame()

row.names(matrix) <- gsub("GOBP-","",row.names(matrix)) %>% 
  gsub("-"," ",.) %>% tolower() %>% capitalize()

row.names(matrix) <- gsub(" iii "," III ",row.names(matrix)) %>% 
  gsub(" ii "," II ",.) %>% 
  gsub(" i "," I ",.)



############################APC module score###################################

total_DC <- qread("total_DC.qs")

total_APC <- merge(total_DC,total_mono)

total_APC$cluster_name_slim <- factor(total_APC$cluster_name_slim,
                                      levels = c(levels(total_DC$cluster_name_slim),
                                                 levels(total_mono$cluster_name_slim)))


m_df_gobp_2 <- list(Immune_responsive = c('IL1B','TNF','CCL2','CCL3','CCL5','CCL7','CCL8','CCL13','CCL17','CCL22'),
                    Immune_supressive=c('IL1RN','IL10','IL4',"IL4I1",'IL11','IL13','TGFB1','TNFRSF1A','TNFRSF1B','IL1R2','IL18BP'),
                    Phagocytosis=c("MRC1","CD163","MERTK","C1QB"),
                    Antigen_Processing=m_df_gobp[str_detect(names(m_df_gobp),"GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION$")] %>% unlist() %>% as.character(),
                    Inflammation = m_df_gobp$GOBP_INFLAMMATORY_RESPONSE,
                    Anti_Infection = c(m_df_gobp$GOBP_INTERFERON_ALPHA_PRODUCTION,
                                       m_df_gobp$GOBP_INTERFERON_BETA_PRODUCTION,
                                       m_df_gobp$GOBP_INTERFERON_GAMMA_PRODUCTION) %>% unique())

total_APC <- AddModuleScore(total_APC,features = m_df_gobp_2,name = "Module")

index <- paste0("Module",1:6)
matrix <- total_APC@meta.data[,index] %>% t()
row.names(matrix) <- names(m_df_gobp_2) 

total_APC[["Module"]] <- CreateAssayObject(matrix)
DefaultAssay(total_APC) <- "Module"

matrix <- AverageExpression(total_APC,assays = "Module",group.by = "cluster_name_slim") %>% as.data.frame()

anno_col <- data.frame(Cell = levels(total_APC$cluster_name_slim),
                       row.names = colnames(matrix))

anno_col$Cell <- factor(anno_col$Cell,levels = levels(total_APC$cluster_name_slim))


matrix <- matrix[,row.names(anno_col)]
matrix <- matrix[rowSums(matrix != 0) > 0, ]

index1 <- c(brewer.pal(3,"Set1"),brewer.pal(8,"Set3")[-2])
names(index1) <- levels(total_APC$cluster_name_slim)

anno_color <- list(Cell = index1)

bk <- seq(-2,2,by=0.01)

pheatmap::pheatmap(matrix,scale = "row",
                   cluster_rows = F,
                   cluster_cols = F,
                   color = colorRampPalette(c("steelblue","white","chocolate1"))(length(bk)),
                   #legend_breaks=seq(-2,2,1),breaks=bk,
                   annotation_col = anno_col,
                   annotation_colors = anno_color,
                   #display_numbers = test,
                   #fontsize_number = 12,
                   show_colnames = F,
                   treeheight_row = 20,
                   width = 13,height = 8,
                   cellwidth = 16,cellheight = 12,
                   fontsize_row = 12,
                   filename = "5A.ModuleScore_heatmap_APC.pdf")

############################CellChat###################################
library(CellChat)

total <- merge(total_APC,c(total_CD8T,total_CD4T))

data.input <- as.matrix(total@assays$RNA@data)
meta <- total@meta.data
for(x in unique(total$group)){
  print(x)
  cell.use <- rownames(meta)[meta$group == x]
  
  data.input_2 <- data.input[,cell.use]
  meta_2 = meta[cell.use, ]
  
  cellchat <- createCellChat(object = data.input_2, meta = meta_2, group.by = "cluster_name_slim")
  groupSize <- as.numeric(table(cellchat@idents))
  CellChatDB <- CellChatDB.mouse
  CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling","Cell-Cell Contact"))
  cellchat@DB <- CellChatDB.use
  
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- projectData(cellchat, PPI.human)
  cellchat <- computeCommunProb(cellchat, raw.use = T,type = "truncatedMean",trim = 0.2,population.size = F)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  df.net <- subsetCommunication(cellchat)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  
  assign(paste0("cellchat_",x),cellchat)
}

object.list <- list(dpi0 = cellchat_0dpi,
                    dpi4 = cellchat_4dpi,
                    dpi7 = cellchat_7dpi)

saveRDS(object.list,file = "cellchat_object.list.rds")

cellchat <- mergeCellChat(object.list, add.names = names(object.list))

weight.max <- getMaxWeight(object.list, attribute = c("idents","weight"))
pdf("5B.InteractionWeights_APC_CD8T.pdf",width = 12,height = 4)
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$weight,
                   idents.use = c(levels(total_APC$cluster_name_slim),
                                  levels(total_CD8T$cluster_name_slim)),
                   sources.use = levels(total_APC$cluster_name_slim), 
                   targets.use = levels(total_CD8T$cluster_name_slim),
                   remove.isolate = T,
                   weight.scale = T, label.edge= F, 
                   edge.weight.max = weight.max[2], 
                   edge.width.max = 12, 
                   title.name = names(object.list)[i])
}
dev.off()

p1 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(1,2),
                  row.show = c(levels(total_APC$cluster_name_slim),
                              levels(total_CD8T$cluster_name_slim)),
                  col.show = c(levels(total_APC$cluster_name_slim),
                               levels(total_CD8T$cluster_name_slim)),
                  title.name = "4dpi vs 0dpi");p1

p2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(1,3),
                        row.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD8T$cluster_name_slim)),
                        col.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD8T$cluster_name_slim)),
                        title.name = "7dpi vs 0dpi");p2

p3 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(2,3),
                        row.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD8T$cluster_name_slim)),
                        col.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD8T$cluster_name_slim)),
                        title.name = "7dpi vs 4dpi");p3

pdf("5B.InteractionWeights_diff_APC_CD8T.pdf",width = 15,height = 5)
p1+p2+p3
dev.off()

#CD4T

weight.max <- getMaxWeight(object.list, attribute = c("idents","weight"))
pdf("5B.InteractionWeights_APC_CD4T.pdf",width = 12,height = 4)
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$weight,
                   idents.use = c(levels(total_APC$cluster_name_slim),
                                  levels(total_CD4T$cluster_name_slim)),
                   sources.use = levels(total_APC$cluster_name_slim), 
                   targets.use = levels(total_CD4T$cluster_name_slim),
                   remove.isolate = T,
                   weight.scale = T, label.edge= F, 
                   edge.weight.max = weight.max[2], 
                   edge.width.max = 12, 
                   title.name = names(object.list)[i])
}
dev.off()

p1 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(1,2),
                        row.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD4T$cluster_name_slim)),
                        col.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD4T$cluster_name_slim)),
                        title.name = "4dpi vs 0dpi");p1

p2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(1,3),
                        row.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD4T$cluster_name_slim)),
                        col.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD4T$cluster_name_slim)),
                        title.name = "7dpi vs 0dpi");p2

p3 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(2,3),
                        row.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD4T$cluster_name_slim)),
                        col.show = c(levels(total_APC$cluster_name_slim),
                                     levels(total_CD4T$cluster_name_slim)),
                        title.name = "7dpi vs 4dpi");p3

pdf("5B.InteractionWeights_diff_APC_CD4T.pdf",width = 15,height = 5)
p1+p2+p3
dev.off()

#ligand-receptor

p <- netVisual_bubble(cellchat, sources.use = levels(total_APC$cluster_name_slim), 
                 targets.use = "CD8Tvm_c4_Isg15",  
                 comparison = c(1,2,3), angle.x = 45);p
ggsave("5C.Ligand_Receptor_VMT.pdf",p,width = 10,height = 15)

############################IL12/15/18###################################

total <- readRDS("total_final.rds")

DimPlot(total,label=T)

p <- VlnPlot(total,features = c("Il12a","Il12b","Il15","Il18"),pt.size = 0,ncol = 2)&
  theme(axis.title.x = element_blank())
ggsave("6.Expression_of_IL12_15_18.pdf",p,width = 8,height = 5)

p <- VlnPlot(total,features = c("Il12b","Il15","Il18"),pt.size = 0,ncol = 3,
        idents = c("Eosinophil","Mast","Macrophage","Cycling myeloid"),
        split.by = "group",cols = rev(brewer.pal(3,"Set1")))&
  theme(axis.title.x = element_blank(),
        legend.position = "right")
ggsave("6.Expression_of_IL12_15_18_group.pdf",p,width = 12,height = 4)


p <- VlnPlot(total,features = c("Il12rb1","Il12rb2","Il15ra","Il18r1"),pt.size = 0,ncol = 2)&
  theme(axis.title.x = element_blank());p
ggsave("6.Expression_of_IL12_15_18_receptor.pdf",p,width = 8,height = 5)

p <- VlnPlot(total,features = c("Il12rb1","Il12rb2","Il15ra","Il18r1"),pt.size = 0,ncol = 2,
             idents = c("CD8T","gdT","NK","Eosinophil","Mast"),
             split.by = "group",cols = rev(brewer.pal(3,"Set1")))&
  theme(axis.title.x = element_blank(),
        legend.position = "right")
ggsave("6.Expression_of_IL12_15_18_receptor_group.pdf",p,width = 8,height = 6)
