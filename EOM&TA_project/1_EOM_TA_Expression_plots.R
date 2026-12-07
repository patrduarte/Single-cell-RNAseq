#Load libraries
library(Seurat)
library(RColorBrewer)
library(ggplot2)
library(dplyr)


### Load data and set up data ####
load("data/EOM_TA_Q_CACH_ALL_SCALED.R")

#Rename and reorder samples (Idents)
EOM_TA_Q_EOM_TA_Cach_dbl_nFeat <- RenameIdents(object = EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, 
                                               `EOM_Q` = "EOM CTR", 
                                               `EOM_Cach` = "EOM LLC1",
                                               `TA_Q` = "TA CTR",
                                               `TA_Cach` = "TA LLC1")

#Define Color palette
colorplt = c("#4596AF", "#A1776C","#A4D3EE", "#E9967A" ) 
names(colorplt) <- c("EOM CTR", "TA CTR", "EOM LLC1", "TA LLC1")


### UMAP clustering ####
DimPlot(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, reduction = "umap", label = F, cols = colorplt, group.by = "orig.ident", pt.size = 0.5) 
ggsave("Results/UMAP_EOM_TA.png", width = 5, height = 4, dpi = 600)


### Find Markers ####
# find markers for each cluster compared to all remaining cells, 
scdata.markers <- FindAllMarkers(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(scdata.markers, file="Results/Allmarkers.tsv", col.names=T, row.names=F, quote=F, sep="\t")

#heatmap for the top 10 markers of each cluster
top10 <- scdata.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
DoHeatmap(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, features = top10$gene, group.by = "orig.ident", group.colors = colorplt, angle = 0, hjust = 0.5, size=3) + NoLegend() 
ggsave("Results/Top10markers.png", width = 8, height = 5.4, dpi = 600)



### Visualizing gene expression ####
#violin plot of specific genes 
VlnPlot(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, features = "Myog", pt.size = 0, cols = colorplt, group.by = "orig.ident")  
  theme(axis.text.x = element_text(angle = 0, hjust=0.5), axis.title.x = element_blank())
ggsave("Results/Myog_vp.pdf", width = 7, height = 3, dpi = 600)

#gene expression in UMAP
FeaturePlot(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, features = 'Myog', cols = c("gray", "red4"),pt.size = 0.3, order = T)
ggsave("Myog_UMAP.png", width = 5, height = 4, dpi = 600)

#gene expression in UMAP - split by sample
FeaturePlot(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, features = "Myog", cols = c("gray", "red4"), split.by = "orig.ident", max.cutoff = "q90", order = T)



### Dot plots ####
#Reorder levels for Dot plots only 
EOM_TA_Q_EOM_TA_Cach_dbl_nFeat$DP <- factor(x = EOM_TA_Q_EOM_TA_Cach_dbl_nFeat$orig.ident, levels = c("TA LLC1", "TA CTR", "EOM LLC1", "EOM CTR"))

#Dot plots
DotPlot(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, features = c("Pink1", "Parl", "Huwe1", "Tbk1","Mul1","Ulk1","Arih1", "Fkbp8", "Bnip3l", "Tax1bp1"), cols = c("white", "red4"), group.by = "DP", ) +
  RotatedAxis() + theme(axis.title.x = element_blank(), axis.title.y = element_blank()) + geom_point(aes(size=pct.exp), shape = 21, colour="grey1", stroke=0.5) + theme(legend.key.size = unit(0.5, 'cm')) + theme(legend.title = element_text(size=10)) +
theme(legend.text = element_text(size=10), legend.box = 'horizontal') 
ggsave("Results/QuiescenceGenes_dotplot.png", width = 10, height = 2, dpi = 600)

DotPlot(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, features = c("Gabarap", "Gabarapl2", "Map1lc3b", "Sqstm1", "Atp6ap2", "Ctsd", "Lamp1", "Lamp2", "Cd63"), cols = c("white", "red4"), group.by = "DP", ) +
  RotatedAxis() + theme(axis.title.x = element_blank(), axis.title.y = element_blank()) + geom_point(aes(size=pct.exp), shape = 21, colour="grey1", stroke=0.5) + theme(legend.key.size = unit(0.5, 'cm')) + theme(legend.title = element_text(size=10)) +
  theme(legend.text = element_text(size=10), legend.box = 'horizontal') 
ggsave("Results/AutophagyGenes_dotplot.png", width = 7, height = 2, dpi = 600)

DotPlot(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, features = c("Il6", "Il6ra", "Il6st"), cols = c("white", "red4"), group.by = "DP", ) +
  RotatedAxis() + theme(axis.title.x = element_blank(), axis.title.y = element_blank()) + geom_point(aes(size=pct.exp), shape = 21, colour="grey1", stroke=0.5) + theme(legend.key.size = unit(0.5, 'cm')) + theme(legend.title = element_text(size=10)) +
  theme(legend.text = element_text(size=10), legend.box = 'horizontal') 
ggsave("Results/Il6_dotplot.png", width = 5, height = 2, dpi = 600)


### Pairwise comparisons ####
####subset EOM pop ####
scdataEOM <- subset(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, subset = orig.ident %in% c("EOM CTR", "EOM LLC1"))
DimPlot(scdataEOM, reduction = "umap", label = F, cols = colorplt, group.by = "ident", pt.size = 0.5) 

# find markers EOM ctrl vs EOM LLC1
scdataEOM.markers <- FindAllMarkers(scdataEOM, only.pos = F, min.pct = 0.25, logfc.threshold = 0.25)
write.table(scdataEOM.markers, file="Results/MarkersEOM.tsv", col.names=T, row.names=F, quote=F, sep="\t")

#heatmap for the top 10 markers of each cluster
top10 <- scdataEOM.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
DoHeatmap(scdataEOM, features = top10$gene, group.by = "ident", group.colors = colorplt, angle = 0, hjust = 0.5, size=3) + NoLegend() 
ggsave("Top10_EOM.png", width = 7, height = 5.4, dpi = 600)


####subset TA pop ####
scdataTA <- subset(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, subset = orig.ident %in% c("TA CTR", "TA LLC1"))
DimPlot(scdataTA, reduction = "umap", label = F, cols = colorplt, group.by = "ident", pt.size = 0.5) 

# find markers TA ctrl vs TA LLC1
scdataTA.markers <- FindAllMarkers(scdataTA, only.pos = F, min.pct = 0.25, logfc.threshold = 0.25)
write.table(scdataTA.markers, file="Results/MarkersTA.tsv", col.names=T, row.names=F, quote=F, sep="\t")

#heatmap for the top 10 markers of each cluster
top10 <- scdataTA.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
DoHeatmap(scdataTA, features = top10$gene, group.by = "ident", group.colors = colorplt, angle = 0, hjust = 0.5, size=3) + NoLegend() 
ggsave("Top10_TA.png", width = 7, height = 5.4, dpi = 600)


####subset EOM and TA LLC1 pop ####
scdataLLC1 <- subset(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, subset = orig.ident %in% c("EOM LLC1", "TA LLC1"))
DimPlot(scdataLLC1, reduction = "umap", label = F, cols = colorplt, group.by = "ident", pt.size = 0.5) 

# find markers EOM ctrl vs TA ctrl
scdataLLC1.markers <- FindAllMarkers(scdataLLC1, only.pos = F, min.pct = 0.25, logfc.threshold = 0.25)
write.table(scdataLLC1.markers, file="Results/MarkersEOM_TA_LLC1.tsv", col.names=T, row.names=F, quote=F, sep="\t")
