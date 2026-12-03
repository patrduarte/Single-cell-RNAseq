#remotes::install_github("huayc09/SeuratExtend")

#Load libraries
library(Seurat)
library(SeuratExtend)
library(dplyr)
activate_python()


## Set up data ####
#Load Seurat object
so <- readRDS(file = "SeuratObjects/d6p.rds")

DimPlot(so, label = T) 
clusters_to_remove <- c("5","11","12","14", "15")
somyo <- subset(so, subset = !(seurat_clusters %in% clusters_to_remove ))
DimPlot(somyo, label = T) 
rm(so)

new_clust = as.character(somyo$seurat_clusters)
new_clust[new_clust == "0"] = "MuSC2"
new_clust[new_clust == "1"] = "MuSC1" 
new_clust[new_clust == "2"] = "Myogenic"
new_clust[new_clust == "3"] = "Dividing"
new_clust[new_clust == "4"] = "Dividing"
new_clust[new_clust == "6"] = "MuSC earlyAct"
new_clust[new_clust == "7"] = "MuSC3"
new_clust[new_clust == "8"] = "Dividing"
new_clust[new_clust == "9"] = "MuSC1"
new_clust[new_clust == "10"] = "MuSC1"
new_clust[new_clust == "13"] = "Myonuclei"

somyo$clust_anno = factor(new_clust)
so <- somyo
rm(somyo)

colorpal <- c("#E6BC8F","#E093C4","#AAC3E3", "#B95FBB","#D794E0","#A992E0","#DA5172")
DimPlot(so, group.by = "clust_anno", label = T, cols = colorpal) + NoLegend()
ggsave("Results/D6p/UMAP_d6p_lineage.png", height = 5, width = 7, dpi = 600)


## Trajectory Analysis - Slingshot ####
#increase vector memory size (laptop max=24gb)
Sys.setenv(R_MAX_VSIZE = 22e9)

#Run Slingshot
so <- RunSlingshot(so, group.by = "clust_anno")

#Extract pseudotime values 
sling <- so@misc$slingshot$PCA$SlingPseudotime
so@meta.data[,colnames(sling)] <- as.data.frame(sling)

#Save object 
saveRDS(so, file = "SeuratObjects/d6p_slingshot.rds")


#Plot Pseudotime in UMAP
DimPlot2(so, features = colnames(sling), cols = "C", theme = NoAxes())
ggsave("Results/D6p/Slingshot/Pseudotime_UMAP_d6p.png", height = 4, width = 6, dpi = 600)


#Visualizing Gene Trends
#Plots the most variable genes (from whole dataset) in the cells of selected lineage
GeneTrendHeatmap.Slingshot(so, features = c(VariableFeatures(so)[1:20]), 
  lineage = "slingPseudotime_1")
#ggsave("Results/D6p/Slingshot/HM_top20d6p_ling1.png", height = 4, width = 6, dpi = 600)

GeneTrendCurve.Slingshot(so, features=c(VariableFeatures(so)[1:20]))
ggsave("Results/D6p/Slingshot/GeneTrends_v2.png", height = 6, width = 12, dpi = 600)



## find most variable genes for each lineage ###
## Lineage 1 ####
#subset 
lin1 <- subset(so, subset = so$slingPseudotime_1)
#calculate variable genes
lin1 <- FindVariableFeatures(lin1, selection.method = "vst", nfeatures = 2000)

# Identify the 20 most highly variable genes
top20lin1 <- head(VariableFeatures(lin1), 20)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(lin1, pt=0.5)
plot2 <- LabelPoints(plot = plot1, points = top20lin1, repel = TRUE)
plot2
ggsave("Results/D6p/Slingshot/top20vst_lin1.png", height = 5, width = 6, dpi = 600)

#Heatmap
GeneTrendHeatmap.Slingshot(so, features = top20lin1, lineage = "slingPseudotime_1")
ggsave("Results/D6p/Slingshot/HM_top20vst_lin1.png", height = 4, width = 6, dpi = 600)

#Trend Curve
GeneTrendCurve.Slingshot(so, features = top20lin1)
ggsave("Results/D6p/Slingshot/GeneTrend_top20lin1.png", height = 6, width = 12, dpi = 600)

FeaturePlot(so, features = top20lin1, cols = c("gray", "red4"), order = T)
ggsave("Results/D6p/Slingshot/UMAPexp_top20lin1.png", height = 15, width = 20, dpi = 600)



## Lineage 2 ####
#subset 
lin2 <- subset(so, subset = so$slingPseudotime_2)
#calculate variable genes
lin2 <- FindVariableFeatures(lin2, selection.method = "vst", nfeatures = 2000)

# Identify the 20 most highly variable genes
top20lin2 <- head(VariableFeatures(lin2), 20)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(lin2, pt=0.5)
plot2 <- LabelPoints(plot = plot1, points = top20lin2, repel = TRUE)
plot2
ggsave("Results/D6p/Slingshot/top20vst_lin2.png", height = 5, width = 6, dpi = 600)

#Heatmap
GeneTrendHeatmap.Slingshot(so, features = top20lin2, lineage = "slingPseudotime_2")
ggsave("Results/D6p/Slingshot/HM_top20vst_lin2.png", height = 4, width = 6, dpi = 600)
#Trend Curve
GeneTrendCurve.Slingshot(so, features = top20lin2)
ggsave("Results/D6p/Slingshot/GeneTrend_top20lin2.png", height = 6, width = 12, dpi = 600)



## Lineage 3 ####
#subset 
lin3 <- subset(so, subset = so$slingPseudotime_3)
#calculate variable genes
lin3 <- FindVariableFeatures(lin3, selection.method = "vst", nfeatures = 2000)

# Identify the 20 most highly variable genes
top20lin3 <- head(VariableFeatures(lin3), 20)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(lin3, pt=0.5)
plot2 <- LabelPoints(plot = plot1, points = top20lin3, repel = TRUE)
plot2
ggsave("Results/D6p/Slingshot/top20vst_lin3.png", height = 5, width = 6, dpi = 600)

#Heatmap
GeneTrendHeatmap.Slingshot(so, features = top20lin3, lineage = "slingPseudotime_3")
ggsave("Results/D6p/Slingshot/HM_top20vst_lin3.png", height = 4, width = 6, dpi = 600)
#Trend Curve
GeneTrendCurve.Slingshot(so, features = top20lin3)
ggsave("Results/D6p/Slingshot/GeneTrend_top20lin3.png", height = 6, width = 12, dpi = 600)

#Gene Trend Curves of selected genes
GeneTrendCurve.Slingshot(so, features = c("Pax7", "Ctss", "Tnnt3", "Myl4", "Myh11", "H2-Aa"))
ggsave("Results/D6p/Slingshot/GeneTrends_v1.png", height = 4, width = 6, dpi = 600)

FeaturePlot(so, features = "Cebpd", cols = c("gray", "red4"), order = T)

