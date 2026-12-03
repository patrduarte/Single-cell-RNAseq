#load packages
library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(DoubletFinder)



##   Setup data  ####
#set matrix directory path and open matrix files
dir_day6pos <- "counts/Day6pos"

#read 10xdata
d6pos.data <- Read10X(data.dir = dir_day6pos)


## Create Seurat object with the raw data
# change 'counts' for a different dataset
so <- CreateSeuratObject(counts = d6pos.data, project = 'Day6pos', min.cells = 3)
so


##  Cell filtering ####
#add percentage of mitochondrial genes
so[["percent.mt"]] <- PercentageFeatureSet(so, pattern = "^mt-")

# Visualize QC metrics 
VlnPlot(so, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
VlnPlot(so, features = "percent.mt", y.max = 25 )
ggsave("Results/D6p/mito_d6p.png", height = 4, width = 5, dpi = 600)

FeatureScatter(so, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
ggsave("Results/D6p/ngenencount_d6p.png", height = 4, width = 6, dpi = 600)


# Create metadata dataframe
metadata <- so@meta.data

# Visualize the number UMIs/transcripts per cell
#The UMI counts per cell should generally be above 500
metadata %>% ggplot(aes(x=nCount_RNA)) + geom_density(alpha = 0.2) + scale_x_log10() + theme_classic() + ylab("Cell density")+ geom_vline(xintercept = 2000)
ggsave("Results/D6p/ncountpercell_d6p_2000.png", height = 4, width = 5, dpi = 600)

# Visualize the distribution of genes detected per cell 
metadata %>%ggplot(aes(x=nFeature_RNA)) +  geom_density(alpha = 0.2) + theme_classic() + scale_x_log10() + ylab("Cell density") + geom_vline(xintercept = 750)
ggsave("Results/D6p/nfeatpercell_d6p_750.png", height = 4, width = 5, dpi = 600)

# Keep only good QC cells; nFeature - number of genes; nCount - number of reads 
so <- subset(so, subset = nFeature_RNA > 750 & nCount_RNA > 2000 & nCount_RNA < 150000 & percent.mt <5)
so


## Normalization and clustering ####
so <- NormalizeData(so)
so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = 3000)
so <- ScaleData(so)
so <- RunPCA(so, verbose = FALSE )
ElbowPlot(so, n=50)
DimHeatmap(so, dims = 35:45, cells = 1000, balanced = TRUE)
so <- FindNeighbors(so, dims = 1:40)
so <- FindClusters(so, resolution = 0.4)
so <- RunUMAP(so, dims = 1:40)  
DimPlot(so, label = TRUE) 
ggsave("Results/D6p/UMAP_d6p.png", height = 5, width = 8, dpi = 600)




## Clustering QC
FeaturePlot(so, feature="nCount_RNA", label=TRUE, max.cutoff = 30000)
ggsave("Results/D6p/ncountUMAP_d6p.png", height = 5, width = 8, dpi = 600)
FeaturePlot(so, feature="nFeature_RNA", label=TRUE, max.cutoff = 3000)
ggsave("Results/D6p/nfeatureUMAP_d6p.png", height = 5, width = 8, dpi = 600)
FeaturePlot(so, feature="percent.mt", label=TRUE)
ggsave("Results/D6p/mitoUMAP_d6p.png", height = 5, width = 8, dpi = 600)


# Number of genes per cluster
VlnPlot(so, features = c("nFeature_RNA"), pt.size = 0.2)
ggsave("Results/D6p/nfeatpercluster_d6p.png", height = 5, width = 10, dpi = 600)

# Number of reads per cluster
VlnPlot(so, features = c("nCount_RNA"), pt.size = 0.2)
ggsave("Results/D6p/ncountpercluster_d6p.png", height = 5, width = 10, dpi = 600)



## Find markers ####
# find markers for every cluster compared to all remaining cells, report only the positive ones
so.markers <- FindAllMarkers(so, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(so.markers, file="Results/D6p/d6p_markers.tsv", col.names=T, row.names=F, quote=F, sep="\t")


#heatmap for the top 5 markers of each cluster
top5 <- so.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
DoHeatmap(so, features = top5$gene) + NoLegend()
ggsave("Results/D6p/Top5_d6p.png", height = 20, width = 30, dpi = 600)



## Cell Cycle scoring ####
# A list of cell cycle markers, from Tirosh et al, 2015, is loaded with Seurat. 
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

#convert all to lower case
s.genes <- tolower(s.genes)
g2m.genes <- tolower(g2m.genes)

#define function to change only the first character
firstup <- function(x) {
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  x
}

#convert up case - mouse nomenclature
s.genes <- firstup(s.genes)
g2m.genes <- firstup(g2m.genes)

#Assign Cell-Cycle Scores
so <- CellCycleScoring(so, s.features = s.genes, g2m.features = g2m.genes)
#check assignment
head(so[[]])

#Check cell cycle phase in UMAP
DimPlot(so, reduction = "umap", label = T, group.by = "Phase", cols = c("#E6BC8F", "#6998D1", "#9B68A5")) 
ggsave("Results/D6p/Exp_UMAP/CellCycle_UMAP_d6p.png", height = 5, width = 8, dpi = 600)


## DoubletFinder ####
#https://github.com/chris-mcginnis-ucsf/DoubletFinder?tab=readme-ov-file

# pK Identification (no ground-truth)
sweep.res.list_so <- paramSweep(so, PCs = 1:40, sct = FALSE)
sweep.stats_so <- summarizeSweep(sweep.res.list_so, GT = FALSE)
bcmvn_so <- find.pK(sweep.stats_so)


# Homotypic Doublet Proportion Estimate 
homotypic.prop <- modelHomotypic(so@meta.data$seurat_clusters)      ## ex: annotations <- seu@meta.data$ClusteringResults
nExp_poi <- round(0.075*nrow(so@meta.data))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))

## Run DoubletFinder with varying classification stringencies 
#Check which value of pK to use from bcmvn table - pk that maximizes BCmetric
so <- doubletFinder(so, PCs = 1:40, pN = 0.25, pK = 0.08, nExp = nExp_poi, reuse.pANN = NULL, sct = FALSE)
DimPlot(so, reduction = "umap", label = T, group.by = "DF.classifications_0.25_0.08_1499", cols = c("#6998D1","#E6BC8F")) 
ggsave("Results/D6p/UMAP_d6p_doublets.png", height = 5, width = 9, dpi = 600)


#Save Seurat object 
saveRDS(so, file = "SeuratObjects/d6p.rds")



## Visualizing the data ####
#Load Seurat object
so <- readRDS(file = "SeuratObjects/d6p.rds")

#Gene expression in UMAP
FeaturePlot(so, features = "Pax7", cols = c("gray", "red4"))
ggsave("Results/D6p/Exp_UMAP/Pax7_UMAP_d6p.png", height = 5, width = 8, dpi = 600)

#violin plot of specific genes 
VlnPlot(so, features = "Ppp1r15a", pt.size = 0, cols = colorpal) + theme(legend.position = "none", axis.title.x = element_blank())
ggsave("Results/D6p/Exp_VP/Myog_d6p.png", height = 5, width = 10, dpi = 600)

# Visualize co-expression of two genes simultaneously
FeaturePlot(so, features = c("Pax7", "Myod1"), blend = T)
ggsave("Results/D6p/Exp_UMAP/Pax7_Tgfbr3_UMAP_d6p.png", height = 5, width = 16, dpi = 600)

#Marker lists
Myo_lin <- c("Pax7", "Myf5", "Myod1", "Myog", "Mymk","Myh3", "Tnnt3")
oligodendrocytes <- c("Plp1", "Luzp2", "Grik2")
Quies <- c("Spry1", "Notch1", "Hes1", "Calcr")
early_act <- c("Fosb", "Egr1", "Egr2", "Junb", "Myc")
#Markers from Oprescu
Imb <- c("Ctss", "Ctsb", "Ms4a7", "C1qb", "C1qc", "C1qa", "Apoe", "Tyrobp", "Aif1", "Lyz2", "Psap", "Cyba")
Div <- c("Cdk1", "Top2a", "Ccnb2", "Ccna2", "Mki67","Cenpa", "Cenpf", "Prc1", "Stmn1", "Smc4", "Hmgb2", "Ube2c")
Diff <- c("Actc1", "Acta1", "Myh3", "Myog", "Tnnt1", "Ttn", "Myl4", "Tnnt3", "Myl1")
Pericytes <- c("Rgs5", "Notch3", "Cspg4", "Alpl")
Endo <- c("Pecam1", "Kdr", "Ly6a", "Tie1") # Clec14a
Faps <- c("Pdgfra", "Dcn", "Bgn", "Ccn4", "Postn", "Sparc")
#Markers from Mckellar
EndoArt <- c("Fbln5", "Stmn2", "Rbp7", "Sema3g")
EndoCap <- c("Timp4", "Lpl", "Car8")
EndoVein <- c("Lrg1", "Plvap", "Emp1", "Vwf", "Ehd4", "Icam1")

FeaturePlot(so, features = EndoVein, cols = c("gray", "red4"), order = T)
ggsave("Results/D6p/Exp_UMAP/EndoVein_d6p.png", height = 15, width = 14, dpi = 600)



## Rename clusters ####  
#enter names of clusters by order (0 to 20)
new.cluster.ids <- c("MuSC2", "MuSC1", "Myogenic", "Dividing", "Dividing", "Endothelial", "MuSC earlyAct", "MuSC3", "Dividing", "MuSC1", "MuSC1", "Pericytes", "Immune", "Myonuclei", "Faps", "Oligodendrocytes")
names(new.cluster.ids) <- levels(so)
so <- RenameIdents(so, new.cluster.ids)
table(Idents(so))

colorpal <- c("#E093C4","#E0A194", "#DA5172","#E6BC8F","#B95FBB","#D794E0","#A992E0", "#AAC3E3",'#CCB1F1',"red4",'#E6C122', "#7E8EF5")
DimPlot(so, label = T, cols = colorpal) 
ggsave("Results/D6p/UMAP_d6p_anno2.png", height = 5, width = 9, dpi = 600)

#Save Seurat object 
saveRDS(so, file = "SeuratObjects/d6p.rds")


## DGE between MuSC clusters
set.seed(1024)
so_dgeM12 <- FindMarkers(object = so, ident.1 = "MuSC1", ident.2 = "MuSC2", slot = "data")

FeaturePlot(so, features = "Atf3", cols = c("gray", "red4"), order = T)





