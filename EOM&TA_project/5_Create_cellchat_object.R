
#Load libraries
library(CellChat)
library(patchwork)
options(stringsAsFactors = FALSE)


#Load merged Seurat object 
library(Seurat)
merged_snsc <- readRDS(file = "Merge_snsc/merged_snsc.rds")
DimPlot(merged_snsc, reduction = "umap", label = F, group.by = "condition", pt.size = 0.5) 


### Subset data to create object ####
#Need to create one cellchat object for each sample 
so <- subset(merged_snsc, subset = condition=="EOM CTR")
DimPlot(so, reduction = "umap", label = F, group.by = "ident", pt.size = 0.5) 
table(Idents(so))

#Prepare input data for CellChat analysis
#For Seurat version >= “5.0.0”, get the normalized data using: seurat_object[["RNA"]]$data
data.input <- so[["SCT"]]@data # normalized data matrix
labels <- Idents(ECseurat)
meta <- data.frame(labels = labels, row.names = names(labels)) # create a dataframe of the cell labels


### Create a CellChat object ####
cellchat <- createCellChat(object = so, group.by = "ident", assay = "SCT")

#Set the ligand-receptor interaction database
CellChatDB <- CellChatDB.mouse 
#showDatabaseCategory(CellChatDB)

#Use all CellChatDB except for "Non-protein Signaling" for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB)

# set the used database in the object
cellchat@DB <- CellChatDB.use

## Preprocessing the expression data for cell-cell communication analysis
# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) 
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)


### CellChat analysis ####
#Compute the communication probability and infer cellular communication network 
#‘trimean’ approximates 25% truncated mean, implying that the average gene expression is zero if the percent of expressed cells in one group is less than 25%. To use 10% truncated mean, USER can set type = "truncatedMean", trim = 0.1. 
#CellChat can also consider the effect of cell proportion in each cell group in the probability calculation. Set population.size = TRUE
cellchat <- computeCommunProb(cellchat, type = "triMean", population.size = TRUE)

#Infer the cell-cell communication at a signaling pathway level
cellchat <- computeCommunProbPathway(cellchat)

#Calculate the aggregated cell-cell communication network
#CellChat calculates the aggregated cell-cell communication network by counting the number of links or summarizing the communication probability. 
cellchat <- aggregateNet(cellchat)

#save cellchat object
saveRDS(cellchat, file = "data/cellchat_EOMCTR.rds")


