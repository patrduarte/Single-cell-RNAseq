
#Load libraries
library(CellChat)
library(patchwork)
library(ggplot2)


## Prep dataset ###
#load cellchat objects to merge
cellchat.EOMLLC1 <- readRDS("data/cellchat_EOMLLC1.rds")
cellchat.TALLC1 <- readRDS("data/cellchat_TALLC1.rds")

#create a list of objects
object.list <- list(EOMLLC1 = cellchat.EOMLLC1, TALLC1 = cellchat.TALLC1)
#merge cellchat objects
cellchat <- mergeCellChat(object.list, add.names = names(object.list))



### Identify altered interactions and cell populations ####
##Compare the total number of interactions and interaction strength
#barplot
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), color.use = c("#A4D3EE", "#E9967A"))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight", color.use = c("#A4D3EE", "#E9967A"))
gg1 + gg2


#circle plot 
#red (or blue) colored edges represent increased (or decreased) signaling in the second dataset compared to the first one.
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))

#Heatmap 
gg1 <- netVisual_heatmap(cellchat)
gg2 <- netVisual_heatmap(cellchat, measure = "weight")
gg1 + gg2


#Circle plot showing the number of interactions or interaction strength
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= T, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}



### Identify cell populations with significant changes in sending or receiving signals ####
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
#weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
weight.MinMax <- c(min(20), max(120))
gg1 <- netAnalysis_computeCentrality(cellchat.EOMLLC1)
gg2 <- netAnalysis_signalingRole_scatter(gg1, title = "EOMLLC1", weight.MinMax = weight.MinMax, color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))
gg3 <- netAnalysis_computeCentrality(cellchat.TALLC1)
gg4 <- netAnalysis_signalingRole_scatter(gg3, title = "TALLC1", weight.MinMax = weight.MinMax, color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))
gg2 + gg4


#Identify the signaling changes of specific cell populations
object.list[[1]] <- netAnalysis_computeCentrality(cellchat.EOMLLC1)
object.list[[2]] <- netAnalysis_computeCentrality(cellchat.TALLC1)
pp1 <- netAnalysis_signalingChanges_scatter(object.list, idents.use = "MuSC", color.use = c("gray", "#A4D3EE", "#E9967A"))
pp2 <- netAnalysis_signalingChanges_scatter(object.list, idents.use = "FAPS", color.use = c("gray", "#A4D3EE", "#E9967A"))
pp3 <- netAnalysis_signalingChanges_scatter(object.list, idents.use = "Myonuclei", color.use = c("gray", "#A4D3EE", "#E9967A"))
pp1
pp2
pp3


#Identify signaling groups based on functional similarity; can also screen for "structural" similarity
cellchat <- computeNetSimilarityPairwise(cellchat, type = "functional")
cellchat <- netEmbedding(cellchat, type = "functional")
cellchat <- netClustering(cellchat, type = "functional")
# Visualization in 2D-space
netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 3.5)
netVisual_embeddingPairwiseZoomIn(cellchat, type = "functional", nCol = 2)



## Identify differential signaling pathways ####
##Compare the overall information flow of each signaling pathway or ligand-receptor pair
gg1 <- rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE, color.use = c("#A4D3EE", "#E9967A"))
gg2 <- rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE, color.use = c("#A4D3EE", "#E9967A"))
gg1 + gg2


##Compare signaling patterns associated with each cell population
library(ComplexHeatmap)
i = 1
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
#Outgoing signaling
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i], width = 5, height = 8, color.heatmap = "RdPu", color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i+1], width = 5, height = 8, color.heatmap = "RdPu", color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
#Incoming signaling
ht3 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i], width = 5, height = 8, color.heatmap = "RdPu", color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))
ht4 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i+1], width = 5, height = 8, color.heatmap = "RdPu", color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))
draw(ht3 + ht4, ht_gap = unit(0.5, "cm"))


## Differential signaling interaction of specific pathways
pathways.show <- c("IGF") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
}
netVisual_aggregate(object.list[[2]], signaling = pathways.show, layout = "circle", edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[2]))



###Identify dysfunctional signaling by comparing the communication probabilities
netVisual_bubble(cellchat, comparison = c(1, 2), angle.x = 45)

##Identify the up-regulated (increased) and down-regulated (decreased) signaling ligand-receptor pairs
#The increased signaling means these signaling have higher communication probability (strength) in the second dataset compared to the first 
gg1 <- netVisual_bubble(cellchat,  sources.use = "FAPS", targets.use = c("Myonuclei", "FAPS", "MuSC"), comparison = c(1, 2), max.dataset = 2, title.name = "Increased signaling in TA LLC1", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat, sources.use = "FAPS", targets.use = c("Myonuclei", "FAPS", "MuSC"), comparison = c(1, 2), max.dataset = 1, title.name = "Decreased signaling in TA LLC1", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg1 + gg2



### Identify dysfunctional signaling by using differential expression analysis ####
# define a positive dataset, i.e., the dataset with positive fold change against the other dataset
pos.dataset = "EOMLLC1"
# define a char name used for storing the results of differential expression analysis
features.name = paste0(pos.dataset, ".merged")
# perform differential expression analysis
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset, features.name = features.name, only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.05,thresh.p = 0.05, group.DE.combined = FALSE) 
# map the results of differential expression analysis onto the inferred cell-cell communications to easily manage/subset the ligand-receptor pairs of interest
net <- netMappingDEG(cellchat, features.name = features.name, variable.all = TRUE)
# extract the ligand-receptor pairs with upregulated ligands in EOMLLC1
net.up <- subsetCommunication(cellchat, net = net, datasets = "EOMLLC1",ligand.logFC = 0.05, receptor.logFC = NULL)
# extract the ligand-receptor pairs with upregulated ligands and upregulated receptors in TALLC1, i.e.,downregulated in EOMLLC1
net.down <- subsetCommunication(cellchat, net = net, datasets = "TALLC1",ligand.logFC = -0.05, receptor.logFC = NULL)
#deconvolution to obtain the individual signaling genes
gene.up <- extractGeneSubsetFromPair(net.up, cellchat)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat)



#Visualize the up and down-regulated signaling ligand-receptor pairs using Chord diagram
#by source pop
netVisual_chord_gene(object.list[[1]], sources.use = "MuSC", targets.use = c("MuSC", "Myonuclei", "FAPS"), slot.name = 'net', net = net.up,  lab.cex = 1, small.gap = 3, title.name = paste0("Up-regulated signaling in ", names(object.list)[1]), color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))
netVisual_chord_gene(object.list[[2]], sources.use = "FAPS", targets.use = c("Myonuclei"), slot.name = 'net', net = net.down, lab.cex = 0.7, small.gap = 5, title.name = paste0("Down-regulated signaling in ", names(object.list)[1]), color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))

#by target pop
netVisual_chord_gene(object.list[[1]], targets.use = "Myonuclei", slot.name = 'net', net = net.up, lab.cex = 1.2, small.gap = 5, big.gap = 10, title.name = paste0("Up-regulated signaling in ", names(object.list)[1]), color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"), legend.pos.x = 10)
netVisual_chord_gene(object.list[[2]], targets.use = "Myonuclei", slot.name = 'net', net = net.down, lab.cex = 1, small.gap = 5, big.gap = 10, title.name = paste0("Up-regulated signaling in ", names(object.list)[2]), color.use = c("#F5ABA9", "#F5C050", "#7E8EF5"))



## Chord diagram comparing interactions between cell groups
# All outgoing signaling pairs
cd1 <- netVisual_chord_gene(object.list[[1]], sources.use = "MuSC", targets.use = c("FAPS", "Myonuclei", "MuSC"), lab.cex = 0.7, title.name = paste0("Outgoing signaling - ", names(object.list)[1]), legend.pos.x = 10)
cd1
cd2 <- netVisual_chord_gene(object.list[[2]], sources.use = "MuSC", targets.use = c("FAPS", "Myonuclei", "MuSC"), lab.cex = 0.5, title.name = paste0("Outgoing signaling - ", names(object.list)[2]))
cd2

# show all the signaling pathways sending to target pop
par(mfrow = c(1, 2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], targets.use = "Myonuclei", slot.name = "net", title.name = paste0("Signaling pathways sending to Myonuclei - ", names(object.list)[i]), legend.pos.x = 10, small.gap = 5)
}

netVisual_chord_gene(object.list[[2]], targets.use = "Myonuclei", slot.name = "net", title.name = paste0("Signaling pathways sending to Myonuclei - ", names(object.list)[2]), legend.pos.x = 10, small.gap = 5)


## Compare the signaling gene expression distribution between different datasets ####
cellchat@meta$datasets = factor(cellchat@meta$datasets, levels = c("EOM LLC1", "TA LLC1")) # set factor level
plotGeneExpression(cellchat, features = c("Igf1", "Igf1r", "Igf2r"), split.by = "condition", type = "violin", color.use = c("#A4D3EE", "#E9967A") )
plotGeneExpression(cellchat, signaling = "ANGPTL", split.by = "condition", type = "violin", color.use = c("#A4D3EE", "#E9967A") )
