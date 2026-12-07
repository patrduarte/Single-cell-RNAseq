
### Merge datasets ####
#Load single nuclei data
snseurat <- readRDS(file = "data/SN.rds")

#Load single cell data
scseurat <- readRDS(file = "data/SC.rds")

## Merge Based on Normalized Data
#Use merge.data = TRUE, to merge the normalized data matrices in addition to the raw count matrices (default)
merged_snsc <- merge(snseurat, y = scseurat, add.cell.ids = c("sn", "sc"), project = "SNSC", merge.data = F)
table(Idents(merged_snsc))

#delete existing assays
DefaultAssay(merged_snsc) <- "RNA"
merged_snsc[['integrated']] <- NULL
merged_snsc[['SCT']] <- NULL

library(future)
options(future.globals.maxSize = 1000 * 1024^2)
# run sctransform
merged_snsc <- SCTransform(merged_snsc, verbose = FALSE, vst.flavor = 'v1')


## Dimensional reduction ####
library(ggplot2)
merged_snsc <- RunPCA(merged_snsc, verbose = FALSE)
ElbowPlot(merged_snsc, ndims = 50)

merged_snsc <- FindNeighbors(merged_snsc, dims = 1:25)
merged_snsc <- FindClusters(merged_snsc, resolution = 0.4)
merged_snsc <- RunUMAP(merged_snsc, dims = 1:25)


DimPlot(merged_snsc, reduction = "umap", cols = c("#F5ABA9", "#F5C050", "#7E8EF5"))
ggsave("UMAP_mergedsnsc.pdf", width = 6, height = 4)

DimPlot(merged_snsc, reduction = "umap", label = F, group.by = "ident", pt.size = 0.5) 


#Check gene expression
FeaturePlot(merged_snsc, features = "Ttn")

VlnPlot(merged_snsc, features = "Fbxo32", split.by = "condition")

#Rename merged idents
merged_snsc <- RenameIdents(object = merged_snsc, `0` = "MuSC",
                                                  `1` = "MuSC",
                            `2` = "FAPS",
                            `3` = "Myonuclei",
                            `4` = "Myonuclei",
                            `5` = "MuSC",
                            `6` = "MuSC",
                            `7` = "FAPS",
                            `8` = "Myonuclei",
                            `9` = "Myonuclei",
                            `10` = "MuSC",
                            `11` = "FAPS",
                            `12` = "FAPS",
                            `13` = "FAPS")

#Save merged object
saveRDS(merged_snsc, file = "data/merged_snsc.rds")




