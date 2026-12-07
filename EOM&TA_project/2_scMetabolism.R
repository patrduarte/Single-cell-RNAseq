#Load libraries
library(Seurat)
library(RColorBrewer)
library(ggplot2)
library(dplyr)
library(scMetabolism)
library(rsvd)


### Load and set up data ####
load("data/EOM_TA_Q_CACH_ALL_SCALED.R")


#Rename and reorder samples (Idents)
scdata <- RenameIdents(object = EOM_TA_Q_EOM_TA_Cach_dbl_nFeat, 
                                               `EOM_Q` = "EOM CTR", 
                                               `EOM_Cach` = "EOM LLC1",
                                               `TA_Q` = "TA CTR",
                                               `TA_Cach` = "TA LLC1")
rm(EOM_TA_Q_EOM_TA_Cach_dbl_nFeat)

#Define Color palette
colorplt = c("#4596AF", "#A1776C","#A4D3EE", "#E9967A" ) 
names(colorplt) <- c("EOM CTR", "TA CTR", "EOM LLC1", "TA LLC1")


### UMAP clustering ####
DimPlot(scdata, reduction = "umap", label = F, cols = colorplt, group.by = "orig.ident", pt.size = 0.5) 


### Edit function to work properly. Mismatch - Gene names are in all caps in geneSets from Kegg
sc.metabolism.SeuratPD <- function (obj, method = "VISION", imputation = F, ncores = 2,
                                     metabolism.type = "KEGG")
{
  countexp <- GetAssayData(obj, slot='counts')
  countexp <- data.frame(as.matrix(countexp))
  signatures_KEGG_metab <- system.file("data", "KEGG_metabolism_nc.gmt",
                                       package = "scMetabolism")
  signatures_REACTOME_metab <- system.file("data", "REACTOME_metabolism.gmt",
                                           package = "scMetabolism")
  if (metabolism.type == "KEGG") {
    gmtFile <- signatures_KEGG_metab
    cat("Your choice is: KEGG\n")
  }
  if (metabolism.type == "REACTOME") {
    gmtFile <- signatures_REACTOME_metab
    cat("Your choice is: REACTOME\n")
  }
  if (imputation == F) {
    countexp2 <- countexp
  }
  if (imputation == T) {
    cat("Start imputation...\n")
    cat("Citation: George C. Linderman, Jun Zhao, Yuval Kluger. Zero-preserving imputation of scRNA-seq data using low-rank approximation. bioRxiv. doi: https://doi.org/10.1101/397588 \n")
    result.completed <- alra(as.matrix(countexp))
    countexp2 <- result.completed[[3]]
    row.names(countexp2) <- row.names(countexp)
  }
  cat("Start quantify the metabolism activity...\n")
  if (method == "VISION") {
    library(VISION)
    n.umi <- colSums(countexp2)
    scaled_counts <- t(t(countexp2)/n.umi) * median(n.umi)
    vis <- Vision(scaled_counts, signatures = gmtFile)
    options(mc.cores = ncores)
    vis <- analyze(vis)
    signature_exp <- data.frame(t(vis@SigScores))
  }
  if (method == "AUCell") {
    library(AUCell)
    library(GSEABase)
    cells_rankings <- AUCell_buildRankings(as.matrix(countexp2), plotStats = F)
    geneSets <- getGmt(gmtFile)
    cells_rankings@NAMES <- toupper(cells_rankings@NAMES)
    cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings)
    signature_exp <- data.frame(getAUC(cells_AUC))
  }
  if (method == "ssGSEA") {
    library(GSVA)
    library(GSEABase)
    geneSets <- getGmt(gmtFile)
    gsva_es <- gsva(as.matrix(countexp2), geneSets, method = c("ssgsea"),
                    kcdf = c("Poisson"), parallel.sz = ncores)
    signature_exp <- data.frame(gsva_es)
  }
  if (method == "ssGSEA") {
    library(GSVA)
    library(GSEABase)
    geneSets <- getGmt(gmtFile)
    gsva_es <- gsva(as.matrix(countexp2), geneSets, method = c("gsva"),
                    kcdf = c("Poisson"), parallel.sz = ncores)
    signature_exp <- data.frame(gsva_es)
  }
  cat("\nPlease Cite: \nYingcheng Wu, Qiang Gao, et al. Cancer Discovery. 2021. \nhttps://pubmed.ncbi.nlm.nih.gov/34417225/ \n\n")
  obj@assays$METABOLISM$score <- signature_exp
  obj
}


#Quantify single-cell metabolism
countexp.Seurat<-sc.metabolism.SeuratPD(obj = scdata, method = "AUCell", imputation = F, ncores = 2, metabolism.type = "KEGG")


#UMAP
DimPlot.metabolism(obj = countexp.Seurat, pathway = "Glycolysis / Gluconeogenesis", dimention.reduction.type = "umap", dimention.reduction.run = F, size = 1)
DimPlot.metabolism(obj = countexp.Seurat, pathway = "Oxidative phosphorylation", dimention.reduction.type = "umap", dimention.reduction.run = F, size = 1)

#Dotplot
input.pathway<-c("Glycolysis / Gluconeogenesis", "Oxidative phosphorylation", "Citrate cycle (TCA cycle)")
DotPlot.metabolism(obj = countexp.Seurat, pathway = input.pathway, phenotype = "orig.ident", norm = "y") + 
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) + geom_point(aes(size=X3), shape = 21, colour="grey1", stroke=0.5) + scale_colour_gradient(low = "white", high = "red4") +
  theme(axis.text.x = element_text(angle = 0, vjust = 0.5, hjust=0.5), axis.text = element_text(size = 10)) + theme(legend.position = "none")
ggsave("Results/scMetabolism_dotplot.png", width = 5, height = 2, dpi = 600)


#Boxplot
BoxPlot.metabolism(obj = countexp.Seurat, pathway = input.pathway, phenotype = "orig.ident", ncol = 1)









