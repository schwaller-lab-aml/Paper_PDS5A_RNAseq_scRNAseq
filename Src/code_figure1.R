##### command lines to create the figure 1E
# done by Jonathan Seguin, group of Prof. Schwaller, DBM, UKBB, Basel, Switzerland
# email: jonathan.seguin@unibas.ch, seguin.jonathan@gmail.com
# Thu Feb 15 13:56:41 2024

# prepare the working environment -----------------------------------------------------

## load the libraries -----------------------------------------------------
library(SingleCellExperiment)
library(scater)
library(RColorBrewer)


## load the functions -----------------------------------------------------
source("Src/DE_functions.R")


## prepare the object -----------------------------------------------------

## color palettes
myPalette <- c(brewer.pal(9, "Set1"), brewer.pal(8, "Set2"))
## Palette with 20 colors (+black and white) that do not conflict so much, adapted from https://sashat.me/2017/01/11/list-of-20-simple-distinct-colors/
myPalette2 <-  c('#e6194b', '#4363d8', '#3cb44b', '#984EA3', '#f58231', 
                 '#ffe119', '#F781BF', '#808080', '#98BFDB', '#bcf60c', 
                 '#008080', '#e6beff', '#E5C494', '#000075', '#CD00CD', 
                 '#aaffc3', '#808000', '#9a6324', '#fffac8', '#800000', 
                 '#000000', '#FFA07A')
# Modify one color from Julien's color palett as the grey is often used for NA's
myPalette2[8]="#242626"


# for heatmaps
colors <- colorRampPalette(brewer.pal(9, "Blues"))(100)
colors2 <- colorRampPalette(brewer.pal(9, "Reds"))(100)
colors3 <- colorRampPalette(brewer.pal(9, "Greens"))(100)
colorsBuRd <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)
colorsBuYl <- colorRampPalette(c('#4363d8', '#ffffff', '#ffe119'))(100)
fontsize <- theme(axis.text=element_text(size=12), 
                  axis.title=element_text(size=16), 
                  legend.text=element_text(size=10),
                  legend.key.size = unit(0.2, 'lines'))

# create the output directory for the plot
out_finalFigure <- create_dir("Plot/")


# prepare the datas -----------------------------------------------------

sce_old <- readRDS(file = "Rds/sce_iSEE_withTSNE_Outofmemory.rds")
sce <- readRDS(file = "Rds/sce_withTSNE_29092023.rds")


# figure 1E -----------------------------------------------------

# update UMAP and TSNE
reducedDim(sce, "UMAP") <- reducedDim(sce_old, "UMAP")
reducedDim(sce, "TSNE") <- reducedDim(sce_old, "TSNE")
reducedDim(sce, "TSNE_MONO") <- reducedDim(sce_old, "TSNE_MONO")
reducedDim(sce, "TSNE_GRANU") <- reducedDim(sce_old, "TSNE_GRANU")

# create the group
sce$Group <- paste(sce$Mouse, sce$Day, sce$Type, sce$Batch, sep = "_")

# update the cell annotation
sce$final_annotation = gsub(pattern = "^granu", replacement = "Gran-", sce$final_annotation)
sce$final_annotation = gsub(pattern = "^mono", replacement = "Mono-", sce$final_annotation)
sce$final_annotation = gsub(pattern = "preproB", replacement = "Pre/proB", sce$final_annotation)
sce$final_annotation = gsub(pattern = "GMPgranulocytesprog", replacement = "GMP Gran-restr.", sce$final_annotation)
sce$final_annotation = gsub(pattern = "GMPmonocytesprog", replacement = "GMP Mono-restr.", sce$final_annotation)
sce$final_annotation = gsub(pattern = "MPPStemcell", replacement = "MPP/HSC", sce$final_annotation)
sce$final_annotation = gsub(pattern = "TNK", replacement = "T/NK", sce$final_annotation)

# change the term for the Mouse annotation
sce$Mouse[sce$Mouse == "MF9"] = "KMT2A-MLLT3"

# create the plot
plot <- plotReducedDim(sce, dimred="UMAP", colour_by="final_annotation", point_size = 1) +  fontsize + 
  scale_color_manual(name = "cell annotation",values=myPalette2[1:length(unique(sce$final_annotation))])
saveFigures(fileName = "figure_1E", ggplot = plot, dirPlot = out_finalFigure)
