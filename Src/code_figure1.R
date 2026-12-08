##### command lines to create the figure 1E
# done by Jonathan Seguin, group of Prof. Schwaller, DBM, UKBB, Basel, Switzerland
# email: jonathan.seguin@unibas.ch, seguin.jonathan@gmail.com
# Thu Feb 15 13:56:41 2024

# prepare the working environment -----------------------------------------------------

## load the libraries -----------------------------------------------------
library(SingleCellExperiment)
library(scater)
library(RColorBrewer)
library(readxl)
library(stringr)
library(enrichplot)
library(fgsea)
library(DOSE)
library(qvalue)
library(enrichit)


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

# load the rds files
sce_old <- readRDS(file = "Rds/sce_iSEE_withTSNE_Outofmemory.rds")
sce <- readRDS(file = "Rds/sce_withTSNE_29092023.rds")
fits <- readRDS(file = "Rds/edgeR_fits_annotations_allcomp.rds")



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


# figure 1F -----------------------------------------------------
# see with Menghan



# figure 1G -----------------------------------------------------
# see with Menghan




# figure 1H -----------------------------------------------------
# see with Menghan
# --> final_figure_Fede_paper.R, line 2854

# load the metatable
metatable <- readRDS(file = "Output/Metatable/metatable_FDR0.1.rds")



# create the GSEAresult object from fgsea result 
# adapted from DOSE:::GSEA_fgsea function
getGSEAResult <- function(fgseaRes, custom_pathways, geneList_GSEA){
  
  # convert to the gseaResult object
  p.adj <- fgseaRes$padj
  qvalues <- DOSE:::calculate_qvalue(fgseaRes$pval)
  
  # Description <- TERM2NAME(fgseaRes$pathway, USER_DATA)
  Description <- fgseaRes$pathway
  params <- list(pvalueCutoff = 0.05,  exponent = 1, 
                 minGSSize = 1, maxGSSize = length(geneList_GSEA)-1)
  res <- data.frame(ID = Description, Description = Description, 
                    setSize = fgseaRes$size, enrichmentScore = fgseaRes$ES, 
                    NES = fgseaRes$NES, pvalue = fgseaRes$pval, p.adjust = p.adj, 
                    qvalue = qvalues, stringsAsFactors = FALSE)
  res <- res[!is.na(res$pvalue), ]
  idx <- order(res$p.adjust, -abs(res$NES), decreasing = FALSE)
  res <- res[idx, ]
  
  if (nrow(res) == 0) {
    message("no term enriched found!")
    return(new("gseaResult", result = res, geneSets = custom_pathways, 
               geneList = geneList_GSEA, params = params, readable = FALSE))
  } else{
    row.names(res) <- res$ID
    observed_info <- lapply(custom_pathways[res$Description], function(gs) DOSE:::gseaScores(geneSet = gs, 
                                                                                            geneList = geneList_GSEA, exponent = 1))
    # observed_info <- lapply(custom_pathways[res$Description], function(gs)
      # gseaScores_local(geneList = geneList_GSEA, geneSet = gs, exponent = 1))
    ledge <- DOSE:::leading_edge(observed_info)
    res$rank <- ledge$rank
    res$leading_edge <- ledge$leading_edge
    res$core_enrichment <- sapply(ledge$core_enrichment, paste0, 
                                  collapse = "/")
    
    gseaResult_custom <- new("gseaResult", result = res, geneSets = custom_pathways, geneList = geneList_GSEA, 
                             params = params, readable = FALSE)
    
    # return the object
    return(gseaResult_custom)
    
  }
  
}


# create GSEAplot2 for the Federica's paper
saveGseaPlot2_paper <- function(gseaResult_custom, geneSetID, Dir_custom){
  
  # update the theme
  updated_theme <- theme(plot.title = element_text(hjust = 0.2, size = 30),
                         axis.title = element_text(size = 22),
                         axis.text = element_text(size = 20))
  
  # create the plot
  plot <- gseaplot2(x = gseaResult_custom, geneSetID = geneSetID, title = geneSetID)
  
  # update the plot
  plot[[1]] = plot[[1]] + updated_theme
  plot[[3]] = plot[[3]] + updated_theme
  
  # save the plot in the files
  saveFigures(fileName = paste0("gseaplot2_GSEA_", gsub(pattern = " ", replacement = "_", geneSetID), "_paper_fig"),
              ggplot = plot, dirPlot = Dir_custom, A4 = T)
  
}


# perform the GSEA analyses for the custom pathways
getGSEA_custom <- function(custom_pathways, geneList_GSEA, Dir_custom, name){
  
  # perform the GSEA analysis
  fgseaRes <- fgsea(pathways = custom_pathways, stats = geneList_GSEA,  nPermSimple = 5000)
  
  # get the corresponding gseaResult object
  gseaResult_custom <- getGSEAResult(fgseaRes = fgseaRes, custom_pathways, geneList_GSEA)
  
  # create the custom GSEA output dir
  plotDir_GSEA <- create_dir(path = file.path(Dir_custom, name))
  
  # plot the enrichment
  for(enrich in names(custom_pathways)){
    
    # message for the pathway analysis
    print(paste0(date(), ": Analysis of ", enrich, " in progress..."))
    
    # define the filename
    filename <- gsub(pattern = " ", replacement = "_", enrich)
    filename = paste0("GSEA_", filename, "_", name)
    saveFigures(fileName = filename, ggplot = plotEnrichment(custom_pathways[[enrich]], geneList_GSEA) + 
                  labs(title = enrich), dirPlot = plotDir_GSEA, A4 = T)
    
    # create the gseaplot2 figure
    gsea_plot2 <- gseaplot2(gseaResult_custom, geneSetID = enrich, title = enrich)
    
    # save the figure in files
    saveFigures(fileName = paste0("gseaplot2_", filename), ggplot = gsea_plot2, 
                dirPlot = plotDir_GSEA, A4 = T)
    print(paste0(date(), ": Analysis of ", enrich, " done."))
  }
  
  # save the fGSEA results in excel file
  write_xlsx(fgseaRes, path = file.path(plotDir_GSEA, paste0("GSEA_custom_result_", name, ".xlsx")))
  
  # return the fGSEA result 
  return(fgseaRes)
  
}


# load the l-GMP genes list 
l_GMP_up <- read.table(file = "Input/LSC_gene_marker/Geo2R/GSE3725/GMPvsL-GMP/Up_DEG_L-GMPvsGMP_FDR1%.txt", header = F)
l_GMP_up = unique(l_GMP_up)
l_GMP_up = str_to_title(l_GMP_up$V1)
# read the gene list for the AML up
AML_up <- read_xlsx(path = "Input/LSC_gene_marker/PlosBiology/journal.pbio.3002088.s013.xlsx", sheet = "Fig 1F", skip = 1)
AML_up <- as.vector(na.omit(AML_up$AML_UP_signature))
AML_up = str_to_title(unique(AML_up))
# read the gene list for the AML up
GMP_like <- read_xlsx(path = "Input/LSC_gene_marker/PlosBiology/journal.pbio.3002088.s013.xlsx", sheet = "Fig 3C", skip = 1)
GMP_like <- as.vector(na.omit(GMP_like$`GMP like sig`))
GMP_like = str_to_title(unique(GMP_like))
# read the gene list for the Somervaille positively correlated
LSC_pos <- read_xlsx(path = "Input/LSC_gene_marker/Journal_Stem_cell_Somervaille/LSC_genes_list.xlsx", sheet = "positively_correlated", col_names = T)
LSC_pos <- as.vector(na.omit(LSC_pos$`Gene Symbol`))
LSC_pos = str_to_title(unique(LSC_pos))


# create the custom pathways
custom_GSEA_pathways_gene_lists <- list("l-GMP up" = l_GMP_up,
                                        "AML up" = AML_up,
                                        "GMP like" = GMP_like,
                                        "LSC pos" = LSC_pos)


# do the GSEA for each comparison
for(comp in names(fits)){
  
  # starting message
  message(paste0(date(), "; start the GSEA for the comparison ", comp))
  
  # change the comparison name
  dir_name <- gsub(pattern = "\\.", replacement = "_", comp)
  
  # create the output directory
  out_GSEA <- create_dir(path = file.path(out_finalFigure, "GSEA_custom_v2"))
  
  # select the data.frame 
  tmp_dt <- as.data.frame(fits[[comp]])
  
  # create the list of genes for GSEA
  subtable <- tmp_dt[!is.na(tmp_dt$SYMBOL),]
  rank_val = subtable$logFC / abs(subtable$logFC) * (-log10(subtable$PValue))
  id_FC <- order(rank_val, decreasing = T)
  FC <-  rank_val[id_FC]
  names(FC) <- str_to_title(subtable$SYMBOL[id_FC])
  
  # remove the NA value
  FC = FC[!is.na(FC)]
  
  # perform the GSEA analysis
  fgseaRes <- fgsea(pathways = custom_GSEA_pathways_gene_lists, stats = FC)
  
  # perform the custom GSEA
  fgsea_result <- getGSEA_custom(custom_pathways = custom_GSEA_pathways_gene_lists, geneList_GSEA = FC,
                                 Dir_custom = out_GSEA, name = comp)
  

  # save the result in the excel file
  write_xlsx(x = as.data.frame(fgseaRes), path = file.path(out_GSEA, "fGSEA_result.xlsx"), col_names = T, format_headers = T)
  
  # save the fgsearesult in rds file
  saveRDS(fgsea_result, file = file.path(out_GSEA, "fgsea_result.rds"))
  
  gseaResult_custom <- getGSEAResult(fgseaRes = fgsea_result, 
                                     custom_pathways = custom_GSEA_pathways_gene_lists, 
                                     geneList_GSEA = FC)
  list_path <- names(custom_GSEA_pathways_gene_lists)
  sapply(list_path, function(x) saveGseaPlot2_paper(gseaResult_custom, geneSetID = x, Dir_custom = out_GSEA))
  
  # starting message
  message(paste0(date(), "; finish the GSEA for the comparison ", comp))
  
  
}

