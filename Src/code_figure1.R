##### command lines to create the figure 1 and Suppl. Figure 1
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
library(edgeR)
library(tidyverse)
library(ggrepel)
library(UpSetR)
library(KEGGREST)
library(openxlsx)
library(readxl)
library(Seurat)
library(viridis)
library(scCustomize)


## load the functions -----------------------------------------------------
source("Src/DE_functions.R")

# update the annotation name
update_AnnotationName <- function(annot){
  if(grepl("GMP", annot)){
    annot_name = gsub(pattern = "GMPgranulocytesprog", replacement = "GMP-Gran", annot)
    annot_name = gsub(pattern = "GMPmonocytesprog", replacement = "GMP-Mono", annot_name)  
  } else {
    annot_name = gsub(pattern = "^granu", replacement = "Gran-", annot)
    annot_name = gsub(pattern = "^mono", replacement = "Mono-", annot_name)
    annot_name = gsub(pattern = "MPPStemcell", replacement = "HSC/MPP", annot_name)
    annot_name = gsub(pattern = "TNK", replacement = "T/NK", annot_name)
    annot_name = gsub(pattern = "preproB", replacement = "pre-/proB", annot_name)
  }
  
  return(annot_name)  
}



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
out_finalFigure <- create_dir("Plot")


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
sce$final_annotation = gsub(pattern = "GMPgranulocytesprog", replacement = "GMP-Gran", sce$final_annotation)
sce$final_annotation = gsub(pattern = "GMPmonocytesprog", replacement = "GMP-Mono", sce$final_annotation)
sce$final_annotation = gsub(pattern = "MPPStemcell", replacement = "MPP/HSC", sce$final_annotation)
sce$final_annotation = gsub(pattern = "TNK", replacement = "T/NK", sce$final_annotation)

# change the term for the Mouse annotation
sce$Mouse[sce$Mouse == "MF9"] = "KMT2A-MLLT3"

# create the plot
plot <- plotReducedDim(sce, dimred="UMAP", colour_by="final_annotation", point_size = 1) +  fontsize + 
  scale_color_manual(name = "cell annotation",values=myPalette2[1:length(unique(sce$final_annotation))])
saveFigures(fileName = "figure_1E", ggplot = plot, dirPlot = file.path(out_finalFigure, "Fig1E"))


# figure 1F -----------------------------------------------------
# see with Menghan
# file name percent_Celltype_MouseDay_mergeControl_heatmap.pdf


# figure 1G et suppl. figure 1L -----------------------------------------------------
# see with Menghan
# file name percent_Celltype_MouseDay_mergeControl_boxplotAll_rmTechRep_v2.pdf


# figure 1H -----------------------------------------------------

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



# figure 1I,J,M,N, Suppl 1N-Q -----------------------------------------------------

# create a customized volcanoplots function based on getVocanoplot coming from the DE_functions.R
getVolcanoplot_paper <-  function(dgeobject, FC = NULL, FDR_cutoff= 0.05, genes = NULL, 
                                  addGenes = T, setAxis = F, nbGenes = NULL,
                                  yaxis = NULL, xaxis = NULL, title = NULL){
  #### check the parameters
  
  # check dgeobject
  if(is.data.frame(dgeobject)){
    dge_DEG <- dgeobject
  } else if(class(dgeobject) == "DGELRT"){
    dge_DEG <- as.data.frame(topTags(dgeobject, n = nrow(dgeobject)))
  } else stop("dgeobject is not a dataframe or a DGELRT object (see EdgeR package documentation for more details")
  
  # check FDR
  if(!is.numeric(dge_DEG$FDR)) stop("FDR must be numeric")
  
  # check genes
  if(!is.logical(addGenes)) stop("addGenes must be boolean")
  if(addGenes & (!is.null(genes))){
    if(is.character(genes)){
      if(!is.vector(genes)) stop("genes must be a vector")
    } else stop("genes must contain character")
  }
  
  # check setAxis
  if(!is.logical(setAxis)) stop("setAxis must be boolean")
  
  # check the nbGenes
  if(addGenes & (!is.null(nbGenes))){
    if(!is.numeric(nbGenes)) stop("nbGenes must be numeric")
  }
  
  # check the y-axis
  if((!is.numeric(yaxis)) & (!is.null(yaxis))){
    stop("y-axis is not a numerical values!")
  } else if((is.numeric(yaxis)) & (!is.null(yaxis))){
    if(length(yaxis) != 2){
      stop("yaxis must be a vector of length 2.")
    }
  }
  
  # add the colors
  dge_DEG$color <- "gray60"
  dge_DEG$color[(dge_DEG$FDR <= FDR_cutoff) & (dge_DEG$logFC <= 0)] <- "darkblue"
  dge_DEG$color[(dge_DEG$FDR <= FDR_cutoff) & (dge_DEG$logFC >= 0)] <- "red"
  
  # count the DEG
  list_count_DEG <- list("Up" = nrow(filter(dge_DEG, color == "red")),
                         "Down" = nrow(filter(dge_DEG, color == "darkblue")))
  
  
  # select genes to display
  if(addGenes){
    
    # select the genes
    if(is.null(genes)){
      all_genes <- dge_DEG$SYMBOL[dge_DEG$FDR <= FDR_cutoff]  
    }
    
    # select genes according to the count
    if(!is.null(nbGenes)){
      
      # select the dataframe according to the FDR
      tmp_data <- dge_DEG[dge_DEG$FDR <= FDR_cutoff,]  
      
      # select the ordered genes
      tmp_genes <- tmp_data$SYMBOL[order(tmp_data$FDR)]
      
      # remove genes already selected
      if(!is.null(genes)) tmp_genes <- tmp_genes[!(tmp_genes %in% genes)]
      
      # select the genes according to the nbGenes
      if(nbGenes < length(tmp_genes)){
        tmp_genes <- head(tmp_genes, n= nbGenes)
      }
      
      # concatenate the genes
      if(!is.null(genes)){
        genes <- c(genes, tmp_genes)
      } else genes <- tmp_genes
    } else if(is.null(genes)) genes <- all_genes
  }
  
  volcano <- ggplot(dge_DEG, aes(x=logFC, y=-log10(FDR), color=color)) + 
    theme_bw() + geom_point(alpha=0.5, color=dge_DEG$color, size = 3) + 
    geom_hline(yintercept = -log10(FDR_cutoff)) + 
    #geom_text(x = xaxis[1], y = yaxis[2], label= paste0("# down = ", list_count_DEG$Down), color = "darkblue", hjust = 0, size = 8) +
    #geom_text(x = xaxis[2], y = yaxis[2], label= paste0("# up = ", list_count_DEG$Up), color = "red", hjust = 1, size = 8) +
    annotate(geom = "text", x = xaxis[1], y = yaxis[2], label= paste0("# down = ", list_count_DEG$Down), color = "darkblue", hjust = 0, size = 8) +
    annotate(geom = "text", x = xaxis[2], y = yaxis[2], label= paste0("# up = ", list_count_DEG$Up), color = "red", hjust = 1, size = 8) +
    theme(plot.title = element_text(hjust = 0.5, size = 30),
          axis.title = element_text(size = 22, colour = "black"),
          axis.text = element_text(size = 20, colour = "black"),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          panel.border = element_rect(colour = "black", linewidth = 1)) +
    xlab("log2 (FC)") + ylab("-log10 (FDR)") +
    geom_vline(xintercept = 0) 
  
  # add genes  
  # select significant genes
  genes <- intersect(dge_DEG$SYMBOL[dge_DEG$FDR <= FDR_cutoff], genes)
  if(addGenes){
    volcano <- volcano +
      geom_label_repel(data=subset(dge_DEG[dge_DEG$SYMBOL %in% genes,]), 
                       color="black", aes(label=SYMBOL), size =8) #,min.segment.length = Inf)
  } 
  
  
  # set the x-axis
  if(setAxis){
    
    # get the max values
    max_x <- ceiling(max(na.omit(abs(dge_DEG$logFC))))
    volcano <- volcano + xlim(-max_x, max_x)
  }
  if(!is.null(xaxis)){
    volcano <- volcano + xlim(xaxis)
  }
  #volcano <- volcano + ggtitle(title)
  
  # set the y-axis
  if(!is.null(yaxis)){
    volcano <- volcano + ylim(yaxis)
  }
  
  # add the title
  if(!is.null(title)){
    volcano <- volcano + ggtitle(title)
  }
  
  # return the plot
  return(volcano)
}

##### function to convert a fit object to a dataframe
# fit, fit object, object created by edgeR package
# FDR, numeric value, indicate the cut-off to use for the FDR (NULL by defaults)
# tibble, boolean value, indicate if the dataframe must be converted as tibble object
#### return the dataframe
getFit2DT <- function(fit, FDR = NULL, tibble = F){
  
  # create the dataframe
  if(is.null(FDR)){
    tmp_table <- as.data.frame(topTags(fit, n=nrow(fit)))
  } else {
    if(!is.numeric(FDR)){
      stop("FDR must be numeric!")
    } else {
      tmp_table <- as.data.frame(topTags(fit, n=nrow(fit), p.value = FDR))
    }
  }
  
  # convert as tibble
  tmp_table <- as_tibble(tmp_table)
  
  # return the dataframe
  return(tmp_table)
  
}

# create the master list for the Crispr-cas9 experiments
master_list_Gene_volc <- c("Hoxa9", "Meis1", "Pbx3", "Flt3", "Myc", "Pds5a", "iKMT2A-MLLT3")
master_list_Crispr_woNipbl <- c("Baz1a", "Cd300lb", "Cd37", "Cd63", "Chd9", "Cnbp", "Dgkg",
                                "Dsp", "Epha7", "Erlin1",  "Esco2", "Fgr", "Gas7", "Gfi1",
                                "Hipk3", "Hoxa9", "Hpgd", "Igf2bp3", "Inppl1",  
                                "Meis1", "Nrg4", "Nxt2", "Olfm4", "Pbx3", "Pde3b",
                                "Pds5a", "Pecam1", "Rev1", "Rnf220", "Sgk3", "Sh3kbp1", 
                                "Slc38a1", "Tln1","Tm7sf3", "Tsc22d2", "Vcam1", "iKMT2A-MLLT3") # remove Itgam?


# find the limit for the volcanoplots
xmax <- 0 
ymax <- 0 
for(name in names(fits)[grep(pattern = "D60", names(fits))]){
  
  #  select the table
  tmp_table <- getFit2DT(fits[[name]])
  
  # check the xmax 
  if(xmax < max(abs(tmp_table$logFC))){
    xmax = max(abs(tmp_table$logFC))
  }
  if(ymax < max(-log10(tmp_table$FDR))){
    ymax = max(-log10(tmp_table$FDR))
  }
  
}

# create the output directory
dir_volcanoplot <- create_dir(path = file.path(out_finalFigure, "Volcanoplot"))

# create the volcanoplots
for(name in names(fits)[grep(pattern = "D60", names(fits))]){
  
  # print starting message
  print(paste0(date(), "; start to create the volcanoplot for ", name))
  
  # print starting message
  print(paste0(date(), "; start to create the volcanoplot of new list genes for ", name))
  
  # create the title
  new_title <- paste(unlist(strsplit(name, split = "\\.")), collapse = " ")
  new_title = gsub(pattern = " D", " (Day ", new_title)
  new_title = paste0(new_title, ")")
  new_title = update_AnnotationName(annot = new_title)
  
  # update the MLL-AF) to iKMT2A-MLLT3
  dt = fits[[name]]
  dt$genes$SYMBOL[grep(pattern = "MLL-AF9", dt$genes$GENEID)] = "iKMT2A-MLLT3"
  
  # get the volcanoplot
  tmp_volcano <- getVolcanoplot_paper(dt, setAxis = F, 
                                      yaxis = c(0, ymax), xaxis = c(-xmax, xmax), 
                                      FDR_cutoff = 0.1, genes = c(as.vector(master_list_Gene_volc)),
                                      title = new_title)
  
  #tmp_volcano 
  
  # replace the name for the file name
  filename <- gsub(pattern = "\\.", replacement = "_", name)
  
  # print the volcanoplot
  saveFigures(fileName = paste0("volcanoplot_FDR0.1_newListGenes_", filename), ggplot = tmp_volcano, 
              dirPlot = dir_volcanoplot, A4 = F)
  
  # print ending message
  print(paste0(date(), "; the volcanoplot for ", name, " was saved!"))
  
  
}



# find the limit for the volcanoplots
xmax <- 0 
ymax <- 0 
for(name in names(fits)[grep(pattern = "D10", names(fits))]){
  
  #  select the table
  tmp_table <- getFit2DT(fits[[name]])
  
  # check the xmax 
  if(xmax < max(abs(tmp_table$logFC))){
    xmax = max(abs(tmp_table$logFC))
  }
  if(ymax < max(-log10(tmp_table$FDR))){
    ymax = max(-log10(tmp_table$FDR))
  }
  
}


# create the volcanoplots
for(name in names(fits)[grep(pattern = "D10", names(fits))]){
  
  # print starting message
  print(paste0(date(), "; start to create the volcanoplot for ", name))
  
  # print starting message
  print(paste0(date(), "; start to create the volcanoplot of new list genes for ", name))
  
  # create the title
  new_title <- paste(unlist(strsplit(name, split = "\\.")), collapse = " ")
  new_title = gsub(pattern = " D", " (Day ", new_title)
  new_title = paste0(new_title, ")")
  new_title = update_AnnotationName(annot = new_title)
  
  # update the MLL-AF) to iKMT2A-MLLT3
  dt = fits[[name]]
  dt$genes$SYMBOL[grep(pattern = "MLL-AF9", dt$genes$GENEID)] = "iKMT2A-MLLT3"
  
  # get the volcanoplot
  tmp_volcano <- getVolcanoplot_paper(dt, setAxis = F, 
                                      yaxis = c(0, ymax), xaxis = c(-xmax, xmax), 
                                      FDR_cutoff = 0.1, genes = c(as.vector(master_list_Gene_volc)),
                                      title = new_title)
  
  # replace the name for the file name
  filename <- gsub(pattern = "\\.", replacement = "_", name)
  
  # print the volcanoplot
  saveFigures(fileName = paste0("volcanoplot_FDR0.1_newListGenes_", filename), ggplot = tmp_volcano, 
              dirPlot = dir_volcanoplot, A4 = F)
  
  # print ending message
  print(paste0(date(), "; the volcanoplot for ", name, " was saved!"))
  
  
}



# figure 1K and O -----------------------------------------------------


# create the output directory
dir_upset <- create_dir(path = file.path(out_finalFigure, "Fig1K_1O"))

# create the list to save the tables
list_dt <- NULL

# save the results in the list
for(name in names(fits)){
  
  # save the dataframe 
  dt <- as.data.frame(topTags(fits[[name]],
                              p.value = 0.1, 
                              n = nrow(fits[[name]])))
  
  # add the table in the list
  list_dt <- c(list_dt, list(dt))
  
}
names(list_dt) = names(fits)

# count the DEG per cluster
dt_counts_DEG <- data.frame("comparison" = names(list_dt),
                            "cluster" = sapply(names(list_dt), function(x) strsplit(x, split = ".", fixed = T)[[1]][1]),
                            "day" = sapply(names(list_dt), function(x) strsplit(x, split = ".", fixed = T)[[1]][2]))
dt_counts_DEG$"# DEG" = unlist(lapply(list_dt, function(x)nrow(x)))

# get the clusters
sel_annotation <- names(list_dt)[grep(pattern = "GMP", names(list_dt))]
sel_annotation <- c(sel_annotation, names(list_dt)[grep(pattern = "granu[1,2]", names(list_dt))])
sel_annotation <- c(sel_annotation, names(list_dt)[grep(pattern = "mono1", names(list_dt))])

# select the list dt for the upset
upset_list_dt <- list_dt[sel_annotation]

# select all genes names at D60
gene_names <- unique(unlist(lapply(upset_list_dt, function(x)rownames(x))))


# initialize the dataframe for the upset plot
mat_upset <- matrix(F, nrow = length(gene_names), ncol = length(sel_annotation), dimnames = list(gene_names, sel_annotation))
dt_upset <- cbind("Genes" = rownames(mat_upset), as.data.frame(mat_upset))


# create the loop for the D10
for(annot in colnames(dt_upset)[-1]){
  
  dt_upset[, annot] = dt_upset$Genes %in% rownames(upset_list_dt[[annot]])
  
}

# change the boolean to numeric values
dt_upset[, -1] <- apply(dt_upset[, -1], MARGIN = 2, as.numeric)

# update the annotations
colnames(dt_upset) <- gsub(pattern = "GMPgranulocytesprog\\.", replacement = "GMP Gran-restr.", colnames(dt_upset))
colnames(dt_upset) <- gsub(pattern = "GMPmonocytesprog\\.", replacement = "GMP Mono-restr.", colnames(dt_upset))
colnames(dt_upset) <- gsub(pattern = "granu", replacement = "Gran-", colnames(dt_upset))
colnames(dt_upset) <- gsub(pattern = "mono", replacement = "Mono-", colnames(dt_upset))


# Save the upset plot figures
for(day in c("D10", "D60")){
  
  # do the plot for the upset for the D10
  upset_plot <- upset(dt_upset, sets = colnames(dt_upset)[grep(pattern = day, colnames(dt_upset))],
                      order.by = "freq", text.scale = 4, set_size.show = F, 
                      nintersects = 14, show.numbers = F)
  
  # save the figure in the files
  saveFigures(fileName = paste0("Upset_plot_common2_", day), ggplot = upset_plot,
              dirPlot = dir_upset, A4 = T)
  
}






# figure 1L and P -----------------------------------------------------

## do the GSEA -----------------------------------------------------

# find genes information
mart <- biomaRt::useMart(biomart = "ENSEMBL_MART_ENSEMBL",
                         dataset = "mmusculus_gene_ensembl")

# create the directory for the pathway analysis plots
GSEA <- create_dir(path = file.path(out_finalFigure, "Fig1L_1P"))

# create the pathway analysis
for(name in names(fits)){ # to update here 
  
  # prepare the dge_samples_name object
  dge_samples_name = fits[[name]]
  
  # perform the GSEA analysis
  # perform the enrichment analysis
  print(paste0(date(), ": start GSEA for ", name))
  
  # prepare the output directory
  tmp_dir <- create_dir(file.path(GSEA, "GSEA", name))
  
  if(!is.null(dge_samples_name)){
    if(nrow(dge_samples_name) > 0){
      
      # perform the GO analysis
      GSEA_GO(fit = dge_samples_name, path = tmp_dir, filename = paste0(name, "GSEA_GO.xlsx"))
      
      # perform the KEGG analysis
      GSEA_KEGG(fit = dge_samples_name, path = tmp_dir, filename = paste0(name, "GSEA_KEGG.xlsx"))
      
      # perform the Msig analysis
      GSEA_hallmark(fit = dge_samples_name, path = tmp_dir, 
                    filename =  paste0(name, "GSEA_Msig.xlsx"), list_dbs = list_dbs)
    }
  } 
  print(paste0(date(), ": end GSEA for ", name))
  
}



## create the excel files -----------------------------------------------------

### do for the Msig database --------------------------------------------------- 

# initialize matrix
setMat <- function(pathways, fits){
  
  # create the matrix (val by default 0, F initially)
  mat <- matrix(0, nrow = length(pathways), ncol = length(names(fits)), 
                dimnames = list("pathways" = pathways, "comp" = names(fits)))
  
  # get the matrix object
  return(mat)
  
}


# get data.frame from matrix --> update
getMat2DT <- function(mat, asBoolean = F){
  
  # create the temporary matrix
  if(asBoolean){
    tmp_mat <- apply(mat, 2, as.logical)
    rownames(tmp_mat) <- rownames(mat)
    tmp_mat <- tmp_mat[apply(tmp_mat, 1, any),]  
  } else {
    tmp_mat <- mat[apply(mat, 1, any),]  
  }
  
  # create the dataframe 
  tmp_dt <- cbind("pathways" = rownames(tmp_mat), 
                  as.data.frame(tmp_mat))
  # tmp_dt <- cbind(tmp_dt, "total" = rowSums(tmp_dt[, -1]))
  tmp_dt <- cbind(tmp_dt, "total" = rowSums(tmp_dt[, -1] != 0))
  
  # reorder according to the total
  tmp_dt = tmp_dt[sort.int(tmp_dt$total, decreasing = T, index.return = T)$ix, ]
  
  # remove duplicates
  tmp_dt = unique(tmp_dt)
  
  # return the dataframe
  return(tmp_dt)
}


# intern function to save in excel file
saveCustomExcel <- function(list_allPath, filename, outputDir, boolean = F){
  
  # create and write workbook
  wb <- openxlsx::createWorkbook()
  
  # create style
  trueStyle <- createStyle(fontColour = "green4", bgFill = "#B3E2CD")
  downStyle <- createStyle(fontColour = "blue", bgFill = "#29B5E6")
  upStyle <- createStyle(fontColour = "darkred", bgFill = "#fc7f7f")
  
  # create style, in this case bold header
  header_st <- createStyle(textDecoration = "Bold")
  
  ## save the tables
  for(table in names(list_allPath)){
    
    print(table)
    
    ## create the sheet for the Up-Up DEGs
    sheet = table
    addWorksheet(wb, sheet)
    
    # write the data in the excel file
    writeData(wb, sheet = sheet, x = list_allPath[[table]], headerStyle = header_st)
    
    
    # save conditional formatting
    if(boolean){
      conditionalFormatting(wb, 
                            sheet = sheet, 
                            cols = 2:(ncol(list_allPath[[table]])-1),
                            rows = 2:(nrow(list_allPath[[table]])+1),
                            type = "contains",
                            rule = "TRUE", 
                            style = trueStyle)
    } else {
      conditionalFormatting(wb, 
                            sheet = sheet, 
                            cols = 2:(ncol(list_allPath[[table]])-1),
                            rows = 2:(nrow(list_allPath[[table]])+1),
                            type = "expression",
                            rule = "< 0", 
                            style = downStyle)
      conditionalFormatting(wb, 
                            sheet = sheet, 
                            cols = 2:(ncol(list_allPath[[table]])-1),
                            rows = 2:(nrow(list_allPath[[table]])+1),
                            type = "expression",
                            rule = "> 0", 
                            style = upStyle)
    }
    
    
  }
  
  
  # save in the excel file
  openxlsx::saveWorkbook(wb, file = file.path(outputDir, filename), overwrite = T)
  
}


# get the Msig database
list_Msig <- paste0("Mm.", c("H", paste0("c", c(2, 4:7))))

# initialize the list for the summary tables
list_allPath_MSig_D10 = NULL
list_allPath_MSig_D60 = NULL

# loop for all databases in Msig
for(db in list_Msig){
  
  # print message 
  print(paste0(date(), "; do the analysis for ", db))
  
  # initialize the matrix
  # names(get("Mm.H"))
  mat <- setMat(pathways = names(get(db)), fits = fits)
  
  # loop to update the matrix
  for(name in names(fits)){
    
    # update the matrix
    mat = update_matrix_GSEA(file = file.path(GSEA, name, paste0(name, "GSEA_Msig.xlsx")), 
                             sheet = db, 
                             mat = mat, 
                             name = name, 
                             NES = T)
  }
  
  # remove the empty columns
  mat = mat[, apply(mat, 2, any)]
  
  # separation between D10 and D60
  mat_D10 <- mat[, grep(pattern = "D10", colnames(mat))]
  mat_D60 <- mat[, grep(pattern = "D60", colnames(mat))]
  
  # save in the list
  list_allPath_MSig_D10 = c(list_allPath_MSig_D10, list(mat_D10))
  list_allPath_MSig_D60 = c(list_allPath_MSig_D60, list(mat_D60))
  
}

# add the names for the list
names(list_allPath_MSig_D10) = list_Msig
names(list_allPath_MSig_D60) = list_Msig


### do for the GO database --------------------------------------------------- 


# get the GO database
list_GO <- c("BP", "MF", "CC")


# loop for all databases in GO
for(db in list_GO){
  
  # print message 
  print(paste0(date(), "; do the analysis for GO-", db))
  
  
  # select the GO pathway
  pathways <- filter(dt_GO_term, Ontology == db) %>% dplyr::select(Term)
  pathways = as.vector(pathways$Term)
  
  # initialize the matrix
  # names(get("Mm.H"))
  mat <- setMat(pathways = pathways, fits = fits)
  
  # loop to update the matrix
  for(name in names(fits)){
    
    # update the matrix
    mat = update_matrix_GSEA(file = file.path(GSEA, name, paste0(name, "GSEA_GO.xlsx")), 
                             sheet = db, 
                             mat = mat, 
                             name = name,
                             NES = T)
    
  }
  
  # remove the empty columns
  mat = mat[, apply(mat, 2, any)]
  
  # separation between D10 and D60
  mat_D10 <- mat[, grep(pattern = "D10", colnames(mat))]
  mat_D60 <- mat[, grep(pattern = "D60", colnames(mat))]
  
  # save in the list
  list_allPath_MSig_D10 = c(list_allPath_MSig_D10, list(mat_D10))
  list_allPath_MSig_D60 = c(list_allPath_MSig_D60, list(mat_D60))
  
  
}

# add the names for the list
names(list_allPath_MSig_D10)[(length(names(list_allPath_MSig_D10))-2):length(names(list_allPath_MSig_D10))] = list_GO
names(list_allPath_MSig_D60)[(length(names(list_allPath_MSig_D60))-2):length(names(list_allPath_MSig_D60))] = list_GO


### do for the KEGG database --------------------------------------------------- 

# print message 
print(paste0(date(), "; do the analysis for KEGG"))

# initialize the matrix
# names(get("Mm.H"))
mat <- setMat(pathways = list_KEGG_pathways, fits = fits)

# loop to update the matrix
for(name in names(fits)){
  
  # print the messae for the cluster
  print(paste0(date(), ": do the analysis for ", name))
  
  # update the matrix
  mat = update_matrix_GSEA(file = file.path(GSEA, name, paste0(name, "GSEA_KEGG.xlsx")), 
                           sheet = db, 
                           mat = mat, 
                           name = name,
                           NES = T)
  
}

# remove the empty columns
mat = mat[, apply(mat, 2, any)]

# separation between D10 and D60
mat_D10 <- mat[, grep(pattern = "D10", colnames(mat))]
mat_D60 <- mat[, grep(pattern = "D60", colnames(mat))]

# save in the list
list_allPath_MSig_D10 = c(list_allPath_MSig_D10, list(mat_D10))
list_allPath_MSig_D60 = c(list_allPath_MSig_D60, list(mat_D60))

# add the names for the list
names(list_allPath_MSig_D10)[length(names(list_allPath_MSig_D10))] = "KEGG"
names(list_allPath_MSig_D60)[length(names(list_allPath_MSig_D60))] = "KEGG"

# remove the pathways without results
list_allPath_MSig_D10 <- lapply(list_allPath_MSig_D10, function(x)getMat2DT(x))
list_allPath_MSig_D60 <- lapply(list_allPath_MSig_D60, function(x)getMat2DT(x))

# save the tables in the excel files
saveCustomExcel(list_allPath = list_allPath_MSig_D10, 
                filename = "GSEA_v1_D10_comparison_pathways.xlsx",
                outputDir = GSEA)

saveCustomExcel(list_allPath = list_allPath_MSig_D60, 
                filename = "GSEA_v1_D60_comparison_pathways.xlsx",
                outputDir = GSEA)



### do the figure 1L and 1P -----------------------------------------------------

# create the function to save the heatmap for the pathways comparison
saveHeatmapPathway <- function(list_pathway, day, dirPlot){
  # create the data.frame based on matrix
  dt_heatmap_path <- list_pathway
  dt_heatmap_path = dt_heatmap_path[, -1]
  dt_heatmap_path = dt_heatmap_path[, -ncol(dt_heatmap_path)]
  dt_heatmap_path = stack(dt_heatmap_path)
  dt_heatmap_path <- cbind(dt_heatmap_path, list_pathway$pathways)
  
  # change the colnames of the dataframe
  colnames(dt_heatmap_path) = c("values", "cells", "pathway")
  
  # initialize the colours annd the dysregulations information
  dt_heatmap_path$colour <- "white"
  dt_heatmap_path$dysregulation = ""  
  
  # remove the days information
  levels(dt_heatmap_path$cells) <- sapply(levels(dt_heatmap_path$cells), function(x) unlist(strsplit(x, split=".", fixed = T)[[1]][1]))
  levels(dt_heatmap_path$cells) = sapply(levels(dt_heatmap_path$cells), function(x) update_AnnotationName(annot = x))
  
  # update the the colours annd the dysregulations information
  dt_heatmap_path$colour[dt_heatmap_path$values > 0] = "darkred"
  dt_heatmap_path$colour[dt_heatmap_path$values < 0] = "darkblue"
  dt_heatmap_path$dysregulation[dt_heatmap_path$values < 0] = "Down"
  dt_heatmap_path$dysregulation[dt_heatmap_path$values > 0] = "Up"
  
  # create heatmap with ggplot2
  matplot <- ggplot(dt_heatmap_path, aes(x = cells , y = pathway, fill = dysregulation)) +
    geom_tile() + theme_bw() +
    theme(axis.text.x = element_text(size = 12, angle = 60, vjust = 0.5),
          axis.text.y = element_text(size = 12),
          axis.title = element_blank(), plot.background = element_rect(fill = "white")) +
    scale_fill_manual(breaks = unique(dt_heatmap_path$dysregulation), values = unique(dt_heatmap_path$colour)) 
  
  
  matplot
  # save the figure in files
  saveFigures(fileName = paste0("heatmap_pathway_comparison_", day), ggplot = matplot, 
              dirPlot = dirPlot,
              A4 = T)
}


# create the output directory for the pathways comparison
out_PathComp <- create_dir(path = "Plot/PathwayComparison")

# merge the hallmark and C2 databases
list_pathway_D10_H <- read_xlsx(path = file.path(GSEA, "GSEA_v1_D10_comparison_pathways.xlsx"), sheet = 1)
list_pathway_D10_C2 <- read_xlsx(path = file.path(GSEA, "GSEA_v1_D10_comparison_pathways.xlsx"), sheet = 2)
list_pathway_D10 <- rbind(list_pathway_D10_H, list_pathway_D10_C2)

# select the pathway in GMP_gran
list_pathway_D10_GMP_gran <- list_pathway_D10 %>% filter(GMPgranulocytesprog.D10 != 0)

# reorder according to the # clusters
list_pathway_D10_GMP_gran <- list_pathway_D10_GMP_gran[sort.int(list_pathway_D10_GMP_gran$total, decreasing = T, index.return = T)$ix,]

# selection of 10 pathways
list_pathway_D10_GMP_gran_sel <- list_pathway_D10_GMP_gran[c(6, 18, 21, 28, 30, 49, 50, 60, 62, 69), ]

# trunc too long pathway names
list_pathway_D10_GMP_gran_sel$pathways = str_trunc(list_pathway_D10_GMP_gran_sel$pathways, 60)
list_pathway_D10_GMP_gran_sel$pathways = gsub(pattern = "_", replacement = " ", list_pathway_D10_GMP_gran_sel$pathways)
rownames(list_pathway_D10_GMP_gran_sel) = list_pathway_D10_GMP_gran_sel$pathways

# remove clusters
list_pathway_D10_GMP_gran_sel_rm <- list_pathway_D10_GMP_gran_sel[, !colnames(list_pathway_D10_GMP_gran_sel) %in% paste0(c("B", "TNK", "pDC", "MPPStemcell", "preproB"), ".D10")]

# save the patways comparison in the heatmaps
saveHeatmapPathway(list_pathway = list_pathway_D10_GMP_gran_sel_rm, day = "D10", dirPlot = out_PathComp) 


# merge the hallmark and C2 databases
list_pathway_D60_H <- read_xlsx(path = file.path(GSEA, "GSEA_v1_D60_comparison_pathways.xlsx"), sheet = 1)
list_pathway_D60_C2 <- read_xlsx(path = file.path(GSEA, "GSEA_v1_D60_comparison_pathways.xlsx"), sheet = 2)
list_pathway_D60 <- rbind(list_pathway_D60_H, list_pathway_D60_C2)

# select the pathway in GMP_gran
list_pathway_D60_GMP_gran <- list_pathway_D60 %>% filter(GMPgranulocytesprog.D60 != 0)

# reorder according to the # clusters
list_pathway_D60_GMP_gran <- list_pathway_D60_GMP_gran[sort.int(list_pathway_D60_GMP_gran$total, decreasing = T, index.return = T)$ix,]

# selection of 10 pathways
list_pathway_D60_GMP_gran_sel <- list_pathway_D60_GMP_gran[c(21, 35, 40, 41, 54:56, 70, 78, 93), ]
list_pathway_D60_GMP_gran_sel$pathways = gsub(pattern = "_", replacement = " ", list_pathway_D60_GMP_gran_sel$pathways)
rownames(list_pathway_D60_GMP_gran_sel) = list_pathway_D60_GMP_gran_sel$pathways

# remove clusters
list_pathway_D60_GMP_gran_sel_rm <- list_pathway_D60_GMP_gran_sel[, !colnames(list_pathway_D60_GMP_gran_sel) %in% paste0(c("B", "TNK", "pDC", "MPPStemcell", "preproB"), ".D60")]

# save the patways comparison in the heatmaps
saveHeatmapPathway(list_pathway = list_pathway_D60_GMP_gran_sel_rm, day = "D60", dirPlot = out_PathComp) 



# Suppl. figure 1K -----------------------------------------------------

# get the list of genes
mm_genes_v2 <- c("Irf8", "Klf4" , "Irf5", "Csf1r", "Cx3cr1", "Ly6c2", "Cxcr4", 
                 "Fcgr3", "Fcgr2b", "Cd48", "Bsg", "Sell",  "Bst2", "Ifnar1", "Flt3", "Itgax", 
                 "Siglech",  "Clec10a", "Cd34", "Kit", "Il3ra", "Casp3",  
                 "Ly6a", "Zfp120", "Itga2b", "Gata2", "Mpo", "Car1", 
                 "Ctsg", "Elane", "Prss57", "Cd81", "Cd63", "Ly6g",  "Cxcr2", 
                 "Itgam", "Hdc", "Ncf1", "Pglyrp1", "Ebf1","Cd19",
                 "Vpreb1", "Igll1", "Cd79a", "Ighd", "Cd2", "Klrb1c", "Cd3e", "Trbc1",
                 "Klrk1") # for DC: "Il7r", "Cd74"

# convert as Seurat object
sce.seurat <- as.Seurat(sce)

# provide identity to display
Idents(sce.seurat) <- sce$final_annotation

# create the dotplot
dotplot <- DotPlot(object = sce.seurat, features = mm_genes_v2, cols = c("lightgrey", "red"))  + RotatedAxis()

# update the size of the dotplot
dotplot = dotplot + theme(axis.text.x = element_text(size = 8, angle = 90, vjust = 0.5)) 

# update the annotations
dotplot$data$id = gsub(pattern = "MPP/HSC", replacement = "HSC/MPP", dotplot$data$id)

# extract the data
dt <- dotplot$data
dt$id <- ordered(dt$id, levels = c("pDC",
                                   "Mono-2",
                                   "Mono-1" ,
                                   "GMP-Mono",
                                   "HSC/MPP",
                                   "GMP-Gran",
                                   "Gran-1", 
                                   "Gran-2", 
                                   "Gran-3",
                                   "Gran-4",
                                   "Gran-5",
                                   "Pre/proB", "B", "T/NK"))

# save in the dotplot
dotplot$data = dt

# remove the axes titles
dotplot <- dotplot + scale_color_viridis() +
  theme(axis.title = element_blank(), axis.text.x = element_text(face = "italic"))


# save the plot
saveFigures("manual_annotation_finalAnnotation_viridis", ggplot = dotplot, 
            dirPlot = file.path(out_finalFigure, "SupplFig1K"), A4 = T)


# Suppl. figure 1M -----------------------------------------------------
# see with Menghan
# files name LSCmodule_violinPlot_separateDay_sec1.pdf & LSCmodule_violinPlot_separateDay_sec3.pdf


# Suppl. figure 1R -----------------------------------------------------

# create the output directory for the Venn diagram
out_UMAP <- create_dir(path = file.path(out_finalFigure, "SupplFig1R"))

# update the sce with group after merging the 
sce.seurat$group_fig2N = sce.seurat$Mouse

# get the color palette 
my.col=viridis(10, option="magma")
#"#000004FF" "#180F3EFF" "#451077FF" "#721F81FF" "#9F2F7FFF" "#CD4071FF" "#F1605DFF" "#FD9567FF" "#FEC98DFF" "#FCFDBFFF"

for(gene in c("MLL-AF9", "Meis1", "Hoxa9")){
  
  # get the feature plot
  pt2=FeaturePlot_scCustom(sce.seurat, features = gene, #
                           split.by = "group_fig2N",
                           na_color = "lightgray",
                           na_cutoff=0,
                           colors_use = my.col,
                           reduction = "UMAP",order = TRUE, num_columns = 1) & NoAxes()# ,ncol = 2
  
  
  saveFigures(fileName = paste0(gene, "_UMAP_perGenotype"), ggplot = pt2, dirPlot = out_UMAP,
              width = 400, height = 600)
  
}



# Suppl. figure 1S and 1T -----------------------------------------------------


# create the output directory for the Venn diagram
out_Scatterplot_D <- create_dir(path = file.path(out_finalFigure, "SupplFig1S_1T"))

# get the annotation name
annot_name_D10 <- unique(gsub(pattern = "\\.D10", replacement = "", names(fits)[grepl(pattern = "D10", names(fits))]))
annot_name_D60 <- unique(gsub(pattern = "\\.D60", replacement = "", names(fits)[grepl(pattern = "D60", names(fits))]))
annot_name_comp <- intersect(annot_name_D10, annot_name_D60)

# create the master list
master_list_Gene_volc <- c("Hoxa9", "Meis1", "Pbx3", "Myc")

# create the scatterplot
for(annot in annot_name_comp){
  
  # print messaege
  print(paste0(date(), ": do the scatterplot for ", annot))
  
  # create the data.frame
  tmp_D10 <- as.data.frame(topTags(fits[[paste0(annot, ".D10")]], n = nrow(fits[[paste0(annot, ".D10")]])))
  tmp_D60 <- as.data.frame(topTags(fits[[paste0(annot, ".D60")]], n = nrow(fits[[paste0(annot, ".D60")]])))
  
  # merge the data.frame
  tmp_merge <- merge(x = tmp_D10, y = tmp_D60, by = "SYMBOL", suffixes = c("_D10", "_D60"))
  
  # get the colors
  colors <- rep("n.s", nrow(tmp_merge))
  colors[(tmp_merge$FDR_D10 < 0.1) & (tmp_merge$FDR_D60 < 0.1)] = "Days 10 & 60"
  colors[(tmp_merge$FDR_D10 < 0.1) & (colors != "Days 10 & 60")] = "Day 10"
  colors[(tmp_merge$FDR_D60 < 0.1) & (colors != "Days 10 & 60")] = "Day 60"
  
  # add the colors information
  tmp_merge$colors = colors
  
  # update the annotation name
  annot_name <- update_AnnotationName(annot = annot)
  
  # create the scatterplot
  scatterplot <- ggplot(data = tmp_merge, aes(x = logFC_D10, y = logFC_D60)) + 
    geom_point(aes(color = colors, alpha = 70, size = 2), shape = 19) + # shape= 20, fill = colors, 
    theme_classic() + labs(x = "Day 10 (log2 FC)", y = "Day 60 (log2 FC)") +
    scale_color_manual(values = c("n.s" = "gray80", "Days 10 & 60" = "goldenrod",
                                  "Day 10" = "orchid3", "Day 60" = "lightseagreen")) + 
    ggtitle(annot_name) + geom_abline(intercept = 0) +
    theme(legend.position = "top",
          plot.title = element_text(hjust = 0.5, size = 30),
          axis.title = element_text(size =  22, color = "black"),
          axis.text = element_text(size = 20, color = "black"),
          legend.title = element_blank(),
          legend.text = element_text(size = 20)) + 
    guides(alpha = "none", size = "none", color = guide_legend(override.aes = list(size = 4))) +
    geom_text_repel(data=subset(tmp_merge[tmp_merge$SYMBOL %in% master_list_Gene_volc,]), color="black", aes(label=SYMBOL), size =8) #,min.segment.length = Inf)
  
  #  save the figure in files
  saveFigures(fileName = paste0("scatterplot_comp_D10-D60_", annot), 
              ggplot = scatterplot, dirPlot = out_Scatterplot_D, width = 600)
  
}

