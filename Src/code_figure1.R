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
library(edgeR)
library(tidyverse)
library(ggrepel)
library(UpSetR)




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



# figure 1G et suppl. figure 1L -----------------------------------------------------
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
dir_volcanoplot <- create_dir(path = "Plot/Volcanoplot")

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
dir_upset <- create_dir(path = file.path(out_finalFigure, "Upset_plot"))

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



## create the upset plot for the count of DEG -----------------------------


# get the clusters
sel_annotation <- names(list_dt)[grep(pattern = "granu", names(list_dt))]
sel_annotation <- c(sel_annotation, names(list_dt)[grep(pattern = "mono", names(list_dt))])
#sel_annotation <- c(sel_annotation, names(list_dt)[grep(pattern = "mono", names(list_dt))])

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

# add the comparison between D10 and D60
dt_upset$"GMPgranulocytesprog.D10&GMPgranulocytesprog.D60" = dt_upset$GMPgranulocytesprog.D10 & dt_upset$GMPgranulocytesprog.D60 
dt_upset$"granu1.D10&granu1.D60" = dt_upset$granu1.D10 & dt_upset$granu1.D60
dt_upset$"granu2.D10&granu2.D60" = dt_upset$granu2.D10 & dt_upset$granu2.D60
dt_upset$"granu3.D10&granu3.D60" = dt_upset$granu3.D10 & dt_upset$granu3.D60
dt_upset$"granu4.D10&granu4.D60" = dt_upset$granu4.D10 & dt_upset$granu4.D60
dt_upset$"GMPmonocytesprog.D10&GMPmonocytesprog.D60" = dt_upset$GMPmonocytesprog.D10 & dt_upset$GMPmonocytesprog.D60 
dt_upset$"mono1.D10&mono1.D60" = dt_upset$mono1.D10 & dt_upset$mono1.D60
dt_upset$"mono2.D10&mono2.D60" = dt_upset$mono2.D10 & dt_upset$mono2.D60

# change the boolean to numeric values
dt_upset[, -1] <- apply(dt_upset[, -1], MARGIN = 2, as.numeric)

# calculate the colsums
input <- colSums(dt_upset[, -1])

# create the upsetplot
upset_plot <- upset(fromExpression(input), nsets = length(input), text.scale = 1.2)

# save the figure in the files
saveFigures(fileName = "Upset_plot_common_all", ggplot = upset_plot,
            dirPlot = dir_upset, A4 = T)

