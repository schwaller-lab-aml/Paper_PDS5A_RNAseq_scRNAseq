##### command lines to create the figure 2 and Suppl. Figure 2
# done by Jonathan Seguin, group of Prof. Schwaller, DBM, UKBB, Basel, Switzerland
# email: jonathan.seguin@unibas.ch, seguin.jonathan@gmail.com
# Thu Dec 17 10:40:14 2026


# prepare the working environment -----------------------------------------------------

## load the libraries -----------------------------------------------------
library(edgeR)
library(pheatmap)
library(tidyverse)


## load the functions -----------------------------------------------------
source("Src/DE_functions.R")

##### function to create a metatable which contains all comparisons result
#  fits_PC15, list object, contains all fits provided by EdgeR
#  comp_clusters, vector object, contains names of fit to analyze
##### return a dataframe with all results from analyzed fits
createMetatable_logCPM <- function(fits_PC15, comp_clusters){
  
  # create the metatable
  metatable <- NULL
  table_tmp_genes <- NULL
  
  # merge all elements
  for(comp in comp_clusters){
    
    # select the temporary edgeR object
    tmp_DEGs <- as.data.frame(topTags(fits_PC15[[comp]], 
                                      n = nrow(fits_PC15[[comp]])))
    
    # remove columns
    tmp_DEGs <- tmp_DEGs[, c(1:6, 8:9)]
    
    if(is.null(metatable)){
      
      # update the metatable
      metatable <- tmp_DEGs[, c(1, 5:8)]
      
      # update the genes table
      table_tmp_genes <- tmp_DEGs[, 1:4]
      
      # change the colnames for the metatable
      colnames(metatable)[-1] =  paste0(colnames(metatable)[-1], paste0("_", comp)) 
      
    } else {
      
      # update the metatable
      metatable <- merge(x = metatable, y = tmp_DEGs[, c(1, 5:8)], 
                         by = "GENEID", all = T)
      
      # change the 4 last colnames
      colnames(metatable)[(ncol(metatable)-3) : ncol(metatable)] =  paste0(colnames(metatable)[(ncol(metatable)-3) : ncol(metatable)], paste0("_", comp)) 
      
      # update the genes table
      table_tmp_genes <- merge(x = table_tmp_genes, y = tmp_DEGs[, 1:4], all = T)
      
    }
    
  }
  
  # merge with the genes information
  metatable <- merge(x = table_tmp_genes, y = metatable, by = "GENEID")
  
  # return the metatable
  return(metatable)
  
}


## prepare the object -----------------------------------------------------

# load the rds files
fits <- readRDS(file = "Rds/edgeR_fits_annotations_allcomp.rds")

# set the color palettes
myColorS <-  c(
  
  'granu1' = '#984EA3',
  'granu2' = '#f58231',
  'granu3' = '#ffe119',
  'granu4' = '#F781BF',
  'granu5' = '#808080',
  'mono1' = '#98BFDB',
  'mono2' = '#bcf60c',
  'B' = '#e6194b',
  'preproB' = '#E5C494',
  'TNK' = '#000075',
  'pDC' = '#e6beff',
  'MPPStemcell' = '#008080',
  'GMPgranulocytesprog' = '#4363d8',
  'GMPmonocytesprog' = '#3cb44b'
)


# create the output directory for the plot
out_finalFigure <- create_dir("Plot")


# figure 2A -----------------------------------------------------

# create the metatable (used fonction from the create_metatable_Athimed_v2_allPhases_finalAnnotation)
metatables_allComp <- createMetatable_logCPM(fits_PC15 = fits, comp_clusters = names(fits))

# select the final list for the crispr-cas9 master list
master_list_Crispr <- c("Baz1a", "Cd300lb", "Cd37", "Cd63", "Chd9", "Cnbp", "Dgkg",
                        "Dsp", "Epha7", "Erlin1", "Esco2", "Fgr", "Gas7", "Gfi1",
                        "Hipk3", "Hoxa9", "Hpgd", "Igf2bp3", "Inppl1", 
                        "Meis1", "Nipbl", "Nrg4", "Nxt2", "Olfm4", "Pbx3", "Pde3b",
                        "Pds5a", "Pecam1", "Rev1", "Rnf220", "Sgk3", "Sh3kbp1", 
                        "Slc38a1", "Tln1", "Tm7sf3", "Tsc22d2", "Vcam1")# remove Itgam

# select the metatable for the logFC
metatables_allComp_logFC <- metatables_allComp[, grep(pattern = "logFC", colnames(metatables_allComp))]

# select the metatable for the logFC
metatables_allComp_FDR <- metatables_allComp[, grep(pattern = "FDR", colnames(metatables_allComp))]

# change the rownames
rownames(metatables_allComp_FDR) = metatables_allComp$SYMBOL

# create the matrix
mat_val_FDR <- as.matrix(metatables_allComp_FDR)

# reduce the matrix values
mat_val_FDR_red <- mat_val_FDR[toupper(rownames(mat_val_FDR)) %in% toupper(master_list_Crispr), ]

# change the rownames
rownames(metatables_allComp_logFC) = metatables_allComp$SYMBOL

# create the matrix
mat_val <- as.matrix(metatables_allComp_logFC)

# reduce the matrix values
mat_val_red <- mat_val[toupper(rownames(mat_val)) %in% toupper(master_list_Crispr), ]

# create the column name annotations
annotation = colnames(mat_val_red) # ave.expr_B.high_33915"
samples = unlist(lapply(annotation, function(x) strsplit(x,'logFC_',fixed = T)[[1]][2]))
cluster = unlist(lapply(samples, function(x) strsplit(x,'.',fixed = T)[[1]][1]))
day = unlist(lapply(samples, function(x) strsplit(x,'.',fixed = T)[[1]][2]))


# replace the NA by 0
mat_val_red <- as.data.frame(mat_val_red)
mat_val_red[is.na(mat_val_red)] = 0
mat_val_red <- as.matrix(mat_val_red)


# keep only the myeloid clusters
mat_val_red <- mat_val_red[, !grepl(pattern = "B|pDC|TNK", colnames(mat_val_red))]
mat_val_FDR_red <- mat_val_FDR_red[, !grepl(pattern = "B|pDC|TNK", colnames(mat_val_FDR_red))]


# create the dataframe for the annotations
mysampleCol = data.frame(Cluster = cluster, 
                         day = day,
                         row.names = annotation)

# keep only the myeloid colors
myColorS_red = myColorS[!grepl(pattern = "B|pDC|TNK", names(myColorS))]


# update the FDR matrix
mat_val_FDR_red_up = mat_val_FDR_red
mat_val_FDR_red_up[mat_val_FDR_red < 0.001] <- "***"
mat_val_FDR_red_up[(mat_val_FDR_red > 0.001) & (mat_val_FDR_red < 0.05)] <- "**"
mat_val_FDR_red_up[(mat_val_FDR_red > 0.05) & (mat_val_FDR_red < 0.1)] <- "*"
mat_val_FDR_red_up[mat_val_FDR_red > 0.1] <- ""
mat_val_FDR_red_up[is.na(mat_val_FDR_red)] <- ""



# draw the heatmap
pheatmap <- pheatmap::pheatmap(mat_val_red,
                               scale="row",
                               cluster_cols = F, 
                               fontsize_row=10,
                               cellheight=20,
                               cellwidth=20,
                               color=colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100),
                               border_color= 'white',
                               annotation_col=mysampleCol, 
                               show_colnames = F,
                               annotation_colors=list(Cluster=myColorS_red,
                                                      treat = c("CTRL" = "darkblue", "MF9" = "darkred"),
                                                      day = c("D10" = "#FCE0DD", "D60" = "#C51B8A")),
                               display_numbers = mat_val_FDR_red_up,
                               fontsize_number =15)


# save the heatmap
pdf(file =  file.path(create_dir(path = file.path(out_finalFigure, "Fig2A")), "heatmap_validation_candidates_finalMasterList_logFC_Zscore.pdf"), width = 15, height = 20)
pheatmap
dev.off()



# figure 2C and Suppl. Figure 2B -----------------------------------------------------

# create the output directory for the scatterplot
out_scatter <- create_dir(path = file.path(out_finalFigure, "Fig2C_supplFig2B"))

# load the mean_dt_crispr_norm object (created with code from the Crispr-Cas9_analysis.R file)
mean_dt_crispr_norm_d3 <- readRDS("Rds/mean_dt_crispr_norm_d3.rds")
mean_dt_crispr_norm_d5 <- readRDS("Rds/mean_dt_crispr_norm_d5.rds")

# function getScatterplotFinal_Crispr_paper_fisher 
getScatterplotFinal_Crispr_paper_fisher_v3 <- function(mean_dt_crispr_norm, isGr1 = T, 
                                                       genes = NULL, ratio = F, log2 = F, 
                                                       xlim = NULL, ylim = NULL, A4 = T, 
                                                       method = "holm"){
  
  # update the datatable
  if(isGr1){
    mean_dt_crispr_norm$pval <- p.adjust(mean_dt_crispr_norm$pval_Mac1_Gr1, method = method)
    #mean_dt_crispr_norm$pval <- mean_dt_crispr_norm$pval_Mac1_Gr1
  } else {
    mean_dt_crispr_norm$pval <- p.adjust(mean_dt_crispr_norm$pval_Mac1_Ckit, method = method)
    #mean_dt_crispr_norm$pval <- mean_dt_crispr_norm$pval_Mac1_Ckit
  }
  
  # update the colors
  colour_sig <- c("n.s" = "grey", 
                  "adj.pval <= 0.05" = "red")
  
  # update the datatable
  mean_dt_crispr_norm$Group <- ifelse(mean_dt_crispr_norm$pval <= 0.05, "adj.pval <= 0.05", "n.s")
  
  
  # change the pval for the correct quadrant
  if(isGr1){
    mean_dt_crispr_norm$Group[(mean_dt_crispr_norm$Mac1 < 100) | (mean_dt_crispr_norm$Gr1 < 100)] <- "n.s" 
  } else {
    mean_dt_crispr_norm$Group[(mean_dt_crispr_norm$Mac1 < 100) | (mean_dt_crispr_norm$Ckit > 100)] <- "n.s"  
  }
  
  # create the plot
  if(method == "fdr"){
    legend_name <- "FDR (Fisher's method)"
  } else {
    legend_name <- "FWER (Fisher's method)"
  }
  
  
  # calculate the logFC compare to Renilla
  mean_dt_crispr_norm[, 3:5] = log2(mean_dt_crispr_norm[, 3:5]/100)
  
  if(isGr1){
    p1 <- ggplot(mean_dt_crispr_norm, aes(x=Mac1, y=Gr1)) +
      labs(x="log2(FC) Mac-1", y="log2(FC) Gr-1", col=legend_name) + # remove the shape information (x=xlab, y="Gr-1 normalized to Renilla", col="Differentiation", shape="Depletion")
      ggtitle("Mac1/Gr1")
  } else {
    p1 <- ggplot(mean_dt_crispr_norm, aes(x=Mac1, y=Ckit)) +
      labs(x="log2(FC) Mac-1", y="log2(FC) Kit", col=legend_name) + # remove the shape information (x=xlab, y="C-kit normalized to Renilla", col="Differentiation", shape="Depletion")
      ggtitle("Mac1/Kit")
  }
  
  
  p1 <- p1 + 
    geom_point(size = 5, color="gray60", fill = "gray80", shape = 21) +
    theme(axis.line = element_line(colour = "black"), 
          axis.text.x = element_text(hjust=0.5,color="black",  size=16), 
          axis.text.y = element_text(hjust = 1,color="black",  size=16),
          text = element_text(size=16),
          panel.background = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          plot.title = element_text(hjust = 0.5,size=16),
          legend.key=element_blank()) +
    geom_hline(aes(yintercept = 0), linetype="dashed") +
    geom_vline(aes(xintercept = 0), linetype="dashed") 
  # source: https://stackoverflow.com/questions/76734457/making-a-custom-scale-color-gradient-but-assigning-number-values-to-the-colors
  
  
  
  # check the genes name to display
  if(is.null(genes)){
    p1 <- p1 + geom_text_repel(data = . %>% ungroup() %>% dplyr::mutate(label = ifelse((!group %in% c("n.s")), as.character(gene),"")), 
                               aes(label=label), 
                               colour = "black", 
                               size=5, 
                               #box.padding = unit(1, "lines"), 
                               show.legend= F)
    
  } else {
    p1 <- p1 + geom_text_repel(data = . %>% ungroup() %>% dplyr::mutate(label = ifelse((toupper(gene) %in% toupper(genes)), as.character(gene),"")), 
                               aes(label=label), 
                               colour = "black", 
                               size=5, 
                               #box.padding = unit(1, "lines"), 
                               show.legend= F)
  } 
  
  # change the xlim
  if(!is.null(xlim)){
    p1 <- p1 + xlim(xlim)
  }
  
  # change the ylim
  if(!is.null(ylim)){
    p1 <- p1 + ylim(ylim)
  }
  
  return(p1)
}


# select the gene names
master_list_Crispr <- c("Baz1a", "Cd300lb", "Cd37", "Cd63", "Chd9", "Cnbp", "Dgkg",
                        "Dsp", "Epha7", "Erlin", "Esco2", "Fgr", "Gas7", "Gfi1",
                        "Hipk3", "Hoxa9", "Hpgd", "Igf2bp3", "Inppl1", 
                        "Meis1", "Nipbl", "Nrg4", "Nxt2", "Olfm4", "Pbx3", "Pde3b",
                        "Pds5a", "Pecam1", "Rev1", "Rnf220", "Sgk3", "Sh3kbp1", 
                        "Slc38a1", "Tln", "Tm7sf3", "Tsc22d2", "Vcam1") # remove Itgam?


# example
result <- fisher(c(0.05, 0.4))

# remove the renilla row
mean_dt_crispr_norm_d3 = mean_dt_crispr_norm_d3[!mean_dt_crispr_norm_d3$gene %in% "Renilla",]
mean_dt_crispr_norm_d5 = mean_dt_crispr_norm_d5[!mean_dt_crispr_norm_d5$gene %in% "Renilla",]


# calculate the new pvalues based on the fisher method (to merge the pvalue for the plot) 
## for mac1 combined with Gr1
mean_dt_crispr_norm_d3$pval_Mac1_Gr1 = apply(as.data.frame(mean_dt_crispr_norm_d3)[, c("pval_Mac1", "pval_Gr1")], 1, function(x) fisher(x)$p)
mean_dt_crispr_norm_d5$pval_Mac1_Gr1 = apply(as.data.frame(mean_dt_crispr_norm_d5)[, c("pval_Mac1", "pval_Gr1")], 1, function(x) fisher(x)$p)
## for mac1 combined with Ckit
mean_dt_crispr_norm_d3$pval_Mac1_Ckit = apply(as.data.frame(mean_dt_crispr_norm_d3)[, c("pval_Mac1", "pval_Ckit")], 1, function(x) fisher(x)$p)
mean_dt_crispr_norm_d5$pval_Mac1_Ckit = apply(as.data.frame(mean_dt_crispr_norm_d5)[, c("pval_Mac1", "pval_Ckit")], 1, function(x) fisher(x)$p)



# create the ggplot  based on the FDR
final_mean_dt_crispr_norm_d3 <- mean_dt_crispr_norm_d3[toupper(mean_dt_crispr_norm_d3$gene) %in% toupper(master_list_Crispr), ]



# create new directory
output_cripr_v3 <- create_dir(path = file.path(output_cripr, "V3"))

# remove Nipbl
final_mean_dt_crispr_norm_d3_woNipbl <- final_mean_dt_crispr_norm_d3[!grepl(pattern = "Nipbl", final_mean_dt_crispr_norm_d3$gene), ]

# calculate the xlim
max_xlim <- max(abs(log2(final_mean_dt_crispr_norm_d3_woNipbl$Mac1/100)))
xlim_v3 <- c(-0.25, max_xlim)

# calculate the ylim
max_ylim <- max(abs(log2(final_mean_dt_crispr_norm_d3_woNipbl$Ckit/100)))
ylim_v3 <- c(-max_ylim, 0.5)

# get the genes selection
genes_selected = final_mean_dt_crispr_norm_d3$gene[(final_mean_dt_crispr_norm_d3$Mac1 > 100) & (final_mean_dt_crispr_norm_d3$Ckit < 100)]


figs <-  getScatterplotFinal_Crispr_paper_fisher_v3(mean_dt_crispr_norm = final_mean_dt_crispr_norm_d3_woNipbl, 
                                                    isGr1 = F, genes = genes_selected, 
                                                    xlim = xlim_v3, ylim = ylim_v3)
figs

# save the figures
saveFigures(fileName = "dt_crispr_day3_Mac1_Ckit_setlimFWER_paper", ggplot = figs, dirPlot = out_scatter, A4 = T) # y = 70,200; x = 80, 250



# remove Nipbl
final_mean_dt_crispr_norm_d5_woNipbl <- final_mean_dt_crispr_norm_d5[!grepl(pattern = "Nipbl", final_mean_dt_crispr_norm_d5$gene), ]

# calculate the xlim
max_xlim <- max(abs(log2(final_mean_dt_crispr_norm_d5_woNipbl$Mac1/100)))
xlim_v3 <- c(-0.25, max_xlim)

# calculate the ylim
max_ylim <- max(abs(log2(final_mean_dt_crispr_norm_d5_woNipbl$Ckit/100)))
ylim_v3 <- c(-max_ylim, 0.5)

# get the genes selection
genes_selected = final_mean_dt_crispr_norm_d5$gene[(final_mean_dt_crispr_norm_d5$Mac1 > 100) & (final_mean_dt_crispr_norm_d5$Ckit < 100)]


figs <-  getScatterplotFinal_Crispr_paper_fisher_v3(mean_dt_crispr_norm = final_mean_dt_crispr_norm_d5_woNipbl, 
                                                    isGr1 = F, genes = genes_selected, 
                                                    xlim = xlim_v3, ylim = ylim_v3, 
                                                    dirPlot = output_cripr, filename =  "dt_crispr_day5_Mac1_Ckit_finallist_setlimFWER_paper")
figs

# save the figures
saveFigures(fileName = "dt_crispr_day5_Mac1_Ckit_setlimFWER_paper", ggplot = figs, dirPlot = out_scatter, A4 = T) # y = 70,200; x = 80, 250

