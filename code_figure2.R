##### command lines to create the figure 2 and Suppl. Figure 2
# done by Jonathan Seguin, group of Prof. Schwaller, DBM, UKBB, Basel, Switzerland
# email: jonathan.seguin@unibas.ch, seguin.jonathan@gmail.com
# Thu Dec 17 10:40:14 2026


# prepare the working environment -----------------------------------------------------

## load the libraries -----------------------------------------------------
library(edgeR)
library(pheatmap)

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
pdf(file =  file.path(out_finalFigure, "heatmap_validation_candidates_finalMasterList_logFC_Zscore.pdf"), width = 15, height = 20)
pheatmap
dev.off()