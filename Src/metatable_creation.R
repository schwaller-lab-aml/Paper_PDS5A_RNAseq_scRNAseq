##### command lines to create the metatable
# done by Jonathan Seguin, group of Prof. Schwaller, DBM, UKBB, Basel, Switzerland
# email: jonathan.seguin@unibas.ch, seguin.jonathan@gmail.com
# Fri Sep  4 16:34:37 2026

# prepare the working environment -----------------------------------------------------

## load the libraries -----------------------------------------------------
library(edgeR)
library(writexl)

## load the functions -----------------------------------------------------

source("Src/DE_functions.R")

# load the orthologous mouse gene found in human database based on Ensembl
ortho_mouse_human <- readRDS(file = "Rds/ortho_mouse_human.rds")

# load the mouse gene found in human database based on Ensembl
mouse_genes <- readRDS(file = "Rds/mouse_genes.rds")

##### function to create a heatmap from a selection of clusters for all DEGs genes
#  metatable_PC15, dataframe object, provide the dataframe created by the createMetatable function
#  fits_PC15, list object, contains all fits provided by EdgeR
#  comp_clusters, vector object, contains names of fit to analyze (NULL by default), necessary to count the dysregulation of genes
#  FDR_cutoff, numeric value, cut-off for the FDR for the counting of DEG in fit (0.05 by default)
#. FC_cutoff, numeric value,  cut-off for the FC for the counting of DEG in fit (0 by default)
##### return the metatable object with supplemental columns
addColumns_summary <- function(metatable_PC15, fits_PC15, comp_clusters = NULL, FDR_cutoff = 0.05, FC_cutoff = 0){
  
  # check the parameters
  if(!is.null(comp_clusters)){
    message(paste0("count of DEG with the following parameters: \n\tFDR: ", FDR_cutoff, "\n\tFC: ", FC_cutoff))
  }
  
  
  ## add columns to summarize the RNAseq results ---------------------------------------------------
  
  if(!is.null(comp_clusters)){
    # create the matrix to save the summary
    for(comp in comp_clusters){
      
      # add the columns to the metatable
      metatable_PC15 <- cbind(metatable_PC15, "tmp" = "FALSE")
      
      # change the colname to the last columns
      colnames(metatable_PC15)[ncol(metatable_PC15)] = comp
      
      # select the DEA result of the selected comparison
      tmp_dt <- as.data.frame(topTags(fits_PC15[[comp]], n = nrow(fits_PC15[[comp]]),
                                      p.value = FDR_cutoff))
      
      # add up to upregulated genes
      metatable_PC15[metatable_PC15$GENEID %in% tmp_dt$GENEID[tmp_dt$logFC > FC_cutoff], comp] = "Up"
      
      # add down to upregulated genes
      metatable_PC15[metatable_PC15$GENEID %in% tmp_dt$GENEID[tmp_dt$logFC < -FC_cutoff], comp] = "Down"
      
    }
  }
  
  # add total Up and down
  metatable_PC15$"# Down" = apply(metatable_PC15[, comp_clusters], 1, function(x) length(grep(pattern = "Down", x)))
  metatable_PC15$"# Up" = apply(metatable_PC15[, comp_clusters], 1, function(x) length(grep(pattern = "Up", x)))
  metatable_PC15$total = metatable_PC15$"# Down" + metatable_PC15$"# Up"
  
  
  # return the metatable_PC15
  return(metatable_PC15)
}

##### function to create a metatable which contains all comparisons result
#  fits_PC15, list object, contains all fits provided by EdgeR
#  comp_clusters, vector object, contains names of fit to analyze
##### return a dataframe with all results from analyzed fits
createMetatable <- function(fits_PC15, comp_clusters){
  
  # create the metatable
  metatable <- NULL
  table_tmp_genes <- NULL
  
  # merge all elements
  for(comp in comp_clusters){
    
    # select the temporary edgeR object
    tmp_DEGs <- as.data.frame(topTags(fits_PC15[[comp]], 
                                      n = nrow(fits_PC15[[comp]])))
    
    # remove columns
    tmp_DEGs <- tmp_DEGs[, c(1:5, 8:9)]
    
    if(is.null(metatable)){
      
      # update the metatable
      metatable <- tmp_DEGs[, c(1, 5:7)]
      
      # update the genes table
      table_tmp_genes <- tmp_DEGs[, 1:4]
      
      # change the colnames for the metatable
      colnames(metatable)[-1] =  paste0(colnames(metatable)[-1], paste0("_", comp)) 
      
    } else {
      
      # update the metatable
      metatable <- merge(x = metatable, y = tmp_DEGs[, c(1, 5:7)], 
                         by = "GENEID", all = T)
      
      # change the 3 last colnames
      colnames(metatable)[(ncol(metatable)-2) : ncol(metatable)] =  paste0(colnames(metatable)[(ncol(metatable)-2) : ncol(metatable)], paste0("_", comp)) 
      
      # update the genes table
      table_tmp_genes <- merge(x = table_tmp_genes, y = tmp_DEGs[, 1:4], all = T)
      
    }
    
  }
  
  # merge with the genes information
  metatable <- merge(x = table_tmp_genes, y = metatable, by = "GENEID")
  
  # return the metatable
  return(metatable)
  
}

##### function to add crispr-cas9 result in a metatable
#  metatable_PC15, dataframe object, provide the dataframe created by the createMetatable function
##### return a dataframe which contains updated metatable
addCrisprCas9_result <- function(metatable_PC15){
  
  # read the Crispr-cas9 result
  crispr_cas9_result <- read_excel(path = "Output/Crispr-cas9/result_crispr-cas9_analysis.xlsx", sheet = 1)
  
  # create the list to save the result
  list_tmp <- NULL
  
  # add for the day3 and day5 in loop
  for(d in c("day3", "day5")){
    
    # create a temporary table based on the crispr-cas9 result
    tmp_table <- crispr_cas9_result %>% dplyr::filter(day == d) %>% 
      dplyr::select(-c(fc, day))
    
    # add columns for significativity
    tmp_table$difference_Mac1 = ifelse(tmp_table$check_1stplot %in% c("both", "Mac1"), "sign", "ns")
    tmp_table$difference_Gr1 = ifelse(tmp_table$check_1stplot %in% c("both", "Gr1"), "sign", "ns")
    tmp_table$difference_Ckit = ifelse(tmp_table$check_2ndplot %in% c("both", "Ckit"), "sign", "ns")
    
    # reorder the columns
    tmp_table = tmp_table[, c(1, 2, 8, 3, 9, 4, 10, 7)]
    
    # change the colnames
    colnames(tmp_table)[-1] = paste0(colnames(tmp_table)[-1], "_", d)
    
    # convert as uppercase the gene names
    tmp_table$gene = toupper(tmp_table$gene)
    
    # save in the list
    list_tmp = c(list_tmp, list(tmp_table))
    
    
  }
  
  # change the name in the list
  names(list_tmp) = c("day3", "day5")
  
  # merge the tables
  merge_table <- merge(x = list_tmp$day3, y = list_tmp$day5, by = "gene")
  
  # keep the gene symbol information in uppercase
  metatable_PC15$upper_SYMBOL = toupper(metatable_PC15$SYMBOL)
  
  # merge the columns from the day3
  metatable_PC15 <- merge(x = metatable_PC15, y = merge_table, by.x = "upper_SYMBOL",
                          by.y = "gene", all.x = TRUE, sort = F) # issue with sorting option
  
  # update the gene symbol 
  metatable_PC15 = metatable_PC15[, grep(pattern = "upper_SYMBOL", colnames(metatable_PC15), invert = T)]
  
  
  # return the metatable
  return(metatable_PC15)
  
}



#  create the metatable -----------------------------------------------------

# read the fits 
fits_Athimed_allPhase_finalAnnot <- readRDS(file = "Rds/edgeR_fits_annotations_allcomp.rds")

# code line 1991 from create_metatable_Athimed_v2_allPhases_finalAnnotation.R 
metatable = createMetatable(fits_PC15 = fits_Athimed_allPhase_finalAnnot, 
                                        comp_clusters = names(fits_Athimed_allPhase_finalAnnot)) # here
metatable <- addColumns_summary(metatable_PC15 = metatable, 
                                    fits_PC15 = fits_Athimed_allPhase_finalAnnot,
                                    comp_clusters = c("preproB.D10", "MPPStemcell.D10", "MPPStemcell.D60", "GMPgranulocytesprog.D10", "GMPgranulocytesprog.D60", "granu1.D10", "granu1.D60", "granu2.D10", "granu2.D60", "granu3.D10", "granu3.D60", "granu4.D10", "granu4.D60", "GMPmonocytesprog.D10", "GMPmonocytesprog.D60", "mono1.D10", "mono1.D60", "mono2.D10", "mono2.D60"), 
                                    FDR_cutoff = 0.1)

# create the output directory
out_table <- create_dir(path = "Output/Metatable")

# write the excel file
write_xlsx(metatable, path = file.path(out_table, "metatable_FDR0.1.xlsx"))

# save in rds file
saveRDS(metatable, file = "Output/Metatable/metatable_FDR0.1.rds")


