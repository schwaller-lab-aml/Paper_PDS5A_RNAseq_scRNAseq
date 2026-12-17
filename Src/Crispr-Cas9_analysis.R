##### command lines to analyze the Crispr-Cas9 analysis
# done by Jonathan Seguin, group of Prof. Schwaller, DBM, UKBB, Basel, Switzerland
# email: jonathan.seguin@unibas.ch, seguin.jonathan@gmail.com
# Thu Dec 17 14:12:38 2026


# prepare the working environment -----------------------------------------------------

## load the libraries -----------------------------------------------------
library(tidyverse)
library(rstatix)
library(poolr)
library(edgeR)
library(readxl)

## load the functions -----------------------------------------------------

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

# read the tables
crispr_table_Mac1 <- read_xlsx(path = "Input/Crispr-cas9/FINAL_analysis_v3.xlsx", sheet = "Mac-1")
crispr_table_Gr1 <- read_xlsx(path = "Input/Crispr-cas9/FINAL_analysis_v3.xlsx", sheet = "Gr-1")
crispr_table_Ckit <- read_xlsx(path = "Input/Crispr-cas9/FINAL_analysis_v3.xlsx", sheet = "c-kit")
dt_depletion <- read_xlsx(path = "Input/Crispr-cas9/August 2024_CRISPR_RN2_final.xlsx", sheet = "final list_07.08.24", skip = 3)


# perform the t.test statistics -----------------------------------------------------

# convert as dataframe 
dt_crispr <- data.frame("construct" = unlist(rep(crispr_table_Mac1[,2],2)),
                        "experiment" = tolower(unlist(rep(crispr_table_Mac1[,1],2))),
                        "Mac1" = unlist(crispr_table_Mac1[, c(3,4,6,7)]),
                        "Gr1" = unlist(crispr_table_Gr1[, c(3,4,6,7)]),
                        "Ckit" = unlist(crispr_table_Ckit[, c(3,4,6,7)]),
                        "day" = rep(paste0("day", c(3,5)), each = nrow(crispr_table_Mac1)*2))
dt_crispr <- as_tibble(dt_crispr)

# start to use the Thomas Eder's code here
#add gene
dt_crispr$gene <- as.factor(gsub('_[12]', '',dt_crispr$construct))

# remove genes
# dt_crispr <- dt_crispr[!dt_crispr$gene=="716_neg",]

# create the list
list_exp <- NULL
for(exp in unique(dt_crispr$experiment)){
  
  list_exp <- c(list_exp, list(dt_crispr[grep(pattern = exp, dt_crispr$experiment),]))
  print(exp)
}
names(list_exp) = unique(dt_crispr$experiment)

# t-test against Renilla
dt_stat_test1 <- NULL
dt_stat_test2 <- NULL
dt_stat_test3 <- NULL

for(exp in unique(dt_crispr$experiment)){
  
  
  print(exp)
  # select tmp dt
  tmp_dt <- list_exp[[exp]]
  
  # perform the t test
  stat.test1 <- tmp_dt %>% group_by(day) %>% t_test(data =., Mac1 ~ gene, ref.group = "Renilla") %>% adjust_pvalue(method = "fdr") %>% add_significance("p.adj")
  stat.test2 <- tmp_dt %>% group_by(day) %>% t_test(data =., Gr1 ~ gene, ref.group = "Renilla") %>% adjust_pvalue(method = "fdr") %>% add_significance("p.adj")
  stat.test3 <- tmp_dt %>% group_by(day) %>% t_test(data =., Ckit ~ gene, ref.group = "Renilla") %>% adjust_pvalue(method = "fdr") %>% add_significance("p.adj")
  
  
  dt_stat_test1 = rbind(dt_stat_test1, stat.test1)
  dt_stat_test2 = rbind(dt_stat_test2, stat.test2)
  dt_stat_test3 = rbind(dt_stat_test3, stat.test3)
  
  
}




## normalized according to renilla -----------------------------------------------------

dt_crispr <- data.frame("construct" = unlist(rep(crispr_table_Mac1[,2],2)), 
                        "experiment" = tolower(unlist(rep(crispr_table_Mac1[,1],2))),
                        "Mac1" = unlist(crispr_table_Mac1[, c(5,8)]),
                        "Gr1" = unlist(crispr_table_Gr1[, c(5,8)]),
                        "Ckit" = unlist(crispr_table_Ckit[, c(5,8)]),
                        "day" = rep(paste0("day", c(3,5)), each = nrow(crispr_table_Mac1)))
dt_crispr <- as_tibble(dt_crispr)

# start to use the Thomas Eder's code here
#add gene
dt_crispr$gene <- as.factor(gsub('_[12]', '',dt_crispr$construct ))

# remove genes
#dt_crispr <- dt_crispr[!dt_crispr$gene=="716_neg",]

# get mean over all constructs/gene
mean_data_renilla <- dt_crispr %>%  group_by(gene, day, experiment) %>% summarise_at(c("Mac1", "Gr1", "Ckit"), mean, na.rm = TRUE) %>% filter(gene == "Renilla")
#mean_data_renilla <- mean_data_renilla %>% slice(rep(1:n(), each = nrow(dt_crispr)/2)) # here change the value for repetition

# create the normalized dataframe
dt_crispr_norm <- NULL

# perform the normalization
for(exp in unique(dt_crispr$experiment)){
  
  # select the subtable
  subtable <- dt_crispr %>% filter(experiment == exp)
  
  # repeat renilla data
  tmp_renilla <- mean_data_renilla %>% filter(experiment == exp) %>% slice(rep(1:n(), each = nrow(subtable)/2))
  
  # perform the normalisation
  subtable[, 3:5] = subtable[, 3:5] / tmp_renilla[, 4:6]*100
  
  # update the dt_crispr_norm
  dt_crispr_norm <- rbind(dt_crispr_norm, subtable)
  
}


#add significant ones
s1 <- dt_stat_test1[dt_stat_test1$p <= 0.05,]
s2 <- dt_stat_test2[dt_stat_test2$p <= 0.05,]
s3 <- dt_stat_test3[dt_stat_test3$p <= 0.05,]
#check if a combination of day and group2 (gene tested) are unique or in both sets significant
df1 <- s1 %>% left_join(s2 %>% transmute(day, group2, check = 'both')) %>% replace_na(list(check = 'Mac1'))
df2 <- s2 %>% left_join(s1 %>% transmute(day, group2, check = 'both')) %>% replace_na(list(check = 'Gr1'))
df3 <- s3 %>% left_join(s1 %>% transmute(day, group2, check = 'both')) %>% replace_na(list(check = 'Ckit'))
df4 <- s1 %>% left_join(s3 %>% transmute(day, group2, check = 'both')) %>% replace_na(list(check = 'Mac1'))


#remove both entries from one df
df2 <- df2[!df2$check == "both",]
sig_genes_1stplot <- rbind(df1,df2)

#remove both entries from second df
df4 <- df4[!df4$check == "both",]
sig_genes_2ndplot <- rbind(df3,df4)

#get mean over all constructs/gene
mean_dt_crispr_norm <- dt_crispr_norm %>%  group_by(gene,day) %>% summarise_at(c("Mac1", "Gr1", "Ckit"), mean, na.rm = TRUE)

# significativity for each gene
mean_dt_crispr_norm$check_1stplot <- "ns"
mean_dt_crispr_norm$check_2ndplot <- "ns"
for (row in 1:nrow(sig_genes_1stplot)) {
  mean_dt_crispr_norm[mean_dt_crispr_norm$day == sig_genes_1stplot[row,]$day & mean_dt_crispr_norm$gene == sig_genes_1stplot[row,]$group2,]$check_1stplot <- sig_genes_1stplot[row,]$check
}
for (row in 1:nrow(sig_genes_2ndplot)) {
  mean_dt_crispr_norm[mean_dt_crispr_norm$day == sig_genes_2ndplot[row,]$day & mean_dt_crispr_norm$gene == sig_genes_2ndplot[row,]$group2,]$check_2ndplot <- sig_genes_2ndplot[row,]$check
}


## add depletion information -----------------------------------------------------

# prepare the depletion table
dt_depletion <- dt_depletion[, c(1,3,5)]
dt_depletion <- dt_depletion[-1, ]
colnames(dt_depletion) = c("experiment", "gene", "IRFP_14d")
dt_depletion = dt_depletion[!is.na(dt_depletion$IRFP_14d),]
dt_depletion$gene[grep(pattern = "VCAM1", dt_depletion$gene)] = "Vcam1"
dt_depletion[seq(1,nrow(dt_depletion), by = 2)+1, 1:2] = dt_depletion[seq(1,nrow(dt_depletion), by = 2), 1:2]
dt_depletion$IRFP_14d[grep(pattern = "essential", dt_depletion$IRFP_14d)] = 0
dt_depletion$IRFP_14d = as.numeric(dt_depletion$IRFP_14d)

# remove NA 
dt_depletion = dt_depletion[!is.na(dt_depletion$gene),]

# calculate the mean
dt_depletion$mean_IRFP_14 = rep(sapply(unique(dt_depletion$gene), function(x) mean(dt_depletion$IRFP_14d[grep(pattern = x, dt_depletion$gene)])), each =2)

# display the ggplot with log2 values
mean_dt_crispr_norm$fc <- 0
mean_dt_crispr_norm_d3 <- mean_dt_crispr_norm[mean_dt_crispr_norm$day == "day3",] 
mean_dt_crispr_norm_d5 <- mean_dt_crispr_norm[mean_dt_crispr_norm$day == "day5",] 

# day 2 and day 4 separately  
for (row in 1:nrow(dt_depletion)) {
  mean_dt_crispr_norm_d3[grepl(pattern = dt_depletion[row,]$gene, mean_dt_crispr_norm_d3$gene),]$fc <- dt_depletion[row,]$mean_IRFP_14
  mean_dt_crispr_norm_d5[grepl(pattern = dt_depletion[row,]$gene, mean_dt_crispr_norm_d5$gene),]$fc <- dt_depletion[row,]$mean_IRFP_14
}


## for the day3
# add the pvalue information for Mac1
mean_dt_crispr_norm_d3 <- dt_stat_test1 %>% dplyr::filter(day == "day3") %>%
  dplyr::select(group2, p) %>% left_join(y = ., x = mean_dt_crispr_norm_d3, by = c("gene" = "group2")) 
colnames(mean_dt_crispr_norm_d3)[ncol(mean_dt_crispr_norm_d3)] = "pval_Mac1"

# add the pvalue information for Gr1
mean_dt_crispr_norm_d3 <- dt_stat_test2 %>% dplyr::filter(day == "day3") %>%
  dplyr::select(group2, p) %>% left_join(y = ., x = mean_dt_crispr_norm_d3, by = c("gene" = "group2")) 
colnames(mean_dt_crispr_norm_d3)[ncol(mean_dt_crispr_norm_d3)] = "pval_Gr1"

# add the pvalue information for Ckit
mean_dt_crispr_norm_d3 <- dt_stat_test3 %>% dplyr::filter(day == "day3") %>%
  dplyr::select(group2, p) %>% left_join(y = ., x = mean_dt_crispr_norm_d3, by = c("gene" = "group2")) 
colnames(mean_dt_crispr_norm_d3)[ncol(mean_dt_crispr_norm_d3)] = "pval_Ckit"


## for the day5
# add the pvalue information for Mac1
mean_dt_crispr_norm_d5 <- dt_stat_test1 %>% dplyr::filter(day == "day5") %>%
  dplyr::select(group2, p) %>% left_join(y = ., x = mean_dt_crispr_norm_d5, by = c("gene" = "group2")) 
colnames(mean_dt_crispr_norm_d5)[ncol(mean_dt_crispr_norm_d5)] = "pval_Mac1"

# add the pvalue information for Gr1
mean_dt_crispr_norm_d5 <- dt_stat_test2 %>% dplyr::filter(day == "day5") %>%
  dplyr::select(group2, p) %>% left_join(y = ., x = mean_dt_crispr_norm_d5, by = c("gene" = "group2")) 
colnames(mean_dt_crispr_norm_d5)[ncol(mean_dt_crispr_norm_d5)] = "pval_Gr1"

# add the pvalue information for Ckit
mean_dt_crispr_norm_d5 <- dt_stat_test3 %>% dplyr::filter(day == "day5") %>%
  dplyr::select(group2, p) %>% left_join(y = ., x = mean_dt_crispr_norm_d5, by = c("gene" = "group2")) 
colnames(mean_dt_crispr_norm_d5)[ncol(mean_dt_crispr_norm_d5)] = "pval_Ckit"

# save in rds folder
saveRDS(mean_dt_crispr_norm_d3, file = file.path("Rds", "mean_dt_crispr_norm_d3.rds"))
saveRDS(mean_dt_crispr_norm_d5, file = file.path("Rds", "mean_dt_crispr_norm_d5.rds"))
