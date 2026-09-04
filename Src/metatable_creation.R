##### command lines to create the metatable
# done by Jonathan Seguin, group of Prof. Schwaller, DBM, UKBB, Basel, Switzerland
# email: jonathan.seguin@unibas.ch, seguin.jonathan@gmail.com
# Fri Sep  4 16:34:37 2026

# prepare the working environment -----------------------------------------------------

## load the libraries -----------------------------------------------------


## load the functions -----------------------------------------------------

source("Src/DE_functions.R")

# load the orthologous mouse gene found in human database based on Ensembl
ortho_mouse_human <- getHumanOrthologous()

# load the mouse gene found in human database based on Ensembl
mouse_genes <- getMouseGene()

##### function to create a heatmap from a selection of clusters for all DEGs genes
#  metatable_PC15, dataframe object, provide the dataframe created by the createMetatable function
#  fits_PC15, list object, contains all fits provided by EdgeR
#  comp_clusters, vector object, contains names of fit to analyze (NULL by default), necessary to count the dysregulation of genes
#  FDR_cutoff, numeric value, cut-off for the FDR for the counting of DEG in fit (0.05 by default)
#. FC_cutoff, numeric value,  cut-off for the FC for the counting of DEG in fit (0 by default)
##### return the metatable object with supplemental columns
addColumns <- function(metatable_PC15, fits_PC15, comp_clusters = NULL, FDR_cutoff = 0.05, FC_cutoff = 0){
  
  # check the parameters
  if(!is.null(comp_clusters)){
    message(paste0("count of DEG with the following parameters: \n\tFDR: ", FDR_cutoff, "\n\tFC: ", FC_cutoff))
  }
  
  
  ## add results coming from other dataset (as with Amanadine's dataset) ---------------------------------------------------
  
  ### add RNAseq results ---------------------------------------------------
  
  # add the columns for the MLL-AF9 target
  metatable_PC15$MLLAF9_target_RNAseq = F
  
  # add the column for the MLL-AF9 target from KUMAR
  metatable_PC15$MLLAF9_target_KUMAR_C2 = F
  ids <- Mm.c2$KUMAR_TARGETS_OF_MLL_AF9_FUSION #--> check for KUMAR, not possible because of absence of internet connection
  metatable_PC15$MLLAF9_target_RNAseq[metatable_PC15$GENEID %in% mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% ids]] = T
  metatable_PC15$MLLAF9_target_KUMAR_C2[metatable_PC15$GENEID %in% mouse_genes$ensembl_gene_id[mouse_genes$entrezgene_id %in% ids]] = T
  
  # analyze for the GSE120630 (IKZF2)
  # add the columns for the GSE120630 (IKZF2)
  metatable_PC15$KO_IKZF_GSE120630 = F
  
  # load the files
  table <- xlsx::read.xlsx(file = "../../Amandine/Analysis/scrna-seq_immune_cells_after_cancer_induction/scRNAseq_template/Output/Statistics_MLL-AF9/Comparisons/GSE120630/mmc3.xlsx", header = T, sheetIndex = 1, startRow = 2)
  concat_genes <- unique(c(table$Upregulated..138..FDR.0.05, table$Down..81..FDR.0.05))
  concat_genes = na.omit(concat_genes)
  metatable_PC15$MLLAF9_target_RNAseq[toupper(metatable_PC15$SYMBOL) %in% concat_genes] = T
  metatable_PC15$KO_IKZF_GSE120630[toupper(metatable_PC15$SYMBOL) %in% na.omit(unique(table$Upregulated..138..FDR.0.05))] = "Up"
  metatable_PC15$KO_IKZF_GSE120630[toupper(metatable_PC15$SYMBOL) %in% na.omit(unique(table$Down..81..FDR.0.05))] = "Down"
  
  
  # analyze for the GSE42990 (TET1)
  # add the columns for the GSE42990 (TET1)
  metatable_PC15$KD_TET1_GSE42990 = F
  
  # load the file csv
  table_TET1 <- read.table(file = "../../Amandine/Analysis/scrna-seq_immune_cells_after_cancer_induction/scRNAseq_template/Output/Statistics_MLL-AF9/Comparisons/GSE42990/GSE42990_Control.MA9.polyA.RNAseq.txt", header = T, sep = "\t")
  table_TET1$fdr <- p.adjust(table_TET1$p_value, "BH")
  
  # select significant DEG in the table_TET1
  TET1_sign <- table_TET1$gene_id[table_TET1$fdr <= 0.05]
  
  # calculate the log2 FC
  table_TET1$logFC = log2(table_TET1$MA9 / table_TET1$Control)
  table_TET1$logFC[is.infinite(table_TET1$logFC)] = NaN
  
  # select significant DEG in the table_TET1
  TET1_up <- unique(na.omit(table_TET1$gene_id[table_TET1$logFC > 0]))
  TET1_down <- unique(na.omit(table_TET1$gene_id[table_TET1$logFC < 0]))
  
  
  # update the tables
  metatable_PC15$MLLAF9_target_RNAseq[metatable_PC15$SYMBOL %in% TET1_sign] = T
  metatable_PC15$KD_TET1_GSE42990[metatable_PC15$SYMBOL %in% intersect(TET1_sign, TET1_up)] = "Up"
  metatable_PC15$KD_TET1_GSE42990[metatable_PC15$SYMBOL %in% intersect(TET1_sign, TET1_down)] = "Down"
  
  
  
  ### add ChIPseq results ---------------------------------------------------
  
  # analyze for the GSE25911 (MLLAF9_Bernt)
  # add the columns for the GSE25911 (MLLAF9_Bernt)
  metatable_PC15$MLLAF9_target_ChIPseq = F
  metatable_PC15$MLLAF9_Bernt_GSE25911 = F
  
  
  # load the file csv
  table_Bernt_ChIPseq <- read.csv(file = "../../Amandine/Analysis/scrna-seq_immune_cells_after_cancer_induction/scRNAseq_template/Output/Statistics_MLL-AF9/Comparisons/GSE25911/mmc2_Bernt.csv", header = T)
  
  # update the tables
  metatable_PC15$MLLAF9_target_ChIPseq[toupper(metatable_PC15$SYMBOL)  %in% table_Bernt_ChIPseq$MLL.AF9.Bernt] = T
  metatable_PC15$MLLAF9_Bernt_GSE25911[toupper(metatable_PC15$SYMBOL) %in% table_Bernt_ChIPseq$MLL.AF9.Bernt] = T
  
  
  # analyze for the GSE79899 (human_BRD4)
  # add the columns for the GSE79899 (human_BRD4)
  metatable_PC15$human_BRD4_GSE79899 = F
  
  # load the file txt
  table_BRD4_ChIPseq <- read.table(file = "../../Amandine/Analysis/scrna-seq_immune_cells_after_cancer_induction/scRNAseq_template/Output/Statistics_MLL-AF9/Comparisons/GSE79899/pone.0189102.s001.txt", header = T, sep = "\t")
  
  # update the tables
  mus_genes <- ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% table_BRD4_ChIPseq$GREAT.version.3.0.0.species.assembly.hg19]
  metatable_PC15$MLLAF9_target_ChIPseq[metatable_PC15$GENEID %in% mus_genes] = T
  metatable_PC15$human_BRD4_GSE79899[metatable_PC15$GENEID %in% mus_genes] = T
  
  
  ###  add crispr-cas9 depmap results ---------------------------------------------------
  
  # add crispr-cas9 and depmap results
  depmap_table <- read.xlsx2(file = "../../Amandine/Analysis/scrna-seq_immune_cells_after_cancer_induction/scRNAseq_template/DepMap/crispr_MLLAF9_depmap.xlsx", sheetName = "Mean" )
  gc()
  depmap_table_2 <- read.xlsx2(file = "../../Amandine/Analysis/scrna-seq_immune_cells_after_cancer_induction/scRNAseq_template/DepMap/crispr_MLLAF9_depmap.xlsx", sheetName = "Mean other MLLs" )
  gc()
  depmap_table_3 <- read.xlsx2(file = "../../Amandine/Analysis/scrna-seq_immune_cells_after_cancer_induction/scRNAseq_template/DepMap/crispr_MLLAF9_depmap.xlsx", sheetName = "Mean CBF rea" )
  gc()
  
  # merge the depmap tables
  depmap_table <- merge(x = depmap_table, y = depmap_table_2, by = "Genes", suffixes = c("_MLL-AF9", "_otherMLL"))
  depmap_table <- merge(x= depmap_table, y = depmap_table_3, by = "Genes")
  
  # change the colnames
  colnames(depmap_table)[4] <- paste0(colnames(depmap_table)[4], "_CBF_rearr")
  
  # reduce the orthologouse dataframe
  mart_orthologous <- ortho_mouse_human[, c(2,3)]
  mart_orthologous <- na.omit(mart_orthologous)
  
  # add orthologous mouse gene
  depmap_table = merge(x = depmap_table, y = mart_orthologous, by.x= "Genes", by.y= "external_gene_name", all.x=T)
  
  # add Depmap in the colnames
  colnames(depmap_table)[c(1,5)] <- c("Human_genes", "id")
  
  # keep the same name for na value in the mouse genes
  depmap_table[is.na(depmap_table$id), "id"] = str_replace(tolower(depmap_table[is.na(depmap_table$id), 
                                                                                "Human_genes"]), "^\\w{1}", toupper)
  
  # merge the table to the metatable
  metatable_PC15 <- merge(x = metatable_PC15, y = depmap_table, by.x = "SYMBOL", by.y = "id", all.x = T)
  
  
  ###  add crispr-cas9 results ---------------------------------------------------
  
  # files come from the crispr-cas9_mouse.R file found in scRNAseq_template projects
  
  # read the depmap and crispr-cas9 analysis
  crispr_metatable <-read.table(file = "Mouse_crispr-cas9/metatable_crispr-cas9_results.txt", header = T, sep = "\t", quote = "")
  
  # select the columns to merge
  crispr_metatable = crispr_metatable[, c(1,30:41)]
  gc()
  
  # merge with the metatable
  metatable_PC15 = merge(x= metatable_PC15, y = crispr_metatable, by.x= "SYMBOL", 
                         by.y = "id", all.x =T)
  
  
  ## add results coming from other database ---------------------------------------------------
  # source of dataset in HUman_comparison.r file in scrna_tbm_mllaf9_in_normal_mice project
  
  ### add results coming from TARGET MLL-AF9 vs ctrl CD34 ---------------------------------------------------
  
  # read the file
  TARGET_result <- readxl::read_xlsx(path = "TARGETvsHUMAN/MLLAF9vsHum/DEGs_MLLAF9vsHum.xlsx")
  
  # add the orthologous mouse gene
  TARGET_result = merge(x = TARGET_result, y = ortho_mouse_human, 
                        by.x = "Ensembl_ID", by.y = "ensembl_gene_id")
  
  # add the column in the metatable_PC15
  metatable_PC15$TARGET_MLLAF9vsCD34 = F
  
  # add up DEG in TARGET
  metatable_PC15$TARGET_MLLAF9vsCD34[metatable_PC15$GENEID %in% TARGET_result$mmusculus_homolog_ensembl_gene[(TARGET_result$FDR <= 0.05) & (TARGET_result$logFC > 0)]] = "Up"
  
  # add down DEG in TARGET
  metatable_PC15$TARGET_MLLAF9vsCD34[metatable_PC15$GENEID %in% TARGET_result$mmusculus_homolog_ensembl_gene[(TARGET_result$FDR <= 0.05) & (TARGET_result$logFC < 0)]] = "Down"
  
  ### add results coming from TARGET MLL-AF9 vs ctrl CD34 ---------------------------------------------------
  
  # read the file
  BEAT_result <- readxl::read_xlsx(path = "BEATvsHUMAN/MLLAF9vsHum/DEGs_MLLAF9vsHum.xlsx")
  
  # add the orthologous mouse gene
  BEAT_result = merge(x = BEAT_result, y = ortho_mouse_human, 
                      by.x = "Ensembl_ID", by.y = "ensembl_gene_id")
  
  # add the column in the metatable_PC15
  metatable_PC15$BEAT_MLLAF9vsCD34 = F
  
  # add up DEG in BEAT
  metatable_PC15$BEAT_MLLAF9vsCD34[metatable_PC15$GENEID %in% BEAT_result$mmusculus_homolog_ensembl_gene[(BEAT_result$FDR <= 0.05) & (BEAT_result$logFC > 0)]] = "Up"
  
  # add down DEG in BEAT
  metatable_PC15$BEAT_MLLAF9vsCD34[metatable_PC15$GENEID %in% BEAT_result$mmusculus_homolog_ensembl_gene[(BEAT_result$FDR <= 0.05) & (BEAT_result$logFC < 0)]] = "Down"
  
  
  
  
  
  ## add results coming from DEA done in TARGET samples ---------------------------------------------------
  
  ### DEA for MLL-AF9 vs MLLr ---------------------------------------------------
  
  # load the table
  DEA_MLLr <- read_xlsx(path = "Output/DEA/TARGET/DEA_MLLAF9vsMLLr.xlsx")
  
  # initialize the column
  metatable_PC15$TARGET_MLLAF9vsMLLr = "FALSE"
  
  # add Up genes
  metatable_PC15$TARGET_MLLAF9vsMLLr[metatable_PC15$GENEID %in% DEA_MLLr$mmusculus_homolog_ensembl_gene[(DEA_MLLr$FDR < 0.05) & (DEA_MLLr$logFC > 0)]] = "Up"
  
  # add Up genes
  metatable_PC15$TARGET_MLLAF9vsMLLr[metatable_PC15$GENEID %in% DEA_MLLr$mmusculus_homolog_ensembl_gene[(DEA_MLLr$FDR < 0.05) & (DEA_MLLr$logFC < 0)]] = "Down"
  
  
  ### DEA for MLL-AF9 vs MLLr ---------------------------------------------------
  
  # load the table
  DEA_AML_norm <- read_xlsx(path = "Output/DEA/TARGET/DEA_MLLAF9vsAML_norm.xlsx")
  
  # initialize the column
  metatable_PC15$TARGET_MLLAF9vsAML_normal = "FALSE"
  
  # add Up genes
  metatable_PC15$TARGET_MLLAF9vsAML_normal[metatable_PC15$GENEID %in% DEA_AML_norm$mmusculus_homolog_ensembl_gene[(DEA_AML_norm$FDR < 0.05) & (DEA_AML_norm$logFC > 0)]] = "Up"
  
  # add Up genes
  metatable_PC15$TARGET_MLLAF9vsAML_normal[metatable_PC15$GENEID %in% DEA_AML_norm$mmusculus_homolog_ensembl_gene[(DEA_AML_norm$FDR < 0.05) & (DEA_AML_norm$logFC < 0)]] = "Down"
  
  
  ### DEA for MLL-AF9 vs MLLr ---------------------------------------------------
  
  # load the table
  DEA_other_none<- read_xlsx(path = "Output/DEA/TARGET/DEA_MLLAF9vsAML_other_none.xlsx")
  
  # initialize the column
  metatable_PC15$TARGET_MLLAF9vsAML_other_none = "FALSE"
  
  # add up genes
  metatable_PC15$TARGET_MLLAF9vsAML_other_none[metatable_PC15$GENEID %in% DEA_other_none$mmusculus_homolog_ensembl_gene[(DEA_other_none$FDR < 0.05) & (DEA_other_none$logFC > 0)]] = "Up"
  
  # add down genes
  metatable_PC15$TARGET_MLLAF9vsAML_other_none[metatable_PC15$GENEID %in% DEA_other_none$mmusculus_homolog_ensembl_gene[(DEA_other_none$FDR < 0.05) & (DEA_other_none$logFC < 0)]] = "Down"
  
  
  
  ## add results coming from DEA done in BEAT samples ---------------------------------------------------
  
  # load the table
  DEA_BEAT <- read_xlsx(path = "Output/DEA/BEAT/DEA_MLLAF9vsAML.xlsx")
  
  # initialize the column
  metatable_PC15$BEAT_MLLAF9vsAML = "FALSE"
  
  # add up genes
  metatable_PC15$BEAT_MLLAF9vsAML[metatable_PC15$GENEID %in% DEA_BEAT$mmusculus_homolog_ensembl_gene[(DEA_BEAT$FDR < 0.05) & (DEA_BEAT$logFC > 0)]] = "Up"
  
  # add down genes
  metatable_PC15$BEAT_MLLAF9vsAML[metatable_PC15$GENEID %in% DEA_BEAT$mmusculus_homolog_ensembl_gene[(DEA_BEAT$FDR < 0.05) & (DEA_BEAT$logFC < 0)]] = "Down"
  
  
  ## add results coming from Olsen et al, 2022 paper  ---------------------------------------------------
  
  # load the table
  Olsen_result <- read_xlsx(path = "Doc/Others_papers/FV_MF9degradation list_armstrong.xlsx", 
                            sheet = "RNA-Seq", skip = 1)
  
  # initialize the columns
  metatable_PC15$Armstrong_paper_Highly_sensitive = FALSE
  metatable_PC15$Armstrong_paper = "FALSE"
  
  # add down genes
  metatable_PC15$Armstrong_paper[toupper(metatable_PC15$SYMBOL) %in% toupper(na.omit(Olsen_result$`murine_dTAG-13_DN_2FC_p<0.1_24h`))] = "dTAG-13_DN_2FC_p<0.1_24h"
  
  # add up genes
  metatable_PC15$Armstrong_paper[toupper(metatable_PC15$SYMBOL) %in% toupper(na.omit(Olsen_result$`murine_dTAG-13_UP_2FC_p<0.1_24h`))] = "dTAG-13_UP_2FC_p<0.1_24h"
  
  # add highly sensitive
  metatable_PC15$Armstrong_paper_Highly_sensitive[toupper(metatable_PC15$SYMBOL) %in% toupper(na.omit(Olsen_result$`"highly_sensitive_genes"_murine_dTAG-13_DN_1.5FC_p<0.1_3h`))] = TRUE
  
  
  
  ## add results coming from human cell lines analysis ---------------------------------------------------
  
  # load the table
  MOLM13vsHL60_GSE101821 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE101821_Homo_sapiens/DEG_tables.xlsx",
                                      sheet = "MOLM-13vsHL-60")
  MOLM13vsHL60_GSE101821 <- as_tibble(MOLM13vsHL60_GSE101821)
  
  # initialize the columns
  metatable_PC15$MOLM13vsHL60_GSE101821 = FALSE
  
  # add down genes
  down <- filter(MOLM13vsHL60_GSE101821, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsHL60_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MOLM13vsHL60_GSE101821, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsHL60_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  MOLM13vsKASUMI1_GSE101821 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE101821_Homo_sapiens/DEG_tables.xlsx",
                                         sheet = "MOLM-13vsKASUMI-1")
  MOLM13vsKASUMI1_GSE101821 <- as_tibble(MOLM13vsKASUMI1_GSE101821)
  
  # initialize the columns
  metatable_PC15$MOLM13vsKASUMI1_GSE101821 = FALSE
  
  # add down genes
  down <- filter(MOLM13vsKASUMI1_GSE101821, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsKASUMI1_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MOLM13vsKASUMI1_GSE101821, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsKASUMI1_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  MOLM13vsMV411_GSE101821 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE101821_Homo_sapiens/DEG_tables.xlsx",
                                       sheet = "MOLM-13vsMV4-11")
  MOLM13vsMV411_GSE101821 <- as_tibble(MOLM13vsMV411_GSE101821)
  
  # initialize the columns
  metatable_PC15$MOLM13vsMV411_GSE101821 = FALSE
  
  # add down genes
  down <- filter(MOLM13vsMV411_GSE101821, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsMV411_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MOLM13vsMV411_GSE101821, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsMV411_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  MV411vsHL60_GSE101821 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE101821_Homo_sapiens/DEG_tables.xlsx",
                                     sheet = "MV4-11vsHL-60")
  MV411vsHL60_GSE101821 <- as_tibble(MV411vsHL60_GSE101821)
  
  # initialize the columns
  metatable_PC15$MV411vsHL60_GSE101821 = FALSE
  
  # add down genes
  down <- filter(MV411vsHL60_GSE101821, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MV411vsHL60_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MV411vsHL60_GSE101821, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MV411vsHL60_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  MV411vsKASUMI1_GSE101821 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE101821_Homo_sapiens/DEG_tables.xlsx",
                                        sheet = "MV4-11vsKASUMI-1")
  MV411vsKASUMI1_GSE101821 <- as_tibble(MV411vsKASUMI1_GSE101821)
  
  # initialize the columns
  metatable_PC15$MV411vsKASUMI1_GSE101821 = FALSE
  
  # add down genes
  down <- filter(MV411vsKASUMI1_GSE101821, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MV411vsKASUMI1_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MV411vsKASUMI1_GSE101821, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MV411vsKASUMI1_GSE101821[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  MOLM13vsHL60_GSE155929 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE155929_Homo_sapiens/DEG_tables.xlsx",
                                      sheet = "MOLM-13vsHL-60")
  MOLM13vsHL60_GSE155929 <- as_tibble(MOLM13vsHL60_GSE155929)
  
  # initialize the columns
  metatable_PC15$MOLM13vsHL60_GSE155929 = FALSE
  
  # add down genes
  down <- filter(MOLM13vsHL60_GSE155929, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsHL60_GSE155929[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MOLM13vsHL60_GSE155929, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsHL60_GSE155929[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  MOLM13vsK562_GSE186131 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE186132_Homo_sapiens/DEG_tables.xlsx",
                                      sheet = "MOLM-13vsK562")
  MOLM13vsK562_GSE186131 <- as_tibble(MOLM13vsK562_GSE186131)
  
  # initialize the columns
  metatable_PC15$MOLM13vsK562_GSE186131 = FALSE
  
  # add down genes
  down <- filter(MOLM13vsK562_GSE186131, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsK562_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MOLM13vsK562_GSE186131, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsK562_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  MOLM13vsMV411_GSE186131 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE186132_Homo_sapiens/DEG_tables.xlsx",
                                       sheet = "MOLM-13vsMV4-11")
  MOLM13vsMV411_GSE186131 <- as_tibble(MOLM13vsMV411_GSE186131)
  
  # initialize the columns
  metatable_PC15$MOLM13vsMV411_GSE186131 = FALSE
  
  # add down genes
  down <- filter(MOLM13vsMV411_GSE186131, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsMV411_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MOLM13vsMV411_GSE186131, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MOLM13vsMV411_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  THP1vsK562_GSE186131 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE186132_Homo_sapiens/DEG_tables.xlsx",
                                    sheet = "THP-1vsK562")
  THP1vsK562_GSE186131 <- as_tibble(THP1vsK562_GSE186131)
  
  # initialize the columns
  metatable_PC15$THP1vsK562_GSE186131 = FALSE
  
  # add down genes
  down <- filter(THP1vsK562_GSE186131, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$THP1vsK562_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(THP1vsK562_GSE186131, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$THP1vsK562_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  # load the table
  THP1vsMV411_GSE186131 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE186132_Homo_sapiens/DEG_tables.xlsx",
                                     sheet = "THP-1vsMV4-11")
  THP1vsMV411_GSE186131 <- as_tibble(THP1vsMV411_GSE186131)
  
  # initialize the columns
  metatable_PC15$THP1vsMV411_GSE186131 = FALSE
  
  # add down genes
  down <- filter(THP1vsMV411_GSE186131, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$THP1vsMV411_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(THP1vsMV411_GSE186131, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$THP1vsMV411_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  
  # load the table
  MV411vsK562_GSE186131 <- read_xlsx(path = "../DEA_mRNAseq_GEO_dataset/Analysis_RNAseq_GEO_GSE186132_Homo_sapiens/DEG_tables.xlsx",
                                     sheet = "MV4-11vsK562")
  MV411vsK562_GSE186131 <- as_tibble(MV411vsK562_GSE186131)
  
  # initialize the columns
  metatable_PC15$MV411vsK562_GSE186131 = FALSE
  
  # add down genes
  down <- filter(MV411vsK562_GSE186131, FDR <= 0.05, logFC < 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MV411vsK562_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% down$SYMBOL]] = "Down"
  
  # add up genes
  up <- filter(MV411vsK562_GSE186131, FDR <= 0.05, logFC > 0) %>% dplyr::select(SYMBOL)
  metatable_PC15$MV411vsK562_GSE186131[metatable_PC15$GENEID %in% ortho_mouse_human$mmusculus_homolog_ensembl_gene[ortho_mouse_human$external_gene_name %in% up$SYMBOL]] = "Up"
  
  
  
  ## add columns to summaryze the RNAseq results ---------------------------------------------------
  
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
  

# code line 1991 from create_metatable_Athimed_v2_allPhases_finalAnnotation.R 
all_metatable_Athimed = createMetatable(fits_PC15 = fits_Athimed_allPhase_finalAnnot, 
                                        comp_clusters = names(fits_Athimed_allPhase_finalAnnot))
all_metatable_Athimed <- addColumns(metatable_PC15 = all_metatable_Athimed, 
                                    fits_PC15 = fits_Athimed_allPhase_finalAnnot,
                                    comp_clusters = c("preproB.D10", "MPPStemcell.D10", "MPPStemcell.D60", "GMPgranulocytesprog.D10", "GMPgranulocytesprog.D60", "granu1.D10", "granu1.D60", "granu2.D10", "granu2.D60", "granu3.D10", "granu3.D60", "granu4.D10", "granu4.D60", "GMPmonocytesprog.D10", "GMPmonocytesprog.D60", "mono1.D10", "mono1.D60", "mono2.D10", "mono2.D60"), 
                                    FDR_cutoff = 0.1)

# add the crispr-cas9 columns
all_metatable_Athimed <- addCrisprCas9_result(metatable_PC15 = all_metatable_Athimed)

#for(cluster in unique(sapply(names(fits_Athimed_allPhase_finalAnnot), function(x) strsplit(x, split = "\\.")[[1]][1]))){


# check if there is comparison at d10 and d60
# if(all(paste0(cluster, c(".D10", ".D60")) %in% names(fits_Athimed_allPhase_finalAnnot))){

# calculate the ratio
#  all_metatable_Athimed$tmp = all_metatable_Athimed[, paste0("logFC_", cluster, ".D60")] / all_metatable_Athimed[, paste0("logFC_", cluster, ".D10")] 

# change the tmp name
# colnames(all_metatable_Athimed)[grep(pattern = "tmp", colnames(all_metatable_Athimed))] = paste0(cluster, "_score")

# calculate the log2 score
#all_metatable_Athimed$tmp = log2(all_metatable_Athimed[, paste0(cluster, "_score")])

# change the tmp name for log2
#colnames(all_metatable_Athimed)[grep(pattern = "tmp", colnames(all_metatable_Athimed))] = paste0("log2_", cluster, "_score")    

#}

#}


# sort the genes according to the Up
Up_id <- order(all_metatable_Athimed$`# Up`, decreasing = T)
all_metatable_Athimed = all_metatable_Athimed[Up_id,]

# new selection of Federica
selected_genes <- c("Hoxa9", "Meis1", "Tsc22d2", "Igf2bp3", "CD63", "Pds5a", "Pde3b", "Rnf220")



# create the list to save all metatable
list_metatables_all <- list("all" = all_metatable_Athimed,
                            "DEG" = all_metatable_Athimed[all_metatable_Athimed$total != 0, ],
                            "crispr genes" = all_metatable_Athimed[all_metatable_Athimed$SYMBOL %in% c(Amandine_list, Jonathan_list), ],
                            "selected crispr genes" = all_metatable_Athimed[all_metatable_Athimed$SYMBOL %in% selected_genes, ])

# write the excel file
write_xlsx(list_metatables_all, path = file.path(out_dir_Athimed_allPhase_FinalAnnotation, "metatable_Athimed_all.xlsx"))
#write_xlsx(list_metatables_all, path = file.path(out_dir_Athimed_allPhase, "metatable_Athimed_all_v2.xlsx"))

# selection 
selection <- names(fits_Athimed_allPhase_finalAnnot)

# merge all clusters
metatable_Athimed <- createMetatable(fits_PC15 = fits_Athimed_allPhase_finalAnnot, 
                                     comp_clusters = selection)

# add columns
metatable_Athimed <- addColumns(metatable_PC15 = metatable_Athimed, fits_PC15 = fits_Athimed_allPhase_finalAnnot, comp_clusters = selection, FDR_cutoff = 0.1)

# add the crispr-cas9 columns
metatable_Athimed <- addCrisprCas9_result(metatable_PC15 = metatable_Athimed)

# sort the genes according to the Up
Up_id <- order(metatable_Athimed$`# Up`, decreasing = T)
metatable_Athimed = metatable_Athimed[Up_id,]

# select the final list for the crispr-cas9 master list
master_list_Crispr <- c("Baz1a", "Cd300lb", "Cd37", "Cd63", "Chd9", "Cnbp", "Dgkg",
                        "Dsp", "Epha7", "Erlin1", "Esco2", "Fgr", "Gas7", "Gfi1",
                        "Hipk3", "Hoxa9", "Hpgd", "Igf2bp3", "Inppl1", 
                        "Meis1", "Nipbl", "Nrg4", "Nxt2", "Olfm4", "Pbx3", "Pde3b",
                        "Pds5a", "Pecam1", "Rev1", "Rnf220", "Sgk3", "Sh3kbp1", 
                        "Slc38a1", "Tln1", "Tm7sf3", "Tsc22d2", "Vcam1") # removed Itgam

# update the Jonathan list
Jonathan_list_updated <-c(Jonathan_list, c("Slc3a2", "Atp1b3", "Birc5", "Cd63", "Vcam1", "Pecam1", "Mpo"))


# create the list to save all metatable
list_metatables <- list("all" = metatable_Athimed,
                        "DEG" = metatable_Athimed[metatable_Athimed$total != 0, ],
                        "crispr genes" = metatable_Athimed[metatable_Athimed$SYMBOL %in% unique(c(Amandine_list, Jonathan_list_updated)), ],
                        "final crispr genes" = metatable_Athimed[toupper(metatable_Athimed$SYMBOL) %in% toupper(master_list_Crispr), ])

# write the excel file
write_xlsx(list_metatables, path = file.path(out_dir_Athimed_allPhase_FinalAnnotation, "metatable_Athimed_FDR0.1.xlsx"))

