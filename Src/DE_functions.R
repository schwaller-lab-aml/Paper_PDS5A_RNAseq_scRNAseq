# prepare the working environment -------------------------------------------------------------

## load the libraries -------------------------------------------------------------
library(biomaRt)


# save the figures --------------------------------------------------------

##### function to save figures for paper in png, svg and pdf formats
# filename, character value, name of the file to save without extension
# ggplot, ggplot object, contains the figure to save in the file
# dirPlot, character value (current working directory by default), indicate the path were the file must be saved
# A4, boolean value (FALSE by default), indicate if the figure must be saved in A4 landscape format
# portrait, boolean value, indicate if the format is portrait or landscape
#####
saveFigures <- function(fileName, ggplot, dirPlot = getwd(), A4 = F, portrait = F, width = 480, height = 480){
  
  if(!dir.exists(dirPlot)){
    stop("dirPlot does not exist!")
  }
  
  # calculate the width and the height for the pdf and svg format
  width_tmp <- width * 7 / 480
  height_tmp <- height * 7 / 480
  
  # save the figures in png, svg and pdf format
  # save in the svg format
  if(A4){
    if(portrait){
      svg(filename = file.path(dirPlot, paste0(fileName, ".svg")), height = 11.7, width = 8.3)
    } else svg(filename = file.path(dirPlot, paste0(fileName, ".svg")), width = 11.7, height = 8.3)
  } else {
    svg(filename = file.path(dirPlot, paste0(fileName, ".svg")), width = width_tmp, height = height_tmp)
  }
  print(ggplot)
  dev.off()
  
  # save in the png format
  if(A4){
    if(portrait){
      png(filename = file.path(dirPlot, paste0(fileName, ".png")), height = 297, width = 210, units = "mm", res = 300)
    } else png(filename = file.path(dirPlot, paste0(fileName, ".png")), width = 297, height = 210, units = "mm", res = 300)
  } else {
    png(filename = file.path(dirPlot, paste0(fileName, ".png")), width = width, height = height)
  }
  print(ggplot)
  dev.off()
  
  # save in the pdf format
  if(A4){
    if(portrait){
      pdf(file = file.path(dirPlot, paste0(fileName, ".pdf")), paper = "a4", width = 8.3, height = 11.7, family = "ArialMT") # , family = "ArialMT"
    } else  pdf(file = file.path(dirPlot, paste0(fileName, ".pdf")), paper = "a4r", width = 11.7, height = 8.3, family = "ArialMT") # , family = "ArialMT"
  } else {
    width_tmp <- width * 7 / 480
    height_tmp <- height * 7 / 480
    pdf(file = file.path(dirPlot, paste0(fileName, ".pdf")), width = width_tmp, height = height_tmp, family = "ArialMT") # , family = "ArialMT"
  }
  print(ggplot)
  dev.off()
  
}


# create_dir(path) -----------------------------------------------------------

# function to create a directory
###### function to create a directory
# path, character value, indicate the path to create if the folders did not exist yet
##### return path, character value
create_dir <- function(path){
  
  if(is.character(path)){
    
    if(is.vector(path)){
      
      if(!dir.exists(paths = path)) dir.create(path = path, recursive = T)
      
    } else stop("path must be a vector!")
    
  } else stop("path must be a character!")
  
  # return the path
  return(path)
}


# get human gene annotation for orthology with mouse ----------------------

##### get human gene annotation for orthology with mouse, code provided by Julien Roux, must be updated for the host
#
#####
getHumanOrthologous <- function(){
  
  # load the ensembl gene information
  # ensembl <- useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl", host = "https://may2024.archive.ensembl.org") # replace sept2019.archive.ensembl.org
  ensembl <- useMart(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")
  orthology <- getBM(attributes=c("ensembl_gene_id",
                                  "external_gene_name",
                                  "mmusculus_homolog_associated_gene_name",
                                  "mmusculus_homolog_ensembl_gene",
                                  "mmusculus_homolog_orthology_type",
                                  "mmusculus_homolog_subtype",
                                  "mmusculus_homolog_orthology_confidence"),
                     mart = ensembl)
  
  
  # Some filtering to keep only 1-to-1 orthologs
  orthology1to1 <- orthology[orthology$mmusculus_homolog_ensembl_gene != "",]
  orthology1to1 <- orthology1to1[orthology1to1$mmusculus_homolog_orthology_type %in% c("ortholog_one2one"),]
  
  
  ## Filter on taxonomic level. We could be more stringent here but would lose some orthologs identified as "dubious duplications"
  orthology1to1 <- orthology1to1[orthology1to1$mmusculus_homolog_subtype %in% c("Boreoeutheria", "Eutheria", "Euarchontoglires", "Theria", "Amniota"), ]
  row.names(orthology1to1) <- orthology1to1$ensembl_gene_id
  
  return(orthology1to1)
  
}

# get mouse gene annotations ----------------------

##### get human gene annotation for orthology with mouse, code provided by Julien Roux, must be updated for the host
#
#####
getMouseGene <- function(){
  
  # load the ensembl gene information
  mart <- useMart(biomart = "ensembl", dataset = "mmusculus_gene_ensembl")
  
  # list all genes
  genes_mm <- getBM(attributes = c("ensembl_gene_id", "entrezgene_id", "external_gene_name", "description", "transcript_length"), 
                    mart = mart)
  
  return(genes_mm)
}



# GSEA_hallmark(fit, list_dbs, filename, path = getwd()) -----------------------------------------------------------



# function to perform a GSEA based on hallmark database
###### function to perform GSEA based on fit object (provided by EdgeR), saved the result in excel files
# fit, DGELRT object, contains DEA results provided by EdgeR object (must contains entrezID names)
# list_dbs, vector of character values, must contain of database available in the environment (i.e c("Mm.H", "Mm.c2", etc...))
# filename, character value, names of the excel file
# path, character value, name of the directory which mut contain the excel file 
#####
GSEA_hallmark <- function(fit, list_dbs, filename, path = getwd()){
  
  # check if the output directory exist
  if(!dir.create(path)) dir.create(path, recursive = T)
  
  # create the gene list
  FC <- getGeneListforGSEA(fit = fit)
  
  # calculate the total size for all geneSets
  list_total_genes <- NULL
  for(name in list_dbs){
    
    # count the total number of genes
    dt_total <- data.frame("pathways" = names(get(name)), 
                           "total" = unlist(lapply(get(name), length)))
    
    # write the name
    list_total_genes <- c(list_total_genes, list(dt_total))
    
  }
  names(list_total_genes) = list_dbs
  
  # analyze in a loop
  list_fGSEA_results <- NULL
  for(db in list_dbs){
    
    # write the message
    print(paste0(date(), "; GSEA for ", db, " in progress..."))
    
    # run the fGSEA
    fGSEA_Res <- fgsea(get(db), FC)
    print("GSEA")
    # select the significant GSEA
    fGSEA_Res <- as_tibble(fGSEA_Res)
    fGSEA_Res = dplyr::arrange(fGSEA_Res, pval) %>% filter(padj <= 0.05)
    
    # merge with the list
    tmp_total <- list_total_genes[[db]]
    fGSEA_Res <- merge(x = fGSEA_Res, 
                       y = tmp_total, 
                       by.x = "pathway", 
                       by.y = "pathways")
    
    # save the corresponding gseaplot
    saveFigures(fileName = paste0("GSEA_MSIG-", db, "_dotplot"), 
                ggplot = dotplot_GSEAMsig(dt = fGSEA_Res), 
                dirPlot = path)
    
    # sort the table according to the adjusted pvalue
    fGSEA_Res = fGSEA_Res[order(fGSEA_Res$padj), ]
    
    # save in the list
    list_fGSEA_results = c(list_fGSEA_results, list(as.data.frame(fGSEA_Res)))
    
    # write the message
    print(paste0(date(), "; GSEA for ", db, " done."))
    
    
  }
  
  # rename the element in the list to provided this name in each sheet within the excel file
  names(list_fGSEA_results) = list_dbs
  
  
  
  # save in excel file
  write_xlsx(list_fGSEA_results, path = file.path(path, filename))
}





# GSEA_GO(fit, GO_pathway, filename, path, OrgDb, simplify) -----------------------------------------------------------



# function to perform a GSEA based on GO database
###### function to perform GSEA based on fit object (provided by EdgeR), saved the result in excel files
# fit, DGELRT object, contains DEA results provided by EdgeR object (must contains entrezID names)
# GO_pathway, vector of character values, must contain of subontology to observe (by default BP, MF and CC)
# filename, character value, names of the excel file
# path, character value, name of the directory which mut contain the excel file 
# OrgDb, OrgDB object, by default org.Mm.eg.db
# simplify, boolean value, use the simplify function provided by clusterProfiler (TRUE by default)
#####
GSEA_GO <- function(fit, GO_pathway = c("BP", "MF", "CC"), filename, 
                    path = getwd(), OrgDb = org.Mm.eg.db, simplify = T, ...){
  
  # check if the output directory exist
  if(!dir.create(path)) dir.create(path, recursive = T)
  
  # create the gene list
  FC <- getGeneListforGSEA(fit = fit)
  
  # analyze in a loop
  list_fGSEA_results <- NULL
  for(go in GO_pathway){
    
    print(paste0(date(), "; GSEA for the GO-", go, " subontology in progress..."))
    
    # run the fGSEA
    fGSEA_Res <- gseGO(FC, OrgDb = OrgDb, ont = go, ...)
    
    if(!is.null(fGSEA_Res)){
      # simplify the result
      if(simplify) fGSEA_Res = clusterProfiler::simplify(fGSEA_Res)
      
      # save the result in one plot
      if(!any(dim(fGSEA_Res) == 0)){
        pdf(file = file.path(path, paste0("GSEA_GO-", go, "_dotplot.pdf")))
        print(dotplot(fGSEA_Res, showCategory=20) + ggtitle(paste0("dotplot for GO-", go, " term")) + 
                theme(title = element_text(size = 20, face = "bold")))
        dev.off()
        
      }
      
      # select the significant GSEA
      fGSEA_Res <- as_tibble(fGSEA_Res)
      
      
    }
    
    # save in the list
    list_fGSEA_results = c(list_fGSEA_results, list(as.data.frame(fGSEA_Res)))
    
    print(paste0(date(), "; GSEA for the GO-", go, " subontology done."))
    
    
  }
  
  # rename the element in the list to prived this name in each sheet within the excel file
  names(list_fGSEA_results) = GO_pathway
  
  
  # save in excel file
  write_xlsx(list_fGSEA_results, path = file.path(path, filename))
}



# GSEA_KEGG(fit, GO_pathway, filename, path, OrgDb, simplify) -----------------------------------------------------------



# function to perform a GSEA based on KEGG database
###### function to perform GSEA based on fit object (provided by EdgeR), saved the result in excel files
# fit, DGELRT object, contains DEA results provided by EdgeR object (must contains entrezID names)
# filename, character value, names of the excel file
# path, character value, name of the directory which mut contain the excel file 
# OrgDb, OrgDB object, by default org.Mm.eg.db
# organism, character value, indicate the organism (by default mmu)
# simplify, boolean value, use the simplify function provided by clusterProfiler (TRUE by default)
#####
GSEA_KEGG <- function(fit, filename, path = getwd(), OrgDb = org.Mm.eg.db, organism = 'mmu', simplify = T, ...){
  
  # check if the output directory exist
  if(!dir.create(path)) dir.create(path, recursive = T)
  
  # provide message
  print(paste0(date(), "; GSEA for the KEGG in progress..."))
  
  # create the gene list
  FC <- getGeneListforGSEA(fit = fit)
  
  # run the fGSEA
  fGSEA_Res <- gseKEGG(FC, organism = organism, ...)
  
  if(!is.null(fGSEA_Res)){
    
    # simplify the result
    if(simplify) fGSEA_Res = setReadable(fGSEA_Res, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
    
    # save the result in one plot
    if(!any(dim(fGSEA_Res) == 0)){
      pdf(file = file.path(path, paste0("GSEA_KEGG_dotplot.pdf")))
      print(dotplot(fGSEA_Res, showCategory=20) + ggtitle(paste0("dotplot for KEGG term")) + 
              theme(title = element_text(size = 20, face = "bold")))
      dev.off()
      
    }
    
    # select the significant GSEA
    fGSEA_Res <- as_tibble(fGSEA_Res)
    
    print(paste0(date(), "; GSEA for the KEGG done."))
    
    # save in excel file
    write_xlsx(fGSEA_Res, path = file.path(path, filename))
  }
  
  
}


# dotplot_GSEAMsig(dt) -----------------------------------------------------------

# function to create the dotplot from fGSEA result based on code from enrichplot::dotplot
# dt, dataframe object, datafrome coming from the fgsea function after addition of total column
# return the ggplot object named dotplot containing the figure
dotplot_GSEAMsig <- function(dt){
  
  # conveert to tibble object
  dt <- as_tibble(dt)
  
  # calculate the Generatio
  dt$GeneRatio <- dt$size / dt$total
  
  # reordder the data
  if(nrow(dt) < 21){
    dt <- arrange(dt, padj) %>% arrange(desc(GeneRatio))
  } else {
    dt <- arrange(dt, padj) %>% slice(1:20) %>% arrange(desc(GeneRatio))
  }
  
  # reorder the pathways
  idx <- order(dt$GeneRatio, decreasing = T)
  dt$pathway <- factor(dt$pathway, levels = rev(unique(dt$pathway[idx])))
  
  # create hte figure
  dotplot <- ggplot(dt, aes(x = GeneRatio, y = pathway, color = padj, size = size)) + 
    geom_point() +
    scale_color_continuous(low="red", high="blue",
                           guide=guide_colorbar(reverse=TRUE)) +
    ylab(NULL) +
    scale_size(range=c(3, 8)) +
    guides(size  = guide_legend(order = 1),
           color = guide_colorbar(order = 2))
  
  # return the dotplot
  return(dotplot)
  
}
