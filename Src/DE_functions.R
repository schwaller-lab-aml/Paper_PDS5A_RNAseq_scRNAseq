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
  ensembl <- useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl", host = "https://may2024.archive.ensembl.org") # replace sept2019.archive.ensembl.org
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


