##### command lines to create the metatable
# done by Jonathan Seguin, group of Prof. Schwaller, DBM, UKBB, Basel, Switzerland
# email: jonathan.seguin@unibas.ch, seguin.jonathan@gmail.com
# Fri Sep  4 16:34:37 2026

# prepare the working environment -----------------------------------------------------

## load the libraries -----------------------------------------------------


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

