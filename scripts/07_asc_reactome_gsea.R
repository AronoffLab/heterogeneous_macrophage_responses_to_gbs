suppressMessages(library(tidyverse))
suppressMessages(library(cowplot))
suppressMessages(library(latex2exp))
suppressMessages(library(fgsea))

#Load in reactome gene set
pathways = gmtPathways('c2.cp.reactome.v2026.1.Hs.symbols.gmt')

#Run Reactome GSEA for each ASC
for(i in 1:5){
  asc_data = read.csv(paste0('activated_stim_', i, '_DEG.csv'))
  asc_data = asc_data[order(asc_data$logFC, decreasing = TRUE), ]
  asc_ranks = asc_data$logFC
  names(asc_ranks) = asc_data$X
  
  gsea_results = fgsea(pathways = pathways,
                       stats = asc_ranks,
                       minSize = 15,
                       maxSize = 500)
  
  gsea_results = gsea_results[order(gsea_results$NES, decreasing = TRUE), c(1:7)]
  
  write.csv(gsea_results, paste0('asc_', i, '_gsea_results.csv'))
}

#Remove environmental variables
rm(list = ls())
gc()