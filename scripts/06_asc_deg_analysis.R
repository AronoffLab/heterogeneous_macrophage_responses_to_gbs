suppressMessages(library(Seurat))
suppressMessages(library(tidyverse))
suppressMessages(library(edgeR))
suppressMessages(library(ggrepel))
suppressMessages(library(scales))

#Load data
stim_cells = readRDS('activated_stim_cells.rds')

stim_cells$cluster_exp = paste0(stim_cells$cluster, '_', stim_cells$exp)

pseudobulk = AggregateExpression(stim_cells,
                                 return.seurat = TRUE,
                                 assays = 'RNA',
                                 group.by = 'cluster_exp')

pseudobulk = as.matrix(GetAssayData(pseudobulk, layer = 'counts'))

#Loop through each ASC and compute DEGs of each cluster vs rest of clusters
for(i in 1:length(unique(stim_cells$cluster))){
  groups = c(if(i == 1){c(1, 1, 1, 1)} else{c(0, 0, 0, 0)}, 
             if(i == 2){c(1, 1, 1, 1)} else{c(0, 0, 0, 0)},
             if(i == 3){c(1, 1, 1, 1)} else{c(0, 0, 0, 0)},
             if(i == 4){c(1, 1, 1, 1)} else{c(0, 0, 0, 0)},
             if(i == 5){c(1, 1, 1, 1)} else{c(0, 0, 0, 0)})
  
  dge = DGEList(counts = pseudobulk, 
                group = factor(groups))
  genes_to_keep = filterByExpr(dge, group = dge$samples$group)
  dge = dge[genes_to_keep, , keep = FALSE]
  dge = normLibSizes(dge)
  design = model.matrix(~ 0 + dge$samples$group)
  colnames(design) = levels(dge$samples$group)
  dge = estimateGLMCommonDisp(dge, design)
  dge = estimateGLMTrendedDisp(dge, design)
  dge = estimateGLMTagwiseDisp(dge, design)
  ET = exactTest(dge)
  DEGs = ET$table
  
  
  #Save DEG analysis results
  write.csv(DEGs, paste0('activated_stim_', i,'_DEG.csv'))
}

#Remove environmental variables
rm(list = ls())
gc()