#Differentially expressed gene analysis on WT stimulated vs WT control
suppressMessages(library(Seurat))
suppressMessages(library(Matrix))
suppressMessages(library(ggrepel))
suppressMessages(library(reshape))
suppressMessages(library(tidyverse))
suppressMessages(library(RColorBrewer))
suppressMessages(library(edgeR))

options(ggrepel.max.overlaps = 20)

#Load in integrated merged 10x data
merged_data = readRDS('integrated_merged_data.rds')

#Create pseudobulk for DEG analysis
pseudobulk = AggregateExpression(merged_data, 
                                 return.seurat = T, 
                                 assays = 'RNA', 
                                 group.by = c('cond', 'exp'))

#Remove unnecessary data and garbage collect
rm(merged_data)
gc()

#Get counts matrix from pseudobulk to use in EdgeR
counts = as.matrix(GetAssayData(pseudobulk, layer = 'counts'))

#Find WT stimulation response DEGs
WT_stim_response_info = c('ctrl', 'ctrl', 'ctrl', 'ctrl', 
                          'stim', 'stim', 'stim', 'stim')
dge = DGEList(counts = counts, 
              group = factor(WT_stim_response_info))
genes_to_keep = filterByExpr(dge, group = dge$samples$group)
dge = dge[genes_to_keep, , keep = FALSE]
dge = normLibSizes(dge)
design = model.matrix(~ 0 + dge$samples$group)
colnames(design) = levels(dge$samples$group)
dge = estimateGLMCommonDisp(dge, design)
dge = estimateGLMTrendedDisp(dge, design)
dge = estimateGLMTagwiseDisp(dge, design)
ET = exactTest(dge)
ET = topTags(ET, n = Inf)
WT_stim_response = ET$table

WT_stim_response$gene = rownames(WT_stim_response)
WT_stim_response = WT_stim_response %>% 
  mutate(DEG = case_when(logFC >= 1 & FDR <= 1e-3 ~'Overexpressed', 
                         logFC <= -1 & FDR <= 1e-3 ~'Underexpressed', 
                         TRUE ~'NS'))

#Save DEG analysis results and pseudobulk
write.csv(WT_stim_response, 'WT_stim_response_DEG.csv')
saveRDS(pseudobulk, 'WT_stim_response_pseudobulk.rds')

rm(list = ls())
gc()