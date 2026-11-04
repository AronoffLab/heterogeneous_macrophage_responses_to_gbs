#Create a pseudogene of all differentially overexpressed genes and see which
#clusters express this pseudogene most highly
suppressMessages(library(Seurat))
suppressMessages(library(tidyverse))
suppressMessages(library(RColorBrewer))
suppressMessages(library(pheatmap))
suppressMessages(library(ggplotify))

#Load data
merged_data = readRDS('integrated_merged_data.rds')
pseudobulk = readRDS('WT_stim_response_pseudobulk.rds')
DEG = read.csv('WT_stim_response_DEG.csv')

#Curated gene set
features = c('IL1A', 'IL1B', 'TNF', 'IL6',
             'CXCL8', 'CXCL1', 'CXCL2', 'CCL2', 'CCL4', 'CCL20',
             'NFKBIA', 'TNFAIP3', 'ZC3H12A', 'BIRC3','PTGS2', 'PTX3', 'ICAM1', 'SOCS3')

#Expression level of gene set
merged_data = AddModuleScore(merged_data, features = list(features), 
                             name = 'proinflammatory_gene_signature')


metadata = merged_data[[]] |> rownames_to_column('cell')

#Define cutoff of cells whose expression level of gene set is not in the top 0.01% of
#experiment matched control cells
cutoff = metadata |> filter(cond == 'ctrl') |> group_by(exp) |>
  summarize(cutoff = quantile(proinflammatory_gene_signature1, probs = 0.999, na.rm = TRUE, names = FALSE),
            n_control = n(), .groups = 'drop')


#Censor cells below cutoff and rerun clustering & dimensionality reduction 
stim_cells = subset(merged_data, subset = cond == 'stim')
stim_cells$control_q999 = cutoff$cutoff[match(stim_cells$exp, cutoff$exp)]
stim_cells$responder = stim_cells$proinflammatory_gene_signature1 > stim_cells$control_q999
stim_cells = subset(stim_cells, subset = responder)

stim_cells = RunPCA(stim_cells, npcs = 25, verbose = F, reduction.name = 'stimulated_PCA')
stim_cells = FindNeighbors(stim_cells, dims = 1:20, verbose = F, reduction = 'stimulated_PCA')
stim_cells = FindClusters(stim_cells, resolution = 0.25, verbose = F, cluster.name = 'stimulated_clusters')
stim_cells = RunUMAP(stim_cells, dims = 1:20, verbose = F, min.dist = 0.01, spread = 0.5, reduction = 'stimulated_PCA',
                     reduction.name = 'stimulated_UMAP')

#Assign arbitrary names to each cluster
stim_cells$cluster = case_when(
  stim_cells$seurat_clusters == 0 ~ 'ASC1',
  stim_cells$seurat_clusters == 1 ~ 'ASC2',
  stim_cells$seurat_clusters == 2 ~ 'ASC3',
  stim_cells$seurat_clusters == 3 ~ 'ASC4',
  stim_cells$seurat_clusters == 4 ~ 'ASC5'
)

stim_cells$cluster = factor(stim_cells$cluster, levels = c('ASC1', 'ASC2', 'ASC3', 'ASC4', 'ASC5'))

#Save data
saveRDS(merged_data, 'integrated_merged_data.rds')
saveRDS(stim_cells, 'activated_stim_cells.rds')

#Remove environmental variables
rm(list = ls())
gc()
