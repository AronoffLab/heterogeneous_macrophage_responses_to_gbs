#Integrates QC filtered 10x scRNA-seq data on condition
suppressMessages(library(Seurat))
suppressMessages(library(Matrix))
suppressMessages(library(reshape))
suppressMessages(library(tidyverse))

#Create folders for images
dir.create('scripts/images/data_integration')

#Load unintegrated merged data from QC and cleaning
merged_data = readRDS('unintegrated_merged_data.rds')

#Split unintegrated data by condition
cond_list = SplitObject(merged_data, split.by = 'cond')

#Remove unnecessary files and garbage collect
rm(merged_data)
gc()

#Extract seurat objects from cond_list
WT_ctrl = cond_list[[1]]
WT_stim = cond_list[[2]]

#Remove unnecessary files and garbage collect
rm(cond_list)
gc()

#Split ctrl and stim objects by exp number
WT_ctrl[['RNA']] = split(WT_ctrl[['RNA']], f = WT_ctrl$exp)
WT_stim[['RNA']] = split(WT_stim[['RNA']], f = WT_stim$exp)

#Integrate each object
WT_ctrl = IntegrateLayers(WT_ctrl, method = CCAIntegration, new.reduction = 'integrated_pca')
WT_stim = IntegrateLayers(WT_stim, method = CCAIntegration, new.reduction = 'integrated_pca')

#Rejoin layers
WT_ctrl[['RNA']] = JoinLayers(WT_ctrl[['RNA']])
WT_stim[['RNA']] = JoinLayers(WT_stim[['RNA']])

#Merge integrated data into a single Seurat object
merged_data = merge(WT_ctrl, 
                    c(WT_stim),
                    add.cell.ids = c('WT_ctrl', 'WT_stim'),
                    merge.dr = TRUE)

#Remove individual Seurat objects to save on memory and garbage collect
rm(WT_ctrl, WT_stim)
gc()

merged_data = JoinLayers(merged_data)

#Rerun dimensionality reduction on merged integrated data
merged_data = FindNeighbors(merged_data, dims = 1:20, reduction = 'integrated_pca', verbose = F)
merged_data = FindClusters(merged_data, resolution = 2, cluster.name = 'integrated_clusters', verbose = F)
merged_data = RunUMAP(merged_data, dims = 1:20, reduction = 'integrated_pca', reduction.name = 'integrated_umap', verbose = F)

#Save integrated merged data
saveRDS(merged_data, 'integrated_merged_data.rds')

#Create UMAP plots of integrated merged data
DimPlot(merged_data, reduction = 'integrated_umap', group.by = 'cond',
        raster = FALSE)
ggsave('integrated_umap_cond.png', dpi = 600,
       path = 'scripts/images/data_integration/',
       width = 8, height = 6)
DimPlot(merged_data, reduction = 'integrated_umap', group.by = 'exp',
        raster = FALSE)
ggsave('integrated_umap_exp.png', dpi = 600,
       path = 'scripts/images/data_integration/',
       width = 8, height = 6)
DimPlot(merged_data, reduction = 'integrated_umap', group.by = 'orig.ident', 
        raster = FALSE)
ggsave('integrated_umap_cond_exp.png', dpi = 600,
       path = 'scripts/images/data_integration/',
       width = 8, height = 6)
DimPlot(merged_data, reduction = 'integrated_umap',
        raster = FALSE, label = TRUE)
ggsave('integrated_umap.png', dpi = 600,
       path = 'scripts/images/data_integration/',
       width = 8, height = 6)

#Plot cluster counts grouped by condition
df = data.frame(merged_data$integrated_clusters, merged_data$cond)
colnames(df) = c('cluster', 'cond')
counts = df %>% group_by(across(all_of(c('cluster', 'cond')))) %>% summarize(count = n())

ggplot(counts, aes(x = cluster, y = count)) +
  geom_col(aes(fill = cond), position = 'dodge') +
  theme_classic()+ 
  scale_y_continuous(expand = c(0, 0), limits = c(0, 3000))
ggsave('cluster_counts_by_cond.png', dpi = 600,
       path = 'scripts/images/data_integration/',
       width = 12, height = 6)

#Remove variables from environment
rm(list = ls())
gc()