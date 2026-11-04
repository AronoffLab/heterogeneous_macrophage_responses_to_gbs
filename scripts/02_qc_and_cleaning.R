#Load in 10x data followed by removing low quality cells and doublets.
#Merged cleaned data into single Seurat object

#Load libraries
suppressMessages(library(Seurat))
suppressMessages(library(DoubletFinder))
suppressMessages(library(Matrix))
suppressMessages(library(reshape))
suppressMessages(library(tidyverse))

#Create folders for images
dir.create('scripts/images/qc_and_cleaning')
dir.create('scripts/images/qc_and_cleaning/doublet_finder')

samples = list.dirs(path = 'data/processed_data/', 
                    recursive = F, full.names = F)

#Proportions determined via 10x guidance
#https://kb.10xgenomics.com/hc/en-us/articles/360001378811-What-is-the-maximum-number-of-cells-that-can-be-profiled
doublet_proportions = c(0.056, 0.064, 0.072, 0.08,
                        0.04, 0.064, 0.056, 0.064)

#Initialize counts vector to keep track of counts of each sample
#before and after cleaning
initial_counts = c()
filtered_counts = c()

#Loop through each sample, estimate doublets and filter out low quality cells
for(i in 1:length(samples)){
  data = CreateSeuratObject(Seurat::Read10X(paste0('data/processed_data/', samples[i], '/')))
  
  #Append initial number of cells prior to QC filtering
  initial_counts = c(initial_counts,  ncol(data))
  
  #Label mitochondrial genes
  data = PercentageFeatureSet(data, '^MT-', col.name = 'percent_mito')
  
  #Remove unhealthy cells and cells with low counts
  data = subset(data, subset = nFeature_RNA > 200 & nCount_RNA > 500 & percent_mito < 10)
  
  #Standard Seurat processing workflow
  data = NormalizeData(data, verbose =   F)
  data = FindVariableFeatures(data, selection.method = 'vst', nfeatures = 2000, verbose = F)
  data = ScaleData(data, verbose = F)
  data = RunPCA(data, npcs = 25, verbose = F)
  data = FindNeighbors(data, dims = 1:20, verbose = F)
  data = FindClusters(data, resolution = 1, verbose = F)
  data = RunUMAP(data, dims = 1:20, verbose = F)
  
  #Doublet estimation via DoubletFinder
  sweep = paramSweep(data, PCs = 1:20, sct = FALSE)
  sweep.stats = summarizeSweep(sweep, GT = FALSE)
  pK = find.pK(sweep.stats)
  pK = pK %>% filter(BCmetric == max(BCmetric)) %>% select(pK)
  pK = as.numeric(as.character(pK[[1]]))
  annotations = data@meta.data$seurat_clusters
  homotypic.prop = modelHomotypic(annotations)
  nExp_poi = round(doublet_proportions[i]*nrow(data@meta.data))
  nExp_poi_adj = round(nExp_poi*(1 - homotypic.prop))
  data = doubletFinder(data, PCs = 1:20, pN = 0.25, pK = pK, nExp = nExp_poi_adj, reuse.pANN = NULL, sct = FALSE)
  
  data@meta.data$DF_preds = data@meta.data$DF.classifications
  
  #Umap plot of predicted singlets and doublets
  DimPlot(data, reduction = 'umap', group.by = ls(data@meta.data)[1], 
          raster = FALSE) + 
    ggtitle(gsub('_', ' ', samples[i]))
  ggsave(paste0(samples[i], '_DF.png'), dpi = 600, 
         path = 'scripts/images/qc_and_cleaning/doublet_finder/',
         width = 8, height = 6)
  
  #Remove doublets
  data = subset(data, DF_preds == 'Singlet')
  
  #Append number of cells after filtering
  filtered_counts = c(filtered_counts, ncol(data))
  
  data@meta.data$orig.ident = samples[i]
  
  #Remove unnecessary data from processing and DoubletFinder
  data@assays$RNA$data = NULL
  data@assays$RNA$scale.data = NULL
  
  data@assays$RNA@meta.data = 
    data@assays$RNA@meta.data[, !grepl('vf_vst_counts', colnames(data@assays$RNA@meta.data))]
  data@assays$RNA@meta.data = 
    data@assays$RNA@meta.data[, !grepl('var.features', colnames(data@assays$RNA@meta.data))]
  
  data@meta.data = 
    data@meta.data[, !grepl('DF', colnames(data@meta.data))]
  data@meta.data = 
    data@meta.data[, !grepl('RNA_snn', colnames(data@meta.data))]
  data@meta.data = 
    data@meta.data[, !grepl('pANN', colnames(data@meta.data))]
  data@meta.data = 
    data@meta.data[, !grepl('seurat_clusters', colnames(data@meta.data))]
  
  assign(samples[i], data)
}

#Create dataframe of count statistics to plot
cell_counts = data.frame(sample = samples, initial = initial_counts, filtered = filtered_counts)

#Remove unnecessary variables and garbage collect
rm(i, samples, initial_counts, filtered_counts, data, doublet_proportions, sweep, sweep.stats, 
   annotations, homotypic.prop, nExp_poi, nExp_poi_adj, pK)
gc()

#Plot counts of each sample pre and post QC filtering
melt_df = melt(cell_counts, id = c('sample'))
colnames(melt_df)[2] = 'Source'
ggplot(melt_df, aes(x = sample, y = value)) + 
  geom_col(aes(color = Source, fill = Source), position = position_dodge(1), width = 0.7) + 
  theme_classic() + 
  scale_color_manual(values= c('black', 'black')) + 
  scale_fill_manual(values = c('gray', 'white')) + 
  labs(x = 'Sample', y = 'Count') + 
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0, 13000))
ggsave('Cell_Counts.png', dpi = 600, 
       path = 'scripts/images/qc_and_cleaning/',
       width = 12, height = 6)

#Remove unnecessary variables and garbage collect
rm(melt_df, cell_counts)
gc()

#Merge samples into a single Seurat object
merged_data = merge(WT_ctrl_exp1, 
                    c(WT_ctrl_exp2, WT_ctrl_exp3, WT_ctrl_exp4, 
                      WT_stim_exp1,  WT_stim_exp2,  WT_stim_exp3,  WT_stim_exp4),
                    add.cell.ids = c('WT_ctrl_exp1', 'WT_ctrl_exp2', 'WT_ctrl_exp3', 'WT_ctrl_exp4',
                                     'WT_stim_exp1', 'WT_stim_exp2', 'WT_stim_exp3', 'WT_stim_exp4'), 
                    merge.data = FALSE)

#Remove individual sample Seurat object to save on memory and garbage collect
rm(WT_ctrl_exp1, WT_ctrl_exp2, WT_ctrl_exp3, WT_ctrl_exp4,
   WT_stim_exp1, WT_stim_exp2, WT_stim_exp3, WT_stim_exp4)
gc()

#Create columns in Seurat meta data to keep track of which cells came from which samples
merged_data$sample = rownames(merged_data@meta.data)
merged_data@meta.data = separate(merged_data@meta.data, col = 'sample', 
                                 into = c('strain', 'cond', 'exp', 'barcode'), 
                                 sep = '_')
merged_data$strain_cond = paste0(merged_data$strain, '_', merged_data$cond)

merged_data = JoinLayers(merged_data)

#Standard Seurat workflow on merged data
merged_data = NormalizeData(merged_data, verbose = F)
merged_data = FindVariableFeatures(merged_data, verbose = F)
merged_data = ScaleData(merged_data, verbose = F)
merged_data = RunPCA(merged_data, npcs = 25, verbose = F)
merged_data = FindNeighbors(merged_data, dims = 1:20, reduction = 'pca', verbose = F)
merged_data = FindClusters(merged_data, resolution = 2, cluster.name = 'unintegrated_clusters', verbose = F)
merged_data = RunUMAP(merged_data, dims = 1:20, reduction = 'pca', reduction.name = 'umap', verbose = F)

#Umap plots of merged data prior to integration
DimPlot(merged_data, reduction = 'umap', group.by = 'cond', 
        raster = FALSE)
ggsave('unintegrated_umap_cond.png', dpi = 600, 
       path = 'scripts/images/qc_and_cleaning/', 
       width = 8, height = 6)
DimPlot(merged_data, reduction = 'umap', group.by = 'exp', 
        raster = FALSE)
ggsave('unintegrated_umap_exp.png', dpi = 600, 
       path = 'scripts/images/qc_and_cleaning/', 
       width = 8, height = 6)
DimPlot(merged_data, reduction = 'umap', group.by = 'orig.ident', 
        raster = FALSE)
ggsave('unintegrated_umap_cond_exp.png', dpi = 600, 
       path = 'scripts/images/qc_and_cleaning/', 
       width = 8, height = 6)
DimPlot(merged_data, reduction = 'umap', 
        raster = FALSE)
ggsave('unintegrated_umap.png', dpi = 600, 
       path = 'scripts/images/qc_and_cleaning/', 
       width = 8, height = 6)

#Violin plots of nFeature, nCount and mitochondiaPercent after filtering
#Plot with and without dots to control alpha on dots in actual figures
VlnPlot(merged_data, group.by = 'orig.ident', features = 'nFeature_RNA', pt.size = 0, ncol = 1) + NoLegend() + xlab('')
ggsave('filtered_nFeature_no_dots.png', dpi = 600, width = 15, height = 6, 
       path = 'scripts/images/qc_and_cleaning/')
VlnPlot(merged_data, group.by = 'orig.ident', features = 'nFeature_RNA', pt.size = 0.1, ncol = 1) + NoLegend() + xlab('')
ggsave('filtered_nFeature.png', dpi = 600, width = 15, height = 6, 
       path = 'scripts/images/qc_and_cleaning/')

VlnPlot(merged_data, group.by = 'orig.ident', features = 'nCount_RNA', pt.size = 0, ncol = 1) + NoLegend() + xlab('')
ggsave('filtered_nCount_no_dots.png', dpi = 600, width = 15, height = 6, 
       path = 'scripts/images/qc_and_cleaning/')
VlnPlot(merged_data, group.by = 'orig.ident', features = 'nCount_RNA', pt.size = 0.1, ncol = 1) + NoLegend() + xlab('')
ggsave('filtered_nCount.png', dpi = 600, width = 15, height = 6, 
       path = 'scripts/images/qc_and_cleaning/')

VlnPlot(merged_data, group.by = 'orig.ident', features = 'percent_mito', pt.size = 0, ncol = 1) + NoLegend() + xlab('')
ggsave('filtered_percent_mito_no_dots.png', dpi = 600, width = 15, height = 6, 
       path = 'scripts/images/qc_and_cleaning/')
VlnPlot(merged_data, group.by = 'orig.ident', features = 'percent_mito', pt.size = 0.1, ncol = 1) + NoLegend() + xlab('')
ggsave('filtered_percent_mito.png', dpi = 600, width = 15, height = 6, 
       path = 'scripts/images/qc_and_cleaning/')

#Save merged data
saveRDS(merged_data, 'unintegrated_merged_data.rds')

#Remove variables from environment
rm(list = ls())
gc()