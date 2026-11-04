suppressMessages(library(Seurat))
suppressMessages(library(tidyverse))
suppressMessages(library(RColorBrewer))
suppressMessages(library(pheatmap))
suppressMessages(library(ggplotify))
suppressWarnings(library(CellChat))
suppressWarnings(library(ggalluvial))
suppressMessages(library(ggplotify))
suppressMessages(library(NMF))
suppressMessages(library(circlize))

#Load data
data = readRDS('activated_stim_cells.rds')

#Run CellChat workflow
cellChat <- createCellChat(object = data, group.by = "cluster", assay = "RNA")

L_R_database = subsetDB(CellChatDB.human)

cellChat@DB = L_R_database

cellChat = subsetData(cellChat)
cellChat = identifyOverExpressedGenes(cellChat)
cellChat = identifyOverExpressedInteractions(cellChat)
cellChat = computeCommunProb(cellChat)
cellChat = computeCommunProbPathway(cellChat)
cellChat = aggregateNet(cellChat)

#Save data
saveRDS(cellChat, 'cellChat.rds')

#Remove environmental variables
rm(list = ls())
gc()