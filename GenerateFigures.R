library(Seurat)
library(CellChat)
library(patchwork)
library(ggplot2)
library(zellkonverter)

# ! Figure 5
# region
source("/mnt/davidr/scStorage/DavidR/davidrPackage/RScripts/davidrRModule.R")

sce_young <- readH5AD(
  "/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/FiguresManuscript/Objects/scRNA_HamzaLukas_Young_ForCellChat.h5ad"
)
sce_old <- readH5AD(
  "/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/FiguresManuscript/Objects/scRNA_HamzaLukas_Old_ForCellChat.h5ad"
)

cc_young <- GenerateCellChatObject(sce_young, label="annot_cellchat", organism ="mouse", sce=T,)
cc_old <- GenerateCellChatObject(sce_old, label="annot_cellchat", organism ="mouse", sce=T,)
object.list <- list(Young = cc_young, Old = cc_old)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

saveRDS(cellchat, "/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/FiguresManuscript/Objects/CellChat_scRNA_HamzaLukas_YoungOld.rds")
saveRDS(cc_young, "/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/FiguresManuscript/Objects/CellChat_scRNA_HamzaLukas_Young.rds")
saveRDS(cc_old, "/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/FiguresManuscript/Objects/CellChat_scRNA_HamzaLukas_Old.rds")

setwd("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/CellChat")

cc_young <- readRDS("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Objects/CellChat_scRNA_HamzaLukas_Young.rds")
cc_old <- readRDS("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Objects/CellChat_scRNA_HamzaLukas_Old.rds")
object.list <- list(Young = cc_young, Old = cc_old)

cellchat <- readRDS("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Objects/CellChat_scRNA_HamzaLukas_YoungOld.rds")


pdf("InformationFlow_LymphEC_Fibroblasts.pdf", height = 3.6, width = 6)
gg1 <- rankNet(
  cellchat, mode = "comparison", measure = "weight", 
  sources.use = "LymphEC_01", targets.use = "Fibroblasts", stacked = T, do.stat = TRUE,
  title = "LymphEC_01 to Fibroblasts", color.use = c("sandybrown", "royalblue")
  )
gg2 <- rankNet(
  cellchat, mode = "comparison", measure = "weight", 
  sources.use = "LymphEC_23", targets.use = "Fibroblasts", stacked = T, do.stat = TRUE,
  title = "LymphEC_23 to Fibroblasts", color.use = c("sandybrown", "royalblue")
)
gg1 + gg2
dev.off()
# endregion


# ! Suplementary Figure 4C  - CellChat differential interactions
# region 
cc_young <- readRDS(
  "/mnt/davidr/scStorage/DavidR/Requests/ForHamza/single_cell_hamza_lukas/Results/Figures/Request_April_2025/cellchat_young_050525.rds"
)
cc_old <- readRDS(
  "/mnt/davidr/scStorage/DavidR/Requests/ForHamza/single_cell_hamza_lukas/Results/Figures/Request_April_2025/cellchat_old_050525.rds"
)
setwd("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/CellChat/Plots_From_RequestApril_2025/")


object.list <- list(Young = cc_young, Old = cc_old)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

# Circle plot showing changes in interactions
pdf('CirclePlot_DifferentialInteractions_OutgoingLymphEC.pdf')
netVisual_diffInteraction(cellchat, weight.scale = T, sources.use = 'LymphEC')
dev.off()
pdf('CirclePlot_DifferentialInteractions_IngoingLymphEC.pdf')
netVisual_diffInteraction(cellchat, weight.scale = T, targets.use = 'LymphEC')
dev.off()
# Circle plot showing changes in interactions weight
pdf('CirclePlot_DifferentialInteractions_OutgoingLymphEC_Weight.pdf')
netVisual_diffInteraction(cellchat, weight.scale = T, sources.use = 'LymphEC',  measure = "weight")
dev.off()
pdf('CirclePlot_DifferentialInteractions_IngoingLymphEC_Weight.pdf')
netVisual_diffInteraction(cellchat, weight.scale = T, targets.use = 'LymphEC',  measure = "weight")
dev.off()
# endregion

