When working with 2 samples per condition, such as when comparing KI vs WT of a single sex, use the FindMarkers command to run MAST. Otherwise, run a pseudobulk analysis with [[DESeq2]].

## Load Packages, Set Working Directory, and Load RDS

```
# Load Packages
library(Seurat)
library(dplyr)
library(Libra)
library(MAST)
library(openxlsx)
library(tidyverse)
library(ggrepel)
library(ggplot2)
library(ggpubr)
library(cowplot)
library(EnhancedVolcano)
library(patchwork)
library(DESeq2)

# Set Working Directory
setwd("~/Downloads/KLK_scRNASeq_010225/5_seurat/")

# Optional - Load RDS
h5_seurat_class <- readRDS("outputs/7_KLK_classified_integrated_MASTRun1KIvWT.rds")
```

## Define Co-Variables

### Batch

```
h5_seurat_class@meta.data <- h5_seurat_class@meta.data |>
  dplyr::mutate(replicate = dplyr::case_when(sample %in% c("1", "2") ~ "1",
                                             sample %in% c("3", "10") ~ "2",
                                             .default = "NA"))
```

Sex is not needed in this example as only samples of the same sex were used.

## Confirm Cell Counts

```
cell_counts <- h5_seurat_class@meta.data %>%
  group_by(condition, manual_celltype, sample) %>%
  summarise(cell_count = n())
```

## Prepare Output Directory

```
de_path <- "outputs/de_out"
if(!dir.exists(de_path)){dir.create(de_path,recursive = T)}
```

## FindMarkers - Differential Gene Expression Analysis

### Set-Up - Define Celltypes and Normalize RNA Counts 

```
celltypes <- unique(h5_seurat_class$manual_celltype)
combined_df <- data.frame()

DefaultAssay(h5_seurat_class) <- "RNA"
h5_seurat_class <- NormalizeData(h5_seurat_class, assay = "RNA")
```

### Run FindMarkers on Each Cell Type

```
for (i in 1:length(celltypes)) {
  cur_celltype = celltypes[[i]]
  print(cur_celltype)
  
  cur_seurat_obj <- subset(h5_seurat_class, manual_celltype == cur_celltype)
  Idents(cur_seurat_obj) <- cur_seurat_obj$condition
  print(unique(Idents(cur_seurat_obj)))
  
  markers <- FindMarkers(object = cur_seurat_obj,
                         ident.1="KI", ident.2="WT",
                         only.pos = FALSE, min.pct = 0.1,
                         test.use = "MAST",
                         logfc.threshold = 0.1, assay='RNA',
                         recorrect_umi = FALSE,
                         latent.vars = c("replicate"))
  
  markers <- rownames_to_column(markers, "genes")
  markers$diff <- markers$pct.1 - markers$pct.2
  markers$celltype <- cur_celltype
  
  combined_df <- rbind(combined_df, markers)
}
```

### Save Results

```
## Write to Notebook
list <- split(combined_df,combined_df$celltype)
wb <- createWorkbook()
Map(function(data, nameofsheet){    
  addWorksheet(wb, nameofsheet)
  writeData(wb, nameofsheet, data)
}, list, names(list))

saveWorkbook(wb, file = "outputs/de_out/KLK_012225_FindMarkersMAST_FullStat_MASTRun1KIvWT.xlsx", overwrite = TRUE)

## Write to TSV
write.table(combined_df, "outputs/de_out/KLK_012225_FindMarkersMAST_FullStat_MASTRun1KIvWT.tsv", 
            sep = "\t", quote = F, 
            row.names = FALSE, col.names = TRUE)
```

### Get Significant Genes and Save

```
## Filter for Significant DE Genes
combined_df_sign <- combined_df %>% filter(p_val_adj < 0.05)

## Save to File
### Excel
openxlsx::write.xlsx(combined_df_sign, 
                     file = "outputs/de_out/KLK_012225_FindMarkersMAST_Sign_MASTRun1KIvWT.xlsx",
                     colNames = TRUE,
                     rowNames = FALSE,
                     borders = "columns",
                     sheetName="Stats",
                     overwrite = TRUE)

### TSV
write.table(combined_df_sign, 
            file = "outputs/de_out/KLK_012225_FindMarkersMAST_Sign_MASTRun1KIvWT.txt", 
            sep = "\t", quote = F, 
            row.names = FALSE, col.names = TRUE)

#### Save individual TSVs for each cell type.
in_de_path <- "outputs/de_out/indiv_sign"
if(!dir.exists(in_de_path)){dir.create(in_de_path,recursive = T)}

for (i in 1:length(celltypes)) {
  cur_celltype <- celltypes[[i]]
  print(cur_celltype)
  
  current_df_sign <- subset(combined_df_sign, celltype == cur_celltype)
  write.table(current_df_sign, 
              file = paste0("outputs/de_out/indiv_sign/KLK_012225_FindMarkersMAST_", cur_celltype, "_Sign_MASTRun1KIvWT.txt"), 
              sep = "\t", quote = F, 
              row.names = FALSE, col.names = TRUE)
}
```

## Visualize Results

### Volcano Plots

```
### Set Visualization Path
dviz_path <- "outputs/de_out/viz_de"
if(!dir.exists(dviz_path)){dir.create(dviz_path,recursive = T)}

### Label Genes as Up or Down Regulated
df_celltype <- combined_df_sign %>%
  mutate(LOG = -log10(p_val_adj)) %>%
  mutate(Threshold = if_else(p_val_adj < 0.05 & abs(avg_log2FC) > 0.3, "TRUE", "FALSE")) %>%
  mutate(Direction = case_when(avg_log2FC > 0.3 & p_val_adj < 0.05 ~ "UpReg", avg_log2FC < -0.3 & p_val_adj < 0.05 ~ "DownReg"))

### Make Volcano Plots
#### Enhanced Volcano
EnhancedVolcano(df_celltype,
                lab = df_celltype$genes,
                x = "avg_log2FC", 
                y = "p_val_adj",
                title = "Wild-Type vs Knock-Out",
                pCutoff = 10e-32,
                FCcutoff = 0.5,
                pointSize = 3.0,
                labSize = 6.0,
                col=c('grey', 'black', 'blue', 'red3'),
                colAlpha = 1,
                legendLabels=c('NotSig','Log2FC','p-val',
                               'p-val&Log2FC'),
                legendPosition = 'bottom',
                legendLabSize = 16,
                legendIconSize = 5.0) +
  ylim(0,300) + xlim(-5,+5)
ggsave(filename = paste0(dviz_path, "/MAST_volcano_plot_enhanced_MASTRun1KIvWT.pdf"), height = 12, width = 12)

#### Per Celltype Plots
idviz_path <- "outputs/de_out/viz_de/per_celltype_plots"
if(!dir.exists(idviz_path)){dir.create(idviz_path,recursive = T)}

for (cell in unique(df_celltype$celltype)) {
  new_df <- subset(df_celltype, celltype == cell)
  max_y <- max(-log10(filter(new_df, p_val_adj != 0)$p_val_adj))
  EnhancedVolcano(new_df,
                  lab = new_df$genes,
                  x = "avg_log2FC", 
                  y = "p_val_adj",
                  title = paste0("Wild-Type vs Knock-Out", cell),
                  pCutoff = 10e-32,
                  FCcutoff = 0.5,
                  pointSize = 3.0,
                  labSize = 6.0,
                  col=c('grey', 'black', 'blue', 'red3'),
                  colAlpha = 1,
                  legendLabels=c('NotSig','Log2FC','p-val',
                                 'p-val&Log2FC'),
                  legendPosition = 'bottom',
                  legendLabSize = 16,
                  legendIconSize = 5.0) +
    ylim(0,max_y+20) + xlim(-5,+5)
  ggsave(filename = paste0(idviz_path, "/MAST_Volcano/MAST_volcano_plot_enhanced_",cell,"_MASTRun1KIvWT.pdf"), height = 12, width = 12)
}
```

### Violin Plots and Umaps

```
combined_df_sign <- combined_df_sign %>%
  mutate(Abs = abs(avg_log2FC))

for (cell in unique(combined_df_sign$celltype)){
  top10 <- combined_df_sign %>%
    filter(celltype == cell) %>%
    arrange(-Abs) %>%
    head(10)
  
  if (nrow(top10) >= 3){
    Idents(h5_seurat_class) <- "condition"
    tmp <- subset(h5_seurat_class, manual_celltype == cell)
    p <- VlnPlot(tmp, features=top10$genes[1:3], cols = c('#003f5c','#ffa600'), combine = FALSE)
    (p[[1]] + theme(legend.position = "none") +
        p[[2]] + theme(legend.position = "none")) +
      #p[[3]] + theme(legend.position = "none")) + 
      plot_annotation(title = paste0(cell, " - top 2 differentially expressed genes"),
                      caption = paste0("N = ", nrow(filter(combined_df_sign, celltype == cell))))
    ggsave(filename = paste0(idviz_path, "/MAST_Violin/sub_Vln_", cell, "NF.pdf"), width = 12)
    
    for(g in top10$genes[1:3]){
      p <- FeaturePlot(h5_seurat_class, features = g, split.by = 'condition')
      ggsave(stringr::str_glue("{idviz_path}/MAST_Violin/FtPlot_{cell}_{g}_NF.pdf"), width = 12)
    }
    
    #Idents(seurat) <- "HTO_maxID"
    #VlnPlot(seurat, features=top10$genes[1:3])
    #ggsave(filename = paste0(save_dir, "de/viz/hto/Ridge_", cell, "_hto.pdf"), width = 12)
    
  }
}
```

### DotPlots

```
Idents(h5_seurat_class) <- "Cell"
overall_top <- combined_df_sign %>%
  arrange(-Abs) %>%
  head(20)

for (rep in unique(h5_seurat_class[["replicate"]])){
  tmp <- subset(h5_seurat_class, replicate == rep)
  DotPlot(tmp, features = unique(overall_top$gene), assay = 'RNA', split.by = 'condition') + rotate_x_text(angle = 45) +
    theme(legend.position = "right") + ggtitle(replicate)
  ggsave(paste0(idviz_path, "/dotplot_topfeats_", replicate, "_NF.pdf"), width = 8)
}
DotPlot(h5_seurat_class, features = unique(overall_top$gene), assay = 'RNA', split.by = 'condition') + rotate_x_text(angle = 45) +
  theme(legend.position = "right") + ggtitle('Overall')
ggsave(paste0(dviz_path, "/dotplot_topfeats_NF.pdf"), width = 8)

```