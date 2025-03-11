This approach to annotation can be difficult, and it is ultimately based on your observation of genes expressed in each cluster. I will do my best to explain this step.

## Load Packages, Set Working Directory, and Load RDS

```
# Load Packages
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(clustree)
library(SingleCellExperiment)
library(garnett)
library(gprofiler2)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(patchwork)
library(biocmtools)

# Set Working Directory
setwd("~/Downloads/KLK_scRNASeq_010225/5_seurat/")

# Optional - Load RDS
h5_seurat_no_dbl <- readRDS("outputs/6_KLK_clustered_integrated_finalrunKIvWT.rds")
```

### Make Clusters Factors

```
h5_seurat_no_dbl$integrated_snn_res.0.3 <- factor(x = h5_seurat_no_dbl$integrated_snn_res.0.3, levels = c(0:22))
```

The levels must be equal to the total length of the chosen resolution. Here, the length is 23 - level 0 to level 22.

## Manual Annotation

### Dot Plot of Known Markers

First, select a paper that matches both your organism and tissues of interest. For this project, I used [this paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9378429/) (Leyva-Castillo et al., 2023) and the Dot Plot in Figure 1 to guide my annotation decisions.

```
m = read.table("../../KLK15_ADAMST2_Mice_060724/5_Seurat/outputs/mouse_skin_markers.txt")
markers = m$V1

DefaultAssay(h5_seurat_no_dbl) <- "RNA"
Idents(h5_seurat_no_dbl) <- "integrated_snn_res.0.3"
DotPlot(h5_seurat_no_dbl, features = markers) +
  RotatedAxis() +
  scale_color_gradient2(low = "blue", mid = "gray", high = "red")
ggsave(filename = 'outputs/viz_markers/DotPlot_LeyvaCastilloMarkers_finalrunKIvWT.pdf', width = 22, height = 17)
```

However, many clusters in this analysis do not strongly match the cell types described in this paper. My decisions for how to annotate these clusters were based on outside sources. [CellMarker 2.0](http://bio-bigdata.hrbmu.edu.cn/CellMarker)'s Heatmap tool, which accepts a comma-separated list of genes. By selecting "mouse" for species and "skin" for tissue, you can provide this tool the top 20 markers for each cluster which can assist in decision making. This is by no means reliable, however, as not every gene you provide will be considered a marker, and the website hosting CellMarker is often down. Other Cell Atlas tools, such as Tabula Muris and CellAtlas.io, can also guide decisions. While ChatGPT can be used as well, I would be cautious: for one, decide if you want it to have access to the top 20 clusters before using it. Furthermore, its results can be hamstrung.

### Create Annotation List

Once you have identified your cell types, create a list that contains these types. This list must match the numerical order of the clusters, as that will be used to match the annotations to each cluster. Note that, for this analysis, we kept clusters of the same cell type unique from one another to identify DE genes that may be lost if all cells of that type are clustered together.

```
new_cells <- c("type1a",
               "type2",
               "type1b",
               ...
               "type12")
```

This list should be 23 strings long, matching the number of clusters at our resolution.

### Annotate Celltypes

```
h5_seurat_class <- h5_seurat_no_dbl
h5_seurat_class$manual_celltype <- plyr::mapvalues(h5_seurat_class$integrated_snn_res.0.3, 
                                                   from = 0:22,
                                                   to = new_cells)
rm(h5_seurat_no_dbl)
```

## Plot Celltypes in DimPlot

```
### Solo Plot
DimPlot(h5_seurat_class, group.by = "manual_celltype", repel = T, pt.size = 2)
ggsave("outputs/viz_markers/annotated_dimplot_noLabels_finalrunKIvWT.pdf", dpi = 300)

### Joint Plot
p1 <- DimPlot(h5_seurat_class, group.by = 'integrated_snn_res.0.3', label = T, repel =T) + NoLegend()
p2 <- DimPlot(h5_seurat_class, group.by = "manual_celltype", label = T, repel = T) + NoLegend()
patchwork::wrap_plots(p1, p2)
ggsave("outputs/viz_markers/joint_dimplot_finalrunKIvWT_clustered.pdf", width = 10)
```

## Checkpoint: Save RDS File

```
saveRDS(h5_seurat_class, file = "outputs/7_KLK_classified_integrated_finalrunKIvWT.rds")
```
