I ran multiple iterations of this Seurat analysis:
1. The initial analysis compared 5 knock-ins against 5 wild-type.
2. After removing 2 of each sample, I reran a sex-specific analysis twice: 2 female KIs against 2 female WTs, and 2 male KIs against 2 WTs.
3. A combined analysis of these 8 samples.

This documentation represents the 3rd iteration, but I will provide information on the 2nd due to a difference in how the differential expression is handled.

## Load Packages and Set Working Directory

```
# Load Packages
library(Seurat)
library(SeuratData)
library(dplyr)
library(plyr)
library(hdf5r)
library(patchwork)
library(sctransform)
library(ggplot2)
library(cowplot)
library(stringr)
library(clustree)
library(harmony)
library(tibble)
library(gtools)

# Set Working Directory
setwd("~/Downloads/KLK_scRNASeq_010225/5_seurat/")
#dir.create("outputs", recursive = T)
```

## Run Seurat
### Obtain Seurat Objects for Samples

```
# Read Filtered H5 Files
file_names <- c(list.files(path = "../4_cellbender/male_KIvWT", pattern = "\\_sing.h5", full.names = TRUE), list.files(path = "../4_cellbender/female_KIvWT", pattern = "\\_sing.h5", full.names = TRUE))
file_names <- mixedsort(file_names)
h5_read <- lapply(file_names, Read10X_h5)
h5_seurat <- lapply(h5_read, CreateSeuratObject)
h5_seurat <- merge(h5_seurat[[1]], y = h5_seurat[2:length(h5_seurat)], add.cell.ids = c("1", "2", "3", "10", "4", "6", "7", "8"), project = "KLK_011725")
h5_seurat <- JoinLayers(h5_seurat)

# Add sample column to metadata
sample <- str_split_i(colnames(h5_seurat), pattern = "_", 1)
h5_seurat$sample <- sample
```

The mixed sort step is to account for sample 10, which is often placed in the wrong order. The sample numbers are placeholders for the actual sample names.

#### Sex-Specific Analysis

This is largely similar to the earlier code, the main difference being that instead of joining two individual lists, you will use one of each list. Keep in mind that as you are only using half of the data, do not add cell IDs for any samples that are not present in the current analysis. Check with the metadata to make sure you are only including cells from the sex you are focusing on.

```
## Female
file_names <- list.files(list.files(path = "../4_cellbender/female_KIvWT", pattern = "\\_sing.h5", full.names = TRUE)
file_names <- mixedsort(file_names)
h5_read <- lapply(file_names, Read10X_h5)
h5_seurat <- lapply(h5_read, CreateSeuratObject)
h5_seurat <- merge(h5_seurat[[1]], y = h5_seurat[2:length(h5_seurat)], add.cell.ids = c("1", "2", "3", "10"), project = "KLK_011725")
h5_seurat <- JoinLayers(h5_seurat)

# Add sample column to metadata
sample <- str_split_i(colnames(h5_seurat), pattern = "_", 1)
h5_seurat$sample <- sample

## Male
file_names <- list.files(path = "../4_cellbender/male_KIvWT", pattern = "\\_sing.h5", full.names = TRUE)
file_names <- mixedsort(file_names)
h5_read <- lapply(file_names, Read10X_h5)
h5_seurat <- lapply(h5_read, CreateSeuratObject)
h5_seurat <- merge(h5_seurat[[1]], y = h5_seurat[2:length(h5_seurat)], add.cell.ids = c("4", "6", "7", "8"), project = "KLK_011725")
h5_seurat <- JoinLayers(h5_seurat)

# Add sample column to metadata
sample <- str_split_i(colnames(h5_seurat), pattern = "_", 1)
h5_seurat$sample <- sample
```

### Detect Mitochondrial Gene Percentages

```
h5_seurat[['pMito']] <- PercentageFeatureSet(h5_seurat, pattern = "^[Mm][Tt]-")
head(h5_seurat)
```

### Add Nuclear Fraction

This was calculated during the [[DropletQC]] step. Make sure you have transferred the CSVs from Palmetto to your computer. As with the initial loading step, I split the file locations between male and female.

```
# Add Nuclear Fraction
nf_files <- c(list.files(path = "../4_cellbender/DropletQC/male_KIvWT", pattern = "\\.csv", full.names = TRUE), list.files(path = "../4_cellbender/DropletQC/female_KIvWT", pattern = "\\.csv", full.names = TRUE))
nf_files <- mixedsort(nf_files)
for(n in nf_files){
  cur_nf <- read.csv(n, header = TRUE, sep = ",")
  #cur_sample <- str_split_i(str_split_i(basename(n), pattern = "_", 2), pattern = "-", 1)
  cur_sample <- str_split_i(paste0(str_split_i(basename(n), pattern = "_", 3), 
                                   "-", 
                                   str_split_i(basename(n), pattern = "_", 4)), 
                            pattern = "\\.", 1)
  cur_nf$X <- paste0(cur_sample, "_", cur_nf$X)
  cur_nf <- column_to_rownames(cur_nf, "X")
  
  h5_seurat <- AddMetaData(h5_seurat, cur_nf, "nuclear_fraction")
}
head(h5_seurat)
```

### Save Unfiltered RDS Object

```
saveRDS(h5_seurat, file="./outputs/1_KLK_combined_unfiltered_seurat_rerunKIvWT.rds")

```

If your analysis is interrupted, you can use an RDS file to save your progress up to this point. Load the RDS file with the following command:

```
h5_seurat <- readRDS(file="./outputs/1_KLK_combined_unfiltered_seurat_rerunKIvWT.rds")
```