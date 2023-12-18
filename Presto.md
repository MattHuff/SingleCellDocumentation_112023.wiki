Presto performs a Wilcoxon rank-sum test to compare gene expression between your samples. This is then used to identify genes of interest, or markers, conserved between conditions for each cluster.

## R Set-up: Loading Required Packages 

```
library(Seurat)
library(dplyr)
library(ggplot2)
library(cowplot)
library(presto)
```

## Load Seurat Object

As mentioned in previous pages, it is a good idea to keep saving your RD5 objects. If you are starting a new session, load the previous step's RD5 file. Otherwise, use the same Seurat object you just completed.

```
h5_seurat_no_dbl <- readRDS("katy_samples/03a_filtered_integrated_norris.rds")
DefaultAssay(h5_seurat_no_dbl) <- "integrated"
```

## Get Clusters

```
h5_seurat_no_dbl$seurat_clusters <- h5_seurat_no_dbl$integrated_snn_res.0.6
```

## Run Presto

```
presto_markers <- wilcoxauc(h5_seurat_no_dbl, "seurat_clusters", seurat_assay = "SCT")

# Write markers to output file:
write.csv(presto_markers, file = "katy_samples/presto_markers_clusters.csv")

# Get Top 20 markers, write to output file:
top <- top_markers(presto_markers, n = 20)
write.csv(top, file = "katy_samples/top20_presto_markers_clusters.csv")
```

## Save Seurat File

```
saveRDS(h5_seurat_no_dbl, "katy_samples/04_clustered_integrated_norris.rds")
```