This next step will search for markers associated with different cell-types associated with the mouse heart. The first two programs, Garnett and ScType, are part of an automatic search. However, this data does not clearly place each cell type into its own cluster, so we will be running a manual step to assign clusters based on the output of a couple of Dotplots.

## 1. Garnett

### Load Packages, Set Directory, and Load RDS

```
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

setwd("~/Downloads/seurat_112930/")

# Optional - Load RDS
h5_seurat_no_dbl <- readRDS("katy_samples/03b_cluster_integrated_norris.rds")
```

### Set Organism Database

```
db <- org.Mm.eg.db
```

### Create Cell Data Set

```
data <- as(as.matrix(h5_seurat_no_dbl@assays$SCT@data), 'sparseMatrix')
pd <- new('AnnotatedDataFrame', data = h5_seurat_no_dbl@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)
monocle_cds <- newCellDataSet(data,
                              phenoData = pd,
                              featureData = fd,
                              lowerDetectionLimit = 0.5,
                              expressionFamily = negbinomial.size())
```

### Marker Files

#### Attempt 1

This Marker File was derived from ScType's [full cell-type specific gene sets Excel file.](https://github.com/IanevskiAleksandr/sc-type/blob/master/ScTypeDB_full.xlsx) I took the cells associated with heart and placed them in a separate TSV file, which is loaded in the following set of commands. This command will label most cells as "Visceral Neurons," which is not what we expect from these cell samples.

```
human_heart_genes <- "~/Downloads/seurat_test/katy_samples/human_heart_genes.tsv"
marker_file_path <- "katy_samples/mouse_marker_file.txt"
```

#### Attempt 2

Staying within ScType, I found [a separate database](https://sctype.app/database.php) with different cell-types associated with the heart. Though the overall results of Garnett are still messy, they seem more accurate than the first marker file. Save this cell types into a TSV file.

```
human_heart_genes <- "katy_samples/human_heart_genes2.tsv"
marker_file_path <- "katy_samples/mouse_marker_file2.txt"
```

### Gorth - Convert Human Genes to Mouse Genes

```
## Read Input File
input_genes <- read.table(human_heart_genes, header = FALSE, sep = "\t", stringsAsFactors = FALSE)

## Run gorth on each Cell Type
output <- lapply(1:nrow(input_genes), function(i) {
  cell_type <- input_genes[i, 1]
  human_genes <- strsplit(input_genes[i, 2], ",")[[1]]
  
  gorth_results <- gorth(human_genes, source_organism = "hsapiens", target_organism = "mmusculus", mthreshold = Inf, filter_na = TRUE, numeric_ns = "ENTREZGENE_ACC")
  mouse_genes <- gorth_results$ortholog_name
  
  marker_line <- paste0(">", cell_type, "\nexpressed: ", paste(mouse_genes, collapse = ", "), "\n")
})

## Create Marker File
writeLines(unlist(output), marker_file_path)
```

### Read and Check Markers

```
monocle_cds <- estimateSizeFactors(monocle_cds)
marker_check <- check_markers(monocle_cds, marker_file_path,
                              db = db,
                              cds_gene_id_type = 'SYMBOL',
                              marker_file_gene_id_type = 'SYMBOL')

## Plot Marker Check
plot_markers(marker_check)
ggsave(filename = 'katy_samples/viz_markers/marker_check_db2.png')
```

### Classify Cells

```
## Train Classifier
cls <- train_cell_classifier(cds = monocle_cds,
                             marker_file = marker_file_path,
                             db=org.Mm.eg.db,
                             cds_gene_id_type = "SYMBOL",
                             num_unknown = 50,
                             marker_file_gene_id_type = "SYMBOL")

## Run Classifier
monocle_classified <- classify_cells(monocle_cds,
                                     cls,
                                     db = db,
                                     rank_prob_ratio = 1.5,
                                     cluster_extend = TRUE,
                                     cds_gene_id_type = "SYMBOL")

## Add Cell Types
h5_seurat_class <- h5_seurat_no_dbl
h5_seurat_class[['garnett_celltype']] <- monocle_classified@phenoData@data$cell_type

# Plot Cell Classes in DimPlots
DimPlot(h5_seurat_class, group.by = 'garnett_celltype')
ggsave(filename = 'katy_samples/viz_markers/DIMPLOT_celltypes_db2.png')
```

## Dot Plotting

### Marker Genes - Take 1
Garnett assigned most of our cells as "Unknown" cell types, and it did not appear to cluster our cells based on cell type. To remedy this, Bryan and I took the marker genes from [this paper](https://elifesciences.org/articles/80479) and created a dot-plot like the one found in Figure 1B. This is used to manually annotate the based on overall gene expression of these key marker genes.

```
m = read.table("~/Downloads/seurat_112930/katy_samples/mouse_heart_markers.txt")
markers = m$V1
DefaultAssay(h5_seurat_no_dbl) <- "SCT"
Idents(h5_seurat_no_dbl) <- "integrated_snn_res.0.6"
DotPlot(h5_seurat_no_dbl, features = markers)
```

Some more manual annotation will need to be done. I combined these markers with some of the markers from the second attempt (mainly the Nodal cells to break-up the Cardiomyocyte cluster) to get my final list of annotated cells:

```
n = read.table("~/Downloads/seurat_112930/katy_samples/nodal_cell_markers.txt")
nodal_markers = n$V1
print(nodal_markers)
DotPlot(h5_seurat_no_dbl, features = nodal_markers)
```

### Add manual annotations

```
new_cells = c("Ventricular_Cardio",
              "Ventricular_Cardio", 
              "Ventricular_Cardio", 
              "Fibro",
              "Ventricular_Cardio",
              "Endocar",
              "Cardio_Rorb",
              "Differentiating_Cardio",
              "Atrial_Cardio",
              "EC",
              "Fibro",
              "Cardio_Other", 
              "Nodal_Cells",
              "SMC",
              "Peri",
              "Epicar",
              "Fibro_bmper",
              "Endocar", 
              "Macro",
              "Fibro",
              "Cardio_Other",
              "Endocar",
              "Atrial_Cardio",
              "Schwann")

h5_seurat_class$manual_celltype <- plyr::mapvalues(h5_seurat_class$integrated_snn_res.0.6, 
                                    from = 0:23,
                                    to = new_cells)
```

#### Plot Re-annotated Cells

```
p1 <- DimPlot(h5_seurat_class, group.by = 'integrated_snn_res.0.6', label = T, repel =T) + NoLegend()
p2 <- DimPlot(h5_seurat_class, group.by = "manual_celltype", label = T, repel = T) + NoLegend()
patchwork::wrap_plots(p1, p2)
ggsave("katy_samples/viz_markers/joint_dimplot.pdf", width = 10)
```

## Save RDS

```
saveRDS(h5_seurat_class, file = "katy_samples/04_classified_integrated_norris.rds")
```