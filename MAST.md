MAST is the Differential Gene Expression step of this pipeline - this identifies genes in each cell type that are differentially expressed between our condition (wild-type versus knockout.) The first version of this pipeline used Libra, which is the standard pipeline for this analysis, but the new pipeline is better able to handle co-variates.

## Set-Up: Load packages, set working directory, and load RDS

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

# Set Working Directory
setwd("~/Downloads/seurat_112930/")

# Optional - Load RCS
h5_seurat_class <- readRDS("katy_samples/04_classified_integrated_norris.rds")
```

## Add Co-Variates

It is good practice to know which replicates your samples belong to, which can be used to eliminate spurious differences unique to one sample. 

For this run, knowing the sex of your samples is especially important because our wild-type and knock-out samples happened to line up perfectly with sex. Of the four original samples, three are male (1 wild-type and both knock-outs) and one is female (the remaining wild-type.) The male wild-type sample was the same sample that gave us issues, so we are now comparing one wild-type female against two knock-out males. When the Libra pipeline is run, the highest DE genes will be sex-specific genes for this reason. The pipeline we will run accounts for sex as a latent variable, so its results will not be driven by the sex-determining genes.

Finally, I added cell count as a latent variable because we are comparing 1 wild-type against 2 knock-outs. It is not outside the realm of possibility that genes will incorrectly be marked as differentially expressed due to the knock-out samples having more copies of a gene than the wild-type sample. So far, the results have been identical, but 

```
# Define Replicates
h5_seurat_class@meta.data <- h5_seurat_class@meta.data |>
  dplyr::mutate(replicate = dplyr::case_when(sample %in% c("1", "3") ~ "1",
                                             sample %in% c("2", "4") ~ "2",
                                             .default = "NA"))

# Define Sex
h5_seurat_class@meta.data <- h5_seurat_class@meta.data |>
  dplyr::mutate(sex = dplyr::case_when(sample %in% c("1", "3", "4") ~ "M",
                                       sample == "2" ~ "F",
                                       .default = "NA"))

# Define Number of Cells
cell_counts <- h5_seurat_class@meta.data %>%
  group_by(condition, manual_celltype) %>%
  summarise(cell_count = n())

h5_seurat_class@meta.data <- h5_seurat_class@meta.data |>
  dplyr::mutate(cell_count = cell_counts$cell_count[match(paste(condition, manual_celltype), paste(cell_counts$condition, cell_counts$manual_celltype))])
```

## Run Find Markers with MAST

### Prepare output directories

```
# Create DE Output Directory
de_path <- "katy_samples/de_out"
if(!dir.exists(de_path)){dir.create(de_path,recursive = T)}
```

### Set-Up Loop

```
celltypes <- unique(h5_seurat_class$manual_celltype)
combined_df <- data.frame()
```

### Command to Run MAST

```
for (i in 1:length(celltypes)) {
  cur_celltype = celltypes[[i]]
  print(cur_celltype)
  
  cur_seurat_obj <- subset(h5_seurat_class, manual_celltype == cur_celltype)
  Idents(cur_seurat_obj) <- cur_seurat_obj$condition
  print(unique(Idents(cur_seurat_obj)))
  
  markers <- FindMarkers(object = cur_seurat_obj,
                         ident.1="wt", ident.2="ko",
                         only.pos = FALSE, min.pct = 0.10,
                         test.use = "MAST",
                         logfc.threshold = 0.10, assay='integrated',
                         latent.vars = c("sex", "replicate", "cell_count"))
  
  markers <- rownames_to_column(markers, "genes")
  markers$diff <- markers$pct.1 - markers$pct.2
  markers$celltype <- cur_celltype
  
  combined_df <- rbind(combined_df, markers)
}
```

### Write Results Files

#### All genes

```
## Write to Notebook
list <- split(combined_df,combined_df$celltype)
wb <- createWorkbook()
Map(function(data, nameofsheet){    
  addWorksheet(wb, nameofsheet)
  writeData(wb, nameofsheet, data)
}, list, names(list))

saveWorkbook(wb, file = "katy_samples/de_out/Norris_Dge_FindMarkersMAST_FullStat.xlsx", overwrite = TRUE)

## Write to TSV
write.table(combined_df, "katy_samples/de_out/Norris_Dge_FindMarkersMAST_FullStat.tsv", 
            sep = "\t", quote = F, 
            row.names = FALSE, col.names = TRUE)
```

#### Significant Genes

No matter what you do with the output tables, filtering for your significant genes is important for subsequent steps.

```
## Filter for Significant DE Genes
combined_df_sign <- combined_df %>% filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.3)

## Save to File
### Excel
openxlsx::write.xlsx(combined_df_sign, 
                     file = "katy_samples/de_out/Norris_Dge_FindMarkersMAST_Sign_run2.xlsx",
                     colNames = TRUE,
                     rowNames = FALSE,
                     borders = "columns",
                     sheetName="Stats",
                     overwrite = TRUE)

### TSV
write.table(combined_df_sign, 
            file = "katy_samples/de_out/Norris_Dge_FindMarkersMAST_Sign_run2.txt", 
            sep = "\t", quote = F, 
            row.names = FALSE, col.names = TRUE)

#### Save individual TSVs for each cell type.
for (i in 1:length(celltypes)) {
 cur_celltype <- celltypes[[i]]
 print(cur_celltype)
 
 current_df_sign <- subset(combined_df_sign, celltype == cur_celltype)
 write.table(current_df_sign, 
             file = paste0("katy_samples/de_out/indiv_sign/Norris_Dge_FindMarkersMAST_", cur_celltype, "_Sign.txt"), 
             sep = "\t", quote = F, 
             row.names = FALSE, col.names = TRUE)
}
```

## Data Visualization

### Volcano Plot - All Cells

```
## Set Visualization Path
dviz_path <- "katy_samples/de_out/viz_de"
if(!dir.exists(dviz_path)){dir.create(dviz_path,recursive = T)}

## Make Volcano Plot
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
ggsave(filename = paste0(dviz_path, "/MAST_volcano_plot_enhanced.pdf"), height = 12, width = 12)
```

### Volcano Plots - Per Cell Type

```
idviz_path <- "katy_samples/de_out/viz_de/per_celltype_plots"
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
  ggsave(filename = paste0(idviz_path, "MAST_Volcano/MAST_volcano_plot_enhanced_",cell,".pdf"), height = 12, width = 12)
}
```

### Violin Plots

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
    ggsave(filename = paste0(idviz_path, "/MAST_Violin/sub_Vln_", cell, ".pdf"), width = 12)
    
    for(g in top10$genes[1:3]){
      p <- FeaturePlot(h5_seurat_class, features = g, split.by = 'condition')
      ggsave(stringr::str_glue("{idviz_path}/MAST_Violin/FtPlot_{cell}_{g}.pdf"), width = 12)
    }
    
    #Idents(seurat) <- "HTO_maxID"
    #VlnPlot(seurat, features=top10$genes[1:3])
    #ggsave(filename = paste0(save_dir, "de/viz/hto/Ridge_", cell, "_hto.pdf"), width = 12)
    
  }
}
```

### Dot Plots

```
Idents(h5_seurat_class) <- "Cell"
overall_top <- combined_df_sign %>%
  arrange(-Abs) %>%
  head(20)

for (rep in unique(h5_seurat_class[["replicate"]])){
  tmp <- subset(h5_seurat_class, replicate == rep)
  DotPlot(tmp, features = unique(overall_top$gene), assay = 'SCT', split.by = 'condition') + rotate_x_text(angle = 45) +
    theme(legend.position = "right") + ggtitle(rep)
  ggsave(paste0(idviz_path, "/dotplot_topfeats_", rep, ".pdf"), width = 8)
}
DotPlot(h5_seurat_class, features = unique(overall_top$gene), assay = 'SCT', split.by = 'condition') + rotate_x_text(angle = 45) +
  theme(legend.position = "right") + ggtitle('Overall')
ggsave(paste0(dviz_path, "/dotplot_topfeats.pdf"), width = 8)
```