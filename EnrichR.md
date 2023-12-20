Gene Ontology (GO) enrichment is similar to our Pathway Analysis, as described in [[MSigDBR]]. Like this analysis, we provide a list of significant genes to identify pathways impacted by differential expression of our genes of interest.

There are three GO categories: Biological Processes (BP), Cellular Component (CC), and Molecular Function (MF). As a result, you will get three of each output for each cell type.

## Load Packages, Set Working Directory, and Obtain DE Genes

```
# Load Dependencies
library(topGO)
library(tidyr)
library(biomaRt)
library(ggplot2)
library(Rgraphviz)
library(enrichR)

# Set Working Directory
setwd("~/Downloads/seurat_112930/")

# Set EnrichR Site
setEnrichrSite("Enrichr")

# Set GO Databases
dbs <- c("GO_Biological_Process_2018", "GO_Cellular_Component_2018", "GO_Molecular_Function_2018")

# Load DE Genes
combined_df_sign <- read.table(file = "katy_samples/de_out/Norris_Dge_FindMarkersMAST_Sign.txt", 
                               sep = "\t", header = TRUE)
```

## Run EnrichR

```
for (f in 1:length(cellTypes)) {
  cur_celltype <- cellTypes[[f]]
  cur_df <- subset(combined_df_sign, celltype == cur_celltype)
  cur_genes <- cur_df$genes
  cur_enriched <- enrichr(cur_genes, dbs)
  
  for (i in 1:length(dbs)) {
    cur_GO <- dbs[[i]]
    cur_GO <- gsub("GO_|_2018", "", cur_GO)
    
    enrichPlot <- plotEnrich(cur_enriched[[i]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value")
    ggsave(paste0("katy_samples/de_out/GO_enrichment/", cur_celltype, "/EnrichPlot_", cur_celltype, "_", cur_GO, ".pdf"), height = 12, width = 12)
  }
}
```