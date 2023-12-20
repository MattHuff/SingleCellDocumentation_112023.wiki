Welcome to the SingleCellDocumentation_112023 wiki! This wiki will serve as a general guideline for the different programs used for single cell RNASeq analysis.

Steps of the pipeline so far:

1. Quality Control - [[FastQC]]
2. Align and Quantify Count - [[Cell Ranger]]
3. REmove Ambient RNA - [[Cellbender]]/FastCAR
4. Identify Empty Droplets - DropletQC (Optional)
5. Data Clustering - [[Seurat]], [[Remove Doublets]]
6. Find Markers - [[Presto]]
7. Celltype Annotation - [[Garnett, ScType, and DotPlots]]
8. Differential Gene Expression - [[MAST]]
9. Pathway Analysis - [[MSigDBR]]
10. GO Analysis - [[EnrichR]] 