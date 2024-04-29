Welcome to the SingleCellDocumentation_112023 wiki! This wiki will serve as a general guideline for the different programs used for single cell RNASeq analysis.

Steps of the pipeline so far:

1. Quality Control - [[FastQC]]
2. Align and Quantify Count - [[Cell Ranger]]
3. Get Nuclear Fraction (post 04/29/24) - [[DropletQC]]
4. Remove Ambient RNA - [[Cellbender]]/FastCAR
5. Identify Empty Droplets - DropletQC (Optional)
6. Data Clustering - [[Seurat]], [[Remove Doublets]]
7. Find Markers - [[Presto]]
8. Celltype Annotation - [[Garnett, ScType, and DotPlots]]
9. Differential Gene Expression - [[MAST]]
10. Pathway Analysis - [[MSigDBR]]
11. GO Analysis - [[EnrichR]] 