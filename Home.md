Welcome to the SingleCellDocumentation_112023 wiki! This wiki will serve as a general guideline for the different programs used for single cell RNASeq analysis.

Steps of the pipeline so far:

1. Quality Control - FastQC
2. Align and Quantify Count - [[Cell Ranger]]
3. REmove Ambient RNA - [[Cellbender]]/FastCAR
4. Identify Empty Droplets - DropletQC (Optional)
5. Data Clustering - [[Seurat]]
6. Find Markers - Presto/Findmarker
7. Celltype Annotation - Garnett, ScType, ScPred
8. Visualize Markers - Nebulosa, ScGate
9. Differential Gene Expression - Libra
10. Pathway Analysis - CellChat
11. GO Analysis - ClusterProfiler