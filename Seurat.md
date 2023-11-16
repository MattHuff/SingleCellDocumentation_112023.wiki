[Seurat](https://satijalab.org/seurat/) is a multi-functional R toolkit for use in single cell genomics.

# 1. Install Seurat

First, make sure you have [R](https://cran.rstudio.com/) installed on your machine. You may also install [RStudio](https://posit.co/download/rstudio-desktop/), an integrated development environment (IDE) that gives you extra options to improve visualization of results and ease of use. 

Once both are installed, launch RStudio. In the command line, run the following command:

```
install.packages('Seurat')
```

This will install Seurat and all required dependencies. However, you cannot use installed packages in R without loading them first. The next step will load Seurat and other packages that will be used in this pipeline:

```
library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
```

# 3. Getting input data

Seurat's [official vignette](https://satijalab.org/seurat/articles/pbmc3k_tutorial) includes a link for the filtered gene matrices for the same 10x data we trained in [[Cell Ranger]] and [[Cellbender]]. The main difference between our analysis and this analysis is that, rather than use the filtered output of Cell Ranger, we will use the filtered output of Cellbender. The vignette does not use an H5 matrix file, but a directory containing multiple other files. This will affect how this program is run.

# 4. Run Seurat

## Seurat Vignette - Input is a directory

If you are following the vignette, including their example files, then you don't have to change much of their provided scripts. My main recommendation here is to take note of the commands that produce images. Take note of this command:

```
saveRDS(pbmc, file = "../output/pbmc_tutorial.rds")
```

If you run it in your default directory in RStudio, it will fail. This is because this command is searching for a sub-directory in the directory "above" your current directory named `output` to save the RDS file. I would alter the `file` option so that it writes the output in your current directory:

```
saveRDS(pbmc, file = "./pbmc_tutorial.rds")
```

## Cellbender output - Input is an h5 matrix file

If you are not following the vignette, but working with the output of Cellbender, then you want to replace the `Read10X` command in the vignette with the following:

```
Read10X_h5(filename = "./SC3pv3_GEX_Human_PBMC_cellbender_feature_bc_matrix.h5")
```

## Setting Work Directories

On this note, it is also a good idea to have a known location for your analysis. This will allow you to know where your output files are located, rather than going off of guesswork. First, confirm your current working directory with this command in RStudio:

```
getwd()
```

This will print your current working directory. You should create a new sub-directory within this working directory outside of RStudio, either in command line with `mkdir` or by creating a new folder in your OS's file browser. Once you have a sub-directory, you can run the following command in RStudio to enter the new directory:

```
setwd("seurat_pbmc_111623/")
```

If you ever have to return to the default directory of RStudio, run `setwd("~/"). This command also works if you have multiple layers of sub-directories, as follows:

```
setwd("pbmc_project/analysis_111623/4_seurat"
```