[Cellbinder](https://cellbender.readthedocs.io/en/latest/index.html) is used in our pipeline to remove ambient RNA from the raw output of [[Cell Ranger]]. In doing so, it can also remove empty droplets - those without coverage from any Fastq dataset, which allows it to supersede DropletQC.

# 1. Install Cellbinder

The documentation listed at the top of this page includes multiple options for installing Cellbinder. Their recommendation is to create a [conda](https://docs.conda.io/en/latest/) environment and install with `pip install cellbinder` within the environment, which would look something like this:

```
(base) $ conda create -n cellbender python=3.7
(base) $ conda activate cellbender
(cellbender) $ pip install cellbender
```

Alternatively, a Docker image is available, and can be installed outside of the cluster.

```
docker pull us.gcr.io/broad-dsde-methods/cellbender:latest
```

# 2. Get output files

You need the raw matrix count file in h5 format from Cell Ranger. Make sure it is the **raw counts** - the "filtered" counts have empty droplets removed, but it's preferred to include all tables for proper removal of ambient RNA.

Using the example data set described in my Cell Ranger page, the file you want is `SC3pv3_GEX_Human_PBMC_raw_feature_bc_matrix.h5`.

# 3. Run Cellbender

```
cellbender remove-background --input data/SC3pv3_GEX_Human_PBMC_raw_feature_bc_matrix.h5 --output SC3pv3_GEX_Human_PBMC_cellbender_feature_bc_matrix.h5
```

The official documentation includes an option called `--cuda`, which may give you issues if you try to run it. This option works with GPU machines; if you are not working with one, you do not need to include it.