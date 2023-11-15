[Cell Ranger](https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/what-is-cell-ranger) is a tool that allows for alignment of scRNASeq data to a reference genome and counting of aligned scRNASeq reads to genes in your reference. This documentation will go over the installation and implementation of Cell Ranger.

# 1. Installation (Docker).

Because I am running a system that does not support native usage of Cell Ranger, I downloaded [Docker Desktop](https://www.docker.com/products/docker-desktop/), which gives me the ability to run the `docker` commands in my command line. Once you have installed docker, run the following command to get access to the docker image:

```
docker pull litd/docker-cellranger
```

To activate this docker image, you should run the following command:

```
docker run -it litd/docker-cellranger 
```

The `-it` flag is important, as it allows you to run an interactive session with the image. Even if you get a message that the image's platform does not match the system platform, you are now able to run Cell Ranger:

```
cellranger count --help
```

For now, we can only confirm that cellranger is properly working - we have no data mounted on the image. Run `exit` to leave this session and return to your command line.

# 2. Obtaining example files.

Cell Ranger's documentation includes files for you to test in their [count documentation](https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/using/tutorial_ct). If you have access to the `wget` command, you can download your data directly to your computer:

```
wget https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_fastqs.tar
```

Otherwise, copy the full file path in the command above to your browser's URL, which will begin the download process. Once you are done, move the TAR file to a subdirectory:

```
cd Downloads/
mkdir cellranger_examples
mv pbmc_1k_v3_fastqs.tar cellranger_examples/
```

You will also need to download the human genome for this purpose. Fortunately, Cell Ranger offers a pre-built reference transciptome file, so we will use that:

```
wget https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2020-A.tar.gz
mv refdata-gex-GRCh38-2020-A.tar.gz cellranger_examples/
```

Once all files are loaded, and in your "cellranger_examples" directory, rerun the docker command used to enter your interactive session, but add the `-v` option to bind mount a "volume" - in this case, the subdirectory containing the files we want to add - and the destination file, separated by a colon.

```
docker run -it -v ~/Downloads/cellranger_examples:/data litd/docker-cellranger 
```

# 3. Pre-process files

The files we have downloaded are known as tarball, or tar, files. These are not true files for analysis, but are a group of files that have been compressed for space. Furthermore, the genome file is a `tar.gz` file, whic has an additional level of compression. Decompress these files with the following commands:

```
cd /data
tar -xvf pbmc_1k_v3_fastqs.tar
tar -xvzf https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2020-A.tar.gz
```

The main difference between these two commands is the addition of the `-z` option when decompressing the genome files - this option indicates that the input tar file has that additional layer of compression.