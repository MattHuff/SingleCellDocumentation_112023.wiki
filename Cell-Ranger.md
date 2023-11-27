[Cell Ranger](https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/what-is-cell-ranger) is a tool that allows for alignment of scRNASeq data to a reference genome and counting of aligned scRNASeq reads to genes in your reference. This documentation will go over the installation and implementation of Cell Ranger.

# 1. Loading Singularity

The Palmetto Cluster utilizes Singularity over Docker due to some security risks involved in Docker. BioCM has already created Singularity images that allow you to run packages of interest, so make sure you can run Singularity by installing it through either pip or conda/mamba.

## 1a. Installation (Docker).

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

The main difference between these two commands is the addition of the `-z` option when decompressing the genome files - this option indicates that the input tar file has that additional layer of compression ("z" for zipped). The `-x` option indicates that this program is going to decompress ("x" for extract) the archive file. The `-v` option prints the name of each file in the tar file as it is decompressed ("v" for verbose). The `-f` option is needed to specify a specific file.

# 4. Running Count

Cell Ranger count has four primary options we will use in this example analysis:

* `--id` is used to specify a job ID for your process, which will determine the name of your output directory. This can be anything you want, but I would strongly recommend you give it a name that you will easily remember. For now, I used the name given in the example analysis.
* `--fastqs` points to the name of the directory containing the Fastq files. You only need to provide the path to the directory, Cell Ranger will identify all Fastqs in the directory.
* `--sample` specifies which samples to include in the analysis, specifically by searching for one or more samples with names that match the provided string. This is optional in the current analysis, but you may want to run on a specific handful of samples in a real analysis.
* `--transcriptome` specifies the location of your reference files.

```
cellranger count --id=run_count_1kpbmcs \
   --fastqs=/data/pbmc_1k_v3_fastqs \                
   --sample=pbmc_1k_v3 \
   --transcriptome=/data/refdata-gex-GRCh38-2020-A
```

If you are trying to run this on your personal computer, it will likely fail - this is a memory-intensive job that should be run on the cluster. This process should take some time, but it should not immediately fail. If you have gotten it to produce the `Job failed in stage code` on your computer, that means Cell Ranger was working, but didn't have the memory to complete the job.