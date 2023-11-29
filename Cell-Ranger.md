[Cell Ranger](https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/what-is-cell-ranger) is a tool that allows for alignment of scRNASeq data to a reference genome and counting of aligned scRNASeq reads to genes in your reference. This documentation will go over the installation and implementation of Cell Ranger.

## 1. Loading Singularity

The Palmetto Cluster utilizes Singularity over Docker due to some security risks involved in Docker. BioCM has already created Singularity images that allow you to run packages of interest, so make sure you can run Singularity by installing it through either pip or conda/mamba.

### 1a. Installation (Docker).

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

## 2. Obtaining example files.

### Katy's Data

Katy's data is already available on the server. I have covered their location in my documentation for [[FastQC]].

You will need to download the mouse genome for this analysis, which is publicly available through Cell Ranger. This data takes a long time to download, so you should create an interactive session with sufficient walltime to download it with the following command:

```
qsub -I -l walltime=03:00:00
cd /zfs/musc3/huffmat/scRNAseq/analysis/2_cellranger
wget "https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-mm10-2020-A.tar.gz"
```

Alternatively, I had better success directly downloading the genome files ([located here](https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-mm10-2020-A.tar.gz)) to my computer, then transferring the data to the cluster with the following command:

```
rsync -avzh --remove-source-files -e ssh Downloads/refdata-gex-mm10-2020-A.tar.gz mathewhuff@hpcdtn01.rcd.clemson.edu:/zfs/musc3/huffmat/scRNAseq/analysis/2_cellranger/
```

### Cell Ranger Example Files

Cell Ranger's documentation includes files for you to test in their [count documentation](https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/using/tutorial_ct). If you have access to the `wget` command, you can download your data directly to the cluster:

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

## 3. Pre-process files

### Katy's Data

The genome data is a tarball, or tar, file. This is not a true file for analysis, but is a group of files that have been compressed for space. Furthermore, it is a `tar.gz` file, which has an additional level of compression. Decompress the genome files with the following command in an interactive session:

```
tar -xvzf refdata-gex-GRCh38-2020-A.tar.gz
```

The `-x` option indicates that this program is going to decompress ("x" for extract) the archive file. The `-v` option prints the name of each file in the tar file as it is decompressed ("v" for verbose). The `-z` option takes into account that this file has been gzipped ("z" for zipped). The `-f` option is needed to specify a specific file.

### Cell Ranger Example Files

Every file downloaded from Cell Ranger is in tarball format. The difference between the fastqs tar and the genome tar is that the genome files were gzipped, but the fastq files were not. Decompress these files with the following commands:

```
cd /data
tar -xvf pbmc_1k_v3_fastqs.tar
tar -xvzf refdata-gex-GRCh38-2020-A.tar.gz
```

The main difference between these two commands is the addition of the `-z` option when decompressing the genome files.

## 4. Running Count

Cell Ranger count has four primary options we will use in both example analyses:

* `--id` is used to specify a job ID for your process, which will determine the name of your output directory. This can be anything you want, but I would strongly recommend you give it a name that you will easily remember. For now, I used the name given in the example analysis.
* `--fastqs` points to the name of the directory containing the Fastq files. You only need to provide the path to the directory, Cell Ranger will identify all Fastqs in the directory.
* `--sample` specifies which samples to include in the analysis, specifically by searching for one or more samples with names that match the provided string. This means you will have to run Cell Ranger multiple times for each sample.
* `--transcriptome` specifies the location of your reference files.

### Katy Samples

My general strategy here is to create 4 qsh files, one for each sample. This would change if we had more, I would consider a `for` loop strategy otherwise. The qsh files look like this:

```
#!/bin/bash

#PBS -N 2_cellranger_sample3
#PBS -l select=1:ncpus=16:mem=200gb
#PBS -l walltime=04:00:00
#PBS -j oe

cd $PBS_O_WORKDIR

BASE=$( basename $R1 | sed 's/_S1_L001_R1_001.fastq.gz//g' )
	
singularity exec -B /zfs/musc3:/zfs/musc3 --pwd /zfs/musc3/huffmat/scRNAseq/analysis/2_cellranger /zfs/musc3/singularity_images/biocm-cellranger_latest.sif cellranger count --id=run_norris_p0mice_3 \
	--fastqs=/zfs/musc3/huffmat/scRNAseq/raw_data/ \
	--sample=3-XD205-2 \
	--transcriptome=refdata-gex-mm10-2020-A
```

Make sure you specify additional CPUs and memory, otherwise this job will fail. If it is interrupted due to walltime, reruning the script should get it to start from where it left off, but I would be careful about how much walltime you use if you rerun it for this reason.

### Cell Ranger Example Data

```
cellranger count --id=run_count_1kpbmcs \
   --fastqs=/data/pbmc_1k_v3_fastqs \                
   --sample=pbmc_1k_v3 \
   --transcriptome=/data/refdata-gex-GRCh38-2020-A
```

If you are trying to run this on your personal computer, it will likely fail - this is a memory-intensive job that should be run on the cluster. This process should take some time, but it should not immediately fail. If you have gotten it to produce the `Job failed in stage code` on your computer, that means Cell Ranger was working, but didn't have the memory to complete the job.