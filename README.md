[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22898882.svg)](https://zenodo.org/doi/10.5281/zenodo.22898882)
# MERSEX
## SuperFast Kmer based / reference free sex marker search for wgs datasets
Identifying sex-linked genomic sequences directly from short-read data is a common but computationally demanding step in non-model organism genomics, particularly for taxa lacking a reference genome or chromosome-level assembly. Here we present a k-mer-based pipeline for detecting sex-specific and sex-biased k-mers from whole-genome short-read sequencing of individually sexed samples (i.e., non-pooled data), together with two purpose-built C++ tools that make the approach tractable across hardware ranging from laptops and desktops to large multi-core servers, at cohort sizes from a handful of individuals up to hundreds of samples.

### Prerequisites
Install KMC, IDBA, GNU parallel, pigz, rapidgzip and mawk
### Server requirements
currently parameters are set for a 96 CPU / 256+ GB RAM machine, processing 104 fish genomes (7-14Gbp reads per individual, in total 705 Gbyte fastq.gz ) had a peak mem usage of approximately 128 Gb and a runtime of **1h44min** (here reading and writing on the same HDD; two independent HDDs or a SSD might improve the speed). 
### Comparison to alternative tool
We ran the same dataset as above using the recently published MKMC tool (https://github.com/refresh-bio/MKMC), which uses a similar strategy for building multi-sample Kmer DB's. MKMC took more than **3h** just for building the data matrix on the same server and due to uncompressed output produced extremely large files ( **1.3TB** in two highly redundant files: kmcdb binary and matrix file compared to the **116GB** gzipped MERSEX matrix file).
### INSTALL BY CONDA/MAMBA
```sh
#create conda/mamba profile and install tools
mamba create -n MERSEX -c conda-forge -c bioconda kmc pigz mawk parallel idba rapidgzip

#activate profile
mamba activate MERSEX

#get the repository
git clone https://github.com/HMPNK/MERSEX.git
cd MERSEX
cd src
bash COMPILE.sh #(you may have to install g++ and libraries first)
cd ..

#Copy or link your female data in directory "females" and your male data in directory "males"
#make sure that each individual has its ID separated with "_" in the filename
#and the filename contains only one "_": for example F1_1.fq.gz, F2_1.fq.gz, M1_xyz.fq.gz, M2_abc.fq.gz M2_def.fq.gz
#In this example data of the files "M2_abc.fq.gz" and "M2_def.fq.gz" will be merged while Kmer counting, because both are from sample "M2"
#also only use gzipped fastq (*.fq.gz suffix mandatory!)
#a minimum of 10 males and 10 females is recommended, more always makes sense... 

#run the script
bash MERSEX.sh > mersex.log 2>&1 &

#PS: The core dump of the idba_ud assembler in the log file can be ignored.
#This is expected behavior, given that we do not have paired end reads,
#which the assembler expects in the last step after contigs have already been build.

```
### Latest changes v0.3:
* streamlined pipeline, faster, less disk IO
* C++ tool kmc_merge for fast and memory efficient DB merging (up to hundreds)
* C++ tool fisher_mt for sex bias significance calculations and extraction of most significant kmers
* Assembly of significantly sex biased kmers into contigs

### Published sex markers identified by MERSEX 
Sven Wuertz, Johnny Ogunji, Eva Kreuz, Miracle Ogbu, Sascha Behrens, Matthias Stöck, Heiner Kuhl,
**Identification of a male-specific bmpr1baY candidate sex determining gene enables PCR-based sex identification in African arowana (_Heterotis niloticus_)**,
Aquaculture, 2026, 744830, ISSN 0044-8486, https://doi.org/10.1016/j.aquaculture.2026.744830


