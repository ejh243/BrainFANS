# PIPPA
Pipeline for Integrative Peak calling in Population-scale ATAC-seq (**PIPPA**) provides end-to-end quality control and processing of ATAC-seq datasets and curated of reproducible peak sets. The pipeline has been developed to work from raw FASTQ files all the way to curated peak sets that can be used for downstream analyses.

For more information about PIPPA and how to use it for your data, please visit the [wiki](https://marinafloresp.github.io/PIPPA-documentation/).
## Pipeline's structure

This scripts necessary for running this pipeline should be found in 3 different subfolders:
- jobSubmission: includes main scripts of pipeline, one for each step. These are the scripts meant to be directly run by the user.
- subScripts: includes subscripts used from the main scripts of the pipeline. These performs some of the substeps that can be specified from the main scripts.
- Rscripts: includes the R and Rmarkdown scripts used from the main scripts of the pipeline.

## Configuration files

In order to use the ATAC-seq pipeline, two main configuration files need to be set up. For examples of these config files, go to ATACSeq/config
- config.txt: This is the main configuration file that will source the pipeline.
  - This file should be found in the main directory of the project/dataset to be analysed.
  - The main variables to be changed in this configuration file are:
    - `PROJECT`: name of the project's folder.
    - `MAIN_DIR`: full path to the project's folder.
    - `REFERENCES_DIR`: full path to directory with all references used throughout the pipeline.
    - Specify the modules versions to be loaded and the full paths to the softwares used in the pipeline (e.g. picard).
  - An alphabetically ordered array of cell types to which samples belong to: `CELLTYPES`. 
  - Cutoff values for peak calling should be specified by the user. If not specified, default will be used (0.05). 
    - `macs_sample_thres` : Sample-level peak calling q-value cutoff
    - `macs_group_thres` : Cell fraction-level peak calling q-value cutoff
    - `macs_chr_thres` : Peak calling on sex chromosomes q-value cutoff
- config.r: This is the configuration file for running R scripts.
  - The `mainDir` variable should be changed to be the full path to the project's directory. This should match `MAIN_DIR` variable in the config.txt file.
  - Other parameters or threshold should be changed as required.
  - An alphabetically ordered list of cell types to which samples belong to needs to be specified as *cellTypes*.
- Additional source files of R packages that are installed manually will also be located in this folder.
- A temporary directory can be either specified in the system's _.bashrc_ file or in the *config.txt* as an additional variable `TMPDIR`. Please make sure you have full permissions for the directory specified.
- For each main bash script, make sure the SBATCH details are filled in/removed if not apply.

## Requisites:

- The full path to the project folder must be specified as the first argument on the command line for all scripts.
- Requires config files (file paths should be specified in config.txt):
  - config.txt: with variables for bash scripts.
  - config.r with parameters for R scripts
  - condaEnv.yml : file with packages and their version to be installed by conda as an environment.
- Requires a samples.txt file in the META_DIR (0_metadata) folder with the names of the samples that will be used to run the pipeline. 
- Requires a sampleSheet.csv file in the META_DIR (0_metadata) folder with information about the samples. Name given/path should be specified as `sampleSheet` in the config.r file. More information below.
- Samples need to be in the RAWDATADIR folder in the project folder (1_raw)
- An alphabetically ordered array of cell types to which samples belong to needs to be specified in the *config.txt* file as `CELLTYPES` in order to perform peak calling by cell group (STEP 8). This also required in the *config.r* file. 
- A Reference folder is needed with the following resources:
  - Reference genome in .fa format (hg38): [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/)
  - Index for Bowtie2 alignment: [Bowtie index](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml#the-bowtie2-build-indexer)
  - ENCODE blacklist regions: [hg38](https://github.com/Boyle-Lab/Blacklist/blob/master/lists/hg38-blacklist.v2.bed.gz)
  - Pseudoautosomal regions (PAR) (hg38) [UCSC](https://hgdownload.soe.ucsc.edu/gbdb/hg38/html/description.html)
  - X chromosome gene list (FIRRE and XIST) : chrX	73820656	73852723	XIST	10	- , chrX  131688779	131830604	FIRRE	10	-
  - RefSeq file: [NCBI Reference Sequence Database](https://www.ncbi.nlm.nih.gov/refseq/)

## Software 

Several software are needed to run the pipeline. Some of these can be used from a conda. The set up script (0_setUpPipeline.sh) will create a conda environment where some of these packages will be installed by conda. As explained in *Requisites*, the condaEnv.yml file can be used to set up the conda environment. This can be done using either Anaconda or Miniconda, which local source directory needs to be specified in the *config.txt* file (`CONDA`). In order to download and install refer to: [Anaconda](https://docs.anaconda.com/anaconda/install/) or [Miniconda](https://docs.anaconda.com/miniconda/miniconda-install/)

Important software that will be installed in this environment are: MACS3 (3.0.2), SAMstats, SAMtools, BEDTools, Bowtie2, MultiQC, R, VerifyBamID, Python3, Pandoc, GATK, Picard. If you already have a conda environment, please specify its name or path in the *config.txt* file. 
  - Python version in this conda environment should be >= 3.12, as this is required by MACS3. For further details about MACS3 requirements: [MACS3 documentation](https://macs3-project.github.io/MACS/docs/INSTALL.html)
  - R version should be >= 4.3. Most packages are installed through the conda environment. A couple of packages would be installed when running the *0_setUpPipeline.sh* script. Some packages are no longer supported in the regular CRAN repository and need to be installed from source. To do this, download the source file of the package [ptest R package](https://cran.r-project.org/src/contrib/Archive/ptest/), keep this in the *config* folder and this will be installed from source when running the *0_setUpPipeline.sh* script.

## Sample sheet 

A sample sheet with the metadata about samples is essential to run the ATAC-seq pipeline. This should be located in the META_DIR (0_metadata) folder. The name of this file should be specified in the config files as `SAMPLE_SHEET` and `sampleSheet` in the *config.txt* and *config.r* files, respectively.
Samples must be in the same order as in the samples.txt file. An example of information about a sample is shown below. 

| sequencingBatch | sampleID | sampleCode | cohort | fraction | individualID | age | gender | clinical | vcfID |
| --------------- | -------- | ---------- |------- | -------- | ------------ | --- | ------ | -------- | ----- |
| X	| X_A61_NEUN_S1	| A61_NEUN | Y	| NEUN | 859 | 85	| F |	5	| XXXX_YYYYY_A61 |

- `sequencingBatch`: sequencing batch number
- `sampleID`: name of sample in samples.txt and name of fastq file corresponding to the sample. This is usually formed by the sequencingBatchNumber_sampleID_fraction_SNumber.
- `sampleCode`: ID of sample.
- `cohort`: brain bank or cohort.
- `fraction`: cell type
- `individualID`: ID of the individual to which the sample belongs to. All samples that belong to the same individual must have the same ID.
- `age`
- `gender`: F or M.
- `clinical`: clinical group of samples (optional)
- `vcfID`: ID of imputed array data to perform genotype comparison and confirm sample's identity (optional)

## NOTES

This pipeline has been originally designed to be executed with cell type sorted ATAC-seq datasets. However, with the right modifications, it can also be used on bulk tissue ATAC-seq datasets. Instead of a list of cell types in the `CELLTYPES` variable, use "BULK" for example. This has not been tested yet.


# Citation

If you use PIPPA, please cite: **Best Practices for Pre-Processing Large-Scale ATAC-Seq Data: Why Epidemiological Studies Demand Greater Stringency
Philippa M. Wells, Marina Flores-Payan, Barry Chioza, Joe Burrage, Ann C. Babtie, Sarah J. Marzi, Leonard C. Schalkwyk, YouthGEMS Consortium, Emma Dempster, Jonathan Mill, Eilis Hannon
bioRxiv 2026.10.22.760939; doi: https://doi.org/10.64898/2026.10.22.760939**
