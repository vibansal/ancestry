## iAdmix: USING POPULATION ALLELE FREQUENCIES FOR COMPUTING INDIVIDUAL ADMIXTURE ESTIMATES: 

Inference of ancestry is an important aspect of disease association studies as well as for understanding population history. We have developed a fast and accurate method for estimating the admixture proportions for an individual's ancestry using genotype or sequence data and population allele frequencies from a set of parental/reference populations. The method can work with genotype data or sequence data (aligned sequence reads in a BAM file) derived from low-coverage whole-genome sequencing, exome-sequencing or even targeted sequencing experiments. The method uses the L-BFGS-B code  (a limited memory BFGS algorithm with bound constraints) for optimizing the likelihood function and is extremely fast. 

The method is described in the paper: "Fast individual ancestry inference from DNA sequence data leveraging allele frequencies from multiple populations". Vikas Bansal and Ondrej Libiger. published in BMC Bioinformatics 2015. 

https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-014-0418-7

## INPUT: 

1. sorted BAM file for sequence data or simple genotype file (rsid genotype pairs)
2. population allele frequencies for common SNPs (generated using HapMap3 genotypes or other genotype datasets) 

## OUTPUT:  

admixture coefficients for each reference population 

## INSTALLATION

The program is implemented in Python and C. To compile the code and run the program, Python 3, a gcc compiler and [htslib](https://github.com/samtools/htslib) (used for reading bam and cram files) are required. The older version of samtools (0.1.18) included in the parsebam directory is no longer used.

## HOW TO RUN THE PROGRAM:

To compile the code: run 'make all' in the directory with the source code. This should create the executables 'ANCESTRY' and 'calculateGLL' (in the sub-directory parsebam). 

'calculateGLL' uses [htslib](https://github.com/samtools/htslib) to read BAM and CRAM files. By default it is linked to the system htslib (e.g. 'apt install libhts-dev'). To link against a compiled htslib source directory instead, run 'make all HTSLIB=/path/to/htslib'. CRAM version 3.1 files (the default output of samtools 1.22 or later) require htslib 1.16 or later.

For CRAM files, the reference fasta file (indexed using 'samtools faidx') is required and should be provided with the --ref option to runancestry.py (--cramref option of calculateGLL).

To process multiple bam/cram files in one run, provide a file with the list of bam/cram file paths (one per line) using the --bamlist option and an output folder using the --outdir option:

python runancestry.py --freq hapmap3.8populations.hg19.freqs --bamlist bamfiles.txt --outdir output_folder --path /path/to/executables

The output files for each bam/cram file are written to the output folder and are named using the basename of the file without the .bam/.cram extension (sample1.bam -> output_folder/sample1.GLL, output_folder/sample1.ancestry.input and output_folder/sample1.ancestry.out).

To process multiple bam/cram files in parallel, use the --cores option (e.g. --cores 4 to process four files at a time). In this case, the messages for each bam/cram file are written to a log file in the output folder (output_folder/sample1.log).

python runancestry.py gives all options for the program 


1.  analyzing bam file for ancestry: python runancestry.py -f populations.frequencies.txt --bam sample.sorted.bam -o sample.output --path path_directory_with_executable 

2. Example for genotype file: python runancestry.py --freq populations.frequencies.txt --geno sample.genotypes --out sample.ancestry 

3. Example for plink genotype file: python runancestry.py --freq populations.frequencies.txt --plink sample.genotypes --out sample.ancestry

For plink, the program will assume that the files sample.genotypes.ped and sample.genotypes.map exist



## NOTES

1. the allele frequency file should be sorted by chromosome and position

2. For running iAdmix, the path to the directory where the 'ANCESTRY' executable is located needs to be provided using the --path option to runancestry.py. This should be the directory where you downloaded the source code and compiled it. 

3. To run on bam files, you will need to calculate genotype likelihoods using the reads that overlap the variant sites. iAdmix provides a program called 'calculateGLL' for doing this. The  binary file (compiled on ubuntu x86\_64 platform) is available in the github repository. The source code has recently been added to the github repository and can be compiled with the 'make all' command. 
 
4. It is not recommended to run the program directly from a VCF since VCFs typically don't have information about reference genotypes (0/0) and this may bias the ancestry inference. 

5. Make sure that the chromosome names ('chr1' vs '1') and the reference genome version (hg18 vs hg19) in the BAM file match the allele frequency file. If your chromosome names have the 'chr' prefix, use the command line option "--addchr=True" for the runancestry.py script 

6. The '-c' and '-m' options are experimental and only for genotype data with multiple individuals 
