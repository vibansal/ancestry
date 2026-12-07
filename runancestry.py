#! /usr/bin/env python3
# author Vikas Bansal vibansal@ucsd.edu

## TODO 
## 1. print # of sites and average read-depth per site in calculateGLL code 
## 3. option to flip alleles for - strand SNPs
## 4. option to delete intermediate ancestry files created 
## 5. option to match SNPs using rsid or chr:position 
## 6. option to read VCF file with one or more individuals
## 7. option to read a file with list of BAM files for sequencing experiment 
## 8. option to specify --delta threshold for parsimonious ancestry estimation
## 9. along with admixture estimates: also print delta for each value...
## 10. read plink .bed files binary format for genotypes
## 11. option to do ancestry for only specific samples in ped file

import sys, os, glob, math, time
from math import log
from optparse import OptionParser
from subprocess import call 
from concurrent.futures import ThreadPoolExecutor, as_completed
POOLSIZE= 2;
INCLUDE_STRAND_AMBIG = 0;
CORES =1;
WINDOW =0;
PARSIMONY =1;
HWE_CHECK = 0;
OUTPUT_GLL_ONLY = 0;
ADD_chr_names = False;
CRAM_REF = ""; ## reference fasta for decoding CRAM files, passed to calculateGLL
SORT_SNPS = 1; ## sort the 'forGLL' file before running calculateGLL code, added 07/07/2017

##################################################################################################################################

def output_GLL_inputfile(afmatrixfile,outfile):
	File1 = open(outfile,'w');
	snp_list = []; 
	File = open(afmatrixfile);
	for line in File: 
		if line[0] != '#':
			snp = line.strip().split(); 
			if not ADD_chr_names : print('SNP',snp[0].strip('chr'),snp[1],snp[3],snp[4],snp[3] + '/' + snp[4],100, file=File1); 
			elif 'chr' in snp[0]: print('SNP',snp[0],snp[1],snp[3],snp[4],snp[3] + '/' + snp[4],100, file=File1); 
	File.close();
	File1.close();
	if SORT_SNPS ==1: 
		call('sort -k 2,2 -k 3,3g ' + outfile + ' > ' + outfile + '.sorted',shell=True); 
		call('mv ' + outfile + '.sorted ' + outfile,shell=True); 

def make_ancestry_inputfile_simple(afmatrixfile,GLLfile,outfile):
	File1 = open(outfile,'w');
	File = open(GLLfile);  GLLs = {};
	for line in File: snp= line.strip().split(); GLLs[(snp[POOLSIZE+1].strip('chr'),int(snp[POOLSIZE+2]))] = ' '.join(snp[0:POOLSIZE+1]);
	File.close();

	File = open(afmatrixfile);
	for line in File: 
		snp = line.strip().split(); 
		if line[0] == '#': 
			print('#GLL', end=' ', file=File1)
			for i in range(5,len(snp)): print(snp[i], end=' ', file=File1)
			print(file=File1)
		else:
			try: 
				ll =  GLLs[(snp[0].strip('chr'),int(snp[1]))]; 
				print(ll, end=' ', file=File1)
				for i in range(5,len(snp)): print(snp[i], end=' ', file=File1)
				print(file=File1)
			except KeyError: pass; 
	File.close();
	File1.close();

## function that processes bam/cram file for ancestry calculation
## GLLinputfile: list of variants for calculateGLL, if it is None the file is created from the allele frequency file (outfile.forGLL)
## logfile: if it is not None, messages and stderr output of calculateGLL and ANCESTRY are written to this file instead of the terminal (used when multiple bam files are processed in parallel)
## returns 0 if successful, non-zero value if calculateGLL or ANCESTRY failed
def ancestry_pipeline_bam(matrixfile,bamfile,outfile,executable_dir_path,GLLinputfile=None,logfile=None):

	log = sys.stderr; redirect = ""; timecmd = "time ";
	if logfile != None: 
		open(logfile,'w').close(); ## empty the log file, then open in append mode since calculateGLL and ANCESTRY also append to it
		log = open(logfile,'a'); redirect = " 2>> " + logfile; timecmd = "";

	if GLLinputfile == None: 
		print("making input file for getting genotype likelihoods", file=log); 
		GLLinputfile = outfile + '.forGLL';
		output_GLL_inputfile(matrixfile,GLLinputfile);

	print("calculating genotype likelihoods for bam file",bamfile,"poolsize is: ",POOLSIZE, file=log) 
	log.flush();
	cramref = "";
	if CRAM_REF != "": cramref = " --cramref " + CRAM_REF;
	allsites = "";
	if OUTPUT_GLL_ONLY ==1: allsites = " --allsites 1";
	retcode = call([ executable_dir_path + "/calculateGLL" + allsites + " -p " + str(POOLSIZE) + " --bam " + bamfile + cramref + " --variants " + GLLinputfile + " --mmq 30 > " + outfile + ".GLL" + redirect ],shell=True)
	if retcode != 0: print("calculateGLL failed for",bamfile,"exit code",retcode, file=log); 
	elif OUTPUT_GLL_ONLY ==0:
		print("making input file for ancestry calculations", file=log); 
		make_ancestry_inputfile_simple(matrixfile,outfile + ".GLL",outfile + ".ancestry.input");
		print("ancestry admixture calculations for",bamfile,"poolsize is ",POOLSIZE, file=log);
		log.flush();
		retcode = call([timecmd + executable_dir_path + "/ANCESTRY -p " + str(POOLSIZE) + " --pr 1 -i " + outfile + ".ancestry.input > " + outfile + '.ancestry.out' + redirect],shell=True);
		if retcode != 0: print("ANCESTRY failed for",bamfile,"exit code",retcode, file=log); 
	if logfile != None: log.close();
	return retcode;


## the reference fasta file (--ref) is required for cram files, returns 0 if the requirement is satisfied for the list of bam/cram files 
def check_cram_reference(bamfiles):
	cramfiles = [bamfile for bamfile in bamfiles if bamfile.lower().endswith('.cram')];
	if len(cramfiles) ==0: return 0;
	if CRAM_REF == "": 
		print("ERROR: the reference fasta file is required for cram files, please provide it using the --ref option (cram file:",cramfiles[0] + ")", file=sys.stderr); return 1;
	if not os.path.isfile(CRAM_REF): 
		print("ERROR: reference fasta file",CRAM_REF,"specified using the --ref option not found", file=sys.stderr); return 1;
	return 0;

## sample name for a bam/cram file = basename of the file without the .bam/.cram extension
def bamfile_samplename(bamfile):
	name = os.path.basename(bamfile);
	for extension in ['.bam','.cram']:
		if name.lower().endswith(extension): return name[0:len(name)-len(extension)];
	return name;

## function that processes a file with a list of bam/cram files (one path per line, empty lines and lines starting with '#' are ignored)
## output files for each bam/cram file are written to the folder 'outdir' and are named using the basename of the bam/cram file
## if cores > 1, up to 'cores' bam/cram files are processed in parallel and the messages for each file are written to outdir/basename.log 
## returns the number of bam/cram files for which the analysis failed
def ancestry_pipeline_bamlist(matrixfile,bamlistfile,outdir,executable_dir_path,cores=1):

	try: File = open(bamlistfile);
	except IOError: print("file with list of bam files",bamlistfile,"not found", file=sys.stderr); return 1;
	bamfiles = [];
	for line in File:
		bamfile = line.strip();
		if bamfile == '' or bamfile[0] == '#': continue;
		bamfiles.append(bamfile);
	File.close();
	if len(bamfiles) ==0: print("no bam/cram files listed in",bamlistfile, file=sys.stderr); return 1;
	if check_cram_reference(bamfiles) != 0: return 1;

	## output files are named using the basename, two bam files with the same basename would overwrite each other's output
	samplenames = {};
	for bamfile in bamfiles:
		name = bamfile_samplename(bamfile);
		if name in samplenames: 
			print("bam/cram files",samplenames[name],"and",bamfile,"have the same basename",name,", output files would be overwritten", file=sys.stderr); return 1;
		samplenames[name] = bamfile;

	if not os.path.isdir(outdir): os.makedirs(outdir);

	## the list of variants for calculateGLL is the same for all bam files, create it once 
	GLLinputfile = os.path.join(outdir,os.path.basename(matrixfile) + '.forGLL');
	print("making input file for getting genotype likelihoods", file=sys.stderr); 
	output_GLL_inputfile(matrixfile,GLLinputfile);

	if cores > len(bamfiles): cores = len(bamfiles);
	failed = []; 

	if cores <= 1: ## one file at a time, messages are printed to the terminal
		processed = 0;
		for bamfile in bamfiles:
			processed +=1;
			print("\n#### processing file",processed,"of",len(bamfiles),":",bamfile, file=sys.stderr);
			if not os.path.isfile(bamfile): 
				print("bam/cram file",bamfile,"not found, skipping", file=sys.stderr); failed.append(bamfile); continue;
			outfile = os.path.join(outdir,bamfile_samplename(bamfile));
			if ancestry_pipeline_bam(matrixfile,bamfile,outfile,executable_dir_path,GLLinputfile) != 0: failed.append(bamfile);

	else: 
		## threads are sufficient since most of the work is done by the calculateGLL and ANCESTRY processes started by each thread
		def process_bamfile(bamfile):
			if not os.path.isfile(bamfile): return -1;
			outfile = os.path.join(outdir,bamfile_samplename(bamfile));
			return ancestry_pipeline_bam(matrixfile,bamfile,outfile,executable_dir_path,GLLinputfile,outfile + '.log');

		print("processing",len(bamfiles),"bam/cram files using",cores,"cores, messages for each file are written to",os.path.join(outdir,"<basename>.log"), file=sys.stderr);
		finished = 0;
		pool = ThreadPoolExecutor(max_workers=cores);
		jobs = {}; 
		for bamfile in bamfiles: jobs[pool.submit(process_bamfile,bamfile)] = bamfile;
		for job in as_completed(jobs):
			bamfile = jobs[job]; finished +=1;
			try: retcode = job.result();
			except Exception as error: retcode = 1; print("error while processing",bamfile,":",error, file=sys.stderr);
			if retcode == 0: print("finished file",finished,"of",len(bamfiles),":",bamfile, file=sys.stderr);
			elif retcode == -1: print("finished file",finished,"of",len(bamfiles),":",bamfile,"FAILED, file not found", file=sys.stderr);
			else: print("finished file",finished,"of",len(bamfiles),":",bamfile,"FAILED, see",os.path.join(outdir,bamfile_samplename(bamfile) + '.log'), file=sys.stderr);
			if retcode != 0: failed.append(bamfile);
		pool.shutdown();
		failed = [bamfile for bamfile in bamfiles if bamfile in failed]; ## same order as in the list

	print("\nprocessed",len(bamfiles),"bam/cram files, successful:",len(bamfiles)-len(failed),"failed:",len(failed),"output files are in",outdir, file=sys.stderr);
	for bamfile in failed: print("FAILED:",bamfile, file=sys.stderr);
	return len(failed);



##################################################################################################################################

## add support for plink ped files for multiple samples or processing a file with list of bamfile names
## function that reads in PLINK ped and map files and determines ancestry for each individual in ped file
def make_ancestry_inputfile_plink(pedfile,mapfile,afmatrixfile,outfile,executable_dir_path,modulo_CORE): 

	RC = {}; RC['A'] = 'T'; RC['T'] = 'A'; RC['C'] = 'G'; RC['G'] = 'C'; 
	gll_low = -4; gll_high = 0; gll_equal = -0.477121;

	## read the allele frequency matrix file into a hashtable once for all samples 
	print("reading allele frequency file",afmatrixfile, file=sys.stderr);
	File = open(afmatrixfile);lines =0; AFtable = {}; headerline = [];
	for line in File: 
		snp = line.strip().split(); 
		if line[0] == '#' or lines ==0: headerline = snp; 
		elif INCLUDE_STRAND_AMBIG ==1: AFtable[snp[2]] = snp; 
		elif snp[3] == 'A' and snp[4] == 'T': continue; 
		elif snp[3] == 'T' and snp[4] == 'A': continue; 
		elif snp[3] == 'C' and snp[4] == 'G': continue; 
		elif snp[3] == 'G' and snp[4] == 'C': continue; 
		else: AFtable[snp[2]] = snp; 
		lines +=1; 
	File.close()

	## read the map file once so that we have SNP rsid for each SNP
	print("reading mapfile",mapfile, file=sys.stderr);
	try: File = open(mapfile,'r'); 
	except IOError: print("map file",mapfile,"not found", file=sys.stderr); return -1;
	SNPlist = [];
	for line in File:  
		snp = line.strip().split();  
		if snp[0][0] == '#': continue; ## BUG if first line has '# chrom', make sure the lines match up to ped file... 10/04/2014 
		SNPlist.append([snp[1],snp[0],snp[2]]);  
	File.close();
	####### 


	#### read the ped file line by line and calculate ancestry for each individual 
	File = open(pedfile,'r'); samples = 0;
	for line in File:
		if CORES > 1 and samples%CORES != modulo_CORE: samples +=1; continue; 
		GLLs = {};
		genotypes = line.strip().split(); 
		sampleid = genotypes[1]; outfilename = outfile+'.'+sampleid + '.input'; 
		File1 = open(outfilename,'w');

		# Family ID      Individual ID   FatherID MotherID Sex  phenotype #SIM_1 SIM_1 0 0 1 -9 C C C C A 

		print('#GLL', end=' ', file=File1)
		for i in range(5,len(headerline)): print(headerline[i], end=' ', file=File1)
		print(file=File1)

		overlapping_markers =0; missing_markers = 0;
		for i in range(6,len(genotypes),2):
			s = (i-6)//2; 
			try: 
				snp = AFtable[SNPlist[s][0]]; flag = 0;
				if genotypes[i] == snp[3] and genotypes[i+1] == snp[3]: print(gll_high,gll_low,gll_low, end=' ', file=File1)
				elif genotypes[i] == snp[4] and genotypes[i+1] == snp[4]: print(gll_low,gll_low,gll_high, end=' ', file=File1)
				elif genotypes[i] == snp[3] and genotypes[i+1] == snp[4]: print(gll_low,gll_high,gll_low, end=' ', file=File1)
				elif genotypes[i+1] == snp[3] and genotypes[i] == snp[4]: print(gll_low,gll_high,gll_low, end=' ', file=File1)
				elif genotypes[i+1] == RC[snp[3]] and genotypes[i] == RC[snp[4]]: print(gll_low,gll_high,gll_low, end=' ', file=File1)
				elif genotypes[i] == RC[snp[3]] and genotypes[i+1] == RC[snp[4]]: print(gll_low,gll_high,gll_low, end=' ', file=File1)
				elif genotypes[i] == RC[snp[4]] and genotypes[i+1] == RC[snp[4]]: print(gll_low,gll_low,gll_high, end=' ', file=File1)
				elif genotypes[i] == RC[snp[3]] and genotypes[i+1] == RC[snp[3]]: print(gll_high,gll_low,gll_low, end=' ', file=File1)
				else: 
					flag = 1; missing_markers +=1;
					#print i,'missing',snp,SNPlist[s],genotypes[i],genotypes[i+1]
				if flag ==0: 
					for j in range(5,len(snp)): print(snp[j], end=' ', file=File1)
					print(file=File1)
					overlapping_markers +=1;
			except KeyError: 
				#print('variant not found',SNPlist[s][0], file=sys.stderr);
				pass; 
			
		File1.close();
		print("\n\nancestry admixture calculations for individual:",samples+1,sampleid,'using',overlapping_markers,'markers', file=sys.stderr);
		#print("missing",missing_markers,len(genotypes)/2, file=sys.stderr);

		if WINDOW ==0: call(["" + executable_dir_path + "/ANCESTRY -p 2 --pr " + str(PARSIMONY) + " --HWE " + str(HWE_CHECK) + " -i " + outfilename +  " > " + outfilename + ".ancestry"],shell=True);
		else: 
			print("calling BFGS method in windows", file=sys.stderr);
			call(["time " + executable_dir_path + "/ANCESTRY.1 -p 2 --pr " + str(PARSIMONY) + " -i " + outfilename  + " > " + outfilename + ".ancestry"],shell=True);
		#call(["rm -f " + outfilename],shell=True);
		#call(["rm -f " + outfilename +  " " + outfilename + ".ancestry"],shell=True);
		samples +=1;
		#sys.exit();
		"""
		"""
	File.close();

####################################################################################################################################################


## genotype file is rsid AG pairs 	
def make_ancestry_inputfile_rsid(afmatrixfile,GLLfile,outfile):

	RC = {}; RC['A'] = 'T'; RC['T'] = 'A'; RC['C'] = 'G'; RC['G'] = 'C'; 
	#gll_low = -3.602; gll_high = -0.000021715; gll_equal = -0.477121255; ## assuming error rate = 1/20000 or 50 errors per million genotypes
	gll_low = -4; gll_high = -0.000086868; gll_equal = -0.477121;
	#gll_low = -9; gll_high = 0.00000; gll_equal = -0.477121;
	column =1;

	## read genotype file and store genotypes in hashtable 
	File1 = open(outfile,'w');
	GLLs = {};
	File = open(GLLfile);  
	for line in File: 
		snp= line.strip().split(); 
		if snp[column] == 'NN' or snp[column] == 'N/N' or snp[column] == 'NoCall' or snp[column] == '--': continue;
		if snp[column][1] == '/': genotype = snp[column][0] + snp[column][2]; 
		else: genotype = snp[column];
		GLLs[snp[0]] = genotype;
		
	File.close();

	lines = 0; valid_snps = 0; 
	File = open(afmatrixfile);
	for line in File: 
		snp = line.strip().split(); 
		if line[0] == '#' or lines ==0: 
			print('#GLL', end=' ', file=File1)
			for i in range(5,len(snp)): print(snp[i], end=' ', file=File1)
			print(file=File1)
		## ignore A/T and C/G snps that are strand ambiguous 
		elif INCLUDE_STRAND_AMBIG ==0 and snp[3] == 'A' and snp[4] == 'T': continue; 
		elif INCLUDE_STRAND_AMBIG ==0 and snp[3] == 'T' and snp[4] == 'A': continue; 
		elif INCLUDE_STRAND_AMBIG ==0 and snp[3] == 'C' and snp[4] == 'G': continue; 
		elif INCLUDE_STRAND_AMBIG ==0 and snp[3] == 'G' and snp[4] == 'C': continue; 
		elif snp[3] in RC and snp[4] in RC: ## the two alleles are [ACTG], ignore indel D/I alleles 
			try: 
				GENOTYPE = GLLs[snp[2]];  flag =0;
				if GENOTYPE[0] == snp[3] and GENOTYPE[1] == snp[3]: print(gll_high,gll_low,gll_low, end=' ', file=File1)
				elif GENOTYPE[0] == snp[4] and GENOTYPE[1] == snp[4]: print(gll_low,gll_low,gll_high, end=' ', file=File1)
				elif GENOTYPE[0] == snp[3] and GENOTYPE[1] == snp[4]: print(gll_low,gll_high,gll_low, end=' ', file=File1)
				elif GENOTYPE[1] == snp[3] and GENOTYPE[0] == snp[4]: print(gll_low,gll_high,gll_low, end=' ', file=File1)
				elif GENOTYPE[1] == RC[snp[3]] and GENOTYPE[0] == RC[snp[4]]: print(gll_low,gll_high,gll_low, end=' ', file=File1)
				elif GENOTYPE[0] == RC[snp[3]] and GENOTYPE[1] == RC[snp[4]]: print(gll_low,gll_high,gll_low, end=' ', file=File1)
				elif GENOTYPE[0] == RC[snp[4]] and GENOTYPE[1] == RC[snp[4]]: print(gll_low,gll_low,gll_high, end=' ', file=File1)
				elif GENOTYPE[0] == RC[snp[3]] and GENOTYPE[1] == RC[snp[3]]: print(gll_high,gll_low,gll_low, end=' ', file=File1)
				else: 
					#print(gll_equal,gll_equal,gll_equal, end=' ', file=File1)
					#print(GENOTYPE,snp, file=sys.stderr);
					flag = 1;
				if flag ==0: 
					for i in range(5,len(snp)): print(snp[i], end=' ', file=File1)
					print(file=File1)
					valid_snps +=1;
					#print(snp[2], file=sys.stderr);
			except KeyError: pass; 
		lines +=1;
	print("ancestry genotype file has",valid_snps,"markers", file=sys.stderr);
	File.close();
	File1.close();

def ancestry_pipeline_genotypes(matrixfile,genotype_file,outfile,executable_dir_path):
	print("making input file for ancestry calculations", file=sys.stderr); 
	make_ancestry_inputfile_rsid(matrixfile,genotype_file,genotype_file + ".ancestry.input");
	print("ancestry admixture calculations",genotype_file, file=sys.stderr)
	if WINDOW ==0: call(["time " + executable_dir_path + "/ANCESTRY --LRT 7.68 -p 2 --pr 1 -i " + genotype_file + ".ancestry.input > " + outfile],shell=True);
	else: 
		print("calling BFGS method in windows", file=sys.stderr);
		call(["time " + executable_dir_path + "/ANCESTRY.1 -p 2 --pr 1 -i " + genotype_file + ".ancestry.input > " + outfile],shell=True);
	#call(["time " + executable_dir_path + "/ANCESTRY -p 2 --pr 1 -i " + genotype_file + ".ancestry.input > " + outfile],shell=True);
	#call(["time ./ANCESTRY --ea 1 -p 2 --pr 1 -i " + bamfile + ".ancestry.input > " + outfile],shell=True);
	#call(["rm -f " + bamfile + ".ancestry.input"],shell=True);


###########################################################################################################################

#print(sys.version); sys.exit()


parser = OptionParser();
#parser.add_option("--type",dest="type",type="string",help="type of input file: bam/geno/genotype/VCF/ped",default="");
parser.add_option("-b","--bam",dest="BAMfile",type="string",help="input bam or cram file name",default="");
parser.add_option("--bamlist",dest="bamlistfile",type="string",help="file with list of bam or cram files (one path per line), output files for each file are written to the folder specified using --outdir",default="");
parser.add_option("--outdir",dest="outdir",type="string",help="output folder for --bamlist, output files are named using the basename of each bam/cram file, default = iADMIX_output",default="iADMIX_output");
parser.add_option("--ref",dest="reffile",type="string",help="reference fasta file (indexed with samtools faidx), required for cram files",default="");
parser.add_option("--geno",dest="genofile",type="string",help="input file name for simple genotype file: rsid AG on each line",default="");
parser.add_option("--vcf","--VCF",dest="vcffile",type="string",help="input file name for VCF file",default="");
parser.add_option("--plink",dest="pedfile",type="string",help="input file name for plink file in ped/map format (provide prefix of ped file name without the .ped)",default="");
parser.add_option("-f","--freq",dest="AFfile",type="string",help="allele frequency file",default="");
parser.add_option("-o","--out",dest="outfile",type="string",help="prefix of output file names",default="iADMIX.out");
parser.add_option("-p","--poolsize",dest="POOLSIZE",type="int",help="pool size for non-diploid samples, default = 2",default=2);
parser.add_option("--pr","--parsimony",dest="pr",type="int",help="parsimonious ancestry estimation 0/1, default = 1",default=1);
parser.add_option("--hwe","--HWE",dest="HWE",type="int",help="HWE deviation estimation 0/1, default = 0",default=0);
parser.add_option("--strand",dest="include_strand_ambiguous",type="int",help="<0/1> include SNPs that are strand ambiguous (A/T, C/G): default = 0 (not included)",default=0);
parser.add_option("--path",dest="path",type="string",help="path to directory with executables ANCESTRY and calculateGLL",default=".");
parser.add_option("-c","--cores",dest="CORES",type="int",help="--bamlist: number of bam/cram files to process in parallel. --plink: number of groups the samples are divided into, each run of the program processes the group specified using --modcore. default = 1",default=1);
parser.add_option("-m","--modcore",dest="MOD_CORE",type="int",help="0/1/2/3..../CORES-1, group of samples to process for --plink input, default = 0",default=0);
parser.add_option("-w","--windows",dest="WINDOW",type="int",help="0/1",default=0);
parser.add_option("-g","--gll",dest="GLL_ONLY",type="int",help="0/1",default=0); # only output genotypes likelihoods, no ancestry calculation...
parser.add_option("--addchr", dest="ADD_chr_names", action="store_true", default = False);



(options,args) = parser.parse_args(); POOLSIZE = options.POOLSIZE;  CORES = options.CORES; HWE_CHECK = options.HWE; OUTPUT_GLL_ONLY = options.GLL_ONLY;
WINDOW = options.WINDOW;
ADD_chr_names = options.ADD_chr_names;
CRAM_REF = options.reffile;
INCLUDE_STRAND_AMBIG = options.include_strand_ambiguous
PARSIMONY = options.pr; 

#file = open(sys.argv[1],'rb'); while True: byte = file.read(1); print ord(byte); sys.exit();


if (options.BAMfile == "" and options.bamlistfile == "" and options.genofile == "" and options.pedfile == "") or options.AFfile == "": 

	print("\n####program iAdmix for estimation of ancestry using population allele frequencies###\n", file=sys.stderr);
	print("python runancestry.py --bam sample.bam --geno sample.genotypes --freq allelefrequency_file --out outputfile --poolsize 2", file=sys.stderr); 
	print("\nExample: python runancestry.py --freq hapmap3.allchroms.shared.matrix --geno HGDP01254.genotypes --out HGDP12054.ancestry", file=sys.stderr);
	print("Example: python runancestry.py --freq hapmap3.allchroms.shared.matrix --bam HGDP01254.sorted.bam --out HGDP12054.ancestry", file=sys.stderr);
	print("Example: python runancestry.py --freq hapmap3.allchroms.shared.matrix --bamlist bamfiles.txt --outdir output_folder", file=sys.stderr);
	print("Example: python runancestry.py --freq hapmap3.allchroms.shared.matrix --plink HGDP01254.genotypes (ped/map) --out HGDP12054.ancestry\n\n", file=sys.stderr);
	parser.print_help()
	sys.exit();
elif options.pedfile != "": 
	make_ancestry_inputfile_plink(options.pedfile+'.ped',options.pedfile+'.map',options.AFfile,options.outfile,options.path,options.MOD_CORE);
	
elif options.BAMfile != "": 
	if not os.path.exists(options.path + "/ANCESTRY"): print("ANCESTRY executable does not exist, please specify correct path with the executable using --path option\n", file=sys.stderr); sys.exit(); 
	if not os.path.exists(options.path + "/calculateGLL"): print("calculateGLL executable does not exist, please specify correct path with the executable using --path option\n", file=sys.stderr); sys.exit(); 
	if check_cram_reference([options.BAMfile]) != 0: sys.exit(1);
	if ancestry_pipeline_bam(options.AFfile,options.BAMfile,options.outfile,options.path) != 0: sys.exit(1);
elif options.bamlistfile != "": 
	if not os.path.exists(options.path + "/ANCESTRY"): print("ANCESTRY executable does not exist, please specify correct path with the executable using --path option\n", file=sys.stderr); sys.exit(); 
	if not os.path.exists(options.path + "/calculateGLL"): print("calculateGLL executable does not exist, please specify correct path with the executable using --path option\n", file=sys.stderr); sys.exit(); 
	if ancestry_pipeline_bamlist(options.AFfile,options.bamlistfile,options.outdir,options.path,options.CORES) != 0: sys.exit(1);
elif options.genofile != "": 
	if not os.path.exists(options.path + "/ANCESTRY"): print("ANCESTRY executable does not exist, please specify correct path with the executable using --path option\n", file=sys.stderr); sys.exit(); 
	ancestry_pipeline_genotypes(options.AFfile,options.genofile,options.outfile,options.path);


########################################################################################################################################


