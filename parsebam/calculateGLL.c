/*
CODE TO calculate genotype likelihoods for given list of variants using aligned reads from a bam file. This code is used for ancestry likelihood calculation and uses the 
hapCUT extracthairs code.
old variant format is used instead of VCF ??
last edited 07/28/2014
author: Vikas Bansal

*/


#include<stdio.h>
#include<stdlib.h>
#include<time.h>
#include<math.h>
#include<string.h>

#include "hashtable.h"
#include "readfasta.h"
#include "bamread.h"
#include <htslib/sam.h>
#include <htslib/bgzf.h>
#include <htslib/cram.h>
#include <htslib/hfile.h>
#include <unistd.h>
#include <sys/stat.h>
#include "readvariant.h"
#include "hapfragments.h"

/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


int MINQ = 13; // minimum base quality
int MIN_MQ = 20; // minimum read mapping quality
int MAX_IS =  1000; // maximum insert size
int MIN_IS =  0; // maximum insert size
int PEONLY = 0; // if this is set to 1, reads for which only one end is mapped are not considered for hairs 
int BSIZE = 500;
int IFLAG = 0;
int MAXFRAG = 500000;
int VARIANTS = 0;
int VCFformat = 0;
int PARSEINDELS =0;
int SINGLEREADS =1;
int FOSMIDS = 0;
//int QVoffset = 33; declared in samread.h
FILE* logfile;
int PFLAG = 1;
int PRINT_FRAGMENTS = 0;
int POOL_SIZE = 2;// 
int TRI_ALLELIC = 0;
FILE* fragment_file;
char* GROUPNAME;

//int get_chrom_name(struct alignedread* read,HASHTABLE* ht,REFLIST* reflist);

#include "parsebamread.c"

//disabled sam file reading
//#include "samhairs.c" // has two functions that handle sam file parsing 

double AGILENT_REF_BIAS = 0.5;
int update_GLLs(FRAGMENT* fragment,VARIANT* varlist)
{
	int i=0,v=0,j=0; double ep =0,e=0,f=0;
	for (i=0;i<fragment->variants;i++)
	{
		if ((int)fragment->alist[i].qv < (MINQ + QVoffset)) continue;  // filter on base quality already done in extract_variants but useful for overlapping paired-end reads

		v = fragment->alist[i].varid; ep = pow(0.1,((double)fragment->alist[i].qv-QVoffset)/10);
		
		for (j=0;j<=POOL_SIZE;j++)
		{
			f = (double)j*(1.0-AGILENT_REF_BIAS); f /= f + (double)(POOL_SIZE-j)*AGILENT_REF_BIAS;
			//f = (double)j/POOL_SIZE;
                        e = (1.0-ep)*(1.0-f) + ep*f; 
			if (fragment->alist[i].allele =='0') varlist[v].GLL[j] += log10(e);
			else if (fragment->alist[i].allele =='1') varlist[v].GLL[j] += log10(1.0-e);
		//fprintf(stdout,"varlist %d %d %f %f %f %f %d\n",i,v,varlist[v].GLL[0],varlist[v].GLL[1],varlist[v].GLL[2],qv,fragment->alist[i].allele);
		}
	}
	return 1;
}

// progress reporting for BAM/CRAM parsing: a progress bar that is updated in place if stderr is a terminal, 
// otherwise (stderr redirected to a file) one line is printed at regular intervals
#define PROGRESS_BAR_WIDTH 30
#ifndef PROGRESS_INTERVAL_TTY
#define PROGRESS_INTERVAL_TTY 200000
#endif
#ifndef PROGRESS_INTERVAL_LOG
#define PROGRESS_INTERVAL_LOG 2000000
#endif

// compressed size of the file in bytes, -1 if it is not a regular local file (stdin, remote file)
static off_t get_filesize(char* filename)
{
	struct stat st;
	if (stat(filename,&st) != 0 || !S_ISREG(st.st_mode) || st.st_size <= 0) return -1;
	return st.st_size;
}

// fraction of the file that has been read based on the offset in the compressed file, -1 if this cannot be determined
static double get_fraction_read(samFile* fp,off_t filesize)
{
	off_t offset = -1; double fraction;
	if (filesize <= 0) return -1;
	const htsFormat* format = hts_get_format(fp);
	if (format->format == bam) offset = bgzf_tell(fp->fp.bgzf) >> 16;
	else if (format->format == cram) offset = htell(cram_fd_get_fp(fp->fp.cram));
	if (offset < 0) return -1;
	fraction = (double)offset/filesize; if (fraction > 1.0) fraction = 1.0;
	return fraction;
}

// final = 1 is used for the last update after all reads have been processed
static void print_progress(samFile* fp,off_t filesize,int reads,int useful_reads,char* chrom,int use_bar,int final)
{
	int i=0,filled=0; char bar[PROGRESS_BAR_WIDTH+1];
	double fraction = (final ==1) ? 1.0 : get_fraction_read(fp,filesize);
	if (use_bar ==0)
	{
		if (final ==1) fprintf(stderr,"processed %d reads, useful fragments %d, finished\n",reads,useful_reads);
		else fprintf(stderr,"processed %d reads, useful fragments %d\n",reads,useful_reads);
		return;
	}
	// \r moves the cursor to the start of the line, \033[K clears the rest of the previous output
	if (fraction >= 0)
	{
		filled = (int)(fraction*PROGRESS_BAR_WIDTH);
		for (i=0;i<PROGRESS_BAR_WIDTH;i++) bar[i] = (i < filled) ? '#' : '-'; bar[i] = '\0';
		fprintf(stderr,"\r[%s] %3d%% reads processed: %d, useful fragments: %d",bar,(int)(fraction*100),reads,useful_reads);
	}
	else fprintf(stderr,"\rreads processed: %d, useful fragments: %d",reads,useful_reads);
	if (final ==0 && chrom != NULL) fprintf(stderr," (%s)",chrom);
	fprintf(stderr,"\033[K");
	if (final ==1) fprintf(stderr,"\n");
	fflush(stderr);
}

void print_options();
int parse_bamfile_sorted(char* bamfile,char* fastafile,HASHTABLE* ht,CHROMVARS* chromvars,VARIANT* varlist,REFLIST* reflist);

void print_options()
{
	fprintf(stderr,"\n PROGRAM TO calculate genotype likelihoods for variant sites using reads from coordinate sorted BAM/CRAM files \n\n");
	fprintf(stderr,"./calculateGLL [options] --bam reads.sorted.bam (or reads.cram) --variants variants.file   > output.fragments \n\n");
	fprintf(stderr,"=============== PROGRAM OPTIONS ======================================== \n\n");
	fprintf(stderr,"--qvoffset : quality value offset, 33/64 depending on how quality values were encoded, default is 33 \n");
	fprintf(stderr,"--mbq  : minimum base quality to consider a base, default 13\n");
	fprintf(stderr,"--mmq : minimum read mapping quality to consider a read, default 20\n");
	fprintf(stderr,"--variants : variant file with genotypes for a single individual in genotype format\n");
	fprintf(stderr,"--PEonly 0/1 : do not use single end reads, default is 0 (use all reads)\n");
	fprintf(stderr,"--cramref : reference fasta file (indexed with samtools faidx) required for CRAM files (--ref can also be used)\n");
	//fprintf(stderr,"--indels 0/1 : extract reads spanning INDELS, default is 0, variants need to specified in VCF format to use this option\n");
	//fprintf(stderr,"--ref : reference sequence file (in fasta format), optional but required for indels, should be indexed using samtools\n");
	fprintf(stderr,"\n ============================================================================ \n\n");
	//fprintf(stderr,"--out : output file for haplotype informative fragments (hairs)\n\n");
}



// code to calculate genotype likelihoods for known variant sites using bam file....
// extract variants overlapping the read and update genotype likelihoods

int parse_bamfile_sorted(char* bamfile,char* fastafile,HASHTABLE* ht,CHROMVARS* chromvars,VARIANT* varlist,REFLIST* reflist)
{
	fprintf(stderr,"reading sorted BAM/CRAM file %s \n",bamfile);
	int reads=0;
	struct alignedread* read = (struct alignedread*)malloc(sizeof(struct alignedread));
	
	int i=0; int sl=0; int chrom=0;
	int v1,v2;
	int prevchrom=-1; int prevtid = -1;
	int tid = -1; char* chromname = NULL; int readstart = 0, readend = 0;

	FRAGMENT* flist = (FRAGMENT*)malloc(sizeof(FRAGMENT)*MAXFRAG); int fragments =0; int prevfragments =0;
	FRAGMENT fragment; fragment.variants =0; fragment.alist = (allele*)malloc(sizeof(allele)*1000);
	int useful_reads = 0;

	// htslib detects the file format (BAM/CRAM/SAM) automatically
	samFile *fp; sam_hdr_t *header; int ret = 0;
	if ((fp = sam_open(bamfile, "r")) == NULL) { fprintf(stderr, "Fail to open BAM/CRAM file %s\n", bamfile); return -1; }
	if (hts_get_format(fp)->format == cram && (fastafile == NULL || strcmp(fastafile,"None") == 0))
	{
		fprintf(stderr,"ERROR: %s is a CRAM file, the reference fasta file is required for CRAM files, please provide it using the --cramref option\n",bamfile); 
		sam_close(fp); return -1;
	}
	if (fastafile != NULL && strcmp(fastafile,"None") != 0)
	{
		// reference sequence is needed for decoding CRAM files, ignored for BAM
		if (hts_set_fai_filename(fp,fastafile) != 0) { fprintf(stderr, "Fail to load reference fasta index for %s\n", fastafile); sam_close(fp); return -1; }
	}
	if ((header = sam_hdr_read(fp)) == NULL) { fprintf(stderr, "Fail to read header from BAM/CRAM file %s\n", bamfile); sam_close(fp); return -1; }
	// CRAM 3.1 files are not decoded correctly by old htslib versions (base qualities differ, observed with htslib 1.13)
	const htsFormat* format = hts_get_format(fp); int hts_major = 0, hts_minor = 0;
	sscanf(hts_version(),"%d.%d",&hts_major,&hts_minor);
	if (format->format == cram && (format->version.major > 3 || (format->version.major == 3 && format->version.minor >= 1)) && (hts_major < 1 || (hts_major == 1 && hts_minor < 16)))
	{
		fprintf(stderr,"ERROR: %s is a CRAM version %d.%d file but calculateGLL is linked to htslib %s, htslib >= 1.16 is required for such files. Recompile with a newer htslib (make HTSLIB=/path/to/htslib) or convert the file to BAM\n",bamfile,format->version.major,format->version.minor,hts_version());
		sam_hdr_destroy(header); sam_close(fp); return -1;
	}
	bam1_t *b = bam_init1();
	int use_bar = isatty(STDERR_FILENO); off_t filesize = get_filesize(bamfile);
	int progress_interval = (use_bar ==1) ? PROGRESS_INTERVAL_TTY : PROGRESS_INTERVAL_LOG;

	while ((ret = sam_read1(fp, header, b)) >= 0)
	{
		// most reads are filtered out or do not overlap any variant, the checks below only use the fixed fields of the BAM record (flag, mapping quality, position, cigar)
		// the read is converted to the alignedread structure (sequence, quality values, read name are copied) only if it overlaps a variant
		tid = b->core.tid; chromname = (tid >= 0) ? (char*)sam_hdr_tid2name(header,tid) : NULL;
		reads+=1; if (reads%progress_interval ==0) print_progress(fp,filesize,reads,useful_reads,chromname,use_bar,0);
		if ((b->core.flag & (BAM_FUNMAP|BAM_FSECONDARY|BAM_FQCFAIL|BAM_FDUP)) || b->core.qual < MIN_MQ || chromname == NULL) continue;

		// find the chromosome in reflist that matches chromname if the previous chromosome is different from current chromosome
		if (tid != prevtid)
		{
			chrom = getindex(ht,chromname); 
			i = tid;
			if (reflist->ns > 0)
			{
				reflist->current = i;
				if (i >= reflist->ns || i < 0 || strcmp(reflist->names[i],chromname) !=0)
				{
					reflist->current = -1;
					for (i=0;i<reflist->ns;i++)
					{
						if (strcmp(reflist->names[i],chromname) ==0) { reflist->current = i; break; }
					}
					if (reflist->current < 0) fprintf(stderr,"no match for chromosome name %s in reflist \n",chromname);
				}
			}
		}
		else chrom = prevchrom;
		prevchrom = chrom; prevtid = tid;

		// chromosome has no variants or read does not overlap enough variants, same interval is used in extract_variants_read: start = position, end = position + span on reference
		if (chrom < 0) continue;
		readstart = b->core.pos+1; readend = readstart + bam_cigar2rlen(b->core.n_cigar,bam_get_cigar(b));
		if (enough_variants(count_variants_interval(readstart,readend,chromvars,varlist,chrom,&v1),0) ==0) continue;

		fetch_func(b, header,read);
		// add check to see if the mate and its read are on same chromosome, bug for contigs, july 16 2012
		if (((read->flag & 4) ==0)) // single read
		{
			fragment.variants =0; v1 =0; v2=0; 
			if (chrom >=0) 
			{
				fragment.id = read->readid;
				v1 = extract_variants_read(read,ht,chromvars,varlist,0,&fragment,chrom,reflist);
				if (fragment.variants > 0) 
				{
					// consider overlapping paired-end reads, simple solution, if variant in read starts after mateposition, ignore it to avoid double counting
					if (read->IS > 0 && (( read->flag & 8) == 0)) 
					{ 
						for (i=0;i<fragment.variants;i++) 
						{
							if (varlist[fragment.alist[i].varid].position > read->mateposition) fragment.alist[i].qv = 33;
							//if (read->IS > 0 && varlist[fragment.alist[0].varid].position > read->mateposition) fprintf(stdout,"i: %d,%d OPE read %s %d %d IS %d\n",i,fragment.variants,read->readid,varlist[fragment.alist[i].varid].position,read->mateposition,read->IS);
							//else break;
						}
					}
					update_GLLs(&fragment,varlist); 
					useful_reads++;
					//fprintf(stdout," useful frag \n");
				}
			}
		}

		free_readmemory(read);
	}
	if (fragments > 0) 
	{
		fprintf(stderr,"final cleanup of fragment list: %d current chrom %s %d \n",fragments,read->chrom,read->position);
		clean_fragmentlist(flist,&fragments,varlist,-1,read->position,prevchrom);
	}
	if (ret < -1) // -1 is normal end of file
	{
		if (use_bar ==1) fprintf(stderr,"\n"); // keep the last progress update on screen
		bam_destroy1(b); sam_hdr_destroy(header); sam_close(fp);
		fprintf(stderr,"error reading BAM/CRAM file %s after %d reads (truncated file, or missing reference for CRAM? use --cramref)\n",bamfile,reads); 
		return -1;
	}
	print_progress(fp,filesize,reads,useful_reads,NULL,use_bar,1);
	bam_destroy1(b); sam_hdr_destroy(header); sam_close(fp);
	return 0;
}


int main (int argc, char** argv)
{
	char samfile[1024]; char bamfile[1024]; char variantfile[1024]; char fastafile[1024]; char cramref[1024];
	strcpy(samfile,"None"); strcpy(bamfile,"None"); strcpy(variantfile,"None"); strcpy(fastafile,"None"); strcpy(cramref,"None");
	GROUPNAME = NULL;
	int readsorted = 0;
	char* sampleid = (char*)malloc(1024); sampleid[0] = '-'; sampleid[1] = '\0';
	int samplecol=10; // default if there is a single sample in the VCF file
	int i=0,j=0,variants=0,hetvariants=0;
	char** bamfilelist = NULL; int bamfiles =0; 
	int PRINT_ALL_SITES = 0;

	logfile = NULL;
	for (i=1;i<argc;i+=2)
	{
		if (strcmp(argv[i],"--bam") ==0 || strcmp(argv[i],"--bamfile") ==0)        bamfiles++; 
		else if (strcmp(argv[i],"--variants") ==0)        strcpy(variantfile,argv[i+1]);
		else if (strcmp(argv[i],"--reffile") ==0 || strcmp(argv[i],"--ref") ==0)        strcpy(fastafile,argv[i+1]);
		else if (strcmp(argv[i],"--cramref") ==0)        strcpy(cramref,argv[i+1]); // reference fasta for decoding CRAM, not loaded into memory
		else if (strcmp(argv[i],"--VCF") ==0 || strcmp(argv[i],"--vcf") ==0)    {     strcpy(variantfile,argv[i+1]); VCFformat =1; }
		else if (strcmp(argv[i],"--sorted") ==0)       readsorted = atoi(argv[i+1]);
		else if (strcmp(argv[i],"--mbq") ==0)       MINQ = atoi(argv[i+1]);
		else if (strcmp(argv[i],"--mmq") ==0 || strcmp(argv[i],"--minmq") ==0 )       MIN_MQ = atoi(argv[i+1]);
		else if (strcmp(argv[i],"--maxIS") ==0)       MAX_IS = atoi(argv[i+1]);
		else if (strcmp(argv[i],"--minIS") ==0)       MIN_IS = atoi(argv[i+1]);
		else if (strcmp(argv[i],"--PEonly") ==0)       PEONLY = 1;  // discard single end mapped reads 
		else if (strcmp(argv[i],"--indels") ==0)       PARSEINDELS = atoi(argv[i+1]);  // allow indels in hairs
		else if (strcmp(argv[i],"--pflag") ==0)      IFLAG  = atoi(argv[i+1]);  // allow indels in hairs
		else if (strcmp(argv[i],"--qvoffset") ==0)       QVoffset = atoi(argv[i+1]);
		else if (strcmp(argv[i],"--allsites") ==0)       PRINT_ALL_SITES = atoi(argv[i+1]);
		else if (strcmp(argv[i],"--logfile")==0 || strcmp(argv[i],"--out") ==0) logfile = fopen(argv[i+1],"w");  
		else if (strcmp(argv[i],"--singlereads")==0) SINGLEREADS = atoi(argv[i+1]);  
		else if (strcmp(argv[i],"--maxfragments")==0) MAXFRAG = atoi(argv[i+1]);  
		else if (strcmp(argv[i],"--poolsize")==0 || strcmp(argv[i],"-p")==0) 
		{
			POOL_SIZE = atoi(argv[i+1]);  
			if (POOL_SIZE > 2) AGILENT_REF_BIAS = 0.50;
		}
		else if (strcmp(argv[i],"--groupname") == 0) 
		{
			GROUPNAME = (char*)malloc(1024); strcpy(GROUPNAME,argv[i+1]); 
		}
	}
	if (bamfiles > 0 && strcmp(variantfile,"None") !=0)
	{
		bamfilelist = (char**)malloc(sizeof(char*)*bamfiles); 
		for (i=0;i<bamfiles;i++) bamfilelist[i] = (char*)malloc(1024);
		bamfiles=0;
		for (i=1;i<argc;i+=2)
		{
			if (strcmp(argv[i],"--bam") ==0 || strcmp(argv[i],"--bamfile") ==0)     strcpy(bamfilelist[bamfiles++],argv[i+1]);
		}
		fprintf(stderr,"\n extracting reads covering SNPs from bamfile %s minQV %d minMQ %d maxIS %d \n\n",bamfilelist[0],MINQ,MIN_MQ,MAX_IS);
	}
	else
	{
		print_options(); return -1;
	}

	HASHTABLE ht; ht.htsize = 7919;  init_hashtable(&ht);
	VARIANT* varlist;
	int chromosomes=0;


	variants = count_variants_oldformat(variantfile);
	if (variants < 0) return -1; else varlist = (VARIANT*)malloc(sizeof(VARIANT)*variants);
	chromosomes = read_variantfile_oldformat(variantfile,varlist,&ht,variants);
	for (i=0;i<variants;i++)
	{
		varlist[i].GLL = calloc(POOL_SIZE,sizeof(double));
		for (j=0;j<POOL_SIZE;j++) varlist[i].GLL[j] = 0.0;
	}

	// variants is set to hetvariants only, but this is not correct since 
	VARIANTS = variants;  
	// there are two options, we include all variants in the chromvars datastructure but only use heterozygous variants for outputting HAIRS 
	// variant-id should correspond to line-number in VCF file since that will be used for printing out variants in Hapcut 

	//	fprintf(stderr,"read %d variants from file %s chromosomes %d\n",snps,argv[1],chromosomes);
	CHROMVARS* chromvars  = (CHROMVARS*)malloc(sizeof(CHROMVARS)*chromosomes);
	build_intervalmap(chromvars,chromosomes,varlist,VARIANTS);

	// read reference fasta file for INDELS//
	REFLIST* reflist = (REFLIST*)malloc(sizeof(REFLIST)); 
	reflist->ns = 0; reflist->names = NULL; reflist->lengths = NULL; reflist->sequences = NULL; reflist->current = -1;
	if (strcmp(fastafile,"None") != 0)
	{
		if (read_fastaheader(fastafile,reflist) > 0) 
		{
			reflist->sequences = (char**)malloc(sizeof(char*)*reflist->ns);
			for (i=0;i<reflist->ns;i++)
			{
				reflist->sequences[i] = (char*)malloc(reflist->lengths[i]+1);
				if (i < 5) fprintf(stderr,"contig %s length %d\n",reflist->names[i],reflist->lengths[i]);
			}
			read_fasta(fastafile,reflist);
		}
	}
	//return 1;
	if (readsorted ==0 && bamfiles > 0)
	{
		for (i=0;i<bamfiles;i++) 
		{
			// --ref (loaded into memory for indels) can also be used to decode CRAM files if --cramref is not specified
			if (parse_bamfile_sorted(bamfilelist[i],strcmp(cramref,"None") != 0 ? cramref : fastafile,&ht,chromvars,varlist,reflist) < 0) return 1;
		}
	}
	if (logfile != NULL) fclose(logfile);

	int xor = pow(2,16)-1; 
	double sum =0; int counts[4];
	for (i=0;i<variants;i++)
	{
		//if (varlist[i].type ==0) continue;
		//if (varlist[i].genotype[0] == varlist[i].genotype[2]) continue;
		counts[0] = varlist[i].A1>>16; counts[1] = varlist[i].A1 & xor; counts[2] = varlist[i].A2>>16; counts[3] = varlist[i].A2 & xor;
		if (PRINT_ALL_SITES ==1) 
		{
			for (j=0;j<=POOL_SIZE;j++) fprintf(stdout,"%0.4f ",varlist[i].GLL[j]);
			fprintf(stdout,"\n");
			continue;
		}

		if (counts[0] + counts[1]+counts[2]+counts[3] < 1) continue; 
		sum = varlist[i].GLL[0]; 
		for (j=1;j<=POOL_SIZE;j++) 
		{ 
			if (varlist[i].GLL[j] < sum) sum += log10(1.0+pow(10,varlist[i].GLL[j]-sum)); 
			else sum = varlist[i].GLL[j] + log10(1.0+pow(10,sum-varlist[i].GLL[j]));
		}
		for (j=0;j<=POOL_SIZE;j++) fprintf(stdout,"%0.4f ",varlist[i].GLL[j]-sum);
		fprintf(stdout,"%s %d %s %s %d:%d %d:%d\n",varlist[i].chrom,varlist[i].position,varlist[i].allele1,varlist[i].allele2,counts[0],counts[1],counts[2],counts[3]);
		//fprintf(stdout,"variant %d %s %d %d %s %s %d:%d %d:%d\n",i+1,varlist[i].chrom,varlist[i].position-1,varlist[i].type,varlist[i].allele1,varlist[i].allele2,varlist[i].A1>>16,varlist[i].A1 & xor,varlist[i].A2>>16,varlist[i].A2 & xor);
	}
	return 0;
}


