#include "bamread.h"

char INT_CIGAROP[] = {'M','I','D','N','S','H','P','E','X'};


int QVoffset = 33;

// converts a BAM/CRAM record (htslib bam1_t) into the alignedread structure
int fetch_func(const bam1_t *b, sam_hdr_t *header,struct alignedread* read)
{
        uint32_t *cigar = bam_get_cigar(b);  const bam1_core_t *c = &b->core;
        int i,op,ol;
        read->cigs =0; read->alignedbases = 0; read->clipped =0; read->span =0; read->gapped =0; read->cflag =0;
	read->readlength= b->core.l_qseq;
	read->sequence = (char*)malloc(b->core.l_qseq+1); read->quality = (char*)malloc(b->core.l_qseq+1);
        uint8_t* sequence = bam_get_seq(b); uint8_t* quality = bam_get_qual(b);
        for (i=0;i<b->core.l_qseq;i++) read->sequence[i] = seq_nt16_str[bam_seqi(sequence,i)]; read->sequence[i] = '\0';
	if (b->core.l_qseq > 0 && quality[0] == 255)  // quality string is missing, 01/29/2014, quality is set to minimum quality value specified using --minq
	{
		for (i=0;i<b->core.l_qseq;i++) read->quality[i] = (char)(MINQ+33); read->quality[i] = '\0';
	}
        else
	{
		for (i=0;i<b->core.l_qseq;i++) read->quality[i] = (char)(quality[i]+33); read->quality[i] = '\0';
	}
	//fprintf(stderr,"quality |%d| \n",quality[1]);
        
	read->flag = c->flag; read->mquality= c->qual; read->position = c->pos+1; read->mateposition = c->mpos+1; read->IS = c->isize;
        read->strand = '+'; if ((read->flag & 16) == 16) read->strand = '-'; // fixed sept 29 2011 

	read->cigarlist = (int*)malloc(sizeof(int)*c->n_cigar); read->cigs =c->n_cigar; 
        for (i = 0; i < c->n_cigar; ++i)
        {
		read->cigarlist[i] = cigar[i]; 
                op = cigar[i]&0xf; ol = cigar[i]>>4;
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF)
		{ 
			read->alignedbases += ol;   read->span += ol; 
		}
                else if (op == BAM_CDEL) 
		{ 
			read->gapped +=1; read->span += ol;
		}
                else if (op == BAM_CINS) 
		{ 
			read->alignedbases += ol;  read->gapped += 1; 
		}
                else if (op == BAM_CREF_SKIP) read->span += ol; 
                else if (op == BAM_CSOFT_CLIP) 	read->clipped += ol;
                else if (op == BAM_CHARD_CLIP) {}
		else read->cflag = 1;
        }
        //      fprintf(stderr," read IS %d \n",c->isize);

        //if (read->mquality >= 60) read->mquality = 60; // cap it at 60 april 18 2012
	read->readid = strdup(bam_get_qname(b)); // l_qname includes padding NULs in htslib

	if (c->tid >= 0) read->chrom = (char*)sam_hdr_tid2name(header,c->tid); else read->chrom = NULL;
	if (c->mtid >= 0) read->matechrom = (char*)sam_hdr_tid2name(header,c->mtid); else read->matechrom = NULL;
        read->tid = c->tid; read->mtid = c->mtid;
        //fprintf(stdout,"%s %s %d %d\n",read->chrom,read->matechrom,read->IS,c->mtid);
        // for MAQ bam files, mtid is not set resulting in lack of paired-end reads, may 1 2012
        return 0;
}

void free_readmemory(struct alignedread* read)
{
        free(read->readid); free(read->sequence); free(read->quality); 
	if (read->cigs > 0) free(read->cigarlist);
}


