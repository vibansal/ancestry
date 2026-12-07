
#CC=gcc -Wall
CC=gcc -D_GNU_SOURCE
CFLAGS=-c -Wall
# htslib (>= 1.10) is required for reading BAM/CRAM files. Uses the system installation by default (e.g. apt install libhts-dev).
# CRAM version 3.1 files (default output of samtools >= 1.22) need htslib >= 1.16, older versions can decode base qualities incorrectly.
# To link statically against a compiled htslib source directory use: make HTSLIB=/path/to/htslib
HTSLIB=
ifneq ($(HTSLIB),)
-include $(HTSLIB)/htslib_static.mk
HTS_INC=-I$(HTSLIB)
HTS_LIB=$(HTSLIB)/libhts.a $(HTSLIB_static_LDFLAGS) $(HTSLIB_static_LIBS) -lpthread
else
HTS_LIB=-lhts
endif

all: bamread.o hashtable.o readvariant.o readfasta.o hapfragments.o calculateGLL.c 
	$(CC) $(HTS_INC) -g -O2 bamread.o hapfragments.o hashtable.o readfasta.o readvariant.o -o calculateGLL calculateGLL.c  $(HTS_LIB) -lm -lz

hapfragments.o:	hapfragments.c hapfragments.h readvariant.h
	$(CC) -c hapfragments.c

readvariant.o: readvariant.c readvariant.h hashtable.h hashtable.c
	$(CC) -c readvariant.c 

bamread.o:	bamread.h bamread.c readfasta.h readfasta.c
	$(CC) $(HTS_INC) -c bamread.c

hashtable.o: hashtable.h hashtable.c
	$(CC) -c hashtable.c

readfasta.o: readfasta.c readfasta.h
	$(CC) -c readfasta.c

clean:
	rm -f bamread.o readfasta.o readvariant.o hapfragments.o hashtable.o calculateGLL 
