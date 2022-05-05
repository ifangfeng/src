
#Nompiler options for generic unix.

F90 = ifort
F90FLAGS = -O3 -openmp -I/opt/intel/mkl73/include 
LIBS = -L/opt/intel/mkl72/lib/64 -lmkl_ipf -lguide -lpthread -lm

#
#
CC = cc
CFLAGS = -O
#-------------------------------------------------------------------------------
#weno_module.o datablock.mod : weno_module.f90
#	$(F90) -c  weno_module.f90

F90_OBJS = dft_mkl_module.o sfc3d.o cf_stat.o cf.o cic.o counting.o cic_pdf.o misc.o bspline.o mesh3d.o readin_data.o greenfn.o 

all:	cf2p

cf2p:	$(F90_OBJS)
	$(F90) $(F90FLAGS) $(F90_OBJS) $(LIBS) -o /disk2/cdm1024/cosmic2

.PHONY:clean
clean:
	rm *.o 

.SUFFIXES: .f90

.f90.o:
	$(F90) $(F90FLAGS) -c $<

