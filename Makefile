
## The makefile variables
SYS=AlZn-den
ID=2D
NP=1

## Static files
prog=microsim_kks
progfile=./app/${prog}.cpp
headfile=./app/${prog}.hpp
exec=${prog}

SYSDIR=sys/${SYS}
infile=${SYSDIR}/Inp${ID}.in
fillfile=${SYSDIR}/Fill${ID}.in
tdbdir=${SYSDIR}/tdbs_encrypted
outdir=DATA/${SYS}_${ID}

## runtime cmd line inputs the program uses: can be queried with ./microsim_kks.sycl
run_flags=-i ${infile} -f ${fillfile} -t ${tdbdir} -o ${outdir} -n out


##################
## SELECT COMPILER
## DEFAULT
with=sycl
CXXFLAGS=-std=c++17 -O3
HPCXX=icpx ${CXXFLAGS} -fsycl 
LAUNCHER=
## DONE
####################
## COMPILE WITH SYCL
ifeq ($(with),sycl)
HPCXX=icpx ${CXXFLAGS} -fsycl #-fsycl-targets=spir64_x86_64
LAUNCHER=#mpirun -n 2
$(shell sed -i 's|#include "hpc_dynamic.\([^"]*\).cpp"|#include "hpc_dynamic\.sycl.cpp"|g' ${headfile} )
exec=${prog}.sycl
endif
## DONE
###################
## COMPILE WITH MPI
ifeq ($(with),mpi)
HPCXX=mpicxx ${CXXFLAGS}
LAUNCHER=mpirun -n ${NP}
$(shell sed -i 's|#include "hpc_dynamic.\([^"]*\).cpp"|#include "hpc_dynamic\.mpi.cpp"|g' ${headfile} )
exec=${prog}.mpi
endif
## DONE
############################
## COMPILE WITH MPI AND SYCL
ifeq ($(with),mpisycl)
HPCXX=mpiicpx ${CXXFLAGS} -fsycl
LAUNCHER=mpirun -n ${NP}
$(shell sed -i 's|#include "hpc_dynamic.\([^"]*\).cpp"|#include "hpc_dynamic\.mpi.sycl.cpp"|g' ${headfile} )
exec=${prog}.mpisycl
endif
## DONE

## GSL Flags
gsl_flags=-lm -lgsl -lgslcblas

############################
## INCLUDES
#idirs=$(shell find ./include -type d)
iflags := -I./app
iflags += -I./app/include
iflags += -I./app/src
iflags += -I./app/shared/htp_cuda/functions
iflags += -I./app/shared/htp_cuda/kernels
iflags += -I./app/shared/old2new
## DONE

all : build ${exec}

############################
## themain object file
${prog}.o : ${progfile}
	${HPCXX}  ${iflags} -c $^ -o $@

## the ${prog} executable
build:  ${prog}.o
	${HPCXX} ${prog}.o  -o ${exec} ${gsl_flags}
	rm ${prog}.o

run:
	${LL} ${LAUNCHER} ./${exec} ${run_flags}


clean:
	rm -rf ./DATA/*


.PHONY: run
