#pragma once

#include "structures_old.hpp"
#include "utilityFunctions_old.hpp"
// #include "alloc_old.hpp"

namespace MicroSim_old{

int readInput_MPI( domainInfo *simDomain,
                controls *simControls,
                simParameters *simParams,
                char *argv[]) ;

/*
 * Read and assign boundary conditions from the specified input file.
 */
void assignBufferPointsConditions(
    long j, int BOUNDARY_LEFT, int BOUNDARY_RIGHT,
    int BOUNDARY_FRONT, int BOUNDARY_BACK, int BOUNDARY_TOP,
    int BOUNDARY_BOTTOM, domainInfo *simDomain,
    controls *simControls, simParameters *simParams) ;

void initializeBoundaryConditions(
    char *tmpstr,
    domainInfo *simDomain,
    controls *simControls,
    simParameters *simParams) ;

void printBondaryConditions(
    FILE *fp, 
    domainInfo *simDomain, 
    controls *simControls,
    simParameters *simParams) ;


void readBoundaryConditions(
    domainInfo *simDomain,
    controls *simControls,
    simParameters *simParams, 
    char *argv[]);

/*
 * Reads filling parameters from the specified file.
 * The filling routines can be found in initialise.h and its
 * related files.
 */
void readFill(
    fillParameters *fill, 
    char *argv[]);

}


