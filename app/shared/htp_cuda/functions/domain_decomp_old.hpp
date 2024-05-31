#pragma once

#include "structures_old.hpp"
/*
 *  Distributing the domain to all the MPI processes
 *  The subdomain local and global coordinates will be initialized here
 *  Each worker will be assigned its respective neighbours in this function
 *  Decomposition is presently only done in 1 dimension (slab)
 */

namespace MicroSim_old{
void decomposeDomain(domainInfo simDomain, controls *simControls, subdomainInfo *subdomain,
                     int rank, int size)
{
    // Assign subdomain its rank
    subdomain->rank = rank; // ??
    subdomain->size = size;
    subdomain->padding = simControls->padding;

    /*
     * In 3-D, decomposition is done along the z-axis
     */
    if (simDomain.DIMENSION == 3)
    {
        // z-axis
        subdomain->zS = 0;
        subdomain->zE = simDomain.MESH_Z;

        subdomain->zS_c = 0;
        subdomain->zE_c = simDomain.MESH_Z + 2*subdomain->padding;

        subdomain->zS_r = subdomain->padding;
        subdomain->zE_r = simDomain.MESH_Z + subdomain->padding;

        subdomain->numZ = subdomain->zE - subdomain->zS ;
        subdomain->sizeZ = subdomain->zE_c - subdomain->zS_c;
        subdomain->numCells = subdomain->numZ;
        subdomain->numCompCells = subdomain->sizeZ;

        // y-axis
        subdomain->yS = 0;
        subdomain->yE = simDomain.MESH_Y;

        subdomain->yS_c = 0;
        subdomain->yE_c = simDomain.MESH_Y + 2*subdomain->padding;

        subdomain->yS_r = subdomain->padding;
        subdomain->yE_r = simDomain.MESH_Y + subdomain->padding;

        subdomain->numY = subdomain->yE - subdomain->yS;
        subdomain->sizeY = subdomain->yE_c - subdomain->yS_c;
        subdomain->numCells *= subdomain->numY;
        subdomain->numCompCells *= subdomain->sizeY;
    }
    else if (simDomain.DIMENSION == 2)
    {
        // z-axis
        subdomain->zS = 0;
        subdomain->zE = 1;

        subdomain->zS_c = 0;
        subdomain->zE_c = 1;

        subdomain->zS_r = 0;
        subdomain->zE_r = 1;

        subdomain->numZ = subdomain->zE - subdomain->zS;
        subdomain->sizeZ = subdomain->zE_c - subdomain->zS_c;
        subdomain->numCells = subdomain->numZ;
        subdomain->numCompCells = subdomain->sizeZ;

        // y-axis
        subdomain->yS = 0;
        subdomain->yE = simDomain.MESH_Y;

        subdomain->yS_c = 0;
        subdomain->yE_c = simDomain.MESH_Y + 2*subdomain->padding;

        subdomain->yS_r = subdomain->padding;
        subdomain->yE_r = simDomain.MESH_Y + subdomain->padding;

        subdomain->numY = subdomain->yE - subdomain->yS;
        subdomain->sizeY = subdomain->yE_c - subdomain->yS_c;
        subdomain->numCells *= subdomain->numY;
        subdomain->numCompCells *= subdomain->sizeY;

    }
    else if (simDomain.DIMENSION == 1)
    {
        // z-axis
        subdomain->zS = 0;
        subdomain->zE = 1;

        subdomain->zS_c = 0;
        subdomain->zE_c = 1;

        subdomain->zS_r = 0;
        subdomain->zE_r = 1;

        subdomain->numZ = subdomain->zE - subdomain->zS;
        subdomain->sizeZ = subdomain->zE_c - subdomain->zS_c;
        subdomain->numCells = subdomain->numZ;
        subdomain->numCompCells = subdomain->sizeZ;

        // y-axis
        subdomain->yS = 0;
        subdomain->yE = 1;

        subdomain->yS_c = 0;
        subdomain->yE_c = 1;

        subdomain->yS_r = 0;
        subdomain->yE_r = 1;

        subdomain->numY = subdomain->yE - subdomain->yS;
        subdomain->sizeY = subdomain->yE_c - subdomain->yS_c;
        subdomain->numCells *= subdomain->numY;
        subdomain->numCompCells *= subdomain->sizeY;
    }

    // Decomposing along the x-axis
    int ranks_cutoff = simDomain.MESH_X % size;
    size_t my_nx = (simDomain.MESH_X / size) + (rank < ranks_cutoff ? 1 : 0);

    if (size > 1)
        subdomain->xS = (rank < ranks_cutoff ? rank*my_nx : ranks_cutoff*(my_nx+1) + (rank - ranks_cutoff)*my_nx);
    else
        subdomain->xS = 0;

    subdomain->xE = subdomain->xS + my_nx;

    subdomain->xS_c = 0;
    subdomain->xE_c = my_nx + 2*subdomain->padding;

    subdomain->xS_r = subdomain->padding;
    subdomain->xE_r = my_nx + subdomain->padding;

    subdomain->numX = subdomain->xE - subdomain->xS;
    subdomain->sizeX = subdomain->xE_c - subdomain->xS_c;
    subdomain->numCells *= subdomain->numX;
    subdomain->numCompCells *= subdomain->sizeX;

    subdomain->shiftPointer = simControls->padding*subdomain->sizeY*subdomain->sizeZ;

    subdomain->xStep = subdomain->sizeY*subdomain->sizeZ;
    subdomain->yStep = subdomain->sizeZ;
    subdomain->zStep = 1;

    // Setting neighbours for every block
    if (rank == 0 && size)
    {
        subdomain->nbBack = size - 1;
        subdomain->nbFront = rank + 1;
    }
    else if (rank == size - 1 && size)
    {
        subdomain->nbBack = rank - 1;
        subdomain->nbFront = 0;
    }
    else if (size)
    {
        subdomain->nbBack = rank - 1;
        subdomain->nbFront = rank + 1;
    }
    else
    {
        subdomain->nbBack = 0;
        subdomain->nbFront = 0;
    }

    printf(" - Domain decomposed\n");
    printf(" - Size: (%ld, %ld, %ld)\n", subdomain->sizeX, subdomain->sizeY, subdomain->sizeZ);
    printf(" - Boundary: (x: (%ld, %ld), y:(%ld, %ld), z:(%ld, %ld))\n", subdomain->xS, subdomain->xE, subdomain->yS, subdomain->yE, subdomain->zS, subdomain->zE);
    printf(" - Computational Boundary: (x: (%ld, %ld), y:(%ld, %ld), z:(%ld, %ld))\n", subdomain->xS_c, subdomain->xE_c, subdomain->yS_c, subdomain->yE_c, subdomain->zS_c, subdomain->zE_c);
    printf(" - Steps: (%ld, %ld, %ld)\n", subdomain->xStep, subdomain->yStep, subdomain->zStep);
    printf(" - Num. Cells: %ld\n - Num. Comp. Cells: %ld\n - Shift Pointer: %ld\n", subdomain->numCells, subdomain->numCompCells, subdomain->shiftPointer);

}

}