#pragma once

#include "structures_old.hpp"

#define xm 1
#define xp 2
#define ym 3
#define yp 4
#define zm 5
#define zp 6


namespace MicroSim_old{


template<typename dt_floating>
class boundaryCondition_kernel
{
public:
    long rank = 0;
    long size = 1;
    dt_floating **field;
    long fieldCode ;
    long numFields;
    long DIMENSION;
    long sizeX;
    long sizeY;
    long sizeZ;
    long xStep;
    long yStep;
    long padding;
    controls simControls ;

    boundaryCondition_kernel(
        dt_floating **_field, 
        long _fieldCode, 
        long _numFields,
        domainInfo* _simDomain, 
        controls* _simControls,
        simParameters* _simParams, 
        subdomainInfo* _subdomain)
        :   field(_field),
            fieldCode(_fieldCode),
            numFields(_numFields),
            DIMENSION(_simDomain->DIMENSION),
            sizeX(_subdomain->sizeX), 
            sizeY(_subdomain->sizeY), 
            sizeZ(_subdomain->sizeZ),
            xStep(_subdomain->xStep), 
            yStep(_subdomain->yStep), 
            padding(_subdomain->padding),
            simControls(*_simControls){}

    template<typename hpc_id_type>
    inline void Neumann(hpc_id_type ID, long face) const {

    long    i = ID[0],
            j = ID[1],
            k = ID[2];

    long idx = i*xStep + j*yStep + k, idx2 = -1;

    if ((i < padding || i >= sizeX-padding || ((j < padding || j >= sizeY-padding) && DIMENSION >= 2) || ((k < padding || k >= sizeZ-padding) && DIMENSION == 3)) && i < sizeX && j < sizeY && k < sizeZ)
    {
        // X+
        if (face == 0 && i >= sizeX-padding)
        {
            idx2 = (2*(sizeX-padding) - i - 1)*xStep + j*yStep + k;
        }

        // X-
        else if (face == 1 && i < padding)
        {
            idx2 = (2*padding - i - 1)*xStep + j*yStep + k;
        }

        // Y+
        else if (face == 2 && j >= sizeY-padding && DIMENSION >= 2)
        {
            idx2 = i*xStep + (2*(sizeY-padding) - j - 1)*yStep + k;
        }

        // Y-
        else if (face == 3 && j < padding && DIMENSION >= 2)
        {
            idx2 = i*xStep + (2*padding - j - 1)*yStep + k;
        }

        // Z+
        else if (face == 4 && k >= sizeZ-padding && DIMENSION == 3)
        {
            idx2 = i*xStep + j*yStep + (2*(sizeZ - padding) - k - 1);
        }

        // Z-
        else if (face == 5 && k < padding && DIMENSION == 3)
        {
            idx2 = i*xStep + j*yStep + (2*padding - k - 1);
        }

        if (idx2 > -1)
        {
            for (long iter1 = 0; iter1 < numFields; iter1++)
            {
                field[iter1][idx] = field[iter1][idx2];
            }
        }
    }

    }
    
    template<typename hpc_id_type>
    inline void Periodic(hpc_id_type ID, long face) const {
    
    long    i = ID[0],
            j = ID[1],
            k = ID[2];       

    long idx = i*xStep + j*yStep + k, idx2 = -1;

    if ((i == 0 || i == sizeX-1 || ((j == 0 || j == sizeY-1) && DIMENSION >= 2) || ((k == 0 || k == sizeZ-1) && DIMENSION == 3)) && i < sizeX && j < sizeY && k < sizeZ)
    {
        // X+
        if (face == 0 && i == sizeX-1)
        {
            idx2 = xStep + j*yStep + k;
        }

        // X-
        else if (face == 1 && i == 0)
        {
            idx2 = (sizeX-2)*xStep + j*yStep + k;
        }

        // Y+
        else if (face == 2 && j == sizeY-1 && DIMENSION >= 2)
        {
            idx2 = i*xStep + yStep + k;
        }

        // Y-
        else if (face == 3 && j == 0 && DIMENSION >= 2)
        {
            idx2 = i*xStep + (sizeY-2)*yStep + k;
        }

        // Z+
        else if (face == 4 && k == sizeZ-1 && DIMENSION == 3)
        {
            idx2 = i*xStep + j*yStep + 1;
        }

        // Z-
        else if (face == 5 && k == 0 && DIMENSION == 3)
        {
            idx2 = i*xStep + j*yStep + (sizeZ-2);
        }

        if (idx2 != -1)
        {
            for (long iter1 = 0; iter1 < numFields; iter1++)
            {
                field[iter1][idx] = field[iter1][idx2];
            }
        }
    }


    }
    
    template<typename hpc_id_type>
    void operator() (hpc_id_type ID) const {
    
    if (rank == 0)
    {
        if (simControls.boundary[1][fieldCode].type == 1)
        {
            Neumann(ID,1);
        }
        else if (simControls.boundary[1][fieldCode].type == 3 && size == 1)
        {
            Periodic(ID,1);
        }
    }

    if (rank == size-1)
    {
        if (simControls.boundary[0][fieldCode].type == 1)
        {
            Neumann(ID, 0);
        }
        else if (simControls.boundary[0][fieldCode].type == 3  && size == 1)
        {
            Periodic(ID, 0);
        }
    }

    // Y-
    if (simControls.boundary[3][fieldCode].type == 1)
    {
        Neumann(ID, 3);
    }
    else if (simControls.boundary[3][fieldCode].type == 3)
    {
        Periodic(ID, 3);
    }

    // Y+
    if (simControls.boundary[2][fieldCode].type == 1)
    {
        Neumann(ID, 2);
    }
    else if (simControls.boundary[2][fieldCode].type == 3)
    {
        Periodic(ID, 2);
    }

    if (DIMENSION == 3)
    {
        // Z-
        if (simControls.boundary[5][fieldCode].type == 1)
        {
            Neumann(ID,5);
        }
        else if (simControls.boundary[5][fieldCode].type == 3)
        {
            Periodic(ID,5);
        }

        // Z+
        if (simControls.boundary[4][fieldCode].type == 1)
        {
            Neumann(ID,4);
        }
        else if (simControls.boundary[4][fieldCode].type == 3)
        {
            Periodic(ID,4);
        }

    }

    
    }

};



}