#pragma once

#include "structures_old.hpp"
#include "functionA_01_old.hpp"
#include "functionTau_old.hpp"

#define phiAniso(phase, x, y, z) (phiAniso[(((phase)*3 + (x))*3 + (y))*3 + (z)])

namespace MicroSim_old{
 
template<typename dt_floating>
class updatePhi_kernel{
public:
    dt_floating **phi;
    dt_floating **dfdphi;
    dt_floating **phiNew;
    dt_floating *relaxCoeff;
    dt_floating *kappaPhi;
    dt_floating *dab;
    dt_floating *Rotation_matrix ;
    dt_floating *Inv_rotation_matrix;
    int FUNCTION_ANISOTROPY;
    int NUMPHASES;
    int NUMCOMPONENTS;
    int DIMENSION;
    int FUNCTION_F;
    int sizeX; 
    int sizeY; 
    int sizeZ;
    int xStep; 
    int yStep; 
    int padding;
    dt_floating DELTA_X;
    dt_floating DELTA_Y; 
    dt_floating DELTA_Z;
    dt_floating DELTA_t;

    updatePhi_kernel(dt_floating **_phi, dt_floating **_dfdphi, dt_floating **_phiNew, dt_floating **_phaseComp, domainInfo* simDomain, controls* simControls, simParameters* simParams, subdomainInfo* subdomain)
    :   phi(_phi),
        dfdphi(_dfdphi),
        phiNew(_phiNew),
        relaxCoeff(simParams->relax_coeff_dev),
        kappaPhi(simParams->kappaPhi_dev),
        dab(simParams->dab_dev),
        Rotation_matrix(simParams->Rotation_matrix_dev),
        Inv_rotation_matrix(simParams->Inv_Rotation_matrix_dev),
        FUNCTION_ANISOTROPY(simControls->FUNCTION_ANISOTROPY),
        NUMPHASES(simDomain->numPhases),
        NUMCOMPONENTS(simDomain->numComponents),
        DIMENSION(simDomain->DIMENSION), 
        FUNCTION_F(simControls->FUNCTION_F),
        sizeX(subdomain->sizeX), 
        sizeY(subdomain->sizeY),
        sizeZ(subdomain->sizeZ),
        xStep(subdomain->xStep), 
        yStep(subdomain->yStep),
        padding(subdomain->padding),
        DELTA_X(simDomain->DELTA_X), 
        DELTA_Y(simDomain->DELTA_Y), 
        DELTA_Z(simDomain->DELTA_Z),
        DELTA_t(simControls->DELTA_t){}

    template<typename hpc_id_type>
    void operator() (hpc_id_type ID) const {
        
    long    i = ID[0],
            j = ID[1],
            k = ID[2];
    

    int x, y, z;

    int index[3][3][3];

    dt_floating phiAniso[MICROSIM_MAX_NUM_PHASES*27];
    dt_floating divphi[MICROSIM_MAX_NUM_PHASES] = {0.0};
    dt_floating aniso[MICROSIM_MAX_NUM_PHASES] = {0.0};
    dt_floating dfdphiSum = 0.0;

    int phase, p, interface = 1;

    if (i >= padding && i < sizeX-padding && ((j >= padding && j < sizeY-padding && DIMENSION >= 2) || (DIMENSION == 1 && j == 0)) && ((k >= padding && k < sizeZ-padding && DIMENSION == 3) || (DIMENSION < 3 && k == 0)))
    {

    for (x = 0; x < 3; x++)
    {
        for (y = 0; y < 3; y++)
        {
            for (z = 0; z < 3; z++)
            {
                index[x][y][z] = (k+z-1) + (j+y-1)*yStep + (i+x-1)*xStep;
            }
        }
    }

    for (phase = 0; phase < NUMPHASES; phase++)
    {
        for (x = 0; x < 3; x++)
        {
            for (y = 0; y < 3; y++)
            {
                if (DIMENSION == 3)
                {
                    for (z = 0; z < 3; z++)
                    {
                        phiAniso(phase, x, y, z) = phi[phase][index[x][y][z]];
                    }
                }
                else
                {
                    phiAniso(phase, x, y, 1) = phi[phase][index[x][y][1]];
                }
            }
        }
    }

    if (FUNCTION_F != 2)
    {
        for (phase = 0; phase < NUMPHASES; phase++)
        {
            // Determine if interfacial point
            divphi[phase] = (phiAniso(phase, 2, 1, 1) - 2.0*phiAniso(phase, 1, 1, 1) + phiAniso(phase, 0, 1, 1))/(DELTA_X*DELTA_X);
            if (DIMENSION >= 2)
                divphi[phase] += (phiAniso(phase, 1, 2, 1) - 2.0*phiAniso(phase, 1, 1, 1) + phiAniso(phase, 1, 0, 1))/(DELTA_Y*DELTA_Y);
            if (DIMENSION == 3)
                divphi[phase] += (phiAniso(phase, 1, 1, 2) - 2.0*phiAniso(phase, 1, 1, 1) + phiAniso(phase, 1, 1, 0))/(DELTA_Z*DELTA_Z);

            if (phiAniso(phase, 1, 1, 1) > 1e-3 && phiAniso(phase, 1, 1, 1) < 1.0-1e-3)
            {
                interface = 1;
                break;
            }

            if (hpc::math::fabs(divphi[phase]) < 1e-3/DELTA_X)
                interface = 0;
        }
    }
    if (interface)
    {
            if (FUNCTION_ANISOTROPY == 0)
            {
                for (phase = 0; phase < NUMPHASES; phase++)
                {
                    if (DIMENSION == 1)
                    {
                        aniso[phase] = (phiAniso(phase, 0, 1, 1) - 2.0*phiAniso(phase, 1, 1, 1) + phiAniso(phase, 2, 1, 1))/(DELTA_X*DELTA_X);
                    }
                    else if (DIMENSION == 2)
                    {
                        //Centre
                        aniso[phase] = -3.0*phiAniso(phase, 1, 1, 1)/(DELTA_X*DELTA_Y);

                        // Nearest neighbours
                        aniso[phase] += 0.5*(phiAniso(phase, 0, 1, 1) + phiAniso(phase, 2, 1, 1))/(DELTA_X*DELTA_X);
                        aniso[phase] += 0.5*(phiAniso(phase, 1, 0, 1) + phiAniso(phase, 1, 2, 1))/(DELTA_Y*DELTA_Y);

                        // Second-nearest neighbours
                        aniso[phase] += 0.25*(phiAniso(phase, 0, 0, 1) + phiAniso(phase, 0, 2, 1) + phiAniso(phase, 2, 2, 1) + phiAniso(phase, 2, 0, 1))/(DELTA_X*DELTA_Y);
                    }
                    else if (DIMENSION == 3)
                    {
                        // Centre
                        aniso[phase] = -4.0*phiAniso(phase, 1, 1, 1)/(DELTA_X*DELTA_X);

                        // Nearest neighbours
                        aniso[phase] += (phiAniso(phase, 0, 1, 1) + phiAniso(phase, 2, 1, 1))/(3.0*DELTA_X*DELTA_X);
                        aniso[phase] += (phiAniso(phase, 1, 0, 1) + phiAniso(phase, 1, 2, 1))/(3.0*DELTA_Y*DELTA_Y);
                        aniso[phase] += (phiAniso(phase, 1, 1, 0) + phiAniso(phase, 1, 1, 2))/(3.0*DELTA_Z*DELTA_Z);

                        // Second-nearest neighbours
                        aniso[phase] += (phiAniso(phase, 0, 0, 1) + phiAniso(phase, 0, 2, 1) + phiAniso(phase, 2, 2, 1) + phiAniso(phase, 2, 0, 1))/(6.0*DELTA_X*DELTA_Y);
                        aniso[phase] += (phiAniso(phase, 1, 0, 0) + phiAniso(phase, 1, 0, 2) + phiAniso(phase, 1, 2, 2) + phiAniso(phase, 1, 2, 0))/(6.0*DELTA_Y*DELTA_Z);
                        aniso[phase] += (phiAniso(phase, 0, 1, 0) + phiAniso(phase, 0, 1, 2) + phiAniso(phase, 2, 1, 2) + phiAniso(phase, 2, 1, 0))/(6.0*DELTA_Z*DELTA_X);
                    }
                }
            }
            else if (FUNCTION_ANISOTROPY == 1 || FUNCTION_ANISOTROPY == 2)
            {
                for (phase = 0; phase < NUMPHASES; phase++)
                {
                    aniso[phase] = calcAnisotropy_01(phiAniso, dab, kappaPhi, Rotation_matrix, Inv_rotation_matrix, phase, NUMPHASES, DIMENSION, DELTA_X, DELTA_Y, DELTA_Z);
                }
            }

            for (phase = 0; phase < NUMPHASES; phase++)
            {
                dfdphiSum = 0.0;

                for (p = 0; p < NUMPHASES; p++)
                {
                    if (p == phase)
                        continue;

                    dfdphiSum += (dfdphi[phase][index[1][1][1]] - dfdphi[p][index[1][1][1]]);

                    if (FUNCTION_ANISOTROPY == 0)
                    {
                        dfdphiSum += 2.0*kappaPhi[phase*NUMPHASES + p]*(aniso[p] - aniso[phase]);
                    }
                    else if (FUNCTION_ANISOTROPY == 1 || FUNCTION_ANISOTROPY == 2)
                    {
                        dfdphiSum += 2.0*(aniso[p] - aniso[phase]);
                    }
                }

                phiNew[phase][index[1][1][1]] = phi[phase][index[1][1][1]] - DELTA_t*FunctionTau(phi, relaxCoeff, index[1][1][1], NUMPHASES)*dfdphiSum/(double)NUMPHASES;
            }
        }
    }
    }

};


}