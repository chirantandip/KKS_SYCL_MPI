#pragma once

#include "structures_old.hpp"
#include "matrix_old.hpp"
#include "functionF_old.hpp"
#include "functionW_old.hpp"
//#include "functionW_02_old.hpp"
#include "functionH_old.hpp"

namespace MicroSim_old{


template<typename dt_floating>
class computeDrivingForce_Chemical_kernel
{
public:
    long FUNCTION_F ;
    dt_floating **phi;
    dt_floating **comp;
    dt_floating **dfdphi;
    dt_floating **phaseComp;
    dt_floating **mu;
    dt_floating *F0_A;
    dt_floating *F0_B;
    dt_floating *F0_C;
    dt_floating molarVolume;
    dt_floating *theta_i; 
    dt_floating *theta_ij;
    dt_floating *theta_ijk;
    long ELASTICITY;
    dt_floating temperature;
    long NUMPHASES;
    long NUMCOMPONENTS; 
    long DIMENSION;
    long sizeX; 
    long sizeY; 
    long sizeZ;
    long xStep; 
    long yStep; 
    long padding;


    computeDrivingForce_Chemical_kernel(
        dt_floating **_phi, dt_floating **_comp, dt_floating **_dfdphi,      dt_floating **_phaseComp, dt_floating **_mu, domainInfo* _simDomain, controls* _simControls, simParameters* _simParams, subdomainInfo* _subdomain)
    :   FUNCTION_F(_simControls->FUNCTION_F),
        phi(_phi),
        comp(_comp),
        dfdphi(_dfdphi),
        phaseComp(_phaseComp),
        mu(_mu),
        F0_A(_simParams->F0_A_dev),
        F0_B(_simParams->F0_B_dev), 
        F0_C(_simParams->F0_C_dev),
        molarVolume(_simParams->molarVolume),
        theta_i(_simParams->theta_i_dev), 
        theta_ij(_simParams->theta_ij_dev), 
        theta_ijk(_simParams->theta_ijk_dev),
        ELASTICITY(_simControls->ELASTICITY),
        temperature(_simParams->T),
        NUMPHASES(_simDomain->numPhases), 
        NUMCOMPONENTS(_simDomain->numComponents), 
        DIMENSION(_simDomain->DIMENSION),
        sizeX(_subdomain->sizeX), 
        sizeY(_subdomain->sizeY),
        sizeZ(_subdomain->sizeZ),
        xStep(_subdomain->xStep), 
        yStep(_subdomain->yStep),
        padding(_subdomain->padding) {}


    template<typename hpc_id_type>
    inline void computeDrivingForce01(hpc_id_type  ID) const {

        long    i = ID[0],
                j = ID[1],
                k = ID[2];

        long idx = i*xStep + j*yStep + k;

        /*
        * Calculate grand potential density for every phase
        */
        dt_floating psi = 0.0;
        
        if (i >= padding && i < sizeX-padding && ((j >= padding && j < sizeY-padding && DIMENSION >= 2) || (DIMENSION == 1 && j == 0)) && ((k >= padding && k < sizeZ-padding && DIMENSION == 3) || (DIMENSION < 3 && k == 0)))
        {

            dt_floating Bpq_hphi[MICROSIM_MAX_NUM_PHASES];

            for (long p = 0; p < NUMPHASES; p++){ Bpq_hphi[p] = dfdphi[p][idx];}

            for (long phase = 0; phase < NUMPHASES; phase++) {
            
            if (ELASTICITY){
                dfdphi[phase][idx] = 0.0;

                for (long p = 0; p < NUMPHASES; p++)
                    dfdphi[phase][idx] += calcInterp5thDiff(phi, phase, p, idx, NUMPHASES)*Bpq_hphi[p];
            }

            for (long p = 0; p < NUMPHASES; p++)
            {

                psi = 0.0;

                psi += calcPhaseEnergy(phaseComp, p, F0_A, F0_B, F0_C, idx, NUMPHASES, NUMCOMPONENTS);
                
                for (long component = 0; component < NUMCOMPONENTS-1; component++){
                    psi -= calcDiffusionPotential(phaseComp, p, component, F0_A, F0_B, idx, NUMPHASES, NUMCOMPONENTS)*phaseComp[(component*NUMPHASES) + p][idx];
                }
                    
                psi *= calcInterp5thDiff(phi, p, phase, idx, NUMPHASES);

                dfdphi[phase][idx] += psi/molarVolume;
            }

            dfdphi[phase][idx] += calcDoubleWellDerivative(phi, phase, theta_i, theta_ij, theta_ijk, idx, NUMPHASES);
            }
        }
    
    }

    template<typename hpc_id_type>
    void operator() (hpc_id_type  ID) const {
        computeDrivingForce01(ID) ;
    }

};


}