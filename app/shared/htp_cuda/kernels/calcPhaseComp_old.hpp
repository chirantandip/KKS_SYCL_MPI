#pragma once
#include "structures_old.hpp"
//#include "utilityKernels.cuh"
//#include "Thermo.h"
#include "matrix_old.hpp"
//#include "functionF.h"
#include "functionH_old.hpp"

namespace MicroSim_old{

template <typename dt_floating>
class calcPhaseComp_kernel{
public:
    long FUNCTION_F ;
    long count ;
    dt_floating **phi;
    dt_floating **comp;
    dt_floating **phaseComp;
    dt_floating **mu;
    dt_floating *cguess;
    dt_floating *F0_A;
    dt_floating *F0_B;
    dt_floating *F0_C;
    dt_floating temperature_eq;
    dt_floating temperature ;
    long NUMPHASES; 
    long NUMCOMPONENTS; 
    long DIMENSION;
    long sizeX; 
    long sizeY; 
    long sizeZ;
    long xStep; 
    long yStep; 
    long padding;

    // has error
    calcPhaseComp_kernel(dt_floating **_phi, dt_floating **_comp, dt_floating **_phaseComp, dt_floating **_mu, domainInfo* _simDomain, controls* _simControls, simParameters* _simParams, subdomainInfo* _subdomain)
        :   FUNCTION_F(_simControls->FUNCTION_F),
            count(_simControls->count),
            phi(_phi),
            comp(_comp),
            phaseComp(_phaseComp),
            mu(_mu),
            cguess(_simParams->cguess_dev),
            F0_A(_simParams->F0_A_dev),
            F0_B(_simParams->F0_B_dev),
            F0_C(_simParams->F0_C_dev),
            temperature_eq(_simParams->Teq),
            temperature (_simParams->T),
            NUMPHASES(_simDomain->numPhases), 
            NUMCOMPONENTS(_simDomain->numComponents), 
            DIMENSION(_simDomain->DIMENSION),
            sizeX(_subdomain->sizeX), 
            sizeY(_subdomain->sizeY), 
            sizeZ(_subdomain->sizeZ),
            xStep(_subdomain->xStep), 
            yStep(_subdomain->yStep), 
            padding(_subdomain->padding){ };


    template<typename hpc_id_type>
    inline void calcPhaseComp_01(hpc_id_type  ID) const
    {
        long    i = ID[0],
                j = ID[1],
                k = ID[2];
        
        long idx = i*xStep + j*yStep + k;

        // Number of phase compositions
        long N = NUMPHASES*(NUMCOMPONENTS-1);

        // Iterate to fill jacobian and function vector
        long iter1, iter2, iter3, iter4;
        long index1, index2;

        // Delta vector, function vector, jacobian matrix
        dt_floating sol[MICROSIM_MAX_NUM_PHASE_COMP], B[MICROSIM_MAX_NUM_PHASE_COMP];
        dt_floating A[MICROSIM_MAX_NUM_PHASE_COMP][MICROSIM_MAX_NUM_PHASE_COMP];

        // Permutation matrix required for LUP linear system solver
        long P[MICROSIM_MAX_NUM_PHASE_COMP+1];

        // Tolerance for LU solver
        dt_floating tol = 1e-10;

        if (i < sizeX && ((j < sizeY && DIMENSION >= 2) || (DIMENSION == 1 && j == 0)) && ((k < sizeZ && DIMENSION == 3) || (DIMENSION < 3 && k == 0)))
        {
            // Calculate function vector using x^n
            for (iter1 = 0; iter1 < NUMCOMPONENTS-1; iter1++)
            {
                for (iter2 = 0; iter2 < NUMPHASES; iter2++)
                {
                    index1 = iter2 + iter1*NUMPHASES;
                    if (iter2)
                    {
                        // Constant part (linear part of free-energy) taken to the RHS of AX = B
                        // B^{K}_{P+1} - B^{K}_{P}
                        B[index1] = F0_B[iter1 + iter2*(NUMCOMPONENTS-1)] - F0_B[iter1 + (iter2-1)*(NUMCOMPONENTS-1)];
                    }
                    else
                    {
                        // Composition conservation equation
                        B[index1] = comp[iter1][idx];
                    }
                }
            }

            // Calculate jacobian using x^n
            for (iter1 = 0; iter1 < NUMCOMPONENTS-1; iter1++)
            {
                for (iter2 = 0; iter2 < NUMPHASES; iter2++)
                {
                    index1 = iter2 + iter1*NUMPHASES;
                    if (iter2)
                    {
                        for (iter3 = 0; iter3 < NUMCOMPONENTS-1; iter3++)
                        {
                            for (iter4 = 0; iter4 < NUMPHASES; iter4++)
                            {
                                index2 = iter4 + iter3*NUMPHASES;

                                if (iter4 == iter2-1)
                                {
                                    if (iter3 == iter1)
                                        A[index1][index2] = 2.0*F0_A[(iter3 + iter4*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + iter1];
                                    else
                                        A[index1][index2] = F0_A[(iter3 + iter4*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + iter1];
                                }
                                else if (iter4 == iter2)
                                {
                                    if (iter3 == iter1)
                                        A[index1][index2] = -2.0*F0_A[(iter3 + iter4*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + iter1];
                                    else
                                        A[index1][index2] = -1.0*F0_A[(iter3 + iter4*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + iter1];
                                }
                                else
                                    A[index1][index2] = 0.0;
                            }
                        }
                    } // if (iter2)
                    else
                    {
                        for (iter3 = 0; iter3 < NUMCOMPONENTS-1; iter3++)
                        {
                            for (iter4 = 0; iter4 < NUMPHASES; iter4++)
                            {
                                index2 = iter4 + iter3*NUMPHASES;

                                if (iter3 == iter1)
                                    A[index1][index2] = calcInterp5th(phi, iter4, idx, NUMPHASES);
                                else
                                    A[index1][index2] = 0.0;
                            }
                        }
                    }
                } // for (iter2 = 0 ... )
            } // for (iter1 = 0 ... )

            // Get x^(n+1) - x^(n)
            LUPDecomposePC1(A, N, tol, P);
            LUPSolvePC1(A, P, B, N, sol);

            for (iter1 = 0; iter1 < N; iter1++)
            {
                // Update phase composition
                phaseComp[iter1][idx] = sol[iter1];
            }
        }

    }
    
    template<typename hpc_id_type>
    void operator() (hpc_id_type  ID) const {
        calcPhaseComp_01(ID) ;
    }

};


}