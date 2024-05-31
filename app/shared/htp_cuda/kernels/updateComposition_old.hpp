#pragma once

#include "structures_old.hpp"
#include "functionH_old.hpp"
#include "matrix_old.hpp"

// #include "Thermo.h"

namespace MicroSim_old{


template<typename dt_floating>
class updateComposition_kernel{
    public:
    long FUNCTION_F;
    dt_floating **phi;
    dt_floating **phiNew;
    dt_floating **comp; 
    dt_floating **compNew;
    dt_floating **phaseComp;
    dt_floating **mu ;
    dt_floating *F0_A; 
    dt_floating *F0_B;
    dt_floating *mobility; 
    dt_floating *diffusivity; 
    dt_floating *kappaPhi; 
    dt_floating *theta_ij;
    dt_floating temperature;
    dt_floating molarVolume;
    long NUMPHASES; 
    long NUMCOMPONENTS; 
    long DIMENSION;
    long sizeX; 
    long sizeY; 
    long sizeZ;
    long xStep; 
    long yStep; 
    long padding; 
    long antiTrapping;
    dt_floating DELTA_X; 
    dt_floating DELTA_Y; 
    dt_floating DELTA_Z;
    dt_floating DELTA_t;

    // has some error
    updateComposition_kernel(dt_floating **_phi, dt_floating **_comp, dt_floating **_phiNew, dt_floating **_compNew, dt_floating **_phaseComp, dt_floating **_mu, domainInfo *_simDomain, controls *_simControls, simParameters *_simParams, subdomainInfo *_subdomain)
    :   FUNCTION_F(_simControls->FUNCTION_F),
        phi(_phi),
        phiNew(_phiNew),
        comp(_comp),
        compNew(_compNew),
        phaseComp(_phaseComp),
        mu(_mu),
        F0_A(_simParams->F0_A_dev),
        F0_B(_simParams->F0_B_dev),
        mobility(_simParams->mobility_dev),
        diffusivity(_simParams->diffusivity_dev),
        kappaPhi(_simParams->kappaPhi_dev),
        theta_ij(_simParams->theta_ij_dev), 
        temperature(_simParams->T),
        molarVolume(_simParams->molarVolume),
        NUMPHASES(_simDomain->numPhases), 
        NUMCOMPONENTS(_simDomain->numComponents), 
        DIMENSION(_simDomain->DIMENSION),
        sizeX(_subdomain->sizeX), 
        sizeY(_subdomain->sizeY),
        sizeZ(_subdomain->sizeZ),
        xStep(_subdomain->xStep), 
        yStep(_subdomain->yStep),
        padding(_subdomain->padding),
        antiTrapping(_simControls->antiTrapping), 
        DELTA_X(_simDomain->DELTA_X), 
        DELTA_Y(_simDomain->DELTA_Y), 
        DELTA_Z(_simDomain->DELTA_Z),
        DELTA_t(_simControls->DELTA_t) {}


    template<typename hpc_id_type>
    void updateComposition01(hpc_id_type ID) const ;

    template<typename hpc_id_type>
    void operator() (hpc_id_type  ID) const {
        updateComposition01(ID);
    }

};


template <typename dt_floating>
template <typename hpc_id_type>
void updateComposition_kernel<dt_floating>::updateComposition01(hpc_id_type ID) const
{
    long    i = ID[0],
            j = ID[1],
            k = ID[2];


    long index[3][3][3] = {{{-1}}}, maxPos = 5;

    double mu[7];
    double effMobility[7];
    double mobilityLocal;
    double J_xp = 0.0, J_xm = 0.0, J_yp = 0.0, J_ym = 0.0, J_zp = 0.0, J_zm = 0.0;

    // Antitrapping variables
    double alpha[MICROSIM_MAX_NUM_PHASES-1][MICROSIM_MAX_NUM_COMPS-1][7] = {{{0.0}}};
    double modgradphi[MICROSIM_MAX_NUM_PHASES][7] = {{0.0}};
    double dphidt[MICROSIM_MAX_NUM_PHASES][7] = {{0.0}};

    double gradx_phi[MICROSIM_MAX_NUM_PHASES][5] = {{0.0}};
    double grady_phi[MICROSIM_MAX_NUM_PHASES][5] = {{0.0}};
    double gradz_phi[MICROSIM_MAX_NUM_PHASES][5] = {{0.0}};

    double phix[MICROSIM_MAX_NUM_PHASES][7] = {{0.0}}, phiy[MICROSIM_MAX_NUM_PHASES][7] = {{0.0}}, phiz[MICROSIM_MAX_NUM_PHASES][7] = {{0.0}};

    double alphidot[MICROSIM_MAX_NUM_PHASES-1][MICROSIM_MAX_NUM_COMPS-1][7] = {{{0.0}}};
    double scalprodct[MICROSIM_MAX_NUM_PHASES-1][7] = {{0.0}};

    double jatr[MICROSIM_MAX_NUM_COMPS-1] = {0.0};
    double jatc[MICROSIM_MAX_NUM_PHASES-1][MICROSIM_MAX_NUM_COMPS-1] = {{0.0}};
    double jat[MICROSIM_MAX_NUM_PHASES-1][MICROSIM_MAX_NUM_COMPS-1][7] = {{{0.0}}};

    long component, component2, phase;

    long interface = 1;
    double divphi1 = 0.0, divphi2 = 0.0;

    if (i >= padding && i < sizeX-padding && ((j >= padding && j < sizeY-padding && DIMENSION >= 2) || (DIMENSION == 1 && j == 0)) && ((k >= padding && k < sizeZ-padding && DIMENSION == 3) || (DIMENSION < 3 && k == 0)))
    {

    for (long x = 0; x < 3; x++)
    {
        for (long y = 0; y < 3; y++)
        {
            for (long z = 0; z < 3; z++)
            {
                index[x][y][z] = (k+z-1) + (j+y-1)*yStep + (i+x-1)*xStep;
            }
        }
    }

    for (phase = 0; phase < NUMPHASES; phase++)
    {
        // Determine if interfacial point

        divphi1 = (phi[phase][index[2][1][1]] - 2.0*phi[phase][index[1][1][1]] + phi[phase][index[0][1][1]])/(DELTA_X*DELTA_X);
        if (DIMENSION >= 2)
            divphi1 += (phi[phase][index[1][2][1]] - 2.0*phi[phase][index[1][1][1]] + phi[phase][index[1][0][1]])/(DELTA_Y*DELTA_Y);
        if (DIMENSION == 3)
            divphi1 += (phi[phase][index[1][1][2]] - 2.0*phi[phase][index[1][1][1]] + phi[phase][index[1][1][0]])/(DELTA_Z*DELTA_Z);

        divphi2 = (phiNew[phase][index[2][1][1]] - 2.0*phiNew[phase][index[1][1][1]] + phiNew[phase][index[0][1][1]])/(DELTA_X*DELTA_X);
        if (DIMENSION >= 2)
            divphi2 += (phiNew[phase][index[1][2][1]] - 2.0*phiNew[phase][index[1][1][1]] + phiNew[phase][index[1][0][1]])/(DELTA_Y*DELTA_Y);
        if (DIMENSION == 3)
            divphi2 += (phiNew[phase][index[1][1][2]] - 2.0*phiNew[phase][index[1][1][1]] + phiNew[phase][index[1][1][0]])/(DELTA_Z*DELTA_Z);

        if (hpc::math::fabs(divphi1) < 1e-3/DELTA_X && hpc::math::fabs(divphi2) < 1e-3/DELTA_X)
            interface = 0;
    }

    if (DIMENSION == 3)
        maxPos = 7;
    else if (DIMENSION == 2)
        maxPos = 5;
    else
        maxPos = 3;

    if (interface && antiTrapping)
    {
        //Antitrapping Calculations
        for (phase = 0; phase < NUMPHASES-1; phase++)
        {
            double A1 = sqrt(2.0*kappaPhi[phase*NUMPHASES + NUMPHASES-1]/theta_ij[phase*NUMPHASES + NUMPHASES-1]);

            for (component = 0; component < NUMCOMPONENTS-1; component++)
            {
                alpha[phase][component][0] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[1][1][1]] - phaseComp[component*NUMPHASES + phase][index[1][1][1]]);

                alpha[phase][component][1] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[2][1][1]] - phaseComp[component*NUMPHASES + phase][index[1][1][1]]);
                alpha[phase][component][2] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[0][1][1]] - phaseComp[component*NUMPHASES + phase][index[0][1][1]]);

                if (DIMENSION == 2)
                {
                    alpha[phase][component][3] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[1][2][1]] - phaseComp[component*NUMPHASES + phase][index[1][2][1]]);
                    alpha[phase][component][4] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[1][0][1]] - phaseComp[component*NUMPHASES + phase][index[1][0][1]]);
                }
                else if (DIMENSION == 3)
                {
                    alpha[phase][component][3] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[1][2][1]] - phaseComp[component*NUMPHASES + phase][index[1][2][1]]);
                    alpha[phase][component][4] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[1][0][1]] - phaseComp[component*NUMPHASES + phase][index[1][0][1]]);

                    alpha[phase][component][5] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[1][1][2]] - phaseComp[component*NUMPHASES + phase][index[1][1][2]]);
                    alpha[phase][component][6] = A1*(phaseComp[component*NUMPHASES + NUMPHASES-1][index[1][1][0]] - phaseComp[component*NUMPHASES + phase][index[1][1][0]]);
                }
            }

            dphidt[phase][0] = (phiNew[phase][index[1][1][1]] - phi[phase][index[1][1][1]])/DELTA_t;

            dphidt[phase][1] = (phiNew[phase][index[2][1][1]] - phi[phase][index[2][1][1]])/DELTA_t;
            dphidt[phase][2] = (phiNew[phase][index[0][1][1]] - phi[phase][index[0][1][1]])/DELTA_t;

            if (DIMENSION == 2)
            {
                dphidt[phase][3] = (phiNew[phase][index[1][2][1]] - phi[phase][index[1][2][1]])/DELTA_t;
                dphidt[phase][4] = (phiNew[phase][index[1][0][1]] - phi[phase][index[1][0][1]])/DELTA_t;
            }
            else if (DIMENSION == 3)
            {
                dphidt[phase][3] = (phiNew[phase][index[1][2][1]] - phi[phase][index[1][2][1]])/DELTA_t;
                dphidt[phase][4] = (phiNew[phase][index[1][0][1]] - phi[phase][index[1][0][1]])/DELTA_t;

                dphidt[phase][5] = (phiNew[phase][index[1][1][2]] - phi[phase][index[1][1][2]])/DELTA_t;
                dphidt[phase][6] = (phiNew[phase][index[1][1][0]] - phi[phase][index[1][1][0]])/DELTA_t;
            }
        }

        for (phase = 0; phase < NUMPHASES; phase++)
        {
            gradx_phi[phase][0] = (phi[phase][index[2][1][1]] - phi[phase][index[0][1][1]])/(2.0*DELTA_X);

            if (DIMENSION == 2)
            {
                gradx_phi[phase][1] = (phi[phase][index[2][2][1]] - phi[phase][index[0][2][1]])/(2.0*DELTA_X);
                gradx_phi[phase][2] = (phi[phase][index[2][0][1]] - phi[phase][index[0][0][1]])/(2.0*DELTA_X);

                grady_phi[phase][0] = (phi[phase][index[1][2][1]] - phi[phase][index[1][0][1]])/(2.0*DELTA_Y);
                grady_phi[phase][1] = (phi[phase][index[2][2][1]] - phi[phase][index[2][0][1]])/(2.0*DELTA_Y);
                grady_phi[phase][2] = (phi[phase][index[0][2][1]] - phi[phase][index[0][0][1]])/(2.0*DELTA_Y);
            }
            else if (DIMENSION == 3)
            {
                gradx_phi[phase][1] = (phi[phase][index[2][2][1]] - phi[phase][index[0][2][1]])/(2.0*DELTA_X);
                gradx_phi[phase][2] = (phi[phase][index[2][0][1]] - phi[phase][index[0][0][1]])/(2.0*DELTA_X);
                gradx_phi[phase][3] = (phi[phase][index[2][1][2]] - phi[phase][index[0][1][2]])/(2.0*DELTA_X);
                gradx_phi[phase][4] = (phi[phase][index[2][1][0]] - phi[phase][index[0][1][0]])/(2.0*DELTA_X);

                grady_phi[phase][0] = (phi[phase][index[1][2][1]] - phi[phase][index[1][0][1]])/(2.0*DELTA_Y);
                grady_phi[phase][1] = (phi[phase][index[2][2][1]] - phi[phase][index[2][0][1]])/(2.0*DELTA_Y);
                grady_phi[phase][2] = (phi[phase][index[0][2][1]] - phi[phase][index[0][0][1]])/(2.0*DELTA_Y);
                grady_phi[phase][3] = (phi[phase][index[1][2][2]] - phi[phase][index[1][0][2]])/(2.0*DELTA_Y);
                grady_phi[phase][4] = (phi[phase][index[1][2][0]] - phi[phase][index[1][0][0]])/(2.0*DELTA_Y);

                gradz_phi[phase][0] = (phi[phase][index[1][1][2]] - phi[phase][index[1][1][0]])/(2.0*DELTA_Z);
                gradz_phi[phase][1] = (phi[phase][index[2][1][2]] - phi[phase][index[2][1][0]])/(2.0*DELTA_Z);
                gradz_phi[phase][2] = (phi[phase][index[0][1][2]] - phi[phase][index[0][1][0]])/(2.0*DELTA_Z);
                gradz_phi[phase][3] = (phi[phase][index[1][2][2]] - phi[phase][index[1][2][0]])/(2.0*DELTA_Z);
                gradz_phi[phase][4] = (phi[phase][index[1][0][2]] - phi[phase][index[1][0][0]])/(2.0*DELTA_Z);
            }
        }

        /*
            * 0 -> central node
            * 1 -> (i+0.5, j, k)
            * 2 -> (i-0.5, j, k)
            * 3 -> (i, j+0.5, k)
            * 4 -> (i, j-0.5, k)
            * 5 -> (i, j, k+0.5)
            * 6 -> (i, j, k-0.5)
            */

        for (phase = 0; phase < NUMPHASES; phase++)
        {
            phix[phase][0] = gradx_phi[phase][0];
            phix[phase][1] = (phi[phase][index[2][1][1]] - phi[phase][index[1][1][1]])/(DELTA_X);
            phix[phase][2] = (phi[phase][index[1][1][1]] - phi[phase][index[0][1][1]])/(DELTA_X);

            if (DIMENSION == 2)
            {
                phix[phase][3] = (gradx_phi[phase][0] + gradx_phi[phase][1])/2.0;
                phix[phase][4] = (gradx_phi[phase][0] + gradx_phi[phase][2])/2.0;
            }
            else if (DIMENSION == 3)
            {
                phix[phase][3] = (gradx_phi[phase][0] + gradx_phi[phase][1])/2.0;
                phix[phase][4] = (gradx_phi[phase][0] + gradx_phi[phase][2])/2.0;
                phix[phase][5] = (gradx_phi[phase][0] + gradx_phi[phase][3])/2.0;
                phix[phase][6] = (gradx_phi[phase][0] + gradx_phi[phase][4])/2.0;
            }

            if (DIMENSION >= 2)
            {
                phiy[phase][0] = grady_phi[phase][0];
                phiy[phase][1] = (grady_phi[phase][0] + grady_phi[phase][1])/2.0;
                phiy[phase][2] = (grady_phi[phase][0] + grady_phi[phase][2])/2.0;
                phiy[phase][3] = (phi[phase][index[1][2][1]] - phi[phase][index[1][1][1]])/(DELTA_Y);
                phiy[phase][4] = (phi[phase][index[1][1][1]] - phi[phase][index[1][0][1]])/(DELTA_Y);

                if (DIMENSION ==  3)
                {
                    phiy[phase][5] = (grady_phi[phase][0] + grady_phi[phase][3])/2.0;
                    phiy[phase][6] = (grady_phi[phase][0] + grady_phi[phase][4])/2.0;

                    phiz[phase][0] = gradz_phi[phase][0];
                    phiz[phase][1] = (gradz_phi[phase][0] + gradz_phi[phase][1])/2.0;
                    phiz[phase][2] = (gradz_phi[phase][0] + gradz_phi[phase][2])/2.0;
                    phiz[phase][3] = (gradz_phi[phase][0] + gradz_phi[phase][3])/2.0;
                    phiz[phase][4] = (gradz_phi[phase][0] + gradz_phi[phase][4])/2.0;
                    phiz[phase][5] = (phi[phase][index[1][1][2]] - phi[phase][index[1][1][1]])/(DELTA_Z);
                    phiz[phase][6] = (phi[phase][index[1][1][1]] - phi[phase][index[1][1][0]])/(DELTA_Z);
                }
            }
        }

        for (phase = 0; phase < NUMPHASES-1; phase++)
        {
            for (component = 0; component < NUMCOMPONENTS-1; component++)
            {
                alphidot[phase][component][1] = ((alpha[phase][component][0]*dphidt[phase][0]) + (alpha[phase][component][1]*dphidt[phase][1]))/2.0;
                alphidot[phase][component][2] = ((alpha[phase][component][0]*dphidt[phase][0]) + (alpha[phase][component][2]*dphidt[phase][2]))/2.0;

                if (DIMENSION == 2)
                {
                    alphidot[phase][component][3] = ((alpha[phase][component][0]*dphidt[phase][0]) + (alpha[phase][component][3]*dphidt[phase][3]))/2.0;
                    alphidot[phase][component][4] = ((alpha[phase][component][0]*dphidt[phase][0]) + (alpha[phase][component][4]*dphidt[phase][4]))/2.0;
                }
                else if (DIMENSION == 3)
                {
                    alphidot[phase][component][3] = ((alpha[phase][component][0]*dphidt[phase][0]) + (alpha[phase][component][3]*dphidt[phase][3]))/2.0;
                    alphidot[phase][component][4] = ((alpha[phase][component][0]*dphidt[phase][0]) + (alpha[phase][component][4]*dphidt[phase][4]))/2.0;

                    alphidot[phase][component][5] = ((alpha[phase][component][0]*dphidt[phase][0]) + (alpha[phase][component][5]*dphidt[phase][5]))/2.0;
                    alphidot[phase][component][6] = ((alpha[phase][component][0]*dphidt[phase][0]) + (alpha[phase][component][6]*dphidt[phase][6]))/2.0;
                }
            }
        }

        for (phase = 0; phase < NUMPHASES; phase++)
        {
            for (long iter = 0; iter < maxPos; iter++)
            {
                modgradphi[phase][iter] = phix[phase][iter]*phix[phase][iter];
                if (DIMENSION == 2)
                {
                    modgradphi[phase][iter] += phiy[phase][iter]*phiy[phase][iter];
                }
                else if (DIMENSION == 3)
                {
                    modgradphi[phase][iter] += phiy[phase][iter]*phiy[phase][iter];
                    modgradphi[phase][iter] += phiz[phase][iter]*phiz[phase][iter];
                }

                modgradphi[phase][iter] = sqrt(modgradphi[phase][iter]);
            }
        }

        for (phase = 0; phase < NUMPHASES-1; phase++)
        {
            for (long iter = 0; iter < maxPos; iter++)
            {
                scalprodct[phase][iter] = -1.0*(phix[phase][iter]*phix[NUMPHASES-1][iter] + phiy[phase][iter]*phiy[NUMPHASES-1][iter] + phiz[phase][iter]*phiz[NUMPHASES-1][iter]);

                if (modgradphi[NUMPHASES-1][iter] > 0.0)
                {
                    scalprodct[phase][iter] /= (modgradphi[phase][iter]*modgradphi[NUMPHASES-1][iter]);
                }
            }
        }

        for (phase = 0; phase < NUMPHASES-1; phase++)
        {
            for (component = 0; component < NUMCOMPONENTS-1; component++)
            {
                double diffLocal = 1.0 - diffusivity[(component + phase*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + component]/diffusivity[(component + (NUMPHASES-1)*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + component];

                jat[phase][component][1] = (alphidot[phase][component][1]*phix[phase][1]/modgradphi[phase][1])*diffLocal*hpc::math::fabs(scalprodct[phase][1]);
                jat[phase][component][2] = (alphidot[phase][component][2]*phix[phase][2]/modgradphi[phase][2])*diffLocal*hpc::math::fabs(scalprodct[phase][2]);

                if (DIMENSION == 2)
                {
                    jat[phase][component][3] = (alphidot[phase][component][3]*phiy[phase][3]/modgradphi[phase][3])*diffLocal*hpc::math::fabs(scalprodct[phase][3]);
                    jat[phase][component][4] = (alphidot[phase][component][4]*phiy[phase][4]/modgradphi[phase][4])*diffLocal*hpc::math::fabs(scalprodct[phase][4]);
                }
                else if (DIMENSION == 3)
                {
                    jat[phase][component][3] = ((alphidot[phase][component][3]*phiy[phase][3])/(modgradphi[phase][3]))*diffLocal*hpc::math::fabs(scalprodct[phase][3]);
                    jat[phase][component][4] = ((alphidot[phase][component][4]*phiy[phase][4])/(modgradphi[phase][4]))*diffLocal*hpc::math::fabs(scalprodct[phase][4]);

                    jat[phase][component][5] = ((alphidot[phase][component][5]*phiz[phase][5])/(modgradphi[phase][5]))*diffLocal*hpc::math::fabs(scalprodct[phase][5]);
                    jat[phase][component][6] = ((alphidot[phase][component][6]*phiz[phase][6])/(modgradphi[phase][6]))*diffLocal*hpc::math::fabs(scalprodct[phase][6]);
                }
            }
        }

        for (phase = 0; phase < NUMPHASES-1; phase++)
        {
            for (component = 0; component < NUMCOMPONENTS-1; component++)
            {
                for (long iter = 0; iter < maxPos; iter++)
                {
                    if (modgradphi[phase][iter] == 0.0)
                    {
                        jat[phase][component][iter] = 0.0;
                    }
                }
            }
        }

        for (phase = 0; phase < NUMPHASES-1; phase++)
        {
            for (component = 0; component < NUMCOMPONENTS-1; component++)
            {
                jatc[phase][component] = (jat[phase][component][1] - jat[phase][component][2])/DELTA_X;
                if (DIMENSION >= 2)
                    jatc[phase][component] += (jat[phase][component][3] - jat[phase][component][4])/DELTA_Y;
                if (DIMENSION == 3)
                    jatc[phase][component] += (jat[phase][component][5] - jat[phase][component][6])/DELTA_Z;
            }
        }

        for (component = 0; component < NUMCOMPONENTS-1; component++)
        {
            for (phase = 0; phase < NUMPHASES-1; phase++)
            {
                jatr[component] += jatc[phase][component];
            }
        }
    }
    else
    {
        for (component = 0; component < NUMCOMPONENTS-1; component++)
        {
            jatr[component] = 0.0;
        }
    }

    for (component = 0; component < NUMCOMPONENTS-1; component++)
    {
        J_xp = 0.0;
        J_xm = 0.0;
        J_yp = 0.0;
        J_ym = 0.0;
        J_zp = 0.0;
        J_zm = 0.0;

        for (component2 = 0; component2 < NUMCOMPONENTS-1; component2++)
        {
            effMobility[0] = 0.0;
            effMobility[1] = 0.0;
            effMobility[2] = 0.0;
            effMobility[3] = 0.0;
            effMobility[4] = 0.0;
            effMobility[5] = 0.0;
            effMobility[6] = 0.0;

            for (phase = 0; phase < NUMPHASES; phase++)
            {
                mobilityLocal = mobility[(component2 + phase*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + component];

                if (phi[phase][index[1][1][1]] > 0.999)
                    effMobility[0] = mobilityLocal;
                else if (phi[phase][index[1][1][1]] > 0.001)
                    effMobility[0] += mobilityLocal*calcInterp5th(phi, phase, index[1][1][1], NUMPHASES);

                if (phi[phase][index[2][1][1]] > 0.999)
                    effMobility[1] = mobilityLocal;
                else if (phi[phase][index[2][1][1]] > 0.001)
                    effMobility[1] += mobilityLocal*calcInterp5th(phi, phase, index[2][1][1], NUMPHASES);

                if (phi[phase][index[0][1][1]] > 0.999)
                    effMobility[2] = mobilityLocal;
                else if (phi[phase][index[0][1][1]] > 0.001)
                    effMobility[2] += mobilityLocal*calcInterp5th(phi, phase, index[0][1][1], NUMPHASES);

                if (DIMENSION == 2)
                {
                    if (phi[phase][index[1][2][1]] > 0.999)
                        effMobility[3] = mobilityLocal;
                    else if (phi[phase][index[1][2][1]] > 0.001)
                        effMobility[3] += mobilityLocal*calcInterp5th(phi, phase, index[1][2][1], NUMPHASES);

                    if (phi[phase][index[1][0][1]] > 0.999)
                        effMobility[4] = mobilityLocal;
                    else if (phi[phase][index[1][0][1]] > 0.001)
                        effMobility[4] += mobilityLocal*calcInterp5th(phi, phase, index[1][0][1], NUMPHASES);
                }
                else if (DIMENSION == 3)
                {
                    if (phi[phase][index[1][2][1]] > 0.999)
                        effMobility[3] = mobilityLocal;
                    else if (phi[phase][index[1][2][1]] > 0.001)
                        effMobility[3] += mobilityLocal*calcInterp5th(phi, phase, index[1][2][1], NUMPHASES);

                    if (phi[phase][index[1][0][1]] > 0.999)
                        effMobility[4] = mobilityLocal;
                    else if (phi[phase][index[1][0][1]] > 0.001)
                        effMobility[4] += mobilityLocal*calcInterp5th(phi, phase, index[1][0][1], NUMPHASES);

                    if (phi[phase][index[1][1][2]] > 0.999)
                        effMobility[5] = mobilityLocal;
                    else if (phi[phase][index[1][1][2]] > 0.001)
                        effMobility[5] += mobilityLocal*calcInterp5th(phi, phase, index[1][1][2], NUMPHASES);

                    if (phi[phase][index[1][1][0]] > 0.999)
                        effMobility[6] = mobilityLocal;
                    else if (phi[phase][index[1][1][0]] > 0.001)
                        effMobility[6] += mobilityLocal*calcInterp5th(phi, phase, index[1][1][0], NUMPHASES);
                }
            }

            mu[0] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[1][1][1], NUMPHASES, NUMCOMPONENTS);

            mu[1] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[2][1][1], NUMPHASES, NUMCOMPONENTS);
            mu[2] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[0][1][1], NUMPHASES, NUMCOMPONENTS);

            if (DIMENSION == 2)
            {
                mu[3] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[1][2][1], NUMPHASES, NUMCOMPONENTS);
                mu[4] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[1][0][1], NUMPHASES, NUMCOMPONENTS);
            }
            else if (DIMENSION == 3)
            {
                mu[3] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[1][2][1], NUMPHASES, NUMCOMPONENTS);
                mu[4] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[1][0][1], NUMPHASES, NUMCOMPONENTS);

                mu[5] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[1][1][2], NUMPHASES, NUMCOMPONENTS);
                mu[6] = calcDiffusionPotential(phaseComp, NUMPHASES-1, component2, F0_A, F0_B, index[1][1][0], NUMPHASES, NUMCOMPONENTS);
            }

            /*
                * Calculate flux by averaging effective mobility at the face centres, ...
                * and using the difference in diffusion potential between nearest point to the face centre and cell centre
                */

            J_xp += ((effMobility[1] + effMobility[0])/2.0)*(mu[1] - mu[0])/DELTA_X;
            J_xm += ((effMobility[0] + effMobility[2])/2.0)*(mu[0] - mu[2])/DELTA_X;

            if (DIMENSION == 2)
            {
                J_yp += ((effMobility[3] + effMobility[0])/2.0)*(mu[3] - mu[0])/DELTA_Y;
                J_ym += ((effMobility[0] + effMobility[4])/2.0)*(mu[0] - mu[4])/DELTA_Y;

                J_zp = J_zm = 0.0;
            }
            else if (DIMENSION == 3)
            {
                J_yp += ((effMobility[3] + effMobility[0])/2.0)*(mu[3] - mu[0])/DELTA_Y;
                J_ym += ((effMobility[0] + effMobility[4])/2.0)*(mu[0] - mu[4])/DELTA_Y;

                J_zp += ((effMobility[5] + effMobility[0])/2.0)*(mu[5] - mu[0])/DELTA_Z;
                J_zm += ((effMobility[0] + effMobility[6])/2.0)*(mu[0] - mu[6])/DELTA_Z;
            }
        }

        compNew[component][index[1][1][1]] = comp[component][index[1][1][1]] + DELTA_t*((J_xp - J_xm)/DELTA_X + (J_yp - J_ym)/DELTA_Y + (J_zp - J_zm)/DELTA_Z + jatr[component]);
    }
    
    }


}

}