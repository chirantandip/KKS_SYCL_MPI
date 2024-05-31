#pragma once

#include "utilityFunctions_old.hpp"
#include "structures_old.hpp"
#include "matrix_old.hpp"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_spline.h>


namespace MicroSim_old{
    
template<typename dt_floating>
dt_floating calcPhaseEnergy(dt_floating **phaseComp, long phase, dt_floating *F0_A, dt_floating *F0_B, dt_floating *F0_C, long idx, long NUMPHASES, long NUMCOMPONENTS)
{

    // Constant C_{phase}
    dt_floating ans = F0_C[phase];

    long index1, index2;

    for (long component1 = 0; component1 < NUMCOMPONENTS-1; component1++)
    {
        index1 = component1*NUMPHASES + phase;

        // Linear terms of the parabolic free energy
        ans += F0_B[component1 + phase*(NUMCOMPONENTS-1)]*phaseComp[index1][idx];

        for (long component2 = 0; component2 <= component1; component2++)
        {
            index2 = component2*NUMPHASES + phase;

            // Quadratic terms
            ans += F0_A[(component1 + phase*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + component2]*phaseComp[index1][idx]*phaseComp[index2][idx];
        }
    }
    
    return ans;
}

template<typename dt_floating>
dt_floating calcDiffusionPotential(dt_floating **phaseComp, long phase, long component, dt_floating *F0_A, dt_floating *F0_B, long idx, long NUMPHASES, long NUMCOMPONENTS) {

    // Derivative of A_{component, component}^{phase}*c_{component}^{phase}*c_{component}^{phase}
    // Rest of the quadratic terms are mixed
    dt_floating ans = 2.0*F0_A[(component + phase*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1) + component]*phaseComp[(phase + component*NUMPHASES)][idx];

    for (long i = 0; i < NUMCOMPONENTS-1; i++)
    {

        // Derivative of A_{component, i}^{phase}*c_{component}^{phase}*c_{i}^{phase}
        if (i != component)
        {
            ans += F0_A[(component + phase*(NUMCOMPONENTS-1))*(NUMCOMPONENTS-1)+i]*phaseComp[(phase + i*NUMPHASES)][idx];
        }
    }

    // Derivative of linear terms
    ans += F0_B[component + phase*(NUMCOMPONENTS-1)];

    return ans;
}

}