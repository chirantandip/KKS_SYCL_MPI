#include <iostream>
#include <iomanip>

#include "structures_old.hpp"
#include "io.hpp"


namespace MicroSim_old{

void print(const domainInfo& info, std::ostream& os)
{
    os << "\n### Microsim_old::domainInfo";
    os <<     "\n- MESH_X = " << info.MESH_X << ";";
    os <<     "\n- MESH_Y = " << info.MESH_Y << ";";
    os <<     "\n- MESH_Z = " << info.MESH_Z << ";";
    os <<     "\n- numCells = " << info.numCells << ";";
    os <<     "\n- DELTA_X = " << info.DELTA_X << ";";
    os <<     "\n- DELTA_Y = " << info.DELTA_Y << ";";
    os <<     "\n- DELTA_Z = " << info.DELTA_Z << ";";
    os <<     "\n- DIMENSION = " << info.DIMENSION << ";";
    os <<     "\n- numPhases = " << info.numPhases << ";";
    os <<     "\n- numComponents = " << info.numComponents << ";";
    os << "\n- phase names and others are not displayed here, check from simparams new";
    os.flush();
}

void print(const controls& ctrl, std::ostream& os) {
    os << "\n### Controls parameters";
    os <<     "\n- numworkers = " << ctrl.numworkers << ";";
    os <<     "\n- DELTA_t = " << ctrl.DELTA_t << ";";
    os <<     "\n- startTime = " << ctrl.startTime << ";";
    os <<     "\n- count = " << ctrl.count << ";";
    os <<     "\n- numSteps = " << ctrl.numSteps << ";";
    os <<     "\n- saveInterval = " << ctrl.saveInterval << ";";
    os <<     "\n- trackProgress = " << ctrl.trackProgress << ";";
    os <<     "\n- restart = " << ctrl.restart << ";";
    os <<     "\n- nsmooth = " << ctrl.nsmooth << ";";
    os <<     "\n- padding = " << ctrl.padding << ";";
    os <<     "\n- FUNCTION_F = " << ctrl.FUNCTION_F << ";";
    os <<     "\n- multiphase = " << ctrl.multiphase << ";";
    os <<     "\n- writeFormat = " << ctrl.writeFormat << ";";
    os <<     "\n- writeHDF5 = " << ctrl.writeHDF5 << ";";
    os <<     "\n- FUNCTION_ANISOTROPY = " << ctrl.FUNCTION_ANISOTROPY << ";";
    os <<     "\n- FOLD = " << ctrl.FOLD << ";";
    os <<     "\n- ANISOTROPY = " << ctrl.ANISOTROPY << ";";
    os <<     "\n- ANISOTROPY_GRADIENT = " << ctrl.ANISOTROPY_GRADIENT << ";";
    os <<     "\n- Rth_phase = " << ctrl.Rth_phase << ";";
    os <<     "\n- ISOTHERMAL = " << ctrl.ISOTHERMAL << ";";
    os <<     "\n- dTdt = " << ctrl.dTdt << ";";
    os <<     "\n- T_update = " << ctrl.T_update << ";";
    os <<     "\n- antiTrapping = " << ctrl.antiTrapping << ";";
    os <<     "\n- ELASTICITY = " << ctrl.ELASTICITY << ";";
    os.flush();
    // Note: Not printing boundary and eigenSwitch as they are pointers.
}
void print(const simParameters& params, unsigned int np, unsigned int nc, std::ostream& os) {
    os << "\n### SimParameters Information";
    os << "\n#### constants";
    os <<     "\n- ISOTHERMAL = " << params.ISOTHERMAL << ";";
    os <<     "\n- alpha = " << params.alpha << ";";
    os <<     "\n- epsilon = " << params.epsilon << ";";
    os <<     "\n- R = " << params.R << ";";
    os <<     "\n- molarVolume = " << params.molarVolume << ";";
    os <<     "\n- T = " << params.T << ";";
    os <<     "\n- Teq = " << params.Teq << ";";
    os <<     "\n- Tfill = " << params.Tfill << ";";
    os <<     "\n- tilt_angle = " << params.tilt_angle << ";";
    os <<     "\n- Rtheta = " << params.Rtheta << ";";
    os <<     "\n- SEED = " << params.SEED << ";";

    os << "\n#### arrays" ;
    os << "\n- gamma_dev = " ;
    io::print_array(params.gamma_dev, np*np, os) ;
    os << "\n- diffusivity_dev = " ;
    io::print_array(params.diffusivity_dev, np*(nc-1)*(nc-1), os) ;
    os << "\n- mobility_dev = " ;
    io::print_array(params.mobility_dev, np*(nc-1)*(nc-1), os) ;
    os << "\n- relax_coeff_dev = " ;
    io::print_array(params.relax_coeff_dev, np*np, os) ;
    os << "\n- ceq_dev = " ;
    io::print_array(params.ceq_dev, np*np*(nc-1), os) ;
    os << "\n- cfill_dev = " ;
    io::print_array(params.cfill_dev, np*np*(nc-1), os);
    os << "\n- cguess_dev = " ;
    io::print_array(params.cguess_dev, np*np*(nc-1), os);
    os << "\n- F0_A_dev = ";
    io::print_array(params.F0_A_dev, np*(nc-1)*(nc-1), os);
    os << "\n- F0_B_dev = ";
    io::print_array(params.F0_B_dev, np*(nc-1), os);
    os << "\n- F0_Beq_dev = ";
    io::print_array(params.F0_Beq_dev, np*(nc-1), os);
    os << "\n- F0_C_dev = ";
    io::print_array(params.F0_C_dev, np, os);
    os << "\n- theta_i_dev = ";
    io::print_array(params.theta_i_dev, np, os);
    os << "\n- theta_ij_dev = ";
    io::print_array(params.theta_ij_dev, np*np, os);
    os << "\n- theta_ijk_dev = ";
    io::print_array(params.theta_ijk_dev, np*np*np, os);
    os << "\n- dab_dev = ";
    io::print_array(params.dab_dev, np*np, os);
    os << "\n- Rotation_matrix_dev = ";
    io::print_array(params.Rotation_matrix_dev, np*np*3*3, os);
    os << "\n- Inv_Rotation_matrix_dev = ";
    io::print_array(params.Inv_Rotation_matrix_dev, np*np*3*3, os);
    os << "\n- kappaPhi_dev = ";
    io::print_array(params.kappaPhi_dev, np*np, os) ;
    os.flush() ;
}


}