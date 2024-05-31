#include<map>
#include<string>
#include<vector>
#include<regex>
#include <chrono>
#include <thread>

// the defines are all here
#define MICROSIM_MAX_NUM_PHASES 3 
#define MICROSIM_MAX_NUM_COMPS  3 
#define MICROSIM_MAX_NUM_PHASE_COMP 6 


// include the modern hpc kit
#include "founder.gpp.cpp"
#include "fillers.hpp"
#include "io.gpp.cpp"
#include "utility.gpp.cpp"

// the hpc header that will be changed accordingly
#include "hpc_dynamic.mpi.sycl.cpp"

// other headers
#include "hpc_comm.cpp"
#include "microsim.gpp.cpp"

#include "thermo.gsl.cpp"

// include the old microsim headers
#include "structures_old.hpp"

// old new binder functions and modified ones
#include "microsim_fillers_old.cpp"
#include "microsim_old2new.cpp"
#include "microsim_read_boundary_conditions.cpp"
#include "microsim_print_old_structs.cpp"

// include old kernels
#include "smooth_old.hpp"
#include "calcPhaseComp_old.hpp"
#include "computeDrivingForce_old.hpp"
#include "updateComposition_old.hpp"
#include "updatePhi_old.hpp"
#include "boundary_old.hpp"
#include "utility_kernels_old.hpp"
