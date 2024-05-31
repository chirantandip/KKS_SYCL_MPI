#include "microsim_old2new.hpp"
#include "utilityFunctions_old.hpp"

#include <string>
#include <cstring>
#include <iomanip>
#include <string.h>

template <typename DTYPE>
static void populate_matrix_new(MicroSim::InputArray<DTYPE>& mat, std::multimap<std::string, std::vector<std::string>> &inMap, size_t size, std::ostream &os) ;

template <typename DTYPE>
static void populate_diffusivity_matrix_new(MicroSim::InputArray<DTYPE>& diff, std::multimap<std::string, std::vector<std::string>> &inMap, size_t np, size_t nc, std::ostream &os) ;

template <typename DTYPE>
static void populate_thermodynamic_matrix_new(MicroSim::InputArray<DTYPE>& mat, std::multimap<std::string, std::vector<std::string>> &inMap, size_t np, size_t nc, std::ostream &os) ;

template <typename DTYPE>
static void populate_rotation_matrix_new(MicroSim::InputArray<DTYPE>& info, MicroSim::InputArray<DTYPE>& mat, MicroSim::InputArray<DTYPE>& invRotMat, std::multimap<std::string, std::vector<std::string>> &inMap,  unsigned long np, std::ostream &os) ;

template <typename DTYPE>
static void populate_A_matrix_new(MicroSim::InputArray<DTYPE> &mat, std::multimap<std::string, std::vector<std::string>> &inMap, size_t nc, std::ostream &os) ;

template <typename DTYPE>
static void populate_matrix3M_new(MicroSim::InputArray<DTYPE> &mat, std::multimap<std::string, std::vector<std::string>> &inMap, size_t np, std::ostream &os);

namespace MicroSim_old{

template<typename data_type>
void get_simparams_from_microsim_inpmap(MicroSim::SimulationParameters<data_type>& sim, std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream &os)
{
    os << "\n### get_sim_params_from_microsim_inpmap";
    // initialize all variables
    sim.num_comp.init(   inMap, os) ;
    sim.num_phase.init(  inMap, os) ;
    sim.phase_names.init(inMap, os) ;
    sim.comp_names.init( inMap, os) ;

    os.flush() ;
    sim.deltaZ.init(inMap, os);
    sim.deltaY.init(inMap, os);
    sim.deltaX.init(inMap, os);
    sim.deltat.init(inMap, os);
    os.flush() ;
    sim.alpha.init(inMap, os);
    sim.epsilon.init(inMap, os) ;
    sim.gas_const_R.init(inMap, os) ;
    sim.molar_volume.init(inMap, os) ;
    os.flush() ;
    sim.temperature.init(inMap, os);
    sim.temperature_eq.init(inMap, os);
    sim.temperature_fill.init(inMap, os);
    os.flush() ;

    //sim.A.init(inMap, os);
    //os.flush() ;
    // get numphases and etc to initialize 
    unsigned long np = sim.num_phase.data ;
    unsigned long nc = sim.num_comp.data ;

    // resize all the arrays
    sim.gamma.data.resize(np*np) ;
    sim.tau.data.resize(np*np) ;
    sim.relax_coeff.data.resize(np*np) ;
    sim.kappaPhi.data.resize(np*np) ;
    sim.diffusivity.data.resize(np*(nc-1)*(nc-1)) ;
    sim.mobility.data.resize(np*(nc-1)*(nc-1)) ;
    
    sim.ceq.data.resize(np*np*(nc-1));
    sim.cfill.data.resize(np*np*(nc-1));
    sim.c_guess.data.resize(np*np*(nc-1));
    sim.slopes.data.resize(np*np*np) ;
    
    //DELTA_T.data.resize(np*np) ;
    //DELTA_C.data.resize(np*(nc-1));
    
    //dcbdT.data.resize(np*np*(nc-1));
    //dbbdT.data.resize(np*(nc-1)) ;
    
    sim.theta_i.data.resize(np);
    sim.theta_ij.data.resize(np*np) ;
    sim.theta_ijk.data.resize(np*np*np) ;

    sim.F0_A.data.resize(np*(nc-1)*(nc-1)) ;
    sim.F0_B.data.resize(np*(nc-1)) ;
    sim.F0_Beq.data.resize(np*(nc-1)) ;
    sim.F0_C.data.resize(np) ;

    sim.rotation_info.init(inMap, os) ;
    sim.rotation_matrix.data.resize(np*np*3*3) ;
    sim.inverse_rotation_matrix.data.resize(np*np*3*3) ;
    sim.dab.data.resize(np*np) ;

    os << "\n- resizing done!";
    os.flush();

    // initialize the matrices and arrays
    populate_matrix_new(sim.gamma, inMap, np, os);
    populate_matrix_new(sim.tau,   inMap, np, os);
    populate_matrix_new(sim.dab,   inMap, np, os);

    populate_A_matrix_new(sim.F0_A, inMap, nc, os) ;

    populate_diffusivity_matrix_new(sim.diffusivity, inMap, np, nc, os);
    
    populate_thermodynamic_matrix_new(sim.cfill,  inMap, np, nc, os);
    populate_thermodynamic_matrix_new(sim.ceq,    inMap, np, nc, os);
    populate_thermodynamic_matrix_new(sim.c_guess,inMap, np, nc,  os);
    populate_thermodynamic_matrix_new(sim.slopes, inMap, np, nc, os);

    populate_matrix3M_new(sim.theta_ijk, inMap, np, os ) ;
    
    populate_rotation_matrix_new(sim.rotation_info, sim.rotation_matrix, sim.inverse_rotation_matrix, inMap, np, os) ;

    os << "\n### get_sim_params_from_microsim_inpmap done!";
    os.flush() ;
}

template<typename T2>
void get_old_from_new(domainInfo *dom_old, MicroSim::ControlParameters &ctrls, MicroSim::SimulationParameters<T2> &simPara)
{
    dom_old->DIMENSION = ctrls.DIMENSION.data ;

    dom_old->MESH_X = ctrls.meshX.data ;
    dom_old->MESH_Y = ctrls.meshY.data ;
    dom_old->MESH_Z = ctrls.meshZ.data ;

    dom_old->DELTA_X = simPara.deltaX.data ;
    dom_old->DELTA_Y = simPara.deltaY.data ;
    dom_old->DELTA_Z = simPara.deltaZ.data ;

    dom_old->numPhases = ctrls.num_phase.data ;
    dom_old->numComponents = ctrls.num_comp.data ;
}

template <typename T2>
void get_old_from_new(controls *ctrl_old, MicroSim::ControlParameters &ctrls, MicroSim::SimulationParameters<T2> &simPara)
{
    ctrl_old->multiphase = 1;
    ctrl_old->restart = 0;
    ctrl_old->writeHDF5 = 0;
    ctrl_old->ANISOTROPY = 0;
    ctrl_old->ANISOTROPY_GRADIENT = 0;
    ctrl_old->ELASTICITY = 0;

    ctrl_old->padding = 1 ;
    ctrl_old->numworkers = 1 ;

    ctrl_old->antiTrapping = ctrls.antitrapping.data ; // true

    ctrl_old->DELTA_t      = simPara.deltat.data ;
    ctrl_old->startTime    = ctrls.startTime.data ;
    ctrl_old->numSteps     = ctrls.totalSteps.data ;
    ctrl_old->saveInterval = ctrls.saveInterval.data ;
    // ctrl_old->trackProgress = ctrls.totalSteps.data ;
    ctrl_old->restart      = ctrls.restartTime.data ;
    ctrl_old->nsmooth      = ctrls.smoothSteps.data ;
    ctrl_old->FUNCTION_F     = ctrls.FUNCTION_F.data ;
    ctrl_old->FUNCTION_ANISOTROPY = ctrls.FUNCTION_ANISOTROPY.data ;
    ctrl_old->FOLD = ctrls.anisotropyType.data ;
}

template <typename T2>
void get_old_from_new(simParameters *sim_old, MicroSim::ControlParameters &ctrls, MicroSim::SimulationParameters<T2> &simPara)
{
    unsigned long np = simPara.num_phase.data ;
    unsigned long nc = simPara.num_comp.data ;
    
    // allocate and init necessary host parameters
    
    sim_old->ceq_host = Malloc3M(np, np, nc-1);
    sim_old->cfill_host = Malloc3M(np, np, nc-1);
    sim_old->cguess_host = Malloc3M(np, np, nc-1);
    
    unsigned long i,j,k, index ;
    for(i=0;i<np;i++){
        for(j=0;j<np;j++){
            for(k=0;k<nc-1;k++){
                index = i*np*(nc-1) + j*(nc-1) + k ;
                sim_old->ceq_host[i][j][k] = simPara.ceq.data[index] ;
                sim_old->cfill_host[i][j][k] = simPara.cfill.data[index] ;
                sim_old->cguess_host[i][j][k] = simPara.c_guess.data[index] ;
            }
        }
    }

    // device arrays
    sim_old->gamma_dev = simPara.gamma.data.data() ;
    sim_old->diffusivity_dev = simPara.diffusivity.data.data() ;
    sim_old->mobility_dev= simPara.mobility.data.data() ;
    sim_old->relax_coeff_dev = simPara.relax_coeff.data.data() ;
    sim_old->F0_A_dev = simPara.F0_A.data.data() ;
    sim_old->F0_B_dev = simPara.F0_B.data.data() ;
    sim_old->F0_Beq_dev = simPara.F0_Beq.data.data() ;
    sim_old->F0_C_dev = simPara.F0_C.data.data() ;

    sim_old->ISOTHERMAL = ctrls.isIsothermal.data ;

    sim_old->alpha = simPara.alpha.data ;
    sim_old->epsilon = simPara.epsilon.data ;
    sim_old->ceq_dev = simPara.ceq.data.data() ;
    sim_old->cfill_dev = simPara.cfill.data.data() ;
    sim_old->cguess_dev = simPara.c_guess.data.data() ;

    sim_old->R = simPara.gas_const_R.data ;
    sim_old->molarVolume = simPara.molar_volume.data ;
    sim_old->T = simPara.temperature.data ;
    sim_old->Teq = simPara.temperature_eq.data ;
    sim_old->Tfill = simPara.temperature_fill.data ;

    sim_old->theta_i_dev = simPara.theta_i.data.data() ;
    sim_old->theta_ij_dev = simPara.theta_ij.data.data() ;
    sim_old->theta_ijk_dev = simPara.theta_ijk.data.data() ;

    sim_old->dab_dev = simPara.dab.data.data() ;
    sim_old->tilt_angle = simPara.tilt_angle.data ;
    sim_old->Rtheta = simPara.Rtheta.data ;

    sim_old->Rotation_matrix_dev = simPara.rotation_matrix.data.data() ;
    sim_old->Inv_Rotation_matrix_dev = simPara.inverse_rotation_matrix.data.data() ;

    sim_old->kappaPhi_dev = simPara.kappaPhi.data.data() ;
}

void decomposeDomain(subdomainInfo *subdomain, domainInfo& simDomain, int rank, int size, std::ofstream& os)
{
    os << "\n### Domain decomposition\tstart\n";
    // Assign subdomain its rank
    subdomain->rank = rank ;
    subdomain->size = size ;
    subdomain->padding = 1 ;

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
    long ranks_cutoff = simDomain.MESH_X % size;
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

    subdomain->shiftPointer = 2*subdomain->sizeY*subdomain->sizeZ;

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

    std::cerr << "\n- proc ID " << hpc::procID << " subdomain boundary: (x: (" << subdomain->xS << ", " << subdomain->xE << "), y:(" << subdomain->yS << ", " << subdomain->yE << "), z:(" << subdomain->zS << ", " << subdomain->zE << "))\n";

    os << "- Size: (" << subdomain->sizeX << ", " << subdomain->sizeY << ", " << subdomain->sizeZ << ")\n";
    os << "- Boundary: (x: (" << subdomain->xS << ", " << subdomain->xE << "), y:(" << subdomain->yS << ", " << subdomain->yE << "), z:(" << subdomain->zS << ", " << subdomain->zE << "))\n";
    os << "- Computational Boundary: (x: (" << subdomain->xS_c << ", " << subdomain->xE_c << "), y:(" << subdomain->yS_c << ", " << subdomain->yE_c << "), z:(" << subdomain->zS_c << ", " << subdomain->zE_c << "))\n";
    os << "- Steps: (" << subdomain->xStep << ", " << subdomain->yStep << ", " << subdomain->zStep << ")\n";
    os << "- Num. Cells: " << subdomain->numCells << "\n";
    os << "- Num. Comp. Cells: " << subdomain->numCompCells << "\n";
    os << "- Shift Pointer: " << subdomain->shiftPointer << "\n";
    os.flush();
}


template<typename data_type_a, typename data_type_b >
void writeVTK_ASCII(std::string filename,  data_type_a *phi, data_type_a *comp, MicroSim::SimulationParameters<data_type_b>& simPara, subdomainInfo subdomain)
{
    FILE *fp;

    long x, y, z;
    fp = fopen(filename.c_str(), "w");

    /*
     * Metadata required for the reader to understand the data's topology and format
     */
    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Microsim_fields\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET STRUCTURED_POINTS\n");
    fprintf(fp, "DIMENSIONS %ld %ld %ld\n", subdomain.numZ, subdomain.numY, subdomain.numX);
    fprintf(fp, "ORIGIN 0 0 0\n");
    fprintf(fp, "SPACING %le %le %le\n", simPara.deltaZ.data, simPara.deltaY.data, simPara.deltaX.data);
    fprintf(fp, "POINT_DATA %ld\n", subdomain.numCells);

    for (long a = 0; a < simPara.num_phase.data; a++)
    {
        fprintf(fp, "SCALARS %s double 1\n", simPara.phase_names.data.at(a).c_str());
        fprintf(fp, "LOOKUP_TABLE default\n");

        for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
        {
            for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
            {
                for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
                {
                    fprintf(fp, "%le\n", phi[a*subdomain.numCompCells + x*subdomain.xStep + y*subdomain.yStep + z]);
                }
            }
        }

        fprintf(fp, "\n");
    }

    for (long b = 0; b < simPara.num_comp.data-1; b++)
    {
        fprintf(fp, "SCALARS %s double 1\n", simPara.comp_names.data.at(b).c_str());
        fprintf(fp, "LOOKUP_TABLE default\n");

        for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
        {
            for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
            {
                for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
                {
                    fprintf(fp, "%le\n", comp[b*subdomain.numCompCells + x*subdomain.xStep + y*subdomain.yStep + z]);
                }
            }
        }
        fprintf(fp, "\n");
    }

    fclose(fp);
}


template<typename data_type_a, typename data_type_b >
void readVTK_ASCII(data_type_a *phi, data_type_a *comp, MicroSim::SimulationParameters<data_type_b>& simPara, subdomainInfo subdomain, std::ostream& os)
{
    os << "\n### readVTK_ASCII" ;
    char temp[1000];
    long a = 0, k1 = 0, x, y, z;

    long temp_mx = 0, temp_my = 0, temp_mz = 0;

    FILE * fp = fopen(MicroSim::fill_file.c_str(), "r");


    while(fscanf(fp, "%s", temp))
    {
        if (strcmp(temp, "DIMENSIONS") == 0)
        {
            if(fscanf(fp, "%ld", &temp_mz)){;};
            if(fscanf(fp, "%ld", &temp_my)){;};
            if(fscanf(fp, "%ld", &temp_mx)){;};

            if (temp_mx != (subdomain.numX) || temp_my != (subdomain.numY) || temp_mz != (subdomain.numZ))
            {
                os   << "\n\n# **ERROR**\n DIMENTIONS MESH_X MESH_Y MESH_Z do not match!!"
                            << "\n- in `Filling File` " << MicroSim::fill_file 
                            << "\n- DIMENTIONS = " << temp_mx << " " << temp_my << " " << temp_mz 
                            << "\n- while the `Input File` has different dimentions"
                            << "\n- check `Input File` =" << MicroSim::input_file << "\n";
                ExitWithStyle(os) ;
            }else{
                os << "\n- DIMENTIONS = " << temp_mx << " " << temp_my << " " << temp_mx ;
                os.flush() ;
            }

            
        }
        else if (strcmp(temp, "SPACING") == 0)
        {
            double temp_dx = 0, temp_dy = 0, temp_dz = 0;

            if(fscanf(fp, "%le", &temp_dz)){};
            if(fscanf(fp, "%le", &temp_dy)){};
            if(fscanf(fp, "%le", &temp_dx)){};

            if (temp_dx != simPara.deltaX.data || temp_dy != simPara.deltaY.data || temp_dz != simPara.deltaZ.data)
            {
                os  << "\n\n# **ERROR**\n SPACING DX DY DZ do not match!!"
                            << "\n- in `Filling File` " << MicroSim::fill_file 
                            << "\n- SPACING = " << temp_dx << " " << temp_dy << " " << temp_dz
                            << "\n- while the `Input File` has different spacing"
                            << "\n- check `Input File` =" << MicroSim::input_file << "\n";
                ExitWithStyle(os) ;
            }else{
                os << "\n- SPACING = " << temp_dx << " " << temp_dy << " " << temp_dz ;
            }
            
        }
        else if (strcmp(temp, "default") == 0 && a < simPara.num_phase.data)
        {
            for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
            {
                for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
                {
                    for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
                    {
                        fscanf(fp, "%le", &phi[a*subdomain.numCompCells + x*subdomain.xStep + y*subdomain.yStep + z]);
                    }
                }
            }
            os << "\n- reading phase " << a ;
            os.flush() ;
            a++;

        }
        else if (strcmp(temp, "default") == 0 && k1 < simPara.num_comp.data-1 && a >= simPara.num_phase.data)
        {
            for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
            {
                for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
                {
                    for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
                    {
                        fscanf(fp, "%le", &comp[k1*subdomain.numCompCells + x*subdomain.xStep + y*subdomain.yStep + z]);
                    }
                }
            }

            os << "\n- reading composition " << k1 ;
            os.flush() ;
            k1++;
        }else if ( k1 == simPara.num_comp.data-1 ){
            os << "\n- done!" ; 
            os.flush() ;
            break;
        }
    }
}

}// end of namespace



/// static functions

template <typename DTYPE>
void populate_matrix_new(MicroSim::InputArray<DTYPE>& mat, std::multimap<std::string, std::vector<std::string>> &inMap, size_t size, std::ostream &os)
{
    mat.data.resize(size*size) ;
    std::fill(mat.data.begin(), mat.data.end(), 0);
    auto range = inMap.equal_range(mat.name);
    std::size_t i, j, k ;
    os << "\n- populate_matrix_new `" << mat.name ;
    os.flush() ;

    for (auto it = range.first; it != range.second; ++it) {    
        os << "\n- *found!* : " << it->second.size() << " elements" ;
        os.flush() ;

        k = 0;
        for(i = 0; i < size; i++){
            for (j = i+1; j < size; j++){
                os << "\n- ["<< i << "]["<< j<< "] = ";
                os.flush() ;

                mat.data[i*size + i] = 0.0;
                mat.data[i*size + j] = std::stod(it->second[k]);
                mat.data[j*size + i] = mat.data[i*size + j];
                os << it->second.at(k) << " ;";

                k++;

                if( k >= it->second.size() ){
                    os.flush();
                    return ;
                }                
            }
        }
        os.flush();
    }
    
}

template <typename DTYPE>
void populate_diffusivity_matrix_new(MicroSim::InputArray<DTYPE>& diff, std::multimap<std::string, std::vector<std::string>> &inMap, size_t np, size_t nc, std::ostream &os)
{
    diff.data.resize(np*(nc-1)*(nc-1));
    std::fill(diff.data.begin(), diff.data.end(), 0);
    auto range = inMap.equal_range(diff.name) ;
    std::size_t is_diagonal = 0 , i, j, l, phase;
    os << "\n- populate_diffusivity_matrix_new `" << diff.name << "`";
    os.flush() ;
    for (auto it = range.first; it != range.second; ++it) {
        os << "\n- *found!* : " ;
        os << it->second.size() << " elements" ;
        os.flush() ;

        is_diagonal = std::stoi(it->second[0]) ;
        if(is_diagonal == 1 ){
            os << " is diagonal " ;
            l = 1;
            for(i = 0 ; i < nc-1; i++){
                phase = std::stoi(it->second[1]);
                diff.data[phase*(nc-1)*(nc-1) + i*(nc-1) + i] = std::stold(it->second[1+l]);
                l++;
            }
            for(i=0; i < nc-1; i++) {
                for (j=i+1; j < nc-1; j++) {
                    diff.data[phase*(nc-1)*(nc-1) + i*(nc-1) + j] = 0.0;
                    diff.data[phase*(nc-1)*(nc-1) + j*(nc-1) + i] = 0.0;
                    l++;
                }
            }
        }else{
            os << " is **not** diagonal " ;
            l = 1 ;
            for(i=0; i < nc-1; i++) {
                phase = std::stoi(it->second[1]);
                diff.data[phase*(nc-1)*(nc-1) + i*(nc-1) + i] = std::stod(it->second[1+l]);
                l++;
            }
            for( i = 0; i < nc-1; i++) {
                for ( j = 0; j < nc-1; j++) {
                    diff.data[phase*(nc-1)*(nc-1) + i*(nc-1) + j]  = std::stod(it->second[1+l]);
                    l++;
                }
            }
        }
    }
    os.flush();
}

template <typename DTYPE>
void populate_thermodynamic_matrix_new(MicroSim::InputArray<DTYPE> &mat, std::multimap<std::string, std::vector<std::string>> &inMap, size_t np, size_t nc, std::ostream &os)
{
    mat.data.resize(np*np*(nc-1)) ;
    std::fill(mat.data.begin(), mat.data.end(), 0);
    auto range = inMap.equal_range(mat.name);
    std::size_t i, l, phase1, phase2;
    os << "\n- populate_thermodynamic_matrix_new `" << mat.name << "`";
    os.flush() ;

    for (auto it = range.first; it != range.second; ++it) {
        os << "\n- *found!* : " ;
        os << it->second.size() << " elements" ;
        os.flush() ;

        phase1 = std::stoi( it->second.at(0) );
        phase2 = std::stoi( it->second.at(1) );

        l = 1;
        for (i = 0; i < nc-1; i++){
            os << "\n- ["<< phase1 << "]["<< phase2 << "][" << i << "] = ";
            os.flush() ;

            mat.data[phase1*np*(nc-1) + phase2*(nc-1) + i] = std::stod(it->second.at(l+1));
            os << it->second.at(l+1) << " ;";

            l++;
        }
        os.flush();
    }
}

template <typename DTYPE>
static void populate_rotation_matrix_new(MicroSim::InputArray<DTYPE>& info, MicroSim::InputArray<DTYPE>& rotMat, MicroSim::InputArray<DTYPE>& invRotMat, std::multimap<std::string, std::vector<std::string>> &inMap,  unsigned long np, std::ostream &os) 
{

    auto range = inMap.equal_range(info.name);
    os << "\n- populate_rotation_matrix_new `" << info.name << "`";
    os.flush() ;

    unsigned long i, j, phase1, phase2, index;
    for (auto it = range.first; it != range.second; ++it) {
        os << "\n- *found!* : " ;
        os << it->second.size() << " elements : " ;
        for(i=0; i < it->second.size() ; i++){
            os << it->second.at(i) << " " ;
        }
        os.flush() ;
    }


    double thetax, thetay, thetaz;
    double **Rx;
    double **Ry;
    double **Rz;
    double **mult;
    Rx     = MicroSim_old::MallocM(3,3);
    Ry     = MicroSim_old::MallocM(3,3);
    Rz     = MicroSim_old::MallocM(3,3);
    mult   = MicroSim_old::MallocM(3,3);
    double **** mat    = MicroSim_old::Malloc4M(np, np, 3, 3) ;
    double **** invmat = MicroSim_old::Malloc4M(np, np, 3, 3) ;

    for (auto it = range.first; it != range.second; ++it) {

        phase1 = std::stod(it->second.at(0)) ;
        phase2 = std::stod(it->second.at(1)) ;
        thetax = std::stod(it->second.at(2)) ;
        thetay = std::stod(it->second.at(3)) ;
        thetaz = std::stod(it->second.at(4)) ;

        MicroSim_old::get_Rotation_Matrix(Rx, thetax, 0);
        MicroSim_old::get_Rotation_Matrix(Ry, thetay, 1);
        MicroSim_old::get_Rotation_Matrix(Rz, thetaz, 2);

        MicroSim_old::matrixMultiply(Rx, Ry, mult, 3);

        MicroSim_old::matrixMultiply(mult, Rz, mat[phase1][phase2], 3);
        MicroSim_old::matinvnew(mat[phase1][phase2], invmat[phase1][phase2], 3);

        for (i=0; i<3; i++) {
        for (j=0; j<3; j++) {
            index = j + i*3 + phase1*3*3 + phase2*np*3*3 ;
            mat[phase2][phase1][i][j]    = mat[phase1][phase2][i][j];
            invmat[phase2][phase1][i][j] = invmat[phase1][phase2][i][j];
        }}

        for(phase1 = 0; phase1 < np; phase1++){
        for(phase2 = 0; phase2 < np; phase2++){
        for (i=0; i<3; i++) {
        for (j=0; j<3; j++) {
            index = phase1*np*3*3 + phase2*3*3 + i*3 + j ;
            rotMat.data[index]      = mat[phase1][phase2][i][j];
            invRotMat.data[index]   = invmat[phase1][phase2][i][j];
        }}}}
    
    }

    MicroSim_old::FreeM(Rx, 3);
    MicroSim_old::FreeM(Ry, 3);
    MicroSim_old::FreeM(Rz, 3);
    MicroSim_old::FreeM(mult, 3);
    MicroSim_old::Free4M(mat, np, np, 3);
    MicroSim_old::Free4M(invmat, np, np, 3);
}

// void populate_A_matrix(double ***Mat, char *tmpstr, long NUMCOMPONENTS) ;
template <typename DTYPE>
void populate_A_matrix_new(MicroSim::InputArray<DTYPE> &mat, std::multimap<std::string, std::vector<std::string>> &inMap, size_t nc, std::ostream &os)
{
    auto range = inMap.equal_range(mat.name);
    std::size_t i, j, l, phase ;
    os << "\n- populate_A_matrix `" << mat.name << "`";
    os.flush() ;

    for (auto it = range.first; it != range.second; ++it) {
        os << "\n- *found!* : " ;
        os << it->second.size() << " elements : " ;

        for(i=0; i < it->second.size() ; i++){
            os << it->second.at(i) << " " ;
        }
        os.flush() ;
    }

    for (auto it = range.first; it != range.second; ++it) {

        phase = std::stoi( it->second.at(0) );

        l=1;
        for(i = 0; i < nc-1; i++) {
            // Mat[phase][i][i] = atof(tmp[l]);
            os << "\n- ["<< phase << "]["<< i << "][" << i << "] = ";
            os.flush() ;

            mat.data[phase*(nc-1)*(nc-1) + i*(nc-1) + i] = std::stod(it->second.at(l));

            os << it->second.at(l) << " ;";
            l++;
        }

        for( i = 0; i < nc-1; i++) {
            for ( j = i+1; j < nc-1; j++) {
                os << "\n- ["<< phase << "]["<< i << "][" << j << "] = ";

                os.flush() ;
                mat.data[phase*(nc-1)*(nc-1) + i*(nc-1) + j]  = std::stod(it->second[l]);

                mat.data[phase*(nc-1)*(nc-1) + j*(nc-1) + i]  = std::stod(it->second[l]);
                
                os << it->second.at(l) << " ;";

                l++;
                os.flush();
            }
        }
    }

    mat.print(os);
    os.flush() ;
}


//void populate_matrix3M(double ***Mat, char *tmpstr, long NUMPHASES)
template <typename DTYPE>
void populate_matrix3M_new(MicroSim::InputArray<DTYPE> &mat, std::multimap<std::string, std::vector<std::string>> &inMap, size_t np, std::ostream &os)
{    
    auto range = inMap.equal_range(mat.name);
    std::size_t i, j,k,l ;

    os << "\n- populate_matrix3M_new `" << mat.name << "`";
    os.flush() ;

    for (auto it = range.first; it != range.second; ++it) {
        os << "\n- *found!* : " ;
        os << it->second.size() << " elements : " ;

        for(i=0; i < it->second.size() ; i++){
            os << it->second.at(i) << " " ;
        }
        os.flush() ;
    }

    if(np < 3){
        os << "\n- **WARNING** num phases is < 3 and hence the mtrix is not initialized!";
        os.flush();
        return ;
    }

    os << "\n- num phases > 3 so coninuing!" ;

    for (auto it = range.first; it != range.second; ++it) {
        l=0;
        for(i=0; i < np; i++) {
            for (j=i+1; j < np; j++) {
                for (k=j+1; k < np; k++) {
                    mat.data[i*np*np + i*np + i] = 0.0;
                    mat.data[i*np*np + j*np + j] = 0.0;
                    mat.data[i*np*np + k*np + k] = 0.0;

                    mat.data[i*np*np + j*np + k] = std::stod(it->second[l]);
                    mat.data[i*np*np + k*np + j] = mat.data[i*np*np + j*np + k];
                    mat.data[j*np*np + i*np + k] = mat.data[i*np*np + j*np + k];
                    mat.data[j*np*np + k*np + i] = mat.data[i*np*np + j*np + k];
                    mat.data[k*np*np + i*np + j] = mat.data[i*np*np + j*np + k];
                    mat.data[k*np*np + j*np + i] = mat.data[i*np*np + j*np + k];

                    l++;
                }
            }
        }
    }

    mat.print(os) ;
    os.flush() ;

}