#include "microsim_kks.hpp"

/// @brief Time profiling function
/// @param iterID Iteration id.
/// @param start start time
/// @param os output stream
inline void profile_now(const std::size_t iterID, 
                        const std::chrono::steady_clock::time_point& start,  
                        std::ostream& os) ;


/// @brief The main function
/// @param argc No. of cmd line arguments
/// @param args array of cmd line args
/// @return Exit success or failure
int main(   int argc, 
            char* args[])
{
    std::chrono::steady_clock::time_point start_time = std::chrono::steady_clock::now();

    // to initialize the global variables
    // in microsim namespace
    MicroSim_Init(argc, args) ;
    HPC_Init(argc, args) ;

    std::string filename = "" ;

    // create a logfile for each process
    if (hpc::procID == 0){
        io::create_directory(MicroSim::outdir.c_str()) ;
    }
    if (hpc::numProcs > 1){
        std::string subdirname = MicroSim::outdir + "/Processor_" + std::to_string(hpc::procID) ;
        io::create_directory(subdirname.c_str()) ;
        MicroSim::outdir = subdirname ;
    }

    // get a logfile stream
    filename = MicroSim::outdir + "/" + MicroSim::out_name + ".log" ;
    std::ofstream log{filename} ;

    // get a time profile file stream
    filename = MicroSim::outdir + "/" + MicroSim::out_name + ".time.csv" ;
    std::ofstream time_log{filename, std::ios::app} ;
    time_log << "iter,seconds" << std::endl ;

    //starting 
    std::cerr << "\n\n\n- STARTING PROC " << std::to_string(hpc::procID) << "\n";

    // Read the standard micosim input file
    std::multimap<std::string, std::vector<std::string>> inpMap ;
    {
        io::read_file_as_multimap(inpMap, MicroSim::input_file);
        // io::read_file_as_multimap(inpMap, MicroSim::fill_file,  log);
        io::print_inp_multimap(inpMap, log) ;
        log.flush() ;
    }

    // get the simulation parameters
    MicroSim::SimulationParameters<double> simParams{} ;
    MicroSim_old::get_simparams_from_microsim_inpmap(simParams, inpMap, log) ;
    MicroSim::ControlParameters ctrls{inpMap} ;
    
    // preprocessing section
    // calculation of all parameters
    std::cerr << "\n- proc_" << hpc::procID << " preprocessing!";
    {
        log << "\n# pre processing section" ;
        MicroSim::ThermoParameters    thermoParams{inpMap} ;
        MicroSim_TDB_Handler tdb{thermoParams};
        tdb(thermoParams, simParams) ;  
        tdb.print_info(log); 
        log << "\n# pre processing section done!" ;
    }
    simParams.print(log);
    inpMap.clear() ; // delete inMap
    
    hpc::wait() ;
    log.flush() ;

    // we need to create these variables to use our old style kernels
    // and filling functions
    // get old style domain info
    MicroSim_old::domainInfo domain_old{}    ;
    MicroSim_old::get_old_from_new(&domain_old, ctrls, simParams) ;
    //MicroSim_old::print(domain_old, log) ;

    // generate a subdomain_old structure
    MicroSim_old::subdomainInfo subdomain_old{} ;
    MicroSim_old::decomposeDomain(&subdomain_old, domain_old, hpc::procID, hpc::numProcs, log) ;

    // size parameters
    unsigned int np  = simParams.num_phase.data ;
    unsigned int nc  = simParams.num_comp.data ;
    unsigned int ncc = subdomain_old.numCompCells ; // num compute cells

    // get old style controls 
    MicroSim_old::controls control_old{}   ;
    MicroSim_old::get_old_from_new(&control_old, ctrls, simParams) ;
    //MicroSim_old::print(control_old, log) ;

    // get old style simpulation parameters
    MicroSim_old::simParameters simparams_old{} ;
    MicroSim_old::get_old_from_new(&simparams_old, ctrls, simParams) ;
    MicroSim_old::print(simparams_old, np, nc, log) ;

    //
    // print all the structs
    {
        filename =  MicroSim::outdir + "/" + MicroSim::out_name + ".structs.md" ;
        std::ofstream struct_log{filename} ;
        MicroSim_old::print(domain_old, struct_log) ;
        MicroSim_old::print(control_old, struct_log) ;
        MicroSim_old::print(simparams_old, np, nc, struct_log) ;
        struct_log.flush() ;
        struct_log.close() ;
    }
    
    // read and init boundary conditions
    MicroSim_old::readBoundaryConditions(&domain_old, &control_old, &simparams_old, MicroSim::input_file) ;
    MicroSim_old::printBondaryConditions(log, &control_old) ;

    log.flush();

    // allocate host arrays
    double  *phi_host  = nullptr,
            *comp_host = nullptr;
    {
        log << "\n- allocating phi, comp & mu";
        bool tmp = hpc::use_dev_mem ;
        hpc::use_dev_mem = false ;

        phi_host  = hpc::mallocate<double>(np     * ncc);
        comp_host = hpc::mallocate<double>((nc-1) * ncc);

        log << "\n- done!";
        hpc::use_dev_mem = tmp ;
    
        // still using the old microsim fillers
        log << "\n## filling phi & comp";
        // if the filling file is a .vtk file
        // it will fill from the filling file
        if(ctrls.startTime.data != 0){
            MicroSim::fill_file = MicroSim::outdir + "/" + MicroSim::out_name + "_" 
                                + std::to_string(ctrls.startTime.data) + ".vtk" ;
            io::is_a_vtk_file(MicroSim::fill_file, log) ;

            MicroSim_old::readVTK_ASCII(phi_host, comp_host, simParams, subdomain_old, log) ;

        }else{
            // else it will fill traditionally
            MicroSim_old::fillParameters  simFill ;
            MicroSim_old::readFill(&simFill, log);

            // if starting at zero
            MicroSim_old::fillDomain(domain_old, subdomain_old, simparams_old, phi_host, comp_host, &simFill);
        }   
        // write into init files
        //std::string filename = MicroSim::outdir + "/init"+std::to_string(hpc::procID)+".vtk";
        //MicroSim_old::writeVTK_ASCII(filename, phi_host, comp_host, simParams, subdomain_old);
    }
    hpc::wait() ;
    log.flush();
    
    // some useful filling ranges
    hpc::range3D npnc_ncc_range{1, np*(nc-1), ncc} ;
    hpc::range3D np_ncc_range{1, np, ncc} ;
    hpc::range3D nc_ncc_range{1, nc-1, ncc};


    // the arrays allocated on device or are shared
    double  **phi_now_field  = nullptr,
            **phi_nxt_field  = nullptr,
            **comp_now_field = nullptr,
            **comp_nxt_field = nullptr,
            **dfdphi_field   = nullptr,
            **mu             = nullptr,
            **phicomp_field  = nullptr;
    {
        log << "\n## allocating fields" ;
        
        phi_now_field  = hpc::mallocate<double>(np,       ncc) ;
        phi_nxt_field  = hpc::mallocate<double>(np,       ncc) ;
        comp_now_field = hpc::mallocate<double>(nc-1,     ncc) ;
        comp_nxt_field = hpc::mallocate<double>(nc-1,     ncc) ;
        dfdphi_field   = hpc::mallocate<double>(np,       ncc) ;
        phicomp_field  = hpc::mallocate<double>(np*(nc-1), ncc);

        {
            hpc::enqueue(   npnc_ncc_range,
                            MicroSim::fillers::Constant2D{0.0, phicomp_field}
                        );
            hpc::enqueue(   np_ncc_range,
                            MicroSim::fillers::Constant2D{0.0, phi_now_field}
                        );
            hpc::enqueue(   np_ncc_range,
                            MicroSim::fillers::Constant2D{0.0, phi_nxt_field}
                        );
            hpc::enqueue(   np_ncc_range,
                            MicroSim::fillers::Constant2D{0.0, dfdphi_field}
                        );
            hpc::enqueue(   nc_ncc_range,
                            MicroSim::fillers::Constant2D{0.0, comp_now_field}
                        );
            hpc::enqueue(   nc_ncc_range,
                            MicroSim::fillers::Constant2D{0.0, comp_nxt_field}
                        );
        }

        hpc::wait();

        log << "\n- checking array allocation" ;
        log << "\n- phi_now_field     :" << hpc::get_ptr_type(phi_now_field) ;
        log << "\n- phi_now_field[0]  :" << hpc::get_ptr_type(phi_now_field[0]) ;
        log << "\n- comp_now_field    :" << hpc::get_ptr_type(comp_now_field) ;
        log << "\n- comp_now_field[0] :" << hpc::get_ptr_type(comp_now_field[0]) ;
        log << "\n- done!" ;
        log.flush();

        log << "\n- copying fields" ;
        hpc::copy_2D_from_1D(phi_now_field,  phi_host,  np, ncc) ;
        hpc::copy_2D_from_1D(phi_nxt_field,  phi_host,  np, ncc) ;
        hpc::copy_2D_from_1D(comp_now_field, comp_host, nc-1, ncc) ;
        hpc::copy_2D_from_1D(comp_nxt_field, comp_host, nc-1, ncc) ;
        hpc::wait() ;
        log.flush() ;
        // write the initial hpc arrays to check
    }

    // initialize the kernels
    log << "\n## initialize kernels" ;
    auto smooth_k = MicroSim_old::smooth_kernel<double>(phi_now_field, phi_nxt_field,
                    &domain_old, &control_old, &simparams_old, &subdomain_old) ;

    auto calcPhaseComp = MicroSim_old::calcPhaseComp_kernel<double>(phi_now_field,  
                    comp_now_field, phicomp_field, mu, 
                    &domain_old, &control_old, &simparams_old, &subdomain_old) ;

    auto resetArr_dfdphi = MicroSim_old::resetArray_kernel(dfdphi_field, 
                    np, domain_old.DIMENSION, 
                    subdomain_old.sizeX, subdomain_old.sizeY, subdomain_old.sizeZ);

    auto computeDrivingForce = MicroSim_old::computeDrivingForce_Chemical_kernel<double>(
                    phi_now_field, comp_now_field, dfdphi_field, phicomp_field, mu, 
                    &domain_old, &control_old, &simparams_old, &subdomain_old);

    auto updatePhi = MicroSim_old::updatePhi_kernel<double>(phi_now_field, dfdphi_field, 
                    phi_nxt_field, phicomp_field, 
                    &domain_old, &control_old, &simparams_old, &subdomain_old);

    auto updateComp = MicroSim_old::updateComposition_kernel<double>(phi_now_field, 
                    comp_now_field, phi_nxt_field, comp_nxt_field, phicomp_field, mu, 
                    &domain_old, &control_old, &simparams_old, &subdomain_old);

    auto phiBC = MicroSim_old::boundaryCondition_kernel<double>(phi_now_field,0,np, 
                    &domain_old, &control_old, &simparams_old, &subdomain_old);

    auto phiNewBC = MicroSim_old::boundaryCondition_kernel<double>(phi_nxt_field,0,np, 
                    &domain_old, &control_old, &simparams_old, &subdomain_old);

    auto compBC = MicroSim_old::boundaryCondition_kernel<double>(comp_now_field, 2, nc-1, 
                    &domain_old, &control_old, &simparams_old, &subdomain_old);

    auto compNewBC = MicroSim_old::boundaryCondition_kernel<double>(comp_nxt_field, 2, nc-1, 
                    &domain_old, &control_old, &simparams_old, &subdomain_old);


    hpc::wait() ;
    log.flush();


    // get the kernel iteration ranges
    hpc::range3D kernel_iter_range = {1,1,1} ;
    {
        kernel_iter_range[0] = subdomain_old.sizeX ;
        kernel_iter_range[1] = subdomain_old.sizeY ;
        kernel_iter_range[2] = subdomain_old.sizeZ ;

        if(hpc::procID == 0){
            std::cerr   << "\n- kernel iter range = (" 
                        << kernel_iter_range[0] << ", "
                        << kernel_iter_range[1] << ", "
                        << kernel_iter_range[2] <<  ")" ;
            std::cerr   << "\n- padding = " << subdomain_old.padding << "\n" ;
        }
    }
    
    log.flush();
//---------------------------------------------------------------------------

    log << "\n## Apply initial BC\tstart\n";
    std::cerr << "\n- APPLY BC";
    hpc::enqueue(kernel_iter_range, phiBC) ;
    hpc::enqueue(kernel_iter_range, phiNewBC) ;
    hpc::enqueue(kernel_iter_range, compBC) ;
    hpc::enqueue(kernel_iter_range, compNewBC) ;
    hpc::wait();
    std::cerr << "\n- APPLY BC done";
    log << "## Apply initial BC\tdone\n";
    log.flush();
//---------------------------------------------------------------------------
    
    log << "## Smooth run\tstart\n";
    std::cerr << "\n- proc_" << hpc::procID << " smooth run start!";
    for(unsigned int j=0; j<ctrls.smoothSteps.data; j++){

        if(ctrls.startTime.data != 0){
            break;
        }
        
        hpc::enqueue(kernel_iter_range, smooth_k);
        hpc::wait();

        hpc::copy_2D(phi_now_field, phi_nxt_field, np, ncc);
        hpc::wait();

        // if MPI 
        hpc::send_recv_ghost_rows(phi_now_field, np, subdomain_old, 11, 12);

        hpc::enqueue(kernel_iter_range, phiNewBC) ;
        hpc::wait();

        hpc::enqueue(kernel_iter_range, calcPhaseComp);
        hpc::wait();              
    }
    
    hpc::copy_2D(phi_nxt_field, phi_now_field, np, ncc);
    hpc::wait();
    
    log << "## Smooth run\tdone!\n";
    std::cerr << "\n- proc_" << hpc::procID << " smooth run done!";
    log.flush();

    hpc::copy_1D_from_2D(phi_host, phi_now_field,   np, ncc) ;
    hpc::copy_1D_from_2D(comp_host, comp_now_field, nc-1, ncc) ;
    hpc::wait();
    //filename = MicroSim::outdir + "/smoothened"+ std::to_string(hpc::procID)+".vtk" ; 
    //MicroSim_old::writeVTK_ASCII(filename, phi_host, comp_host, simParams, subdomain_old);

//---------------------------------------------------------------------------

    filename = "" ;
    log << "\n### Solution timeloop\tstart\n";
    std::cerr << "\n- proc_" << hpc::procID << " solution timeloop start!";
    for (   unsigned long iter_id = ctrls.startTime.data ; 
            iter_id <= ctrls.startTime.data + ctrls.totalSteps.data ; 
            iter_id++
        )
    {
        if(iter_id % ctrls.profileInterval.data == 0){
            profile_now(iter_id, start_time, time_log) ;
        }

        // copy old field to new field
        hpc::copy_2D(phi_now_field,  phi_nxt_field,  np,   ncc) ;
        hpc::copy_2D(comp_now_field, comp_nxt_field, nc-1, ncc) ;
        hpc::wait() ;
        
        if(iter_id % ctrls.saveInterval.data == 0 || iter_id == ctrls.totalSteps.data)
        {
            std::cerr << "\n- proc_" << hpc::procID << " saving iteration " << iter_id ;
            hpc::copy_1D_from_2D(phi_host,  phi_now_field,  np,   ncc) ;
            hpc::copy_1D_from_2D(comp_host, comp_now_field, nc-1, ncc) ;
            hpc::wait();
            
            filename  = MicroSim::outdir + "/"+MicroSim::out_name ;
            filename += "_" + std::to_string(iter_id)  + ".vtk" ; 
            MicroSim_old::writeVTK_ASCII(filename, phi_host, comp_host, simParams, subdomain_old);
        }

        // if MPI 
        hpc::send_recv_ghost_rows(phi_now_field,  np,   subdomain_old, 121, 212);
        hpc::send_recv_ghost_rows(comp_now_field, nc-1, subdomain_old, 333, 444);
        hpc::wait();

        hpc::enqueue(kernel_iter_range, phiBC) ;
        hpc::enqueue(kernel_iter_range, compBC) ;
        hpc::enqueue(kernel_iter_range, phiNewBC) ;
        hpc::enqueue(kernel_iter_range, compNewBC);
        hpc::wait() ;

        hpc::enqueue(kernel_iter_range, calcPhaseComp);
        hpc::enqueue(kernel_iter_range, resetArr_dfdphi) ;
        hpc::wait() ;

        hpc::enqueue(kernel_iter_range, computeDrivingForce);
        hpc::wait() ;
        
        hpc::enqueue(kernel_iter_range, updatePhi);
        hpc::wait() ;

        // if MPI 
        hpc::send_recv_ghost_rows(phi_nxt_field, np, subdomain_old, 323, 154);
        hpc::wait();

        hpc::enqueue(kernel_iter_range, updateComp);
        hpc::wait() ;

        // if MPI 
        hpc::send_recv_ghost_rows(comp_nxt_field, nc-1, subdomain_old, 989, 787);
        hpc::wait();

    }
    log << "\n### Solution timeloop\tdone\n";
    std::cerr << "\n- proc_" << hpc::procID << " solution timeloop start!";

//---------------------------------------------------------------------------

    hpc::deallocate(phi_now_field, np) ;
    hpc::deallocate(phi_nxt_field, np) ;
    hpc::deallocate(comp_now_field, nc-1) ;
    hpc::deallocate(comp_nxt_field, nc-1) ;
    hpc::deallocate(phicomp_field, np*(nc-1)) ;
    hpc::deallocate(dfdphi_field, np) ;
    hpc::deallocate(phi_host) ;
    hpc::deallocate(comp_host) ;

//---------------------------------------------------------------------------

    log << "\n#  proc["<< hpc::procID <<"] EXIT!\n";
    
    HPC_Finalize() ;

    return EXIT_SUCCESS ; 
}


inline void profile_now(const std::size_t iterID, 
                        const std::chrono::steady_clock::time_point& start,  
                        std::ostream& os)
{   
    auto end = std::chrono::steady_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    os << iterID << "," << elapsed.count() / 1000.0 << std::endl;
    std::cerr   << "\n- proc_" << hpc::procID 
                << " iter "    << std::setw(6) <<  iterID 
                << " in "      << std::setw(8) <<  elapsed.count()/1000.0
                << " seconds" ;
}