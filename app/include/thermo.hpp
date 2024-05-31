#pragma once

#include<iostream>
#include<ostream>
#include<vector>
#include "microsim.hpp"

class MicroSim_TDB_Handler
{
private:
    std::string dir_path = "./tdbs_encrypted",
                comp_file_ID = "Composition_",
                hesn_file_ID = "HSN_",
                filextension = ".csv" ,
                regexpattern = "(([^,]+),?)";
    
    std::vector<std::string> comp_files ; // composition files
    std::vector<std::string> hess_files ; // hessian files

    void init_file_names(std::vector<std::string>& phase_names) ;
    bool check_if_files_exist(std::ostream& os = std::cerr) ;

public:
    MicroSim_TDB_Handler();
    MicroSim_TDB_Handler(MicroSim::ThermoParameters& thermoPara, std::ostream& os = std::cerr);
    ~MicroSim_TDB_Handler() {}

    void calculate_free_energy_coefficients_F4(MicroSim::ThermoParameters& thermoPara, MicroSim::SimulationParameters<double>& simPara, std::ostream& os = std::cerr) ;
    
    void calculate_free_energy_coefficients_F4_old(MicroSim::ThermoParameters& thermoPara, MicroSim::SimulationParameters<double>& simPara, std::ostream& os = std::cerr) ;

    void calculate_tau_old(MicroSim::ThermoParameters& thermoPara, MicroSim::SimulationParameters<double>& simPara, std::ostream& os = std::cerr) ;

    void operator() (MicroSim::ThermoParameters& thermoPara, MicroSim::SimulationParameters<double>& simPara, std::ostream& os = std::cerr) ;

    void print_info(std::ostream& os = std::cerr);
};
