#pragma once

#include "microsim.hpp"
#include "structures_old.hpp"
#include "hpc.comm.hpp"
#include "io.hpp"


namespace MicroSim_old{

template<typename data_type>
void get_simparams_from_microsim_inpmap(MicroSim::SimulationParameters<data_type>& sim, std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream &os) ;

template<typename T2>
void get_old_from_new(domainInfo *dom_old, MicroSim::ControlParameters &ctrls, MicroSim::SimulationParameters<T2> &simPara) ;

template<typename T2>
void get_old_from_new(controls *ctrl_old, MicroSim::ControlParameters &ctrls, MicroSim::SimulationParameters<T2> &simPara) ;

template<typename T2>
void get_old_from_new(simParameters *sim_old, MicroSim::ControlParameters &ctrls,  MicroSim::SimulationParameters<T2> &simPara);



void decomposeDomain(subdomainInfo *subdomain, domainInfo& simDomain, int rank, int size, std::ofstream& os) ;

template<typename data_type_a, typename data_type_b >
void writeVTK_ASCII(std::string filename,  data_type_a *phi, data_type_a *comp, MicroSim::SimulationParameters<data_type_b>& simPara, subdomainInfo subdomain) ;

template<typename data_type_a, typename data_type_b >
void readVTK_ASCII(data_type_a *phi, data_type_a *comp, MicroSim::SimulationParameters<data_type_b>& simPara, subdomainInfo subdomain, std::ostream& os = std::cerr) ;

}
