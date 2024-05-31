#include "microsim.hpp"
#include<iostream>
#include<sstream>
#include "utility.hpp"
//#include "microsim.old.hpp"
#include "founder.hpp"

template <typename DTYPE>
static DTYPE cast_from_string(const std::string &value) ;


/**************************************
 * Definitions from InputVariable class
 * ************************************
*/
template <typename DTYPE>
void MicroSim::InputVariable<DTYPE>::init(std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream& os)
{
    std::multimap<std::string, std::vector<std::string>>::iterator it ;
    it = inMap.find(name) ;
    os << "\n- var `" << name << "`";
    if(it != inMap.end()){
        data = cast_from_string<DTYPE>( it->second[0] ) ;
        os <<  "= " << data << " *found*";
    }else{
        os << " **NOT found !!!**";
    }
}
template <typename DTYPE>
void MicroSim::InputVariable<DTYPE>::init(std::map<std::string, std::vector<std::string>> &inMap, std::ostream& os)
{
    std::map<std::string, std::vector<std::string>>::iterator it ;
    it = inMap.find(name) ;
    os << "\n- var `" << name << "`";
    if(it != inMap.end()){
        data = cast_from_string<DTYPE>( it->second[0] ) ;
        os <<  "= " << data << " *found*";
    }else{
        os << " **NOT found !!!**";
    }
}
template <typename DTYPE>
void MicroSim::InputVariable<DTYPE>::print(std::ostream &os)
{
    os << "\n- " << name << " = " << data << ";";
}

/************************************
 * Definitions from InputArray class
 * **********************************
*/

template <typename DTYPE>
void MicroSim::InputArray<DTYPE>::init(std::map<std::string, std::vector<std::string>> &inMap, std::ostream &os)
{
    os << "\n- arr `" << name << "` = "; 
    if( inMap.count(name) == 0){
        os << "**NOT found !!!**" ;
        return ;
    }
    auto range = inMap.equal_range(name);
    for (auto it = range.first; it != range.second; ++it) {
        for(auto val : it->second){
            data.push_back( cast_from_string<DTYPE>(val));
            os << val << " " ;
        }
        os << "*found*";
    }
}

template <typename DTYPE>
void MicroSim::InputArray<DTYPE>::init(std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream &os)
{
    os << "\n- arr `" << name << "` "; 
    if( inMap.count(name) == 0){
        os << "**NOT found !!!**" ;
        return ;
    }
    auto range = inMap.equal_range(name);
    for (auto it = range.first; it != range.second; ++it) {
        for(auto val : it->second){
            data.push_back( cast_from_string<DTYPE>(val));
            os << val << " " ;
        }
        os << "*found*";
    }
}

template <typename DTYPE>
void MicroSim::InputArray<DTYPE>::print(std::ostream &os)
{   
    os << "\n- " << name << " = {" ;
    for (std::size_t i = 0; i < data.size(); i++){
       os << data.at(i) ;
       if(i!=data.size()-1){
        os << ", ";
       }
    }
    os << "};";
}

/******************************************
 * Definitions from ControlParameters class
 * ****************************************
*/
MicroSim::ControlParameters::ControlParameters(std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream& os)
{
    os << "\n### ControlParameters" ;
    // initialize domain info parametersDIMENSION
    DIMENSION.init( inMap, os) ;
    meshZ.init( inMap, os) ;
    meshY.init( inMap, os) ;
    meshX.init( inMap, os) ;
    num_comp.init(   inMap, os) ;
    num_phase.init(  inMap, os) ;

    totalSteps.init(inMap, os) ;
    smoothSteps.init(inMap, os) ;
    numWorkers.init(inMap, os) ;
    startTime.init(inMap, os) ;
    restartTime.init(inMap, os) ;
    saveInterval.init(inMap, os) ;
    profileInterval.init(inMap, os) ;
    phase_names.init(inMap, os);
    component_names.init(inMap, os);
    writeComp.init(inMap, os) ;
    FUNCTION_F.init(inMap, os);
    anisotropyType.init(inMap, os);
    FUNCTION_ANISOTROPY.init(inMap, os);
    isIsothermal.init(inMap, os) ;
    isBinary.init(inMap, os) ;
    isMulticomp.init(inMap, os) ;
    isDilute.init(inMap, os) ;
    
    antitrapping.init(inMap,os);

    os << "\n### ControlParameters done!" ;
}

void MicroSim::ControlParameters::print(std::ostream& os)
{
    os << "\n### ControlParameters::info" ;
    DIMENSION.print(os) ;
    meshZ.print(os) ;
    meshY.print(os) ;
    meshX.print(os) ;
    num_comp.print(os) ;
    num_phase.print(os) ;
    totalSteps.print(os) ;
    smoothSteps.print(os) ;
    numWorkers.print(os) ;
    startTime.print(os) ;
    restartTime.print(os) ;
    saveInterval.print(os) ;
    profileInterval.print(os) ;
    phase_names.print(os) ;
    component_names.print(os) ;
    writeComp.print(os) ;
    FUNCTION_F.print(os);
    anisotropyType.print(os);
    FUNCTION_ANISOTROPY.print(os) ;
    isIsothermal.print(os) ;
    isBinary.print(os) ;
    isMulticomp.print(os) ;
    isDilute.print(os) ;
    antitrapping.print(os);
    os << "\n### ControlParameters::info done!" ; 
}


MicroSim::ThermoParameters::ThermoParameters(std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream &os)
{
    os << "\n### ThermoParameters";
    num_phase.init(inMap, os);
    num_comp.init(inMap, os);
    phase_names.init(inMap, os);
    component_names.init(inMap, os);
    phase_map.init(inMap, os);
    tdb_phases.init(inMap, os);
    checks() ;
    os << "\n### ThermoParameters done!";
    os.flush();
}

void MicroSim::ThermoParameters::print(std::ostream &os)
{
    os << "\n### ThermoParameters::print";
    num_phase.print(os);
    num_comp.print(os);
    phase_names.print(os);
    component_names.print(os);
    phase_map.print(os);
    tdb_phases.print(os);
    os << "\n### ThermoParameters::print done!";
}

// checks like this are to be implemented everywhere
void MicroSim::ThermoParameters::checks()
{
    if( phase_names.data.size() != num_phase.data ){
        Error_Handler("MicroSim::ThermoParameters::checks()","phase_names.data.size() != num_phase.data") ;
    }
    if( component_names.data.size() != num_comp.data ){
        Error_Handler("MicroSim::ThermoParameters::checks()","component_names.data.size() != num_comp.data") ;
    }
    if( phase_map.data.size() != tdb_phases.data.size() ){
        Error_Handler("MicroSim::ThermoParameters::checks()","phase_map.data.size() != tdb_phases.data.size(") ;
    }
}
MicroSim::range3D::range3D(unsigned int z, unsigned int y, unsigned int x)
{
    xS = 0;
    yS = 0;
    zS = 0;
    xE = x;
    yE = y;
    zE = z;
    xR = x;
    yR = y;
    zR = z;
}

void MicroSim::range3D::shift(unsigned int s)
{
    xS += s ;
    yS += s ;
    zS += s ;
    xE += s ;
    yE += s ;
    zE += s ;
    xR += 0 ;
    yR += 0 ;
    zR += 0 ;
}

void MicroSim::range3D::add(unsigned int s)
{
    xS += 0 ;
    yS += 0 ;
    zS += 0 ;
    xE += s ;
    yE += s ;
    zE += s ;
    xR += s ;
    yR += s ;
    zR += s ;
}

void MicroSim::range3D::print(std::ostream &os)
{
    os << "\n- start = {" << zS << ", " << yS << ", " << xS  << "};";
    os << "\n- end   = {" << zE << ", " << yE << ", " << xE  << "};";
    os << "\n- range = {" << zR << ", " << yR << ", " << xR  << "};";
}

MicroSim::DomainParameters::DomainParameters(unsigned int meshZ, unsigned int meshY, unsigned int meshX, unsigned int procID, unsigned int numProcs)
{
    if(numProcs == 1){
        comp_global = MicroSim::range3D{meshZ, meshY, meshX} ;
        comp_local  = MicroSim::range3D{meshZ, meshY, meshX} ;
        mem_global  = MicroSim::range3D{meshZ, meshY, meshX} ;
        mem_local   = MicroSim::range3D{meshZ, meshY, meshX} ;

        comp_global.shift(offset);
        comp_local.shift(offset);

        mem_global.add(2*offset);
        mem_local.add(2*offset);
    }else{
        Error_Handler("numprocs > 1 is not yet supported", "numprocs must be 1");
    }
}

void MicroSim::DomainParameters::print(std::ostream &os)
{
    os << "\n### DomainParameters::print";
    os << "\n- global computational domain  `comp_global`" ;
    comp_global.print(os);
    os << "\n- local computational domain   `comp_local`" ;
    comp_local.print(os) ;
    os << "\n- global memory allocation domain `mem_global`" ;
    mem_global.print(os) ;
    os << "\n- local memory allocation  domain `mem_local`" ;
    mem_local.print(os) ;
    os << "\n- offset = {" << offset << "}";
    os << "\n### DomainParameters::done";
}

template<typename data_type>
MicroSim::SimulationParameters<data_type>::SimulationParameters()
{
    
}

template<typename data_type>
MicroSim::SimulationParameters<data_type>::SimulationParameters(std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream &os)
{
    os << "\n### SimulationParameters";
    num_comp.init(   inMap, os) ;
    num_phase.init(  inMap, os) ;
    phase_names.init(inMap, os) ;
    comp_names.init( inMap, os) ;

    deltaZ.init(inMap, os) ;
    deltaY.init(inMap, os) ;
    deltaX.init(inMap, os) ;
    deltat.init(inMap, os) ;

    alpha.init(         inMap, os);
    epsilon.init(       inMap, os);
    gas_const_R.init(   inMap, os);
    molar_volume.init(  inMap, os);

    temperature.init(       inMap, os);
    temperature_eq.init(    inMap, os);
    temperature_fill.init(  inMap, os);

    gamma.init(         inMap, os);
    diffusivity.init(   inMap, os);
    mobility.init(      inMap, os);
    tau.init(           inMap, os);
    relax_coeff.init(   inMap, os);

    ceq.init(       inMap, os);
    cfill.init(     inMap, os);
    c_guess.init(   inMap, os);
    slopes.init(    inMap, os);

    F0_A.init(  inMap, os);
    F0_B.init(  inMap, os);
    F0_Beq.init(inMap, os);
    F0_C.init(  inMap, os);

    //DELTA_T.init(   inMap, os);
    //DELTA_C.init(   inMap, os);
    //dcbdT.init(     inMap, os);
    //dbbdT.init(     inMap, os);

    theta_i.init(   inMap, os);
    theta_ij.init(  inMap, os);
    theta_ijk.init( inMap, os);

    dab.init(       inMap, os);
    tilt_angle.init(inMap, os);
    Rtheta.init(    inMap, os);
    rotation_matrix.init(           inMap, os);
    inverse_rotation_matrix.init(   inMap, os);
    kappaPhi.init(inMap, os);
    os << "\n### SimulationParameters done!";
}

template <typename data_type>
void MicroSim::SimulationParameters<data_type>::check(std::ostream &os)
{
    os << "\n### SimulationParameters::check";
    //double tmp1 = 0;
    //tmp1 = deltaX.data*deltaY.data*deltaZ.data

    // to be implemented

}

template <typename data_type>
void MicroSim::SimulationParameters<data_type>::print(std::ostream &os)
{
    os << "\n### SimulationParameters::info";
    num_phase.print(os);
    num_comp.print(os);

    phase_names.print(os);
    comp_names.print(os);
    
    deltaZ.print(os) ;
    deltaY.print(os) ;
    deltaX.print(os) ;
    deltat.print(os) ;

    alpha.print(os);
    epsilon.print(os);
    gas_const_R.print(os);
    molar_volume.print(os);

    temperature.print(os);
    temperature_eq.print(os);
    temperature_fill.print(os);

    gamma.print(os);
    diffusivity.print(os);
    tau.print(os);
    mobility.print(os);
    relax_coeff.print(os) ; 

    F0_A.print(os);
    F0_B.print(os);
    F0_Beq.print(os);
    F0_C.print(os);

    ceq.print(os);
    cfill.print(os);
    c_guess.print(os);
    slopes.print(os);

    //DELTA_T.print(os);
    //DELTA_C.print(os);
    //dcbdT.print(os);
    //dbbdT.print(os);

    theta_i.print(os);
    theta_ij.print(os);
    theta_ijk.print(os);

    dab.print(os);
    tilt_angle.print(os);
    Rtheta.print(os);
    rotation_info.print(os);
    rotation_matrix.print(os);
    inverse_rotation_matrix.print(os);

    kappaPhi.print(os);
    os << "\n### SimulationParameters::info done!";
}

/// Define the static functions
template <typename DTYPE>
DTYPE cast_from_string(const std::string &value){
    DTYPE result;
    std::istringstream iss(value);
    iss >> std::skipws >> result;
    if (iss.fail() || !iss.eof()) {
        std::cerr << "\n# ERROR\nvalue: " <<  value << "\n";
        throw std::invalid_argument("Invalid conversion!");
    }
    return result;
}
