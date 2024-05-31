#pragma once
/// the microsim type input variables and arrays

#include<string>
#include<vector>
#include<map>
#include<iostream>

namespace MicroSim{

template<typename DTYPE>
class InputVariable
{
public:
    std::string name ;
    DTYPE data ;
    // constructors
    InputVariable() : name("") {}
    InputVariable(std::string _name) : name(io::to_lowercase(_name)) {}
    InputVariable(std::string _name, DTYPE _data) : name(io::to_lowercase(_name)), data(_data){}
    // destructor
    ~InputVariable(){}
    // initialize from maps
    void init(std::map<std::string, std::vector<std::string>>& inMap, std::ostream& os = std::cout) ;
    void init(std::multimap<std::string, std::vector<std::string>>& inMap, std::ostream& os = std::cout) ;
    // print
    void print(std::ostream& os = std::cout) ;
    // operators
    bool operator==(const DTYPE val) const { return data == val; }
};


template<typename DTYPE>
class InputArray
{
public:
    std::string name ;
    std::vector<DTYPE> data ;
    // constructors
    InputArray() : name("") {}
    InputArray(std::string _name) : name(io::to_lowercase(_name)) {}
    InputArray(std::string _name, std::initializer_list<DTYPE> _data) : name(io::to_lowercase(_name)), data(_data){}
    // destructor
    ~InputArray(){ data.clear() ;}
    // assigning others from it
    DTYPE operator[](unsigned int index) const { return data.at(index);}
    // initialize from maps
    void init(std::map<std::string, std::vector<std::string>> &inMap, std::ostream& os = std::cout);
    void init(std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream& os = std::cout);
    // ofstream operator
    void print(std::ostream& os = std::cout) ;
};


class ControlParameters
{
public:

    // Domain info
    InputVariable<unsigned int> DIMENSION{"DIMENSION",1};
    InputVariable<unsigned int> meshZ{"MESH_Z",1};
    InputVariable<unsigned int> meshY{"MESH_Y",1};
    InputVariable<unsigned int> meshX{"MESH_X",1};
    InputVariable<unsigned int> num_comp{"NUMCOMPONENTS",0};
    InputVariable<unsigned int> num_phase{"NUMPHASES",0};

    // parameters
    InputVariable<unsigned int> totalSteps{"NTIMESTEPS",0};
    InputVariable<unsigned int> smoothSteps{"NSMOOTH",0};
    InputVariable<unsigned int> numWorkers{"numworkers",0} ;
    InputVariable<unsigned int> startTime{"STARTTIME",0} ;
    InputVariable<unsigned int> restartTime{"RESTART",0} ;
    InputVariable<unsigned int> saveInterval{"SAVET",0} ;
    InputVariable<unsigned int> profileInterval{"TRACK_PROGRESS",0} ;

    // names for io
    InputArray<std::string> phase_names{"PHASES"};
    InputArray<std::string> component_names{"COMPONENTS"};

    // Output related
    InputVariable<unsigned int> writeComp{"Writecomposition"} ;
    InputVariable<unsigned int> writeFormat{"WRITEFORMAT"} ;

    // control types
    InputVariable<int> antitrapping{"ANTITRAPPING", 1};
    InputVariable<int> FUNCTION_F{"FUNCTION_F", 4};
    InputVariable<int> anisotropyType{"Anisotropy_type", 1};
    InputVariable<bool> FUNCTION_ANISOTROPY{"Function_anisotropy", false};

    // noise parameters

    // control switches
    InputVariable<long> isIsothermal{"ISOTHERMAL", false};
    InputVariable<long> isBinary{"BINARY", false};
    InputVariable<long> isMulticomp{"MULTICOMP", false};
    InputVariable<long> isDilute{"DILUTE", false};

    ControlParameters() {}
    ControlParameters(std::multimap<std::string, std::vector<std::string>>& inMap, std::ostream& os = std::cout) ;
    ~ControlParameters() {}
    void print(std::ostream& os = std::cout);
};


class ThermoParameters
{
public:

    InputVariable<unsigned int> num_comp{"NUMCOMPONENTS",0};
    InputVariable<unsigned int> num_phase{"NUMPHASES",0};
    InputArray<std::string> phase_names{"PHASES"};
    InputArray<std::string> component_names{"COMPONENTS"};
    InputArray<std::string> phase_map{"phase_map"};
    InputArray<std::string> tdb_phases{"tdb_phases"};

    ThermoParameters(std::multimap<std::string, std::vector<std::string>>& inMap, std::ostream& os = std::cout) ;
    ~ThermoParameters() {}
    void print(std::ostream& os = std::cout) ;

    void checks() ;
};


// unused yet
class  range3D
{
public:
    unsigned int xS, yS, zS ; // start coordinartes
    unsigned int xE, yE, zE ; // end coordinates
    unsigned int xR, yR, zR ; // size/range coordinartes

    range3D(){}
    range3D(unsigned int z, unsigned int y, unsigned int x) ;
    ~range3D(){};

    void shift(unsigned int s) ;
    void add(unsigned int s) ;

    void print(std::ostream& os = std::cout) ;

};

// unused yet
class DomainParameters
{
public:
    range3D comp_global{1,1,1} ; // iteration range is where the kernel runs
    range3D comp_local{1,1,1}  ;

    range3D mem_global{1,1,1} ; // memory ranges contain the ghost cells as well
    range3D mem_local{1,1,1}  ;

    unsigned int offset = 2 ; // the offset for communication layer and ghost cells 

    DomainParameters(){}
    DomainParameters(unsigned int meshZ, unsigned int meshY, unsigned int meshX, unsigned int procID = 0, unsigned int numProcs =1) ;
    ~DomainParameters(){}

    unsigned int get_local_size(){ return mem_local.xR*mem_local.yR*mem_local.zR ; }

    void print(std::ostream& os = std::cout) ;
};

// unused yet
class FillParameters{
public:
    InputArray<double> sphere{"FILLSHPERE"} ;

    FillParameters(std::multimap<std::string, std::vector<std::string>>& inMap, std::ostream& os = std::cout) { sphere.init(inMap, os) ;}
    ~FillParameters(){}
    
    void print(std::ostream& os = std::cout) {sphere.print(os);}
};


template<typename data_type>
class SimulationParameters
{
public:
    InputVariable<unsigned int> num_comp{"NUMCOMPONENTS",0};
    InputVariable<unsigned int> num_phase{"NUMPHASES",0};
    
    InputArray<std::string> phase_names{"PHASES"};
    InputArray<std::string> comp_names{"COMPONENTS"};

    // mesh resolution parameters
    InputVariable<data_type> deltaZ{"DELTA_Z",0};
    InputVariable<data_type> deltaY{"DELTA_Y",0};
    InputVariable<data_type> deltaX{"DELTA_X",0};
    InputVariable<data_type> deltat{"DELTA_t",0};

    // CONSTANTS
    InputVariable<data_type> alpha{"alpha", 2.94};
    InputVariable<data_type> epsilon{"epsilon", 0.0};
    InputVariable<data_type> gas_const_R{"R", 0.0};
    InputVariable<data_type> molar_volume{"V", 0.0};

    // temperatures
    InputVariable<data_type> temperature{"T", 0.0};
    InputVariable<data_type> temperature_eq{"Equilibrium_temperature", 0.0};
    InputVariable<data_type> temperature_fill{"Filling_temperature", 0.0};

    // arrays
    InputArray<data_type> gamma{"GAMMA"} ;
    InputArray<data_type> diffusivity{"DIFFUSIVITY"} ;
    InputArray<data_type> mobility{"MOBILITY"} ;
    InputArray<data_type> tau{"Tau"};
    InputArray<data_type> relax_coeff{"RELAX_COEFF"};

    // F0 functions
    InputArray<data_type> F0_A{"A"} ;
    InputArray<data_type> F0_B{"F0_B"};
    InputArray<data_type> F0_Beq{"F0_Beq"} ;
    InputArray<data_type> F0_C {"F0_C"};

    // composition related arrays
    InputArray<data_type> ceq{"ceq"} ;
    InputArray<data_type> cfill{"cfill"} ;
    InputArray<data_type> c_guess{"c_guess"} ;
    InputArray<data_type> slopes{"slopes"} ;

    // ajeeb parameters
    //InputArray<data_type> DELTA_T{"DELTA_T"};
    //InputArray<data_type> DELTA_C{"DELTA_C"};
    //InputArray<data_type> dcbdT{"dcbdT"} ;
    //InputArray<data_type> dbbdT{"dbbdT"} ;

    // theta parameters
    InputArray<data_type> theta_i{"theta_i"};
    InputArray<data_type> theta_ij{"theta_ij"};
    InputArray<data_type> theta_ijk{"Gamma_abc"};

    // other parameters
    InputArray<data_type> dab{"dab"};
    InputVariable<data_type> tilt_angle{"tilt_angle",0};
    InputVariable<data_type> Rtheta{"Rtheta",0};
    InputArray<data_type> rotation_info{"rotation_matrix"}; // the infile info thing
    InputArray<data_type> rotation_matrix{"rotation_matrix"}; // the real matrix
    InputArray<data_type> inverse_rotation_matrix{"inverse_rotation_matrix"};

    // kappa
    InputArray<data_type> kappaPhi{"KappaPhi"} ;

    SimulationParameters();
    SimulationParameters(std::multimap<std::string, std::vector<std::string>>& inMap, std::ostream& os = std::cout );
    
    ~SimulationParameters() {}

    void check(std::ostream& os = std::cerr) ;
   
    void print(std::ostream& os = std::cout);
};



}