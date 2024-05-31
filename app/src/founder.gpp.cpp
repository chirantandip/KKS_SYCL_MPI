#include "founder.hpp"

// the global variables are initialized by the following function
// This has to be the first function ot be called in main
///
static void displayHelp() ;
static void init_global_var(std::string varn, std::string& var, std::string default_val) ;

/// @brief Initializes the global variables of the microsim namespace.
/// @param argc 
/// @param argv 
void MicroSim_Init(int argc, char * argv[]){

    if (argc == 1) {
        std::cout << "\n- WARNING!! no Input Arguments given!";
        displayHelp();
        ExitWithStyle();
    } 

    // init mpi first of all
    int c ; 
    int option_index =0 ;
    while(1){
        c = getopt_long(argc, argv,"o:t:i:f:n:sg", MicroSim::longopts, &option_index);
        if (c == -1){break;}
        switch (c)
        {
        case 0:
            break;

        case 'o':
            MicroSim::outdir = optarg;
            break;

        case 't':
            MicroSim::tdbdir = optarg ;
            break;

        case 'i':
            MicroSim::input_file = optarg ;
            break;
        
        case 'f':
            MicroSim::fill_file = optarg ;
            break;

        case 'n':
            MicroSim::out_name = optarg ;
            break;

        case 's':
            MicroSim::use_dev_mem = false ;
            break;

        case 'g':
            MicroSim::use_gpu = true ;
            break;

        case '?':
        std::cout << std::endl ;
            exit(EXIT_FAILURE);
            break ;

        default:
            abort ();
        }
    }

    init_global_var("outdir", MicroSim::outdir  , "DATA");
    init_global_var("tdbdir", MicroSim::tdbdir  , "tdbs_encrypted");
    init_global_var("input_file", MicroSim::input_file   , "./Infile.in");
    init_global_var("fill_file", MicroSim::fill_file    , MicroSim::input_file);
    init_global_var("out_name", MicroSim::out_name    , "data");
}

/// @brief 
/// @param err 
/// @param arg 
/// @param os 
void Error_Handler(std::string err, std::string arg, std::ostream & os)
{
    std::cerr << "\n\nERROR! Stop.\n" ;
    os << "\n# in " << err << "\n" << arg << "\n\n";
    throw std::invalid_argument(arg) ;
    std::exit(1) ;
}

/// @brief 
/// @param os 
void Close_OStream_Log(std::ostream &os)
{
    std::ofstream* fileStream = dynamic_cast<std::ofstream*>(&os);
    if (fileStream != nullptr){
        fileStream[0].close() ;
    }
}

/// @brief 
/// @param os 
void ExitWithStyle(std::ostream &os)
{
    os << "\n\n# ERROR! Stop." ;
    os.flush();
    std::cerr << "\n\nERROR!!!! Stop.\n- check logfile\n" ;
    std::exit(1) ;
}

/// @brief 
static void displayHelp() {
    std::cerr << "\nUsage: <program_name> [options]\n"
              << "Options:\n"
              << "  -o, --output      Set the output directory\n"
              << "  -t, --tdb         Set the TDB directory\n"
              << "  -i, --input       Set the input file\n"
              << "  -f, --fill        Set the fill file\n"
              << "  -s, --shared      Disable malloc on device memory\n"
              << "  -g, --gpu         Enable the use of GPU\n";
}

/// @brief 
/// @param varn 
/// @param var 
/// @param default_val 
static void init_global_var(std::string varn, std::string& var, std::string default_val){
    if(var.empty()){
        std::cerr << "\n- WARNING!! " ;
        std::cerr << "var " << varn << " is not set, ";
        std::cerr << "defaulting to " << default_val << ";";
        var = default_val ;
    }else{
        std::cerr << "\n- variable " << varn << " set to " << var << ";";
    }
}
