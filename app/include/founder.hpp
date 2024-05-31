#pragma once

#include<string>
#include<fstream>
#include<iostream>
#include<iomanip>
#include<map>
#include<getopt.h>
#include<sys/stat.h>

#ifndef MICROSIM_MAX_NUM_PHASES
    #define MICROSIM_MAX_NUM_PHASES 4
#endif

#ifndef MICROSIM_MAX_NUM_COMPS
    #define MICROSIM_MAX_NUM_COMPS 3
#endif

#ifndef MICROSIM_MAX_NUM_PHASE_COMP
    #define MICROSIM_MAX_NUM_PHASE_COMP 8
#endif


// All global variables are declare here
// the number of global variables needs to be kept in minimum
namespace MicroSim{

    inline bool use_dev_mem = true ;
    inline bool use_gpu = false ;

    const struct option longopts[] =
    {
        {"outdir",   required_argument, 0, 'o'},
        {"tdbdir",   required_argument, 0, 't'},
        {"infile",   required_argument, 0, 'i'},
        {"fillfile", required_argument, 0, 'f'},
        {"name",     required_argument, 0, 'n'},
        {"shared",         no_argument, 0, 's'},
        {"gpu",            no_argument, 0, 'g'},
        {0,0,0,0},
    };

    inline std::string outdir ;
    inline std::string tdbdir ;
    inline std::string input_file ;
    inline std::string fill_file  ;
    inline std::string out_name  = "data" ;

    struct cli_args{
        
        std::string out_dir    = "./DATA";
        std::string tdb_dir    = "./tdbs_encrypted";
        std::string input_file = "./Input.in" ;
        std::string fill_file  = "./Filing.in" ;
        std::string out_name   = "data" ;

        bool use_dev_mem = true ;
        bool use_cpu     = true ;
    };
}



void MicroSim_Init(int argc, char * argv[]);

void Error_Handler(std::string err, std::string arg, std::ostream & os = std::cerr) ;

void Close_OStream_Log(std::ostream& os);

void ExitWithStyle(std::ostream& os = std::cerr) ;